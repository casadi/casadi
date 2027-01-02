#!/usr/bin/env python3
"""Line coverage of the CasADi C++ sources, as exercised by e.g. test/python.

Configure with -DWITH_COVERAGE=ON (optimised without NDEBUG, e.g. -DCMAKE_BUILD_TYPE=Release
-DCMAKE_CXX_FLAGS_RELEASE=-O2: faster than Debug, same line coverage), build, then:

  python misc/coverage.py reset  --build build
  (cd test/python && python mx.py; python sx.py; ...)
  python misc/coverage.py report --build build [--include casadi/core/] [--uncovered out.txt]

or all in one go (reset, every suite of test/python/alltests.py, report):

  python misc/coverage.py run --build build --pythonpath install [--suites mx sx] [--run_slow]

--html DIR writes a static report; --baseline cov.json.gz --baseline-rev SHA adds the
change against an earlier run (lines that lost coverage, coverage of changed lines).
Repeat both for older runs (newest first): a line then lost coverage only if every baseline
covered it. --fail-on-shrink exits 1 on lost lines or uncovered changed lines.

Counts of a line are summed over all translation units (headers, templates).
A line is excluded with a trailing "// LCOV_EXCL_LINE" comment, a region with
"// LCOV_EXCL_START" ... "// LCOV_EXCL_STOP".
"""
import argparse
import gzip
import html
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))


def gcda_files(build):
  for d, _, fs in os.walk(build):
    for f in fs:
      if f.endswith(".gcda"):
        yield os.path.join(d, f)


def gcda_root(args):
  # With GCOV_PREFIX=P (strip 0), libgcov writes <build>/x.gcda to P/<build>/x.gcda
  return os.path.join(args.prefix, args.build.lstrip(os.sep)) if args.prefix else args.build


def reset(args):
  n = 0
  for f in gcda_files(gcda_root(args)):
    os.remove(f)
    n += 1
  print("removed %d .gcda files" % n)


def run_gcov(gcov, chunk, cwd):
  out = subprocess.run([gcov, "--json-format", "--stdout"] + chunk, cwd=cwd,
                       stdout=subprocess.PIPE, stderr=subprocess.DEVNULL).stdout
  docs = []
  for line in out.splitlines():
    line = line.strip()
    if line.startswith(b"{"):
      docs.append(json.loads(line))
  return docs


def collect(args):
  root = gcda_root(args)
  # Walk the .gcno files: objects never run (unloaded plugins) count as 0%
  files = []
  for d, ds, fs in os.walk(args.build):
    # Skip GCOV_PREFIX dirs placed inside the build tree
    ds[:] = [x for x in ds if not os.path.isdir(os.path.join(d, x, args.build.lstrip(os.sep)))]
    for f in fs:
      if f.endswith(".gcno") and not os.path.islink(os.path.join(d, f)):
        gcno = os.path.join(d, f)
        gcda = os.path.join(root, os.path.relpath(gcno, args.build))[:-5] + ".gcda"
        if args.prefix:
          # gcov looks for the .gcno next to the .gcda
          link = gcda[:-5] + ".gcno"
          if not os.path.lexists(link):
            os.makedirs(os.path.dirname(link), exist_ok=True)
            os.symlink(gcno, link)
        files.append(gcda)
  files.sort()
  if not any(os.path.exists(f) for f in files):
    sys.exit("no .gcda files under %s: run tests first" % root)
  chunks = [files[i:i+20] for i in range(0, len(files), 20)]
  # (source file) -> line -> count
  cov = defaultdict(dict)
  # (source file) -> line -> function names
  with ThreadPoolExecutor(args.jobs) as ex:
    for docs in ex.map(lambda c: run_gcov(args.gcov, c, args.build), chunks):
      for doc in docs:
        cwd = doc.get("current_working_directory", args.build)
        for f in doc["files"]:
          path = os.path.normpath(os.path.join(cwd, f["file"]))
          rel = os.path.relpath(path, ROOT)
          if rel.startswith(".."):
            continue
          lines = cov[rel]
          for l in f["lines"]:
            n = l["line_number"]
            lines[n] = lines.get(n, 0) + l["count"]
  return cov


def run(args):
  reset(args)
  testdir = os.path.join(ROOT, "test", "python")
  suites = args.suites
  if not suites:
    src = open(os.path.join(testdir, "alltests.py")).read()
    suites = re.findall(r'"(\w+)"', src[src.index("_TEST_MODULES"):src.index("]")])
    suites = [s for s in suites if s != "pyright_stubs"]
  logdir = os.path.abspath(args.logdir)
  os.makedirs(logdir, exist_ok=True)
  env = dict(os.environ)
  env["PYTHONPATH"] = os.pathsep.join(
    [os.path.abspath(args.pythonpath), testdir] + ([env["PYTHONPATH"]] if "PYTHONPATH" in env else []))
  if args.prefix:
    env["GCOV_PREFIX"] = os.path.abspath(args.prefix)
    env["GCOV_PREFIX_STRIP"] = "0"
  extra = ["--run_slow"] if args.run_slow else []

  def one(s):
    with open(os.path.join(logdir, s + ".log"), "w") as fh:
      rc = subprocess.run([sys.executable, s + ".py"] + extra, cwd=testdir, env=env,
                          stdout=fh, stderr=subprocess.STDOUT).returncode
    print("%-20s rc=%d" % (s, rc), flush=True)
  with ThreadPoolExecutor(args.procs) as ex:
    list(ex.map(one, suites))
  report(args)


def excluded_lines(rel):
  ex = set()
  try:
    with open(os.path.join(ROOT, rel), errors="replace") as fh:
      on = False
      for i, s in enumerate(fh, 1):
        if "LCOV_EXCL_START" in s:
          on = True
        if on or "LCOV_EXCL_LINE" in s:
          ex.add(i)
        if "LCOV_EXCL_STOP" in s:
          on = False
  except OSError:
    pass
  return ex


def ranges(nums):
  out = []
  for n in nums:
    if out and out[-1][1] == n - 1:
      out[-1][1] = n
    else:
      out.append([n, n])
  return ",".join(str(a) if a == b else "%d-%d" % (a, b) for a, b in out)


def load_json(fn):
  op = gzip.open if fn.endswith(".gz") else open
  with op(fn, "rt") as fh:
    return {rel: {int(n): c for n, c in lines.items()} for rel, lines in json.load(fh).items()}


def diff_hunks(rev):
  # Changes since rev: (file) -> [(old start, old count, new start, new count)]
  out = subprocess.run(["git", "diff", "-U0", "--no-color", "--no-renames", rev, "--", "casadi"],
                       cwd=ROOT, stdout=subprocess.PIPE, universal_newlines=True)
  if out.returncode:
    print("git diff against %s failed: no line mapping, no patch coverage" % rev)
    return None
  hunks = defaultdict(list)
  cur = None
  for line in out.stdout.splitlines():
    if line.startswith("+++ "):
      cur = line[6:] if line.startswith("+++ b/") else None
    elif line.startswith("@@") and cur:
      m = re.match(r"@@ -(\d+)(?:,(\d+))? \+(\d+)(?:,(\d+))? @@", line)
      hunks[cur].append(tuple(int(m.group(i)) if m.group(i) is not None else 1 for i in range(1, 5)))
  return hunks


def map_line(hunks, o):
  # Line o of the old version in the new version; None if changed or removed
  off = 0
  for os_, ol, ns, nl in hunks:
    if ol and os_ <= o < os_ + ol:
      return None
    if o >= os_ + ol if ol else o > os_:
      off += nl - ol
  return o + off


def covered_in(fn, rev):
  # Lines covered in an older baseline, mapped to the current version
  hunks = diff_hunks(rev) if rev else None
  out = {}
  for rel, lines in load_json(fn).items():
    h = hunks.get(rel, []) if hunks else []
    out[rel] = set(map_line(h, o) for o, c in lines.items() if c > 0) - {None}
  return out


def compare(args, files):
  # Coverage relative to a baseline (json of an earlier run at --baseline-rev)
  revs = (args.baseline_rev or []) + [None] * len(args.baseline)
  base = load_json(args.baseline[0])
  hunks = diff_hunks(revs[0]) if revs[0] else None
  r = {"hit": 0, "tot": 0, "files": {}, "lost": {}, "gained": 0, "patch": {}}
  for rel, lines in base.items():
    if rel not in files:
      continue
    hit, miss, ex = files[rel]
    h = hunks.get(rel, []) if hunks else []
    bh = bt = 0
    for o, c in lines.items():
      n = map_line(h, o)
      if n is None or n in ex:
        continue
      bt += 1
      bh += c > 0
      if c > 0 and n in miss:
        r["lost"].setdefault(rel, []).append(n)
      if c == 0 and n in hit:
        r["gained"] += 1
    r["files"][rel] = (bh, bt)
    r["hit"] += bh
    r["tot"] += bt
  # Lines that some older baseline missed are flaky, not lost
  for fn, rev in zip(args.baseline[1:], revs[1:]):
    cov = covered_in(fn, rev)
    for rel in list(r["lost"]):
      r["lost"][rel] = [n for n in r["lost"][rel] if n in cov.get(rel, ())]
      if not r["lost"][rel]:
        del r["lost"][rel]
  for rel in r["lost"]:
    r["lost"][rel].sort()
  for rel, hs in (hunks or {}).items():
    if rel in files:
      hit, miss, _ = files[rel]
      added = set(n for _, _, ns, nl in hs for n in range(ns, ns + nl))
      if added & (hit | miss):
        r["patch"][rel] = (sorted(added & hit), sorted(added & miss))
  return r


def pct(h, t):
  return 100.0 * h / max(t, 1)


def write_markdown(args, rows, cmp):
  th = sum(r[1] for r in rows)
  tt = sum(r[2] for r in rows)
  out = ["## C++ line coverage", ""]
  line = "**%.2f%%** (%d/%d lines)" % (pct(th, tt), th, tt)
  if cmp:
    line += ", baseline %.2f%% (%d/%d): **%+.2f pp**" % (
      pct(cmp["hit"], cmp["tot"]), cmp["hit"], cmp["tot"], pct(th, tt) - pct(cmp["hit"], cmp["tot"]))
  out += [line, ""]
  if cmp:
    ph = sum(len(h) for h, m in cmp["patch"].values())
    pm = sum(len(m) for h, m in cmp["patch"].values())
    if ph + pm:
      out += ["Changed lines: **%.2f%%** covered (%d/%d)" % (pct(ph, ph + pm), ph, ph + pm), ""]
    out += ["%d lines lost coverage, %d gained" % (sum(map(len, cmp["lost"].values())), cmp["gained"]), ""]
    for title, items in [("Lines that lost coverage", cmp["lost"]),
                         ("Uncovered changed lines", {f: m for f, (h, m) in cmp["patch"].items() if m})]:
      if items:
        out += ["### " + title, ""]
        for rel in sorted(items, key=lambda f: -len(items[f]))[:40]:
          out.append("- `%s`: %s" % (rel, ranges(items[rel])))
        out.append("")
    delta = [(rel, h, t) + cmp["files"].get(rel, (0, 0)) for rel, h, t in rows]
    delta = sorted((d for d in delta if d[1] != d[3]), key=lambda d: -abs(d[1] - d[3]))[:20]
    if delta:
      out += ["### Largest changes", "", "| file | baseline | now | covered lines |", "|---|---|---|---|"]
      for rel, h, t, bh, bt in delta:
        out.append("| `%s` | %.1f%% | %.1f%% | %+d |" % (rel, pct(bh, bt), pct(h, t), h - bh))
      out.append("")
  with open(args.markdown, "w") as fh:
    fh.write("\n".join(out) + "\n")


HTML_STYLE = """
:root{--bg:#fff;--fg:#1f2328;--muted:#656d76;--border:#d0d7de;--hit:#dafbe1;--miss:#ffebe9;
--lost:#ffd8a8;--add:#0969da;--bar:#1a7f37;--barbg:#ffcecb;--head:#f6f8fa}
@media (prefers-color-scheme:dark){:root:not([data-theme="light"]){--bg:#0d1117;--fg:#e6edf3;
--muted:#8d96a0;--border:#30363d;--hit:#12261e;--miss:#2d1214;--lost:#3d2a0c;--add:#4493f8;
--bar:#3fb950;--barbg:#5a1e1e;--head:#161b22}}
:root[data-theme="dark"]{--bg:#0d1117;--fg:#e6edf3;--muted:#8d96a0;--border:#30363d;--hit:#12261e;
--miss:#2d1214;--lost:#3d2a0c;--add:#4493f8;--bar:#3fb950;--barbg:#5a1e1e;--head:#161b22}
body{background:var(--bg);color:var(--fg);font:14px/1.45 system-ui,sans-serif;margin:0 auto;
max-width:1200px;padding:16px}
a{color:var(--add)} h1{font-size:20px} .muted{color:var(--muted)}
table{border-collapse:collapse;width:100%} th,td{padding:3px 8px;border-bottom:1px solid var(--border);
text-align:right;white-space:nowrap} th{background:var(--head);cursor:pointer;position:sticky;top:0}
.idx td:first-child,.idx th:first-child{text-align:left;white-space:normal;word-break:break-all}
.pc{display:inline-block;width:4em}
.bar{display:inline-block;width:80px;height:8px;background:var(--barbg);vertical-align:middle}
.bar i{display:block;height:100%;background:var(--bar)}
input{width:100%;max-width:400px;padding:6px;margin:8px 0;background:var(--bg);color:var(--fg);
border:1px solid var(--border)}
.wrap{overflow-x:auto} .src{font:12px/1.5 ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}
.src td{padding:0 6px;border:0;text-align:left;vertical-align:top} .src td.n,.src td.c{text-align:right;
color:var(--muted);user-select:none;width:1%} .src td.n a{color:inherit;text-decoration:none}
.src td.s{white-space:pre}
tr.hit td.s{background:var(--hit)} tr.miss td.s{background:var(--miss)} tr.lost td.s{background:var(--lost)}
tr.add td.n{box-shadow:inset 3px 0 var(--add)} .legend span{padding:0 6px;margin-right:8px}
"""

HTML_SORT = """
document.querySelectorAll('th').forEach((th,i)=>th.onclick=()=>{const tb=th.closest('table').tBodies[0];
const rs=[...tb.rows],d=th.dataset.d=th.dataset.d==='1'?'-1':'1';const v=r=>{const c=r.cells[i];
return c.dataset.v!==undefined?+c.dataset.v:c.textContent};rs.sort((a,b)=>(v(a)>v(b)?1:v(a)<v(b)?-1:0)*d);
rs.forEach(r=>tb.appendChild(r))});
const f=document.getElementById('f');if(f)f.oninput=()=>{const q=f.value.toLowerCase();
document.querySelectorAll('tbody tr').forEach(r=>r.style.display=r.cells[0].textContent.toLowerCase()
.includes(q)?'':'none')};
"""


def html_page(title, body):
  return ("<!doctype html><html lang=en><head><meta charset=utf-8>"
          "<meta name=viewport content='width=device-width,initial-scale=1'><title>%s</title>"
          "<style>%s</style></head><body>%s<script>%s</script></body></html>"
          % (html.escape(title), HTML_STYLE, body, HTML_SORT))


def write_html(args, rows, files, cov, cmp):
  os.makedirs(os.path.join(args.html, "files"), exist_ok=True)
  th = sum(r[1] for r in rows)
  tt = sum(r[2] for r in rows)
  head = "<h1>C++ line coverage</h1><p><b>%.2f%%</b> (%d/%d lines, %d files)" % (pct(th, tt), th, tt, len(rows))
  if cmp:
    head += (", baseline %.2f%%: <b>%+.2f pp</b>; %d lines lost coverage, %d gained"
             % (pct(cmp["hit"], cmp["tot"]), pct(th, tt) - pct(cmp["hit"], cmp["tot"]),
                sum(map(len, cmp["lost"].values())), cmp["gained"]))
    ph = sum(len(h) for h, m in cmp["patch"].values())
    pm = sum(len(m) for h, m in cmp["patch"].values())
    if ph + pm:
      head += "; changed lines %.2f%% covered (%d/%d)" % (pct(ph, ph + pm), ph, ph + pm)
  head += "</p>"
  trs = []
  for rel, h, t in sorted(rows, key=lambda r: (r[1] - r[2], r[0])):
    name = rel.replace("/", "__") + ".html"
    cells = ["<td><a href='files/%s'>%s</a></td>" % (name, html.escape(rel)),
             "<td data-v=%.4f><span class=bar><i style='width:%.1f%%'></i></span> <span class=pc>%.1f%%</span></td>"
             % (pct(h, t), pct(h, t), pct(h, t)),
             "<td data-v=%d>%d</td><td data-v=%d>%d</td><td data-v=%d>%d</td>" % (t, t, h, h, t - h, t - h)]
    if cmp:
      bh, bt = cmp["files"].get(rel, (0, 0))
      lost = len(cmp["lost"].get(rel, []))
      cells.append("<td data-v=%d>%s</td><td data-v=%d>%s</td>"
                   % (h - bh, "%+d" % (h - bh) if h != bh else "", lost, lost or ""))
    trs.append("<tr>%s</tr>" % "".join(cells))
    write_file_page(args, rel, name, h, t, files[rel], cov[rel], cmp)
  cols = "<th>file</th><th>coverage</th><th>lines</th><th>covered</th><th>missed</th>"
  if cmp:
    cols += "<th>&Delta; covered</th><th>lost</th>"
  body = (head + "<input id=f placeholder='filter files'><div class=wrap><table class=idx><thead><tr>%s</tr></thead>"
          "<tbody>%s</tbody></table></div>" % (cols, "".join(trs)))
  with open(os.path.join(args.html, "index.html"), "w") as fh:
    fh.write(html_page("C++ coverage", body))


def write_file_page(args, rel, name, h, t, info, lines, cmp):
  hit, miss, ex = info
  lost = set(cmp["lost"].get(rel, [])) if cmp else set()
  added = set(sum(cmp["patch"].get(rel, ([], [])), [])) if cmp else set()
  try:
    with open(os.path.join(ROOT, rel), errors="replace") as fh:
      src = fh.read().splitlines()
  except OSError:
    src = []
  trs = []
  for i, s in enumerate(src, 1):
    cls = "lost" if i in lost else "hit" if i in hit else "miss" if i in miss else ""
    if i in added:
      cls += " add"
    c = "" if i in ex or i not in lines else lines[i]
    trs.append("<tr class='%s' id=L%d><td class=n><a href='#L%d'>%d</a></td><td class=c>%s</td>"
               "<td class=s>%s</td></tr>" % (cls, i, i, i, c, html.escape(s)))
  legend = ("<p class=legend><span style='background:var(--hit)'>covered</span>"
            "<span style='background:var(--miss)'>not covered</span>")
  if cmp:
    legend += ("<span style='background:var(--lost)'>lost coverage vs baseline</span>"
               "<span style='box-shadow:inset 3px 0 var(--add)'>changed</span>")
  body = ("<p><a href='../index.html'>&larr; all files</a></p><h1>%s</h1><p>%.2f%% (%d/%d lines)</p>%s</p>"
          "<div class=wrap><table class=src><tbody>%s</tbody></table></div>"
          % (html.escape(rel), pct(h, t), h, t, legend, "".join(trs)))
  with open(os.path.join(args.html, "files", name), "w") as fh:
    fh.write(html_page(rel, body))


def report(args):
  cov = load_json(args.from_json) if args.from_json else collect(args)
  inc = re.compile(args.include)
  exc = re.compile(args.exclude) if args.exclude else None
  rows = []
  missing = {}
  files = {}
  for rel, lines in cov.items():
    if not inc.search(rel) or (exc and exc.search(rel)):
      continue
    ex = excluded_lines(rel)
    tot = [n for n in lines if n not in ex]
    hit = [n for n in tot if lines[n] > 0]
    miss = sorted(n for n in tot if lines[n] == 0)
    rows.append((rel, len(hit), len(tot)))
    files[rel] = (set(hit), set(miss), ex)
    if miss:
      missing[rel] = miss
  rows.sort(key=lambda r: (r[2] - r[1], r[0]), reverse=True)
  th = sum(r[1] for r in rows)
  tt = sum(r[2] for r in rows)
  if args.summary:
    for rel, h, t in rows[:args.summary]:
      if h < t:
        print("%6d missed %6.2f%%  %s" % (t - h, 100.0 * h / t, rel))
  print("TOTAL %d/%d lines = %.2f%% (%d files, %d with misses)"
        % (th, tt, 100.0 * th / max(tt, 1), len(rows), len(missing)))
  if args.uncovered:
    with open(args.uncovered, "w") as fh:
      for rel in sorted(missing):
        fh.write("%s: %s\n" % (rel, ranges(missing[rel])))
  if args.json:
    op = gzip.open if args.json.endswith(".gz") else open
    with op(args.json, "wt") as fh:
      json.dump({rel: {str(n): c for n, c in cov[rel].items()} for rel, _, _ in rows}, fh)
  cmp = compare(args, files) if args.baseline else None
  if args.markdown:
    write_markdown(args, rows, cmp)
  if args.html:
    write_html(args, rows, files, cov, cmp)
  if cmp and args.fail_on_shrink:
    nlost = sum(map(len, cmp["lost"].values()))
    nmiss = sum(len(m) for h, m in cmp["patch"].values())
    if nlost or nmiss:
      sys.exit("coverage shrank: %d lines lost coverage, %d changed lines uncovered" % (nlost, nmiss))


def main():
  p = argparse.ArgumentParser(description=__doc__,
                              formatter_class=argparse.RawDescriptionHelpFormatter)
  p.add_argument("action", choices=["reset", "report", "run"])
  p.add_argument("--build", default=os.path.join(ROOT, "build"))
  p.add_argument("--gcov", default="gcov",
                 help="gcov matching the compiler, e.g. gcov-11")
  p.add_argument("--include", default=r"^casadi/",
                 help="regex on repo-relative source paths")
  p.add_argument("--exclude", default=None)
  p.add_argument("--summary", type=int, default=40,
                 help="print the N files with most missed lines")
  p.add_argument("--uncovered", help="write uncovered line ranges per file")
  p.add_argument("--json", help="write raw line counts (.json or .json.gz)")
  p.add_argument("--from-json", help="report: read line counts from an earlier --json instead of .gcda")
  p.add_argument("--baseline", action="append",
                 help="compare against the --json of an earlier run; repeat for older runs")
  p.add_argument("--baseline-rev", action="append",
                 help="git revision of --baseline: maps its lines, gives changed lines")
  p.add_argument("--fail-on-shrink", action="store_true",
                 help="exit 1 on lines that lost coverage or uncovered changed lines")
  p.add_argument("--markdown", help="write a Markdown summary (e.g. $GITHUB_STEP_SUMMARY)")
  p.add_argument("--html", help="write a static HTML report into this directory")
  p.add_argument("-j", "--jobs", type=int, default=4)
  p.add_argument("--prefix", help="private counter dir (GCOV_PREFIX), so that "
                 "concurrent runs do not mix; run tests with GCOV_PREFIX=<dir> GCOV_PREFIX_STRIP=0")
  p.add_argument("--pythonpath", default=os.path.join(ROOT, "install"),
                 help="run: where the casadi Python package is installed")
  p.add_argument("--suites", nargs="*", help="run: test/python modules (default: alltests)")
  p.add_argument("--run_slow", action="store_true")
  p.add_argument("--procs", type=int, default=2, help="run: suites in parallel")
  p.add_argument("--logdir", default="coverage_logs", help="run: per-suite logs")
  args = p.parse_args()
  args.build = os.path.abspath(args.build)
  if args.prefix:
    args.prefix = os.path.abspath(args.prefix)
  {"reset": reset, "report": report, "run": run}[args.action](args)


if __name__ == "__main__":
  main()
