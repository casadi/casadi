#!/usr/bin/env python3
"""Line coverage of the CasADi C++ sources, as exercised by e.g. test/python.

Configure with -DWITH_COVERAGE=ON, build, then:

  python misc/coverage.py reset  --build build
  (cd test/python && python mx.py; python sx.py; ...)
  python misc/coverage.py report --build build [--include casadi/core/] [--uncovered out.txt]

or all in one go (reset, every suite of test/python/alltests.py, report):

  python misc/coverage.py run --build build --pythonpath install [--suites mx sx] [--run_slow]

Counts of a line are summed over all translation units (headers, templates).
A line is excluded with a trailing "// LCOV_EXCL_LINE" comment, a region with
"// LCOV_EXCL_START" ... "// LCOV_EXCL_STOP".
"""
import argparse
import gzip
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


def report(args):
  cov = collect(args)
  inc = re.compile(args.include)
  exc = re.compile(args.exclude) if args.exclude else None
  rows = []
  missing = {}
  for rel, lines in cov.items():
    if not inc.search(rel) or (exc and exc.search(rel)):
      continue
    ex = excluded_lines(rel)
    tot = [n for n in lines if n not in ex]
    hit = [n for n in tot if lines[n] > 0]
    miss = sorted(n for n in tot if lines[n] == 0)
    rows.append((rel, len(hit), len(tot)))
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
