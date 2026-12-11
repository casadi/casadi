#!/usr/bin/env python
"""Run the \\doctest blocks of CasADi C++ headers directly, without regenerating doc.i.

Usage: python docs/api/extra/doctest_headers.py [--verbose] [--lang python|matlab|julia|javascript|java|csharp|rust|haskell|all] [header.hpp ...]
With no headers all headers under casadi/ are scanned. Default language: python.
Block syntax in a header comment:
  \\lang{julia}          everything up to \\endlang (prose, lists, examples) is for this language only
  \\doctest              example in the format of the enclosing \\lang group, which it requires:
                        python: doctest format (>>> lines + expected output)
                        julia: Documenter format (julia> lines + expected output), run by doctest_julia.jl
                        javascript: node REPL format (> lines + expected output), run by doctest_js.js
                        matlab: command-window format (>> lines + expected output), run by doctest_matlab.m
                        in MATLAB (install-matlab/matlab or CASADI_MATLAB_PATH; MATLAB_CMD=octave for Octave)
                        java: jshell format (jshell> lines, "...> " continuations, expected output
                        without jshell's "$1 ==> " prefix), run in jshell with org.casadi.* and java.util.*
                        imported; CASADI_JAVA_PATH is the directory of casadi.jar (default install/lib)
                        csharp: csi format (> lines, ". " continuations, expected output: what is printed
                        plus the value of a trailing expression without ';'; strings quoted, lists [a, b],
                        dictionaries {k: v}, tuples (a, b), exceptions "Type: message"), run by
                        doctest_csharp/ with System, System.Collections.Generic, System.Linq and CasADi
                        imported; CASADI_DOTNET_PATH is the directory of CasADi.dll (default install/casadi)
                        rust: Rust statements, each with what it prints written below it as comment lines
                        "//> line"; casadi is imported as ca, plus the casadi::dict macro. All blocks become
                        one cargo crate, a function per block (one compile); a block that does not compile
                        fails alone. CASADI_RUST_PATH is a build dir with -DWITH_RUST=ON or an unpacked
                        casadi-<os>-rust.zip, as for test/rust/check.sh (default build); CARGO_TARGET_DIR
                        overrides the cargo target directory
                        haskell: GHCi format (>>> lines, "... " continuations, expected output: what GHCi
                        prints, Show for values, "*** Exception: Kind: message" for errors), run in one GHCi
                        session with Casadi as C, Casadi.<Class> as <Class>, Casadi.<Class>.Impl as
                        <Class>Impl, Data.Map.Strict as Map and the operators imported. CASADI_HASKELL_PATH
                        is a build dir with -DWITH_HASKELL=ON or an unpacked casadi-<os>-haskell.zip, as for
                        test/haskell/check.sh (default build); CASADI_HASKELL_OBJ holds the module objects
                        (default: a scratch directory)
  \\enddoctest
  \\endlang
A \\snippetdoc foo.dox xyz line stands for block xyz of the .dox next to the header, between two
"//! [xyz]" lines, as Doxygen reads it (lang_snippets.py; move groups out with lang_externalize.py).
Numbers: an expected number matches the actual one at the same place when they differ by at most
half a unit in its last written digit (0 for an integer) or 1e-9 relative (absolute for 0),
whichever is larger: 0.3679 matches 0.367879, 0 matches 1e-17. Applies when both outputs hold
equally many numbers; 00 (structural zero) is text. Same rule in every runner.
Needs an importable casadi on PYTHONPATH (python), an importable CasADiNative (julia; see
test/julia/package/make_package.jl),
build-wasm/swig/wasm-js/casadi.js or CASADI_WASM_JS (javascript).
"""
import doctest
import os
import re
import subprocess
import sys
import tempfile

import lang_snippets

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", "..", ".."))
JULIA = os.environ.get("JULIA", "julia")


def parse(path):
    """Return the \\lang groups of a header, \\snippetdoc blocks put in place (lang_snippets): dicts with lang,
    file, line, comment and parts, a list of ("text", lines), ("verbatim", text) and
    ("doctest", lineno, text, file) in source order."""
    groups, group, block, comment = [], None, None, 0
    for src, i, line in lang_snippets.lines(path):
        if "/**" in line or "/*!" in line:
            comment += 1
        s = re.sub(r"^\s*\*?\s?", "", line)
        t = re.sub(r"\*/\s*$", "", s).strip()  # '\enddoctest */' closes the comment too
        where = "%s:%d" % (src, i)
        m = re.match(r"\\lang\{(\w+)\}$", t)
        if m:
            if group is not None:
                raise ValueError("%s: nested \\lang group" % where)
            group = {"lang": m.group(1), "file": src, "line": i, "comment": comment, "parts": []}
        elif t == "\\endlang":
            if group is None or block is not None:
                raise ValueError("%s: \\endlang without \\lang" % where)
            groups.append(group)
            group = None
        elif t == "\\doctest" or (t == "\\verbatim" and group is not None):
            if group is None:
                raise ValueError("%s: \\doctest outside a \\lang group" % where)
            if block is not None:
                raise ValueError("%s: nested %s" % (where, t))
            block = (t[1:], i, [], src)
            indent = line[:line.index(t)]  # julia continuation lines, rust and haskell code keep their indentation
        elif block is not None and t == "\\end" + block[0]:
            text = "\n".join(block[2]) + "\n"
            group["parts"].append(("doctest", block[1], text, block[3]) if block[0] == "doctest" else ("verbatim", text))
            block = None
        elif "\\lang" in s or "\\endlang" in s or "\\doctest" in s:
            raise ValueError("%s: malformed line: %r" % (where, line))
        elif block is not None:
            block[2].append(line[len(indent):] if group["lang"] in ("julia", "rust", "haskell") and line.startswith(indent) else s)
        elif group is not None:
            if group["parts"] and group["parts"][-1][0] == "text":
                group["parts"][-1][1].append(t)
            else:
                group["parts"].append(("text", [t]))
        if "*/" in line and (group is not None or block is not None):
            raise ValueError("%s: unterminated \\%s" % (where, "lang" if block is None else block[0]))
    return groups


def collect(path):
    """Return (file, lineno, lang, text) for every \\doctest ... \\enddoctest block of a header."""
    return [(p[3], p[1], g["lang"], p[2]) for g in parse(path) for p in g["parts"] if p[0] == "doctest"]


NUMBER = re.compile(r"(?<![\w.@])[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?(?![\w.])")


def numbers(s):
    return [m for m in NUMBER.finditer(s) if not re.match(r"[-+]?0\d", m.group())]


def tolerance(lit):
    m = re.match(r"[-+]?\d*(?:\.(\d*))?(?:[eE]([-+]?\d+))?$", lit)
    tol = 0.5 * 10.0 ** (int(m.group(2) or 0) - len(m.group(1) or "")) if m.group(1) is not None or m.group(2) else 0.0
    # only zero decimals (1.0, 2.00): the exact value, as Python prints an integral float
    if m.group(1) and not m.group(1).strip("0"):
        tol = 1e-6 * (abs(float(lit)) or 1.0)
    return max(tol, 1e-9 * (abs(float(lit)) or 1.0))


def as_expected(want, got):
    """got with each number that matches its expected counterpart written as expected"""
    w, g = numbers(want), numbers(got)
    if len(w) != len(g):
        return got
    out, pos = [], 0
    for a, b in zip(w, g):
        if abs(float(a.group()) - float(b.group())) <= tolerance(a.group()) * (1 + 1e-9):
            out += [got[pos:b.start()], a.group()]
            pos = b.end()
    return "".join(out) + got[pos:]


class Checker(doctest.OutputChecker):
    def check_output(self, want, got, optionflags):
        return super().check_output(want, as_expected(want, got), optionflags)


def make_globs():
    import casadi
    import numpy as np
    globs = {"__name__": "casadi_doctest", "casadi": casadi, "ca": casadi, "np": np, "numpy": np}
    exec("from casadi import *", globs)
    return globs


def run_python(blocks, verbose):
    parser = doctest.DocTestParser()
    flags = doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE
    runner = doctest.DocTestRunner(Checker(), verbose=verbose, optionflags=flags)
    for name, text in blocks:
        path, lineno = name.rsplit(":", 1)
        runner.run(parser.get_doctest(text, make_globs(), name, path, int(lineno)))
    failed, attempted = runner.summarize(verbose=False)
    print("python: %d blocks, %d examples, %d failures" % (len(blocks), attempted, failed))
    return failed == 0


def run_external(lang, blocks, verbose):
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        for name, text in blocks:
            f.write("#### %s\n%s\n" % (name, text))
        tmp = f.name
    if lang == "julia":
        cmd = [JULIA, os.path.join(HERE, "doctest_julia.jl"), tmp]
    else:
        cmd = ["node", os.path.join(HERE, "doctest_js.js"), tmp]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    out = p.stdout.strip()
    print(out if verbose or p.returncode else out.split("\n")[-1])
    os.unlink(tmp)
    return p.returncode == 0


def run_matlab(files, verbose):
    """Run doctest_matlab.m in MATLAB (default) or Octave (MATLAB_CMD=octave)."""
    path = os.environ.get("CASADI_MATLAB_PATH", os.path.join(ROOT, "install-matlab", "matlab"))
    call = "addpath('%s'); addpath('%s'); n = doctest_matlab(%s%s); exit(double(n > 0))" % (
        path, HERE, ", ".join("'%s'" % f for f in files), ", '-verbose'" if verbose else "")
    env = dict(os.environ)
    if os.environ.get("MATLAB_CMD", "matlab") == "octave":
        cmd = ["octave", "--no-gui", "--no-window-system", "--eval", call]
    else:
        cmd = ["matlab", "-nodisplay", "-nosplash", "-nodesktop", "-batch", call]
        if os.path.exists("/usr/lib/x86_64-linux-gnu/libstdc++.so.6"):  # MATLAB bundles an older one
            env["LD_PRELOAD"] = "/usr/lib/x86_64-linux-gnu/libstdc++.so.6"
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    out = "\n".join(l for l in p.stdout.split("\n") if "import has the same name" not in l
                    and not l.startswith(("[> In ", "In addpath", "In path", "warning: load_path")))
    print(out.strip() if verbose or p.returncode else out.strip().split("\n")[-1])
    return p.returncode == 0


JAVA_MARK = "@@casadi-doctest@@"


def java_examples(text):
    """(source, expected) pairs of a jshell-format block"""
    out = []
    for line in text.split("\n"):
        if line.startswith("jshell> "):
            out.append([line[8:], []])
        elif re.match(r"\s*\.\.\.> ", line) and out and not out[-1][1]:
            out[-1][0] += "\n" + re.sub(r"^\s*\.\.\.> ", "", line)
        elif line.strip() and out:
            out[-1][1].append(line)
    return [(src, "\n".join(want)) for src, want in out]


def run_java(blocks, verbose):
    """Run all blocks in one jshell session, /reset between blocks"""
    path = os.environ.get("CASADI_JAVA_PATH", os.path.join(ROOT, "install", "lib"))
    mark = 'System.out.println("%s")' % JAVA_MARK
    script, examples = [], []
    for name, text in blocks:
        ex = java_examples(text)
        examples.append((name, ex))
        # jshell's startup imports java.util.function.*: org.casadi.Function wins
        script += ["/reset", "import org.casadi.*;", "import org.casadi.Function;", "import java.util.*;", mark]
        for src, _ in ex:
            script += [src, mark]
    script.append("/exit")
    cmd = ["jshell", "-q", "-R-Dcasadi.library.path=" + path, "--class-path", os.path.join(path, "casadi.jar")]
    # stderr (casadi warnings) is not compared, as in Python's doctest
    p = subprocess.run(cmd, input="\n".join(script) + "\n", stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    chunks = [re.sub(r"(?m)^\$\d+ ==> ", "", re.sub(r"^[A-Za-z_]\w* ==> ", "", c.replace("jshell> ", "").strip("\n")))
              for c in p.stdout.split(JAVA_MARK + "\n")]
    checker = Checker()
    flags = doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE
    failed, attempted, k = 0, 0, 0
    for name, ex in examples:
        k += 1  # output of the block preamble
        for src, want in ex:
            got = chunks[k] if k < len(chunks) else "<jshell output ended>"
            k += 1
            attempted += 1
            if not checker.check_output(want + "\n", got + "\n", flags):
                failed += 1
                print("%s\nFailed example:\n    %s\nExpected:\n    %s\nGot:\n    %s\n" % (
                    name, src.replace("\n", "\n    "), want.replace("\n", "\n    "), got.replace("\n", "\n    ")))
            elif verbose:
                print("%s: ok: %s" % (name, src.split("\n")[0]))
    print("java: %d blocks, %d examples, %d failures" % (len(blocks), attempted, failed))
    return failed == 0


def csharp_examples(text):
    """(source, expected) pairs of a csi-format block"""
    out = []
    for line in text.split("\n"):
        if line.startswith("> "):
            out.append([line[2:], []])
        elif line.startswith(". ") and out and not out[-1][1]:
            out[-1][0] += "\n" + line[2:]
        elif line.strip() and out:
            out[-1][1].append(line)
    return [(src, "\n".join(want)) for src, want in out]


def run_csharp(blocks, verbose):
    """Run all blocks in doctest_csharp (Roslyn scripting), a fresh script state per block"""
    import json
    path = os.path.abspath(os.environ.get("CASADI_DOTNET_PATH", os.path.join(ROOT, "install", "casadi")))
    dotnet = os.environ.get("DOTNET", "dotnet")
    tmp = tempfile.mkdtemp()
    env = dict(os.environ, DOTNET_CLI_TELEMETRY_OPTOUT="1", DOTNET_NOLOGO="1")
    p = subprocess.run([dotnet, "build", os.path.join(HERE, "doctest_csharp", "DoctestCsharp.csproj"), "-c", "Release",
                        "-nologo", "-v", "q", "-p:CasadiAssembly=" + os.path.join(path, "CasADi.dll"),
                        "-o", os.path.join(tmp, "bin"), "-p:BaseIntermediateOutputPath=" + os.path.join(tmp, "obj") + "/"],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if p.returncode:
        print(p.stdout)
        return False
    examples = [(name, csharp_examples(text)) for name, text in blocks]
    with open(os.path.join(tmp, "in.json"), "w") as f:
        json.dump([[name, [src for src, _ in ex]] for name, ex in examples], f)
    env["LD_LIBRARY_PATH"] = path + os.pathsep + env.get("LD_LIBRARY_PATH", "")
    env["DYLD_LIBRARY_PATH"] = env["LD_LIBRARY_PATH"]
    env["PATH"] = path + os.pathsep + env["PATH"]
    # stderr (casadi warnings) is not compared, as in Python's doctest
    p = subprocess.run([dotnet, os.path.join(tmp, "bin", "DoctestCsharp.dll"), os.path.join(tmp, "in.json"),
                        os.path.join(tmp, "out.json")], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env,
                       cwd=tmp)  # files the examples write
    if p.returncode:
        print(p.stdout + p.stderr)
        return False
    with open(os.path.join(tmp, "out.json")) as f:
        results = json.load(f)
    checker = Checker()
    flags = doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE
    failed, attempted = 0, 0
    for (name, ex), gots in zip(examples, results):
        for (src, want), got in zip(ex, gots):
            attempted += 1
            got = got.rstrip("\n")
            if not checker.check_output(want + "\n", got + "\n", flags):
                failed += 1
                print("%s\nFailed example:\n    %s\nExpected:\n    %s\nGot:\n    %s\n" % (
                    name, src.replace("\n", "\n    "), want.replace("\n", "\n    "), got.replace("\n", "\n    ")))
            elif verbose:
                print("%s: ok: %s" % (name, src.split("\n")[0]))
    print("csharp: %d blocks, %d examples, %d failures" % (len(blocks), attempted, failed))
    return failed == 0


RUST_MARK = "@@casadi-doctest@@"


def rust_depth(line, depth):
    """bracket depth after a line of Rust code, strings, chars and comments skipped"""
    i, n = 0, len(line)
    while i < n:
        c = line[i]
        if line.startswith("//", i):
            break
        m = re.match(r'r(#*)"', line[i:]) if c == "r" and (i == 0 or not (line[i - 1].isalnum() or line[i - 1] == "_")) else None
        if m:
            end = line.find('"' + m.group(1), i + len(m.group()))
            i = n if end < 0 else end + 1 + len(m.group(1))
            continue
        if c == '"':
            i += 1
            while i < n and line[i] != '"':
                i += 2 if line[i] == "\\" else 1
        elif c == "'":
            m = re.match(r"'(\\.[^']*|[^\\'])'", line[i:])
            if m:
                i += len(m.group()) - 1
        elif c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        i += 1
    return depth


def rust_examples(text):
    """(code lines, expected) pairs of a block: an example ends with the //> lines that follow
    a statement at the top level; //> lines inside braces belong to the enclosing statement"""
    out, code, want, depth = [], [], [], 0
    for i, line in enumerate(text.rstrip("\n").split("\n")):
        t = line.strip()
        if re.match(r"//>( |$)", t):
            want.append(t[4:])
            continue
        if want and depth == 0 and t:
            out.append((code, "\n".join(want)))
            code, want = [], []
        code.append((i, line))
        depth = rust_depth(line, depth)
    if code or want:
        out.append((code, "\n".join(want)))
    return out


RUST_MAIN = r"""#![allow(warnings)]
use casadi as ca;
use casadi::dict;

fn mark(tag: &str) {
    use std::io::Write;
    unsafe { fflush(std::ptr::null_mut()) };
    let mut o = std::io::stdout();
    write!(o, "\n%(mark)s {}\n", tag).unwrap();
    o.flush().unwrap();
}

extern "C" {
    fn fflush(f: *mut std::ffi::c_void) -> i32;
    fn setvbuf(f: *mut std::ffi::c_void, buf: *mut u8, mode: i32, size: usize) -> i32;
    #[cfg_attr(target_os = "macos", link_name = "__stdoutp")]
    static mut stdout: *mut std::ffi::c_void;
}

%(blocks)s
fn main() {
    // casadi prints through C stdio: line-buffered, as Rust's stdout
    #[cfg(not(windows))]
    unsafe { setvbuf(stdout, std::ptr::null_mut(), 1, 0) };
    let blocks: &[fn()] = &[%(names)s];
    for (k, b) in blocks.iter().enumerate() {
        mark(&format!("block {}", k));
        if let Err(e) = ca::catch(b) {
            mark(&format!("panic {}", e.message.replace('\n', " ")));
        }
    }
    mark("done");
}
"""


def rust_crate():
    """(crate dir, cargo target dir, library dirs, environment) of CASADI_RUST_PATH, as test/rust/check.sh"""
    path = os.path.abspath(os.environ.get("CASADI_RUST_PATH", os.path.join(ROOT, "build")))
    env = dict(os.environ)
    if os.path.exists(os.path.join(path, "rust", "Cargo.toml")):
        env["PATH"] = path + os.pathsep + env["PATH"]
        return os.path.join(path, "rust"), os.path.join(path, "rust", "target"), [path], env
    lib, gen = os.path.join(path, "lib"), os.path.join(path, "swig", "rust")
    env.update(CASADI_RUST_GEN=gen, CASADI_LIB=lib, CASADI_PLUGIN_SEARCH_PATH=lib)
    env["LD_LIBRARY_PATH"] = os.pathsep.join([lib, os.path.join(path, "external_projects", "lib")] +
                                             ([env["LD_LIBRARY_PATH"]] if env.get("LD_LIBRARY_PATH") else []))
    return os.path.join(ROOT, "swig", "rust"), os.path.join(gen, "cargo"), [gen, lib], env


def rust_source(examples, skip):
    """main.rs and, per line of it, the (block, source line) it comes from"""
    lines, origin = RUST_MAIN.split("%(blocks)s")[0].split("\n")[:-1], []
    head = len(lines)
    body = []
    for k, (name, ex) in enumerate(examples):
        body.append(("fn b%d() {" % k, (k, None)))
        if k in skip:
            body.append(('    panic!("does not compile");', (k, None)))
        else:
            lineno = int(name.rsplit(":", 1)[1])
            for code, _ in ex:
                body += [("    " + line, (k, lineno + 1 + i)) for i, line in code]
                body.append(('    mark("end");', (k, None)))
        body.append(("}", (k, None)))
    text = RUST_MAIN % {"mark": RUST_MARK, "blocks": "\n".join(l for l, _ in body),
                        "names": ", ".join("b%d" % k for k in range(len(examples)))}
    origin = [None] * head + [o for _, o in body]
    return text, origin


def run_rust(blocks, verbose):
    """Compile all blocks into one cargo crate in a scratch directory and run it"""
    import json
    crate, target, libs, env = rust_crate()
    tmp = tempfile.mkdtemp()
    os.makedirs(os.path.join(tmp, "src"))
    with open(os.path.join(tmp, "build.rs"), "w") as f:  # the casadi crate's rpath does not reach dependents
        f.write("fn main() {\n    if std::env::var(\"CARGO_CFG_TARGET_OS\").unwrap() != \"windows\" {\n%s    }\n}\n" % "".join(
            '        println!("cargo:rustc-link-arg=-Wl,-rpath,{}", %s);\n' % json.dumps(l) for l in libs))
    with open(os.path.join(tmp, "Cargo.toml"), "w") as f:
        f.write('[package]\nname = "casadi_doctest"\nversion = "0.0.0"\nedition = "2021"\n\n'
                '[dependencies]\ncasadi = { path = %s }\n\n[workspace]\n' % json.dumps(crate))
    target = env.setdefault("CARGO_TARGET_DIR", target)
    examples = [(name, rust_examples(text)) for name, text in blocks]
    skip, errors = set(), {}
    while True:
        text, origin = rust_source(examples, skip)
        with open(os.path.join(tmp, "src", "main.rs"), "w") as f:
            f.write(text)
        p = subprocess.run(["cargo", "build", "--quiet", "--message-format=json"], cwd=tmp, env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        if p.returncode == 0:
            break
        new = set()
        for l in p.stdout.split("\n"):
            msg = json.loads(l).get("message", {}) if l.startswith("{") else {}
            if msg.get("level") != "error":
                continue
            spans = [s for s in msg["spans"] if s["file_name"].endswith("main.rs") and s["is_primary"]]
            where = [origin[s["line_start"] - 1] for s in spans if s["line_start"] <= len(origin)]
            where = [w for w in where if w]
            if not where:
                if not spans:
                    continue
                print(msg["rendered"])
                return False
            k, n = where[0]
            path = examples[k][0].rsplit(":", 1)[0]
            errors.setdefault(k, []).append("%s:%s: %s" % (path, n or "?", msg["rendered"].split("\n")[0]))
            new.add(k)
        if not new:
            print(p.stdout[-4000:] + p.stderr[-4000:])
            return False
        skip |= new
    # stderr (casadi warnings, panic messages) is not compared, as in Python's doctest
    exe = os.path.join(target, "debug", "casadi_doctest" + (".exe" if os.name == "nt" else ""))
    p = subprocess.run([exe], cwd=tmp, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    got = {}  # block -> list of example outputs
    cur, buf = None, []
    for line in p.stdout.split("\n"):
        if not line.startswith(RUST_MARK + " "):
            buf.append(line)
            continue
        tag = line[len(RUST_MARK) + 1:]
        out = "\n".join(buf).strip("\n")
        buf = []
        if tag.startswith("block "):
            cur = got.setdefault(int(tag[6:]), [])
        elif tag == "end":
            cur.append(out)
        elif tag.startswith("panic "):
            cur.append(("panic", out, tag[6:]))
    checker = Checker()
    flags = doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE
    failed, attempted = 0, 0
    for k, (name, ex) in enumerate(examples):
        outs = got.get(k, [])
        for j, (code, want) in enumerate(ex):
            attempted += 1
            src = "\n".join(l for _, l in code).strip("\n")
            stop = True
            if k in errors:
                g = "does not compile:\n" + "\n".join(errors[k])
            elif j >= len(outs):
                g = "<not run>"
            elif isinstance(outs[j], tuple):
                g = (outs[j][1] + "\n" if outs[j][1] else "") + "panicked: " + outs[j][2]
            else:
                g, stop = outs[j], False
                if checker.check_output(want + "\n", g + "\n", flags):
                    if verbose:
                        print("%s: ok: %s" % (name, src.split("\n")[0]))
                    continue
            failed += 1
            print("%s\nFailed example:\n    %s\nExpected:\n    %s\nGot:\n    %s\n" % (
                name, src.replace("\n", "\n    "), want.replace("\n", "\n    "), g.replace("\n", "\n    ")))
            if stop:  # the rest of the block did not run
                failed += len(ex) - j - 1
                attempted += len(ex) - j - 1
                break
    if not p.stdout.rstrip().endswith(RUST_MARK + " done"):
        print("rust: the doctest program died: %s" % p.stderr[-2000:])
        failed += 1
    print("rust: %d blocks, %d examples, %d failures" % (len(blocks), attempted, failed))
    return failed == 0


def haskell_examples(text):
    """(source, expected output) pairs of a block in GHCi doctest format: >>> lines, ... continuations"""
    ex, src, want = [], None, []
    for line in text.rstrip("\n").split("\n"):
        if line.startswith(">>> "):
            if src is not None:
                ex.append((src, "\n".join(want)))
            src, want = line[4:], []
        elif line.startswith("... ") and src is not None and not want:
            src += "\n" + line[4:]
        elif src is not None:
            want.append(line)
    if src is not None:
        ex.append((src, "\n".join(want)))
    return ex


def haskell_paths():
    """(module sources, wrapper library) of CASADI_HASKELL_PATH: a build dir or an unpacked zip"""
    path = os.path.abspath(os.environ.get("CASADI_HASKELL_PATH", os.path.join(ROOT, "build")))
    lib = "libcasadi_haskell_wrap." + ("dylib" if sys.platform == "darwin" else "so")
    if os.path.isdir(os.path.join(path, "haskell", "src")):
        return os.path.join(path, "haskell", "src"), os.path.join(path, lib), {}
    gen = os.path.join(path, "swig", "haskell")
    return os.path.join(gen, "gen"), os.path.join(gen, lib), {"CASADI_PLUGIN_SEARCH_PATH": os.path.join(path, "lib")}


def run_haskell(blocks, verbose):
    """Run all blocks in one GHCi session over the generated modules, each class module imported
    qualified under its own name, the top module as C"""
    gen, lib, extra = haskell_paths()
    obj = os.environ.get("CASADI_HASKELL_OBJ") or tempfile.mkdtemp()
    mods = sorted(f[:-3] for f in os.listdir(os.path.join(gen, "Casadi")) if f.endswith(".hs") and f != "Internal.hs")
    impls = sorted(d for d in os.listdir(os.path.join(gen, "Casadi")) if os.path.isfile(os.path.join(gen, "Casadi", d, "Impl.hs")))
    lines = [":set -XFlexibleContexts", ":load Casadi " + " ".join("Casadi." + m for m in mods) + "".join(" Casadi.%s.Impl" % d for d in impls),
             ":module Prelude", "import qualified Casadi as C", "import qualified Data.Map.Strict as Map",
             "import Casadi ((!), (!.), (.<=), (.>=), (.<), (.>), (.==), (./=), (*^), (^*), DM, SX, MX, Sparsity, Function)"]
    lines += ["import qualified Casadi.%s as %s" % (m, m) for m in mods]
    lines += ["import qualified Casadi.%s.Impl as %sImpl" % (d, d) for d in impls]
    examples = [(name, haskell_examples(text)) for name, text in blocks]
    for b, (name, ex) in enumerate(examples):
        for e, (src, _) in enumerate(ex):
            lines.append('putStrLn "@@doctest %d %d@@"' % (b, e))
            lines += [":{"] + src.split("\n") + [":}"] if "\n" in src else [src]
    lines.append('putStrLn "@@doctest end@@"')
    tmp = tempfile.mkdtemp()
    with open(os.path.join(tmp, "doctest.ghci"), "w") as f:
        f.write("\n".join(lines) + "\n")
    env = dict(os.environ, CASADI_HASKELL_LIB=lib, **extra)
    with open(os.path.join(tmp, "doctest.ghci")) as script:
        p = subprocess.run([os.environ.get("GHC", "ghc"), "--interactive", "-v0", "-ignore-dot-ghci", "-i" + gen,
                            "-hidir", obj, "-odir", obj], stdin=script,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env, cwd=tmp)
    pieces = re.split(r"@@doctest (\d+ \d+|end)@@\n?", p.stdout)
    gots, preamble = {}, pieces[0]
    for k in range(1, len(pieces) - 1, 2):
        if pieces[k] != "end":
            gots[tuple(int(x) for x in pieces[k].split())] = pieces[k + 1]
    if preamble.strip():
        print("haskell: GHCi preamble output:\n" + preamble)
    checker = Checker()
    flags = doctest.ELLIPSIS | doctest.NORMALIZE_WHITESPACE
    failed, attempted = 0, 0
    for b, (name, ex) in enumerate(examples):
        for e, (src, want) in enumerate(ex):
            attempted += 1
            got = gots.get((b, e), "<no output: GHCi stopped>").rstrip("\n")
            if not checker.check_output(want + "\n", got + "\n", flags):
                failed += 1
                print("%s\nFailed example:\n    %s\nExpected:\n    %s\nGot:\n    %s\n" % (
                    name, src.replace("\n", "\n    "), want.replace("\n", "\n    "), got.replace("\n", "\n    ")))
            elif verbose:
                print("%s: ok: %s" % (name, src.split("\n")[0]))
    print("haskell: %d blocks, %d examples, %d failures" % (len(blocks), attempted, failed))
    return failed == 0


def run(paths, langs, verbose=False):
    by_lang = {}
    for path in paths:
        for src, lineno, lang, text in collect(path):
            name = os.path.relpath(src, ROOT) if os.path.abspath(src).startswith(ROOT) else src
            by_lang.setdefault(lang, []).append(("%s:%d" % (name, lineno), text))
    ok = True
    for lang in sorted(by_lang):
        if "all" not in langs and lang not in langs:
            print("%s: %d blocks skipped (use --lang %s)" % (lang, len(by_lang[lang]), lang))
            continue
        if lang == "python":
            ok &= run_python(by_lang[lang], verbose)
        elif lang in ("julia", "javascript"):
            ok &= run_external(lang, by_lang[lang], verbose)
        elif lang == "java":
            ok &= run_java(by_lang[lang], verbose)
        elif lang == "csharp":
            ok &= run_csharp(by_lang[lang], verbose)
        elif lang == "rust":
            ok &= run_rust(by_lang[lang], verbose)
        elif lang == "haskell":
            ok &= run_haskell(by_lang[lang], verbose)
        elif lang == "matlab":
            files = sorted({name.rsplit(":", 1)[0] for name, _ in by_lang[lang]})
            ok &= run_matlab([f if os.path.isabs(f) else os.path.join(ROOT, f) for f in files], verbose)
        else:
            raise ValueError("unknown doctest language %r" % lang)
    if not by_lang:
        print("doctest_headers: no blocks found")
    return ok


if __name__ == "__main__":
    args = sys.argv[1:]
    verbose = "--verbose" in args
    langs = ["python"]
    if "--lang" in args:
        i = args.index("--lang")
        langs = args[i + 1].split(",")
        del args[i:i + 2]
    args = [a for a in args if not a.startswith("--")]
    if not args:
        for dirpath, dirnames, files in os.walk(os.path.join(ROOT, "casadi")):
            dirnames[:] = [d for d in dirnames if d != "include"]  # installed copies of the headers
            args += [os.path.join(dirpath, f) for f in files if f.endswith(".hpp")]
    sys.exit(0 if run(sorted(args), langs, verbose) else 1)
