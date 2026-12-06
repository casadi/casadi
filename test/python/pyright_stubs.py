#
#     This file is part of CasADi.
#
#     CasADi -- A symbolic framework for dynamic optimization.
#     Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
#                             KU Leuven. All rights reserved.
#     Copyright (C) 2011-2014 Greg Horn
#
#     CasADi is free software; you can redistribute it and/or
#     modify it under the terms of the GNU Lesser General Public
#     License as published by the Free Software Foundation; either
#     version 3 of the License, or (at your option) any later version.
#
#     CasADi is distributed in the hope that it will be useful,
#     but WITHOUT ANY WARRANTY; without even the implied warranty of
#     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
#     Lesser General Public License for more details.
#
#     You should have received a copy of the GNU Lesser General Public
#     License along with CasADi; if not, write to the Free Software
#     Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
#
#
from __future__ import print_function  # `print(..., file=...)` below requires this under Py2

import json
import os
import shutil
import subprocess
import sys
import tempfile
import textwrap
import unittest

import casadi
from helpers import casadiTestCase, memory_heavy

_PY310 = sys.version_info >= (3, 10)


# Error budget for the full-suite pyright run (test_pyright_suite).
# Ratchet DOWN as stub quality improves; never raise it silently.
PYRIGHT_ERROR_BUDGET = 0


# Overload sets of casadi.pyi that pyright still reports as overlapping with
# different return types (test_pyright_stub_overlap), by reason.  An argument
# typed as a union picks the widest overload of these instead of one per
# member.  Do not add to this; a new set means the emitter lost an overload
# family (see %stub_typevar in swig/casadi.i).
OVERLAP_KNOWN = {
    # The result follows the symbolic element, wherever it is in the list:
    # an element type cannot say "at least one".
    "list": """
        vcat hcat dcat vvcat _vertcat _horzcat _diagcat _veccat blockcat mtimes
        conditional cse dplesol extract extract_parametric forward reverse
        separate_linear shared substitute substitute_inplace transform
        dae_map_semi_expl dae_reduce_index MX.join_primitives DM.call SX.call
        Function.call Function.convert_in Function.convert_out""".split(),
    # Same, for *args and **kwargs.  Only the first argument decides.
    "varargs": "vertcat horzcat diagcat veccat Function.__call__".split(),
    # A str is a Sequence[str].
    "str": """
        DaeBuilder.attribute DaeBuilder.der DaeBuilder.pre DaeBuilder.min
        DaeBuilder.max DaeBuilder.nominal""".split(),
    # Anything that is not an SX or MX.
    "fallback": ["ArrayInterface.__new__"],
}
# Number of such reports.  Ratchet DOWN; never raise it silently.
PYRIGHT_OVERLAP_BUDGET = 151


def _have_pyright():
  return shutil.which("pyright") is not None


def _search_path():
  """Directory to hand a type checker so it finds an uninstalled casadi, or
  None when casadi sits in the interpreter's site-packages."""
  import sysconfig
  parent = os.path.realpath(os.path.dirname(_casadi_package_dir()))
  site = {os.path.realpath(sysconfig.get_paths()[k]) for k in ("purelib", "platlib")}
  return None if parent in site else parent


def _casadi_package_dir():
  return os.path.dirname(os.path.abspath(casadi.__file__))


import re
import tokenize


# Match `# expect-error` optionally followed by `: rule1, rule2, ...`.
# Rule names are reportXxxxx identifiers.  Anchoring the rule list to
# start with an identifier character rejects placeholder text like
# `# expect-error: <rule1>,<rule2>` (the angle brackets aren't valid).
_EXPECT_ERROR_RE = re.compile(
    r"^\s*expect-error\b(?:\s*:\s*([A-Za-z_][A-Za-z_0-9, ]*))?\s*$"
)


def _scan_expect_errors(tracked_files):
  """Walk tracked .py files; return {(realpath, line_1based): set(rule)}.

  A sentinel comment `# expect-error: <rule1>,<rule2>` on a Python
  line asserts that pyright SHOULD report at least one diagnostic on
  that line whose `rule` is one of the listed rules.  An empty rule
  list (`# expect-error`) accepts any rule.

  The sentinel converts what would otherwise be a `# pyright: ignore`
  suppression into an explicit positive test: if the stubs become too
  permissive and the previously-rejected expression now type-checks,
  the test fails instead of silently passing.

  Uses Python's tokenize module so the scanner only sees COMMENT
  tokens, not text inside docstrings / regex source strings that
  happen to mention the sentinel syntax.
  """
  sentinels = {}
  for f in tracked_files:
    if not f.endswith(".py"):
      continue
    try:
      with open(f, "rb") as fh:
        tokens = list(tokenize.tokenize(fh.readline))
    except (OSError, tokenize.TokenError, SyntaxError):
      continue
    for tok in tokens:
      if tok.type != tokenize.COMMENT:
        continue
      # tok.string includes the leading `#`; strip it before matching.
      body = tok.string.lstrip("#")
      m = _EXPECT_ERROR_RE.match(body)
      if m is None:
        continue
      raw = (m.group(1) or "").strip()
      rules = set()
      for r in raw.split(","):
        r = r.strip()
        if re.match(r"^[A-Za-z_][A-Za-z_0-9]*$", r):
          rules.add(r)
      try:
        key = (os.path.realpath(f), tok.start[0])
      except OSError:
        continue
      sentinels[key] = rules
  return sentinels


def _index_error_diagnostics(diagnostics):
  """Group error-severity pyright diagnostics by (realpath, line_1based)
  -> list of raw diagnostic dicts.  Pyright line numbers are 0-based;
  we normalise to 1-based to match grep / editor conventions."""
  idx = {}
  for d in diagnostics:
    if d.get("severity") != "error":
      continue
    f = d.get("file") or ""
    line0 = d.get("range", {}).get("start", {}).get("line")
    if not f or line0 is None:
      continue
    try:
      key = (os.path.realpath(f), int(line0) + 1)
    except OSError:
      continue
    idx.setdefault(key, []).append(d)
  return idx


def _tracked_files_in(directory):
  """Set of realpath()'d files tracked by git under `directory`.
  Returns None if git is unavailable or `directory` is not inside a
  git working tree (CI clean checkouts, source-tarball builds)."""
  try:
    root = subprocess.check_output(
        ["git", "rev-parse", "--show-toplevel"],
        cwd=directory, text=True, stderr=subprocess.DEVNULL,
    ).strip()
    listing = subprocess.check_output(
        ["git", "ls-files", "--full-name", "--", directory],
        cwd=root, text=True, stderr=subprocess.DEVNULL,
    )
  except (OSError, subprocess.CalledProcessError):
    return None
  out = set()
  for rel in listing.splitlines():
    rel = rel.strip()
    if not rel:
      continue
    try:
      out.add(os.path.realpath(os.path.join(root, rel)))
    except OSError:
      pass
  return out


SMOKE_SRC = textwrap.dedent(
    """
    # assert_type arrived in typing in Py3.11; typing_extensions
    # backports it.  Using that unconditionally keeps the smoke test
    # portable across all supported Python targets.
    from typing_extensions import assert_type

    import casadi as ca

    x = ca.MX.sym("x")
    y = ca.sin(x)
    assert_type(x, ca.MX)
    assert_type(y, ca.MX)
    assert_type(ca.vertcat(x, y), ca.MX)

    sx = ca.SX.sym("sx")
    assert_type(ca.gradient(ca.dot(sx, sx), sx), ca.SX)

    dense = ca.DM.eye(3)
    assert_type(dense, ca.DM)
    assert_type(ca.mtimes(dense, dense), ca.DM)

    f = ca.Function("f", [x], [y])
    assert_type(f, ca.Function)

    solver = ca.nlpsol("solver", "ipopt", {"x": x, "f": y}, {})
    assert_type(solver, ca.Function)

    opti = ca.Opti()
    decision = opti.variable()
    assert_type(decision, ca.MX)
    assert_type(opti.solve(), ca.OptiSol)

    # A list or dict that holds a generic value next to plain numbers
    # (issue #4493).  ty and pyrefly cannot follow this one.
    from typing import TypeVar
    M = TypeVar("M", ca.MX, ca.DM)
    def mixed(F: ca.Function, x: M) -> M:
        return F.call([x, 0])[0] + F.call({"x": x, "p": 0})["f"] + ca.mtimes([x, 2, x])
    """
)

# Expressions that MUST be rejected by the stubs.  Each entry is a
# single-line Python snippet.  The negative-smoke test wraps each in
# `reveal_type(EXPR)` and asserts pyright reports at least one error on
# that line.  Used to guard against stub regressions that silently
# accept meaningless casadi calls.
NEGATIVE_CASES = [
    # Mixing symbolic types at the operator level is a runtime error in
    # casadi (to_ptr<MX>(SX) / to_ptr<SX>(MX) fail); stubs must reject it.
    "ca.MX.sym('x') + ca.SX.sym('y')",
    "ca.SX.sym('x') + ca.MX.sym('y')",
    "ca.MX.sym('x') * ca.SX.sym('y')",
    "ca.MX.sym('x') - ca.SX.sym('y')",
    # Same for the free functions, generic overloads included (issue #4493).
    "ca.fmax(ca.MX.sym('x'), ca.SX.sym('y'))",
    "ca.vertcat(ca.MX.sym('x'), ca.SX.sym('y'))",
    "ca.mtimes(ca.SX.sym('x'), ca.MX.sym('y'))",
    "ca.Function('f', [ca.MX.sym('x')], [])(ca.MX.sym('x'), ca.SX.sym('y'))",
    "ca.sin('a')",
]


@unittest.skipUnless(_PY310, "pyright_stubs requires Python 3.10+ (pyright itself does not support Python 2)")
class TypingTests(casadiTestCase):

  def test_stubs_installed(self):
    """Generated stub files are present next to the package."""
    pkg = _casadi_package_dir()
    for f in ("casadi.pyi", "__init__.pyi", "py.typed"):
      path = os.path.join(pkg, f)
      self.assertTrue(
          os.path.exists(path),
          "expected stub file %s missing; is -stubs enabled in the SWIG invocation?"
          % path,
      )

  # Diagnostics that mean the stub TEXT is broken, as opposed to a deliberate
  # typing trade-off: a name that can never resolve, or an annotation that
  # isn't a type expression at all.  Kept deliberately narrow so the gate
  # stays stable across pyright releases.
  STUB_FATAL_RULES = (
      "reportUndefinedVariable",     # `_IM = IM | ...` when no IM class is generated
      "reportInvalidTypeForm",       # `-> [int]`: a doc token left unsubstituted
      "reportGeneralTypeIssues",
      "reportAttributeAccessIssue",
      "reportRedeclaration",
  )

  def _pyright_on_stub(self):
    """pyright's diagnostics on casadi.pyi itself, and the text checked.

    The shipped stub carries a file-level `# pyright:` pragma that hides the
    remaining overlap/override reports from anyone opening it; check a copy
    without it.
    """
    if not _have_pyright():
      self.skipTest("pyright not installed")
    pyi = os.path.join(_casadi_package_dir(), "casadi.pyi")
    if not os.path.exists(pyi):
      self.skipTest("casadi.pyi not installed; stubs are disabled in this build")
    env = os.environ.copy()
    with open(pyi) as fh:
      stripped = "".join(l for l in fh if not l.startswith("# pyright:"))
    with tempfile.TemporaryDirectory() as td:
      pkg = os.path.join(td, "casadi")
      os.mkdir(pkg)
      for f in ("__init__.pyi", "py.typed"):
        shutil.copy(os.path.join(_casadi_package_dir(), f), pkg)
      copy = os.path.join(pkg, "casadi.pyi")
      with open(copy, "w") as fh:
        fh.write(stripped)
      env["PYTHONPATH"] = td
      result = subprocess.run(
          ["pyright", "--outputjson", copy],
          capture_output=True, text=True, env=env,
      )
    try:
      diagnostics = json.loads(result.stdout).get("generalDiagnostics", [])
    except ValueError as e:
      self.fail("could not parse pyright output: %s\n%s" % (e, result.stdout[:2000]))
    return diagnostics, stripped.split("\n")

  def test_pyright_stub_itself(self):
    """pyright must find no structural defect in casadi.pyi itself.

    test_pyright_suite only counts diagnostics in tracked *test* files, so
    anything wrong inside casadi.pyi is invisible to it -- and a broken
    annotation is silent at the call site too, because the result just
    degrades to Unknown.  That blind spot shipped `-> [int]` and an
    undefined `IM` in 3.8 (issues #4390, #4391).  So check the stub
    directly.

    Rules NOT in STUB_FATAL_RULES are excluded on purpose:
      reportOverlappingOverload       has its own test, test_pyright_stub_overlap
      reportIncompatibleMethodOverride  __eq__/__ne__ return DM/SX/MX
                                        elementwise, not bool
      reportInconsistentOverload      single-@overload __getitem__/__setitem__
    """
    diagnostics, _ = self._pyright_on_stub()
    # A dead overload ("will never be used") is a real defect: the emitter
    # sorted a wider signature (Any, Sequence[str] vs str) ahead of a
    # narrower one, so calls resolve to the wrong return type.
    offenders = [
        "line %d %s: %s" % (d["range"]["start"]["line"] + 1, d.get("rule"),
                            d.get("message", "").splitlines()[0])
        for d in diagnostics
        if d.get("severity") == "error" and (
            d.get("rule") in self.STUB_FATAL_RULES
            or "will never be used" in d.get("message", ""))
    ]
    self.assertEqual(
        offenders, [],
        "casadi.pyi is structurally broken -- a name does not resolve, or an "
        "annotation is not a type.  This usually means a typemap is missing "
        "pystub_in=/pystub_out=, or an alias references a class SWIG never "
        "generates.  Offenders:\n  " + "\n  ".join(offenders))

  def test_pyright_stub_overlap(self):
    """Overloads that return different types do not share arguments.

    A type checker tries each overload with the argument types as written,
    and splits a union only when none accepts it whole.  Where `sin(x: _MX)
    -> MX` also takes a DM, `sin(x)` for `x: DM | MX` (or a TypeVar over
    both) is typed MX (issue #4493).  pyright reports exactly that shape as
    an overlapping overload, so count its reports: none outside the sets in
    OVERLAP_KNOWN, and no more than PYRIGHT_OVERLAP_BUDGET in all.
    """
    diagnostics, lines = self._pyright_on_stub()
    known = {name: why for why, names in OVERLAP_KNOWN.items() for name in names}
    count, sets = 0, {}
    for d in diagnostics:
      m = re.search(r'for "(\w+)" overlaps overload', d.get("message", ""))
      if d.get("rule") != "reportOverlappingOverload" or m is None:
        continue
      count += 1
      # Qualify a method by its class: the last `class` line above it.
      line = d["range"]["start"]["line"]
      name = m.group(1)
      if lines[line].startswith(" "):
        while not lines[line].startswith("class "):
          line -= 1
        name = lines[line][len("class "):].split("(")[0].rstrip(":") + "." + name
      sets[name] = sets.get(name, 0) + 1
    report = "overlapping overloads in casadi.pyi: %d reports in %d sets (%s)" % (
        count, len(sets), ", ".join(
            "%s %d" % (why, sum(1 for n in sets if known.get(n) == why))
            for why in OVERLAP_KNOWN))
    print(report, file=sys.stderr)
    new = sorted(n for n in sets if n not in known)
    self.assertEqual(
        new, [],
        "these overload sets take the same arguments for different return "
        "types, so a union or TypeVar argument gets the widest of them.  "
        "Either the emitter no longer recognises the set as one generic "
        "function, or a hand-written %%stub_overload_* set lists the same "
        "type twice.  %s" % report)
    self.assertLessEqual(
        count, PYRIGHT_OVERLAP_BUDGET,
        "overlap reports regressed: %d > budget %d.  %s" % (count, PYRIGHT_OVERLAP_BUDGET, report))
    if count < PYRIGHT_OVERLAP_BUDGET:
      print(
          "overlap count improved: %d < budget %d -- consider lowering "
          "PYRIGHT_OVERLAP_BUDGET in %s" % (count, PYRIGHT_OVERLAP_BUDGET, os.path.basename(__file__)),
          file=sys.stderr)

  def _check_probe(self, tool, args):
    """Run another type checker on mypy_probe.py; it must report nothing."""
    exe = shutil.which(tool)
    if exe is None:
      self.skipTest("%s not installed" % tool)
    here = os.path.dirname(os.path.abspath(__file__))
    result = subprocess.run(
        [exe] + args + [os.path.join(here, "mypy_probe.py")],
        capture_output=True, text=True, cwd=here)
    self.assertEqual(
        result.returncode, 0,
        "%s rejects mypy_probe.py against the installed stubs:\n%s\n%s"
        % (tool, result.stdout[-4000:], result.stderr[-2000:]))

  # pyright and mypy each have a way of their own to check a function that is
  # generic over DM/MX; ty and pyrefly follow the typing spec to the letter
  # and need the generic overloads.  So they are the ones that notice when a
  # function loses them.
  def test_ty_probe(self):
    """ty accepts mypy_probe.py, the generic code of issue #4493 included."""
    extra = _search_path()
    self._check_probe("ty", ["check", "--python", sys.executable, "--output-format", "concise"]
                      + (["--extra-search-path", extra] if extra else []))

  def test_pyrefly_probe(self):
    """pyrefly accepts mypy_probe.py, the generic code of issue #4493 included."""
    extra = _search_path()
    self._check_probe("pyrefly", ["check", "--preset", "default", "--python-interpreter-path", sys.executable]
                      + (["--search-path", extra] if extra else []))

  # stubtest cross-checks the stub against the *runtime* module: every
  # stub symbol must exist at runtime and vice versa, with compatible
  # signatures and defaults.  It is how typeshed, numpy and scipy-stubs
  # keep stubs honest, and the guard against `%pythoncode` additions that
  # never got a %stub_* line.  The one message dropped below is SWIG's
  # `def f(self, *args)` shadow convention on zero-argument methods, where
  # the stub's exact arity is the more precise contract.
  STUBTEST_BENIGN = 'stub does not have *args parameter "args"'

  def test_stubtest(self):
    """mypy.stubtest agrees the stub matches the runtime module."""
    import importlib.util
    if importlib.util.find_spec("mypy") is None:
      self.skipTest("mypy not installed")
    here = os.path.dirname(os.path.abspath(__file__))
    env = os.environ.copy()
    # mypy does not read PYTHONPATH; make an uninstalled build resolvable.
    env.setdefault("MYPYPATH", os.path.dirname(_casadi_package_dir()))
    result = subprocess.run(
        [sys.executable, "-m", "mypy.stubtest", "casadi", "--concise",
         "--mypy-config-file", os.path.join(here, "stubtest_mypy.ini"),
         "--allowlist", os.path.join(here, "stubtest_allowlist.txt"),
         "--ignore-unused-allowlist"],
        capture_output=True, text=True, env=env,
    )
    # rc 0 = clean, 1 = findings (always: the benign class), else a crash.
    self.assertIn(result.returncode, (0, 1),
                  "stubtest did not run:\n" + result.stderr[-2000:])
    offenders = [l for l in result.stdout.splitlines()
                 if l.strip() and self.STUBTEST_BENIGN not in l]
    self.assertEqual(
        offenders, [],
        "casadi.pyi disagrees with the runtime module.  A `%pythoncode` "
        "addition without a %stub_* line, a renamed parameter, or a "
        "read-only property declared as a plain attribute.  Genuine "
        "internals go in stubtest_allowlist.txt.  Offenders:\n  "
        + "\n  ".join(offenders) + "\nstderr:\n" + result.stderr[-2000:])

  def test_stub_constant_values(self):
    """Every literal constant in the stub equals the runtime value.

    The emitter settles enumerator values from the parser (`OP_ADD = 1`);
    stubtest checks only the type, so a wrong value would ship silently.
    """
    import ast
    pyi = os.path.join(_casadi_package_dir(), "casadi.pyi")
    if not os.path.exists(pyi):
      self.skipTest("casadi.pyi not installed; stubs are disabled in this build")
    with open(pyi) as fh:
      tree = ast.parse(fh.read())
    checked, wrong = 0, []
    for node in tree.body:
      if not (isinstance(node, ast.AnnAssign) and isinstance(node.target, ast.Name)
              and isinstance(node.value, ast.Constant)
              and isinstance(node.value.value, (int, float))
              and not isinstance(node.value.value, bool)):
        continue
      checked += 1
      runtime = getattr(casadi, node.target.id, None)
      if runtime != node.value.value:
        wrong.append("%s: stub %r, runtime %r" % (node.target.id, node.value.value, runtime))
    self.assertGreater(checked, 50, "expected the stub to carry enumerator values")
    self.assertEqual(wrong, [], "stub constants disagree with the runtime:\n  " + "\n  ".join(wrong))

  def test_no_star_import_of_helpers(self):
    """No tracked test module may do `from helpers import *`.

    helpers.py has a module-level `import casadi as ca`, so a star
    import re-binds `ca` to that re-exported module symbol.  pyright
    >= 1.1.411 resolves the whole `ca.*` surface to Unknown behind such
    a binding, which silently disables every stub check in this file --
    test_pyright_suite then passes at budget 0 while verifying nothing.
    Import the names each module actually uses instead.
    """
    test_dir = os.path.dirname(os.path.abspath(__file__))
    tracked = _tracked_files_in(test_dir)
    if tracked is None:
      self.skipTest("not a git working tree; cannot enumerate tracked files")
    offenders = []
    for path in sorted(tracked):
      if not path.endswith(".py"):
        continue
      try:
        with open(path) as fh:
          src = fh.read()
      except OSError:
        continue
      for i, line in enumerate(src.splitlines(), start=1):
        if line.strip() == "from helpers import *":
          offenders.append("%s:%d" % (os.path.basename(path), i))
    self.assertEqual(
        offenders, [],
        "star-importing helpers blinds pyright to the casadi stubs; "
        "list the needed names explicitly instead.  Offenders: %s"
        % ", ".join(offenders),
    )

  def test_pyright_smoke(self):
    """pyright accepts a curated smoke script against the installed stubs."""
    if not _have_pyright():
      self.skipTest("pyright not installed")
    with tempfile.TemporaryDirectory() as td:
      src = os.path.join(td, "smoke.py")
      with open(src, "w") as fh:
        fh.write(SMOKE_SRC)
      # Point pyright at the installed casadi package so it uses our stubs.
      env = os.environ.copy()
      env.setdefault("PYTHONPATH", os.path.dirname(_casadi_package_dir()))
      # Let pyright use the running interpreter's version (so the same
      # test suite exercises Py3.9/3.10/.../3.13 stubs end-to-end).
      result = subprocess.run(
          ["pyright", src],
          capture_output=True, text=True, env=env,
      )
      self.assertEqual(
          result.returncode, 0,
          "pyright smoke failed:\nstdout:\n%s\nstderr:\n%s"
          % (result.stdout, result.stderr),
      )

  def test_pyright_negative(self):
    """Expressions in NEGATIVE_CASES must each be rejected by pyright.

    Guards against stubs silently accepting known-bad patterns (e.g.
    mixing MX with SX) after a future stub refactor widens a union too
    far.  The test builds one file with each case on its own line,
    then asserts pyright reports an error on exactly those lines.
    """
    if not _have_pyright():
      self.skipTest("pyright not installed")
    with tempfile.TemporaryDirectory() as td:
      src = os.path.join(td, "negatives.py")
      lines = ["import casadi as ca"]
      for case in NEGATIVE_CASES:
        lines.append("_ = " + case)
      with open(src, "w") as fh:
        fh.write("\n".join(lines) + "\n")
      env = os.environ.copy()
      env.setdefault("PYTHONPATH", os.path.dirname(_casadi_package_dir()))
      result = subprocess.run(
          ["pyright", "--outputjson", src],
          capture_output=True, text=True, env=env,
      )
      try:
        diagnostics = json.loads(result.stdout).get("generalDiagnostics", [])
      except ValueError as e:
        self.fail("could not parse pyright output: %s\n%s" % (e, result.stdout[:2000]))
      # Map error-bearing lines.  Line numbers are 0-based in pyright's
      # JSON; our cases start on line index 1 (after the import).
      error_lines = {
          d["range"]["start"]["line"]
          for d in diagnostics if d.get("severity") == "error"
      }
      for idx, case in enumerate(NEGATIVE_CASES, start=1):
        self.assertIn(
            idx, error_lines,
            "stubs silently accept '%s' -- expected pyright to reject it.\n"
            "Full pyright stdout:\n%s" % (case, result.stdout[:2000]),
        )

  @memory_heavy()
  def test_pyright_suite(self):
    """pyright on the full python test suite stays within the error budget."""
    if not _have_pyright():
      self.skipTest("pyright not installed")
    if not _PY310:
      self.skipTest("PYRIGHT_ERROR_BUDGET is calibrated against Py3.10+ typeshed")
    env = os.environ.copy()
    env.setdefault("PYTHONPATH", os.path.dirname(_casadi_package_dir()))
    test_dir = os.path.dirname(os.path.abspath(__file__))
    # Run from the test dir so sibling imports ("from helpers import *",
    # "import mx", etc.) resolve; otherwise pyright reports ~700 spurious
    # reportMissingImports/reportUndefinedVariable diagnostics.
    result = subprocess.run(
        ["pyright", "--outputjson", "."],
        capture_output=True, text=True, env=env, cwd=test_dir,
    )
    try:
      diagnostics = json.loads(result.stdout).get("generalDiagnostics", [])
    except (ValueError, KeyError) as e:
      self.fail(
          "could not parse pyright --outputjson: %s\nstdout:\n%s\nstderr:\n%s"
          % (e, result.stdout[:2000], result.stderr[:2000])
      )

    # Count errors ONLY in git-tracked files.  Locally-developers' clutter
    # under test/python/ (debug_*.py scripts, scratch numpy_experiments
    # variants, etc.) would otherwise bust the budget for no good reason
    # -- CI never sees those files because they're not committed.
    tracked = _tracked_files_in(test_dir)
    def _in_tracked(d):
      if tracked is None:
        return True   # couldn't enumerate; be inclusive
      f = d.get("file") or ""
      try:
        return os.path.realpath(f) in tracked
      except OSError:
        return False
    # `# expect-error: <rule>` sentinels mark intentional negative type
    # tests: the diagnostic on that line is expected.  Drop those from
    # the budget count; the separate test_pyright_expect_error_sentinels
    # test verifies they actually fired.
    sentinel_keys = set(
        _scan_expect_errors(tracked).keys() if tracked else ()
    )
    diag_idx = _index_error_diagnostics(diagnostics)
    error_diagnostics = []
    for d in diagnostics:
      if d.get("severity") != "error":
        continue
      if not _in_tracked(d):
        continue
      f = d.get("file") or ""
      line0 = d.get("range", {}).get("start", {}).get("line")
      if line0 is not None:
        try:
          if (os.path.realpath(f), int(line0) + 1) in sentinel_keys:
            continue
        except OSError:
          pass
      error_diagnostics.append(d)
    errors = len(error_diagnostics)
    if errors > PYRIGHT_ERROR_BUDGET:
      # Surface the first few diagnostics to make regressions actionable.
      sample = "\n".join(
          "  %s:%s  %s" % (d.get("file", "?"),
                           d.get("range", {}).get("start", {}).get("line", -1) + 1,
                           d.get("message", "").splitlines()[0])
          for d in error_diagnostics
      )
      self.fail(
          "pyright errors regressed: %d > budget %d (tracked files only)\n"
          "First errors:\n%s"
          % (errors, PYRIGHT_ERROR_BUDGET, sample[:4000])
      )
    if errors < PYRIGHT_ERROR_BUDGET:
      print(
          "pyright error count improved: %d < budget %d -- "
          "consider lowering PYRIGHT_ERROR_BUDGET in %s"
          % (errors, PYRIGHT_ERROR_BUDGET, os.path.basename(__file__)),
          file=sys.stderr,
      )

  @memory_heavy()
  def test_pyright_expect_error_sentinels(self):
    """Each `# expect-error: <rule1>,<rule2>` sentinel in a tracked
    file must correspond to a pyright diagnostic on that line whose
    rule matches one of the listed rules.

    The sentinel is the type-system analogue of `assertRaises` -- it
    pins that a particular expression MUST fail type-checking.  If a
    later stub widening silently accepts the expression, this test
    fails before the change ships, instead of the runtime `assertRaises`
    quietly passing while users get type-clean rope to hang themselves
    with.
    """
    if not _have_pyright():
      self.skipTest("pyright not installed")
    if not _PY310:
      self.skipTest("PYRIGHT_ERROR_BUDGET is calibrated against Py3.10+ typeshed")
    env = os.environ.copy()
    env.setdefault("PYTHONPATH", os.path.dirname(_casadi_package_dir()))
    test_dir = os.path.dirname(os.path.abspath(__file__))
    tracked = _tracked_files_in(test_dir)
    if not tracked:
      self.skipTest("not in a git working tree; cannot enumerate "
                    "tracked files for sentinel scan")
    sentinels = _scan_expect_errors(tracked)
    if not sentinels:
      # No sentinels in the codebase yet; nothing to verify.
      return
    result = subprocess.run(
        ["pyright", "--outputjson", "."],
        capture_output=True, text=True, env=env, cwd=test_dir,
    )
    try:
      diagnostics = json.loads(result.stdout).get("generalDiagnostics", [])
    except ValueError as e:
      self.fail("could not parse pyright --outputjson: %s\n%s"
                % (e, result.stdout[:2000]))
    diag_idx = _index_error_diagnostics(diagnostics)
    failures = []
    for (f, line), expected_rules in sorted(sentinels.items()):
      diags = diag_idx.get((f, line), [])
      if not diags:
        failures.append(
            "  %s:%d -- expected pyright error %s but found none. "
            "Stubs may have become too permissive."
            % (f, line, sorted(expected_rules) or "<any rule>")
        )
        continue
      if expected_rules:
        actual = {d.get("rule") for d in diags if d.get("rule")}
        if not (expected_rules & actual):
          failures.append(
              "  %s:%d -- expected rule(s) %s but got %s"
              % (f, line, sorted(expected_rules),
                 sorted(r for r in actual))
          )
    if failures:
      self.fail(
          "expect-error sentinels not satisfied (%d failures):\n%s"
          % (len(failures), "\n".join(failures[:50]))
      )


if __name__ == "__main__":
  unittest.main()
