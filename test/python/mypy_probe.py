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
"""Type-checked against the generated stubs by CI; never executed as a test.

mypy silences everything *inside* a PEP 561 package, so this file cannot
police stub quality in general -- pyright_stubs.py does that.  What it does
catch is the class of defect that is NOT silenceable: anything that stops
mypy building casadi.pyi's AST is a blocking error which no user config can
ignore, and it takes the whole package down with it (issue #4390 shipped a
duplicate `INOUT` parameter and forced users to pin casadi<3.8).

So: exercise enough of the surface that mypy has to load the stubs, and keep
one call per stub construct that has been broken before.
"""
from typing import TYPE_CHECKING

# Everything below is for the type checker only.  This directory's runners
# (test/internal/testsuite.py) execute every .py they find, and some of these
# calls are not safe to actually run -- Sparsity.dfs aborts on out-of-contract
# vector sizes.  mypy and pyright both analyse TYPE_CHECKING blocks, so the
# file stays fully checked while being a no-op when executed.  Everything the
# checks need is imported in here too, so no cell has to ship typing_extensions
# just to walk this directory.
if TYPE_CHECKING:
  import numpy as np
  from typing_extensions import assert_type

  import casadi as ca

  # Recursive options dict: bool/int/float/str/Function/None at any depth.
  x = ca.SX.sym("x")
  f = ca.Function("f", [x], [x ** 2])
  solver = ca.nlpsol("solver", "ipopt", {"x": x, "f": x * x},
                     {"ipopt": {"tol": 1e-6}, "print_time": True,
                      "iteration_callback": f, "unused": None})
  stats = solver.stats()

  # Options round-trip, including the None entries Options.sanitize preserves.
  sanitized = ca.Options.sanitize({"foo": 1, "bar": {"r": None}})

  # numpy scalars are accepted by the DM operators.
  dm = ca.DM([[1, 2], [3, 4]])
  scaled = np.float64(2.0) - dm

  # &INOUT typemaps: parameter names must be distinct, return types must be types.
  sp = ca.Sparsity.diag(3)
  nz = sp.get_nz([0, 1, 2])
  dedup = sp.removeDuplicates([0, 1, 2])
  top, xi, pstack, marked = sp.dfs(0, 0, [0, 0, 0], [0, 0, 0], [0, 1, 2],
                                   [False, False, False])
  subs = ca.substitute_inplace([x], [x], [x], False)

  # IM-typed return (MX::mapping()) resolves to DM.
  mx = ca.MX.sym("mx", 2, 2)
  mapping = mx[0, 0].mapping()

  # assert_type pins the resolved types.  Importing casadi is not enough to
  # police the stubs: mypy suppresses diagnostics inside a PEP 561 package,
  # so a construct whose type silently degrades produces no error at all at
  # the call site.  These assertions fail instead.
  assert_type(mapping, ca.DM)                      # not the undefined name IM
  assert_type(nz, list[int])                       # not the doc token [int]
  assert_type(dedup, list[int])
  assert_type(mx[mx], ca.MX)                       # MX-valued index (MX_get)
  assert_type(mx[0, 0], ca.MX)
  assert_type(dm[0, 0], ca.DM)
  assert_type(ca.SX.sym("s", 2, 2)[0], ca.SX)
  assert_type(scaled, ca.DM)                       # numpy scalar operand
  opti = ca.Opti()
  assert_type(opti.variable(2, 2, "symmetric"), ca.MX)   # builtins.str arg
  mx[0, 0] = 1
  mx[mx] = 1

  # Overload order is narrowest-first in the stub even where SWIG's runtime
  # precedence is the other way round: str before Sequence[str], Any last.
  dae = ca.DaeBuilder("dae")
  assert_type(dae.min("x"), float)
  assert_type(dae.min(["x"]), list[float])
  assert_type(ca.Sparsity.deserialize("..."), ca.Sparsity)
  ca.Slice(0, 5)
  assert_type(ca.SX.sym("s", 3)[ca.Slice(0, 2)], ca.SX)   # Slice objects index
  assert_type(ca.CasadiMeta.version(), str)               # const char* return
  assert_type(ca.Function(f), ca.Function)                # %copyctor parameter

  # issue #4407: __eq__/__ne__ on non-elementwise classes take `object` (the
  # wrapper returns NotImplemented on a foreign operand), options dicts are
  # typed, and simple defaults are spelled out.
  assert_type(sp == 3, bool)
  assert_type(ca.Slice(1) != "s", bool)
  opti.subject_to(opti.variable() >= 0, {"linear_scale": 2.0})
  assert_type(sp.dim(), str)                       # with_nz: bool = False

  # issue #4493: code that is generic over the matrix type keeps that type.
  # pyright_stubs.py runs ty and pyrefly on this file as well: they take a
  # TypeVar argument only where the stub has a generic overload for it.
  from typing import TypeVar, Union

  M = TypeVar("M", ca.MX, ca.DM)
  M3 = TypeVar("M3", ca.DM, ca.SX, ca.MX)
  MF = TypeVar("MF", ca.MX, float)

  def sin_preserving_type(x: M) -> M:
    result = ca.sin(x)
    return result

  def power_sold(pv_area: MF) -> MF:
    balance = pv_area * 10 - 12
    return ca.fmax(0, balance)

  def power_bought(pv_area: MF) -> MF:
    balance = pv_area * 10 - 12
    return -ca.fmin(0, balance)

  def reductions(x: M) -> M:
    return ca.sum1(ca.sum2(x * 0.003)) - ca.sumsqr(ca.vec(x))

  def binary(x: M, y: M) -> M:
    return ca.mtimes(x, y) + ca.fmax(x, 0) + ca.atan2(1, y) + ca.arctan2(x, y)

  def three_way(x: M3, y: M3) -> M3:
    return ca.hypot(ca.cos(x), y) + ca.dot(x, y)

  def concatenated(x: M, y: M) -> M:
    return ca.vertcat(x, y, 0) + ca.horzcat(x, 1) + ca.vcat([x, y])

  def split(x: M) -> M:
    return ca.horzsplit(ca.reshape(x, 2, 2))[0]

  def called(F: ca.Function, x: M, y: M3) -> M:
    y2 = F(y, y)
    return F(x) + F(x, 0) + F.call([x, x])[0]

  def unions(u: Union[ca.DM, ca.MX], f: Union[float, ca.DM], F: ca.Function) -> None:
    assert_type(ca.sin(u), Union[ca.DM, ca.MX])
    assert_type(ca.sum1(u), Union[ca.DM, ca.MX])
    assert_type(ca.fmax(u, 0), Union[ca.DM, ca.MX])
    assert_type(ca.fmax(0, u), Union[ca.DM, ca.MX])
    assert_type(ca.mtimes(u, u), Union[ca.DM, ca.MX])
    assert_type(ca.sin(f), Union[float, ca.DM])
    assert_type(ca.fmax(f, 1.0), Union[float, ca.DM])
    assert_type(ca.vertcat(u, 0), Union[ca.DM, ca.MX])
    assert_type(F(u, 1), Union[ca.DM, ca.MX])

  # One type per argument: the result is that of the "largest" argument.
  d = ca.DM([1.0, 2.0])
  assert_type(ca.sin(1), float)
  assert_type(ca.sin([1.0, 2.0]), ca.DM)
  assert_type(ca.sin(np.array([1.0, 2.0])), ca.DM)
  assert_type(ca.sin(sp), ca.DM)
  assert_type(ca.arcsin(0.5), float)
  assert_type(ca.fmax(1.0, 2), float)
  assert_type(ca.fmax(1.0, d), ca.DM)
  assert_type(ca.fmax(mx, d), ca.MX)
  assert_type(ca.fmax([1.0, 2.0], x), ca.SX)
  assert_type(ca.sum1(sp), ca.Sparsity)
  assert_type(ca.mtimes(sp, sp), ca.Sparsity)
  assert_type(ca.mtimes(sp, d), ca.DM)
  assert_type(ca.if_else(d, 1, mx), ca.MX)
  assert_type(ca.vertcat(), ca.DM)
  assert_type(ca.vertcat(1, 2), ca.DM)
  assert_type(ca.vertcat(sp, sp), ca.Sparsity)
  assert_type(ca.vertcat(1, d, x), ca.SX)
  assert_type(ca.vcat([1, mx]), ca.MX)
  assert_type(f(1.0), ca.DM)
  assert_type(f(d, x), ca.SX)
  assert_type(f(x=mx), dict[str, ca.MX])
