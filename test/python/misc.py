# coding=utf-8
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
import casadi as ca
import casadi as c
import numpy
import unittest
from types import *
from helpers import casadiTestCase, memory_heavy, requiresPlugin, requires_nlpsol, systemswig
import pickle
from operator import itemgetter
import re
import sys
from casadi.tools import capture_stdout

scipy_available = True
try:
    import scipy.special
    from scipy.linalg import expm
except:
    scipy_available = False

def _parse_stub(pyi):
  """ast.parse the generated stub, reporting a too-new construct as a failure.

  These tests parse the stub with the *running* interpreter on purpose.  A
  type checker validates stub syntax against the Python version it is
  targeting -- mypy rejects the whole file with

    error: Positional-only parameters are only supported in Python 3.8 and
    greater  [syntax]
    (errors prevented further checking)

  -- so a stub using syntax newer than the oldest interpreter casadi ships
  wheels for is unusable for those users, and unsuppressably so.  Running
  this on every matrix cell is what makes the oldest cell enforce that.
  """
  import ast
  with open(pyi) as fh:
    src = fh.read()
  try:
    return src, ast.parse(src, filename=pyi)
  except SyntaxError as e:
    # raise rather than testcase.fail(): unittest treats AssertionError as a
    # failure just the same, and a raise is terminal to a type checker, so
    # callers do not see an Optional return.
    raise AssertionError(
        "casadi.pyi does not parse on Python %d.%d: %s (line %s).\n"
        "Stub syntax must stay within the oldest Python casadi ships wheels "
        "for -- type checkers validate stubs against their target version, "
        "and reject the entire file.  Use the pre-PEP-570 `__name` "
        "convention instead of `/` for positional-only parameters."
        % (sys.version_info[0], sys.version_info[1], e.msg, e.lineno))


def _callable_param_lists(ann):
  """The one legitimate list literal in a type expression: the parameter
  list of `Callable[[A, B], R]`.  Returns those ast.List nodes within ann."""
  import ast
  out = []
  for n in ast.walk(ann):
    if not isinstance(n, ast.Subscript):
      continue
    v = n.value
    name = v.id if isinstance(v, ast.Name) else v.attr if isinstance(v, ast.Attribute) else None
    if name != "Callable":
      continue
    sl = n.slice
    sl = getattr(sl, "value", sl)  # ast.Index wrapper on Python < 3.9
    first = sl.elts[0] if isinstance(sl, ast.Tuple) and sl.elts else sl
    if isinstance(first, ast.List):
      out.append(first)
  return out

class Misctests(casadiTestCase):

  def test_issue179B(self):
    self.message('Regression test #179 (B)')
    def calc_sparsity():
      x = ca.SX.sym("x")
      f = ca.Function('f', [x], [x ** 2])
      return f.jac_sparsity(0, 0)

    def print_sparsity():
        sparsity = calc_sparsity()
        str(sparsity) # Segfault

    print_sparsity()

  def test_issue4216(self):
    self.message('Regression test #4216: complex numpy inputs should raise, not segfault')
    self.assertRaises(TypeError, lambda: 0.5j * ca.MX(1))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]

    c = numpy.array([3.+2j])
    self.assertRaises((TypeError, NotImplementedError), lambda: ca.DM(c))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
    self.assertRaises((TypeError, NotImplementedError), lambda: ca.SX(c))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
    self.assertRaises((TypeError, NotImplementedError), lambda: ca.MX(c))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]

    cv = 0.5j * numpy.ones(2)
    # MX has no implicit numeric conversion so matmul reaches the casadi
    # path and must raise TypeError. For DM/SX, numpy's __array__ path
    # may instead raise ValueError on shape mismatch; either is fine here
    # as long as no segfault occurs.
    self.assertRaises((TypeError, NotImplementedError), lambda: cv @  ca.MX(2))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
    for d in (ca.DM(2), ca.SX(2)):
      self.assertRaises((TypeError, NotImplementedError, ValueError),
                        lambda d=d: cv @ d)  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]

  def test_sanity(self):
    ca.DM(ca.Sparsity(4,3,[0,2,2,3],[1,2,1]),[0.738,0.39,0.99])
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,4,[0,2,2,3],[1,2,1]),[0.738,0.39,0.99]))
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,3,[0,2,2,12],[1,2,1]),[0.738,0.39,0.99]))
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,3,[-10,2,2,3],[1,2,1]),[0.738,0.39,0.99]))
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,3,[0,2,2,3],[8,2,1]),[0.738,0.39,0.99]))
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,3,[0,2,2,3],[-3,2,1]),[0.738,0.39,0.99]))
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,3,[0,2,2,3],[1,2,1,2]),[0.738,0.39,0.99]))
    self.assertRaises(RuntimeError,lambda : ca.DM(ca.Sparsity(4,3,[0,2,0,3],[1,2,1]),[0.738,0.39,0.99]))

  def test_copyconstr_norefcount(self):
    self.message("Copy constructor for non-refcounted classes")
    x = ca.DM.ones(2,3)

    y = ca.DM(x)
    x[0,0] = 5

    self.assertFalse(id(x)==id(y))
    self.assertEqual(x[0,0],5)
    self.assertEqual(y[0,0],1)

  def test_copyconstr_refcount(self):
    self.message("Copy constructor for refcounted classes")
    x = ca.Sparsity.diag(4)

    y = ca.Sparsity(x)

    x.resize(2,8)

    self.assertFalse(id(x)==id(y))
    self.assertTrue(x.numel(),y.numel())
    self.checkarray(x.shape,(2,8),"shape")
    self.checkarray(y.shape,(4,4),"shape")

  def test_copy_norefcount(self):
    self.message("Shallow copy for non-refcounted classes")
    import copy

    x = ca.DM.ones(2,3)

    y = copy.copy(x)
    x[0,0] = 5

    self.assertFalse(id(x)==id(y))
    self.assertEqual(x[0,0],5)
    self.assertEqual(y[0,0],1)

  def test_copy_refcount(self):
    self.message("Shallow copy for refcounted classes")
    import copy
    x = ca.Sparsity.diag(4)

    y = copy.copy(x)

    x.resize(2,8)

    self.assertFalse(id(x)==id(y))
    self.assertTrue(x.numel(),y.numel())
    self.checkarray(x.shape,(2,8),"shape")
    self.checkarray(y.shape,(4,4),"shape")

  def test_deepcopy_norefcount(self):
    self.message("Deep copy for non-refcounted classes")
    import copy

    x = ca.DM.ones(2,3)

    y = copy.deepcopy(x)
    x[0,0] = 5

    self.assertFalse(id(x)==id(y))
    self.assertEqual(x[0,0],5)
    self.assertEqual(y[0,0],1)

  def test_deepcopy_refcount(self):
    self.message("Deep copy for refcounted classes")
    import copy
    x = ca.Sparsity.diag(4)

    y = copy.deepcopy(x)

    x.resize(2,8)

    self.assertFalse(id(x)==id(y))
    self.assertTrue(x.numel(),y.numel())
    self.checkarray(x.shape,(2,8),"shape")
    self.checkarray(y.shape,(4,4),"shape")

  @requiresPlugin(ca.nlpsol,"ipopt")
  def test_options_introspection(self):
    self.message("options introspection")
    x=ca.SX.sym("x")
    nlp = {'x':x, 'f':x**2}
    i = ca.nlpsol('i', "ipopt", nlp)

    opts = i.optionNames()  # pyright: ignore[reportAttributeAccessIssue]
    self.assertTrue(isinstance(opts,list))

    n = opts[0]
    self.assertTrue(type(n)==type(""))

    n = "monitor"

    d = i.optionDescription(n)  # pyright: ignore[reportAttributeAccessIssue]
    self.assertTrue(type(d)==type(""))
    self.assertTrue(not("d"=="N/A"))

    d = i.optionTypeName(n)  # pyright: ignore[reportAttributeAccessIssue]
    self.assertEqual(d,"OT_STRINGVECTOR")

    #d = i.optionAllowed(n)

  def test_pickling(self):

    a = ca.Sparsity.lower(4)
    s = pickle.dumps(a)
    b = pickle.loads(s)
    self.assertTrue(a==b)

    a = ca.Sparsity()
    s = pickle.dumps(a)
    b = pickle.loads(s)
    self.assertTrue(a.is_null())

    a = ca.DM(ca.Sparsity.lower(4),list(range(10)))
    s = pickle.dumps(a)
    b = pickle.loads(s)
    self.checkarray(a,b)

  def test_exceptions(self):
    if systemswig: return

    try:
      ca.nlpsol(123)  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "nlpsol(str,str,dict:MX,dict)" in e_message
      assert "You have: '(int)'" in e_message
      assert "::" not in e_message
      assert "std" not in e_message

    try:
      ca.vcat(123)  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "vertcat([SX]" in e_message
      assert "vertcat([DM]" in e_message
      assert "You have: '(int)'" in e_message
      assert "::" not in e_message
      assert "std" not in e_message

    try:
      ca.substitute(123)  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "substitute(SX,SX,SX)" in e_message
      assert "substitute([SX],[SX],[SX])" in e_message
      assert "You have: '(int)'" in e_message
      assert "::" not in e_message
      assert "std" not in e_message

    try:
      ca.load_nlpsol(132)  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "load_nlpsol(str)" in e_message
      assert "::" not in e_message
      assert "std" not in e_message

    x=ca.SX.sym("x")

    try:
      [x]+ x  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except TypeError as e:
      e_message = str(e)

    try:
      x + [x]  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except TypeError as e:
      e_message = str(e)

    try:
      x.reshape(2)
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "reshape(SX,(int,int))" in e_message

    try:
      x.reshape(("a",2))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "You have: '(SX,(str,int))'" in e_message

    try:
      ca.diagsplit("s")  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "diagsplit(SX,int)" in e_message
      assert "diagsplit(DM,int)" in e_message

    try:
      ca.DM("df")  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "  DM(" in e_message

    try:
      ca.vertcat(1,ca.SX.sym('x'),ca.MX.sym('x'))  # pyright: ignore[reportCallIssue,reportArgumentType,reportOperatorIssue,reportAttributeAccessIssue]
      self.assertTrue(False)
    except NotImplementedError as e:
      e_message = str(e)
      assert "vertcat(" in e_message

  def test_getscheme(self):
    x = ca.SX.sym("x")
    p = ca.SX.sym("p")

    F = ca.Function('F', [x, p], [x+p, x**2], ['x', 'p'], ['f', 'g'])

    fc = F(x=3,p=4)
    f = fc['f']
    self.checkarray(f,ca.DM([7]))
    g = fc['g']
    self.checkarray(g,ca.DM([9]))
    [f,g] = itemgetter('f','g')(fc)
    self.checkarray(f,ca.DM([7]))
    self.checkarray(g,ca.DM([9]))
    [g,f] = itemgetter('g','f')(fc)
    self.checkarray(f,ca.DM([7]))
    self.checkarray(g,ca.DM([9]))

  def test_assertions(self):

    x = ca.MX.sym("x")

    z = x**2

    z = z.attachAssert(z>3,"x must be larger than 3")

    v = ca.sin(z)

    f = ca.Function('f', [x],[v])

    print(f)

    f_out = f(-6)
    try :
      f_out = f(1)
    except Exception as e:
      print(str(e))
      self.assertTrue("x must be larger than 3" in str(e))

  @unittest.skipIf(systemswig, "docstrings come from the casadi SWIG fork")
  def test_doc(self):
    doc = ca.nlpsol.__doc__ or ""
    self.assertTrue("jac_penalty" in doc) # FunctionInternal
    self.assertTrue("print_time" in doc)  # ProtoFunction
    self.assertTrue( len(re.findall(r"^\s*\| print_time\s+\|", doc, re.M))==1)  # ProtoFunction

  @requires_nlpsol("ipopt")
  def test_output(self):
    with capture_stdout() as result:
      ca.DM([1,2]).print_dense()


    assert "2" in result[0]

    x=ca.SX.sym("x")
    f = {'x':x, 'f':x**2}
    solver = ca.nlpsol("solver", "ipopt",f)
    with capture_stdout() as result:
      solver_out = solver(x0=0)

    assert "Number of nonzeros in equality constraint" in result[0]
    assert "iter    objective    inf_pr" in result[0]

    with capture_stdout() as result:
      try:
        solver = ca.nlpsol("solver","foo",f)
      except:
        pass

    assert "casadi_nlpsol_foo" in result[1]

  def test_serialize(self):

    x = ca.Sparsity.upper(3)

    y = ca.SX.sym("y") # nested

    si = ca.StringSerializer()
    si.pack([x])

    z = y
    for i in range(10000):
      z = ca.sin(z)
    e = ca.vertcat(y,z,2*z)
    fref = ca.Function('f',[y],[e])
    si.pack(e)
    data = si.encode()
    si.pack([x])

    si = ca.StringDeserializer(data)

    spx = si.unpack()
    self.assertTrue(spx[0]==x)
    A = si.unpack()
    f = ca.Function('f',[A[0]],[A])
    self.checkfunction_light(f,fref,[7])
    with self.assertInException("end of stream"):
      si.unpack()
    with self.assertInException("end of stream"):
      si.unpack()

    si = ca.FileSerializer("foo.dat")
    si.pack([x])
    z = ca.sin(y)
    e = ca.vertcat(y,z,2*z)
    fref = ca.Function('f',[y],[e])
    si.pack(e)
    si = None
    si = ca.FileDeserializer("foo.dat")

    spx = si.unpack()
    self.assertTrue(spx[0]==x)
    A = si.unpack()
    f = ca.Function('f',[A[0]],[A])
    self.checkfunction_light(f,fref,[7])
    with self.assertInException("end of stream"):
      si.unpack()
    with self.assertInException("end of stream"):
      si.unpack()


    x = ca.SX.sym('x')
    s = ca.StringSerializer()
    s.pack(x)
    data1 = s.encode()
    s.pack(ca.sin(x))
    data2 = s.encode()

    s = ca.StringDeserializer(data1)
    a = s.unpack()
    with self.assertInException("end of stream"):
      s.unpack()
    s.decode(data2)
    b = s.unpack()
    with self.assertInException("end of stream"):
      s.unpack()
    si = None

    si = ca.FileSerializer("foo.dat")
    f = ca.Function("f",[x],[x**2])
    g = ca.Function("g",[x],[x**3])
    si.pack([f,g])
    si = None
    with self.assertInException("File is not loadable with 'load'. Use 'FileDeserializer' instead."):
      r = ca.Function.load("foo.dat")

    si = ca.FileDeserializer("foo.dat")
    print(si.unpack())

    si = None

    si = ca.FileSerializer("foo.dat")
    f = ca.Function("f",[x],[x**2])
    si.pack(f)
    si = None
    r = ca.Function.load("foo.dat")
    print(r)

    f.save("foo.dat")
    si = ca.FileDeserializer("foo.dat")
    print(si.unpack())

  def test_serialize_none(self):
    s = ca.StringSerializer()
    s.pack({"foo": None})
    s = ca.StringDeserializer(s.encode())
    self.assertEqual(s.unpack(), {"foo": None})

    x = ca.MX.sym("x")
    f = ca.Function("f", [x], [x**2], {"jit_options": {"flags": None}})
    g = ca.Function.deserialize(f.serialize())
    self.checkarray(g(3), 9)

  def test_print_time(self):


    x = ca.MX.sym("x")
    f = x**2


    for print_time in [True,False]:
      included = ["t_wall"] if print_time else []
      excluded = [] if print_time else ["t_wall"]
      opts = {"print_time":print_time}
      ff = ca.Function("f",[x],[f],opts)
      with self.assertOutput(included, excluded):
        ff(3)

      if ca.has_nlpsol("ipopt"):
        solver = ca.nlpsol("nlpsol","ipopt",{"x":x,"f":f},opts)
        with self.assertOutput(included, excluded):
          solver()


      if ca.has_conic("ipopt"):
        solver = ca.qpsol("qpsol","qpoases",{"x":x,"f":f},opts)
        with self.assertOutput(included, excluded):
          solver()

      solver = ca.rootfinder("rootfinder","newton",{"x":x,"g":x},opts)
      with self.assertOutput(included, excluded):
        solver()

      solver = ca.integrator("integrator","rk",{"x":x,"ode":f},opts)
      with self.assertOutput(included, excluded):
        solver()


      integr_options = dict(opts)
      integr_options["simplify"] = True
      solver = ca.integrator("integrator","rk",{"x":x,"ode":f},integr_options)
      with self.assertOutput(included, excluded):
        solver()

      A = ca.DM.rand(3,3)
      if ca.has_linsol("lapacklu"):
        with self.assertOutput(included, excluded):
          ca.solve(A,ca.vertcat(1,2,3),"lapacklu",opts)


      Amx = ca.MX(ca.DM.rand(3,3))
      if ca.has_linsol("lapacklu"):
        with self.assertOutput(included, excluded):
          ca.evalf(ca.solve(Amx,ca.vertcat(1,2,3),"lapacklu",opts))

      if ca.has_linsol("lapacklu"):
        solver = ca.Linsol("linsol","lapacklu",A.sparsity(),opts)
        with self.assertOutput(included, excluded):
          solver.solve(A,ca.vertcat(1,2,3))

  def test_error_formatting(self):
    x = ca.MX.sym("x")

    f = ca.Function('f',[x],[x.attachAssert(0,"Hey \\W %d")])

    with self.assertInException("Hey \\W %d"):
        f()

  @memory_heavy()
  def test_record_time(self):


    x = ca.MX.sym("x")
    f = x**2
    for i in range(10000):
      f =ca.sin(f)*f
    f=f+x**2

    opts = {"record_time":True}
    ff = ca.Function("f",[x],[f],opts)
    ff(3)
    self.assertTrue("t_proc_total" in ff.stats())
    self.assertTrue(ff.stats()["t_wall_total"]>=0)

    if ca.has_nlpsol("ipopt"):
      solver = ca.nlpsol("nlpsol","ipopt",{"x":x,"f":f},opts)
      solver()
      self.assertTrue("t_proc_total" in solver.stats())
      self.assertTrue(solver.stats()["t_wall_total"]>0)

    if ca.has_conic("qpoases"):
      solver = ca.qpsol("qpsol","qpoases",{"x":x,"f":f},opts)
      solver()
      self.assertTrue("t_proc_total" in solver.stats())
      self.assertTrue(solver.stats()["t_wall_total"]>0)

    solver = ca.rootfinder("rootfinder","newton",{"x":x,"g":x},opts)
    solver()
    self.assertTrue("t_proc_total" in solver.stats())
    self.assertTrue(solver.stats()["t_wall_total"]>=0)

    solver = ca.integrator("integrator","rk",{"x":x,"ode":f},opts)
    solver()
    self.assertTrue("t_proc_total" in solver.stats())
    self.assertTrue(solver.stats()["t_wall_total"]>=0)

    integr_options = {}
    integr_options["simplify"] = True
    integr_options["simplify_options"] = opts
    solver = ca.integrator("integrator","rk",{"x":x,"ode":f},integr_options)
    solver()
    self.assertTrue("t_proc_total" in solver.stats())
    self.assertTrue(solver.stats()["t_wall_total"]>=0)

    A = ca.DM.rand(3,3)
    if ca.has_linsol("lapacklu"):
      solver = ca.Linsol("linsol","lapacklu",A.sparsity(),opts)
      solver.solve(A,ca.vertcat(1,2,3))
      self.assertTrue("t_proc_total" in solver.stats())
      self.assertTrue(solver.stats()["t_wall_total"]>=0)

  def test_stub_no_duplicate_parameter_names(self):
    self.message("Generated casadi.pyi must not repeat a parameter name")
    # SWIG matches the &OUTPUT/&INOUT typemaps by parameter NAME, so headers
    # rename such arguments via SWIG_INOUT(x) -> INOUT (casadi_common.hpp).
    # Using plain SWIG_INOUT twice in one declaration therefore emits the same
    # parameter name twice into casadi.pyi, which Python rejects with
    # "duplicate argument in function definition" -- that makes the whole stub
    # unusable for mypy (issue #4390).  Use the numbered SWIG_INOUT1..6
    # variants instead; casadi.i already %applies INOUT1..INOUT6.
    import ast
    import os
    pyi = os.path.join(os.path.dirname(os.path.abspath(ca.__file__)), "casadi.pyi")
    if not os.path.exists(pyi):
      self.skipTest("casadi.pyi not installed; stubs are disabled in this build")
    # Duplicate parameters are valid *grammar*, so the parse succeeds and we
    # have to look for them ourselves; doing so names the offending function
    # instead of just reporting a line number.
    src, tree = _parse_stub(pyi)
    offenders = []
    for node in ast.walk(tree):
      if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        continue
      a = node.args
      names = [x.arg for x in
               list(getattr(a, "posonlyargs", [])) + list(a.args) + list(a.kwonlyargs)]
      names += [x.arg for x in (a.vararg, a.kwarg) if x is not None]
      dupes = sorted(set(n for n in names if names.count(n) > 1))
      if dupes:
        offenders.append("line %d: %s(): %s" % (node.lineno, node.name, ", ".join(dupes)))
    self.assertEqual(
        offenders, [],
        "casadi.pyi repeats a parameter name, so the stub is not valid Python "
        "and mypy cannot load it.  A C++ declaration is very likely using "
        "SWIG_INOUT() more than once; switch those to SWIG_INOUT1/2/3...  "
        "Offenders:\n  " + "\n  ".join(offenders))
    # Belt and braces: duplicate arguments are rejected when the symbol table
    # is built, not by the parser, and this also catches any other such error.
    try:
      compile(src, pyi, "exec")
    except SyntaxError as e:
      self.fail("casadi.pyi does not compile: %s (line %s)" % (e.msg, e.lineno))

  def test_stub_no_positional_only_syntax(self):
    self.message("Generated casadi.pyi must stay within the oldest supported syntax")
    # PEP 570's `/` needs Python 3.8.  A type checker validates stub syntax
    # against the version it TARGETS, not the one it runs on, so `/` makes
    # mypy reject the entire file for anyone targeting 3.7 -- and casadi still
    # ships 3.7 wheels.  pyright happens to accept it, which is why this went
    # unnoticed from 3.8.0 (issue #4315's stubs) until now.  Use the
    # pre-PEP-570 `__name` convention instead: it means the same thing to both
    # checkers and parses everywhere.
    #
    # _parse_stub already fails on interpreters that cannot parse `/` at all;
    # this catches it on the modern cells too, so the guard does not depend on
    # an old Python being in the matrix.
    import os
    pyi = os.path.join(os.path.dirname(os.path.abspath(ca.__file__)), "casadi.pyi")
    if not os.path.exists(pyi):
      self.skipTest("casadi.pyi not installed; stubs are disabled in this build")
    import ast
    _, tree = _parse_stub(pyi)
    offenders = []
    for node in ast.walk(tree):
      if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        continue
      posonly = getattr(node.args, "posonlyargs", [])
      if posonly:
        offenders.append("line %d: %s(%s, /)"
                         % (node.lineno, node.name,
                            ", ".join(a.arg for a in posonly)))
    self.assertEqual(
        offenders, [],
        "casadi.pyi uses PEP 570 positional-only syntax, which mypy rejects "
        "outright for targets below 3.8.  Use a leading __ on the parameter "
        "name instead.  Offenders:\n  " + "\n  ".join(offenders))

  def test_stub_no_list_literal_annotations(self):
    self.message("Generated casadi.pyi must not leave doc tokens in annotations")
    # casadi's typemaps carry a human-readable doc name (xName) like "[int]"
    # alongside the stub types (xStubIn/xStubOut).  If a typemap declares only
    # pystub_in, the *return* position falls back to the doc name and the stub
    # gets `-> [int]`, which is a list literal: valid Python grammar, so it
    # compiles, but meaningless as a type.  This bit the &INOUT typemap, whose
    # arguments are inputs and outputs at once and so need both halves.
    import ast
    import os
    pyi = os.path.join(os.path.dirname(os.path.abspath(ca.__file__)), "casadi.pyi")
    if not os.path.exists(pyi):
      self.skipTest("casadi.pyi not installed; stubs are disabled in this build")
    src, tree = _parse_stub(pyi)
    src_lines = src.splitlines()
    # ast.unparse is 3.9+; fall back to the source line so this test also runs
    # on the oldest cells, which are the ones that catch too-new stub syntax.
    def _show(ann):
      unparse = getattr(ast, "unparse", None)
      return unparse(ann) if unparse else src_lines[ann.lineno - 1].strip()
    offenders = []
    for node in ast.walk(tree):
      if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
        continue
      a = node.args
      annotations = [("return", node.returns)]
      for arg in list(getattr(a, "posonlyargs", [])) + list(a.args) + list(a.kwonlyargs):
        annotations.append((arg.arg, arg.annotation))
      for where, ann in annotations:
        if ann is None:
          continue
        if any(isinstance(n, ast.List) and n not in _callable_param_lists(ann)
               for n in ast.walk(ann)):
          offenders.append("line %d: %s() %s: %s"
                           % (node.lineno, node.name, where, _show(ann)))
    self.assertEqual(
        offenders, [],
        "casadi.pyi contains a list literal where a type belongs, so a doc "
        "token (e.g. \"[int]\") leaked through unsubstituted.  The typemap "
        "involved is probably missing pystub_out=xStubOut.  Offenders:\n  "
        + "\n  ".join(offenders))

  def test_unicode(self):
    import sys
    import shutil
    if sys.version_info[0] < 3: return
    path = "üni/tüst.casadi"
    path2 = "üni/stüst.casadi"
    if "ghc-filesystem" not in ca.CasadiMeta.feature_list():
        path = "tüst.casadi"
        path2 = "stüst.casadi"
    x = ca.MX.sym("x")
    f = ca.Function("f",[x],[x**2])
    f.save(path)
    shutil.copy(path,path2)
    
    f2 = ca.Function.load(path2)
    self.checkfunction_light(f,f2,inputs=[3])
    
    
  def test_dple_interface(self):
    self.message("Dple: scheme helpers and argument checks")
    self.assertEqual(ca.dple_in(), ["a", "v"])
    self.assertEqual(ca.dple_out(), ["p"])
    self.assertEqual((ca.dple_n_in(), ca.dple_n_out()), (2, 1))
    self.assertEqual(ca.dple_in(2), "")
    self.assertEqual(ca.dple_out(1), "")
    A = ca.MX.sym("A", 2, 2)
    V = ca.MX.sym("V", 2, 2)
    with self.assertInException("sizes of A vector (1) and V vector (2) must match"):
      ca.dplesol([A], [V, V], "slicot")
    with self.assertInException("sizes of A vector (1) and V vector (2) must match"):
      ca.dplesol([ca.DM.eye(2)], [ca.DM.eye(2)]*2, "slicot")
    with self.assertInException("casadi_dple_foo"):
      ca.load_dple("foo")
    if not ca.has_dple("slicot"):
      for f in [lambda: ca.dplesol(A, V, "slicot"), lambda: ca.dplesol([A], [V], "slicot"),
                lambda: ca.dplesol([ca.DM.eye(2)], [ca.DM.eye(2)], "slicot")]:
        with self.assertInException("Plugin 'slicot' is not found"):
          f()

  def test_filesystem_plugin(self):
    if not ca.has_filesystem("ghc"): return
    self.message("Filesystem plugin helpers")
    ca.load_filesystem("ghc")
    self.assertIn("Extra doc", ca.doc_filesystem("ghc"))
    with self.assertInException("casadi_filesystem_foo"):
      ca.load_filesystem("foo")

if __name__ == '__main__':
    unittest.main()
