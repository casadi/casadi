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
import numpy as np
import casadi as c
import numpy
import unittest
import warnings
from types import *
from helpers import casadiTestCase, jacobian_old, memory_heavy, requires_linsol
import random
import re
from casadi.tools import capture_stdout
try:
    from typing import Callable  # referenced in type-comments below
except ImportError:
    pass  # Py2: type comments are ignored at runtime

warnings.filterwarnings("ignore",category=DeprecationWarning)

lsolvers = []  # type: list[tuple[str, dict, set]]
try:
  ca.load_linsol("csparse")
  lsolvers.append(("csparse",{},set()))
except:
  pass

"""
try:
  load_linsol("csparsecholesky")
  lsolvers.append(("csparsecholesky",{},{"posdef","symmetry"}))
except:
  pass
"""
try:
  ca.load_linsol("lapacklu")
  lsolvers.append(("lapacklu",{},set()))
except:
  pass

try:
  ca.load_linsol("lapackqr")
  lsolvers.append(("lapackqr",{},set()))
except:
  pass

try:
  ca.load_linsol("symbolicqr")
  lsolvers.append(("symbolicqr",{},set()))
except:
  pass

try:
  ca.load_linsol("lsqr")
  lsolvers.append(("lsqr",{},set()))
except:
  pass

try:
  ca.load_linsol("ma27")
  lsolvers.append(("ma27",{},{"symmetry"}))
except:
  pass

try:
  ca.load_linsol("mumps")
  lsolvers.append(("mumps",{},{"symmetry"}))
except:
  pass

try:
  ca.load_linsol("qr")
  lsolvers.append(("qr",{},set()))
except:
  pass

try:
  ca.load_linsol("ldl")
  lsolvers.append(("ldl",{},{"posdef","symmetry"}))
except:
  pass


def nullspacewrapper(name, sp, options):
  # type: (str, ca.Sparsity, dict) -> ca.Function
  a = ca.SX.sym("a",sp)
  f = ca.Function(name, [a],[ca.nullspace(a)],options)
  return f

# Solver-factory entries: (constructor, options-template, feature-flags).
# The first slot is a Callable so `Solver(...)` downstream is typed as
# returning Function, not Unknown.
nsolvers = []  # type: list[tuple[Callable[[str, ca.Sparsity, dict], ca.Function], dict, set]]
nsolvers.append((nullspacewrapper,{},set()))

print("linear solvers", lsolvers)

class LinearSolverTests(casadiTestCase):

  def test_nullspace(self):

    for A in  [
                  ca.DM([[1,1.3],[2,5],[1,0.5],[1.8,1.7]]),
                  ca.DM([[1,1.3],[2,5],[1,0.5]]),
                  ca.DM([[1,1.3],[2,5],[1,0.5],[0.2,0.3],[-0.3,0.7]]),
                  ca.DM([[1,0],[0,0],[0,1],[0,0]]),
                  ca.DM([[1.3,0,0.4,1],[0.2,0.1,11,0],[0,1,0,0],[0.7,0.9,0,0],[1.1,0.99,0,0]])
              ]:
      n ,m = A.shape
      for Solver, options,req in nsolvers:
        if "symmetry" in req: continue
        solver = Solver("solver", A.T.sparsity(), options)
        solver_in = [0]*solver.n_in()  # type: list

        solver_in[0]=A.T

        solver_out = solver.call(solver_in)

        self.checkarray(A.T @ solver_out[0],ca.DM.zeros(m,n-m))
        self.checkarray(solver_out[0].T @ solver_out[0],ca.DM.eye(n-m))

        options["ad_weight"] = 0
        options["ad_weight_sp"] = 0
        solver = Solver("solver", A.T.sparsity(), options)

        Jf = jacobian_old(solver, 0, 0)

        options["ad_weight"] = 1
        options["ad_weight_sp"] = 1
        solver = Solver("solver", A.T.sparsity(), options)

        Jb = jacobian_old(solver, 0, 0)

        Jf_in = [0]*Jf.n_in()  # type: list

        Jf_in[0]=A.T
        Jb_in = [0]*Jb.n_in()  # type: list

        Jb_in[0]=A.T

        Jf_out = Jf.call(Jf_in)
        Jb_out = Jb.call(Jb_in)

        self.checkarray(Jf_out[0],Jb_out[0])
        self.checkarray(Jf_out[1],Jb_out[1])

        d = solver.forward(1)

        r = numpy.random.rand(*A.shape)

        d_in = [A.T, 5, r.T]

        d_out = d.call(d_in)

        exact = d_out[0]

        solver_out = solver(A.T)
        nom = solver_out

        eps = 1e-6
        solver_out = solver((A+eps*r).T)
        pert = solver_out

        fd = (pert-nom)/eps

        #print exact, fd

        #print numpy.linalg.svd(horzcat(*[exact, fd]).T)[1]

        #print "fd:", mtimes(fd.T,fd), numpy.linalg.eig(mtimes(fd.T,fd))[0]
        #print "exact:", mtimes(exact.T,exact), numpy.linalg.eig(mtimes(exact.T,exact))[0]
        #print "fd:", mtimes(fd,fd.T), numpy.linalg.eig(mtimes(fd,fd.T))[0]
        #print "exact:", mtimes(exact,exact.T), numpy.linalg.eig(mtimes(exact,exact.T))[0]

        V = numpy.random.rand(A.shape[0]-A.shape[1],A.shape[0]-A.shape[1])
        V = V+V.T
        print(V)
        #V = DM.eye(A.shape[0]-A.shape[1])
        a = ca.mtimes([nom,V,fd.T])+ca.mtimes([fd,V,nom.T])
        b = ca.mtimes([nom,V,exact.T])+ca.mtimes([exact,V,nom.T])

        print("here:", a-b)

        #self.checkarray(a,b,digits=5)

        V = numpy.random.rand(A.shape[0],A.shape[0])
        V = V+V.T
        V = ca.DM.eye(A.shape[0])
        a = ca.mtimes([nom.T,V,fd])+ca.mtimes([fd.T,V,nom])
        b = ca.mtimes([nom.T,V,exact])+ca.mtimes([exact.T,V,nom])

        self.checkarray(a,b,digits=5)

  def test_simple_solve(self):
    A_ = ca.DM([[3,7],[1,2]])
    b_ = ca.DM([1,0.5])

    A = ca.MX.sym("A",A_.sparsity())
    b = ca.MX.sym("b",b_.sparsity())

    for Solver, options,req in lsolvers:
      C = ca.solve(A,b,Solver,options)
      if "symmetry" in req:
        A0 = A_.T+A_
      else:
        A0 = A_
      f = ca.Function("f", [A,b],[C])
      f_out = f(A0, b_)

      self.checkarray(f_out,np.linalg.solve(A0,b_))
      self.checkarray(A0 @ f_out,b_)

  def test_pseudo_inverse(self):
    numpy.random.seed(0)
    A_ = ca.DM(numpy.random.rand(4,6))

    A = ca.MX.sym("A",A_.sparsity())
    As = ca.SX.sym("A",A_.sparsity())

    for Solver, options,req in lsolvers:
      if "symmetry" in req: continue
      print(Solver)
      B = ca.pinv(A,Solver,options)

      f = ca.Function("f", [A],[B])
      f_out = f(A_)

      self.checkarray(A_ @ f_out,ca.DM.eye(4))

      f = ca.Function("f", [As],[ca.pinv(As)])
      f_out = f(A_)

      self.checkarray(A_ @ f_out,ca.DM.eye(4))

      ca.solve(A @ A.T,A,Solver,options)
      ca.pinv(A_,Solver,options)

      #self.checkarray(mtimes(A_,pinv(A_,Solver,options)),DM.eye(4))

    A_ = ca.DM(numpy.random.rand(3,5))

    A = ca.MX.sym("A",A_.sparsity())
    As = ca.SX.sym("A",A_.sparsity())

    for Solver, options,req in lsolvers:
      print(Solver)
      if "symmetry" in req: continue
      B = ca.pinv(A,Solver,options)

      f = ca.Function("f", [A],[B])
      f_out = f(A_)
      self.checkarray(A_ @ f_out,ca.DM.eye(3))

      f = ca.Function("f", [As],[ca.pinv(As)])
      f_out = f(A_)

      self.checkarray(A_ @ f_out,ca.DM.eye(3))

      #self.checkarray(mtimes(pinv(A_,Solver,options),A_),DM.eye(3))

  def test_simple_solve_dmatrix(self):
    A = ca.DM([[3,7],[1,2]])
    b = ca.DM([1,0.5])
    for Solver, options, req in lsolvers:
      print(Solver)
      if "symmetry" in req:
        A0 = A.T+A
      else:
        A0 = A
      C = ca.solve(A0,b,Solver,options)

      sol = np.linalg.solve(A0,b)
      self.checkarray(C,sol)
      self.checkarray(A0 @ sol,b)

  def test_simple_trans(self):
    A = ca.DM([[3,1],[7,2]])
    for Solver, options,req in lsolvers:
      if "symmetry" in req:
        A0 = A.T+A
      else:
        A0 = A
      solver = ca.Linsol("solver", Solver, A0.sparsity(), options)
      with self.assertInException("No stats available since Linsol did not solve a problem yet."):
          solver.stats()
      b = ca.DM([1,0.5])
      x = solver.solve(A0.T, b)
      res = np.linalg.solve(A0.T,b)
      print(solver.stats())
      self.checkarray(x, res)

  def test_simple(self):
    A = ca.DM([[3,1],[7,2]])
    for Solver, options, req in lsolvers:
      print(Solver)
      if "symmetry" in req:
        A0 = A.T+A
      else:
        A0 = A
      solver = ca.Linsol("solver", Solver, A0.sparsity(), options)
      b = ca.DM([1,0.5])
      x = solver.solve(A0, b)
      res = np.linalg.solve(A0,b)
      self.checkarray(x, res)

  @memory_heavy()
  def test_simple_function_indirect(self):

    for Solver, options,req in lsolvers:
      A_ = ca.DM([[3,1],[7,2]])
      A = ca.MX.sym("A",A_.sparsity())
      b_ = ca.DM([1,0.5])
      b = ca.MX.sym("b",b_.sparsity())
      if "symmetry" in req: A_ = A_.T + A_
      print(Solver)
      solver = ca.Linsol("solver", Solver, A.sparsity(), options)
      solver_in = {}
      solver_in["A"]=A_
      solver_in["B"]=b_

      sol = {"X": solver.solve(A,b)}
      sol["A"] = A
      sol["B"] = b
      relay = ca.Function("relay", sol, ["A","B"], ["X"])

      A_0 = A[0,0]
      A_1 = A[0,1]
      A_2 = A[1,0]
      A_3 = A[1,1]

      b_0 = b[0]
      b_1 = b[1]

      solution = ca.Function("solution", {"A":A, "B":b, "X":ca.vertcat(*[(((A_3/((A_0*A_3)-(A_2*A_1)))*b_0)+(((-A_1)/((A_0*A_3)-(A_2*A_1)))*b_1)),((((-A_2)/((A_0*A_3)-(A_2*A_1)))*b_0)+((A_0/((A_0*A_3)-(A_2*A_1)))*b_1))])}, ["A", "B"], ["X"])


      self.checkfunction(relay,solution,inputs=solver_in)
      self.check_serialize(relay,inputs=solver_in)

      if Solver in ["qr","ldl"]:
        self.check_codegen(relay,inputs=solver_in)

  @memory_heavy()
  def test_simple_solve_node(self):

    for Solver, options, req in lsolvers:

      for A_,b_ in [
                       (ca.DM([[3,1],[7,2]]),ca.DM([[1,0.3],[0.5,0.7]])),
                       (ca.sparsify(ca.DM([[3,0],[7,2]])),ca.DM([[1,0.3],[0.5,0.7]])),
                       (ca.DM([[3,1],[7,2]]),ca.sparsify(ca.DM([[1,0],[0,0.7]])))
                   ]:
        if "symmetry" in req: A_ = A_.T+A_

        A = ca.MX.sym("A",A_.sparsity())
        b = ca.MX.sym("b",b_.sparsity())
        print(Solver)
        solver = ca.Linsol("solver", Solver, A.sparsity(), options)
        for tr in [True, False]:
          x = solver.solve(A,b,tr)
          f = ca.Function("f", [A,b],[x])
          f_out = f(A_, b_)
          x_ = solver.solve(A_,b_,tr)
          self.checkarray(x_, f_out)

          if tr:
            A_0 = A[0,0]
            A_1 = A[1,0]
            A_2 = A[0,1]
            A_3 = A[1,1]
          else:
            A_0 = A[0,0]
            A_1 = A[0,1]
            A_2 = A[1,0]
            A_3 = A[1,1]

          b_0 = b[0,0]
          b_1 = b[1,0]

          c_0 = b[0,1]
          c_1 = b[1,1]

          solution = ca.Function("solution", [A,b],[ca.blockcat([[(((A_3/((A_0*A_3)-(A_2*A_1)))*b_0)+(((-A_1)/((A_0*A_3)-(A_2*A_1)))*b_1)),(((A_3/((A_0*A_3)-(A_2*A_1)))*c_0)+(((-A_1)/((A_0*A_3)-(A_2*A_1)))*c_1))],[((((-A_2)/((A_0*A_3)-(A_2*A_1)))*b_0)+((A_0/((A_0*A_3)-(A_2*A_1)))*b_1)),((((-A_2)/((A_0*A_3)-(A_2*A_1)))*c_0)+((A_0/((A_0*A_3)-(A_2*A_1)))*c_1))]])])

          solution_in = [0]*solution.n_in()  # type: list

          solution_in[0]=A_
          solution_in[1]=b_

          self.checkfunction(f,solution,inputs=solution_in)

          if "SymbolicQR" not in str(Solver) : continue
          solversx = f.expand('expand_'+f.name())
          solversx_in = [0]*solversx.n_in()  # type: list

          solversx_in[0]=A_
          solversx_in[1]=b_

          self.checkfunction(solversx,solution,digits_sens = 7)

  def test_triangular_solve_jacobian(self):
    # Sparsity propagation must not use live variables as scratch space
    A_ = ca.DM([[2,-1,3],[1,4,-2],[5,1,3]])
    b_ = ca.DM([[1,2],[3,-1],[2,4]])
    for sp in [ca.Sparsity.diag(3), ca.Sparsity.lower(3), ca.Sparsity.upper(3)]:
      for tr in [False, True]:
        J = {}
        for X in [ca.SX, ca.MX]:
          A = X.sym("A",sp)
          b = X.sym("b",3,2)
          x = ca.solve(A.T if tr else A,b)
          J[X] = ca.Function("J",[A,b],[x,ca.jacobian(x,b)])
        self.checkfunction(J[ca.MX],J[ca.SX],inputs=[ca.project(A_,sp),b_])

  def test_unit_triangular_solve_sparsity(self):
    # I-A with a strictly triangular A uses dedicated nodes
    strictly_lower = ca.tril(ca.DM.ones(3,3),False).sparsity()
    for sp in [strictly_lower, strictly_lower.T]:
      A = ca.MX.sym("A",sp)
      b = ca.MX.sym("b",3,2)
      M = ca.DM.eye(3)-A
      for tr in [False, True]:
        x = ca.solve(M.T if tr else M,b)
        self.assertTrue("I - " in str(x))
        f = ca.Function("f",[A,b],[x,ca.sum1(ca.sum2(x))])
        fsx = f.expand()
        for i in range(2):
          for j in range(2):
            self.check_sparsity(f.jac_sparsity(i,j),fsx.jac_sparsity(i,j))

  def test_unit_triangular_solve_derivatives(self):
    # The derivative of I-A is -A_hat
    A_ = ca.DM([[2,-1,3],[1,4,-2],[5,1,3]])
    b_ = ca.DM([[1,2],[3,-1],[2,4]])
    strictly_lower = ca.tril(ca.DM.ones(3,3),False).sparsity()
    for sp in [strictly_lower, strictly_lower.T]:
      A = ca.MX.sym("A",sp)
      b = ca.MX.sym("b",3,2)
      M = ca.DM.eye(3)-A
      for tr in [False, True]:
        x = ca.solve(M.T if tr else M,b)
        self.assertTrue("I - " in str(x))
        f = ca.Function("f",[A,b],[x])
        self.checkfunction(f,f.expand(),inputs=[ca.project(A_,sp),b_])

  def test_diagonal_inverse_jacobian(self):
    J = {}
    Js = {}
    for X in [ca.SX, ca.MX]:
      x = X.sym("x",2)
      y = ca.vertcat(ca.sin(x),ca.vec(ca.inv(ca.diag(x))))
      J[X] = ca.Function("J",[x],[ca.densify(ca.jacobian(y,x))])
      # Scalar
      x = X.sym("x")
      Js[X] = ca.Function("J",[x],[ca.jacobian(ca.inv(x),x)])
    self.checkfunction(J[ca.MX],J[ca.SX],inputs=[ca.DM([1,2])])
    self.checkfunction(Js[ca.MX],Js[ca.SX],inputs=[2])

  def test_large_sparse(self):

    n = 10

    for Solver, options,req in lsolvers:
      numpy.random.seed(1)
      A = self.randDM(n,n,sparsity=0.5)
      if "symmetry" in req: A = A.T+A
      b = self.randDM(n,3,sparsity=0.5)

      As = ca.MX.sym("A",A.sparsity())
      bs = ca.MX.sym("B",b.sparsity())

      C = ca.solve(A,b,Solver,options)

      self.checkarray(A @ C,b)

      f = ca.Function("f", [As,bs],[ca.solve(As,bs,Solver,options)])
      f_out = f(A, b)

      self.checkarray(A @ f_out,b)

  def test_ma27(self):
      n = np.nan

      A = ca.DM([[2, 3, n, n, n],
             [3, 0, 4, n, 6],
             [n, 4, 1, 5, n],
             [n, n, 5, 0, n],
             [n, 6, n, n, 1]])
      A = A[ca.sparsify(A==A).sparsity()]

      b = ca.DM([8,45,31,15,17])

      ref = np.linalg.solve(A,b)
      for Solver, options, req in lsolvers:
        if "posdef" in req: continue
        As = ca.MX.sym("A",A.sparsity())
        bs = ca.MX.sym("B",b.sparsity())
        C = ca.solve(A,b,Solver,options)
        self.checkarray(ref,C)


  def test_large_sparse2(self):
    numpy.random.seed(1)
    n = 10

    for Solver, options, req in lsolvers:

      print(Solver)
      A = self.randDM(n,n,sparsity=0.5)
      b = self.randDM(n,3)
      if "posdef" in req:
        A = A.T @  A
        A = ca.densify(A)
      elif "symmetry" in req:
        A = A.T+A
        A[ca.Sparsity.diag(n)] =1e-8
        A = ca.densify(A)

      As = ca.MX.sym("A",A.sparsity())
      bs = ca.MX.sym("B",b.sparsity())
      C = ca.solve(A,b,Solver,options)
      digits = 7 if "ma" in str(Solver) else 10

      self.checkarray(A @ C,b,digits=digits)

      for As_,A_ in [(As,A),(ca.densify(As),ca.densify(A)),(ca.densify(As).T,ca.densify(A).T),(ca.densify(As.T),ca.densify(A.T)),(As.T,A.T)]:
        f = ca.Function("f", [As,bs],[ca.solve(As_,bs,Solver,options)])
        f_out = f(A, b)

        self.checkarray(A_ @ f_out,b,digits=digits)

  def test_dimmismatch(self):
    A = ca.DM.eye(5)
    b = ca.DM.ones((4,1))
    As = ca.MX.sym("A",A.sparsity())
    bs = ca.MX.sym("b",b.sparsity())

    for Solver, options, req in lsolvers:
      with self.assertRaises(Exception):
        ca.solve(A,b,Solver,options)

      with self.assertRaises(Exception):
        ca.solve(As,bs,Solver,options)

  def test_cache(self):
    n = 5

    As = [np.random.random((n,n)) for i in range(10)]

    A = ca.MX.sym("A",n,n)
    f = ca.Function('f',[A],[ca.solve(A, ca.DM.ones(n), "qr", {"cache": 2})])

    S1 = f(As[0])
    r = f(As[0])
    self.checkarray(S1, r)

    S2 = f(As[1])
    r = f(As[1])
    self.checkarray(S2, r)
    r = f(As[0])
    self.checkarray(S1, r)

    S3 = f(As[2])
    r = f(As[2])
    self.checkarray(S3, r)
    r = f(As[0])
    self.checkarray(S1, r)
    r = f(As[1])
    self.checkarray(S2, r)

    self.check_codegen(f, inputs=[As[0]])
    self.check_serialize(f, inputs=[As[0]])

  @memory_heavy()
  def test_thread_safety(self):
    x = ca.MX.sym('x')
    y = ca.MX.sym('y')


    for Solver, options, req in lsolvers:
      if "mumps" in str(Solver): continue
      print(Solver)
      f = ca.Function('f', [x, y], [x ** 2 - y])
      finv = ca.rootfinder('finv', "newton", f, {"linear_solver": Solver, "linear_solver_options": options})

      finv_par = finv.map(200, 'thread',4)
      res = finv_par(numpy.ones(200), numpy.linspace(0, 10, 200))
      self.checkarray(ca.norm_inf(res.T-ca.sqrt(numpy.linspace(0, 10, 200))),0, digits=5)

      z = ca.solve(ca.blockcat([[1+x,0],[0,1+y]]),ca.vertcat(x,y), Solver, options)
      f = ca.Function('f',[x,y],[z])
      f_par = f.map(200, 'thread',4)
      res = f_par(numpy.linspace(10, 0, 200), numpy.linspace(0, 10, 200))


  def test_issue2664(self):

    bnum = ca.DM.rand(3,3)

    x = ca.MX.sym('x',3,3)
    for b in [ca.MX.sym('b',3,3),ca.MX.sym('b',ca.Sparsity.lower(3)),ca.MX.sym('b',ca.Sparsity.upper(3))]:
      f = ca.Function('f',[x,b],[ca.solve(x,b,'symbolicqr')])

      for bn in [bnum,bnum[ca.Sparsity.lower(3)],bnum[ca.Sparsity.upper(3)]]:

        A = ca.evalf(f(ca.diagcat(1,2,3),ca.SX(bn)))
        B = f(ca.diagcat(1,2,3),bn)
        self.checkarray(A,B)

  @memory_heavy()
  def test_issue3489(self):

    import casadi as ca

    E_f = ca.SX.sym("E_f")
    E_r = ca.SX.sym("E_r")
    T = ca.SX.sym("T")
    k_f = ca.SX.sym("k_f")
    k_r = ca.SX.sym("k_r")

    k0_f = ca.SX.sym("k0_f")
    k0_r = ca.SX.sym("k0_r")
    x_1 = ca.SX.sym("x_1")
    x_2 = ca.SX.sym("x_2")
    x_3 = ca.SX.sym("x_3")
    x_4 = ca.SX.sym("x_4")
    r_1 = ca.SX.sym("r_1")
    r_2 = ca.SX.sym("r_2")
    r_3 = ca.SX.sym("r_3")
    r_4 = ca.SX.sym("r_4")

    y_1 = ca.SX.sym("y_1")
    y_2 = ca.SX.sym("y_2")
    y_3 = ca.SX.sym("y_3")
    y_4 = ca.SX.sym("y_4")


    eq1 = k_f - k0_f -E_f + T
    eq2 = k_r - k0_r -E_r + T
    eq3 = r_1 - k_f + (-x_1) + (-x_2) - k_r + (x_3) + (x_4)
    eq4 = r_2 - k_f + (-x_1) + (-x_2) - k_r + (x_3) + (x_4)
    eq5 = r_3 - k_f + (-x_1) + (-x_2) - k_r + (x_3) + (x_4)
    eq6 = r_4 - k_f + (-x_1) + (-x_2) - k_r + (x_3) + (x_4)
    eq7 = 1 * 0.2 - 1 * x_1 + r_1
    eq8 = 1 * 0.8 - 1 * x_2 + r_2
    eq9 = -1 * x_3 + r_3
    eq10 = -1 * x_4 + r_4

    eq11 = x_1 - y_1
    eq12 = x_2 - y_2
    eq13 = x_3 - y_3
    eq14 = x_4 - y_4

    all_vars = [k_f, k_r, x_1, x_2, x_3, x_4, r_1, r_2, r_3, r_4]
    all_vars.extend([y_1, y_2, y_3, y_4])


    all_eq = []

    all_eq.extend([eq11, eq12, eq13, eq14])
    all_eq.extend([eq3, eq4, eq5, eq6, eq7, eq8, eq9, eq10])
    all_eq.extend([eq1, eq2,])

    x = ca.vcat(all_vars)
    p = ca.vcat([E_f, E_r, k0_f, k0_r, T])
    g = ca.vcat(all_eq)

    A = ca.evalf(ca.jacobian(g,x))
    B = ca.evalf(ca.jacobian(g,p))

    Amx = ca.MX.sym("A",A.sparsity())
    Bmx = ca.MX.sym("B",B.sparsity())

    rf = {"x": x, "p": p, "g": g}

    sim = ca.rootfinder("s", "fast_newton", rf, {"ad_weight_sp":0})
    S1 = sim.jac_sparsity(0,1)
    sim = ca.rootfinder("s", "fast_newton", rf, {"ad_weight_sp":1})
    S2 = sim.jac_sparsity(0,1)
    
    self.assertTrue(S1==S2)
    
    np.random.seed(1)
    m = 14
    p = 13
    for i in range(25):
        while True:
            A = self.randDM(m,m,sparsity=0.15)
            if ca.sprank(A)==m:
              break
        B = self.randDM(m,p,sparsity=0.1)
        C = ca.sparsify(ca.solve(A,B),1e-7).sparsity()
    
        P = ca.MX.sym("p", p)

        f0 = ca.Function("f",[P],[ca.solve(A, B @ P)], {"ad_weight_sp": 0})
        S1=f0.jac_sparsity(0,0)
 
        f1 = ca.Function("f",[P],[ca.solve(A, B @ P)], {"ad_weight_sp": 1})
        S2=f1.jac_sparsity(0,0)
      
        self.assertTrue(S1==S2)
        self.assertTrue(C.is_subset(S1))
    
    
  def test_empty_system(self):
    L = ca.Linsol("L", "qr", ca.Sparsity(0, 0))
    self.assertEqual(L.solve(ca.DM(0, 0), ca.DM(0, 2)).shape, (0, 2))

  def test_issue2734(self):
    example_input = ca.blockcat([[     8  ,  1  ,   6],[
         3 ,    5  ,   7],[
         4  ,   9   ,  2]])

    ## SX
    a=ca.SX.sym('a',3,3)
    f=ca.Function('f',[a],[ca.pinv(a)])
    res1 = f(example_input)

    ## MX without expand
    am=ca.MX.sym('am',3,3)
    fm=ca.Function('f',[am],[ca.pinv(am,'symbolicqr')])
    res2 = fm(example_input)

    ## MX with expand (gives incorrect result)
    am=ca.MX.sym('am',3,3)
    fm=ca.Function('f',[am],[ca.pinv(am,'symbolicqr')])
    fm=fm.expand(); 
    res3 = fm(example_input)
    
    self.checkarray(res1,res2)
    self.checkarray(res1,res3)

  def test_serialize_triangular_solve(self):
    A_ = ca.DM([[2,-1,3],[1,4,-2],[5,1,3]])
    b_ = ca.DM([[1,2],[3,-1],[2,4]])
    b = ca.MX.sym("b",3,2)
    strictly_lower = ca.tril(ca.DM.ones(3,3),False).sparsity()
    for sp in [ca.Sparsity.lower(3), ca.Sparsity.upper(3), ca.Sparsity.diag(3),
               strictly_lower, strictly_lower.T, ca.Sparsity.dense(3,3)]:
      A = ca.MX.sym("A",sp)
      unity = sp in [strictly_lower, strictly_lower.T]
      M = ca.DM.eye(3)-A if unity else A
      for tr in [False, True]:
        x = ca.solve(M.T if tr else M,b)
        f = ca.Function("f",[A,b],[x])
        fs = ca.Function.deserialize(f.serialize())
        self.assertEqual(fs.str(True),f.str(True))
        self.checkarray(fs(ca.project(A_,sp),b_),f(ca.project(A_,sp),b_))
        self.check_serialize(f,[ca.project(A_,sp),b_])
    # inv of a scalar uses the same node
    x = ca.MX.sym("x")
    f = ca.Function("f",[x],[ca.inv(x)])
    self.checkarray(ca.Function.deserialize(f.serialize())(4),0.25)

  def test_tridiag(self):
    ca.load_linsol("tridiag")
    for n in [1, 2, 3, 6]:
      A = ca.sparsify(ca.DM(np.diag(4.0+np.arange(n)) + np.diag(np.linspace(0.5, 1, n-1), 1) + np.diag(np.linspace(-1, 0.3, n-1), -1)))
      B = ca.DM(np.arange(2*n).reshape(n, 2))
      solver = ca.Linsol("solver", "tridiag", A.sparsity())
      for tr in [False, True]:
        self.checkarray(solver.solve(A, B, tr), ca.solve(A.T if tr else A, B))
    # Other patterns are rejected
    for sp in [ca.Sparsity.dense(3, 3), ca.Sparsity.diag(3)]:
      with self.assertInException("tridiagonal"):
        ca.Linsol("solver", "tridiag", sp)

  @requires_linsol("lapacklu")
  def test_linsol_options(self):
    A = ca.DM([[4, 1, 0, 0.1], [1, -3, 0.5, 0], [0, 0.5, 2, 0], [0.1, 0, 0, -1]])
    B = ca.DM(np.arange(8).reshape(4, 2))
    solver = ca.Linsol("solver", "ldl", A.sparsity())
    solver.sfact(A)
    solver.nfact(A)
    self.assertEqual(solver.neig(A), 2)
    self.assertEqual(solver.rank(A), 4)
    for opts in [{"verbose": True}, {}]:
      with capture_stdout():
        self.checkarray(ca.Linsol("solver", "csparse", A.sparsity(), opts).solve(A, B), ca.solve(A, B))
    S = ca.DM([[1, 2], [2, 4]])
    for opts in [{}, {"verbose": True}]:
      with self.assertInException("factorization failed, check if Jacobian is singular"):
        ca.Linsol("solver", "csparse", S.sparsity(), opts).solve(S, ca.DM([1, 1]))
    S = ca.DM(ca.Sparsity.dense(2, 2), [1, 1, 0, 0])
    with self.assertInException("the matrix was found to be structurally rank deficient"):
      ca.Linsol("solver", "csparse", S.sparsity()).solve(S, ca.DM([1, 1]))
    with capture_stdout():
      with self.assertInException("Sparsity of the linear system"):
        ca.Linsol("solver", "csparse", S.sparsity(), {"verbose": True}).solve(S, ca.DM([1, 1]))
    for v, msg in [(np.nan, "Nonzero 1 is not-a-number"), (ca.inf, "Nonzero 1 is infinite")]:
      with self.assertInException(msg):
        ca.Linsol("solver", "csparse", S.sparsity()).solve(ca.DM(S.sparsity(), [1, v, 2, 3]), ca.DM([1, 1]))
    for tr in [False, True]:
      self.checkarray(ca.Linsol("solver", "lapacklu", A.sparsity(), {"equilibration": False}).solve(A, B, tr), ca.solve(A.T if tr else A, B))
    Z = ca.DM([[1, 2], [0, 0]])
    with capture_stdout():
      with self.assertInException("1-th row (zero-based) is exactly zero"):
        ca.Linsol("solver", "lapacklu", Z.sparsity()).solve(Z, ca.DM([1, 1]))
      with self.assertInException("'nfact' failed"):
        ca.Linsol("solver", "lapacklu", Z.sparsity(), {"allow_equilibration_failure": True}).solve(Z, ca.DM([1, 1]))

  @requires_linsol("lapacklu")
  def test_lapacklu_equilibration(self):
    self.message("lapacklu row/column equilibration")
    A = ca.DM([[1, 1e20], [1, 1]])
    solver = ca.Linsol("solver", "lapacklu", A.sparsity())
    self.checkarray(solver.solve(A, ca.DM([1e20, 2])), ca.DM([1, 1]))
    self.checkarray(solver.solve(A, ca.DM([2, 1e20+1]), True), ca.DM([1, 1]))
    B = ca.DM([[1, 2], [3, 4]])
    for A in [ca.DM([[1e-8, 2e-8], [3e8, 1e8]]), ca.DM([[1, 1e-10], [1, 3e-10]])]:
      for tr in [False, True]:
        X = solver.solve(A, B, tr)
        # Backward error: X is O(1e8) here, so an absolute residual check is platform-dependent
        R = ca.mtimes(A.T if tr else A, X) - B
        self.assertLess(float(ca.norm_inf(R) / (ca.norm_inf(A) * ca.norm_inf(X))), 1e-14)

  def test_csparse_det(self):
    for M in [[[0, 1], [1, 0]], [[1, 2], [3, 4]], [[0, 2, 1], [1, 0, 0], [0, 1, 3]], [[0, 1, 0], [0, 0, 1], [1, 0, 0]]]:
      A = ca.sparsify(ca.DM(M))
      self.checkarray(ca.Linsol("solver", "csparse", A.sparsity()).det(A), ca.det(ca.DM(M)))

  def test_ldl_preordering(self):
    n = 6
    A = ca.DM.eye(n)*5
    A[0, :] = 1
    A[:, 0] = 1
    A[0, 0] = 10
    A = ca.sparsify(A)
    b = ca.DM.ones(n)
    Am = ca.MX.sym("A", A.sparsity())
    x = ca.MX.sym("x", n)
    nnz_lt = []
    for opts in [{}, {"preordering": False}, {"incomplete": True}, {"incomplete": True, "preordering": False}]:
      f = ca.Function("f", [Am, x], [ca.solve(Am, x, "ldl", opts)])
      g = ca.CodeGenerator("f")
      g.add(f)
      nnz_lt.append(int(re.findall(r"casadi_real lt\[(\d+)\]", g.dump())[0]))
      if opts != {"incomplete": True, "preordering": False}:
        self.checkarray(f(A, b), ca.solve(A, b))
    # Arrowhead matrix: fill-in unless the dense row/column is ordered last
    self.assertEqual(nnz_lt, [5, 15, 5, 5])
    # Incomplete factorization without preordering drops the fill-in
    self.assertTrue(float(ca.norm_inf(f(A, b) - ca.solve(A, b))) > 1e-3)

  def test_csparsecholesky(self):
    ca.load_linsol("csparsecholesky")
    for n in [1, 3, 6]:
      M = np.random.RandomState(n).rand(n, n)
      A = ca.DM(M @ M.T + n*np.eye(n))
      if n>1: A[0, n-1] = 0; A[n-1, 0] = 0
      A = ca.sparsify(A)
      B = ca.DM(np.arange(2*n).reshape(n, 2))
      solver = ca.Linsol("solver", "csparsecholesky", A.sparsity())
      for tr in [False, True]:
        self.checkarray(solver.solve(A, B, tr), ca.solve(A, B))
    solver = ca.Linsol("solver", "csparsecholesky", ca.Sparsity.dense(2, 2))
    with self.assertInException("'nfact' failed"):
      solver.solve(ca.DM([[1, 2], [2, 1]]), ca.DM([1, 1]))

  def test_linsol_unsupported(self):
    self.message("Linsol base class fallbacks")
    A = ca.DM([[4, 1], [1, 3]])
    x = ca.MX.sym("x", 2)
    for Solver, options, req in lsolvers:
      if Solver in ["ma27", "mumps"]: continue
      solver = ca.Linsol("solver", Solver, A.sparsity(), dict(options, record_time=True))
      cls = solver.str().split()[-1]
      self.assertEqual(solver.str(), "Linear solver " + cls)
      self.assertEqual(solver.str(True), "Linear solver " + cls + "\n")
      if Solver != "ldl":
        solver.nfact(A)
        for f in [solver.neig, solver.rank]:
          with self.assertInException("not defined for " + cls):
            f(A)
      if Solver not in ["qr", "csparse"]:
        with self.assertInException("'det' not defined for " + cls):
          solver.det(A)
      self.checkarray(solver.solve(A, ca.DM([1, 2])), ca.solve(A, ca.DM([1, 2])))
      self.assertEqual(solver.stats()["n_call_solve"], 1)
      if Solver in ["csparse", "csparsecholesky", "lapacklu", "lapackqr", "symbolicqr"]:
        cg = ca.CodeGenerator("cg")
        cg.add(ca.Function("f", [x], [solver.solve(ca.MX(A), x)]))
        self.assertTrue(("#error " + cls + " does not support code generation") in cg.dump())
    S = ca.DM([[1, 2], [2, 4]])
    with self.assertInAnyOutput("Linear combination of columns:\n[-0.894427, 0.447214]"):
      ca.Linsol("solver", "qr", S.sparsity(), {"verbose": True}).solve(S, ca.DM([1, 1]))
    solver = ca.Linsol("solver", "ldl", A.sparsity())
    for M, neig, rank in [(ca.DM([[1, 2], [2, 1]]), 1, 2), (ca.DM([[1, 1], [1, 1]]), 0, 1)]:
      solver.nfact(M)
      self.assertEqual(solver.neig(M), neig)
      self.assertEqual(solver.rank(M), rank)

  @requires_linsol("lapackqr")
  def test_linsol_codegen_det(self):
    self.message("Linsol determinant and code generation")
    A = ca.DM([[4, 1, 0], [1, -3, 2], [0.5, 0, 2]])
    a = ca.MX.sym("a", A.sparsity())
    b = ca.MX.sym("b", 3)
    for Solver, opts in [("qr", {"eps": 1e-14}), ("csparse", {}), ("lsqr", {}), ("lapackqr", {"max_nrhs": 2})]:
      solver = ca.Linsol("solver", Solver, A.sparsity(), opts)
      if Solver in ["qr", "csparse"]:
        self.checkarray(solver.det(A), ca.det(A))
      self.checkarray(solver.solve(A, ca.DM([[1, 2], [3, 4], [5, 6]])), ca.solve(A, ca.DM([[1, 2], [3, 4], [5, 6]])))
      if Solver in ["qr", "lsqr"]:
        outs = [solver.solve(a, b), solver.solve(a, b, True)]
        if Solver == "qr": outs.append(solver.det(a))
        f = ca.Function("f", [a, b], outs)
        self.checkarray(f(A, ca.DM([1, 2, 3]))[0], ca.solve(A, ca.DM([1, 2, 3])))
        self.checkarray(f(A, ca.DM([1, 2, 3]))[1], ca.solve(A.T, ca.DM([1, 2, 3])))
        if Solver == "qr": self.checkarray(f(A, ca.DM([1, 2, 3]))[2], ca.det(A))
        self.check_codegen(f, inputs=[A, ca.DM([1, 2, 3])], digits=10)

  def test_linsol_solve_sparsity(self):
    # A with a pattern other than the solver's was read as if it had the solver's pattern
    A = ca.SX.sym("A", 2, 2)
    b = ca.SX.sym("b", 2)
    ref = ca.Function("ref", [A, b], [ca.solve(A, b)])
    A_ = ca.sparsify(ca.DM([[1, 0], [3, 4]]))
    b_ = ca.DM([1, 2])
    for sp in [ca.Sparsity.dense(2, 2), ca.Sparsity.lower(2)]:
      for A0 in [A_, ca.densify(A_)]:
        l = ca.Linsol("l", "qr", sp)
        self.checkarray(l.solve(A0, b_), ref(A_, b_))
        Am = ca.MX.sym("A", A0.sparsity())
        bm = ca.MX.sym("b", 2)
        f = ca.Function("f", [Am, bm], [l.solve(Am, bm), l.solve(Am, bm, True)])
        self.checkarray(f(A0, b_)[0], ref(A_, b_))
        self.checkarray(f(A0, b_)[1], ref(A_.T, b_))

  def test_trisolve_multi_rhs(self):
    # Exercise casadi_trilsolve and casadi_triusolve across single and multi-RHS paths
    n = 8
    L_sp = ca.Sparsity.lower(n)
    U_sp = ca.Sparsity.upper(n)
    Ls_sp = ca.tril(L_sp, True)
    Us_sp = ca.triu(U_sp, True)
    L = ca.MX.sym("L", L_sp)
    U = ca.MX.sym("U", U_sp)
    Ls = ca.MX.sym("Ls", Ls_sp)
    Us = ca.MX.sym("Us", Us_sp)
    B1 = ca.MX.sym("B1", n, 1)
    B4 = ca.MX.sym("B4", n, 4)
    I = ca.MX.eye(n)
    L1 = I - Ls
    U1 = I - Us

    f = ca.Function("f", [L, U, Ls, Us, B1, B4], [
        ca.solve(L, B1), ca.solve(L.T, B1), ca.solve(L, B4), ca.solve(L.T, B4),
        ca.solve(L1, B1), ca.solve(L1.T, B1), ca.solve(L1, B4), ca.solve(L1.T, B4),
        ca.solve(U, B1), ca.solve(U.T, B1), ca.solve(U, B4), ca.solve(U.T, B4),
        ca.solve(U1, B1), ca.solve(U1.T, B1), ca.solve(U1, B4), ca.solve(U1.T, B4),
    ])

    L_val = np.tril(np.random.default_rng(1).standard_normal((n, n)))
    np.fill_diagonal(L_val, 3.0 + np.abs(np.diag(L_val)))
    U_val = np.triu(np.random.default_rng(2).standard_normal((n, n)))
    np.fill_diagonal(U_val, 3.0 + np.abs(np.diag(U_val)))
    Ls_val = np.tril(L_val, -1)
    Us_val = np.triu(U_val, 1)
    B1_val = np.arange(1, n + 1, dtype=float).reshape(n, 1)
    B4_val = np.arange(1, 4 * n + 1, dtype=float).reshape(n, 4)

    inputs = [ca.sparsify(ca.DM(L_val)), ca.sparsify(ca.DM(U_val)),
              ca.project(ca.DM(Ls_val), Ls_sp), ca.project(ca.DM(Us_val), Us_sp),
              ca.DM(B1_val), ca.DM(B4_val)]
    expected = [
        np.linalg.solve(L_val, B1_val), np.linalg.solve(L_val.T, B1_val),
        np.linalg.solve(L_val, B4_val), np.linalg.solve(L_val.T, B4_val),
        np.linalg.solve(np.eye(n) - Ls_val, B1_val), np.linalg.solve(np.eye(n) - Ls_val.T, B1_val),
        np.linalg.solve(np.eye(n) - Ls_val, B4_val), np.linalg.solve(np.eye(n) - Ls_val.T, B4_val),
        np.linalg.solve(U_val, B1_val), np.linalg.solve(U_val.T, B1_val),
        np.linalg.solve(U_val, B4_val), np.linalg.solve(U_val.T, B4_val),
        np.linalg.solve(np.eye(n) - Us_val, B1_val), np.linalg.solve(np.eye(n) - Us_val.T, B1_val),
        np.linalg.solve(np.eye(n) - Us_val, B4_val), np.linalg.solve(np.eye(n) - Us_val.T, B4_val),
    ]
    for r, e in zip(f(*inputs), expected):
      self.checkarray(r, e, digits=12)
    self.check_codegen(f, inputs=inputs, digits=12)

if __name__ == '__main__':
    unittest.main()
