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
from numpy import inf, pi
import casadi as c
import numpy
import unittest
from types import *
from helpers import casadiTestCase, jacobian_old, known_bug, memory_heavy, requires_rootfinder

solvers= []
try:
  ca.load_rootfinder("kinsol")
  solvers.append(("kinsol",{"abstol":1e-10},[]))
except:
  pass
try:
  ca.load_nlpsol("ipopt")
  solvers.append(("nlpsol",{"nlpsol": "ipopt","nlpsol_options":{"print_time": False,"ipopt": {"print_level": 0}}},[]))
except:
  pass
try:
  solvers.append(("newton",{},[]))
except:
  pass

solvers.append(("fast_newton",{},("codegen")))

print(solvers)

class ImplicitFunctiontests(casadiTestCase):

  @memory_heavy()
  def test_linear(self):
    for Solver, options, features in solvers:
      self.message(Solver)
      x=ca.SX.sym("x",2)
      A_ = ca.DM([[1,2],[3,2.1]])
      C_ = ca.DM([[1.6,2.1],[1,1.3]])
      b_ = ca.DM([0.7,0.6])
      f=ca.Function("f", [x],[A_ @ x-b_, C_ @ x])
      solver=ca.rootfinder("solver", Solver, f, options)
      solver_out = solver(0)

      refsol = ca.Function("refsol", [x],[ca.solve(A_,b_), C_ @ ca.solve(A_,b_)])
      self.checkfunction(solver,refsol,inputs=[0],digits=10)
      if "newton" in Solver: self.check_serialize(solver,inputs=[0])
      if "codegen" in features: self.check_codegen(solver,inputs=[0])

      A = ca.SX.sym("A",2,2)
      b = ca.SX.sym("b",2)
      f=ca.Function("f", [x,A,b],[A @ x-b])
      solver=ca.rootfinder("solver", Solver, f, options)
      solver_in = [0]*3  # type: list
      solver_in[1]=A_
      solver_in[2]=b_

      refsol = ca.Function("refsol", [x,A,b],[ca.solve(A,b)])
      self.checkfunction(solver,refsol,inputs=solver_in,digits=10)
      if "newton" in Solver: self.check_serialize(solver,inputs=solver_in)
      if "codegen" in features: self.check_codegen(solver,inputs=solver_in)

      A = ca.SX.sym("A",2,2)
      b = ca.SX.sym("b",2)
      f=ca.Function("f", [x,A,b],[A @ x-b,C_ @ x])
      for ad_weight_sp in [0,1]:
        for ad_weight in [0,1]:
          print(ad_weight, ad_weight_sp)
          options2 = dict(options)
          options2["ad_weight_sp"] = ad_weight_sp
          options2["ad_weight"] = ad_weight
          solver=ca.rootfinder("solver", Solver, f, options2)
          solver_in = [0]*3  # type: list
          solver_in[1]=A_
          solver_in[2]=b_

          refsol = ca.Function("refsol", [x,A,b],[ca.solve(A,b),C_ @ ca.solve(A,b)])
          self.checkfunction(solver,refsol,inputs=solver_in,digits=10)
          if "newton" in Solver: self.check_serialize(solver,inputs=solver_in)
      if "codegen" in features: self.check_codegen(solver,inputs=solver_in)

  def test_missing_symbols(self):
    for Solver, options, features in solvers:
      self.message(Solver)
      x=ca.SX.sym("x")
      p=ca.SX.sym("p")
      f=ca.Function("f", [x], [ca.sin(x+p)],{"allow_free":True})
      with self.assertInException("[p] are free"):
        ca.rootfinder("solver", Solver, f, options)

  def test_scalar1(self):
    self.message("Scalar implicit problem, n=0")
    for Solver, options, features in solvers:
      self.message(Solver)
      x=ca.SX.sym("x")
      f=ca.Function("f", [x], [ca.sin(x)])
      solver=ca.rootfinder("solver", Solver, f, options)
      solver_out = solver(0)

      refsol = ca.Function("refsol", [x], [ca.ceil(x/pi-0.5)*pi])
      self.checkfunction(solver,refsol,inputs=[6],digits=10)

  def test_unsolved_stats(self):
    for Solver, options, features in solvers:
      self.message(Solver)
      x=ca.SX.sym("x")
      f=ca.Function("f", [x], [ca.sin(x)])
      solver=ca.rootfinder("solver", Solver, f, options)
      try:
          solver.stats()
      except:
          pass # no segfault
     
  def test_scalar2(self):
    self.message("Scalar implicit problem, n=1")
    for Solver, options, features in solvers:
      self.message(Solver)
      message = Solver
      x=ca.SX.sym("x")
      y=ca.SX.sym("y")
      n=0.2
      f=ca.Function("f", [y,x], [x-ca.arcsin(y)])
      solver=ca.rootfinder("solver", Solver, f, options)
      refsol = ca.Function("refsol", [y,x], [ca.sin(x)])
      self.checkfunction(solver,refsol,inputs=[0,n],digits=6,sens_der=False,failmessage=message)

  def test_scalar2_indirect(self):
    for Solver, options, features in solvers:
      self.message(Solver)
      message = Solver
      x=ca.SX.sym("x")
      y=ca.SX.sym("y")
      n=0.2
      f=ca.Function("f", [y,x], [x-ca.arcsin(y)])
      solver=ca.rootfinder("solver", Solver, f, options)

      X = ca.MX.sym("X")
      R = solver(ca.MX(),X)

      trial = ca.Function("trial", [X], [R])
      refsol = ca.Function("refsol", [x],[ca.sin(x)])
      self.checkfunction(trial,refsol,inputs=[n],digits=6,sens_der=False,failmessage=message)

  def test_large(self):
    for Solver, options, features in solvers:
      if 'kinsol' in str(Solver): continue
      if 'newton' in str(Solver): continue

      message = Solver
      N = 5
      s = ca.Sparsity.lower(N)
      x=ca.SX.sym("x",s)

      y=ca.SX.sym("y",s)
      y0 = ca.DM(ca.Sparsity.diag(N),0.1)

      f=ca.Function("f", [y.nz[:],x.nz[:]],[((((x+y0)) @ (x+y0).T-((y+y0)) @ (y+y0).T)[s]).nz[:]])
      options2 = dict(options)
      options2["constraints"] = [1]*s.nnz()
      solver=ca.rootfinder("options2", Solver, f, options2)

      X = ca.MX.sym("X",x.sparsity())
      R = solver(ca.MX(),X.nz[:])

      trial = ca.Function("trial", [X],[R])
      trial_in = ca.DM(trial.sparsity_in(0),[abs(ca.cos(i)) for i in range(x.nnz())])
      trial_out = trial(trial_in)

      f_in = [trial_out, trial_in.nz[:]]
      f_out = f(*f_in)

      f_in = [trial_in.nz[:], trial_in.nz[:]]
      f_out = f(*f_in)

      refsol = ca.Function("refsol", [X],[X.nz[:]])
      refsol_in = [0]*refsol.n_in()  # type: list

      refsol_in[0]=trial_in[0]

      self.checkfunction(trial,refsol,inputs=refsol_in,digits=6,sens_der=False,evals=1,failmessage=message)

  @known_bug()
  def test_vector2(self):
    self.message("Scalar implicit problem, n=1")
    for Solver, options, features in solvers:
      self.message(Solver)
      message = Solver
      x=ca.SX.sym("x")
      y=ca.SX.sym("y",2)
      y0 = ca.DM([0.1,0.4])
      yy = y + y0
      n=0.2
      f=ca.Function("f", [y,x],[ca.vertcat(x-ca.arcsin(yy[0]),yy[1]**2-yy[0])])
      solver=ca.rootfinder("solver", Solver, f, options)

      refsol = ca.Function("refsol", [y,x],[ca.vertcat(ca.sin(x),ca.sqrt(ca.sin(x)))-y0]) # ,sin(x)**2])
      self.checkfunction(solver,refsol,inputs=[n,0],digits=4,sens_der=False,failmessage=message)

  def testKINSol1c(self):
    self.message("Scalar KINSol problem, n=0, constraint")
    x=ca.SX.sym("x")
    f=ca.Function("f", [x],[ca.sin(x)])
    solver=ca.rootfinder("solver", "kinsol", f, {"constraints":[-1]})
    solver_out = solver(-6)
    self.assertAlmostEqual(solver_out[0],-2*pi,5)

  @requires_rootfinder("kinsol")
  def test_kinsol_max_iter(self):
    x = ca.MX.sym("x")
    opts = {"error_on_fail": False, "disable_internal_warnings": True}
    solver = ca.rootfinder("solver", "kinsol", {"x": x, "g": x**2-100}, dict(opts,max_iter=1))
    solver(x0=1)
    self.assertEqual(solver.stats()["return_status"],"KIN_MAXITER_REACHED")
    # The number of iterations does not limit the length of the steps
    solver = ca.rootfinder("solver", "kinsol", {"x": x, "g": x-100}, dict(opts,max_iter=10))
    self.checkarray(solver(x0=1)["x"],100)
    # The default maximum length of a step is 1 for a zero initial guess
    solver = ca.rootfinder("solver", "kinsol", {"x": x, "g": x-100}, dict(opts,max_newton_step=1000))
    self.checkarray(solver(x0=0)["x"],100)

  @requires_rootfinder("kinsol")
  def test_kinsol_user_defined_scalar(self):
    x = ca.SX.sym("x")
    f = ca.Function("f", [x], [x**2-2])
    for strategy in ["none", "linesearch"]:
      solver = ca.rootfinder("solver", "kinsol", f,
        {"linear_solver_type":"user_defined", "strategy":strategy, "abstol":1e-10})
      for x0 in [1, 2]:
        self.checkarray(solver(x0), ca.sqrt(2), digits=8)
        self.assertTrue(solver.stats()["success"])

  @requires_rootfinder("kinsol")
  def test_kinsol_user_defined_vector(self):
    for symbolic in [ca.SX, ca.MX]:
      x = symbolic.sym("x", 2)
      p = symbolic.sym("p", 2)
      g = ca.vertcat(x[0]**2+p[0]*x[1]-p[1], x[0]-x[1])
      f = ca.Function("f", [x, p], [g])
      for strategy in ["none", "linesearch"]:
        opts = {"strategy":strategy, "abstol":1e-10,
          "u_scale":[0.5, 2], "f_scale":[0.25, 4]}
        dense = ca.rootfinder("dense", "kinsol", f,
          dict(opts, linear_solver_type="dense"))
        solver = ca.rootfinder("solver", "kinsol", f,
          dict(opts, linear_solver_type="user_defined"))
        for parameters, expected in [([1, 6], [2, 2]), ([2, 15], [3, 3])]:
          result = solver([1, 1], parameters)
          self.checkarray(result, ca.DM(expected), digits=8)
          self.checkarray(result, dense([1, 1], parameters), digits=8)
          self.checkarray(f(result, parameters), ca.DM.zeros(2), digits=8)
          self.assertTrue(solver.stats()["success"])

  @requires_rootfinder("kinsol")
  def test_kinsol_linear_solvers(self):
    self.message("kinsol: banded and iterative linear solvers")
    n = 5
    x = ca.SX.sym("x", n)
    p = ca.SX.sym("p", n)
    xe = ca.vertcat(0, x, 0)
    g = ca.vertcat(*[x[i]**3 + 2*x[i] - 0.5*(xe[i] + xe[i+2]) - p[i] for i in range(n)])
    f = ca.Function("f", [x, p], [g])
    ref = ca.rootfinder("ref", "newton", f, {"abstol": 1e-12})
    p0 = ca.DM([1, 2, 3, 2, 1])
    x_ref = ref(0, p0)
    q = ca.MX.sym("q", n)
    J = lambda F, v: ca.Function("J", [q], [ca.jacobian(F(0, q), q)])(v)
    J_ref = J(ref, p0)
    configs = [{"linear_solver_type": "banded", "upper_bandwidth": 1, "lower_bandwidth": 1}]
    for it in ["gmres", "bcgstab", "tfqmr"]:
      for prec in [False, True]:
        configs.append({"linear_solver_type": "iterative", "iterative_solver": it,
                        "use_preconditioner": prec, "max_krylov": 10})
    for config in configs:
      for exact in [True, False]:
        opts = dict(config, exact_jacobian=exact, abstol=1e-12, max_iter=100,
                    strategy="linesearch", disable_internal_warnings=True)
        solver = ca.rootfinder("solver", "kinsol", f, opts)
        self.checkarray(solver(0, p0), x_ref, digits=8)
        self.assertTrue(solver.stats()["success"])
        # Sensitivities go through the same linear solver
        self.checkarray(J(solver, p0), J_ref, digits=7)
    with self.assertInException("Unknown sparse solver"):
      ca.rootfinder("solver", "kinsol", f, {"linear_solver_type": "iterative", "iterative_solver": "foo"})
    with self.assertInException("Unknown linear solver"):
      ca.rootfinder("solver", "kinsol", f, {"linear_solver_type": "foo"})
    solver = ca.rootfinder("solver", "kinsol", f, {"print_level": 1, "max_iter": 2})
    with self.assertInAnyOutput("KINSol"):
      solver(0, p0)
    self.assertFalse(solver.stats()["success"])

  def test_newton_options(self):
    self.message("newton: options, line search failure, rootfinder helpers")
    x = ca.SX.sym("x")
    p = ca.SX.sym("p")
    g = x**3 - p
    for opts in [{"line_search": False}, {"line_search": True}, {"abstol": 1e-14, "abstolStep": 1e-14, "max_iter": 100}]:
      for print_iteration in [False, True]:
        solver = ca.rootfinder("solver", "newton", {"x": x, "p": p, "g": g}, dict(opts, print_iteration=print_iteration))
        if print_iteration:
          with self.assertOutput(["iter", "res"], []):
            r = solver(1, 2)
        else:
          r = solver(1, 2)
        self.checkarray(r, 2**(1./3), digits=8)
    # Jacobian provided by the user
    jac = ca.Function("jac_g", [x, p], [ca.jacobian(g, x), g])
    solver = ca.rootfinder("solver", "newton", {"x": x, "p": p, "g": g}, {"jacobian_function": jac})
    self.checkarray(solver(1, 2), 2**(1./3), digits=8)
    # Wrong-sign Jacobian: the line search cannot find a descent step
    jac = ca.Function("jac_g", [x, p], [-1, x - p])
    solver = ca.rootfinder("solver", "newton", {"x": x, "p": p, "g": x - p},
                           {"jacobian_function": jac, "verbose": True, "error_on_fail": False})
    with self.assertInAnyOutput("Linesearch did not find a descent step"):
      solver(0.5, 2)
    self.assertFalse(solver.stats()["success"])
    with self.assertInException("No such field: foo"):
      ca.rootfinder("solver", "newton", {"x": x, "foo": p, "g": g})
    self.assertEqual(ca.rootfinder_in(), ["x0", "p"])
    self.assertEqual(ca.rootfinder_out(), ["x"])
    self.assertEqual([ca.rootfinder_in(i) for i in range(ca.rootfinder_n_in())], ca.rootfinder_in())
    self.assertEqual([ca.rootfinder_out(i) for i in range(ca.rootfinder_n_out())], ca.rootfinder_out())
    self.assertTrue(ca.has_rootfinder("newton"))
    self.assertTrue("line_search" in ca.rootfinder_options("newton"))
    self.assertEqual(ca.rootfinder_option_type("newton", "line_search"), "OT_BOOL")
    self.assertTrue(len(ca.rootfinder_option_info("newton", "line_search")) > 0)
    self.assertTrue(len(ca.doc_rootfinder("newton")) > 0)

  def test_constraints(self):
    for Solver, options, features in solvers:
      if 'kinsol' in str(Solver): continue
      if 'newton' in str(Solver): continue

      print(Solver, options)
      x=ca.SX.sym("x",2)
      f=ca.Function("f", [x],[ca.vertcat(*[(x+3).T @ ((x-2)),(x-4).T @ ((x+ca.vertcat(*[1,2])))])])
      options2 = dict(options)
      options2["constraints"] = [-1,0]
      solver=ca.rootfinder("solver", Solver, f, options2)
      solver_out = solver(0)

      self.checkarray(solver_out,ca.DM([-3.0/50*(ca.sqrt(1201)-1),2.0/25*(ca.sqrt(1201)-1)]),digits=6)

      f=ca.Function("f", [x],[ca.vertcat(*[(x+3).T @ ((x-2)),(x-4).T @ ((x+ca.vertcat(*[1,2])))])])
      options2 = dict(options)
      options2["constraints"] = [1,0]
      solver=ca.rootfinder("solver", Solver, f, options2)
      solver_out = solver(0)

      self.checkarray(solver_out,ca.DM([3.0/50*(ca.sqrt(1201)+1),-2.0/25*(ca.sqrt(1201)+1)]),digits=6)

  def test_implicitbug(self):
    # Total number of variables for one finite element
    X0 = ca.MX.sym("X0")
    V = ca.MX.sym("V")

    V_eq = ca.vertcat(*[V[0]-X0])

    # Root-finding function, implicitly defines V as a function of X0 and P
    vfcn = ca.Function("vfcn", [V,X0], [V_eq], {"ad_weight":0, "ad_weight_sp":1})

    # Convert to SX to decrease overhead
    vfcn_sx = vfcn.expand('vfcn_sx', {"ad_weight":0, "ad_weight_sp":1})

    # Create a implicit function instance to solve the system of equations
    ifcn = ca.rootfinder("ifcn", "newton", vfcn_sx, {"linear_solver":"csparse"})

    #ifcn = Function('I', [X0],[vertcat(*[X0])])
    [V] = ifcn.call([0,X0],True)

    f = 1  # fails

    F = ca.Function("F", [X0], [f*X0+V], {"ad_weight":0, "ad_weight_sp":1})

    # Test values
    x0_val  = 1

    J = jacobian_old(F, 0, 0)
    J_out = J(x0_val)
    print(J_out[0])
    print(J)

    self.checkarray(J_out[0],ca.DM([2]))

  def test_extra_outputs(self):
    x = ca.SX.sym("x")
    a = ca.SX.sym("a")
    f = ca.Function("f", [x,a],[ca.tan(x)-a,ca.sqrt(a)*x**2 ])
    for Solver, options, features in solvers:
      print(Solver)
      options2 = dict(options)
      options2["ad_weight_sp"] = 1
      solver=ca.rootfinder("solver", Solver, f, options2)
      solver_in = [0.1,0.3]

      refsol = ca.Function("refsol", [x,a],[ca.arctan(a),ca.sqrt(a)*ca.arctan(a)**2])
      self.checkfunction(solver,refsol,inputs=solver_in,digits=5)
      if "codegen" in features: self.check_codegen(solver,inputs=solver_in)

    x = ca.SX.sym("x",2)
    a = ca.SX.sym("a",2)
    f = ca.Function("f", [x,a],[ca.tan(x)-a,ca.sqrt(a)*x**2 ])

  def test_no_success(self):

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    for Solver, options, features in solvers:
      opts = dict(options)
      opts["error_on_fail"] = False
      solver = ca.rootfinder("solver",Solver,{'x':ca.vertcat(x,y), 'g':ca.vertcat(ca.sin(x)-2,ca.sin(y)-2)},opts)
      solver(x0=0)
      self.assertFalse(solver.stats()["success"])

      opts = dict(options)
      solver = ca.rootfinder("solver",Solver,{'x':ca.vertcat(x,y), 'g':ca.vertcat(ca.sin(x)-2,ca.sin(y)-2)},opts)
      with self.assertInException("process"):
        solver(x0=0)

  def test_loop(self):
    x=ca.SX.sym("x")
    for Solver, options, features in solvers:
      solver = ca.rootfinder("solver",Solver,{"x":x,"g":x**3-2*x+2},options)
      if Solver=="kinsol": continue
      if Solver=="nlpsol": continue
      if Solver=="fast_newton": continue
      print(Solver)
      print(solver)
      res = solver(x0=0)["x"]
      self.checkarray(res,-1.7692923542386)

  def test_bisection(self):
    x=ca.SX.sym("x")
    p=ca.SX.sym("p")
    f=ca.Function("f", [x,p], [x**2-p])
    solver=ca.rootfinder("solver", "bisection", f)

    # Root, plus derivatives via the implicit function theorem
    refsol = ca.Function("refsol", [x,p], [ca.sqrt(p)])
    self.checkfunction(solver,refsol,inputs=[1,2],digits=7,sens_der=False)
    self.check_serialize(solver,inputs=[1,2])

    stats = solver.stats()
    self.assertTrue(stats["success"])
    self.assertEqual(stats["return_status"], "converged_abstol")
    self.assertTrue(stats["search_iter"]>=1)
    self.assertTrue(stats["iter_count"]>=1)

    # Negative root with default bounds: the initial guess picks the root
    self.checkarray(solver(-1,2), -ca.sqrt(2), digits=7)
    refsol = ca.Function("refsol", [x,p], [-ca.sqrt(p)])
    self.checkfunction(solver,refsol,inputs=[-1,2],digits=7,sens_der=False)

    # Explicit bracket picks the root
    solver=ca.rootfinder("solver", "bisection", f, {"lb":-10,"ub":0})
    self.checkarray(solver(1,2), -ca.sqrt(2), digits=7)
    solver=ca.rootfinder("solver", "bisection", f, {"lb":0,"ub":10})
    self.checkarray(solver(-1,2), ca.sqrt(2), digits=7)

    # Auxiliary outputs at the solution, also with implicit_output>0
    g=ca.Function("g", [p,x], [x**3, x**2-p])
    solver=ca.rootfinder("solver", "bisection", g, {"implicit_input":1,"implicit_output":1})
    ref=ca.rootfinder("ref", "newton", g, {"implicit_input":1,"implicit_output":1})
    for r, s in zip(ref(2,1), solver(2,1)):
      self.checkarray(s, r, digits=7)

    # Tolerance options
    solver=ca.rootfinder("solver", "bisection", f, {"abstol":1e-12,"abstol_step":1e-12})
    self.checkarray(solver(1,2), ca.sqrt(2), digits=10)

    # Non-scalar problems are rejected
    with self.assertInException("scalar"):
      ca.rootfinder("solver", "bisection", {"x":ca.vertcat(x,p), "g":ca.vertcat(x,p)})

    # No sign change inside [lb,ub]
    f=ca.Function("f", [x,p], [x**2+p])
    solver=ca.rootfinder("solver", "bisection", f, {"error_on_fail":False,"lb":-1,"ub":1})
    solver(1,1)
    self.assertFalse(solver.stats()["success"])
    self.assertEqual(solver.stats()["return_status"], "failed_to_bracket_root")
    solver=ca.rootfinder("solver", "bisection", f, {"lb":-1,"ub":1})
    with self.assertInException("process"):
      solver(1,1)

    # Sign-product underflow: fa * fb underflows to 0 even though fa and fb are both positive
    f_small=ca.Function("f_small", [x], [1e-200*(x+100)])
    solver=ca.rootfinder("solver", "bisection", f_small,
                         {"lb":0,"ub":1,"abstol":0.0,"abstol_step":1e-12,"error_on_fail":False})
    solver(0.5)
    self.assertFalse(solver.stats()["success"])
    self.assertEqual(solver.stats()["return_status"], "failed_to_bracket_root")

    # Exact zero root must terminate immediately even when abstol == 0 and abstol_step == 0
    f_exact=ca.Function("f_exact", [x], [x-0.5])
    solver=ca.rootfinder("solver", "bisection", f_exact,
                         {"lb":0,"ub":1,"abstol":0.0,"abstol_step":0.0,"max_iter":60})
    self.checkarray(solver(0.25), ca.DM(0.5), digits=15)
    self.assertTrue(solver.stats()["success"])
    self.assertEqual(solver.stats()["return_status"], "converged_abstol")
    self.assertEqual(solver.stats()["iter_count"], 0)
    self.checkarray(solver(0.5), ca.DM(0.5), digits=15)
    self.assertTrue(solver.stats()["success"])

  def test_segfault_codegen(self):
    # Symbols
    x = ca.MX.sym("x")
    y = ca.MX.sym("y")

    # B-Spline interpolant
    u = np.linspace(1, 5, 10)
    v = u ** 2
    f = ca.interpolant("interp", "bspline", [u], v, {})

    # Extrapolated interpolant, suitable for rootfinding later on
    f = ca.Function(
        "f",
        [x],
        [ca.if_else(x < u[0], x ** 2, ca.if_else(x > u[-1], x ** 2, f(x), False), False)],
    )

    # Use rootfinder to find x such that x**2=y
    res = ca.Function("res", [x, y], [y - f(x)])
    rf = ca.rootfinder("rf", "fast_newton", res)

    g = ca.Function("g",[x],[x - rf(x, x)])
    self.check_codegen(g,[1.01])
    
    
  @requires_rootfinder("kinsol")
  def test_kinsol_independent_calls(self):
    x = ca.MX.sym("x")
    p = ca.MX.sym("p")
    opts = {"error_on_fail": False, "disable_internal_warnings": True, "strategy": "none"}
    for g in [x**3-p, ca.exp(x)-p]:
      for strategy in ["none", "linesearch"]:
        opts["strategy"] = strategy
        shared = ca.rootfinder("shared", "kinsol", {"x": x, "p": p, "g": g}, opts)
        for k in range(10, 200):
          fresh = ca.rootfinder("fresh", "kinsol", {"x": x, "p": p, "g": g}, opts)
          # Same result, no matter what was solved before
          self.assertEqual(float(shared(x0=1,p=k/10)["x"]),float(fresh(x0=1,p=k/10)["x"]))
          self.assertEqual(shared.stats()["return_status"],fresh.stats()["return_status"])

  @requires_rootfinder("kinsol")
  def test_kinsol_return_status(self):
    x = ca.SX.sym("x")
    G = ca.rootfinder("G", "kinsol", {"x": x, "g": x**2-2})
    self.checkarray(G(x0=1)["x"], ca.DM(ca.sqrt(2)), digits=6)
    self.assertEqual(G.stats()["return_status"], "KIN_SUCCESS")

  @requires_rootfinder("kinsol")
  def test_kinsol_empty(self):
    x = ca.MX(0, 1)
    p = ca.MX.sym("p", 1)
    f = ca.Function("f", [x, p], [x, ca.sin(p)], ["x", "p"], ["g", "aux"])
    modes = [
      {"linear_solver_type": "dense"},
      {"linear_solver_type": "banded", "upper_bandwidth": 0, "lower_bandwidth": 0},
      {"linear_solver_type": "iterative"},
      {"linear_solver_type": "user_defined"},
    ]
    for opts in modes:
      rf = ca.rootfinder("rf", "kinsol", f, opts)
      r = rf(x0=[], p=0.5)
      self.assertEqual(r["x"].shape, (0, 1))
      self.checkarray(r["aux"], ca.sin(ca.DM(0.5)), digits=12)
      self.assertTrue(rf.stats()["success"])
      self.assertEqual(rf.stats()["return_status"], "KIN_SUCCESS")

  def test_newton_nonfinite(self):
    x = ca.MX.sym("x")
    y = ca.MX.sym("y")
    g = ca.vertcat(ca.sin(x+y)-0.5, x*y-1)
    rf = ca.rootfinder("rf", "newton", {"x": ca.vertcat(x, y), "g": g},
      {"error_on_fail": False, "show_eval_warnings": False})
    rf(x0=[0, 0])
    self.assertFalse(rf.stats()["success"])
    self.assertEqual(rf.stats()["return_status"], "nonfinite")
    rf = ca.rootfinder("rf", "newton", {"x": ca.vertcat(x, y), "g": g},
      {"error_on_fail": True, "show_eval_warnings": False})
    with self.assertRaises(Exception):
      rf(x0=[0, 0])
    # Line search backtracks from a trial point where g fails
    g = ca.vertcat(y-5, ca.sqrt(x)-1)
    rf = ca.rootfinder("rf", "newton", {"x": ca.vertcat(x, y), "g": g},
      {"show_eval_warnings": False})
    self.checkarray(rf(x0=[9, 105])["x"], ca.DM([1, 5]), digits=6)

  def test_newton_jac_nonfinite_trial(self):
    x = ca.MX.sym("x")
    # The full step lands at x<0, where g is regular but its Jacobian is NaN
    g = ca.atan(x-0.2) + 1e-3*ca.sqrt(ca.fmax(x, 0))
    f = ca.Function("f", [x], [g])
    rf = ca.rootfinder("rf", "newton", f, {"show_eval_warnings": False})
    self.checkarray(f(rf(1)), ca.DM(0), digits=10)

  def test_fast_newton_line_search(self):
    v = ca.MX.sym("v", 2)
    x, y = ca.vertsplit(v)
    # Singular Jacobian at the initial guess
    f = ca.Function("f", [v], [ca.vertcat(ca.sin(x+y)-0.5, x*y-1)])
    for line_search in [True, False]:
      rf = ca.rootfinder("rf", "fast_newton", f, {"line_search": line_search, "error_on_fail": False})
      rf([0, 0])
      self.assertFalse(rf.stats()["success"])
      self.assertEqual(rf.stats()["return_status"], "nonfinite")
    # Full step leaves the domain of sqrt
    f = ca.Function("f", [v], [ca.vertcat(y-5, ca.sqrt(x)-1)])
    rf = ca.rootfinder("rf", "fast_newton", f, {"line_search": False, "error_on_fail": False})
    rf([9, 105])
    self.assertEqual(rf.stats()["return_status"], "nonfinite")
    self.check_codegen(rf, inputs=[ca.DM([9, 105])])
    # Line search backtracks from it
    rf = ca.rootfinder("rf", "fast_newton", f)
    self.checkarray(rf([9, 105]), ca.DM([1, 5]), digits=10)
    self.check_serialize(rf, inputs=[ca.DM([9, 105])])
    self.check_codegen(rf, inputs=[ca.DM([9, 105])])
    # The full step lands at x<0, where g is regular but its Jacobian is NaN
    x = ca.MX.sym("x")
    f = ca.Function("f", [x], [ca.atan(x-0.2) + 1e-3*ca.sqrt(ca.fmax(x, 0))])
    rf = ca.rootfinder("rf", "fast_newton", f, {"show_eval_warnings": False})
    self.checkarray(f(rf(1)), ca.DM(0), digits=10)
    self.check_codegen(rf, inputs=[ca.DM(1)])

  def test_empty_unknown_sensitivities(self):
    x = ca.SX.sym("x",0,1)
    p = ca.SX.sym("p")
    g = ca.Function("g",[x,p],[x,p**2])
    ref = ca.Function("ref",[p],[ca.jacobian(p**2,p),ca.gradient(p**2,p)])
    for Solver, options, features in solvers:
      self.message(Solver)
      R = ca.rootfinder("R",Solver,g,options)
      pp = ca.MX.sym("p")
      r = R(ca.DM(0,1),pp)
      J = ca.Function("J",[pp],[ca.jacobian(r[1],pp),ca.gradient(r[1],pp)])
      for a,b in zip(J(3),ref(3)):
        self.checkarray(a,b)

  def test_newton_status_and_regular_trial(self):
    x = ca.MX.sym("x")
    p = ca.MX.sym("p")
    # Converged solve sets SOLVER_RET_SUCCESS on both newton and fast_newton
    f_ok = ca.Function("f_ok", [x, p], [ca.if_else(p == 0, x - 0.01, ca.sqrt(x) + 1e12)],
                       ["x", "p"], ["g"])
    rf = ca.rootfinder("rf", "newton", f_ok,
                       {"line_search": True, "abstol": 1e-9, "abstolStep": 1e-3,
                        "max_iter": 20, "error_on_fail": False,
                        "show_eval_warnings": False})
    r1 = rf(x0=0.01, p=0.0)
    self.checkarray(r1["x"], ca.DM(0.01), digits=10)
    self.assertTrue(rf.stats()["success"])
    self.assertEqual(rf.stats()["return_status"], "success")
    self.assertEqual(rf.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")

    # Subsequent line-search failure must not leave stale "success" status
    rf(x0=0.01, p=1.0)
    self.assertFalse(rf.stats()["success"])
    self.assertEqual(rf.stats()["return_status"], "linesearch_failed")
    self.assertEqual(rf.stats()["unified_return_status"], "SOLVER_RET_LIMITED")

    rf_fast = ca.rootfinder("rf_fast", "fast_newton", f_ok,
                            {"line_search": True, "abstol": 1e-9, "max_iter": 20})
    rf_fast(x0=0.01, p=0.0)
    self.assertTrue(rf_fast.stats()["success"])
    self.assertEqual(rf_fast.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")

    # Line search must backtrack from a trial point where g is finite but Jacobian is NaN
    g = ca.atan(x - 0.2) + 1e-3 * ca.sqrt(ca.fmax(x, 0))
    f = ca.Function("f", [x], [g])
    rf_trial = ca.rootfinder("rf_trial", "newton", f,
                             {"line_search": True, "abstol": 1e-10, "abstolStep": 1e-10,
                              "show_eval_warnings": False})
    r = rf_trial(1.0)
    self.assertGreaterEqual(float(r), 0.0)
    self.checkarray(f(r), ca.DM(0), digits=10)

  def test_generic(self):
    a = ca.SX.sym("a")
    b = ca.SX.sym("b")
    c = ca.SX.sym("c")
    
    f = ca.Function("f",[a,b,c],[a**2-b,b**2-c,a*b*c+1],["a","b","c"],["f","g","h"])

    a0 = 1
    b0 = 2
    c0 = 3
     
    rf = ca.rootfinder("rf","newton",f,{"implicit_input":0,"implicit_output":0})
     
    res = rf(a0=a0,b=b0,c=c0)
    self.assertAlmostEqual(res["a"]**2-b0,0,10)
    self.assertAlmostEqual(b0**2-c0-res["g"],0,10)
    self.assertAlmostEqual(res["a"]*b0*c0+1-res["h"],0,10)
    print(rf)
    jac_g_x = rf.get_function("jac_g_x")
    self.assertTrue(jac_g_x.name_in()==["a","b","c"])
    self.assertTrue(jac_g_x.name_out()==["jac_f_a","f","g","h"])
    rf = ca.rootfinder("rf","newton",f,{"implicit_input":1,"implicit_output":0})
    res = rf(a=a0,b0=b0,c=c0)
    self.assertAlmostEqual(a0**2-res["b"],0,10)
    self.assertAlmostEqual(res["b"]**2-c0-res["g"],0,10)
    self.assertAlmostEqual(a0*res["b"]*c0+1-res["h"],0,10)

    jac_g_x = rf.get_function("jac_g_x")
    self.assertTrue(jac_g_x.name_in()==["a","b","c"])
    self.assertTrue(jac_g_x.name_out()==["jac_f_b","f","g","h"])
    
    rf = ca.rootfinder("rf","newton",f,{"implicit_input":2,"implicit_output":1})
    res = rf(a=a0,b=b0,c0=c0)
    self.assertAlmostEqual(a0**2-b0-res["f"],0,10)
    self.assertAlmostEqual(b0**2-res["c"],0,10)
    self.assertAlmostEqual(a0*b0*res["c"]+1-res["h"],0,10)
    jac_g_x = rf.get_function("jac_g_x")
    self.assertTrue(jac_g_x.name_in()==["a","b","c"])
    self.assertTrue(jac_g_x.name_out()==["jac_g_c","f","g","h"])

    rf = ca.rootfinder("rf","newton",{"x":a,"p":ca.vertcat(b,c),"g":a**2-b})
    res = rf(x0=a0,p=ca.vertcat(b0,c0))
    self.assertAlmostEqual(res["x"]**2-b0,0,10)
    jac_g_x = rf.get_function("jac_g_x")
    self.assertTrue(jac_g_x.name_in()==["x","p"])
    self.assertTrue(jac_g_x.name_out()==["jac_g_x","g"])

  @requires_rootfinder("kinsol")
  def test_kinsol_unified_return_status(self):
    x = ca.MX.sym("x")
    p = ca.MX.sym("p")
    f = ca.Function("f", [x, p], [x**2 - p], ["x", "p"], ["g"])
    rf = ca.rootfinder("rf", "kinsol", f, {"error_on_fail": False, "print_time": False})
    # Converged solve -> SOLVER_RET_SUCCESS
    sol = rf(x0=1.0, p=4.0)
    self.checkarray(sol["x"], ca.DM(2.0), digits=6)
    self.assertTrue(rf.stats()["success"])
    self.assertEqual(rf.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")
    # Exact initial guess (KIN_INITIAL_GUESS_OK) -> SOLVER_RET_SUCCESS
    rf(x0=2.0, p=4.0)
    self.assertTrue(rf.stats()["success"])
    self.assertEqual(rf.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")
    # Max iterations reached -> SOLVER_RET_LIMITED, then reuse resets cleanly
    rf_lim = ca.rootfinder("rf_lim", "kinsol", f,
      {"max_iter": 1, "error_on_fail": False, "print_time": False})
    rf_lim(x0=1000.0, p=4.0)
    self.assertFalse(rf_lim.stats()["success"])
    self.assertEqual(rf_lim.stats()["unified_return_status"], "SOLVER_RET_LIMITED")
    # Non-finite residual -> SOLVER_RET_NAN
    f_nan = ca.Function("f_nan", [x, p], [ca.sqrt(x) - p], ["x", "p"], ["g"])
    rf_nan = ca.rootfinder("rf_nan", "kinsol", f_nan,
      {"error_on_fail": False, "print_time": False})
    rf_nan(x0=-1.0, p=1.0)
    self.assertFalse(rf_nan.stats()["success"])
    self.assertEqual(rf_nan.stats()["unified_return_status"], "SOLVER_RET_NAN")
    # Reuse after NaN resets cleanly to SOLVER_RET_SUCCESS on valid input
    rf_nan(x0=1.0, p=2.0)
    self.assertTrue(rf_nan.stats()["success"])
    self.assertEqual(rf_nan.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")

if __name__ == '__main__':
    unittest.main()
