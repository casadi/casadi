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
import sys
from numpy import inf, pi
import casadi as c
import numpy
import numpy as np
import unittest
from types import *
from numpy import array
from helpers import args, capture_stdout, casadiTestCase, codegen_check_digits, memory_heavy, requires_conic, requires_nlpsol
import itertools
from typing import Any
import copy
from casadi.tools import capture_stdout

import os
#GlobalOptions.setCatchErrorsPython(False)

solvers= []

if "SKIP_WORHP_TESTS" not in os.environ and ca.has_nlpsol("worhp")  and not args.ignore_memory_heavy:
  solvers.append(("worhp",{"worhp": {"TolOpti":1e-9}},{"codegen": False,"discrete":False}))
  #solvers.append(("worhp",{"TolOpti":1e-20,"TolFeas":1e-20,"UserHM": False}))
  pass

if "SKIP_FATROP_TESTS" not in os.environ and ca.has_nlpsol("fatrop"):
  flags = []
  if os.name != 'nt':
    flags = ["-Wno-strict-prototypes"]
  codegen = {"std": "c99","extralibs": ["fatrop","blasfeo"],"extra_options":flags}
  solvers.append(("fatrop",{"fatrop": {}},{"codegen":codegen,"discrete":False}))

if "SKIP_SLEQP_TESTS" not in os.environ and ca.has_nlpsol("sleqp"):
  solvers.append(("sleqp",{"print_time":False,"sleqp": {"linesearch": "Approx","feas_tol":1e-7,"stat_tol":1e-7,"slack_tol":1e-7, "hess_eval": "Exact"}},{"codegen": False,"discrete":False}))

if "SKIP_UNO_TESTS" not in os.environ and ca.has_nlpsol("uno"):
  uno_codegen = {"std": "c99", "extralibs": ["uno"],"extra_include": ["uno"]}
  solvers.append(("uno",{"print_time":False,"uno": {"preset": "ipopt", "primal_tolerance":1e-8, "dual_tolerance":1e-8}}, {"codegen": uno_codegen, "discrete": False}))
  solvers.append(("uno",{"print_time":False,"uno": {"preset": "funnelsqp", "primal_tolerance":1e-8, "dual_tolerance":1e-8}}, {"codegen": uno_codegen, "discrete": False}))
  solvers.append(("uno",{"print_time":False,"uno": {"preset": "filtersqp", "primal_tolerance":1e-8, "dual_tolerance":1e-8}}, {"codegen": uno_codegen, "discrete": False}))
  solvers.append(("uno",{"print_time":False,"uno": {"preset": "filtersqp", "primal_tolerance":1e-8, "dual_tolerance":1e-8, "hessian_model": "LBFGS"}}, {"codegen": uno_codegen, "discrete": False}))

if "SKIP_ALPAQA_TESTS" not in os.environ and ca.has_nlpsol("alpaqa"):
  solvers.append(("alpaqa",{"print_time":False,"alpaqa": {"alm.tolerance": 1e-10, "alm.dual_tolerance": 1e-10, "alm.penalty_update_factor": 10, "alm.max_iter": 3000, "alm.print_interval": 1, "panoc.max_iter": 500, "panoc.print_interval": 1, "lbfgs.memory": 2}},{"codegen": False,"discrete":False}))

if "SKIP_IPOPT_TESTS" not in os.environ and ca.has_nlpsol("ipopt"):
  codegen = {"extralibs": ["ipopt"], "std": "c99"}
  solvers.append(("ipopt",{"print_time":False,"ipopt": {"tol": 1e-10, "derivative_test":"second-order","print_level":0}},{"codegen": codegen,"discrete":False}))
  solvers.append(("ipopt",{"print_time":False,"ipopt": {"tol": 1e-10, "derivative_test":"first-order","hessian_approximation": "limited-memory","print_level":0}},{"codegen": codegen,"discrete":False}))

if "SKIP_IPOPT_TESTS" not in os.environ and ca.has_nlpsol("ipopt") and ca.has_nlpsol("sqpmethod"):
  qpsol_options = {"nlpsol": "ipopt", "nlpsol_options": {"ipopt.tol": 1e-12,"ipopt.tiny_step_tol": 1e-20, "ipopt.fixed_variable_treatment":"make_constraint","ipopt.print_level":0,"print_time":False,"print_time":False} }
  solvers.append(("sqpmethod",{"qpsol": "nlpsol","qpsol_options": qpsol_options,"print_header":False,"print_iteration":True,"print_time":False},{"codegen": False,"discrete":False}))
  solvers.append(("sqpmethod",{"qpsol": "nlpsol","qpsol_options": qpsol_options,"hessian_approximation": "limited-memory","tol_du":1e-10,"tol_pr":1e-10,"min_step_size":1e-14,"print_header":False,"print_iteration":True,"print_time":False,"max_iter":55},{"codegen": False,"discrete":False}))

if "SKIP_QRQP_TESTS" not in os.environ and ca.has_conic("qrqp") and ca.has_nlpsol("sqpmethod"):
  codegen = {"std": "c99"}
  qpsol_options = {"print_iter":False,"print_header":False,"error_on_fail" : False}
  solvers.append(("sqpmethod",{"qpsol": "qrqp","qpsol_options": qpsol_options,"print_header":False,"print_iteration":False,"print_time":False},{"codegen":codegen,"discrete":False}))
  solvers.append(("sqpmethod",{"qpsol": "qrqp","max_iter_ls":0,"qpsol_options": qpsol_options,"print_header":False,"print_iteration":False,"print_time":False},{"codegen":codegen,"discrete":False}))
  solvers.append(("sqpmethod",{"qpsol": "qrqp","convexify_strategy":"regularize","max_iter":500,"qpsol_options": qpsol_options,"print_header":False,"print_iteration":True,"print_time":False,"tol_du":1e-8,"min_step_size":1e-12},{"codegen":codegen,"discrete":False}))

if "SKIP_DAQP_TESTS" not in os.environ and ca.has_conic("daqp") and ca.has_nlpsol("sqpmethod"):
  codegen = {"std": "c99","extralibs": ["daqp"]}
  solvers.append(("sqpmethod",{"qpsol": "daqp","hessian_approximation":"limited-memory","tol_du":1e-10,"tol_pr":1e-10,"min_step_size":1e-14,"max_iter":55,"print_header":False,"print_iteration":True,"print_time":False,"qpsol_options":{"print_problem":True,"print_out":True}},{"codegen":codegen,"discrete":False}))

if "SKIP_BLOCKSQP_TESTS" not in os.environ and ca.has_nlpsol("blocksqp"):
  try:
    ca.load_linsol("ma27")
    solvers.append(("blocksqp",{},{"codegen": False,"discrete":False}))
  except:
    pass

if "SKIP_BONMIN_TESTS" not in os.environ and ca.has_nlpsol("bonmin"):
  solvers.append(("bonmin",{},{"discrete":True,"codegen":False}))

if "SKIP_KNITRO_TESTS" not in os.environ and ca.has_nlpsol("knitro"):
  solvers.append(("knitro",{"knitro":{"feastol":1e-9,"opttol":1e-9,"ftol":1e-20}},{"codegen": False,"discrete":False}))

if "SKIP_SNOPT_TESTS" not in os.environ and ca.has_nlpsol("snopt"):
  solvers.append(("snopt",{"snopt": {"Verify_level": 3,"Major_optimality_tolerance":1e-12,"Minor_feasibility_tolerance":1e-12,"Major_feasibility_tolerance":1e-12}},{"codegen": False,"discrete":False}))

libmad_dir = os.environ.get("LIBMADDIR", "/missing")
libmad_codegen = {"extralibs": ["Mad"], "std": "c99",
                "extralibdirs": [os.path.join(libmad_dir, "lib")],
                "extra_include": [os.path.join(libmad_dir, "include")]}

if "SKIP_MADNLP_TESTS" not in os.environ and ca.has_nlpsol("madnlp"):
  solvers.append(("madnlp",{"madnlp": {}},{"codegen": libmad_codegen,"discrete":False}))

if "SKIP_CONOPT_TESTS" not in os.environ and ca.has_nlpsol("conopt"):
   solvers.append(("conopt",{"conopt":{"Tol_Feas_Min":1e-9, "Tol_Optimality":1e-9}},{"codegen": False,"discrete":False}))

print(solvers)

class NLPtests(casadiTestCase):

  @requires_nlpsol("ccopt")
  def test_ccopt(self):
    x = ca.SX.sym("x")
    y = ca.SX.sym("y")

    f = (x-2)**2 + (y-2)**2
    nlp = {"x": ca.vertcat(x, y), "f": f}

    solver_opts = {
      "cc_pairs": [[0, 1]],
      "madnlp": {"bound_relax_factor": 0.0},
    }
    solver = ca.nlpsol("solver", "ccopt", nlp, solver_opts)

    solver_in = {
      "x0": [2.5, 3.0],
      "lbx": [0.0, 0.0],
    }
    solver_out = solver(**solver_in)

    self.assertTrue(solver.stats()["success"])
    self.assertAlmostEqual(float(solver_out["f"]), 4.0, 6)
    x_sol = float(solver_out["x"][0])
    y_sol = float(solver_out["x"][1])
    self.assertAlmostEqual(min(x_sol, y_sol), 0.0, 6)
    self.assertAlmostEqual(max(x_sol, y_sol), 2.0, 6)

    aux_codegen = {"extralibs": ["Mad"], "std": "c99",
                   "extralibdirs": [os.path.join(os.environ.get("LIBMADDIR", "/missing"), "lib")],
                   "extra_include": [os.path.join(os.environ.get("LIBMADDIR", "/missing"), "include")]}
    self.check_codegen(solver, solver_in, **aux_codegen)
    self.check_serialize(solver, solver_in)

  @requires_nlpsol("alpaqa")
  def test_alpaqa(self):
  
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}

    solver = ca.nlpsol("mysolver", "alpaqa", nlp)
    solver_in = {}
    solver_in["lbx"]=[-10]*2
    solver_in["ubx"]=[10]*2
    solver_in["lbg"]=[-10]
    solver_in["ubg"]=[10]
    solver_out = solver(**solver_in)

  def test_affine_constant_terms(self):
    # Report f and g including affine constant terms.
    x = ca.SX.sym("x")

    for Solver, solver_options, aux_options in solvers:
      if Solver == "bonmin":
        solver_options = dict(solver_options, calc_g=True)
      self.message("affine objective with a constant term: " + str(Solver))
      solver = ca.nlpsol("mysolver", Solver, {'x': x, 'f': 2*x + 7}, solver_options)
      solver_out = solver(x0=0, lbx=-10, ubx=10)
      self.checkarray(solver_out["x"], ca.DM([-10]), digits=6)
      self.checkarray(solver_out["f"], ca.DM([-13]), digits=6)

      self.message("fully linear constraint with a constant term: " + str(Solver))
      solver = ca.nlpsol("mysolver", Solver, {'x': x, 'f': (x-3)**2, 'g': x + 5},
                         solver_options)
      solver_out = solver(x0=0, lbg=0, ubg=0)
      self.checkarray(solver_out["x"], ca.DM([-5]), digits=6)
      self.checkarray(solver_out["g"], ca.DM([0]), digits=6)

      self.message("fully linear range constraint with a constant term: " + str(Solver))
      solver = ca.nlpsol("mysolver", Solver, {'x': x, 'f': (x-3)**2, 'g': x + 5},
                         solver_options)
      solver_out = solver(x0=0, lbg=0, ubg=1)
      self.checkarray(solver_out["x"], ca.DM([-4]), digits=6)
      self.checkarray(solver_out["g"], ca.DM([1]), digits=6)

  @requires_nlpsol("conopt")
  def test_conopt_constant_constraints(self):
    x = ca.SX.sym("x")
    p = ca.SX.sym("p")
    for other in [ca.SX.zeros(0, 1), x*x, x]:
      g = ca.vertcat(other, p)
      solver = ca.nlpsol("solver", "conopt", {'x': x, 'p': p, 'f': (x-2)**2, 'g': g},
                         {"error_on_fail": False, "print_time": False})
      for solver in [solver, ca.Function.deserialize(solver.serialize())]:
        for value, lower, upper in [(5, -10, 10), (5, 0, 0), (0, 0, 0),
                                     (5, 4, 6), (5, -inf, inf)]:
          with self.subTest(other=str(other), value=value, lower=lower, upper=upper):
            result = solver(x0=1, p=value,
                            lbg=[-10]*other.numel() + [lower],
                            ubg=[10]*other.numel() + [upper])
            self.assertEqual(solver.stats()["success"], lower <= value <= upper)
            self.checkarray(result["g"][-1], ca.DM(value))
            if solver.stats()["success"]:
              self.checkarray(result["x"], ca.DM(2), digits=6)

  @requires_nlpsol("conopt")
  def test_conopt_evaluation_errors(self):
    x = ca.SX.sym("x")
    p = ca.SX.sym("p")
    cases = [
      (ca.sqrt(x+p), x, 0),
      ((x-1)**2, ca.sqrt(x+p), 0),
      (p*x, x, inf),
      ((x-1)**2, p*x, inf),
      ((x-1)**2, p, float("nan")),
    ]
    for f, g, bad_p in cases:
      solver = ca.nlpsol("solver", "conopt", {'x': x, 'p': p, 'f': f, 'g': g},
                         {"error_on_fail": False, "print_time": False})
      for value in [1, bad_p, 1]:
        with self.subTest(f=str(f), g=str(g), p=value):
          solver(x0=0, p=value, lbx=0, ubx=2, lbg=-10, ubg=10)
          stats = solver.stats()
          self.assertEqual(stats["success"], value == 1)
          self.assertEqual(stats["unified_return_status"],
                           "SOLVER_RET_SUCCESS" if value == 1 else "SOLVER_RET_NAN")

  @requires_nlpsol("qrsqp")
  @requires_nlpsol("ipopt")
  def test_qrsqp(self):
    x = ca.MX.sym("x")
    y = ca.MX.sym("y")
    nlp = {"x": ca.vertcat(x, y), "f": (1-x)**2+100*(y-x**2)**2, "g": x**2+y**2}
    arg = dict(x0=[0.5, 0.5], lbg=0, ubg=1)
    ref = ca.nlpsol("solver", "ipopt", nlp, {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"})(**arg)
    qpsol_options = {"print_iter": False, "print_header": False, "error_on_fail": False}
    for opts in [{}, {"hessian_approximation": "limited-memory", "max_iter": 100}, {"regularize": True},
                 {"max_iter_ls": 0}, {"print_header": False, "print_iteration": False},
                 {"min_iter": 3, "c1": 1e-3, "beta": 0.5, "merit_memory": 2, "tol_pr": 1e-10, "tol_du": 1e-10,
                  "min_step_size": 1e-14},
                 {"hessian_approximation": "limited-memory", "max_iter": 100, "lbfgs_memory": 5}]:
      solver = ca.nlpsol("solver", "qrsqp", nlp, dict(opts, qpsol_options=qpsol_options, print_time=False))
      sol = solver(**arg)
      self.checkarray(sol["x"], ref["x"], digits=5)
      self.checkarray(sol["f"], ref["f"], digits=5)
      self.assertEqual(solver.stats()["return_status"], "Solve_Succeeded")
    solver = ca.nlpsol("solver", "qrsqp", nlp, {"max_iter": 2, "qpsol_options": qpsol_options, "print_time": False})
    solver(**arg)
    self.assertEqual(solver.stats()["return_status"], "Maximum_Iterations_Exceeded")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_LIMITED")
    solver = ca.nlpsol("solver", "qrsqp", nlp, {"min_step_size": 1e-1, "qpsol_options": qpsol_options, "print_time": False})
    with self.assertInAnyOutput("Search direction becomes too small"):
      solver(**arg)
    self.assertEqual(solver.stats()["return_status"], "Search_Direction_Becomes_Too_Small")
    class StopCallback(ca.Callback):
      def __init__(self):
        ca.Callback.__init__(self)
        self.construct("stop", {})
      def get_n_in(self): return ca.nlpsol_n_out()
      def get_n_out(self): return 1
      def get_sparsity_in(self, i):
        return ca.Sparsity.dense(2 if ca.nlpsol_out(i) in ["x", "lam_x"] else 1 if ca.nlpsol_out(i) in ["f", "g", "lam_g"] else 0, 1)
      def eval(self, arg):
        return [1]
    callback = StopCallback()
    solver = ca.nlpsol("solver", "qrsqp", nlp, {"iteration_callback": callback, "qpsol_options": qpsol_options, "print_time": False})
    with self.assertInAnyOutput("Aborted by callback"):
      solver(**arg)
    self.assertEqual(solver.stats()["return_status"], "User_Requested_Stop")
    x = ca.MX.sym("x", 2)
    solver = ca.nlpsol("solver", "qrsqp", {"x": x, "f": x[0]**2-x[1]**2+x[1]**4, "g": x[0]+x[1]},
      {"qpsol_options": qpsol_options, "print_time": False})
    with self.assertInAnyOutput("Indefinite Hessian detected"):
      solver(x0=[0.5, 0.1], lbg=-1, ubg=1)
    # regularize=True must shift negative Gershgorin eigenvalues (not fmin(0, ...))
    xs = ca.SX.sym("x", 2)
    s_reg = ca.nlpsol("s_reg", "qrsqp", {"x": xs, "f": -xs[0]**2 + xs[0]**4 - xs[1]**2 + xs[1]**4},
      {"regularize": True, "print_header": False, "print_iteration": False,
       "print_time": False, "qpsol_options": qpsol_options})
    sol_reg = s_reg(x0=[0.1, 0.1], lbx=[-2, -2], ubx=[2, 2])
    self.checkarray(sol_reg["f"], ca.DM(-0.5), digits=5)
    self.assertEqual(s_reg.stats()["return_status"], "Solve_Succeeded")
    self.assertEqual(s_reg.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")
    # Failed line-search evaluations must stop at max_iter_ls
    t = ca.SX.sym("t")
    s_ls = ca.nlpsol("s_ls", "qrsqp", {"x": t, "f": ca.sqrt(t), "g": 1e20 * t},
      {"max_iter": 1, "max_iter_ls": 3, "print_header": False, "print_iteration": False,
       "print_time": False, "qpsol_options": qpsol_options})
    s_ls(x0=1e-20, lbg=-ca.inf, ubg=-1e20)
    self.assertLessEqual(s_ls.stats()["n_call_nlp_fg"], 3)
    # Non-regular sensitivities must report status cleanly and never crash stats()
    s_nan = ca.nlpsol("s_nan", "qrsqp", {"x": xs, "f": ca.sqrt(xs[0]) + xs[1]**2},
      {"max_iter": 5, "print_header": False, "print_iteration": False,
       "print_time": False, "qpsol_options": qpsol_options})
    s_nan(x0=[-1.0, 0.0])
    self.assertEqual(s_nan.stats()["return_status"], "Non_Regular_Sensitivities")
    self.assertEqual(s_nan.stats()["unified_return_status"], "SOLVER_RET_NAN")
    self.assertFalse(s_nan.stats()["success"])
    # Non-regular Hessian with a regular gradient
    s_nan = ca.nlpsol("s_nan", "qrsqp", {"x": xs, "f": ca.fabs(xs[0])**1.5 + xs[1]**2},
      {"print_header": False, "print_iteration": False,
       "print_time": False, "qpsol_options": qpsol_options})
    s_nan(x0=[0, 1])
    self.assertEqual(s_nan.stats()["return_status"], "Non_Regular_Sensitivities")
    self.assertEqual(s_nan.stats()["n_call_nlp_hess_l"], 1)
    # Failed evaluation of the fail-th derivative
    class Zero(ca.Callback):
      def __init__(self, name, fail):
        ca.Callback.__init__(self)
        self.fail = fail
        self.construct(name, {})
      def get_n_in(self): return 1
      def get_n_out(self): return 1
      def has_eval_buffer(self): return True
      def eval_buffer(self, arg, res):
        if self.fail == 0: return 1
        res[0][0] = 0
        return 0
      def has_jacobian(self): return True
      def get_jacobian(self, name, inames, onames, opts):
        self.jac = Zero(name, self.fail - 1)
        x = ca.MX.sym("x")
        return ca.Function(name, [x, ca.MX.sym("out")], [self.jac(x)], inames, onames)
    x = ca.MX.sym("x", 2)
    for fail, fcn in [(0, "nlp_jac_fg"), (2, "nlp_hess_l")]:
      z = Zero("z", fail)
      s_fail = ca.nlpsol("s_fail", "qrsqp", {"x": x, "f": x[0]**2 + x[1]**2 + z(x[0])},
        {"print_header": False, "print_iteration": False,
         "print_time": False, "qpsol_options": qpsol_options})
      s_fail(x0=[1, 1])
      self.assertEqual(s_fail.stats()["return_status"], "Evaluation_Error")
      self.assertFalse(s_fail.stats()["success"])
      self.assertEqual(s_fail.stats()["n_call_" + fcn], 1)

  @requires_nlpsol("ipopt")
  def test_sqpmethod_options(self):
    self.message("sqpmethod option variants")
    x = ca.MX.sym("x")
    y = ca.MX.sym("y")
    nlp = {"x": ca.vertcat(x, y), "f": (1-x)**2+100*(y-x**2)**2, "g": x**2+y**2}
    arg = dict(x0=[0.5, 0.5], lbg=0, ubg=1)
    ref = ca.nlpsol("solver", "ipopt", nlp, {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"})(**arg)
    xy = ca.vertcat(x, y)
    jac_fg = ca.Function("jac_fg", [xy, ca.MX.sym("p", 0)],
      [nlp["f"], ca.gradient(nlp["f"], xy).T, nlp["g"], ca.jacobian(nlp["g"], xy)])
    qpsol_options = {"print_iter": False, "print_header": False, "error_on_fail": False}
    lm = {"hessian_approximation": "limited-memory", "max_iter": 200, "tol_du": 1e-10}
    for opts in [{"min_iter": 3, "c1": 1e-3, "beta": 0.5, "merit_memory": 2, "max_iter_eig": 100},
                 dict(lm, lbfgs_memory=3, bound_consistency=True), dict(lm, print_header=True), {"jac_fg": jac_fg},
                 {"elastic_mode": True, "gamma_0": 10, "gamma_1_min": 1e-3, "max_iter": 200}]:
      with capture_stdout() as out:
        solver = ca.nlpsol("solver", "sqpmethod", nlp, dict({"print_header": False}, qpsol="qrqp", qpsol_options=qpsol_options, print_time=False, **opts))
        sol = solver(**arg)
      self.assertEqual("limited memory BFGS" in out[0], opts.get("print_header", False))
      self.checkarray(sol["x"], ref["x"], digits=5)
      self.checkarray(sol["f"], ref["f"], digits=5)
      self.assertEqual(solver.stats()["return_status"], "Solve_Succeeded")
      if "min_iter" in opts: self.assertTrue(solver.stats()["iter_count"] >= 3)
      if "lbfgs_memory" in opts: self.check_codegen(solver, arg, std="c99", digits=5)
    import importlib
    _, _, x, f, g, lbg, ubg, lbx, ubx, x0 = importlib.import_module("hock_schittkowski.hs017").hs017()
    solver = ca.nlpsol("solver", "sqpmethod", {"x": x, "f": f, "g": g}, {"elastic_mode": True, "gamma_max": 1,
      "gamma_0": 0.5, "init_feasible": True, "qpsol": "qrqp", "convexify_strategy": "regularize",
      "qpsol_options": qpsol_options, "print_time": False, "print_iteration": False, "print_header": False})
    with self.assertInException("Gamma became larger than gamma_max"):
      solver(x0=x0, lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg)
    opts = {"elastic_mode": True, "qpsol": "qrqp", "print_time": False, "print_iteration": False, "print_header": False}
    solver = ca.nlpsol("solver", "sqpmethod", nlp, dict(opts, qpsol_options={"print_iter": False, "print_header": False}))
    self.checkarray(solver(**arg)["x"], ref["x"], digits=5)
    with self.assertInException("error_on_fail is incompatible with elastic mode"):
      ca.nlpsol("solver", "sqpmethod", nlp, dict(opts, qpsol_options={"error_on_fail": True}))

  @requires_nlpsol("scpgen")
  @requires_nlpsol("ipopt")
  def test_scpgen(self):
    u = ca.MX.sym("u", 3)
    xk = ca.MX(1.0)
    J = 0
    for k in range(3):
      xk = xk*xk*0.5+u[k]
      J += (xk-0.3)**2 + u[k]**2
    nlp = {"x": u, "f": J, "g": xk}
    arg = dict(x0=0, lbx=-1, ubx=1, lbg=-0.1, ubg=0.1)
    ref = ca.nlpsol("solver", "ipopt", nlp, {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"})(**arg)
    qpsol_options = {"print_iter": False, "print_header": False, "error_on_fail": False}
    variants = [{}, {"max_iter_ls": 3}, {"print_x": [0, 1], "name_x": ["a", "b", "c"]}, {"verbose": True},
                {"c1": 1e-3, "beta": 0.5, "lbfgs_memory": 5, "tol_pr": 1e-10, "tol_du": 1e-10, "tol_reg": 1e-11,
                 "reg_threshold": 1e-8, "tol_pr_step": 1e-8, "merit_memsize": 2, "merit_start": 1e-9,
                 "hessian_approximation": "exact", "print_header": False}]
    if args.run_slow: variants.append({"codegen": True, "compiler": "shell"})
    for opts in variants:
      solver = ca.nlpsol("solver", "scpgen", nlp, dict(opts, qpsol="qrqp", qpsol_options=qpsol_options, print_time=False))
      sol = solver(**arg)
      self.checkarray(sol["x"], ref["x"], digits=6)
      self.checkarray(sol["f"], ref["f"], digits=6)
      self.assertEqual(solver.stats()["return_status"], "Solve_Succeeded")
      self.assertTrue(solver.stats()["success"])
    solver = ca.nlpsol("solver", "scpgen", nlp, {"qpsol": "qrqp", "qpsol_options": qpsol_options, "print_time": False})
    with self.assertOutput([], ["time spent"]):
      solver(**arg)
    solver = ca.nlpsol("solver", "scpgen", nlp, {"max_iter": 1, "qpsol": "qrqp", "qpsol_options": qpsol_options})
    solver(**arg)
    self.assertEqual(solver.stats()["return_status"], "Maximum_Iterations_Exceeded")
    self.assertFalse(solver.stats()["success"])
    x = ca.MX.sym("x", 2)
    opts = {"qpsol": "qrqp", "qpsol_options": qpsol_options, "print_time": False}
    solver = ca.nlpsol("solver", "scpgen", {"x": x, "f": x[0]**2-x[1]**2+x[1]**4, "g": x[0]+x[1]}, opts)
    with self.assertInAnyOutput("Hessian indefinite in the search direction"):
      sol = solver(x0=[0.5, 0.1], lbg=-1, ubg=1)
    self.checkarray(sol["x"], ca.DM.zeros(2), digits=6)
    solver = ca.nlpsol("solver", "scpgen", {"x": x, "f": ca.sqrt(x[0])+x[1]**2, "g": x[0]+x[1]}, opts)
    with self.assertInAnyOutput("nan detected"):
      solver(x0=[-1, 1], lbg=-1, ubg=1)
    self.assertEqual(solver.stats()["return_status"], "Non_Regular_Sensitivities")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_NAN")

  @requires_nlpsol("scpgen")
  def test_scpgen_gauss_newton(self):
    # Residual Jacobian columns that overlap only partially
    x = ca.MX.sym("x", 3)
    r = ca.vertcat(x[0]*x[1]-1, x[1]-2, x[2]-3)
    opts = {"qpsol": "qrqp", "qpsol_options": {"print_iter": False, "print_header": False, "error_on_fail": False},
            "print_time": False}
    ref = ca.nlpsol("solver", "scpgen", {"x": x, "f": ca.dot(r, r)/2, "g": ca.sum1(x)}, opts)
    solver = ca.nlpsol("solver", "scpgen", {"x": x, "f": r, "g": ca.sum1(x)},
                       dict(opts, hessian_approximation="gauss-newton"))
    arg = dict(x0=1, lbg=-10, ubg=10)
    self.checkarray(solver(**arg)["x"], ref(**arg)["x"], digits=6)
    self.assertTrue(solver.stats()["success"])

  @memory_heavy()
  def test_nonregular_point(self):
    x=ca.SX.sym("x")

    nlp={'x':x,'f':(x+1)**2, 'g': ca.sqrt(x)}

    for Solver, solver_options, aux_options in solvers:
      if Solver in ["madnlp", "fatrop"]: continue
      
      print("test_nonregular_point",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-1000]
      solver_in["ubx"]=[1000]
      solver_in["lbg"]=[-1000]
      solver_in["ubg"]=[1000]
      solver_in["x0"] = 1e-4
      try:
        print(solver(**solver_in))
      except:
        pass
      if Solver not in ["ipopt","snopt","blocksqp","bonmin","knitro","sleqp","alpaqa","uno"]:
        self.assertTrue(solver.stats()["unified_return_status"]=="SOLVER_RET_NAN")
      self.assertFalse(solver.stats()["success"])

    nlp={'x':x,'f':x**2, 'g': ca.sqrt(x)}
    for Solver, solver_options, aux_options in solvers:
      if Solver in ["madnlp", "fatrop"]: continue
      print("test_nonregular_point",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-2]
      solver_in["ubg"]=[2]
      solver_in["x0"] = -2
      try:
        print(solver(**solver_in))
        solver_out = solver(**solver_in)
      except:
        pass
      if Solver not in ["ipopt","snopt","bonmin","knitro","sleqp","alpaqa"]:
        self.assertTrue(solver.stats()["unified_return_status"]=="SOLVER_RET_NAN")
      self.assertFalse(solver.stats()["success"])

  def test_iteration_interrupt(self):
  
   #add test for keyboard interrupt in fun_eval, not just iteration_callback
   
   class mycallback(ca.Callback):
      def __init__(self, name):
        ca.Callback.__init__(self)
        opts = {"enable_fd":True}
        self.construct(name, opts)

      def eval(self,argin):
        raise KeyboardInterrupt()

   interrupt = mycallback("interrupt")  # pyright: ignore[reportAssignmentType]
   x = ca.MX.sym("x")
   nlp = {"x":x,"f":interrupt(x),"g":x}
   for Solver, solver_options, aux_options in solvers:
     if Solver in ["madnlp"]: continue
     solver_options = dict(solver_options)
     solver_options["error_on_fail"] = True
     solver = ca.nlpsol("solver",Solver,nlp,solver_options)

     with self.assertInAnyOutput("KeyboardInterrupt"):
       solver(lbg=-5,ubg=5)

     with self.assertRaises(Exception):
         solver(lbg=-5,ubg=5)

   for Solver, solver_options, aux_options in solvers:
      
      #if Solver not in ["ipopt","sqpmethod"]: continue
      if Solver in ["worhp","blocksqp","knitro","bonmin","snopt","alpaqa","fatrop","madnlp"]: continue
      print("test_iteration_interrupt",Solver,solver_options)

      opti = ca.Opti()

      x = opti.variable()

      def interrupt(i):
        raise KeyboardInterrupt()

      opti.minimize((x-1)**4)
      opti.subject_to(-5<=(x<=5))


      opts = dict(solver_options)
      if Solver=="bonmin":
        opts["discrete"] = [1]

      opti.solver(Solver, opts)
      sol = opti.solve()
      opti.callback(interrupt)
      with self.assertRaises(Exception):
        sol = opti.solve()

      def interrupt(i):
        raise Exception()
      opti.callback(interrupt)
      opts["iteration_callback_ignore_errors"] = False
      opti.solver(Solver, opts)
      with self.assertRaises(Exception):
        sol = opti.solve()

      opts["iteration_callback_ignore_errors"] = True
      opti.solver(Solver, opts)
      sol = opti.solve()

      def interrupt(i):
        raise KeyboardInterrupt()
      opti.callback(interrupt)
      with self.assertRaises(Exception):
        sol = opti.solve()


  @requires_nlpsol("ipopt")
  def test_eval_interrupt_stops_ipopt(self):
    # A KeyboardInterrupt in a Callback must abort the solve, not count as a failed evaluation
    class Counter(ca.Callback):
      def __init__(self):
        ca.Callback.__init__(self)
        self.n = 0
        self.construct("counter", {"enable_fd":True})
      def eval(self, arg):
        self.n += 1
        if self.n>=3: raise KeyboardInterrupt()
        return [(arg[0]-1)**2]
    f = Counter()
    x = ca.MX.sym("x")
    solver = ca.nlpsol("solver","ipopt",{"x":x,"f":f(x)},{"print_time":False,"ipopt.print_level":0,"ipopt.sb":"yes","ipopt.hessian_approximation":"limited-memory"})
    solver(x0=5)
    self.assertEqual(solver.stats()["return_status"], "NonIpopt_Exception_Thrown")
    self.assertEqual(f.n, 3)

  def test_discrete(self):
    self.message("rosenbrock, limited-memory hessian approx")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1.4-x)**2+100*(y-x**2)**2}

    for Solver, solver_options, aux_options in solvers:
      if not aux_options["discrete"]: continue
      print("test_discrete",Solver,solver_options)
      solver_options = dict(solver_options)
      solver_options["discrete"] = [1,0]
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0.16,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,6,str(Solver))

      self.check_serialize(solver,solver_in)

    for Solver, solver_options, aux_options in solvers:
      if not aux_options["discrete"]: continue
      print("test_discrete",Solver,solver_options)
      solver_options = dict(solver_options)
      solver_options["discrete"] = [0,1]
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],2e-4,3,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],ca.sqrt(2),3,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],2,3,str(Solver))

      self.check_serialize(solver,solver_in)
  def test_nan(self):
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':-x,'g':x}
    for Solver, solver_options, aux_options in solvers:
      
      print("test_nan",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)

      for x in ["x","g"]:
        lb = "lb"+x
        ub = "ub"+x
        for data in [{lb:3,ub:-3},
                     {lb:np.inf,ub:np.inf},
                     {lb:-np.inf,ub:-np.inf},
                     {lb:np.nan},
                     {ub:np.nan},
                     ]:
          print(data)
          with self.assertInException("Ill-posed"):
            solver(**data)

  def test_wrongdims(self):
    x=ca.SX.sym("x",2)
    nlp={'x':x, 'f':-x[0],'g':ca.diag(x)}

    for Solver, solver_options, aux_options in solvers:
      print("test_wrongdims",Solver,solver_options)
      with self.assertInException("dense vector"):
        solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
    nlp={'x':x, 'f':-x[0],'g':x @ x.T}

    for Solver, solver_options, aux_options in solvers:
      print("test_wrongdims",Solver,solver_options)
      with self.assertInException("dense vector"):
        solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)

    nlp={'x':x, 'f':ca.SX(1,1),'g':x}

    for Solver, solver_options, aux_options in solvers:
      print("test_wrongdims",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)

    nlp={'x':x, 'f':ca.SX.zeros(0,0),'g':x}

    for Solver, solver_options, aux_options in solvers:
      print("test_wrongdims",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)

    nlp={'x':x, 'g':x}
    for Solver, solver_options, aux_options in solvers:
      print("test_wrongdims",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)

    x = ca.vec(ca.diag(ca.SX.sym("x",2)))
    nlp={'x':x, 'f':x.T @ x,'g':x[0]}
    for Solver, solver_options, aux_options in solvers:
      print("test_wrongdims",Solver,solver_options)
      with self.assertInException("dense vector"):
        solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)


  def test_initialcond(self):
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':-ca.cos(x),'g':x}

    for Solver, solver_options, aux_options in solvers:
      if Solver=="fatrop": continue
      print("test_initialcond",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[6*pi+0.01]
      solver_in["lbx"]=-inf
      solver_in["ubx"]=inf
      solver_in["lbg"]=-100
      solver_in["ubg"]=100
      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["x"][0],6*pi,6,str(Solver))

  def test_boundsviol(self):
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':x}

    for Solver, solver_options, aux_options in solvers:
      print("test_boundsviol",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[-20]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      with self.assertRaises(Exception):
        solver_out = solver(**solver_in)

    for Solver, solver_options, aux_options in solvers:
      print("test_boundsviol",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[-20]
      with self.assertRaises(Exception):
        solver_out = solver(**solver_in)

  def test_IPOPT(self):
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':x}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPT",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,9,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["g"][0],1,9,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,9,str(Solver))
      print("unified_return_status",solver.stats()["unified_return_status"])      
      self.assertEqual(solver.stats()["unified_return_status"],"SOLVER_RET_SUCCESS")


      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,debug_mode=True,**aux_options["codegen"])

  def test_IPOPT_par(self):
    x=ca.SX.sym("x")
    p=ca.SX.sym("p")
    nlp={'x':x, 'p':p, 'f':(x-p)**2, 'g':x}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPT_par",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_in["p"]=1
      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,9,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,9,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTinf(self):
    self.message("trivial IPOPT, infinity bounds")
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':x}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTinf",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-inf]
      solver_in["ubx"]=[inf]
      solver_in["lbg"]=[-inf]
      solver_in["ubg"]=[inf]

      if Solver in ["worhp"]:
        with self.assertRaises(Exception):
          solver_out = solver(**solver_in)
        return




      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,7,str(Solver) + str(solver_out["x"][0]-1))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,9,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,9,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      if Solver in ["worhp"]:
        with self.assertRaises(Exception):
          solver_out = solver(**solver_in)
        return

      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,7,str(Solver) + str(solver_out["x"][0]-1))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,9,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,9,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])



  def test_IPOPTrb(self):
    self.message("rosenbrock, limited-memory hessian approx")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2}

    for Solver, solver_options, aux_options in solvers:
      if "sqpmethod"==Solver and "regularize" in str(solver_options): continue
      if "snopt"==Solver: continue
      print("test_IPOPTrb",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,5,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTrb2(self):
    self.message("rosenbrock, limited-memory hessian approx")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      if "sqpmethod"==Solver and "regularize" in str(solver_options): continue
      print("test_IPOPTrb2",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      if "knitro" not in str(Solver): self.assertTrue(solver.stats()["success"])

      digits = 6

      self.assertAlmostEqual(solver_out["f"][0],0,digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,digits,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,5,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,5,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
        
  def test_IPOPTrbf(self):
    self.message("rosenbrock fixed, limited-memory hessian approx")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTrbf",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0,1]
      if "qrqp" in str(solver_options): solver_in["x0"]=[0.6,1]
      solver_in["lbx"]=[-10,1]
      solver_in["ubx"]=[10,1]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]

      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,7,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,7,str(Solver))
      if "stabilizedsqp" not in str(Solver):
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5,str(Solver))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,5,str(Solver))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,5,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  @requires_nlpsol("knitro")
  def test_knitro_options_file(self):
    x = ca.MX.sym("x")
    
    nlp = {"x": x, "f":x**2}
    with open("my_knitro.opt","w") as f:
        f.write("maxit            42\n")
    
    solver = ca.nlpsol("solver","knitro",nlp,{"options_file":"my_knitro.opt"})
    with self.assertOutput(["maxit:","42"],[]):
        solver()
 
  @requires_nlpsol("ipopt")
  def test_ipopt_linear_solvers(self):

    solvers = ["mumps"]
    if 'spral' in ca.CasadiMeta.feature_list():
        solvers.append("spral")
    # mac's mockup-HSL ma27 is non-functional for ipopt (works on Linux)
    if ca.has_linsol("ma27") and sys.platform != "darwin":
        solvers.append("ma27")

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj = (1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj, 'g':x**2+y**2}

    c_r = 4.56748075136258e-02;
    x_r = [7.86415156987791e-01,6.17698316967954e-01]
    
    for solver in solvers:
      print("test_ipopt_solver",solver)
      solver = ca.nlpsol("mysolver", "ipopt", nlp, {"ipopt.linear_solver": solver})
      solver_in = {}
      solver_in["x0"]=[0.5,0.5]
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[1]
      solver_out = solver(**solver_in)
      solver_out = solver_out
      digits = 7
      self.assertAlmostEqual(solver_out["f"][0],c_r,digits,str(solver))
      self.assertAlmostEqual(solver_out["x"][0],x_r[0],digits,str(solver))
      self.assertAlmostEqual(solver_out["x"][1],x_r[1],digits,str(solver))
      print(solver.stats())
    
  @requires_nlpsol("uno")
  def test_uno_linear_solvers(self):

    solvers = ["MUMPS"]
    if 'spral' in ca.CasadiMeta.feature_list():
        solvers.append("SSIDS")
    if ca.has_linsol("ma27") and sys.platform != "darwin":
        solvers.append("MA27")

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj = (1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj, 'g':x**2+y**2}

    c_r = 4.56748075136258e-02;
    x_r = [7.86415156987791e-01,6.17698316967954e-01]

    for solver in solvers:
      print("test_uno_linear_solvers",solver)
      mysolver = ca.nlpsol("mysolver", "uno", nlp, {"print_time":False,
        "uno": {"preset": "ipopt", "linear_solver": solver, "primal_tolerance":1e-8, "dual_tolerance":1e-8}})
      solver_in = {}
      solver_in["x0"]=[0.5,0.5]
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[1]
      solver_out = mysolver(**solver_in)
      digits = 6
      self.assertAlmostEqual(solver_out["f"][0],c_r,digits,str(solver))
      self.assertAlmostEqual(solver_out["x"][0],x_r[0],digits,str(solver))
      self.assertAlmostEqual(solver_out["x"][1],x_r[1],digits,str(solver))
      print(mysolver.stats())

  @requires_nlpsol("ipopt")
  def test_ipopt_interface_options(self):
    x = ca.SX.sym("x", 2)
    p = ca.SX.sym("p")
    f = (1-x[0])**2 + p*(x[1]-x[0]**2)**2
    g = ca.vertcat(x[0]**2+x[1]**2, x[0]+x[1])
    nlp = {"x": x, "p": p, "f": f, "g": g}
    arg = dict(x0=[0.5, 0.5], p=100, lbg=[0, -10], ubg=[1, 10], lbx=[-2, -2], ubx=[2, 0.5])
    base = {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"}
    ref = ca.nlpsol("solver", "ipopt", nlp, base)(**arg)
    lam_f = ca.SX.sym("lam_f")
    lam_g = ca.SX.sym("lam_g", 2)
    hess_lag = ca.Function("hess_lag", [x, p, lam_f, lam_g], [ca.triu(ca.hessian(lam_f*f + ca.dot(lam_g, g), x)[0])])
    jac_g = ca.Function("jac_g", [x, p], [g, ca.jacobian(g, x)])
    grad_f = ca.Function("grad_f", [x, p], [f, ca.gradient(f, x)])
    lbfgs = {"ipopt.hessian_approximation": "limited-memory"}
    for opts, clip, digits in [
        ({"var_string_md": {"idx_names": ["a", "b"]}, "var_integer_md": {"foo": [1, 2]}, "var_numeric_md": {"bar": [1.0, 2.0]},
          "con_string_md": {"idx_names": ["c", "d"]}, "con_integer_md": {"foo": [1, 2]}, "con_numeric_md": {"bar": [1.0, 2.0]}}, False, 10),
        ({"hess_lag": hess_lag, "jac_g": jac_g, "grad_f": grad_f}, False, 10),
        ({"convexify_strategy": "eigen-clip", "convexify_margin": 1e-6, "max_iter_eig": 100}, False, 10),
        ({"clip_inactive_lam": True}, True, 10),
        ({"clip_inactive_lam": True, "inactive_lam_strategy": "abstol", "inactive_lam_value": 1e-4}, True, 10),
        (dict(lbfgs, pass_nonlinear_variables=True), False, 7),
        (dict(lbfgs, pass_nonlinear_variables=True, nonlinear_variables=[True, True]), False, 7),
        ({"ipopt.resto": {"max_iter": 100}}, False, 10)]:
      solver = ca.nlpsol("solver", "ipopt", nlp, dict(base, **opts))
      for s in [solver, ca.Function.deserialize(solver.serialize())]:
        sol = s(**arg)
        self.checkarray(sol["x"], ref["x"], digits=digits)
        self.checkarray(sol["lam_x"][1], ref["lam_x"][1], digits=digits)
        if clip:
          self.checkarray(sol["lam_g"], ca.DM.zeros(2))
          self.checkarray(sol["lam_x"][0], 0)
    with self.assertInException("inactive_lam_strategy 'foo' unknown"):
      ca.nlpsol("solver", "ipopt", nlp, dict(base, clip_inactive_lam=True, inactive_lam_strategy="foo"))(**arg)
    with self.assertInException("Wrong length (1) for 'nonlinear_variables'"):
      ca.nlpsol("solver", "ipopt", nlp, dict(base, nonlinear_variables=[True]))
    with self.assertInException("No such IPOPT option: foo"):
      ca.nlpsol("solver", "ipopt", nlp, dict(base, **{"ipopt.foo": 1}))(**arg)

  @requires_nlpsol("ipopt")
  def test_ipopt_return_status(self):
    self.message("ipopt return status")
    x = ca.MX.sym("x")
    y = ca.MX.sym("y")
    base = {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"}
    rosen = {"x": ca.vertcat(x, y), "f": (1-x)**2+100*(y-x**2)**2, "g": x**2+y**2}
    rarg = dict(lbg=0, ubg=1)
    for nlp, opts, arg, status, unified in [
        ({"x": x, "f": -x}, {}, {}, "Diverging_Iterates", "SOLVER_RET_UNKNOWN"),
        ({"x": x, "f": x, "g": ca.vertcat(x, 2*x)}, {}, dict(lbg=[0, 1], ubg=[0, 1]), "Not_Enough_Degrees_Of_Freedom", "SOLVER_RET_UNKNOWN"),
        ({"x": x, "f": ca.log(x)}, {}, dict(x0=-1), "Invalid_Number_Detected", "SOLVER_RET_UNKNOWN"),
        ({"x": x, "f": x**2, "g": x**2}, {}, dict(lbg=-2, ubg=-1), "Infeasible_Problem_Detected", "SOLVER_RET_UNKNOWN"),
        (rosen, {"ipopt.max_cpu_time": 1e-9}, rarg, "Maximum_CpuTime_Exceeded", "SOLVER_RET_LIMITED"),
        (rosen, {"ipopt.max_wall_time": 1e-9}, rarg, "Maximum_WallTime_Exceeded", "SOLVER_RET_LIMITED"),
        (rosen, {"ipopt.tol": 1e-30, "ipopt.acceptable_tol": 1e-1, "ipopt.acceptable_iter": 1, "clip_inactive_lam": True},
         rarg, "Solved_To_Acceptable_Level", "SOLVER_RET_SUCCESS")]:
      # Windows measures CPU time in ~15ms ticks: a short solve may take zero
      if os.name == "nt" and status == "Maximum_CpuTime_Exceeded": continue
      solver = ca.nlpsol("solver", "ipopt", nlp, dict(base, **opts))
      with capture_stdout():
        solver(**arg)
      self.assertEqual(solver.stats()["return_status"], status)
      self.assertEqual(solver.stats()["unified_return_status"], unified)
    with self.assertInAnyOutput("There are 2 variables and 1 constraints"):
      sol = ca.nlpsol("solver", "ipopt", rosen, dict(base, verbose=True, **{"ipopt.hessian_approximation": "limited-memory"}))(**rarg)
    ref = ca.nlpsol("solver", "ipopt", rosen, base)(**rarg)
    self.checkarray(sol["x"], ref["x"], digits=6)
    old = os.environ.get("IPOPT_DEFAULT_LINEAR_SOLVER")
    try:
      os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"] = "mumps"
      self.checkarray(ca.nlpsol("solver", "ipopt", rosen, base)(**rarg)["x"], ref["x"])
      # The plugin's C runtime may not see os.environ changes on Windows
      if os.name != "nt":
        os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"] = "foo"
        with capture_stdout():
          with self.assertInException("Corrupted IPOPT_DEFAULT_LINEAR_SOLVER"):
            ca.nlpsol("solver", "ipopt", rosen, base)(**rarg)
    finally:
      if old is None:
        del os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"]
      else:
        os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"] = old

  @requires_nlpsol("ipopt")
  def test_ipopt_codegen_options(self):
    self.message("ipopt code generation of options")
    x = ca.MX.sym("x", 2)
    nlp = {"x": x, "f": ca.sumsqr(x-3), "g": x[0]+x[1]}
    arg = {"x0": [0, 0], "lbx": [-10, -10], "ubx": [0.2, 10], "lbg": -10, "ubg": 1}
    opts = {"print_time": False, "error_on_fail": False, "ipopt": {"tol": 1e-10, "print_level": 0, "max_iter": 100,
            "mu_strategy": "adaptive", "resto": {"max_iter": 100}}}
    solver = ca.nlpsol("solver", "ipopt", nlp, opts)
    self.checkarray(solver(**arg)["x"], ca.DM([0.2, 0.8]), digits=7)
    if args.run_slow:
      self.check_codegen(solver, arg, std="c99", extralibs=["ipopt"], digits=8)
    old = os.environ.get("IPOPT_DEFAULT_LINEAR_SOLVER")
    try:
      os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"] = "mumps"
      cg = ca.CodeGenerator("cg")
      cg.add(ca.nlpsol("solver", "ipopt", nlp, opts))
      self.assertTrue('AddIpoptStrOption(d->ipopt, "linear_solver","mumps")' in cg.dump())
    finally:
      if old is None:
        del os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"]
      else:
        os.environ["IPOPT_DEFAULT_LINEAR_SOLVER"] = old
    self.assertTrue('AddIpoptIntOption(d->ipopt, "resto.max_iter",100)' in cg.dump())
    self.assertTrue('AddIpoptStrOption(d->ipopt, "mu_strategy","adaptive")' in cg.dump())

  @requires_nlpsol("ipopt")
  def test_nlpsol_options(self):
    self.assertEqual(ca.nlpsol_in(), ["x0", "p", "lbx", "ubx", "lbg", "ubg", "lam_x0", "lam_g0"])
    self.assertEqual(ca.nlpsol_out(), ["x", "f", "g", "lam_x", "lam_g", "lam_p"])
    self.assertEqual(ca.nlpsol_default_in(), [0, 0, -inf, inf, -inf, inf, 0, 0])
    self.assertEqual(ca.nlpsol_option_type("ipopt", "max_iter_eig"), "OT_DOUBLE")
    self.assertTrue("max_iter_eig" in ca.nlpsol_options("ipopt"))
    self.assertTrue("eigenvalue" in ca.nlpsol_option_info("ipopt", "max_iter_eig"))
    x = ca.MX.sym("x", 2)
    p = ca.MX.sym("p")
    nlp = {"x": x, "p": p, "f": (x[0]-p)**2+x[1]**2, "g": x[0]+x[1]}
    base = {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"}
    arg = dict(x0=[3, 3], p=1, lbx=[-5, 0.5], ubx=[5, 5], lbg=-10, ubg=10)
    ref = ca.nlpsol("solver", "ipopt", nlp, base)(**arg)
    for opts in [{"bound_consistency": True}, {"calc_multipliers": True}, {"min_lam": 1e-3},
                 {"sens_linsol": "qr", "sens_linsol_options": {}, "sens_force_equality": True},
                 {"no_nlp_grad": True, "calc_lam_p": False, "calc_lam_x": False, "calc_f": False, "calc_g": False}]:
      sol = ca.nlpsol("solver", "ipopt", nlp, dict(base, **opts))(**arg)
      for k in ["x", "f", "g", "lam_x", "lam_g"]:
        self.checkarray(sol[k], ref[k], digits=7)
    F = ca.Function("nlp", [x, p], [nlp["f"], nlp["g"]], ["x", "p"], ["f", "g"])
    self.checkarray(ca.nlpsol("solver", "ipopt", F, base)(**arg)["x"], ref["x"], digits=8)
    if args.run_slow:
      cg = ca.CodeGenerator("nlp.c")
      cg.add(F)
      cg.add(F.jacobian())
      _, libname = self.compile_external("nlp", cg.generate())
      sol = ca.nlpsol("solver", "ipopt", libname, dict(base, **{"ipopt.hessian_approximation": "limited-memory"}))(**arg)
      self.checkarray(sol["x"], ref["x"], digits=8)
    for opts in [{"oracle_options": {"cse": True}}, {"iteration_callback_step": 2, "eval_errors_fatal": True}]:
      solver = ca.nlpsol("solver", "ipopt", nlp, dict(base, **opts))
      self.checkarray(solver(**arg)["x"], ref["x"], digits=8)
    self.assertTrue(solver.is_a("Nlpsol"))
    self.assertTrue(solver.is_a("FunctionInternal"))
    self.assertFalse(solver.is_a("FunctionInternal", False))
    sol = ca.nlpsol("solver", "ipopt", nlp, dict(base, bound_consistency=True))(**dict(arg, lbx=[-inf, 0.5], ubx=[inf, 5]))
    self.checkarray(sol["lam_x"][0], 0)
    self.checkarray(sol["x"], ref["x"], digits=7)
    with self.assertInException("No such field: foo"):
      ca.nlpsol("solver", "ipopt", dict(nlp, foo=x), base)
    q = ca.MX.sym("q")
    with self.assertInException("since [q] are free"):
      ca.nlpsol("solver", "ipopt", ca.Function("nlp", [x, p], [nlp["f"]+q, nlp["g"]], ["x", "p"], ["f", "g"], {"allow_free": True}), base)
    with self.assertInException("the NLP function must have inputs (x, p) and outputs (f, g)"):
      ca.nlpsol("solver", "ipopt", ca.Function("nlp", [x, p], [nlp["f"], nlp["g"]]), base)
    with self.assertInException("Options 'no_nlp_grad' and 'calc_lam_p' inconsistent"):
      ca.nlpsol("solver", "ipopt", nlp, dict(base, no_nlp_grad=True))
    with self.assertInException("\"discrete\" option has wrong length"):
      ca.nlpsol("solver", "ipopt", nlp, dict(base, discrete=[True]))
    with self.assertInException("Discrete variables require a solver with integer support"):
      ca.nlpsol("solver", "ipopt", nlp, dict(base, discrete=[True, False]))
    solver = ca.nlpsol("solver", "ipopt", nlp, dict(base, warn_initial_bounds=True))
    with self.assertOutput(["minimize f(x;p) subject to lbx<=x<=ubx"], []):
      solver.disp(True)
    with self.assertInAnyOutput("The initial guess does not satisfy LBX and UBX"):
      solver(**dict(arg, x0=[10, 3]))
    with self.assertInAnyOutput("NLP is overconstrained"):
      solver(x0=[1, 1], p=1, lbx=[1, 1], ubx=[1, 1], lbg=2, ubg=2)
    for bad, msg in [(dict(lbx=[1, 0], ubx=[0, 1]), "LBX[0] <= UBX[0] was violated"),
                     (dict(lbg=1, ubg=0), "LBG[0] <= UBG[0] was violated"),
                     (dict(lbx=inf), "LBX[0] <= UBX[0] was violated")]:
      with self.assertInException(msg):
        solver(**dict(arg, **bad))

  @requires_nlpsol("ipopt")
  def test_ipopt_stats_per_call(self):
    x = ca.MX.sym("x")

    nlp = {"x":x,"f":x**2}

    solver = ca.nlpsol("solver","ipopt",nlp)

    solver()
    s1 = solver.stats()
    solver()

    s2 = solver.stats()
    self.assertEqual(s1["n_call_nlp_f"],s2["n_call_nlp_f"])

  def test_warmstart(self):

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj = (1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj, 'g':x**2+y**2}

    
    c_r = 4.56748075136258e-02;
    x_r = [7.86415156987791e-01,6.17698316967954e-01]

    for Solver, solver_options, aux_options in solvers:
      print("test_warmstart",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0.5,0.5]
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[1]
      solver_out = solver(**solver_in)
      oldsolver_out = solver_out

      digits = 5

      self.assertAlmostEqual(solver_out["f"][0],c_r,digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],x_r[0],digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],x_r[1],digits,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5 if Solver=="snopt" else 8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,5 if Solver=="snopt" else 8,str(Solver))
      if Solver not in ["bonmin","sleqp"]: self.assertAlmostEqual(solver_out["lam_g"][0],0.12149655447670,6,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,digits=codegen_check_digits,**aux_options["codegen"])

      self.message(":warmstart")
      if "ipopt" in str(Solver):
        oldsolver=solver
        options = dict(solver_options)
        options["ipopt.warm_start_init_point"]="yes"
        options["ipopt.warm_start_bound_push"]=1e-6
        options["ipopt.warm_start_slack_bound_push"]=1e-6
        options["ipopt.warm_start_mult_bound_push"]=1e-6
        options["ipopt.mu_init"]=1e-6
        solver = ca.nlpsol("mysolver", Solver, nlp, options)

        solver_in["lbx"]=[-10]*2
        solver_in["ubx"]=[10]*2
        solver_in["lbg"]=[0]
        solver_in["ubg"]=[1]
        solver_in["x0"]=oldsolver_out["x"]
        solver_in["lam_g0"]=oldsolver_out["lam_g"]
        if "bonmin" not in str(Solver): solver_in["lam_x0"] =oldsolver_out["lam_x"]


        solver_out = solver(**solver_in)
        
        if aux_options["codegen"]:
           self.check_codegen(solver,solver_in,digits=codegen_check_digits,**aux_options["codegen"])

  def test_IPOPTrhb2_gen(self):
    self.message("rosenbrock, exact hessian generated, constrained")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj = (1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj, 'g':x**2+y**2}

    c_r = 4.56748075136258e-02;
    x_r = [7.86415156987791e-01,6.17698316967954e-01]

    sigma=ca.SX.sym("sigma")
    lambd=ca.SX.sym("lambd")

    for Solver, solver_options, aux_options in solvers:
      if "madnlp" in Solver: continue
      print("test_IPOPTrhb2_gen",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {} #"toldx": 1e-15, "tolgl": 1e-15}).iteritems():
      solver_in["x0"]=[0.5,0.5]
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[1]
      solver_out = solver(**solver_in)

      digits = 5

      self.assertAlmostEqual(solver_out["f"][0],c_r,digits,str(Solver) + str(solver_out["f"][0]) + ":" + str(c_r))
      self.assertAlmostEqual(solver_out["x"][0],x_r[0],digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],x_r[1],digits,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5 if Solver=="snopt" else 8,str(Solver)+str(6 if Solver=="snopt" else 8))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,5 if Solver=="snopt" else 8,str(Solver))
      if Solver not in ["bonmin","sleqp"]: self.assertAlmostEqual(solver_out["lam_g"][0],0.12149655447670,6,str(Solver))
      self.check_serialize(solver, solver_in)

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,digits=codegen_check_digits,**aux_options["codegen"])


  def test_jacG_empty(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj = (1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj, 'g':1}

    for Solver, solver_options, aux_options in solvers:
      if "worhp"==Solver:
        continue
      if "sqpmethod"==Solver:
        continue
      if "snopt"==Solver:
        continue
      if "fatrop"==Solver:
        continue
      if "madnlp"==Solver:
        continue
      print("test_jacG_empty",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0.5,0.5]
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[2]
      solver_out = solver(**solver_in)

      digits = 5

      self.checkarray(solver_out["f"],ca.DM([0]),str(Solver),digits=digits)
      self.checkarray(solver_out["x"],ca.DM([1,1]),str(Solver),digits=digits)
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM([0,0]),str(Solver),digits=digits)
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_g"],ca.DM([0]),str(Solver),digits=digits)

      if aux_options["codegen"]:
        if "ipopt"==Solver: continue # Empty sparsity pattern not supported in IPOPT C interface
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTrhb2_gen_par(self):
    self.message("rosenbrock, exact hessian generated, constrained, parametric")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    p=ca.SX.sym("p")

    obj = (p-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'p':p, 'f':obj, 'g':x**2+y**2}

    c_r = 4.56748075136258e-02;
    x_r = [7.86415156987791e-01,6.17698316967954e-01]

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTrhb2_gen_par",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["x0"]=[0.5,0.5]
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[1]
      solver_in["p"]=[1]


      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,digits=codegen_check_digits,**aux_options["codegen"])
      solver_out = solver(**solver_in)

      digits = 5

      self.assertAlmostEqual(solver_out["f"][0],c_r,digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],x_r[0],digits,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],x_r[1],digits,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5 if Solver=="snopt" else 8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,5 if Solver=="snopt" else 8,str(Solver))
      if Solver not in ["bonmin","sleqp"]: self.assertAlmostEqual(solver_out["lam_g"][0],0.12149655447670,6,str(Solver))


  def test_IPOPTrhb_gen(self):
    self.message("rosenbrock, exact hessian generated")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj=(1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj}

    sigma=ca.SX.sym("sigma")

    for Solver, solver_options, aux_options in solvers:
      if "sqpmethod"==Solver and "regularize" in str(solver_options): continue
      if "snopt"==Solver: continue
      print("test_IPOPTrhb_gen",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_out = solver(**solver_in)
      xdig = 6
      
      if Solver=="uno" and "LBFGS" in str(solver_options):
        xdig = 7
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,xdig,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,xdig,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,8,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTrhb_gen_xnonfree(self):
    self.message("rosenbrock, exact hessian generated, non-free x")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    obj=(1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'f':obj}

    sigma=ca.SX.sym("sigma")

    for Solver, solver_options, aux_options in solvers:
      if "sqpmethod"==Solver and "regularize" in str(solver_options): continue
      if "snopt"==Solver: continue
      print("test_IPOPTrhb_gen_xnonfree",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[1,-10]
      solver_in["ubx"]=[1,10]



      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,9,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,6,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,digits=codegen_check_digits,**aux_options["codegen"])

  def test_IPOPTrhb_gen_par(self):
    self.message("rosenbrock, exact hessian generated, parametric")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    p=ca.SX.sym("p")
    obj=(p-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(*[x,y]), 'p':p, 'f':obj}

    sigma=ca.SX.sym("sigma")

    for Solver, solver_options, aux_options in solvers:
      if "sqpmethod"==Solver and "regularize" in str(solver_options): continue
      if "snopt"==Solver: continue
      print("test_IPOPTrhb_gen_par",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]*2
      solver_in["ubx"]=[10]*2
      solver_in["p"]=1
      solver_out = solver(**solver_in)
      xdig = 6
      if Solver=="uno" and "LBFGS" in str(solver_options):
        xdig = 7
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,xdig,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,xdig,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
        
  @memory_heavy()
  def test_IPOPTnorm(self):
    self.message("IPOPT min ||x||^2_2")
    def norm_2(mx):
      return c.dot(mx,mx)
    N=10
    x=ca.MX.sym("x",N)
    x0=ca.linspace(0,1,N)
    X0=ca.MX(x0)
    nlp={'x':x, 'f':norm_2(x-X0), 'g':2*x}
    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTnorm",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      # ({"tol":1e-8,"max_iter":103, "MaxIter": 103,"print_level":0,"derivative_test":"first-order"}).iteritems():

      solver_in["lbx"]=[-10]*N
      solver_in["ubx"]=[10]*N
      solver_in["lbg"]=[-10]*N
      solver_in["ubg"]=[10]*N
      solver_out = solver(**solver_in)
      print("residuals")
      print(array(solver_out["x"]).squeeze()-x0)
      print("bazmeg", solver_out["f"])
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.checkarray(array(solver_out["x"]).squeeze(),x0,str(Solver),digits=8)
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM([0]*10),str(Solver),digits=8)
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][1],0,8,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
  def test_IPOPTnoc(self):
    self.message("trivial IPOPT, no constraints")
    """ There is an assertion error thrown, but still it works"""
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':(x-1)**2}
    for Solver, solver_options, aux_options in solvers:
      if "snopt"==Solver: continue
      print("test_IPOPTnoc",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      # ({"tol":1e-8,"max_iter":103, "MaxIter": 103,"print_level":0,"derivative_test":"first-order"}).iteritems():

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,7,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTmx(self):
    self.message("trivial IPOPT, using MX")
    x=ca.MX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':2*x}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTmx",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      # ({"tol":1e-8,"max_iter":103, "MaxIter": 103,"print_level":0,"derivative_test":"first-order"}).iteritems():

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,9,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTc(self):
    self.message("trivial, overconstrained")
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':ca.vertcat(*[x,x,x])}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTc",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10, -10, -10]
      solver_in["ubg"]=[10, 10, 10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,9,str(Solver) )
      self.assertAlmostEqual(solver_out["x"][0],1,5,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTc2(self):
    self.message("trivial2, overconstrained")
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':ca.vertcat(*[x,x,x+x])}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTc2",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10, -10, -10]
      solver_in["ubg"]=[10, 10, 10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,10,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,8,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
  def test_IPOPTcmx(self):
    self.message("trivial , overconstrained, using MX")
    x=ca.MX.sym("x")
    nlp={'x':x, 'f':(x-1)**2, 'g':ca.vertcat(*[2*x,3*x,4*x])}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTcmx",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10,-10,-10]
      solver_in["ubg"]=[10,10,10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,9,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,8,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTdeg(self):
    self.message("degenerate optimization IPOPT")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    nlp={'x':ca.vertcat(*[x,y]), 'f':0, 'g':ca.vertcat(*[x-y,x])}
    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTdeg",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10, -10]
      solver_in["ubx"]=[10, 10]
      solver_in["lbg"]=[0, 3]
      solver_in["ubg"]=[0, 3]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["x"][0],solver_out["x"][1],4 if "sqic" in str(solver_options) else 10,"IPOPT")

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_IPOPTdegc(self):
    self.message("degenerate optimization IPOPT, overconstrained")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    nlp={'x':ca.vertcat(*[x,y]), 'f':0, 'g':ca.vertcat(*[x-y,x,x+y])}

    for Solver, solver_options, aux_options in solvers:
      print("test_IPOPTdegc",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=[-10, -10]
      solver_in["ubx"]=[10, 10]
      solver_in["lbg"]=[0, 3 , -10]
      solver_in["ubg"]=[0, 3, 10]
      solver_out = solver(**solver_in)
      # todo: catch error when set([0, 3 , 5]) two times
      self.assertAlmostEqual(solver_out["x"][0],solver_out["x"][1],4 if "sqic" in str(solver_options) else 10,"IPOPT")

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_XfreeChange(self):
    self.message("Change in X settings")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      print("test_XfreeChange",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0,1]
      if "qrqp" in str(solver_options): solver_in["x0"]=[0.6,1]
      solver_in["lbx"]=[-10,-10]
      solver_in["ubx"]=[10,10]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      solver_in["lbx"]=[-10,1]
      solver_in["ubx"]=[10,1]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]



      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["f"][0],0,9,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1,6,str(Solver))
      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_activeLBX(self):
    self.message("active LBX")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      print("test_activeLBX",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0,1]
      if "qrqp" in str(solver_options): solver_in["x0"]=[0.5,1]
      solver_in["lbx"]=[-10,1.2]
      solver_in["ubx"]=[10,2]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      if float(solver_out["x"][0])<0: # JOEL: There appears to be two local minima
        self.assertAlmostEqual(solver_out["f"][0],4.3817250416084308,6,str(Solver))
        self.assertAlmostEqual(solver_out["x"][0],-1.0910624688699295,6,str(Solver))
        self.assertAlmostEqual(solver_out["x"][1],1.2,5,str(Solver))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5 if "stabilizedsqp"==Solver else 8,str(Solver)+str(solver_options))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],-1.9165378046901287,4,str(Solver))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,8,str(Solver))
      else:
        self.assertAlmostEqual(solver_out["f"][0],9.0908263002590e-3,6,str(Solver))
        self.assertAlmostEqual(solver_out["x"][0],1.0952466252248,6,str(Solver))
        self.assertAlmostEqual(solver_out["x"][1],1.2,5,str(Solver))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5 if "stabilizedsqp"==Solver else 8,str(Solver)+str(solver_options))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],-8.6963632695079e-2,4,str(Solver))
        if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,8,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
  def test_activeLBG(self):
    self.message("active LBG")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      print("test_activeLBG",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0,1]
      if "qrqp" in str(solver_options): solver_in["x0"]=[1.5,1]
      solver_in["lbx"]=[-10,-10]
      solver_in["ubx"]=[10,10]
      solver_in["lbg"]=[2.2]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],4.252906468284e-3,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],1.065181061847138,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1.1348189166291160,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,6 if Solver=="snopt" else 8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,4,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],-4.1644422845712e-2,3,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_activeUBG(self):
    self.message("active UBG")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      print("test_activeUBG",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0,1]
      if "qrqp" in str(solver_options): solver_in["x0"]=[1.5,1]
      solver_in["lbx"]=[-10,-10]
      solver_in["ubx"]=[10,10]
      solver_in["lbg"]=[0]
      solver_in["ubg"]=[1.8]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],4.64801220074552e-3,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],9.318651964592811e-1,5,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],8.68134821123689e-1,5,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,5 if Solver=="snopt" else 8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,4,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],4.75846495145007e-2,5,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_activeUBX(self):
    self.message("active UBX")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+100*(y-x**2)**2, 'g':x+y}
    for Solver, solver_options, aux_options in solvers:
      print("test_activeUBX",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["x0"]=[0,1]
      solver_in["lbx"]=[-10,0]
      solver_in["ubx"]=[10,0.9]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],2.626109721583e-3,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][0],9.4882542279172277e-01,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],0.9,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,6 if Solver=="snopt" else 8,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],5.39346608659e-2,4,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_g"][0],0,8,str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
  @memory_heavy()
  def test_QP(self):
    self.message("QP")

    N = 50

    x = ca.SX.sym("x",N)
    x0 = ca.DM(list(range(N)))
    H = ca.diag(list(range(1,N+1)))
    obj = 0.5*ca.mtimes([(x-x0).T,H,(x-x0)])

    nlp = {'x':x, 'f':obj}
    for Solver, solver_options, aux_options in solvers:
      if "snopt"==Solver: continue
      if "fatrop"==Solver: continue
      if Solver=="sqpmethod" and "limited-memory" in str(solver_options): continue
      print("test_QP",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}
      solver_in["lbx"]=-1000
      solver_in["ubx"]=1000
      solver_out = solver(**solver_in)
      self.checkarray(solver_out["x"],x0,str(Solver),digits=2)
      self.assertAlmostEqual(solver_out["f"][0],0,3,str(Solver))
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM.zeros(N,1),str(Solver),digits=4)

  def test_QP2(self):
    H = ca.DM([[1,-1],[-1,2]])
    G = ca.DM([-2,-6])
    A =  ca.DM([[1, 1],[-1, 2],[2, 1]])

    LBA = ca.DM([-inf]*3)
    UBA = ca.DM([2, 2, 3])

    LBX = ca.DM([0.5,0])
    UBX = ca.DM([0.5,inf])

    x=ca.SX.sym("x",2)
    nlp={'x':x, 'f':0.5*ca.mtimes([x.T,H,x])+G.T @ x, 'g':A @ x}

    for Solver, solver_options, aux_options in solvers:
      print("test_QP2",Solver,solver_options)
      options = dict(solver_options)
      if "madnlp" in str(Solver): continue
      if "ipopt" in str(Solver):
        options["ipopt.fixed_variable_treatment"] = "make_constraint"
      solver = ca.nlpsol("mysolver", Solver, nlp, options)
      #{"tol":1e-8,"TolOpti":1e-25,"hessian_approximation":"limited-memory","max_iter":100,"MaxIter": 100,"print_level":0, "fixed_variable_treatment": "make_constraint"}).iteritems():
      solver_in = {}

      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lbg"]=LBA
      solver_in["ubg"]=UBA
      if 'sqic' in str(solver_options):
        continue
      if 'daqp' in str(solver_options):
        continue

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],0.5,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1.25,6,str(Solver))

      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],4.75,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,6,str(Solver))

      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_g"],ca.DM([0,2,0]),str(Solver),digits=6)

      self.assertAlmostEqual(solver_out["f"][0],-7.4375,6,str(Solver))
      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

      solver = ca.nlpsol("mysolver", Solver, nlp, options)
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lbg"]=LBA
      solver_in["ubg"]=UBA

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],0.5,6,str(Solver))
      self.assertAlmostEqual(solver_out["x"][1],1.25,6,str(Solver))

      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],4.75,6,str(Solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,6,str(Solver))

      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_g"],ca.DM([0,2,0]),str(Solver),digits=6)

      self.assertAlmostEqual(solver_out["f"][0],-7.4375,6,str(Solver))
      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_QP2_unconvex(self):
    H = ca.DM([[1,-1],[-1,-2]])
    G = ca.DM([-2,-6])
    A =  ca.DM([[1, 1],[-1, 2],[2, 1]])

    LBA = ca.DM([-inf]*3)
    UBA = ca.DM([2, 2, 3])

    LBX = ca.DM([0]*2)
    UBX = ca.DM([inf]*2)

    x=ca.SX.sym("x",2)
    nlp={'x':x, 'f':0.5*ca.mtimes([x.T,H,x])+G.T @ x, 'g':A @ x}

    for Solver, solver_options, aux_options in solvers:
      print("test_QP2_unconvex",Solver,solver_options)
      options = dict(solver_options)
      if "ipopt" in str(Solver):
        options["ipopt.fixed_variable_treatment"] = "make_constraint"
      solver = ca.nlpsol("mysolver", Solver, nlp, options)
      solver_in = {}
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lbg"]=LBA
      solver_in["ubg"]=UBA

      if "qrqp" in str(solver_options):
        solver_in["x0"]= ca.DM([1,1])
        solver_in["lam_g0"]= ca.DM([1,1,0])
      if 'daqp' in str(solver_options):
        continue
      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],2.0/3,6,str(solver))
      self.assertAlmostEqual(solver_out["x"][1],4.0/3,6,str(solver))

      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,6,str(solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,6,str(solver))

      if "bonmin" not in str(Solver) and "worhp" not in str(Solver): self.checkarray(solver_out["lam_g"],ca.DM([4+8.0/9,20.0/9,0]),str(solver),digits=6)

      self.assertAlmostEqual(solver_out["f"][0],-10-16.0/9,6,str(solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
      solver = ca.nlpsol("mysolver", Solver, nlp, options)

      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lbg"]=LBA
      solver_in["ubg"]=UBA

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],2.0/3,6,str(solver))
      self.assertAlmostEqual(solver_out["x"][1],4.0/3,6,str(solver))

      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][0],0,6,str(solver))
      if "bonmin" not in str(Solver): self.assertAlmostEqual(solver_out["lam_x"][1],0,6,str(solver))

      if "bonmin" not in str(Solver) and "worhp" not in str(Solver): self.checkarray(solver_out["lam_g"],ca.DM([4+8.0/9,20.0/9,0]),str(solver),digits=6)

      self.assertAlmostEqual(solver_out["f"][0],-10-16.0/9,6,str(solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_bug(self):
    x = ca.MX.sym("x", 3)
    y = ca.MX.sym("y", 2)
    f = ca.Function("f", [x, y], [1.])

    aa = ca.MX.sym("aa", 5)
    a = aa[:3]
    b = aa[3:]
    f_call = f(a, b)
    nlp = {'x':aa, 'f':f_call}
    for Solver, solver_options, aux_options in solvers:
      if "worhp" in Solver: continue
      if "snopt"==Solver: continue
      print("test_bug",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

  def test_missing_symbols(self):
    x = ca.MX.sym("x")
    p = ca.MX.sym("p")

    for Solver, solver_options, aux_options in solvers:
      print("test_missing_symbols",Solver,solver_options)
      with self.assertInException("[p] are free"):
        solver = ca.nlpsol("solver",Solver,{"x":x,"f":(x-p)**2}, solver_options)

  @requires_nlpsol("ipopt")
  def test_no_success(self):

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    f = (1-x)**2+100*(y-x**2)**2
    for Solver, solver_options, aux_options in solvers:
      print("test_no_success",Solver,solver_options)
      solver = ca.nlpsol("solver","ipopt",{'x':ca.vertcat(x,y), 'f':f,'g':ca.vertcat(x+1,x-2)})
      solver(x0=0,lbg=0,ubg=0)
      self.assertFalse(solver.stats()["success"])

      solver = ca.nlpsol("solver","ipopt",{'x':ca.vertcat(x,y), 'f':f,'g':ca.vertcat(x+1,x-2)},{"error_on_fail":True})
      with self.assertInException("process"):
        solver(x0=0,lbg=0,ubg=0)

  
  @requires_nlpsol("ipopt")
  def test_postpone_expand(self):
    x = ca.MX.sym("x")
    p = ca.MX.sym("p")
    
    J = ca.Function("jac_f", [x, ca.MX(1,1)], [-x], ['x', 'out_r'], ['jac_r_x'])
    f = ca.Function('f', [x], [x**2], ['x'], ['r'], dict(custom_jacobian = J, jac_penalty = 0))
    
    solver = ca.nlpsol("solver","ipopt",{"x":x,"f":f(x-3)},{"ipopt.max_iter": 5})
    solver()
    self.assertTrue(solver.stats()["unified_return_status"]=="SOLVER_RET_LIMITED")
    self.assertTrue(solver.get_function('nlp_jac_g').is_a("MXFunction"))

    J = ca.Function("jac_f", [x, ca.MX(1,1)], [-x], ['x', 'out_r'], ['jac_r_x'])
    f = ca.Function('f', [x], [x**2], ['x'], ['r'], dict(custom_jacobian = J, jac_penalty = 0))
    
    solver = ca.nlpsol("solver","ipopt",{"x":x,"f":f(x-3)},{"ipopt.max_iter": 5, "expand":True})
    solver()
    self.assertTrue(solver.stats()["return_status"]=="Solve_Succeeded")
    self.assertTrue(solver.get_function('nlp_jac_g').is_a("SXFunction"))
    


    J = ca.Function("jac_f", [x, ca.MX(1,1)], [-x], ['x', 'out_r'], ['jac_r_x'])
    f = ca.Function('f', [x], [x**2], ['x'], ['r'], dict(custom_jacobian = J, jac_penalty = 0))
    
    solver = ca.nlpsol("solver","ipopt",{"x":x,"f":f(x-3)},{"ipopt.max_iter": 5, "postpone_expand":True})
    solver()
    self.assertTrue(solver.stats()["unified_return_status"]=="SOLVER_RET_LIMITED")
    self.assertTrue(solver.get_function('nlp_jac_g').is_a("MXFunction"))

    J = ca.Function("jac_f", [x, ca.MX(1,1)], [-x], ['x', 'out_r'], ['jac_r_x'])
    f = ca.Function('f', [x], [x**2], ['x'], ['r'], dict(custom_jacobian = J, jac_penalty = 0))
    
    solver = ca.nlpsol("solver","ipopt",{"x":x,"f":f(x-3)},{"ipopt.max_iter": 5, "expand":True, "postpone_expand":True})
    solver()
    self.assertTrue(solver.stats()["unified_return_status"]=="SOLVER_RET_LIMITED")
    self.assertTrue(solver.get_function('nlp_jac_g').is_a("SXFunction"))
    

  @requires_nlpsol("ipopt")
  def test_iteration_Callback(self):

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    f = (1-x)**2+100*(y-x**2)**2
    nlp={'x':ca.vertcat(x,y), 'f':f,'g':x+y}
    fcn = ca.Function('f', [x, y], [f])

    class MyCallback(ca.Callback):
      def __init__(self,nx, ng, np):
        ca.Callback.__init__(self)
        self.foo = []

        self.nx = nx
        self.ng = ng
        self.np = np
        self.construct("mycallback", {})

      def get_n_in(self): return ca.nlpsol_n_out()
      def get_n_out(self): return 1


      def get_sparsity_in(self, i):
        n = ca.nlpsol_out(i)
        if n=='f':
          return ca.Sparsity. scalar()
        elif n in ('x', 'lam_x'):
          return ca.Sparsity.dense(self.nx)
        elif n in ('g', 'lam_g'):
          return ca.Sparsity.dense(self.ng)
        else:
          return ca.Sparsity(0,0)
      def eval(self, arg):
        self.foo.append(arg)
        return [0]

    mycallback = MyCallback(2,1,0)
    opts = {}
    opts['iteration_callback'] = mycallback
    opts['ipopt.tol'] = 1e-8
    opts['ipopt.max_iter'] = 50
    solver = ca.nlpsol('solver', 'ipopt', nlp, opts)
    sol = solver(lbx=-10, ubx=10, lbg=-10, ubg=10)
    self.assertEqual(len(mycallback.foo),solver.stats()["iter_count"]+1)

    class MyCallback(ca.Callback):
      def __init__(self,nx, ng, np):
        ca.Callback.__init__(self)
        self.foo = []

        self.nx = nx
        self.ng = ng
        self.np = np
        self.construct("mycallback", {})

      def get_n_in(self): return ca.nlpsol_n_out()
      def get_n_out(self): return 1


      def get_sparsity_in(self, i):
        n = ca.nlpsol_out(i)
        if n=='f':
          return ca.Sparsity. scalar()
        elif n in ('x', 'lam_x'):
          return ca.Sparsity.dense(self.nx)
        elif n in ('g', 'lam_g'):
          return ca.Sparsity.dense(self.nx)
        else:
          return ca.Sparsity(0,0)
      def eval(self, arg):
        self.foo.append(arg)
        return [0]

    mycallback = MyCallback(2,1,0)
    opts = {}
    opts['iteration_callback'] = mycallback
    opts['ipopt.tol'] = 1e-8
    opts['ipopt.max_iter'] = 50

    try:
      solver = ca.nlpsol('solver', 'ipopt', nlp, opts)
    except Exception as e:
      self.assertTrue("Callback function input size mismatch" in str(e))
  def test_pathological(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+y**2}

    for Solver, solver_options, aux_options in solvers:
      if "snopt"==Solver: continue
      if "worhp"==Solver or "stabilizedsqp"==Solver : continue
      print("test_pathological",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["x0"]=[1,1]
      solver_in["lbx"]=[-10,-1]
      solver_in["ubx"]=[10,2]

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["f"],ca.DM([0]),digits=7)
      self.checkarray(solver_out["x"],ca.DM([1,0]),digits=7,failmessage=str(Solver))
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM([0,-0]),digits=7,failmessage=str(Solver))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_pathological2(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2+y}

    for Solver, solver_options, aux_options in solvers:
      if "snopt"==Solver: continue
      print("test_pathological2",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["x0"]=[1,1]
      solver_in["lbx"]=[-10,0]
      solver_in["ubx"]=[10,2]

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["f"],ca.DM([0]),digits=7)
      self.checkarray(solver_out["x"],ca.DM([1,0]),digits=7)
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM([0,-1]),digits=7)

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_pathological3(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    nlp={'x':ca.vertcat(*[x,y]), 'f':(1-x)**2, 'g':x+y}

    for Solver, solver_options, aux_options in solvers:
      if "worhp"==Solver: continue
      print("test_pathological3",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["x0"]=[1,1]
      solver_in["lbx"]=[-10,0]
      solver_in["ubx"]=[10,2]
      solver_in["lbg"]=[2]
      solver_in["ubg"]=[2]

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["f"],ca.DM([0]),digits=7)
      self.checkarray(solver_out["x"],ca.DM([1,1]),digits=7)
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM([0,0]),digits=7)

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_pathological4(self):
    x=ca.SX.sym("x")
    nlp={'x':x, 'f':x*x}

    for Solver, solver_options, aux_options in solvers:
      if "snopt"==Solver: continue
      if "worhp"==Solver: continue
      if "madnlp"==Solver: continue
      print("test_pathological4",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["x0"]=[0]
      solver_in["lbx"]=[0]
      solver_in["ubx"]=[0]

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["f"],ca.DM([0]),digits=7)
      self.checkarray(solver_out["x"],ca.DM([0]),digits=7)
      if "bonmin" not in str(Solver): self.checkarray(solver_out["lam_x"],ca.DM([0]),digits=7)
      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_nlp_sensitivity(self):

    x = ca.MX.sym("x")
    p = ca.MX.sym("p")

    nlp = {"x":x,"p":p,"f":(ca.sin(x)-p**2)**2,"g":x}

    for Solver, solver_options, aux_options in solvers:
      if "madnlp" in str(Solver): continue
      if "fatrop" in str(Solver): continue
      if "ipopt" in str(solver_options): continue
      if "snopt" in str(solver_options): continue
      if Solver in ["alpaqa"]: continue
      if "knitro" in str(Solver):
        solver_options = copy.deepcopy(solver_options)
        solver_options["knitro"]["algorithm"] = 4 # sqp
      print("test_nlp_sensitivity",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      print("foo",Solver,solver(lbg=0,x0=0,p=0.5))

      z = solver(p=p,x0=x,lbg=0)["x"]

      z2 = ca.asin(p**2)

      f = ca.Function('f',[x,p],[z,ca.jacobian(z,p)])
      f2 = ca.Function('f',[x,p],[z2,ca.jacobian(z2,p)])

      self.checkfunction_light(f,f2,[0,0.5],digits=6)

  @requires_conic("qrqp")
  def test_nlp_sensitivity_equality_zero_multiplier(self):
    # Equality constraint and fixed variable with zero multipliers
    x = ca.MX.sym("x",3)
    p = ca.MX.sym("p")
    nlp = {"x":x,"p":p,"f":(x[0]-p)**2,"g":x[1]-x[0]}
    solver = ca.nlpsol("solver","sqpmethod",nlp,{"qpsol":"qrqp","qpsol_options":{"print_iter":False,"print_header":False},
                                                 "print_iteration":False,"print_header":False,"print_status":False,
                                                 "sens_force_equality":True})
    r = solver(p=p,lbg=0,ubg=0,lbx=ca.vertcat(-inf,-inf,p),ubx=ca.vertcat(inf,inf,p))
    lam = ca.Function("lam",[p],[ca.vertcat(r["lam_g"],r["lam_x"])])(0)
    self.assertTrue(ca.norm_inf(lam)==0)
    z = r["x"]
    z2 = ca.vertcat(p,p,p)
    f = ca.Function("f",[p],[z,ca.jacobian(z,p)])
    f2 = ca.Function("f",[p],[z2,ca.jacobian(z2,p)])
    self.checkfunction_light(f,f2,inputs=[0],digits=8)

  @requires_conic("qrqp")
  def test_regularize_sqpmethod(self):

    # Test problem that is indefinite in direction of the constraint Jacobian
    x = ca.MX.sym("x",2)
    f = 0.5*ca.bilin(ca.DM([[1,0],[0,-2]]),x,x)

    nlp = {"x":x,"f":f,"g":x[1]}

    solver = ca.nlpsol("mysolver", "sqpmethod", nlp, {"qpsol":"qrqp","qpsol_options": {"print_problem":True}})
    with capture_stdout() as result:
      res = solver(lbg=2,ubg=2)
    stats = solver.stats()
    self.assertTrue(stats["iter_count"]==1)
    self.assertTrue("H:\n[[1, 0], \n [0, -2]]" in result[0])
    self.checkarray(res["x"],ca.DM([0,2]),digits=6)

    solver = ca.nlpsol("mysolver", "sqpmethod", nlp, {"qpsol":"qrqp","qpsol_options": {"print_problem":True},"convexify_strategy":"regularize","convexify_margin":0})
    with capture_stdout() as result:
      res = solver(lbg=2,ubg=2)
    stats_reg = solver.stats()
    self.checkarray(res["x"],ca.DM([0,2]),digits=6)
    self.assertTrue(stats_reg["iter_count"]==2)
    self.assertTrue("H:\n[[3, 0], \n [0, 0]]" in result[0])

    solver = ca.nlpsol("mysolver", "sqpmethod", nlp, {"qpsol":"qrqp","qpsol_options": {"print_problem":True},"convexify_strategy":"regularize","convexify_margin":1e-4})
    with capture_stdout() as result:
      res = solver(lbg=2,ubg=2)
    stats_reg = solver.stats()
    self.checkarray(res["x"],ca.DM([0,2]),digits=6)
    self.assertTrue(stats_reg["iter_count"]==2)
    self.assertTrue("H:\n[[3.0001, 0], \n [0, 0.0001]]" in result[0])

    x = ca.MX.sym("x",2)
    f = 0.5*ca.bilin(ca.DM([[1,0],[0,2]]),x,x)

    nlp = {"x":x,"f":f,"g":x[1]}

    solver = ca.nlpsol("mysolver", "sqpmethod", nlp, {"qpsol":"qrqp","qpsol_options": {"print_problem":True}})
    with capture_stdout() as result:
      res = solver(lbg=2,ubg=2)
    stats = solver.stats()
    self.assertTrue(stats["iter_count"]==1)
    print(result[0])
    self.assertTrue("H:\n[[1, 0], \n [0, 2]]" in result[0])
    self.checkarray(res["x"],ca.DM([0,2]),digits=6)

    solver = ca.nlpsol("mysolver", "sqpmethod", nlp, {"qpsol":"qrqp","qpsol_options": {"print_problem":True},"convexify_strategy":"regularize"})
    with capture_stdout() as result:
      res = solver(lbg=2,ubg=2)
    stats_reg = solver.stats()
    self.checkarray(res["x"],ca.DM([0,2]),digits=6)
    self.assertTrue(stats_reg["iter_count"]==1)
    self.assertTrue("H:\n[[1, 0], \n [0, 2]]" in result[0])

  def test_infeasible(self):
    x = ca.MX.sym("x")

    nlp = {"f":x**2,"x":x,"g":ca.sin(x)}

    for Solver, solver_options, aux_options in solvers:
        myoptions = dict(solver_options)
        myoptions["error_on_fail"] = True
        if Solver=="sqpmethod": continue
        solver = ca.nlpsol("solver",Solver,nlp,myoptions)
        
        if aux_options["codegen"] and args.run_slow:
          cg = self.check_codegen(solver,dict(lbg=-10,ubg=10),**aux_options["codegen"])
          F = cg["F"]
          with self.assertRaises(RuntimeError):
            F(lbg=5,ubg=10)
          
          if os.name != 'nt':
              # uno's interior-point ("ipopt") preset reports an infeasible problem
              # as an algorithmic error (line-search failure) -> SOLVER_RET_EXCEPTION,
              # whereas the SQP presets report infeasible-stationary. Both are valid
              # "solver failed on infeasible problem" outcomes (vm and codegen agree).
              self.check_codegen(solver,dict(lbg=5,ubg=10),main=True,main_return_code=[ca.SOLVER_RET_UNKNOWN, ca.SOLVER_RET_INFEASIBLE, ca.SOLVER_RET_EXCEPTION],**aux_options["codegen"])

  def test_indefinite(self):

    # Test problem that is indefinite in direction of the constraint Jacobian
    x = ca.MX.sym("x",2)
    f = 0.5*ca.bilin(ca.DM([[1,0],[0,-2]]),x,x)

    nlp = {"x":x,"f":f,"g":x[1]}

    for Solver, solver_options, aux_options in solvers:
      solver_in = {"lbg": 2, "ubg": 2}
      print("test_indefinite",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      out = solver(**solver_in)
      self.checkarray(out["x"],ca.DM([0,2]),digits=6)
      if "bonmin" not in str(Solver): self.checkarray(out["lam_g"],ca.DM([4]),digits=6)

      if aux_options["codegen"]:
        solver.generate('f.c',{"main":True})
        solver.generate_in("in.dat",solver.convert_in(solver_in))
        print(solver_in)
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  @requires_nlpsol("sqpmethod")
  def test_gauss_newton_sqpmethod(self):
    x = ca.SX.sym("x",3)

    F = ca.sin(x) - ca.vertcat(1,2,3)*ca.vertcat(x[2],0,0)
    J = ca.jacobian(F,x)
    f = 0.5*ca.dot(F,F)
    p = ca.SX.sym("x",0,1)
    lam_f = ca.SX.sym("x")
    lam_g = ca.SX.sym("x",0,1)
    GN = ca.Function('GN',[x,p,lam_f,lam_g],[lam_f*ca.triu(J.T @ J)])
    options = {"hess_lag": GN}
    nlp = {"x":x,"f":f}
    with self.assertInException("Hessian must be symmetric"):
      solver = ca.nlpsol("solver","sqpmethod",nlp,options)

    # A 2-norrm problem ...
    F = ca.sin(x-ca.vertcat(0.22,0.72,0.2)) - ca.vertcat(0.1,0.5,0.99)
    J = ca.jacobian(F,x)
    f = 0.5*ca.dot(F,F)
    H = ca.Function("H",[x],[ca.hessian(f,x)[0]])
    H = H(0)
    # with an indefinite Hessian at x0
    self.assertTrue(np.any(np.linalg.eigh(H)[0]<0))

    # Solve with Gauss-Newton -> 6 iterations
    GN = ca.Function('GN',[x,p,lam_f,lam_g],[lam_f*(J.T @ J)])
    options = {"convexify_strategy":"regularize","qpsol":"qrqp","hess_lag": GN}
    nlp = {"x":x,"f":f}
    solver = ca.nlpsol("solver","sqpmethod",nlp,options)
    res = solver()
    stats_reg = solver.stats()
    self.assertTrue(stats_reg["iter_count"]==6)

    # Solve with exact Hessian + regularization -> 9 iterations
    options = {"convexify_strategy":"regularize","qpsol":"qrqp"}
    nlp = {"x":x,"f":f}
    solver = ca.nlpsol("solver","sqpmethod",nlp,options)
    res = solver()
    stats_reg = solver.stats()
    self.assertTrue(stats_reg["iter_count"]==9)

  @requires_nlpsol("ipopt")
  def test_gauss_newton_ipopt(self):
    x = ca.SX.sym("x",3)

    F = ca.sin(x) - ca.vertcat(1,2,3)*ca.vertcat(x[2],0,0)
    J = ca.jacobian(F,x)
    f = 0.5*ca.dot(F,F)
    p = ca.SX.sym("x",0,1)
    lam_f = ca.SX.sym("x")
    lam_g = ca.SX.sym("x",0,1)
    GN = ca.Function('GN',[x,p,lam_f,lam_g],[lam_f*(J.T @ J)])
    options = {"hess_lag": GN}
    nlp = {"x":x,"f":f}
    with self.assertInException("Hessian must be upper triangular"):
      solver = ca.nlpsol("solver","ipopt",nlp,options)

    # A 2-norrm problem ...
    F = ca.sin(x-ca.vertcat(0.22,0.72,0.2)) - ca.vertcat(0.1,0.5,0.99)
    J = ca.jacobian(F,x)
    f = 0.5*ca.dot(F,F)
    H = ca.Function("H",[x],[ca.hessian(f,x)[0]])
    H = H(0)
    # with an indefinite Hessian at x0
    self.assertTrue(np.any(np.linalg.eigh(H)[0]<0))

    # Solve with Gauss-Newton -> 6 iterations
    GN = ca.Function('GN',[x,p,lam_f,lam_g],[lam_f*ca.triu(J.T @ J)])
    options = {"hess_lag": GN}
    nlp = {"x":x,"f":f}
    solver = ca.nlpsol("solver","ipopt",nlp,options)
    res = solver()
    stats_reg = solver.stats()
    self.assertTrue(stats_reg["iter_count"]==6)

    # Solve with exact Hessian + regularization -> 9 iterations
    nlp = {"x":x,"f":f}
    solver = ca.nlpsol("solver","ipopt",nlp)
    res = solver()
    stats_reg = solver.stats()
    self.assertTrue(stats_reg["iter_count"]==9)

  def test_cvx_sqpmethod(self):

    eps = 1e-2

    H = ca.diagcat(ca.DM([[2,3],[3,0]]),ca.DM([[7,1,0],[1,0,6],[0,6,3]]))
    p = [0,3,2,1,4]
    Hp = H[p,p]

    eig = np.linalg.eig

    def reflect(A,eps):
      [d,V] = np.linalg.eigh(A)  
      d = abs(d)
      D = ca.diag(d)
      return np.dot(V,np.dot(D,V.T))

    def clip(A,eps):
      [d,V] = np.linalg.eigh(A)
      d[d<eps] = eps
      D = ca.diag(d)  # pyright: ignore[reportCallIssue,reportArgumentType]
      return np.dot(V,np.dot(D,V.T))


    for H, Hcvx, opts, includes_init, excludes_init in [
      (ca.sparsify(ca.DM([[0, 0],[0, 2]])), ca.DM([[eps, 0],[0, 2+eps]]), {"convexify_strategy": "regularize","convexify_margin":eps},[],[]),
      (ca.diagcat(ca.DM([[2, 0,0],[0, -1,0],[0,0,8]]),ca.DM([[5, 3],[3, 6]])), ca.diagcat(ca.DM([[2, 0,0],[0, 1,0],[0,0,8]]),ca.DM([[5, 3],[3, 6]])), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},["Identified 2 blocks with maximum size 3"],[]),
      (ca.diagcat(ca.DM([[2, 0,0],[0, -1,0],[0,0,8]]),ca.DM([[5, 3],[3, 6]])), ca.diagcat(ca.DM([[2, 0,0],[0, eps,0],[0,0,8]]),ca.DM([[5, 3],[3, 6]])), {"convexify_strategy": "eigen-clip","convexify_margin":eps},[],[]),
      (ca.DM([[2, 0,0],[0, eps/2,0],[0,0,8]]), ca.DM([[2, 0,0],[0, eps,0],[0,0,8]]), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},[],[]),
      (ca.diagcat(ca.DM([[2, 0,0],[0, -1,0],[0,0,8]]),ca.DM([[5, 8],[8, 6]])), ca.diagcat(ca.DM([[2, 0,0],[0, 1,0],[0,0,8]]),reflect(ca.DM([[5, 8],[8, 6]]),eps)), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},[],[]),
      (ca.diagcat(ca.DM([[2, 0,0],[0, -1,0],[0,0,8]]),ca.DM([[5, 8],[8, 6]])), ca.diagcat(ca.DM([[2, 0,0],[0, eps,0],[0,0,8]]),clip(ca.DM([[5, 8],[8, 6]]),eps)), {"convexify_strategy": "eigen-clip","convexify_margin":eps},[],[]),
      (ca.DM([[2, 0,0],[0, eps/2,0],[0,0,8]]), ca.DM([[2, 0,0],[0, eps,0],[0,0,8]]), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},[],[]),
      (ca.diagcat(ca.sparsify(ca.DM([[2, 0,0],[0, -1,0],[0,0,8]])),ca.DM([[5, 3],[3, 6]])), ca.diagcat(ca.DM([[2, 0,0],[0, 1,0],[0,0,8]]),ca.DM([[5, 3],[3, 6]])), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},["Identified 4 blocks with maximum size 2"],[]),
      (ca.diagcat(ca.sparsify(ca.DM([[2, 0,0],[0, -1,0],[0,0,8]])),ca.DM([[5, 3],[3, 5]])), ca.diagcat(ca.DM([[2, 0,0],[0, 1,0],[0,0,8]]),ca.DM([[5, 3],[3, 5]])), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},["Identified 4 blocks with maximum size 2"],[]),
      (Hp, reflect(Hp,eps), {"convexify_strategy": "eigen-reflect","convexify_margin":eps},[],[]),
      (Hp, clip(Hp,eps), {"convexify_strategy": "eigen-clip","convexify_margin":eps},[],[]),
      ]:

      n = H.shape[0]
      x = ca.MX.sym("H",n)
      nlp = {"x": x, "f": 0.5*ca.bilin(H,x,x)}
      options = {"max_iter":1,"qpsol":"qrqp","verbose":True}
      options.update(opts)
      with self.assertOutput(includes_init,excludes_init): 
        solver = ca.nlpsol("solver","sqpmethod",nlp,options)

      x0 = ca.DM.ones(n,1)

      res = solver(x0=x0)

      self.checkarray(x0-np.linalg.solve(np.array(Hcvx),np.array(H @ x0)),res["x"])

      self.check_serialize(solver,{"x0":x0})

      self.check_codegen(solver,{"x0":x0},std="c99",digits=codegen_check_digits)


  def test_simple_bounds_detect(self):

    x = ca.SX.sym("x",5)
    p = ca.SX.sym("p",1)


    g = [
      (1.1,  x[0]*x[1], 2),
      (-inf,  x[4], 2), # 4 H
      (-10,  x[0], 10),
      (-5,  x[0], 2), # 0 H
      (-4,  x[0], 4), # 0 L
      (1.1,  x[4]*x[1], 2),
      (0,  x[4], inf), # 4 L
      (7,  x[2], 7), # 2 LH
      (-4,  x[2], 40),
      (9,  x[1], 9), # 1 LH
      (-4,  x[0], 4), # 0 L
      (-4,  x[1], 9)] # 1 H

    [lbg,g,ubg]= zip(*g)

    lbg = ca.vcat(lbg)
    ubg = ca.vcat(ubg)
    g = ca.vcat(g)

    [gi,lbx,ubx,lam_f,lam_b]=ca.detect_simple_bounds(x,p,g,lbg,ubg)

    self.checkarray(ca.DM(lbx).T,[-4,9,7,-inf,0])
    self.checkarray(ca.DM(ubx).T,[2,9,7,inf,2])

    def round_trip_f(arg):
      return lam_b(*(lam_f(arg,0)+(0,)))

    def round_trip_b(arg):
      return lam_f(lam_b(*(arg+(0,))),0)


    G = np.array([[2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 1]])

    for i in range(12):
      a = ca.DM.zeros(12,1)
      a[i] = 2
      b = round_trip_f(a)
      c = round_trip_f(round_trip_f(a))
      self.checkarray(b,G[i,:])
      self.checkarray(b,c)

    G = np.array([[-2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0,-1, 0, 0, 0, 0, 0,-1, 0],
                  [0, 0, 0, 0, 0,-2, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, -2, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0,-2, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0,-2, 0, 0],
                  [0, 0, 0, 0,-1, 0, 0, 0, 0, 0,-1, 0],
                  [0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]])


    for i in range(12):
      a = ca.DM.zeros(12,1)
      a[i] = -2
      b = round_trip_f(a)
      c = round_trip_f(round_trip_f(a))
      self.checkarray(b,G[i,:])
      self.checkarray(b,c)

    G = np.array([[-2, 0, 0, 0, 0],
                  [0, -2, 0, 0, 0],
                  [0, 0, -2, 0, 0],
                  [0, 0, 0, 0, 0],
                  [0, 0, 0, 0, -2]])


    for i in range(5):
      a = ca.DM.zeros(5,1)
      a[i] = -2
      b = round_trip_b(([3,7],a))
      c = round_trip_b(round_trip_b(([3,7],a)))
      self.checkarray(b[0].T,[3,7])
      self.checkarray(b[1],G[i,:])
      self.checkarray(b[1],c[1])

    G = np.array([[2, 0, 0, 0, 0],
                  [0, 2, 0, 0, 0],
                  [0, 0, 2, 0, 0],
                  [0, 0, 0, 0, 0],
                  [0, 0, 0, 0, 2]])


    for i in range(5):
      a = ca.DM.zeros(5,1)
      a[i] = 2
      b = round_trip_b(([3,7],a))
      c = round_trip_b(round_trip_b(([3,7],a)))
      self.checkarray(b[0].T,[3,7])
      self.checkarray(b[1],G[i,:])
      self.checkarray(b[1],c[1])
      
  @memory_heavy()
  @requires_nlpsol("ipopt")
  def test_simple_bounds_detect_solvers(self):
  
    for Solver, solver_options, aux_options in solvers:
        print(Solver,solver_options)
        #if Solver=="bonmin": continue
        if Solver=="sleqp": continue
        if Solver=="madnlp": continue

      
        x = ca.MX.sym("x",5)
        
        # different a, b


        g = [
          (1.1,  x[0]*x[1], 2),
          (-11,  x[4], 2), # 4 H
          (-10,  x[0], 10),
          (-5,  x[0], 2), # 0 H
          (-4,  x[0], 4), # 0 L
          (1.1,  x[4]*x[1], 2),
          (0,  x[4], inf), # 4 L
          (3,  x[2], 3), # 2 LH
          (-4,  x[2], 40),
          (2,  x[1], 2), # 1 LH
          (-4,  x[0], 4), # 0 L
          (-4,  x[1], 9)] # 1 H

        [lbg,g,ubg]= zip(*g)

        lbg = ca.vcat(lbg)
        ubg = ca.vcat(ubg)
        g = ca.vcat(g)
        
        I = ca.densify(ca.DM.eye(5))

        for lbx,ubx in [(-ca.DM.inf(5),ca.DM.inf(5))]:#,(-3*DM.ones(5),3*DM.ones(5)),(-4*DM.ones(5),4*DM.ones(5))]:
        
            for i in range(3):#range(5):
                for sign in [-1,1]:
                    x_target = I[:,i]*sign*20
                    
                    nlp = {"x":x,"g":g,"f":ca.sumsqr(x-x_target)}
                    
                    solver_ref_ipopt = ca.nlpsol("mysolver", "ipopt", nlp)
                    
                    solver_ref = ca.nlpsol("mysolver", Solver, nlp, solver_options)
                    
                    
                    
                    my_solver_options = dict(solver_options)
                    my_solver_options["detect_simple_bounds"] = True
                    
                    solver = ca.nlpsol("mysolver", Solver, nlp, my_solver_options)
                    solver_in = dict(lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)
                    
                    sol_ref_ipopt = solver_ref_ipopt(**solver_in)
                    
                    solver_in["x0"] = sol_ref_ipopt["x"]*1.2
                    
                    digits = 6
                    if "daqp" in str(solver_options):
                        #digits = 4
                        continue
                    if "worhp" in str(solver_options):
                        digits = 4
                        
                    solver_ref(**solver_in)
                    
                    print("stats",solver_ref.stats())

                    if Solver=="bonmin":
                        solver_ref_out = solver_ref(**solver_in)
                        solver_out = solver(**solver_in)
                        for output in ["x","f"]:
                            self.checkarray(solver_out[output],solver_ref_out[output],digits=digits,failmessage=str(Solver)+str(solver_options))
                    else:
                        self.checkfunction_light(solver, solver_ref, inputs=solver_in,digits=digits,failmessage=str(Solver)+str(solver_options))
                    
                    if aux_options["codegen"]:
                        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  @memory_heavy()
  @requires_nlpsol("ipopt")
  def test_simple_bounds_sign_issue(self):
  
    for X in [ca.SX,ca.MX]:
        x = X.sym("x")
        
        for f in [x,-x]:
        
            
            for lbg,g,ubg in [
                (-2,x,3),
                (2,x,2),
                (-2,0.3*x,3),
                (2,0.7*x,2),
                (-2,-x,3),
                (-2,-0.7*x,3),
                (-2,0.3*x,3),
                ]:
                
              solver_ref = ca.nlpsol("solver","ipopt",{"x":x,"f":f,"g":g})
              solver = ca.nlpsol("solver","ipopt",{"x":x,"f":f,"g":g},{"detect_simple_bounds":True})
              
              self.checkfunction_light(solver,solver_ref,inputs=solver.convert_in(dict(lbg=lbg,ubg=ubg)))

  @requires_conic("ipqp")
  def test_simple_bounds_multipliers(self):
    opts = {"print_iter":False,"print_header":False}
    lbg = ca.DM([-1,-4,-inf,-10])
    ubg = ca.DM([2,3,1,10])
    for X in [ca.SX,ca.MX]:
      x = X.sym("x",2)
      p = X.sym("p")
      for c in [1,-0.5,p,-0.5*p]:
        g = ca.vertcat(c*x[0]+1,-2*x[0],0.5*x[1]-1,x[0]+x[1])
        [gi,lbx,ubx,lam_f,lam_b] = ca.detect_simple_bounds(x,p,g,X(lbg),X(ubg))
        self.assertEqual(gi,[3])
        [lbx,ubx] = ca.Function("bounds",[p],[lbx,ubx])(1)
        for t in [[-10,10],[10,-10],[10,10],[-10,-10]]:
          f = ca.sumsqr(x-ca.DM(t))
          solver_ref = ca.qpsol("solver","ipqp",{"x":x,"p":p,"f":f,"g":g},opts)
          solver = ca.qpsol("solver","ipqp",{"x":x,"p":p,"f":f,"g":g[gi]},opts)
          res_ref = solver_ref(p=1,lbg=lbg,ubg=ubg)
          res = solver(p=1,lbx=lbx,ubx=ubx,lbg=lbg[gi],ubg=ubg[gi])
          self.checkarray(res["x"],res_ref["x"],digits=8)
          [lam_sg,lam_x] = lam_f(res_ref["lam_g"],1)
          self.checkarray(lam_sg,res["lam_g"],digits=8)
          self.checkarray(lam_x,res["lam_x"],digits=8)
          self.checkarray(lam_b(res["lam_g"],res["lam_x"],1),res_ref["lam_g"],digits=8)

  @requires_nlpsol("ipopt")
  def test_simple_bounds_jump(self):
    for X in [ca.SX,ca.MX]:
      x = X.sym("x",2)
      g = ca.vertcat(ca.floor(x[0]),2*x[1])
      [gi,lbx,ubx,lam_f,lam_b] = ca.detect_simple_bounds(x,X.sym("p",0),g,ca.DM([-inf,-1]),ca.DM([1.5,4]))
      self.assertEqual(gi,[0])

      x = X.sym("x")
      nlp = {"x":x,"f":(x-0.5)**2,"g":ca.floor(x)}
      solver_ref = ca.nlpsol("solver","ipopt",nlp)
      solver = ca.nlpsol("solver","ipopt",nlp,{"detect_simple_bounds":True})
      self.checkfunction_light(solver,solver_ref,inputs=solver.convert_in(dict(lbg=-inf,ubg=-1.5)))

  def test_simple_bounds_detect_infinite(self):
    # An infinite bound must not make the other bound nan, or drop it (#4547)
    for X in [ca.SX, ca.MX]:
      x = X.sym("x",2)
      p = X.sym("p")
      for a, cases in [(1, [(1, [-inf,0], [0.5,inf])]),
                       (p, [(2, [-inf,0], [0.25,inf]), (-1, [-0.5,-inf], [inf,0])])]:
        g = ca.vertcat(a*x[0]-0.5, a*x[1])
        [gi,lbx,ubx,lam_f,lam_b] = ca.detect_simple_bounds(x,p,g,X(ca.DM([-inf,0])),X(ca.DM([0,inf])))
        self.assertEqual(gi,[])
        F = ca.Function("F",[p],[lbx,ubx])
        for p0, lbx_ref, ubx_ref in cases:
          [lbx0,ubx0] = F(p0)
          self.checkarray(lbx0,ca.DM(lbx_ref))
          self.checkarray(ubx0,ca.DM(ubx_ref))
          self.assertFalse(np.any(np.isnan(lam_f(ca.DM([1,-1]),p0)[1])))
          self.assertFalse(np.any(np.isnan(lam_b(ca.DM.zeros(0,1),ca.DM([1,-1]),p0))))

    # The report: Opti does not fold the coefficient of x to a constant
    opti = ca.Opti()
    x = opti.variable()
    y = opti.variable()
    opti.subject_to(opti.bounded(0, x*y-1, inf))
    opti.subject_to(opti.bounded(0, x+y**2, inf))
    opti.subject_to(opti.bounded(-inf, x-0.5, 0))
    [gi,lbx,ubx,lam_f,lam_b] = ca.detect_simple_bounds(opti.x,opti.p,opti.g,opti.lbg,opti.ubg)
    self.assertEqual(gi,[0,1])
    self.checkarray(ca.evalf(lbx),ca.DM([-inf,-inf]))
    self.checkarray(ca.evalf(ubx),ca.DM([0.5,inf]))

  @requires_nlpsol("bonmin")
  def test_bonmin_jump_constraint_not_linear(self):
    x = ca.SX.sym("x")
    y = ca.SX.sym("y")
    nlp = {"x":ca.vertcat(x,y),"f":(x-3)**2+(y-2.6)**2,"g":ca.vertcat(ca.floor(x)+y,x-y)}
    solver = ca.nlpsol("solver","bonmin",nlp,{"discrete":[False,True],"pass_nonlinear_constraints":True,
                                              "bonmin.algorithm":"B-OA"})
    res = solver(x0=0,lbx=-10,ubx=10,lbg=-inf,ubg=ca.vertcat(4,0.5))
    self.assertTrue(solver.stats()["success"])
    self.checkarray(res["x"],ca.DM([2.5,2]),digits=6)

  @memory_heavy()
  @requires_nlpsol("ipopt")
  def test_simple_bounds_equality(self):
  
    x = ca.MX.sym("x")
    y = ca.MX.sym("y")
    z = ca.vertcat(x,y)
    f = x
    
    g = ca.vertcat(x**2+y**2,x,x*y)
    lbg = ca.vertcat(1,-2,-5)
    ubg = ca.vertcat(1,2,5)
    
    x0 = ca.vertcat(0.2,0.6)
    
    
    solver_ref = ca.nlpsol("solver","ipopt",{"x":z,"f":f,"g":g},{"equality": [True,False,False]})
    solver = ca.nlpsol("solver","ipopt",{"x":z,"f":f,"g":g},{"detect_simple_bounds":True, "equality":[True,False,False]})
    
    self.checkfunction_light(solver,solver_ref,inputs=solver.convert_in(dict(x0=x0,lbg=lbg,ubg=ubg)))
  
  @requires_nlpsol("ipopt")
  def test_issue_3407(self):
    opti = ca.Opti()
    x = opti.variable()

    opti.minimize(x**2)

    f = ca.Function('f',[x],[3*x,x.attachAssert(x>1)**2],{"never_inline":True})

    y,z = f(x)

    opti.subject_to(y<=10)
    opti.subject_to(z==3)

    opti.set_initial(x, 3)

    opti.solver("ipopt",{"detect_simple_bounds":True})

    sol = opti.solve()

  @requires_nlpsol("ipopt")
  def test_issue_4235(self):
    opti = ca.Opti()
    x = opti.variable()

    opti.minimize(x**2)

    f = ca.Function('f',[x],[3*x,x.attachAssert(x>1000)**2])

    y,z = f(2*x)

    opti.subject_to(y<=10)
    opti.subject_to(z==3)

    opti.set_initial(x, 3)

    opti.solver("ipopt",{"detect_simple_bounds":True})

    with self.assertRaises(Exception):
        sol = opti.solve()

    opti = ca.Opti()
    x = opti.variable()

    opti.minimize(x**2)

    f = ca.Function('f',[x],[3*x,x.attachAssert(x>1000)**2])

    y,z = f(2*x)

    opti.subject_to(y<=10)
    opti.subject_to(z==3)

    opti.set_initial(x, 3)

    # Expand will have the side effect of removing the assertion
    opti.solver("ipopt",{"expand":True,"detect_simple_bounds":True})

    sol = opti.solve()
        
  @memory_heavy()
  @requires_nlpsol("ipopt")
  def test_simple_bounds_detect2(self):
    x = ca.MX.sym("x",5)
    p = ca.MX.sym("p",5)
    
    # different a, b


    for g in [[
      (1.1,  x[0]*x[1], 2),
      (-11,  x[4], 2), # 4 H
      (-10,  x[0], 10),
      (-5,  x[0], 2), # 0 H
      (-4,  x[0], 4), # 0 L
      (1.1,  x[4]*x[1], 2),
      (0,  x[4], inf), # 4 L
      (3,  x[2], 3), # 2 LH
      (-4,  x[2], 40),
      (2,  x[1], 2), # 1 LH
      (-4,  x[0], 4), # 0 L
      (-4,  x[1], 9)], # 1 H
      [
      (1.1,  x[0]*x[1], 2),
      (-10,  x[4]+1, 3), # 4 H
      (-10,  x[0], 10),
      (-4,  -2*x[0], 10), # 0 H
      (-2,  0.5*x[0], 2), # 0 L
      (1.1,  x[4]*x[1], 2),
      (-inf,  -3*x[4], 0), # 4 L
      (-6,  -2*x[2], -6), # 2 LH
      (-4,  x[2], 40),
      (2,  x[1], 2), # 1 LH
      (-4,  x[0], 4), # 0 L
      (-9,  -x[1], 4)]]: # 1 H

      [lbg,g,ubg]= zip(*g)

      lbg = ca.vcat(lbg)
      ubg = ca.vcat(ubg)
      g = ca.vcat(g)
    
      def merge(a,b):
          a = dict(a)
          a.update(b)
          return a
        

      nlp = {"x":x,"p":p,"g":g,"f":ca.sumsqr(x-p)}
    
      print_level = 0
    
      with self.assertOutput(["Total number of inequality constraints...............:        2"],[]):
          ca.nlpsol("solver","ipopt",nlp,{"detect_simple_bounds": True})(x0=0,lbg=lbg,ubg=ubg)
      with self.assertOutput(["Total number of inequality constraints...............:       10"],[]):
          ca.nlpsol("solver","ipopt",nlp,{"detect_simple_bounds": False})(x0=0,lbg=lbg,ubg=ubg)
    
    
      options = {"detect_simple_bounds": True,"ipopt.print_level":print_level,"print_time":False,"ipopt.tol":1e-12,"ipopt.fixed_variable_treatment":"relax_bounds","ipopt.bound_relax_factor":1e-12}
      solver = ca.nlpsol("solver","ipopt",nlp,options)
      options_nominal = {"detect_simple_bounds": False,"ipopt.print_level":print_level,"print_time":False,"ipopt.tol":1e-12,"ipopt.bound_relax_factor":1e-12}
      solver_nominal = ca.nlpsol("solver","ipopt",nlp,options_nominal)
      w_options = {"ipopt.warm_start_init_point":'yes',
                  'ipopt.warm_start_bound_push':1e-16,
                  "ipopt.bound_push":1e-16,
                  "ipopt.warm_start_mult_bound_push": 1e-16,
                  "ipopt.tol":1e-7}
      wsolver = ca.nlpsol("solver","ipopt",nlp,merge(options,w_options))
      wsolver_nominal = ca.nlpsol("solver","ipopt",nlp,merge(options_nominal,w_options))
    
      I = ca.densify(ca.DM.eye(5))
    
      for lbx,ubx in [(-ca.DM.inf(5),ca.DM.inf(5)),(-3*ca.DM.ones(5),3*ca.DM.ones(5)),(-4*ca.DM.ones(5),4*ca.DM.ones(5))]:
    
          for i in range(5):
              for sign in [-1,1]:
                  x_target = I[:,i]*sign*20
                
                  out = solver(p=x_target,lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)
                  out_nominal = solver_nominal(p=x_target,lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)

                  if float(lbx[0])==-np.inf:
                      self.checkarray(out["lam_x"],ca.DM([0]*5))

                  # Are the solutions equivalent
                  self.checkarray(out["x"],out_nominal["x"],digits=8)
                  self.checkarray(out["g"],out_nominal["g"],digits=8)
                
                  # Can the compact output serve as zero-shot soluton of compact?
                  wsolver(x0=out["x"],lam_x0=out["lam_x"],lam_g0=out["lam_g"],p=x_target,lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)
                  self.assertEqual(wsolver.stats()['iter_count'],0)
                
                  # Can the compact output serve as zero-shot soluton of nominal?
                  wsolver_nominal(x0=out["x"],lam_x0=out["lam_x"],lam_g0=out["lam_g"],p=x_target,lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)
                  self.assertEqual(wsolver_nominal.stats()['iter_count'],0)
                
                  # Can the nominal output serve as zero-shot solution of compact?
                  wsolver(x0=out_nominal["x"],lam_x0=out_nominal["lam_x"],lam_g0=out_nominal["lam_g"],p=x_target,lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)
                  self.assertEqual(wsolver.stats()['iter_count'],0)
 
  def test_derivative(self):
    x = ca.MX.sym("x",3)
    p = ca.MX.sym("p",3)
    nlp = {"x":x,"p":p,"f":ca.sumsqr(ca.sin(x)-p),"g":x}
    solver = ca.nlpsol("solver","sqpmethod",nlp,{"qpsol":"qrqp"})
    res = solver(p=p,x0=0,lbg=-inf,ubg=inf)
    f = ca.Function('f',[p],[res["x"]])
    f_ref = ca.Function('f_ref',[p],[ca.arcsin(p)])
    self.checkfunction(f,f_ref,inputs=[ca.vertcat(0.1,0.2,0.3)])
    
    x = ca.MX.sym("x",3)
    p = ca.MX.sym("p",3)
    nlp = {"x":x,"p":p,"f":ca.sumsqr(ca.sin(x)-p)}
    solver = ca.nlpsol("solver","sqpmethod",nlp,{"qpsol":"qrqp"})
    res = solver(p=p,x0=0)
    f = ca.Function('f',[p],[res["x"]])
    f_ref = ca.Function('f_ref',[p],[ca.arcsin(p)])
    self.checkfunction(f,f_ref,inputs=[ca.vertcat(0.1,0.2,0.3)])

  @requires_conic("qrqp")
  def test_sqpmethod_elastic_soc(self):
    import importlib
    for name, ela, so in [("hs015", True, True), ("hs017", True, False), ("hs061", True, True),
                          ("hs071", False, True), ("hs009", True, True)]:
      x_opt, f_opt, x, f, g, lbg, ubg, lbx, ubx, x0 = getattr(importlib.import_module("hock_schittkowski."+name), name)()
      opts = {"init_feasible": True, "elastic_mode": ela, "qpsol": "qrqp", "second_order_corrections": so,
              "convexify_strategy": "regularize", "max_iter": 200, "gamma_max": 1e41,
              "qpsol_options": {"error_on_fail": False, "print_iter": False, "print_header": False}, "print_time": False}
      solver = ca.nlpsol("solver", "sqpmethod", {"x": x, "f": f, "g": g}, opts)
      arg = dict(x0=x0, lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg)
      with capture_stdout() as out:
        sol = solver(**arg)
      self.assertEqual("Elastic mode QP" in out[0], name in ["hs015", "hs017", "hs061"])
      self.assertEqual(" - SOC" in out[0], so)
      self.assertEqual(solver.stats()["return_status"], "Solve_Succeeded")
      self.checkarray(sol["f"], f_opt, digits=5)
      self.check_codegen(solver, arg, std="c99",
                         extra_options=["-Wno-maybe-uninitialized"] if os.name != 'nt' else [], digits=8)

  def test_hock_schittkowski(self):
    return
    import importlib
    file_names = []
    for i in range(1, 120):
        if i < 10:
            file_names.append("hs00" + str(i))
        elif i < 100:
            file_names.append("hs0" + str(i))
        else:
            file_names.append("hs" + str(i))




    solvers = []
    if ca.has_conic("qpoases"): solvers.append("qpoases")
    if ca.has_conic("qrqp"): solvers.append("qrqp")
    elastic_modes = [False, True]
    so_modes = [False, True]
    convex = "regularize"
    max_iter = 200
    
    import pandas as pd
    
    results = pd.DataFrame(columns=["problem","solver","elastic_mode","so_mode","outcome"])
    
    reference = pd.read_csv('hock_schittkowski/results.csv')
    


    for solver in solvers:
        for elastic_mode in elastic_modes:
            for so_mode in so_modes:
                outcomes_encountered = {"codegen": False}
                for file_name in file_names:
                    mode = (solver,elastic_mode,so_mode)
                    
                    if file_name == 'hs087':
                        continue
                    if file_name == 'hs082' or file_name == 'hs094' or file_name == 'hs115'\
                            or file_name == 'hs087':
                        continue

                    prob = importlib.import_module("hock_schittkowski."+file_name)
                    hock_schittkowsky_func = getattr(prob, file_name)
                    (x_opt,
                        f_opt, x, f, g, lbg, ubg, lbx, ubx, x0) = hock_schittkowsky_func()
                    # SOLVE NLP WITH CASADI-SQP
                    nlp = {'x': x, 'f': f, 'g': g}
                    e_o_f = False
                    with capture_stdout():
                        sqp_solver = ca.nlpsol('sqp_solver', 'sqpmethod', nlp, {"init_feasible":True, "elastic_mode": elastic_mode, 'qpsol': solver, "second_order_corrections": so_mode, 'convexify_strategy': convex, 'max_iter': max_iter, 'gamma_max': 10e40, 'qpsol_options.error_on_fail': e_o_f})
                    try:
                        with capture_stdout():
                            sol_sqp = sqp_solver(x0=x0, lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg)
                            
                        outcome = sqp_solver.stats()["return_status"]

                    except Exception as ex:
                        outcome = "exception"
                    if outcome !="exception":
                        if outcome not in outcomes_encountered:
                            if outcome not in ["Search_Direction_Becomes_Too_Small","Non_Regular_Sensitivities"]: # Bugs
                                print("outcome:", outcome)
                                outcomes_encountered.add(outcome)
                                with capture_stdout():
                                    if solver=="qrqp": self.check_codegen(sqp_solver,dict(x0=x0, lbx=lbx, ubx=ubx, lbg=lbg, ubg=ubg),std="c99",extra_options=["-Wno-maybe-uninitialized"])
                                
                    results = results.append({"problem":file_name,"solver":solver,"elastic_mode":elastic_mode,"so_mode": so_mode,"outcome": outcome},ignore_index=True)
                    
                    reference_outcome = list(reference[(reference['problem']==file_name) & (reference['solver']==solver) & (reference['elastic_mode']==elastic_mode) & (reference['so_mode']==so_mode)]["outcome"])[0]
                    self.assertEqual(outcome,reference_outcome)


    #results.to_csv('hock_schittkowski/results.csv',index=False)

  def test_exception_in_oraclefunction(self):
    x=ca.MX.sym("x")
    x_fail = x.attachAssert(x!=x,"Cuckoo")
    nlp={'x':x, 'f':(x-1)**2, 'g':x_fail}
        
    for Solver, solver_options, aux_options in solvers:
      if "madnlp" in Solver: continue
      
      print("test_exception_in_oraclefunction",Solver,solver_options)
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      solver_in = {}

      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10]
      solver_in["ubg"]=[10]
      with self.assertInAnyOutput("Cuckoo"):
        solver_out = solver(**solver_in)

  @requires_nlpsol("ipopt")
  def test_ipopt_eval_exceptions(self):
    self.message("ipopt with throwing oracle functions")
    x = ca.MX.sym("x", 2)
    p = ca.MX.sym("p", 0)
    lam_f = ca.MX.sym("lam_f")
    lam_g = ca.MX.sym("lam_g")
    x_fail = x.attachAssert(x[0]!=x[0], "Cuckoo")
    f = ca.sum1((x-1)**4)
    g = ca.sumsqr(x)
    nlp = {"x": x, "f": f, "g": g}
    fail = lambda e: ca.substitute(e, x, x_fail)
    custom = {"grad_f": ca.Function("grad_f", [x, p], [f, fail(ca.gradient(f, x))]),
              "jac_g": ca.Function("jac_g", [x, p], [g, fail(ca.jacobian(g, x))]),
              "hess_lag": ca.Function("hess_lag", [x, p, lam_f, lam_g], [fail(ca.triu(ca.hessian(lam_f*f, x)[0]))])}
    for opts in [{k: v} for k, v in custom.items()] + [{"nlp": None}]:
      if "nlp" in opts:
        opts = {}
        problem = dict(nlp, f=fail(f))
      else:
        problem = nlp
      solver = ca.nlpsol("solver", "ipopt", problem, dict(opts, print_time=False, **{"ipopt.print_level": 0, "ipopt.sb": "yes"}))
      with self.assertInAnyOutput("Cuckoo"):
        solver(lbg=-10, ubg=10)
      self.assertFalse(solver.stats()["success"])

  def test_unsolved_stats(self):
    x=ca.MX.sym("x")
    x_fail = x.attachAssert(x!=x,"Cuckoo")
    nlp={'x':x, 'f':(x-1)**2, 'g':x_fail}
        
    for Solver, solver_options, aux_options in solvers:
      solver = ca.nlpsol("mysolver", Solver, nlp, solver_options)
      with self.assertInException("No stats available"):
        solver.stats()

      
  @requires_nlpsol("ipopt")
  @memory_heavy()
  def test_ipopt_detect_simple_bounds(self):
    x=ca.MX.sym("x")
    y=ca.MX.sym("y")
    z=ca.MX.sym("z")
    w=ca.MX.sym("w")
    
    def testcases():
    
        for d_scale in [1.0,1e5]:
            for c_scale in [1.0,1e5]:
    
                g = [x,(x+y)*d_scale,x**2+z**2,z,(z+y+w)*c_scale,z**2+y**2+w]
                lbg = [-5.0,-2*d_scale,-3.0,1.0,2*c_scale,3.0]
                ubg = [3.0,2*d_scale,3.0,1.0,2*c_scale,3.0]
                
                g = ca.vcat(g)
                lbg = ca.vcat(lbg)
                ubg = ca.vcat(ubg)
                
                lbx = [-inf,-inf,-inf,-inf]
                ubx = [inf,inf,inf,inf]
                lbx = ca.vcat(lbx)
                ubx = ca.vcat(ubx)
                
                yield (g,lbg,ubg,lbx,ubx,[0,3,5,1,4,2])
                
        
                g = [(x+y)*d_scale,x**2+z**2,(z+y+w)*c_scale,z**2+y**2+w]
                lbg = [-2*d_scale,-3.0,2*c_scale,3.0]
                ubg = [2*d_scale,3.0,2*c_scale,3.0]
                
                g = ca.vcat(g)
                lbg = ca.vcat(lbg)
                ubg = ca.vcat(ubg)
                
                lbx = [-5,-inf,1,-inf]
                ubx = [3,inf,1,inf]
                lbx = ca.vcat(lbx)
                ubx = ca.vcat(ubx)

                yield (g,lbg,ubg,lbx,ubx,[3,0,2,1])
    
    for (g,lbg,ubg,lbx,ubx,perm) in testcases():
        nlp = {"x":ca.vertcat(x,y,z,w),"g":g,"f":x**2+2*y**2+3*z**2+8*w**2}
        solver_ref = ca.nlpsol("solver","ipopt",nlp)
        ref = solver_ref(lbg=lbg,ubg=ubg,lbx=lbx,ubx=ubx)
        for g_perm in [range(g.numel()),perm]:
            nlp = {"x":ca.vertcat(x,y,z,w),"g":g[g_perm],"f":x**2+2*y**2+3*z**2+8*w**2}
            solver_ref2 = ca.nlpsol("solver","ipopt",nlp)
            ref2 = solver_ref2(lbg=lbg[g_perm],ubg=ubg[g_perm],lbx=lbx,ubx=ubx)
            for detect_simple_bounds in [True,False]:
                for fixed_variable_treatment in ["make_constraint","make_parameter","make_parameter_nodual"]:
                    for start_with_resto in ["no","yes"]:
                        nlp = {"x":ca.vertcat(x,y,z,w),"g":g[g_perm],"f":x**2+2*y**2+3*z**2+8*w**2}
                        solver = ca.nlpsol("solver","ipopt",nlp,{"ipopt.fixed_variable_treatment":fixed_variable_treatment,"detect_simple_bounds": detect_simple_bounds,"ipopt.start_with_resto": start_with_resto})

                        res = solver(x0=ref["x"]*1.1,lbg=lbg[g_perm],ubg=ubg[g_perm],lbx=lbx,ubx=ubx)
                        print(g,detect_simple_bounds,g_perm,detect_simple_bounds,fixed_variable_treatment,start_with_resto)
                        for k in ["x","f"]:
                          self.checkarray(res[k],ref[k],digits=7)                        
                        for k in ["x","f","g"]+["lam_g"] if fixed_variable_treatment=="make_constraint" else []:
                          self.checkarray(res[k],ref2[k],digits=7)
                        self.assertTrue(solver.stats()["success"])
                        
                        cache = {"nlp_jac_g": solver.get_function("nlp_jac_g"), "nlp_hess_l": solver.get_function("nlp_hess_l")}
        
                        solver = ca.nlpsol("solver","ipopt",nlp,{"ipopt.fixed_variable_treatment":fixed_variable_treatment,"detect_simple_bounds": detect_simple_bounds,"ipopt.start_with_resto": start_with_resto,"cache":cache})

                        res = solver(x0=ref["x"]*1.1,lbg=lbg[g_perm],ubg=ubg[g_perm],lbx=lbx,ubx=ubx)
                        for k in ["f","x"]:
                          self.checkarray(res[k],ref[k],digits=7)
                        for k in ["x","f","g"]+["lam_g"] if fixed_variable_treatment=="make_constraint" else []:
                          self.checkarray(res[k],ref2[k],digits=7)
                          
                        # What if you pass a jacobian/hessian produced without regard for detect_simple_bounds?
                        cache = {"nlp_jac_g": solver_ref2.get_function("nlp_jac_g"), "nlp_hess_l": solver_ref2.get_function("nlp_hess_l")}       
        
                        solver = ca.nlpsol("solver","ipopt",nlp,{"ipopt.fixed_variable_treatment":fixed_variable_treatment,"detect_simple_bounds": detect_simple_bounds,"ipopt.start_with_resto": start_with_resto,"cache":cache})

                        res = solver(x0=ref["x"]*1.1,lbg=lbg[g_perm],ubg=ubg[g_perm],lbx=lbx,ubx=ubx)
                        for k in ["f","x"]:
                          self.checkarray(res[k],ref[k],digits=7)
                        for k in ["x","f","g"]+["lam_g"] if fixed_variable_treatment=="make_constraint" else []:
                          self.checkarray(res[k],ref2[k],digits=7)
                          
                        self.assertTrue(solver.stats()["success"])
        
  @requires_nlpsol("ipopt")
  @memory_heavy()
  def test_ipopt_custom_hess(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    w=ca.SX.sym("w")
    
    p = ca.SX(0,1)
    
    f = (1-x)**2+100*w**2
    g = y-x**2-w
    
    x = ca.vertcat(x,y,w)
    nlp={'x':x, 'f':f,'g': g}
    lam_f = ca.SX.sym("lam_f")
    lam_g = ca.SX.sym("lam_g",g.numel())
    
    ref_solver = ca.nlpsol("solver","ipopt",nlp)
    
    x0 = 0
    
    ref_sol = ref_solver(x0=0,lbg=0,ubg=0)
    
    
    nlp_hess_l_custom = ca.Function('nlp_hess_l',[x,p,lam_f,lam_g],[ca.triu(ca.DM.zeros(3,3))])
    options=  {}
    options["cache"] = {"nlp_hess_l":nlp_hess_l_custom}
    solver = ca.nlpsol("solver","ipopt",nlp,options)
    
    with self.assertInException("evaluation error"):
        self.checkfunction_light(ref_solver.get_function("nlp_hess_l"),solver.get_function("nlp_hess_l"),inputs=[ca.vertcat(0.11,0.3,0.7),0,1.2,3.7])
    

    lag = lam_f*f+ca.dot(lam_g,g)
    H = ca.jacobian(ca.gradient(lag,x),x,{"symmetric":True})

    
    nlp_hess_l_custom = ca.Function('nlp_hess_l',[x,p,lam_f,lam_g],[ca.triu(H)])
    
    ref_solver.get_function("nlp_hess_l").disp(True)
    nlp_hess_l_custom.disp(True)
    options=  {}
    options["cache"] = {"nlp_hess_l":nlp_hess_l_custom}
    solver = ca.nlpsol("solver","ipopt",nlp,options)
    
    sol = solver(x0=0,lbg=0,ubg=0)
    
    self.assertTrue(solver.stats()["success"])
    
    self.checkarray(sol["x"],ref_sol["x"],digits=6)
    
    self.checkfunction_light(ref_solver.get_function("nlp_hess_l"),solver.get_function("nlp_hess_l"),inputs=[ca.vertcat(0.11,0.3,0.7),0,1.2,3.7])
    

  @requires_nlpsol("ipopt")
  @memory_heavy()
  def test_ipopt_custom_jac(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    w=ca.SX.sym("w")
    
    p = ca.SX(0,1)
    
    f = (1-x)**2+100*w**2
    g = y-x**2-w
    
    x = ca.vertcat(x,y,w)
    nlp={'x':x, 'f':f,'g': g}
    lam_f = ca.SX.sym("lam_f")
    lam_g = ca.SX.sym("lam_g",g.numel())
    
    ref_solver = ca.nlpsol("solver","ipopt",nlp)
    
    x0 = 0
    
    ref_sol = ref_solver(x0=0,lbg=0,ubg=0)
    
    options = {}
    solver = ca.nlpsol("solver","ipopt",nlp,options)

    nlp_jac_g_custom = ca.Function('nlp_jac_g',[x,p],[g,ca.jacobian(g,x)],["x","p"],["g","jac_g_x"])
    options["nlp_jac_g"] = {"nlp_jac_g":nlp_jac_g_custom}
    
    sol = solver(x0=0,lbg=0,ubg=0)
    self.assertTrue(solver.stats()["success"])
    self.checkfunction_light(ref_solver.get_function("nlp_jac_g"),solver.get_function("nlp_jac_g"),inputs=[ca.vertcat(0.11,0.3,0.7),0])
    
  @requires_nlpsol("sqpmethod")
  @requires_conic("qrqp")
  def test_calc_lam_x_codegen(self):
    x = ca.MX.sym("x", 2)
    nlp = {"x": x, "f": ca.sumsqr(x-3), "g": x[0]+x[1]}
    opts = {"qpsol": "qrqp", "calc_lam_x": True, "print_header": False,
            "print_iteration": False, "print_time": False,
            "qpsol_options": {"print_iter": False, "print_header": False}}
    solver = ca.nlpsol("solver", "sqpmethod", nlp, opts)
    solver_in = {"x0": [0, 0], "lbx": [-10, -10], "ubx": [0.2, 10], "lbg": -10, "ubg": 1}
    solver_out = solver(**solver_in)
    self.checkarray(solver_out["lam_x"], ca.DM([1.2, 0]), digits=8)
    self.checkarray(solver_out["lam_g"], 4.4, digits=8)
    self.check_codegen(solver, solver_in, std="c99")

  @requires_nlpsol("sqpmethod")
  @requires_conic("qrqp")
  def test_detect_simple_bounds_g(self):
    # Scaled, offset and parametric simple bounds: g as without detection
    x = ca.MX.sym("x", 2)
    p = ca.MX.sym("p")
    nlp = {"x": x, "p": p, "f": ca.sumsqr(x-3), "g": ca.vertcat(2*x[0]+1, x[1]-p, x[0]+x[1])}
    opts = {"qpsol": "qrqp", "print_header": False, "print_iteration": False, "print_time": False,
            "qpsol_options": {"print_iter": False, "print_header": False}}
    solver_ref = ca.nlpsol("solver", "sqpmethod", nlp, opts)
    solver = ca.nlpsol("solver", "sqpmethod", nlp, dict(opts, detect_simple_bounds=True))
    for x0 in [[0, 0], [0.5, -1]]:
      solver_in = {"x0": x0, "p": 1, "lbg": [-10, -10, -10], "ubg": [3, 0.5, 10]}
      self.checkfunction_light(solver, solver_ref, inputs=solver_in, digits=8)
      self.check_codegen(solver, solver_in, std="c99")

  @requires_nlpsol("sqpmethod")
  @requires_conic("qrqp")
  def test_detect_simple_bounds_failure(self):
    # A failing evaluation of the bounds fails the solver, in generated code too
    x = ca.MX.sym("x", 2)
    p = ca.MX.sym("p")
    q = p.attachAssert(p>=0, "p must be nonnegative")
    nlp = {"x": x, "p": p, "f": ca.sumsqr(x-3), "g": x[0]-q}
    opts = {"qpsol": "qrqp", "print_header": False, "print_iteration": False, "print_time": False,
            "qpsol_options": {"print_iter": False, "print_header": False},
            "detect_simple_bounds": True}
    solver = ca.nlpsol("solver", "sqpmethod", nlp, opts)
    with self.assertInException("p must be nonnegative"):
      solver(p=-1, ubg=0)
    if not args.run_slow: return
    cg = ca.CodeGenerator("detect_bounds_fail")
    cg.add(solver)
    F = ca.external("solver", ca.Importer(cg.generate(), "shell"))
    self.checkarray(F(p=1, ubg=0)["x"], ca.DM([1, 3]), digits=6)
    with self.assertRaises(RuntimeError):
      F(p=-1, ubg=0)

  def test_nlp_signature(self):
    x = ca.MX.sym("x")
    with self.assertInException("must have inputs (x, p) and outputs (f, g)"):
      ca.nlpsol("solver", "ipopt", ca.Function("nlp", [x], [x**2], ["a"], ["b"]))

  @requires_nlpsol("ipopt")
  def test_option_propagation(self):
    x = ca.MX.sym('x')

    y = (x.printme(0)**2)
    options = {"common_options": {"helper_options": {"enable_fd":True,"enable_forward":False,"enable_reverse":False}}, "ipopt": {"resto.tol" :1e-8, "hessian_approximation":"limited-memory","max_iter":0}}
    print(options)
    solver = ca.nlpsol("solver","ipopt",{"x":x,"f":y},options)
    with capture_stdout() as result:
        solver(x0=1)

    self.assertTrue(len(result[1])==0)

    r = []
    for l in result[0].splitlines():
        if "|> 0 : " in l:
            r.append(float(l.split(":")[1]))
    print(r)
    spread = max(r)-min(r)
    print(spread)
    self.assertTrue(spread>0)
    self.assertTrue(spread<1e-4)
    

    """
    options = {"specific_options": {"nlp_hess_l": {"helper_options": {"enable_fd":True,"enable_forward":False,"enable_reverse":False}}}, "ipopt": {"resto.tol" :1e-8}}
    print(options)
    solver = nlpsol("solver","ipopt",{"x":x,"f":y},options)
    solver(x0=1)

    self.assertTrue(len(result[1])==0)

    r = []
    for l in result[0].splitlines():
        if "|> 0 : " in l:
            r.append(float(l.split(":")[1]))
    print(r)
    spread = np.max(r)-np.min(r)
    print(spread)
    self.assertTrue(spread>0)
    self.assertTrue(spread<1e-4)
    """

  def test_import_nl_header(self):
    nl = ca.NlpBuilder()
    nl.import_nl("../../docs/examples/nl_files/hs107.nl")
    self.assertEqual(len(nl.x), 9)
    with open("../../docs/examples/nl_files/hs107.nl") as f:
      lines = f.read().split("\n")
    for k in [1, 4, 6]:
      with open("header.nl", "w") as f:
        f.write("\n".join(lines[:k] + [" x"] + lines[k+1:]))
      with self.assertInException("Invalid header line"):
        ca.NlpBuilder().import_nl("header.nl")
    with open("header.nl", "w") as f:
      f.write("\n".join(lines[:4] + [" 5 7 -5"] + lines[5:]))
    with self.assertInException("Invalid variable count -5"):
      ca.NlpBuilder().import_nl("header.nl")

  @requires_nlpsol("ipopt")
  def test_structural_zero_entries(self):
    # A sum over an empty vector is a structural zero
    x = ca.MX.sym("x", 2)
    p = ca.MX.sym("p", 0)
    opts = {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes"}
    solver = ca.nlpsol("solver", "ipopt", {"x": x, "p": p, "f": ca.sumsqr(x-1)+ca.sum1(p),
                       "g": ca.vertcat(x[0], ca.sum1(p))}, opts)
    ref = ca.nlpsol("ref", "ipopt", {"x": x, "p": p, "f": ca.sumsqr(x-1),
                    "g": ca.vertcat(x[0], 0*x[1])}, opts)
    r = solver(lbg=[-5, -1], ubg=[0.5, 1])
    r_ref = ref(lbg=[-5, -1], ubg=[0.5, 1])
    for k in ["x", "f", "g", "lam_g", "lam_x"]:
      self.checkarray(r[k], r_ref[k], digits=8)

  def test_thread_map_reuses_solver_memory(self):
    # The ipopt journal held a pointer to the thread_local casadi::uout() of the thread that
    # created the solver memory. map(..., "thread") starts new threads on every call, so the
    # second call wrote to a destroyed stream and crashed, even with printing off.
    # (bonmin builds its journal per solve, so it was safe; it is covered as a guard.)
    cases: list[tuple[str, dict[str, Any]]] = [
      ("ipopt", {}),
      ("ipopt", {"ipopt.print_level": 0, "ipopt.sb": "yes", "print_time": False}),
      ("bonmin", {}),
    ]
    if not any(ca.has_nlpsol(plugin) for plugin, _ in cases): self.skipTest("needs ipopt or bonmin")
    for plugin, opts in cases:
      if not ca.has_nlpsol(plugin): continue
      print("test_thread_map_reuses_solver_memory", plugin, opts)
      x = ca.MX.sym("x", 2)
      p = ca.MX.sym("p")
      solver = ca.nlpsol("solver", plugin, {"x": x, "p": p, "f": ca.sumsqr(x - p)}, opts)
      P = ca.MX.sym("P")
      par = ca.Function("par", [P], [solver(x0=0, p=P)["x"][0]])
      m = par.map(8, "thread", 4)
      ps = ca.DM(list(range(8))).T
      for k in range(5):
        self.checkarray(m(ps), ps, digits=6)

  @requires_nlpsol("feasiblesqpmethod")
  def test_feasiblesqp_nan_status_and_stats(self):
    x = ca.SX.sym("x")
    opts = {
        "qpsol": "qrqp",
        "qpsol_options": {"print_iter": False, "print_header": False, "error_on_fail": False},
        "regularity_check": False,
        "error_on_fail": False,
        "print_header": False,
        "print_time": False,
        "verbose": False,
    }
    solver = ca.nlpsol("solver", "feasiblesqpmethod", {"x": x, "f": ca.sqrt(x)}, opts)
    with capture_stdout() as out:
        solver(x0=-1.0, lbx=-10.0, ubx=10.0)
    self.assertNotIn("What does it mean", out[0])
    self.assertNotIn("What does it mean", out[1])
    stats = solver.stats()
    self.assertEqual(stats["return_status"], "Non_Regular_Sensitivities")
    self.assertEqual(stats["unified_return_status"], "SOLVER_RET_NAN")
    self.assertFalse(stats["success"])

    # Also verify NaN in constraint evaluation during feasibility restoration
    solver_g = ca.nlpsol(
        "solver_g", "feasiblesqpmethod", {"x": x, "f": (x - 2) ** 2, "g": ca.sqrt(x)}, opts
    )
    with capture_stdout() as out:
        solver_g(x0=-1.0, lbx=-10.0, ubx=10.0, lbg=0.0, ubg=10.0)
    self.assertNotIn("What does it mean", out[0])
    self.assertNotIn("What does it mean", out[1])
    stats_g = solver_g.stats()
    self.assertFalse(stats_g["success"])
    self.assertEqual(stats_g["unified_return_status"], "SOLVER_RET_NAN")

if __name__ == '__main__':
    unittest.main()
    print(solvers)
