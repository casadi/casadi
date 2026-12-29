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
from helpers import casadiTestCase, requires_nlpsol

qpsol_options = {"print_iter":False,"print_header":False,"error_on_fail":False}

def convex_nlp():
  x = ca.SX.sym("x",2)
  return {"x": x, "f": (x[0]-2)**2+(x[1]-2)**2+0.5*x[0]*x[1], "g": ca.sumsqr(x)}

def ipopt_reference(nlp, **kwargs):
  ref = ca.nlpsol("ref", "ipopt", nlp, {"print_time":False,"ipopt.print_level":0,"ipopt.sb":"yes","ipopt.tol":1e-12})
  return ref(**kwargs)

@requires_nlpsol("ipopt")
class Feasiblesqpmethod(casadiTestCase):

  def test_feas_iter_test(self):
      # Set options
      opts = {}
      opts["expand"] = True
      opts["hessian_approximation"] = "exact"
      opts["max_inner_iter"] = 30
      opts["max_iter"] = 20
      opts["feas_tol"] = 1e-6
      opts["tr_scale_vector"] = [1.0, 1.0] #[2.5,3.0,0.75}
      # opts["derivative_test"] = "second-order"

      # Specify QP solver
      opts["qpsol"]  = "nlpsol"
      opts["qpsol_options.nlpsol"] = "ipopt"
      opts["qpsol_options.error_on_fail"] = False
      opts["qpsol_options.nlpsol_options.ipopt.print_level"] = 0
      opts["qpsol_options.nlpsol_options.ipopt.sb"] = "yes"
      opts["qpsol_options.nlpsol_options.print_time"] = 0

      x = ca.SX.sym("x")
      y = ca.SX.sym("y")
      f = x**2 + (y-2)**2
      g = x**2 + y**2
      nlp = {"x": ca.vertcat(x,y), "f": f, "g": g}

      # Create an NLP solver
      # Function solver = nlpsol("solver", "sqpmethod", nlp, opts)
      solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)

      # Solve the problem
      arg = {}
      arg["x0"] = [2.0, 0.0] #[2.5,3.0,0.75}
      arg["lbg"] = 4
      arg["ubg"] = 4
      res = solver(**arg)
      self.assertEqual(solver.stats()["iter_count"],9)
      self.checkarray(res["x"],ca.vertcat(0,2),digits=7)

  def test_local_conv_test(self):
      """
      The problem contains a problem that contains a region where the
      local SQP method converges and a region from where it diverges. I.e., a 
      globalization strategy is necessary.
      """
      # Set options
      opts = {}
      opts["expand"] = True
      # opts["max_iter"] = 10)
      # opts["verbose"] = true
      # opts["linear_solver"] = "ma57"
      opts["hessian_approximation"] = "exact"
      # opts["derivative_test"] = "second-order"

      # Specify QP solver
      opts["qpsol"]  = "nlpsol"
      opts["qpsol_options.nlpsol"] = "ipopt"
      opts["qpsol_options.error_on_fail"] = False
      opts["qpsol_options.nlpsol_options.ipopt.print_level"] = 0
      opts["qpsol_options.nlpsol_options.ipopt.sb"] = "yes"
      opts["qpsol_options.nlpsol_options.print_time"] = 0

      x = ca.SX.sym("x")
      f = ca.log(ca.exp(x) + ca.exp(-x))
      g = x
      nlp = {"x": x, "f": f, "g": g}

      # Create an NLP solver
      # Function solver = nlpsol("solver", "sqpmethod", nlp, opts)
      solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)

      print("Here goes the non-converging initial point for local SQP")
      # Solve the problem
      arg = {}
      arg["x0"] = 1.4
      arg["lbg"] = -2
      arg["ubg"] = 2
      res = solver(**arg)
      self.assertEqual(solver.stats()["iter_count"],4)
      self.checkarray(res["x"],[0],digits=3)
      #uout() << "Optimal cost:                     " << double(res.at("f")) << std.endl
      #uout() << "Primal solution:                  " << std.vector<double>(res.at("x")) << std.endl
      #uout() << "Here goes the converging initial point for local SQP" << std.endl
      arg["x0"] = 1.0 #[2.5,3.0,0.75}
      res = solver(**arg)
      self.checkarray(res["x"],[0],digits=4)
      self.assertEqual(solver.stats()["iter_count"],2)

      #  Print solution
      #uout() << "Optimal cost:                     " << double(res.at("f")) << std.endl
      #uout() << "Primal solution:                  " << std.vector<double>(res.at("x")) << std.endl

  def test_qp_test(self):
      """
      The problem is a simple QP. Any SQP solver should just need one
      iteration! Depending on the size of the trust-region. It could take more 
      iteration. But if the trust-region is big enough such that the solution is
      included. The problem should just take one iteration!
      """
      for tr_rad0, iter_count in [(1.0,4),(100.0,2)]:
          # Set options
          opts = {}
          opts["expand"] = True
          # opts["max_iter"] = 10)
          # opts["verbose"] = true
          # opts["linear_solver"] = "ma57"
          opts["hessian_approximation"] = "exact"
          opts["tr_rad0"] = tr_rad0
          # opts["derivative_test"] = "second-order"

          # Specify QP solver
          opts["qpsol"]  = "nlpsol"
          opts["qpsol_options.nlpsol"] = "ipopt"
          opts["qpsol_options.error_on_fail"] = False
          opts["qpsol_options.nlpsol_options.ipopt.print_level"] = 0
          opts["qpsol_options.nlpsol_options.ipopt.sb"] = "yes"
          opts["qpsol_options.nlpsol_options.print_time"] = 0

          x = ca.SX.sym("x")
          f = 2.0*(x+4)**2+2
          g = x
          nlp = {"x": x, "f": f, "g": g}

          # Create an NLP solver
          # Function solver = nlpsol("solver", "sqpmethod", nlp, opts)
          solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)

          # Solve the problem
          arg = {}
          arg["x0"] = 1.0 #[2.5,3.0,0.75}
          arg["lbg"] = -5
          arg["ubg"] = 5
          res = solver(**arg)
          self.assertEqual(solver.stats()["iter_count"],iter_count)
          self.checkarray(res["x"],[-4],digits=4)

  def test_options(self):
    self.message("feasiblesqpmethod option variants against ipopt")
    nlp = convex_nlp()
    arg = {"x0": [0.5,0.5], "lbg": 0, "ubg": 1}
    ref = ipopt_reference(nlp, **arg)
    cases = [{},
             {"hessian_approximation": "limited-memory"},
             {"hessian_approximation": "limited-memory", "lbfgs_memory": 2},
             {"convexify_strategy": "regularize"},
             {"convexify_strategy": "eigen-clip", "convexify_margin": 1e-6, "max_iter_eig": 100},
             {"use_anderson": True},
             {"use_anderson": True, "anderson_memory": 1},
             {"tr_scale_vector": [1, 0]},
             {"watchdog": 1, "contraction_acceptance_value": 0.9},
             {"print_header": False, "print_iteration": False, "print_status": False},
             {"min_iter": 1, "tol_pr": 1e-7, "tol_du": 1e-7, "init_feasible": True,
              "tr_eta1": 0.2, "tr_eta2": 0.8, "tr_alpha1": 0.4, "tr_alpha2": 2.5, "tr_tol": 1e-9,
              "tr_acceptance": 1e-9, "tr_rad_min": 1e-12, "tr_rad_max": 5, "optim_tol": 1e-9,
              "feas_tol": 1e-9}]
    if ca.has_conic("highs"):
      cases.append({"solve_type": "SLP", "qpsol": "highs", "qpsol_options": {}})
    for extra in cases:
      opts = {"qpsol": "qrqp", "qpsol_options": qpsol_options, "print_time": False}
      opts.update(extra)
      solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)
      res = solver(**arg)
      self.assertEqual(solver.stats()["return_status"], "Solve_Succeeded")
      digits = 3 if "solve_type" in extra else 6
      self.checkarray(ref["x"], res["x"], str(extra), digits=digits)
      self.checkarray(ref["f"], res["f"], str(extra), digits=digits)

  def test_multipliers(self):
    self.message("feasiblesqpmethod multipliers against ipopt")
    nlp = convex_nlp()
    arg = {"x0": [0,0], "lbg": -ca.inf, "ubg": 2}
    ref = ipopt_reference(nlp, **arg)
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, {"qpsol": "qrqp", "qpsol_options": qpsol_options,
      "print_time": False, "print_header": False, "print_iteration": False, "print_status": False})
    res = solver(**arg)
    self.assertEqual(solver.stats()["return_status"], "Solve_Succeeded")
    self.checkarray(res["x"], ref["x"], digits=6)
    self.checkarray(res["lam_g"], ref["lam_g"], digits=6)
    self.checkarray(res["lam_x"], ref["lam_x"], digits=6)

  def test_quiet(self):
    self.message("feasiblesqpmethod without printing")
    nlp = convex_nlp()
    with self.assertOutput([], ["print solve type", "Sparsity pattern", "ACCEPTED", "Kappa", "Rejected"]):
      solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, {"qpsol": "qrqp", "qpsol_options": qpsol_options,
        "print_time": False, "print_header": False, "print_iteration": False, "print_status": False})
      solver(x0=[0,0], lbg=-ca.inf, ubg=2)

  def test_anderson_memory(self):
    self.message("feasiblesqpmethod anderson memory")
    with self.assertInException("Anderson memory larger than 1 not implemented"):
      ca.nlpsol("solver", "feasiblesqpmethod", convex_nlp(), {"qpsol": "qrqp", "use_anderson": True, "anderson_memory": 2})

  def test_return_status(self):
    self.message("feasiblesqpmethod failure modes")
    nlp = convex_nlp()
    opts = {"qpsol": "qrqp", "qpsol_options": qpsol_options, "print_time": False}
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)
    solver(x0=[2,2], lbg=0, ubg=1)
    self.assertEqual(solver.stats()["return_status"], "No_Feasible_Initialization")
    self.assertFalse(solver.stats()["success"])

    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, dict(opts, max_iter=1))
    solver(x0=[0.5,0.5], lbg=0, ubg=1)
    self.assertEqual(solver.stats()["return_status"], "Maximum_Iterations_Exceeded")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_LIMITED")

    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, dict(opts, tr_eta1=2, feas_tol=1e-3))
    solver(x0=[0.5,0.5], lbg=0, ubg=1)
    self.assertEqual(solver.stats()["return_status"], "Trust_Region_Radius_Becomes_Too_Small")

    class StopCallback(ca.Callback):
      def __init__(self, nx, ng):
        ca.Callback.__init__(self)
        self.nx = nx
        self.ng = ng
        self.construct("stop", {})
      def get_n_in(self): return ca.nlpsol_n_out()
      def get_n_out(self): return 1
      def get_name_in(self, i): return ca.nlpsol_out(i)
      def get_name_out(self, i): return "ret"
      def get_sparsity_in(self, i):
        n = ca.nlpsol_out(i)
        if n in ("f", "lam_f"): return ca.Sparsity.dense(1)
        if n in ("x", "lam_x"): return ca.Sparsity.dense(self.nx)
        if n in ("g", "lam_g"): return ca.Sparsity.dense(self.ng)
        return ca.Sparsity(0, 0)
      def eval(self, arg):
        return [1]
    x = ca.SX.sym("x", 2)
    nlp_nan = {"x": x, "f": ca.sumsqr(x), "g": ca.sqrt(x[0])}
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp_nan, opts)
    solver(x0=[-1,0.5], lbg=-10, ubg=1)
    self.assertEqual(solver.stats()["return_status"], "Non_Regular_Sensitivities")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_NAN")
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp_nan, dict(opts, regularity_check=True, error_on_fail=True))
    with self.assertInException("nan detected for output g"):
      solver(x0=[-1,0.5], lbg=-10, ubg=1)

    solver = ca.nlpsol("solver", "feasiblesqpmethod", {"x": x, "f": -ca.sumsqr(x)+x[0], "g": ca.sumsqr(x)}, opts)
    with self.assertInAnyOutput("Indefinite Hessian detected"):
      solver(x0=[0.1,0.1], lbg=-10, ubg=1)

    cb = StopCallback(2, 1)
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, dict(opts, iteration_callback=cb))
    solver(x0=[0.5,0.5], lbg=0, ubg=1)
    self.assertEqual(solver.stats()["return_status"], "User_Requested_Stop")

  def test_custom_functions(self):
    self.message("feasiblesqpmethod user-supplied oracle functions")
    nlp = convex_nlp()
    x = nlp["x"]
    p = ca.SX.sym("p", 0)
    lam_f = ca.SX.sym("lam_f")
    lam_g = ca.SX.sym("lam_g")
    lag = lam_f*nlp["f"]+lam_g*nlp["g"]
    opts = {"qpsol": "qrqp", "qpsol_options": qpsol_options, "print_time": False,
            "f": ca.Function("f", [x, p], [nlp["f"]]),
            "g": ca.Function("g", [x, p], [nlp["g"]]),
            "grad_f": ca.Function("grad_f", [x, p], [ca.gradient(nlp["f"], x)]),
            "jac_g": ca.Function("jac_g", [x, p], [ca.jacobian(nlp["g"], x)]),
            "hess_lag": ca.Function("hess_lag", [x, p, lam_f, lam_g], [ca.hessian(lag, x)[0]])}
    arg = {"x0": [0.5,0.5], "lbg": 0, "ubg": 1}
    ref = ipopt_reference(nlp, **arg)
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)
    res = solver(**arg)
    self.checkarray(ref["x"], res["x"], digits=6)

  def test_codegen_serialize(self):
    self.message("feasiblesqpmethod codegen and serialization")
    x = ca.SX.sym("x", 2)
    p = ca.SX.sym("p")
    nlp = {"x": x, "p": p, "f": (x[0]-p)**2+(x[1]-2)**2+0.5*x[0]*x[1], "g": ca.sumsqr(x)}
    solver_in = {"x0": [0.5,0.5], "p": 2, "lbg": 0, "ubg": 1}
    ref = ipopt_reference(nlp, **solver_in)
    for extra in [{}, {"tr_scale_vector": [1, 0], "print_status": False}]:
      opts = {"qpsol": "qrqp", "qpsol_options": qpsol_options, "print_time": False,
              "print_header": False, "print_iteration": False}
      opts.update(extra)
      solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, opts)
      res = solver(**solver_in)
      for k in ["x", "f", "g", "lam_g", "lam_p"]:
        self.checkarray(ref[k], res[k], k, digits=6)
      self.check_serialize(solver, solver_in)
      self.check_codegen(solver, solver_in, std="c99")
    solver = ca.nlpsol("solver", "feasiblesqpmethod", nlp, dict(opts, hessian_approximation="limited-memory"))
    with self.assertInException("Codegen implemented for exact Hessian only"):
      solver.generate("f.c")

if __name__ == '__main__':
    unittest.main()
