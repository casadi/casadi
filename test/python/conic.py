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
from numpy import inf, pi
import casadi as c
import numpy
import unittest
from types import *
from typing import Any, Dict
from helpers import args, casadiTestCase, jacobian_old, memory_heavy, requires_conic, requires_linsol, requires_nlpsol
from casadi.tools import capture_stdout
import os
import platform

conics = []

if "SKIP_IPOPT_TESTS" not in os.environ and ca.has_nlpsol("ipopt"):
  ipopt_options = {"fixed_variable_treatment":"relax_bounds",
                   "jac_c_constant":"yes",
                   "jac_d_constant":"yes",
                   "hessian_constant":"yes",
                   "tol":1e-12,
                   "print_level":0}
  conics.append(("nlpsol",{"nlpsol":"ipopt", "nlpsol_options.ipopt": ipopt_options},{"quadratic": True, "dual": True, "soc": False, "codegen": False, "binary":False, "discrete": False, "sos":False}))

if "SKIP_WORHP_TESTS" not in os.environ and ca.has_nlpsol("worhp"):
  worhp_options = {"TolOpti":1e-13}
  conics.append(("nlpsol",{"nlpsol":"worhp", "nlpsol_options.worhp": worhp_options},{"less_digits":1,"quadratic": True, "dual": False, "soc": False, "codegen": False, "binary":False, "discrete": False, "sos":False}))

if "SKIP_OOQP_TESTS" not in os.environ and ca.has_conic("ooqp"):
  conics.append(("ooqp",{},{"less_digits":1,"quadratic": True, "dual": True, "soc": False, "codegen": False, "binary":False, "discrete": False, "sos":False}))


if "SKIP_QPOASES_TESTS" not in os.environ and ca.has_conic("qpoases"):
  conics.append(("qpoases",{"printLevel":"low"},{"quadratic": True, "dual": True, "soc": False, "codegen": False,"binary":False, "discrete": False, "sos":False}))


if "SKIP_CPLEX_TESTS" not in os.environ and ca.has_conic("cplex"):
  conics.append(("cplex",{"cplex": {"CPX_PARAM_BARQCPEPCOMP": 1e-10,"CPX_PARAM_BAREPCOMP":1e-10}},{"quadratic": True, "dual": True, "soc": True, "codegen": False, "binary":True, "discrete": True, "sos": True}))

if "SKIP_OSQP_TESTS" not in os.environ and ca.has_conic("osqp"):
  options = ["-Wno-unused-variable","-Wno-strict-prototypes"]
  if os.name=='nt':
    options = []
  codegen = {"extralibs": ["osqp"], "extra_options": options, "std": "c99"}
  if platform.system()=="Darwin":
    codegen["digits"] = 13 # few-ulp codegen vs VM differences on macos-15
  conics.append(("osqp",{"osqp":{"alpha":1,"eps_abs":1e-8,"eps_rel":1e-8}},{"quadratic": True, "dual": True, "codegen": codegen,"soc":False,"binary":False, "discrete":False}))

if "SKIP_SUPERSCS_TESTS" not in os.environ and ca.has_conic("superscs"):
  conics.append(("superscs",{"superscs": {"eps":1e-9,"do_super_scs":1, "verbose":0}},{"quadratic": True, "dual": True, "codegen": False,"soc":True,"binary":False, "discrete":False}))

# No solution for licensing on travis

if "SKIP_GUROBI_TESTS" not in os.environ and ca.has_conic("gurobi"):
  conics.append(("gurobi",{"gurobi": {"BarQCPConvTol":1e-9}},{"quadratic": True, "less_digits": True, "dual": True, "soc": True, "codegen": False,"binary":True, "discrete":True,"sos":True}))

if "SKIP_XPRESS_TESTS" not in os.environ and ca.has_conic("xpress"):
  # Note: OPTIMALITYTOL tighter than default (1e-6) can cause Xpress to
  # return infeasible solutions while reporting "optimal".  Leave at default.
  xpress_dir = os.environ.get("XPRESSDIR", "missing")
  print("xpress_dir")
  xpress_codegen = {"extralibs": ["xprs"], "std": "c99",
                    "extralibdirs": [os.path.join(xpress_dir, "lib")],
                    "extra_include": [os.path.join(xpress_dir, "include")]}
  conics.append(("xpress",{"xpress": {"OUTPUTLOG":0,"FEASTOL":1e-9,"BARGAPSTOP":1e-10,"BARDUALSTOP":1e-10}},{"quadratic": True, "dual": True, "soc": True, "codegen": xpress_codegen, "binary":True, "discrete": True, "sos":True}))

if "SKIP_MOSEK_TESTS" not in os.environ and ca.has_conic("mosek"):
  mosek_dir = os.environ.get("MOSEKDIR", os.path.expanduser("missing"))
  mosek_codegen = {"extralibs": ["mosek64"], "std": "c99",
                   "extralibdirs": [os.path.join(mosek_dir, "bin")],
                   "extra_include": [os.path.join(mosek_dir, "h")]}
  conics.append(("mosek",{"mosek": {"MSK_IPAR_LOG":0,
                                    "MSK_DPAR_INTPNT_QO_TOL_REL_GAP":1e-10,
                                    "MSK_DPAR_INTPNT_QO_TOL_PFEAS":1e-10,
                                    "MSK_DPAR_INTPNT_QO_TOL_DFEAS":1e-10,
                                    "MSK_DPAR_INTPNT_CO_TOL_REL_GAP":1e-10,
                                    "MSK_DPAR_INTPNT_CO_TOL_PFEAS":1e-10,
                                    "MSK_DPAR_INTPNT_CO_TOL_DFEAS":1e-10}},{"quadratic": True, "less_digits": 1, "dual": True, "soc": True, "codegen": mosek_codegen, "binary":True, "discrete": True, "sos":False, "sdp": True}))

# if has_conic("sqic"):
#   conics.append(("sqic",{},{}))

if "SKIP_CLP_TESTS" not in os.environ and ca.has_conic("clp"):
  conics.append(("clp",{"verbose":True},{"quadratic": False, "dual": True, "soc": False, "codegen": False, "binary":False, "discrete": False, "sos":False}))

if "SKIP_CBC_TESTS" not in os.environ and ca.has_conic("cbc"):
  conics.append(("cbc",{"verbose":True},{"quadratic": False, "dual": True, "soc": False, "codegen": False, "binary":True, "discrete": True, "sos":True}))

if "SKIP_QRQP_TESTS" not in os.environ and ca.has_conic("qrqp"):
  codegen: Dict[str, Any] = {"std":"c99"}
  if platform.system()=="Darwin":
    codegen["digits"] = 13 # few-ulp codegen vs VM differences on macos-15
  conics.append(("qrqp",{"max_iter":20,"print_header":False,"print_iter":False},{"quadratic": True, "dual": True, "soc": False, "codegen": codegen, "binary":False, "discrete": False, "sos":False}))

if "SKIP_PROXQP_TESTS" not in os.environ and ca.has_conic("proxqp"):
  conics.append(("proxqp",{"proxqp":{"eps_abs":1e-11,"max_iter":1e4, "backend": "sparse"}}, {"quadratic": True, "dual": True, "soc": False, "codegen": False,"binary":False, "discrete":False,"sos":False}))
  conics.append(("proxqp",{"proxqp":{"eps_abs":1e-11,"max_iter":1e4, "backend": "dense"}}, {"quadratic": True, "dual": True, "soc": False, "codegen": False,"binary":False, "discrete":False,"sos":False}))

if "SKIP_QPALM_TESTS" not in os.environ and ca.has_conic("qpalm"):
  eps = 1e-8
  conics.append(("qpalm",{"qpalm":{"eps_abs":eps,"eps_rel":eps,"eps_abs_in":eps,"eps_prim_inf":eps}},{"quadratic": True, "dual": True, "soc": False, "codegen": False, "binary":False, "discrete": False, "sos":False}))

if "SKIP_HIGHS_TESTS" not in os.environ and ca.has_conic("highs"):
    highs_options = ["-Wno-unused-function"]
    if os.name=='nt':
      highs_options = []
    codegen = {"extralibs": ["highs"], "extra_options": highs_options, "std": "c99"}
    conics.append(("highs",{"highs": {"primal_feasibility_tolerance":1e-7,"solver":"choose","output_flag":False,"ipm_iteration_limit":50000}},{"quadratic": True, "dual": True, "soc": False, "codegen": codegen, "binary":False, "discrete": True, "sos":False}))

if "SKIP_DAQP_TESTS" not in os.environ and ca.has_conic("daqp"):
    codegen = {"extralibs": ["daqp"], "std": "c99"}
    conics.append(("daqp",{"daqp": {"eps_prox": 1e-6, "eta_prox": 1e-12}},{"quadratic": True, "dual": True, "soc": False, "codegen": codegen, "binary":True, "discrete": False, "sos":False}))

if "SKIP_PIQP_TESTS" not in os.environ and ca.has_conic("piqp"):
  conics.append(("piqp",{"piqp":{"kkt_solver": "sparse_ldlt"}}, {"quadratic": True, "dual": False, "soc": False, "codegen": False,"binary":False,"discrete":False,"sos":False}))
  conics.append(("piqp",{"piqp":{"kkt_solver": "dense_cholesky"}}, {"quadratic": True, "dual": False, "soc": False, "codegen": False,"binary":False,"discrete":False,"sos":False}))


fatrop_flags = []
if os.name != 'nt':
    fatrop_flags = ["-Wno-strict-prototypes"]

print(conics)


class ConicTests(casadiTestCase):

  @memory_heavy()
  def test_binary(self):
    ca.DM.rng(1)
    n = 10
    m = 8
    ms = 5
    x = ca.MX.sym("x", n)
    # --- Hessian: dense symmetric matrix ---
    M = ca.DM.rand(n,n)
    H = 0.5 * (M @ M.T)  # symmetrize

    # --- Linear term ---
    f = 100 * ca.DM.rand(n,1)

    # --- Constraint matrix and bounds ---
    A = ca.DM.rand(m,n)
    bupper = 20 * ca.DM.rand(m,1)
    blower = -20 * ca.DM.rand(m,1)

    solver_in = dict(lbx=[0] * ms + [-10] * (n-ms), ubx=[1] * ms + [10] * (n-ms),
                 lbg=blower, ubg=bupper)
    for conic, qp_options, aux_options in conics:
      if not aux_options["binary"]: continue
      
      solver = ca.qpsol('solver', conic,
                        {'f': f.T @ x, 'x': x, "g": A @ x},
                        dict(qp_options, discrete=[1] * ms + [0] * (n-ms))
                        )
                        
      solver(**solver_in)

      if aux_options["codegen"]:
        self.check_codegen(solver,solver.convert_in(solver_in),**aux_options["codegen"])        
                 
      if not aux_options["quadratic"]: continue
      if conic not in ["highs"]:

        # Using casadi qpsol
        solver = ca.qpsol('solver', conic,
                          {'f': 0.5*(x.T @ H @ x) + f.T @ x, 'x': x, "g": A @ x},
                          dict(qp_options, discrete=[1] * ms + [0] * (n-ms))
                          )
        solver(**solver_in)

        digits = 15
        if conic == "mosek":
            digits = 4
        if aux_options["codegen"]:
          self.check_codegen(solver,solver.convert_in(solver_in),digits=digits,**aux_options["codegen"])

  @requires_conic("mosek")
  def test_mosek_codegen_option_precision(self):
    import re
    options = {"MSK_DPAR_MIO_TOL_ABS_RELAX_INT": 1.234567890123456e-7,
               "MSK_DPAR_OPTIMIZER_MAX_TIME": 1234567890.1234567}
    solver = ca.conic("solver", "mosek", {"h": ca.Sparsity.dense(1, 1)},
                      {"mosek": options})
    cg = ca.CodeGenerator("mosek_precision.c")
    cg.add(solver)
    emitted = dict(re.findall(r'MSK_putnadouparam\(d->task, "([^"]+)", ([^)]+)\)',
                              cg.dump()))
    self.assertEqual(set(emitted), set(options))
    for name, value in options.items():
      self.assertEqual(float(emitted[name]), value, name)

  def test_opti(self):
    for conic, qp_options, aux_options in conics:
      if conic in ["qrqp"]: continue
      opti = ca.Opti('conic')
      x = opti.variable()
      opti.minimize(x)
      opti.subject_to(-2<=(x<=2))
      opti.solver(conic,qp_options)

      sol = opti.solve()
      self.checkarray(sol.value(x),-2,digits=5)

  def test_sos(self):

    H = ca.DM(4,4)
    G = ca.DM([-1,-2,-3,-1])
    A = ca.DM([[-1,1,1,10],[1,-3,1,0],[0,1,0,-3.5]])
    LBA = ca.DM([-inf,-inf,0])
    UBA = ca.DM([20,30,0])
    discrete = [False,True,True,True]
    LBX = ca.DM([0,0,0,2])
    UBX = ca.DM([40,inf,inf,3])


    sos_groups = [[2,3]]
    sos_weights = [[25.0,18.0]]

    for conic, qp_options, aux_options in conics:
      if not aux_options["discrete"]: continue
      print("test_sos",conic,qp_options)

      options = dict(qp_options)
      options["discrete"] = discrete
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},options)

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([29, 7, 22, 2]))

      if not aux_options["sos"]: continue

      options["sos_groups"] = sos_groups
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},options)
      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([40, 7, 0, 2]))

      options["sos_weights"] = sos_weights
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},options)
      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([40, 7, 0, 2]))
      print(solver_out["cost"])

      self.check_serialize(solver,solver_in)

  def test_milp(self):
    # From https://www.cs.upc.edu/~erodri/webpage/cps/theory/lp/milp/slides.pdf
    H = ca.DM(2,2)
    G = ca.DM([-1,-1])
    A =  ca.DM([[-2,2],[-8,10]])

    LBA = ca.DM([1,-inf])
    UBA = ca.DM([inf,13])

    LBX = ca.DM([0]*2)
    UBX = ca.DM([inf]*2)

    discrete = [True,True]

    for conic, qp_options, aux_options in conics:
      if not aux_options["discrete"]: continue
      print("test_milp",conic,qp_options)
      options = dict(qp_options)
      options["discrete"] = discrete
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},options)

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([1,2]))
      self.checkarray(solver_out["cost"],ca.DM([-3]))

      self.check_serialize(solver,solver_in)

    H = ca.DM(3,3)
    G = ca.DM([-1,-1,-5])
    A =  ca.DM([[-2,2,0],[-8,10,0],[0,0,7]])

    LBA = ca.DM([1,-inf,-4.0*7])
    UBA = ca.DM([inf,13,4.0*7])

    LBX = ca.DM([0]*2+[-5])
    UBX = ca.DM([inf]*2+[5])

    discrete = [True,True,False]

    for conic, qp_options, aux_options in conics:
      if not aux_options["discrete"]: continue
      print("test_milp",conic,qp_options)

      options = dict(qp_options)
      options["discrete"] = discrete
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},options)

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)
      self.checkarray(solver_out["x"],ca.DM([1,2,4]))
      self.checkarray(solver_out["cost"],ca.DM([-23]))

  def test_general_unconstrained(self):
    H = ca.sparsify(ca.DM([[1,0],[0,1]]))
    G = ca.DM([-0.7,-2.3])
    A =  ca.DM.zeros(0,2)

    LBA = ca.DM.zeros(0,1)
    UBA = ca.DM.zeros(0,1)

    LBX = ca.DM([-inf]*2)
    UBX = ca.DM([inf]*2)

    options = {"mutol": 1e-12, "artol": 1e-12, "tol":1e-12}

    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_general_unconstrained",conic,qp_options)

      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)
      try:
          self.assertTrue(solver.stats()["success"])
      except:
          raise Exception(str(conic))

      self.assertAlmostEqual(solver_out["x"][0],0.7,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],2.3,max(1,6-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

      self.check_serialize(solver,solver_in)

  def test_general_convex_dense(self):
    self.message("Convex dense QP with solvers: " + str([conic for conic,options,aux_options in conics]))
    H = ca.DM([[1,-1],[-1,2]])
    G = ca.DM([-2,-6])
    A =  ca.DM([[1, 1],[-1, 2],[2, 1]])

    LBA = ca.DM([-inf]*3)
    UBA = ca.DM([2, 2, 3])

    LBX = ca.DM([0]*2)
    UBX = ca.DM([inf]*2)

    options = {"mutol": 1e-12, "artol": 1e-12, "tol":1e-12}

    for conic, qp_options, aux_options in conics:
      if conic == "nlpsol": continue
      if not aux_options["quadratic"]: continue
      print("test_general_convex_dense",conic,qp_options)

      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)
      try:
        solver.stats()
      except:
        pass #  nosegfault

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)
      self.assertTrue(solver.stats()["success"])
      self.assertEqual(solver.stats()["unified_return_status"],"SOLVER_RET_SUCCESS")

      self.assertAlmostEqual(solver_out["x"][0],2.0/3,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],4.0/3,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],0,max(1,6-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],0,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([3+1.0/9,4.0/9,0]),str(conic),digits=max(1,6-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-8-2.0/9,max(1,6-less_digits),str(conic))

      solver_in["h"]=H*4

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],1,max(1,3-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],1,max(1,3-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["cost"],-6,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],0,max(1,6-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],0,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([2,0,0]),str(conic),digits=max(1,2-less_digits))

      solver_in["h"]=0

      if 'qcqp' in str(conic): continue # Singular hessian

      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["x"][0],2.0/3,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],4.0/3,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["cost"],-9-1.0/3,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],0,max(1,6-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],0,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([10.0/3,4.0/3,0]),str(conic),digits=max(1,4-less_digits))

      solver_in["lba"]=[-inf]*3 #  Upper _and_ lower
      solver_in["uba"]=[inf]*3  #  bounds infinite?

      solver_in["ubx"]=5

      if "worhp" in str(qp_options):
        with self.assertRaises(Exception):
          solver_out = solver(solver_in)  # pyright: ignore[reportCallIssue,reportArgumentType]
        continue
      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],5,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],5,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["cost"],-40,max(1,5-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],2,max(1,6-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],6,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([0,0,0]),str(conic),digits=max(1,4-less_digits))


  def test_general_convex_sparse(self):
    self.message("Convex sparse QP with solvers: " + str([conic for conic,options,aux_options in conics]))
    H = c.diag([2,1,0.2,0.7,1.3])

    H[1,2]=0.1
    H[2,1]=0.1

    G = ca.DM([-2,-6,1,0,0])
    A =  ca.DM([[1, 0,0.1,0.7,-1],[0.1, 2,-0.3,4,0.1]])
    A = ca.sparsify(A)

    LBA = ca.DM([-inf])
    UBA = ca.DM([2, 2])

    LBX = ca.DM([0]*5)
    UBX = ca.DM([inf]*5)


    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_general_convex_sparse",conic,qp_options)

      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA



      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([0.873908,0.95630465,0,0,0]),str(conic),digits=max(1,6-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,0,-0.339076,-10.0873907,-0.252185]),str(conic),digits=max(1,6-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([0,2.52184767]),str(conic),digits=max(1,6-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-6.264669320767,max(1,6-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_general_nonconvex_dense(self):
    self.message("Non convex dense QP with solvers: " + str([conic for conic,options,aux_options in conics]))
    H = ca.DM([[1,-1],[-1,-2]])
    G = ca.DM([-2,-6])
    A =  ca.DM([[1, 1],[-1, 2],[2, 1]])

    LBA = ca.DM([-inf]*3)
    UBA = ca.DM([2, 2, 3])

    LBX = ca.DM([0]*2)
    UBX = ca.DM([inf]*2)

    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_general_nonconvex_dense",conic,qp_options)
      solver = ca.conic("mysolver",conic, {'h':H.sparsity(),'a':A.sparsity()},qp_options)

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      self.assertRaises(Exception,lambda : solver(solver_in))  # pyright: ignore[reportCallIssue,reportArgumentType]

  @memory_heavy()
  def test_equality(self):
    self.message("Regression 452 test: equality constraints give wrong multipliers")
    H = ca.DM([[1,-1],[-1,2]])
    G = ca.DM([-2,-6])

    options = {"mutol": 1e-12, "artol": 1e-12, "tol":1e-12}

    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      if "ooqp" in str(conic) or "proxqp" in str(conic):
        continue
      print("test_equality",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':ca.Sparsity.dense(3,2)},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      A =  ca.DM([[1, 1],[-1, 2],[2, 1]])

      LBA = ca.DM([-inf]*3)
      UBA = ca.DM([2, 2, 3])

      LBX = ca.DM([0.5,0])
      UBX = ca.DM([0.5,inf])

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA
      if 'worhp' in str(qp_options):
        with self.assertRaises(Exception):
          solver_out = solver(solver_in)  # pyright: ignore[reportCallIssue,reportArgumentType]
        continue

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],0.5,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],1.25,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],4.75,max(1,6-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],0,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([0,2,0]),str(conic),digits=max(1,6-less_digits))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
      self.assertAlmostEqual(solver_out["cost"][0],-7.4375,max(1,6-less_digits),str(conic))

      A =  ca.DM([[1, 1],[-1, 2],[2, 1]])
      LBA = ca.DM([2,-inf,-inf])
      UBA = ca.DM([2, inf, inf])

      LBX = ca.DM([-inf]*2)
      UBX = ca.DM([inf]*2)


      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],0.4,max(1,4-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],1.6,max(1,4-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],0,max(1,5-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],0,max(1,5-less_digits),str(conic))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([3.2,0,0]),str(conic),digits=max(1,5-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-8.4,max(1,5-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])
  @memory_heavy()
  def test_degenerate_hessian(self):
    self.message("Degenerate hessian")

    H = ca.DM([[1,-1,0],[-1,2,0],[0,0,0]])
    H = ca.sparsify(H)
    G = ca.DM([-2,-6,1])
    A =  ca.DM([[1, 1,1]])




    LBA = ca.DM([0.5])
    UBA = ca.DM([0.5])

    LBX = ca.DM([-10])
    UBX = ca.DM([10])

    for conic, qp_options, aux_options in conics:
      if "qrqp" in conic: continue
      if not aux_options["quadratic"]: continue
      qp_options["dump_in"] = True
      if 'qcqp' in str(conic): continue
      print("test_degenerate_hessian",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([5.5,5,-10]),str(conic),digits=max(1,4-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,0,-2.5]),str(conic),digits=max(1,4-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([1.5]),str(conic),digits=max(1,4-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-38.375,max(1,5-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_no_inequality(self):
    self.message("No inequalities present")
    H = ca.DM([[1,-1],[-1,2]])
    G = ca.DM([-2,-6])
    A =  ca.DM([[1, 1]])




    LBA = ca.DM([0.5])
    UBA = ca.DM([0.5])

    LBX = ca.DM([-10])
    UBX = ca.DM([10])


    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_no_inequality",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.assertAlmostEqual(solver_out["x"][0],-0.5,max(1,6-less_digits),str(conic))
      self.assertAlmostEqual(solver_out["x"][1],1,max(1,6-less_digits),str(conic))

      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][0],0,max(1,6-less_digits),str(conic))
      if aux_options["dual"]: self.assertAlmostEqual(solver_out["lam_x"][1],0,max(1,6-less_digits),str(conic))


      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([3.5]),str(conic),digits=max(1,6-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-3.375,max(1,6-less_digits),str(conic))

  def test_no_A(self):
    self.message("No A present")
    H = ca.DM([[1,-1],[-1,2]])
    G = ca.DM([-2,-6])
    A =  ca.DM(0,2)

    LBA = ca.DM(0,1)
    UBA = ca.DM(0,1)

    LBX = ca.DM([-10])
    UBX = ca.DM([10])



    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_no_A",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([10,8]),str(conic),digits=max(1,3-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,0]),str(conic),digits=max(1,4-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([]),str(conic),digits=max(1,5-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-34,max(1,5-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  def test_standard_form(self):
    H = ca.DM([[1,-1],[-1,2]])
    G = ca.DM([-2,-6])
    A =  ca.DM([1,1]).T

    LBA = ca.DM([-inf])
    UBA = ca.DM([1])

    LBX = ca.DM([-10])
    UBX = ca.DM([10])

    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_standard_form",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)


      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([-0.2,1.2]),str(conic),digits=max(1,3-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,0]),str(conic),digits=max(1,4-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([3.4]),str(conic),digits=max(1,5-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],-5.1,max(1,5-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  @memory_heavy()
  def test_badscaling(self):
    #return
    self.message("Badly scaled problem")
    N = 50
    H = c.diag(list(range(1,N+1)))
    x0 = ca.DM(list(range(N)))

    G = -1.0*(H @ x0)

    A =  ca.DM(0,N)

    LBX = ca.DM([-1000]*N)
    UBX = ca.DM([1000]*N)

    for conic, qp_options, aux_options in conics:
      print(conic,qp_options)
      if not aux_options["quadratic"]: continue
      if 'worhp' in str(conic): # works but occasionaly throws segfaults, ulimit on travis?
        continue
      if 'superscs' in str(conic):
        continue
      print("test_badscaling",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],x0,str(conic)+str(qp_options),digits=max(1,2-less_digits))
      self.assertAlmostEqual(solver_out["cost"][0],-0.5*ca.mtimes([x0.T,H,x0]),max(1,3-less_digits),str(conic))
      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM.zeros(N,1),str(conic),digits=max(1,4-less_digits))

  def test_redundant(self):
    self.message("Redundant constraints")

    H = ca.DM([[1,-1,0],[-1,2,0],[0,0,0]])
    G = ca.DM([-2,-6,1])
    a = ca.DM([1,0,1])
    a_ = ca.DM([0,1,-2])

    for w0,w1 in [(0,2),(1,1),(0.1,0.6)]:

      A =  ca.vertcat(*[a.T,a_.T,(w0*a+w1*a_).T])

      LBA = ca.DM([0,0,0])
      UBA = ca.DM([0.5,0.3,w0*0.5+w1*0.3])

      LBX = ca.DM([-10])
      UBX = ca.DM([10])

      options = {"mutol": 1e-12, "artol": 1e-12, "tol":1e-12}

      for conic, qp_options, aux_options in conics:
        if not aux_options["quadratic"]: continue
        if 'qcqp' in str(conic): continue
        print("test_redundant",conic,qp_options)
        solver = ca.conic("qpsol",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

        try:
          less_digits=aux_options["less_digits"]
        except:
          less_digits=0

        solver_in = {}
        solver_in["h"]=H
        solver_in["g"]=G
        solver_in["a"]=A
        solver_in["lbx"]=LBX
        solver_in["ubx"]=UBX
        solver_in["lba"]=LBA
        solver_in["uba"]=UBA
        solver_out = solver(**solver_in)

        self.checkarray(solver_out["x"],ca.DM([-0.19230768069,1.6846153915,0.692307690769276]),str(conic),digits=max(1,6-less_digits))
        self.assertAlmostEqual(solver_out["cost"][0],-5.850384678537,max(1,5-less_digits),str(conic))
        if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,0,0]),str(conic),digits=max(1,6-less_digits))
        if aux_options["dual"]: self.checkarray(A.T @ solver_out["lam_a"],ca.DM([3.876923073076,2.4384615365384965,-1]),str(conic),digits=max(1,6-less_digits))

  def test_linear(self):
    H = ca.DM(2,2)
    A = ca.DM([ [-1,1],[1,1],[1,-2]])
    LBA = ca.DM([ -inf, 2, -inf ])
    UBA = ca.DM([ 1, inf, 4 ])
    LBX = ca.DM([ -inf, 0 ])
    UBX = ca.DM([ inf, inf ])
    G = ca.DM([ 2, 1 ])


    for conic, qp_options, aux_options in conics:
      if 'qcqp' in str(conic): continue
      print("test_linear",conic,qp_options)
      solver = ca.conic("mysolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      # Known bug #3038
      if conic=="superscs" and platform.system()=="Darwin":
        pass
      else:
        self.check_serialize(solver,solver_in)
      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([0.5,1.5]),str(conic),digits=max(1,5-less_digits))
      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,0]),str(conic),digits=max(1,5-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([0.5,-1.5,0]),str(conic),digits=max(1,5-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],2.5,max(1,5-less_digits),str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])


  def test_linear2(self):
    H = ca.DM(2,2)
    A = ca.DM([[-1,1],[1,1],[1,-2]])
    LBA = ca.DM([ -inf, 2, -inf ])
    UBA = ca.DM([ 1, inf, 4 ])
    LBX = ca.DM([ -inf, 3 ])
    UBX = ca.DM([ inf, 3 ])
    G = ca.DM([ 2.0, 1.0 ])


    for conic, qp_options, aux_options in conics:
      if 'qcqp' in str(conic): continue
      if 'nlp' in str(conic): continue
      print("test_linear2",conic,qp_options)
      solver = ca.conic("msyolver",conic,{'h':H.sparsity(),'a':A.sparsity()},qp_options)

      try:
        less_digits=aux_options["less_digits"]
      except:
        less_digits=0

      solver_in = {}
      solver_in["h"]=H
      solver_in["g"]=G
      solver_in["a"]=A
      solver_in["lbx"]=LBX
      solver_in["ubx"]=UBX
      solver_in["lba"]=LBA
      solver_in["uba"]=UBA

      solver_out = solver(**solver_in)

      self.checkarray(solver_out["x"],ca.DM([2,3]),str(conic),digits=max(1,5-less_digits))
      if aux_options["dual"]: self.checkarray(solver_out["lam_x"],ca.DM([0,-3]),str(conic),digits=max(1,5-less_digits))

      if aux_options["dual"]: self.checkarray(solver_out["lam_a"],ca.DM([2,0,0]),str(conic),digits=max(1,5-less_digits))

      self.assertAlmostEqual(solver_out["cost"][0],7,max(1,5-less_digits),str(conic))

  def test_overconstrained(self):
    x=ca.SX.sym("x")
    qp={'x':x, 'f':(x-1)**2, 'g':ca.vertcat(*[x,x,x])}

    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      print("test_overconstrained",conic,qp_options)
      d= dict(qp_options)
      solver = ca.qpsol("mysolver", conic, qp, d)
      solver_in = {}
      solver_in["lbx"]=[-10]
      solver_in["ubx"]=[10]
      solver_in["lbg"]=[-10, -10, -10]
      solver_in["ubg"]=[10, 10, 10]
      solver_in["x0"]=[0]
      solver_out = solver(**solver_in)
      self.assertAlmostEqual(solver_out["f"][0],0,9,str(conic) )
      self.assertAlmostEqual(solver_out["x"][0],1,5,str(conic))

      if aux_options["codegen"]:
        self.check_codegen(solver,solver_in,**aux_options["codegen"])

  @requires_conic("qrqp")
  def test_qrqp_prints(self):
    x = ca.MX.sym("x")
    qp = {"x":x,"f":(x-1)**2}
    solver = ca.qpsol("solver","qrqp",qp)
    with self.assertOutput(["last_tau","Converged"],[]):
        solver()
    if args.run_slow:
        cg = self.check_codegen(solver,{},std="c99",opts={})
        F = cg["F"]
        with self.assertOutput([],["last_tau","Converged"]): # By default, don't print
            F()
        cg = self.check_codegen(solver,{},std="c99",opts={"verbose_runtime":True})
        F = cg["F"]
        #with self.assertOutput(["last_tau","Converged"],[]): # Printing, but not captured by python stdout
        #    F()
    
    

  @requires_conic("qrqp")
  def test_qrqp_warmstart_lam_x0(self):
    # A multiplier guess whose step changes its sign: one more breakpoint than constraints
    x = ca.MX.sym("x")
    solver = ca.qpsol("solver","qrqp",{"x":x,"f":(x-1.2)**2},{"print_iter":False,"print_header":False,"print_info":False})
    self.checkarray(solver(x0=1.2,lbx=0.88,ubx=1.37,lam_x0=0.3)["x"],ca.DM(1.2))

  @requires_conic("qpoases")
  @requires_conic("qrqp")
  def test_qpoases_options(self):
    H = ca.DM([[4,1,0],[1,2,0.5],[0,0.5,3]])
    A = ca.DM([[1,1,1],[1,-1,0]])
    qp = {"h": H.sparsity(), "a": A.sparsity()}
    arg = dict(h=H, a=A, g=ca.DM([1,-2,0.5]), lba=[-1,-ca.inf], uba=[0.5,0.2], lbx=-2, ubx=[2,0.3,2])
    ref = ca.conic("solver", "qrqp", qp, {"print_iter": False, "print_header": False})(**arg)
    all_opts = {"enableFarBounds": True, "enableFlippingBounds": True, "enableRegularisation": True,
      "enableFullLITests": True, "enableNZCTests": True, "enableDriftCorrection": 1,
      "enableCholeskyRefactorisation": 1, "enableEqualities": True, "terminationTolerance": 1e-12,
      "boundTolerance": 1e-10, "boundRelaxation": 1e4, "epsNum": -1e-15, "epsDen": 1e-15,
      "maxPrimalJump": 1e8, "maxDualJump": 1e8, "initialRamping": 0.5, "finalRamping": 1.0,
      "initialFarBounds": 1e6, "growFarBounds": 1e3, "initialStatusBounds": "lower", "epsFlipping": 1e-15,
      "numRegularisationSteps": 1, "epsRegularisation": 1e-15, "numRefinementSteps": 1, "epsIterRef": 1e-14,
      "epsLITests": 1e-12, "epsNZCTests": 3e-11, "enableInertiaCorrection": True, "enableRamping": True,
      "nWSR": 100, "CPUtime": 10.0}
    variants = [{}, {"sparse": True}, {"schur": True, "linsol_plugin": "ldl"}, all_opts]
    variants += [{"hessian_type": h} for h in ["unknown", "posdef", "semidef", "indef"]]
    variants += [{"initialStatusBounds": s} for s in ["inactive", "upper"]]
    variants += [{"printLevel": p} for p in ["tabular", "low", "medium", "high", "debug_iter"]]
    for opts in variants:
      solver = ca.conic("solver", "qpoases", qp, dict({"printLevel": "none"}, **opts))
      with capture_stdout():
        for i in range(2):
          sol = solver(**arg)
          self.checkarray(sol["x"], ref["x"], digits=10)
          self.checkarray(sol["lam_a"], ref["lam_a"], digits=10)
          self.checkarray(sol["lam_x"], ref["lam_x"], digits=10)
      self.assertEqual(solver.stats()["return_status"], "Successful return.")
      solver = ca.Function.deserialize(solver.serialize())
      self.checkarray(solver(**arg)["x"], ref["x"], digits=10)
    solver = ca.conic("solver", "qpoases", qp, {"printLevel": "none", "nWSR": 1, "error_on_fail": False})
    solver(**arg)
    self.assertFalse(solver.stats()["success"])
    self.assertEqual(solver.stats()["return_status"], "Maximum number of working set recalculations performed.")
    with self.assertInException("Unknown Hessian type"):
      ca.conic("solver", "qpoases", qp, {"hessian_type": "foo"})
    with self.assertInException("No such qpOASES::SubjectToStatus"):
      ca.conic("solver", "qpoases", qp, {"initialStatusBounds": "foo"})
    for st in ["infeasible_lower", "infeasible_upper", "undefined"]:
      solver = ca.conic("solver", "qpoases", qp, {"initialStatusBounds": st, "printLevel": "none", "error_on_fail": False})
      solver = ca.Function.deserialize(solver.serialize())
      solver(**arg)
      self.assertFalse(solver.stats()["success"])
    with self.assertInException("With no linear constraints, qpOASES fails in sparse mode"):
      ca.conic("solver", "qpoases", {"h": H.sparsity()}, {"sparse": True})
    for H, ht in [(ca.DM.zeros(3, 3), "zero"), (ca.DM.eye(3), "identity")]:
      qp = {"h": H.sparsity(), "a": A.sparsity()}
      arg["h"] = H
      ref = ca.conic("solver", "ipqp", qp, {"print_iter": False, "print_header": False, "print_info": False})(**arg)
      for opts in [{}, {"max_schur": 10, "schur": True}]:
        sol = ca.conic("solver", "qpoases", qp, dict(opts, hessian_type=ht, printLevel="none"))(**arg)
        self.checkarray(sol["x"], ref["x"], digits=7)

  @requires_conic("hpipm")
  @requires_conic("qpoases")
  def test_hpipm(self):

    inf = 100
    T = 10. # Time horizon
    N = 4 # number of control intervals

    # Declare model variables
    x1 = ca.MX.sym('x1')
    x2 = ca.MX.sym('x2')
    x = ca.vertcat(x1, x2)
    u = ca.MX.sym('u')

    # Model equations
    xdot = ca.vertcat(0.6*x1 - 1.11*x2 + 0.3*u-0.03, 0.7*x1+0.01)

    # Objective term
    L = x1**2 + 3*x2**2 + 7*u**2 -0.4*x1*x2-0.3*x1*u+u -x1-2*x2

    # Fixed step Runge-Kutta 4 integrator
    F = ca.Function('F', [x, u], [x+xdot, L])

    J = jacobian_old(F, 0, 0)
    # Start with an empty NLP
    w=[]
    w0 = []
    lbw = []
    ubw = []
    J = 0
    g=[]
    lbg = []
    ubg = []

    Xs = ca.SX.sym('X', 2, 1, N+1)
    Us = ca.SX.sym('U', 1, 1, N+1)

    for k in range(N):

        w += [Xs[k]]

        if k==0:
          lbw += [-inf, 1]
          ubw += [inf, 1]
          w0 += [0.3, 0.7]
        elif k==2:
          lbw += [0, -inf]
          ubw += [0, inf]
          w0 += [0, 0.3]
        else:
          lbw += [-inf, -inf]
          ubw += [  inf,  inf]
          w0  += [0, 1]

        w += [Us[k]]
        lbw += [-inf]
        ubw += [inf]
        w0  += [0]

        xplus, l = F(Xs[k],Us[k])
        J+= l
        # Add equality constraint
        g   += [+3*(xplus-Xs[k+1])]
        lbg += [0, 0]
        ubg += [0, 0]
        g   += [0.1*Xs[k][1]-0.05*Us[k]]
        lbg += [-0.5*k-0.1]
        ubg += [2]
    g   += [0.1*Xs[-1][1]]
    lbg += [0.1]
    ubg += [2]

    J+= Xs[-1].T @ Xs[-1]

    w += [Xs[-1]]
    lbw += [-inf, -inf]
    ubw += [  inf,  inf]
    w0  += [0, 1]

    # Create an NLP solver
    prob = {'f': J, 'x': ca.vertcat(*w), 'g': ca.vertcat(*g)}


    J = ca.Function("J",[prob["x"]],[ca.jacobian(prob["g"],prob["x"])])
    J(w0).print_dense()


    solver_ref = ca.qpsol('solver', 'qpoases', prob)
    options = {"hpipm":{"iter_max":100,"res_g_max":1e-10,"res_b_max":1e-10,"res_d_max":1e-10,"res_m_max":1e-10},"dump_in":True}
    solver = ca.qpsol('solver', 'hpipm', prob,options)

    #solver = qpsol('solver', 'hpipm', prob,{"N":N,"nx":[2]*(N+1),"nu":[1]*N,"ng":[1]*(N+1),"tol":1e-12,"mu0":2,"max_iter":20})

    sol_ref = solver_ref(x0=w0, lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg)
    sol = solver(x0=w0, lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg)

    self.check_codegen(solver,dict(x0=w0, lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg),std="c99",extralibs=["hpipm","blasfeo"],extra_options=fatrop_flags,digits=10)
    

    self.checkarray(sol_ref["x"], sol["x"])
    self.checkarray(sol_ref["lam_g"], sol["lam_g"],digits=8)
    self.checkarray(sol_ref["lam_x"], sol["lam_x"],digits=8)
    self.checkarray(sol_ref["f"], sol["f"],digits=8)

    solver = ca.nlpsol('solver', 'sqpmethod', prob,{"qpsol": "hpipm", "qpsol_options": options})
    sol = solver(x0=w0, lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg)

    
    self.checkarray(sol_ref["x"], sol["x"])
    self.checkarray(sol_ref["lam_g"], sol["lam_g"],digits=8)
    self.checkarray(sol_ref["lam_x"], sol["lam_x"],digits=8)
    self.checkarray(sol_ref["f"], sol["f"],digits=8)

  @requires_conic("hpipm")
  @requires_conic("qpoases")
  def test_hpipm_timevarying(self):
    def mat(a):
      def fl(a):
        return float(a) if len(a)>0 else 0
      return ca.sparsify(ca.DM([list(map(fl,i.split("\t"))) for i in a.split("\n") if len(i)>0]))
    def vec(a):
      return ca.DM(list(map(float,a.split("\n"))))
    N = 2
    A = """
1	    0.2	  1	-1	0	  0	  0	   0	 0	0	0	0
-0.1	0.4	  0	0	 -1 	0	  0	   0	 0	0	0	0
0.3	  0.2	  0	0	  0 	-1	0	   0	 0	0	0	0
2	    0	  0.3	0	  0 	0	  0	   0	 0	0	0	0
1     1	  0.4	0	  0 	0	  0	   0	 0	0	0	0
0	    0	    1	4	  2	  1	  0.3	 -1	 0	0	0
0	    0 	  3	1	  0	  1	  0.2	 0	-1	0	0
0	    0	    1	1	  1	  1	  1	   0	 0	0	0
0	    0	    0 0	  0  	0 	0	   2	 4	0	-1
0	    0	    0	0	  0  	0	  0	   2	 3	1	0
0	    0  	  0	0	  0	  0	  0	   0	 0	0	3"""
    A = """
1	0.2	1	-1	0	0	0	0	0	0	0	0
-0.1	0.4	0	0	-1	0	0	0	0	0	0	0
0.3	0.2	0	0	0	-1	0	0	0	0	0	0
2	0	0.3	0	0	0	0	0	0	0	0	0
1	1	0.4	0	0	0	0	0	0	0	0	0
	0	0	1	4	2	1	0.3	-1	0	0	0
	0	0	3	1	0	1	0.2	0	-1	0	0
	0	0	1	1	1	1	1	0	0	0	0
	0	0	0	0	0	0	0	2	4	0	-1
	0	0	0	0	0	0	0	2	3	1	0
	0	0	0	0	0	0	0	0	0	0	3"""
    A = mat(A)
    nx = [2,3,2,1]
    nu = [1, 2,1]
    ng = [2, 1, 1, 1]
    N = 3
    H = """7	0	0.2	0	0	0	0	0	0	0	0	0
	7	0.3	0	0	0	0	0	0	0	0	0
0.2	0.3	1	0	0	0	0	0	0	0	0	0
	0	0	3	0	0	0	1	0	0	0	0
	0	0	0	2	0.1	0	0.7	0	0	0	0
	0	0	0	0.1	1	0	1	0	0	0	0
	0	0	0	0	0	1	0.1	0	0	0	0
	0	0	1	0.7	1	0.1	2	0	0	0	0
	0	0	0	0	0	0	0	6	0	1	0
	0	0	0	0	0	0	0	0	6	0	0
	0	0	0	0	0	0	0	1	0	4	0
	0	0	0	0	0	0	0	0	0	0	9
"""

    H = mat(H)
    options = {"hpipm":{"iter_max":100,"res_g_max":1e-10,"res_b_max":1e-10,"res_d_max":1e-10,"res_m_max":1e-10}}
    #solver = conic('solver', 'hpipm', {"a": A.sparsity(), "h": H.sparsity()},{"N":N,"nx":nx,"nu":nu,"ng":ng,"tol":1e-12,"mu0":2,"max_iter":20})
    solver = ca.conic('solver', 'hpipm', {"a": A.sparsity(), "h": H.sparsity()},options)
    solver_ref = ca.conic('solver', 'qpoases', {"a": A.sparsity(), "h": H.sparsity()})

    g = vec("""1
1
0.2
0.4
1
0.5
0.3
1
0.6
1
1
0.7""")
    lbg = vec("""0
    0
    0
    -2
    -2
    0
    0
    -2
    0
    -2
    -2""")

    ubg = vec("""0
    0
    0
    2
    2
    0
    0
    2
    0
    2
    2""")

    lbx = vec("""0.5
    0.2
    -1
    -1
    -1
    -1
    -1
    -1
    -1
    -1
    -1
    -1""")
    ubx = vec("""0.5
    0.2
    1
    1
    1
    1
    1
    1
    1
    1
    1
    1""")

    sol = solver(a=A,h=H,lba=lbg,uba=ubg,g=g,lbx=lbx,ubx=ubx)
    sol_ref = solver_ref(a=A,h=H,lba=lbg,uba=ubg,g=g,lbx=lbx,ubx=ubx)

    self.checkarray(sol_ref["x"], sol["x"],digits=7)
    self.checkarray(sol_ref["lam_a"], sol["lam_a"],digits=8)
    self.checkarray(sol_ref["lam_x"], sol["lam_x"],digits=8)

    self.check_codegen(solver,dict(a=A,h=H,lba=lbg,uba=ubg,g=g,lbx=lbx,ubx=ubx),std="c99",extralibs=["hpipm","blasfeo"],extra_options=fatrop_flags,digits=9)
    
    solver = ca.conic('solver', 'hpipm', {"a": A.sparsity(), "h": H.sparsity()},options)
    sol = solver(a=A,h=H,lba=lbg,uba=ubg,g=g,lbx=lbx,ubx=ubx,x0=sol["x"],lam_a0=sol["lam_a"],lam_x0=sol["lam_x"])

    self.checkarray(sol_ref["x"], sol["x"],digits=7)
    self.checkarray(sol_ref["lam_a"], sol["lam_a"],digits=8)
    self.checkarray(sol_ref["lam_x"], sol["lam_x"],digits=8)

    # Solve again
    sol2 = solver(a=A,h=H,lba=lbg,uba=ubg,g=g,lbx=lbx,ubx=ubx,x0=sol["x"],lam_a0=sol["lam_a"],lam_x0=sol["lam_x"])

    self.checkarray(sol["x"], sol2["x"])
    
    
    # extralibs=extralibs,extra_options=aux_options["codegen"]   
    print("codegen starts here")   
    self.check_codegen(solver,dict(a=A,h=H,lba=lbg,uba=ubg,g=g,lbx=lbx,ubx=ubx,x0=sol["x"],lam_a0=sol["lam_a"],lam_x0=sol["lam_x"]),std="c99",extralibs=["hpipm","blasfeo"],extra_options=fatrop_flags,digits=9)
        
  @requires_conic("fatrop")
  @requires_nlpsol("fatrop")
  def test_fatrop_after_nlpsol(self):
    # issue #3876: printed through the stream of a destroyed fatrop nlpsol
    x = ca.MX.sym("x")
    solver = ca.nlpsol("solver", "fatrop", {"x": x, "f": (x-5)**2})
    solver()
    del solver
    solver = ca.qpsol("solver", "fatrop", {"x": x, "f": (x-5)**2})
    self.checkarray(solver()["x"], 5, digits=7)

  def fatrop_ocp(self, scale):
    nx = [2, 3, 2, 1]
    nu = [1, 2, 1]
    N = len(nu)
    X = [ca.MX.sym("x%d" % k, n) for k, n in enumerate(nx)]
    U = [ca.MX.sym("u%d" % k, n) for k, n in enumerate(nu)]
    w = []
    lbw = []
    ubw = []
    g = []
    lbg = []
    ubg = []
    f = 0
    for k in range(N):
      A = ca.reshape(ca.sin(ca.DM(range(nx[k+1]*nx[k]))+k), nx[k+1], nx[k])
      B = ca.reshape(ca.cos(ca.DM(range(nx[k+1]*nu[k]))+k), nx[k+1], nu[k])
      w += [X[k], U[k]]
      lbw += ([0.5, 0.2] if k==0 else [-2]*nx[k]) + [-1]*nu[k]
      ubw += ([0.5, 0.2] if k==0 else [2]*nx[k]) + [1]*nu[k]
      g += [scale*(X[k+1]-A @ X[k]-B @ U[k]-0.1*(k+1))]
      lbg += [0]*nx[k+1]
      ubg += [0]*nx[k+1]
      g += [ca.sum1(X[k])-U[k][0]]
      lbg += [-1]
      ubg += [0.6]
      f += ca.sumsqr(X[k])+2*ca.sumsqr(U[k])+ca.sum1(U[k])+0.1*k*X[k][0]*U[k][0]
    w += [X[N]]
    lbw += [-2]*nx[N]
    ubw += [2]*nx[N]
    g += [X[N]]
    lbg += [0.1]
    ubg += [inf]
    f += ca.sumsqr(X[N])
    return {"x": ca.vcat(w), "f": f, "g": ca.vcat(g)}, dict(lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg)

  @requires_conic("fatrop")
  @requires_conic("qpoases")
  def test_fatrop_ocp(self):
    for scale in [1, -3]:
      prob, bounds = self.fatrop_ocp(scale)
      sol_ref = ca.qpsol("solver", "qpoases", prob)(**bounds)
      solver = ca.qpsol("solver", "fatrop", prob, {"structure_detection": "auto"})
      sol = solver(**bounds)
      self.checkarray(sol_ref["x"], sol["x"], digits=7)
      self.checkarray(sol_ref["f"], sol["f"], digits=6)
      self.checkarray(sol_ref["lam_g"], sol["lam_g"], digits=6)
      self.checkarray(sol_ref["lam_x"], sol["lam_x"], digits=6)
      iter_count = solver.stats()["iter_count"]
      self.assertGreater(iter_count, 0)

    solver = ca.qpsol("solver", "fatrop", prob, {"structure_detection": "auto", "error_on_fail": False,
                                                 "fatrop": {"max_iter": 1, "print_level": 0}})
    solver(**bounds)
    self.assertFalse(solver.stats()["success"])
    self.assertLess(solver.stats()["iter_count"], iter_count)

    solver = ca.qpsol("solver", "fatrop", prob, {"fatrop": {"foo": 1}})
    with self.assertInException("Fatrop option not supported: foo"):
      solver(**bounds)

  @requires_nlpsol("ipopt")
  def test_SOCP(self):

    for conic, qp_options, aux_options in conics:
      qp_options["verbose"] = True
      x = ca.MX.sym("x")
      y = ca.MX.sym("y")
      z = ca.MX.sym("z")
      if not aux_options["soc"]: continue
      print("test_SOCP",conic,qp_options)

      #  min  2 x + y
      #
      #    ||  x-5 , y-7 ||_2 <= 4
      #
      #

      h = ca.soc(ca.vertcat(x-5,y-7),4)

      solver = ca.qpsol("msyolver",conic,{'h':h,'x': ca.vertcat(x,y),"f": 2*x+y},qp_options)

      res = solver()

      self.checkarray(res["x"],ca.DM([5-8/ca.sqrt(5),7-4/ca.sqrt(5)]),conic,digits=7)
      self.checkarray(res["f"],10-16/ca.sqrt(5)+7-4/ca.sqrt(5),conic,digits=7)

      self.check_serialize(solver,{})
      if aux_options["codegen"]:
        self.check_codegen(solver,{},**aux_options["codegen"])

      #  min  2 x + y
      #
      #    ||  x , y ||_2 <= ax+4
      #
      #


      a = 1.3

      h = ca.soc(ca.vertcat(x,y),a*x+4)


      solver = ca.nlpsol("mysolver","ipopt",{"f":2*x+y,"x":ca.vertcat(x,y),"g": ca.dot(ca.vertcat(x,y),ca.vertcat(x,y))-(a*x+4)**2})
      res = solver(ubg=0)
      ref =  res["x"]

      solver = ca.qpsol("msyolver",conic,{'h':h,'x': ca.vertcat(x,y),"f": 2*x+y},qp_options)

      res = solver()

      xs = -(8*ca.sqrt(5-a**2)+4*a**3-20*a)/(a**4-6*a**2+5)
      ys = 4*ca.sqrt(5-a**2)/(a**2-5)

      self.checkarray(res["f"],2*xs+ys,conic,digits=5)
      self.checkarray(res["x"],ca.vertcat(xs,ys),conic,digits=4 if conic in ["cplex","gurobi","xpress"] else 5)

      #  min  2 x + y
      #
      #    ||  x-5 , y-7 ||_2 <= 4
      #    ||  x/6 , y/5 ||_2 <= 1
      #

      h = ca.diagcat(ca.soc(ca.vertcat(x-5,y-7),4),ca.soc(ca.vertcat(x/6,y/5),1))

      solver = ca.qpsol("msyolver",conic,{'h':h,'x': ca.vertcat(x,y),"f": 2*x+y},qp_options)

      res = solver()

      self.checkarray(res["x"],ca.DM([1.655450403084473,4.805919456574478]),conic,digits=5)

      h = ca.diagcat(ca.soc(ca.vertcat(-13*x+3*y+5*z-3,-12*x+12*y-6*z-2),-12*x-6*y+5*z-12),ca.soc(ca.vertcat(-3*x+6*y+2*z,1*x+9*y+2*z+3,-1*x-19*y+3*z-42),-3*x+6*y-10*z+27))
      solver = ca.qpsol("msyolver",conic,{'h':h,'x': ca.vertcat(x,y,z),"f": -2*x+1*y+5*z},qp_options)
      try:
          res = solver()
      except:
            print(solver.stats())

      self.checkarray(res["x"],ca.DM([-5.0147928622,-5.766930599,-8.52180472]),conic,digits=4)

      self.assertTrue(solver.stats()["success"])

      # mimic a QP
      x = ca.MX.sym("x",4)

      H = ca.DM([[  2.834044009405148 ,  0.867080384259271 ,  0.396881849048015 ,  0.506784822363357],
         [0.867080384259271 ,  2.184677189537596 ,  0.725076945381028 ,  1.223678163433993],
         [0.396881849048015 ,  0.725076945381028,   2.838389028806589,   0.712607093594686],
         [0.506784822363357  , 1.223678163433993 ,  0.712607093594686 ,  3.340935020356804]])

      x0 = ca.DM([1,2,3,4])
      f = -(x.T @ H @ x0)

      [D,Lt,p] = ca.ldl(H)

      F = ca.sqrt(ca.diag(D)) @ (ca.DM.eye(4)+Lt)

      h = ca.soc(ca.vertcat(ca.sqrt(2)*(F @ x),1-y),1+y)

      solver = ca.qpsol("msyolver",conic,{'x': ca.vertcat(x,y),"f": y+f,"h":h},qp_options)
      res = solver(lbx=ca.vertcat(-inf,-inf,-inf,-inf,1))

      self.checkarray(res["x"][:-1],x0,conic,digits=4)

      # SOCP sparsity, but not SOCP values
      y = ca.MX.sym("y",2)
      h = ca.blockcat([[1+y[0],y[1]],[y[1],2-y[0]]])
      solver = ca.qpsol("mysolver",conic,{'h':h,'x':y,"f": y[1]},qp_options)
      with self.assertInException("not SOCP values"):
        solver()

  def test_SDP(self):

    for conic, qp_options, aux_options in conics:
      if not aux_options.get("sdp", False): continue
      print("test_SDP",conic,qp_options)
      x = ca.MX.sym("x",2)
      t = ca.MX.sym("t")

      #  min  t + 0.3 x0 - 0.2 x1
      #
      #    t I - (A0 + x0 A1 + x1 A2) psd
      #
      A0 = ca.DM([[2,1,0],[1,-1,3],[0,3,1]])
      A1 = ca.DM([[1,0,2],[0,-2,1],[2,1,0]])
      A2 = ca.DM([[0,1,-1],[1,1,0],[-1,0,3]])
      h = t*ca.DM.eye(3)-(A0+x[0]*A1+x[1]*A2)
      f = t+0.3*x[0]-0.2*x[1]
      x_ref = ca.DM([-0.769878,-1.217981,1.429648])

      solver = ca.qpsol("mysolver",conic,{'h':h,'x': ca.vertcat(x,t),"f": f},qp_options)
      res = solver()
      self.checkarray(res["x"],x_ref,conic,digits=5)
      self.checkarray(res["f"],1.442281,conic,digits=5)
      A_sol = A0+res["x"][0]*A1+res["x"][1]*A2
      self.checkarray(max(numpy.linalg.eigvalsh(A_sol.full())),res["x"][2],conic,digits=5)
      self.assertTrue(solver.stats()["success"])

      # Permuted, with additional blocks
      H = ca.MX(5,5)
      H[[0,2,4],[0,2,4]] = h
      H[1,1] = x[0]+1
      H[3,3] = 2-x[1]
      H[1,3] = 0.5
      H[3,1] = 0.5

      solver = ca.qpsol("mysolver",conic,{'h':H,'x': ca.vertcat(x,t),"f": f},qp_options)
      res = solver()
      self.checkarray(res["x"],x_ref,conic,digits=5)

      # Active constraint in the second block
      solver = ca.qpsol("mysolver",conic,{'h':H,'x': ca.vertcat(x,t),"f": t+3*x[0]},qp_options)
      res = solver()
      self.assertTrue(solver.stats()["success"])
      H_sol = ca.evalf(ca.substitute(H,ca.vertcat(x,t),res["x"]))[[1,3],[1,3]]
      self.checkarray(min(numpy.linalg.eigvalsh(H_sol.full())),0,conic,digits=5)

      self.check_serialize(solver,{})
      if aux_options["codegen"]:
        self.check_codegen(solver,{},**aux_options["codegen"])

      if conic!="mosek": continue

      # SOCP sparsity, but not SOCP values
      y = ca.MX.sym("y",2)
      h = ca.blockcat([[1+y[0],y[1]],[y[1],2-y[0]]])
      solver = ca.qpsol("mysolver",conic,{'h':h,'x':y,"f": y[1]},qp_options)
      with self.assertInException("detect_socp"):
        solver()

      opts = {**qp_options, "detect_socp": False}
      solver = ca.qpsol("mysolver",conic,{'h':h,'x':y,"f": y[1]},opts)
      res = solver()
      self.checkarray(res["x"],ca.DM([0.5,-1.5]),conic,digits=5)
      self.check_serialize(solver,{})
      if aux_options["codegen"]:
        self.check_codegen(solver,{},**aux_options["codegen"])

      # SOCP passed as generic psd constraint
      h = ca.soc(ca.vertcat(y[0]-5,y[1]-7),4)
      solver = ca.qpsol("mysolver",conic,{'h':h,'x':y,"f": 2*y[0]+y[1]},opts)
      res = solver()
      self.checkarray(res["x"],ca.DM([5-8/ca.sqrt(5),7-4/ca.sqrt(5)]),conic,digits=5)

  def test_no_success(self):

    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    f = x-y
    for conic, qp_options, aux_options in conics:
      print("test_no_success",conic,qp_options)
      opts = dict(qp_options)
      opts["error_on_fail"] = False
      solver = ca.qpsol("solver",conic,{'x':ca.vertcat(x,y), 'f':f,'g':ca.vertcat(x+1,x-2)},opts)
      solver(x0=0,lbg=0,ubg=0,lbx=[-10,-10],ubx=[10,10])
      self.assertFalse(solver.stats()["success"])

      opts["error_on_fail"] = True
      solver = ca.qpsol("solver",conic,{'x':ca.vertcat(x,y), 'f':f,'g':ca.vertcat(x+1,x-2)},opts)
      with self.assertInException("process"):
        solver(x0=0,lbg=0,ubg=0,lbx=[-10,-10],ubx=[10,10])

  @requires_conic("osqp")
  def test_expand(self):

    x=ca.MX.sym("x")

    qp = {'x':x, 'f':(x-1)}
    solver = ca.qpsol("solver","osqp",qp)

    solver_qp = solver.find_function("solver_qp")
    self.assertTrue(solver_qp.is_a("MXFunction"))
    
    solver = ca.qpsol("solver","osqp",qp,{"expand":True})
    
    solver_qp = solver.find_function("solver_qp")
    self.assertTrue(solver_qp.is_a("SXFunction"))

  @requires_conic("ipqp")
  @requires_conic("qrqp")
  @requires_linsol("lapacklu")
  def test_ipqp_options(self):
    H = ca.DM([[4,1,0],[1,2,0.5],[0,0.5,3]])
    A = ca.DM([[1,1,1],[1,-1,0]])
    qp = {"h": H.sparsity(), "a": A.sparsity()}
    arg = dict(h=H, a=A, g=ca.DM([1,-2,0.5]), lba=[-1,-ca.inf], uba=[0.5,0.2], lbx=-2, ubx=[2,0.3,2])
    ref = ca.conic("solver", "qrqp", qp, {"print_iter": False, "print_header": False})(**arg)
    quiet = {"print_iter": False, "print_header": False, "print_info": False}
    for opts in [{"print_iter": True, "print_header": True, "print_info": True},
                 dict(quiet, max_iter=100, pr_tol=1e-10, du_tol=1e-10, co_tol=1e-10, mu_tol=1e-10),
                 dict(quiet, linear_solver="qr", linear_solver_options={}),
                 dict(quiet, linear_solver="lapacklu"), dict(quiet, verbose=True)]:
      solver = ca.conic("solver", "ipqp", qp, opts)
      with capture_stdout():
        for s in [solver, ca.Function.deserialize(solver.serialize())]:
          sol = s(**arg)
          self.checkarray(sol["x"], ref["x"], digits=8)
          self.checkarray(sol["lam_a"], ref["lam_a"], digits=8)
          self.checkarray(sol["lam_x"], ref["lam_x"], digits=8)
          self.assertEqual(s.stats()["return_status"], "success")
    iters = []
    for tols in [{}, {"co_tol": 1e-1, "mu_tol": 1e-1}, {"co_tol": 1e-1, "mu_tol": 1e-1, "pr_tol": 1e-1, "du_tol": 1e-1},
                 {"co_tol": 1e-1, "mu_tol": 1e-1, "constr_viol_tol": 1e-1, "dual_inf_tol": 1e-1}]:
      solver = ca.conic("solver", "ipqp", qp, dict(quiet, **tols))
      solver(**arg)
      self.assertTrue(solver.stats()["success"])
      iters.append(solver.stats()["iter_count"])
    self.assertTrue(iters[1] > iters[2])
    self.assertEqual(iters[2], iters[3])
    solver = ca.conic("solver", "ipqp", qp, dict(quiet, max_iter=2, error_on_fail=False))
    solver(**arg)
    self.assertEqual(solver.stats()["return_status"], "Maximum number of iterations reached")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_LIMITED")
    self.assertEqual(solver.stats()["iter_count"], 2)

  def test_ipqp_bound_types(self):
    self.message("ipqp with fixed, free and equality bounds")
    H = ca.DM([[4,1,0],[1,2,0.5],[0,0.5,3]])
    A = ca.DM([[1,1,1],[1,-1,0],[0,1,2]])
    qp = {"h": H.sparsity(), "a": A.sparsity()}
    quiet = {"print_iter": False, "print_header": False, "print_info": False}
    base = dict(h=H, a=A, g=ca.DM([1,-2,0.5]), lba=[-1,-ca.inf,-ca.inf], uba=[0.5,0.2,ca.inf], lbx=-2, ubx=[2,0.3,2])
    for arg, opts in [(dict(base, lbx=[-2,0.1,-2], ubx=[2,0.1,2]), {}),
                      (dict(base, lbx=[-ca.inf,-2,-2], ubx=[ca.inf,0.3,2]), {}),
                      (dict(base, lba=[0.5,-ca.inf,-1], uba=[0.5,0.2,1]), {"linear_solver": "qr"}),
                      (dict(base, x0=[1.9,-1.9,0.5], lbx=-2, ubx=2), {})]:
      ref = ca.conic("solver", "qrqp", qp, quiet)(**arg)
      solver = ca.conic("solver", "ipqp", qp, dict(quiet, **opts))
      sol = solver(**arg)
      self.assertEqual(solver.stats()["return_status"], "success")
      self.checkarray(sol["x"], ref["x"], digits=8)
      self.checkarray(sol["lam_a"], ref["lam_a"], digits=8)
      self.checkarray(sol["lam_x"], ref["lam_x"], digits=8)

  @requires_nlpsol("ipopt")
  def test_qrqp_false_convergence(self):
    self.message("qrqp may not report success with a violated active constraint")
    H = ca.DM([[2.9944263415127224, 0, 0.15510335456175206], [0, 3.5129211396238893, -0.4301795148762953],
               [0.15510335456175206, -0.4301795148762953, 0.16253321746004276]])
    A = ca.sparsify(ca.DM([[-1.9199511869184505, 0, -1.816210932219823], [0, -1.3146521741518418, -0.8972527922939801],
                           [-1.5351291128129603, 0, 0], [1.4863565019736626, 0, 0.7380884815139209]]))
    qp = {"h": H.sparsity(), "a": A.sparsity()}
    arg = dict(h=H, a=A, g=[0.2290124920510993, -0.1690760182173529, 1.0600164392621683],
               lbx=[0.9263227416561532, -2.7281924062584135, 0.7391519584794402], ubx=[ca.inf, -1.6529193317168713, 2.411478458122968],
               lba=[-6.332399260661745, -0.24355467359628813, -ca.inf, 2.6757493660371123],
               uba=[-4.313893859051115, ca.inf, -1.6547577006587648, 2.6757493660371123])
    ref = ca.conic("solver", "nlpsol", qp, {"nlpsol": "ipopt", "nlpsol_options": {"print_time": False, "ipopt.print_level": 0, "ipopt.sb": "yes", "ipopt.tol": 1e-12}})(**arg)
    solver = ca.conic("solver", "qrqp", qp, {"print_iter": False, "print_header": False, "print_info": False, "error_on_fail": False})
    sol = solver(**arg)
    if solver.stats()["success"]:
      self.checkarray(sol["x"], ref["x"], digits=6)
      self.checkarray(sol["cost"], ref["cost"], digits=6)

  @requires_conic("ipqp")
  def test_qrqp_drop_for_regularity(self):
    self.message("qrqp drops a dependent constraint with a zero multiplier")
    qp = {"h": ca.Sparsity.dense(2, 2), "a": ca.Sparsity.dense(1, 2)}
    arg = dict(h=2*ca.DM.eye(2), g=[-20, -20], a=ca.DM([[1, 1]]), lbx=[-1.5, -ca.inf], ubx=[1, 4], lba=-10, uba=10)
    quiet = {"print_iter": False, "print_header": False, "print_info": False}
    ref = ca.conic("solver", "ipqp", qp, quiet)(**arg)
    solver = ca.conic("solver", "qrqp", qp, quiet)
    sol = solver(**arg)
    self.assertTrue(solver.stats()["success"])
    self.checkarray(sol["x"], ref["x"], digits=6)
    self.checkarray(sol["lam_x"], ref["lam_x"], digits=6)
    self.checkarray(sol["lam_a"], ref["lam_a"], digits=6)

  @requires_conic("ipqp")
  def test_qrqp_singular_warmstart(self):
    self.message("qrqp leaves a warm start with dependent active constraints")
    qp = {"h": ca.Sparsity.dense(2, 2), "a": ca.Sparsity.dense(2, 2)}
    arg = dict(h=ca.DM([[200.0000000010000440, 200.0000000000000426], [200.0000000000000426, 2604.0000001750127]]),
               g=[-2.9999999999890967, 1.0924594562311540e-11],
               a=ca.DM([[-1, 0.50000000000013056], [-1.0000000000000213, -1]]),
               lba=[-0.56250000000004330, 5.4622972811557702e-14], uba=[ca.inf, ca.inf],
               lbx=[1.0658141036401503e-14, -ca.inf], ubx=[1.0000000000000107, 0.74999999999993472],
               lam_x0=[-15324.000000112501, 0], lam_a0=[-1202.9999999625027, -2406])
    quiet = {"print_iter": False, "print_header": False, "print_info": False}
    ref = ca.conic("solver", "ipqp", qp, quiet)(**arg)
    solver = ca.conic("solver", "qrqp", qp, dict(quiet, error_on_fail=False))
    sol = solver(**arg)
    self.assertTrue(solver.stats()["success"])
    self.checkarray(sol["x"], ref["x"], digits=6)
    self.checkarray(sol["cost"], ref["cost"], digits=6)

  def test_ipqp_single_bound(self):
    self.message("ipqp with a single finite bound")
    qp = {"h": ca.Sparsity.dense(1, 1), "a": ca.Sparsity(0, 1)}
    quiet = {"print_iter": False, "print_header": False, "print_info": False}
    solver = ca.conic("solver", "ipqp", qp, quiet)
    ref = ca.conic("solver", "qrqp", qp, quiet)
    for g, lbx, ubx in [(0.1, -ca.inf, 10), (0.1, -ca.inf, 0), (-0.1, -10, ca.inf), (0.1, -ca.inf, -5)]:
      arg = dict(h=0.1, g=g, lbx=lbx, ubx=ubx)
      sol = solver(**arg)
      self.assertEqual(solver.stats()["return_status"], "success")
      self.checkarray(sol["x"], ref(**arg)["x"], digits=8)
      self.checkarray(sol["lam_x"], ref(**arg)["lam_x"], digits=8)

  @requires_conic("osqp")
  @requires_conic("qrqp")
  def test_osqp_options(self):
    H = ca.DM([[4,1,0],[1,2,0.5],[0,0.5,3]])
    A = ca.DM([[1,1,1],[1,-1,0]])
    qp = {"h": H.sparsity(), "a": A.sparsity()}
    arg = dict(h=H, a=A, g=ca.DM([1,-2,0.5]), lba=[-1,-ca.inf], uba=[0.5,0.2], lbx=-2, ubx=[2,0.3,2])
    ref = ca.conic("solver", "qrqp", qp, {"print_iter": False, "print_header": False})(**arg)
    solver = ca.conic("solver", "osqp", qp, {"warm_start_primal": True, "warm_start_dual": False,
      "osqp": {"rho": 0.1, "sigma": 1e-6, "scaling": 10, "adaptive_rho": True, "adaptive_rho_interval": 0,
               "adaptive_rho_tolerance": 5, "max_iter": 10000, "eps_abs": 1e-9, "eps_rel": 1e-9, "eps_prim_inf": 1e-4,
               "eps_dual_inf": 1e-4, "alpha": 1.6, "delta": 1e-6, "polish": True, "polish_refine_iter": 3,
               "verbose": False, "scaled_termination": False, "check_termination": 25}})
    sol = solver(**arg)
    self.checkarray(sol["x"], ref["x"], digits=8)
    self.checkarray(sol["lam_a"], ref["lam_a"], digits=8)
    self.assertEqual(solver.stats()["return_status"], "solved")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_SUCCESS")
    solver = ca.conic("solver", "osqp", qp, {"osqp": {"verbose": False}, "error_on_fail": False})
    solver(**dict(arg, lba=[1, -ca.inf], uba=[ca.inf, -10]))
    self.assertEqual(solver.stats()["return_status"], "primal infeasible")
    self.assertEqual(solver.stats()["unified_return_status"], "SOLVER_RET_INFEASIBLE")
    if args.run_slow:
      opts = ["-Wno-unused-variable", "-Wno-strict-prototypes"] if os.name != 'nt' else []
      self.check_codegen(solver, arg, std="c99", extralibs=["osqp"], extra_options=opts, digits=8)
    with self.assertInException("OSQP's warm_start option is impure"):
      ca.conic("solver", "osqp", qp, {"osqp": {"warm_start": True}})
    with self.assertInException("Not recognised"):
      ca.conic("solver", "osqp", qp, {"osqp": {"foo": True}})

  @requires_conic("ipqp")
  def test_ipqp_status_init(self):
    # More constraints than variables: uninitialized status and an undersized KKT iw
    H = ca.DM([[1,-1],[-1,2]]); A = ca.DM([[1,1],[-1,2],[2,1]])
    solver = ca.conic("solver","ipqp",{"h":H.sparsity(),"a":A.sparsity()},{"print_iter":False,"print_header":False,"print_info":False})
    res = solver(h=H,g=ca.DM([-2,-6]),a=A,lbx=0,ubx=ca.inf,lba=-ca.inf,uba=ca.DM([2,2,3]))
    self.assertTrue(solver.stats()["success"])
    self.checkarray(res["x"],ca.DM([2./3,4./3]),digits=6)

  @requires_conic("ipqp")
  def test_ipqp_serialize(self):
    H = ca.DM([[1,-1],[-1,2]]); A = ca.DM([[1,1],[-1,2],[2,1]])
    solver_in = dict(h=H,g=ca.DM([-2,-6]),a=A,lbx=0,ubx=ca.inf,lba=-ca.inf,uba=ca.DM([2,2,3]))
    options = {"print_iter":False,"print_header":False,"print_info":False,"error_on_fail":False}
    for opts in [{},{"linear_solver":"qr","linear_solver_options":{"eps":1e-10}},{"max_iter":2}]:
      solver = ca.conic("solver","ipqp",{"h":H.sparsity(),"a":A.sparsity()},{**options,**opts})
      self.check_serialize(solver,solver_in)
      solver2 = ca.Function.deserialize(solver.serialize())
      solver(**solver_in); solver2(**solver_in)
      self.assertEqual(solver2.stats()["return_status"],solver.stats()["return_status"])

  @requires_conic("qrqp")
  def test_conic_api(self):
    self.message("conic free functions and QP structure checks")
    self.assertTrue("active-set" in ca.doc_conic("qrqp"))
    self.assertEqual(ca.conic_in(), ["h", "g", "a", "lba", "uba", "lbx", "ubx", "x0", "lam_x0", "lam_a0", "q", "p"])
    self.assertEqual(ca.conic_out(), ["x", "cost", "lam_a", "lam_x"])
    self.assertEqual(ca.conic_n_in(), 12)
    self.assertEqual(ca.conic_n_out(), 4)
    self.assertTrue("max_iter" in ca.conic_options("qrqp"))
    self.assertEqual(ca.conic_option_type("qrqp", "max_iter"), "OT_INT")
    self.assertTrue("iterations" in ca.conic_option_info("qrqp", "max_iter"))
    solver = ca.conic("solver", "qrqp", {"h": ca.Sparsity.dense(1, 1)}, {"print_header": False, "print_iter": False,
      "solver_version_check": False, "sens_min_lam": 1e-9, "sens_force_equality": True, "sens_linsol": "qr", "sens_linsol_options": {}})
    self.assertEqual(solver.sparsity_in("a").shape, (0, 1))
    sol = solver(h=2, g=-2)
    self.checkarray(sol["x"], 1)
    self.checkarray(sol["cost"], -1)
    with self.assertInException("generateNativeCode not defined for class Qrqp"):
      ca.conic_debug(solver, "conic_debug.txt")
    os.remove("conic_debug.txt")
    with self.assertInException("Unrecognized field in QP structure: foo"):
      ca.conic("solver", "qrqp", {"h": ca.Sparsity.dense(1, 1), "foo": ca.Sparsity.dense(1, 1)})
    x = ca.MX.sym("x")
    with self.assertInException("No such field: foo"):
      ca.qpsol("solver", "qrqp", {"x": x, "f": x**2, "foo": x})

  @requires_conic("highs")
  def test_highs_milp_codegen(self):
    self.message("highs MILP code generation")
    A = ca.DM([[1, 1], [1, -1]])
    qp = {"a": A.sparsity()}
    arg = dict(g=ca.DM([-1, -2]), a=A, lba=-ca.inf, uba=[3.5, 1.5], lbx=0, ubx=10)
    solver = ca.conic("solver", "highs", qp, {"discrete": [True, False], "error_on_fail": False,
      "highs": {"output_flag": False}})
    sol = solver(**arg)
    self.checkarray(sol["x"], ca.DM([0, 3.5]), digits=8)
    if args.run_slow:
      self.check_codegen(solver, arg, std="c99", extralibs=["highs"],
        extra_options=["-Wno-unused-function"] if os.name != 'nt' else [], digits=8)

  def test_qrqp_options(self):
    self.message("qrqp options and linear combination printing")
    H = ca.DM.zeros(3, 3)
    A = ca.DM.zeros(0, 3)
    qp = {"h": H.sparsity(), "a": A.sparsity()}
    arg = dict(h=H, g=ca.DM([1, -1, 2]), a=A, lbx=-1, ubx=ca.DM([1, 2, 3]))
    opts = {"print_lincomb": True, "print_iter": False, "print_header": False,
            "constr_viol_tol": 1e-9, "dual_inf_tol": 1e-9, "min_lam": 1e-12}
    solver = ca.conic("solver", "qrqp", qp, opts)
    with self.assertInAnyOutput("lincomb: 0"):
      sol = solver(**arg)
    self.checkarray(sol["x"], ca.DM([-1, 2, -1]))
    self.checkarray(sol["lam_x"], ca.DM([-1, 1, -2]))
    if args.run_slow:
      self.check_codegen(solver, arg, std="c99", opts={})
    H = ca.DM([[2, 1], [1, 3]])
    qp = {"h": H.sparsity()}
    solver = ca.conic("solver", "qrqp", qp, {"print_iter": False, "print_header": False})
    arg = dict(h=H, g=ca.DM([1, -1]), lbx=[-ca.inf, -1], ubx=[1, ca.inf])
    ref = solver(**arg)
    sol = solver(**dict(arg, lam_x0=[-1, 1]))
    self.checkarray(sol["x"], ref["x"])
    self.checkarray(sol["lam_x"], ref["lam_x"])

  def test_qrqp_iter_count(self):
    H = ca.DM([[1,-1],[-1,2]]); A = ca.DM([[1,1],[-1,2],[2,1]])
    solver = ca.conic("solver","qrqp",{"h":H.sparsity(),"a":A.sparsity()},{"print_iter":False,"print_header":False,"print_info":False})
    solver(h=H,g=ca.DM([-2,-6]),a=A,lbx=0,ubx=ca.inf,lba=-ca.inf,uba=ca.DM([2,2,3]))
    self.assertTrue(solver.stats()["success"])
    self.assertTrue(solver.stats()["iter_count"]>0)

  @requires_conic("proxqp")
  def test_proxqp_mixed_multipliers(self):
    # Equality constraint between inequality constraints
    H = ca.DM.eye(3); A = ca.DM([[1,1,0],[0,1,-1],[1,0,1]])
    for backend in ["sparse","dense"]:
      solver = ca.conic("solver","proxqp",{"h":H.sparsity(),"a":A.sparsity()},{"proxqp":{"eps_abs":1e-11,"backend":backend}})
      res = solver(h=H,g=ca.DM([0,-2,1]),a=A,lba=ca.DM([-ca.inf,-0.5,1.8]),uba=ca.DM([1.5,-0.5,ca.inf]))
      self.checkarray(res["x"],ca.DM([0.7,0.6,1.1]),digits=6)
      self.checkarray(res["lam_a"],ca.DM([0,1.4,-0.7]),digits=6)

  @requires_conic("qrqp")
  def test_sensitivity(self):
    x = ca.MX.sym("x",4)
    p = ca.MX.sym("p",2)
    H = ca.blockcat([[2+p[0],0.5,0,0],[0.5,3,p[1],0],[0,p[1],4,0],[0,0,0,1]])
    f = 0.5*ca.bilin(H,x,x)+ca.dot(ca.vertcat(-5*p[0],2,p[1]-5,1),x)
    g = ca.vertcat(x[0]+p[1]*x[1]+x[2], x[0]-x[2]+x[3], x[1]+p[0]*x[2])
    qp = {"x":x,"p":p,"f":f,"g":g}
    # Active: upper g[0], equality g[1], lower g[2], lower x[1]
    bounds = dict(lbg=ca.vertcat(-inf,p[1]-0.2,0.3+p[0]),ubg=ca.vertcat(p[0]+1,p[1]-0.2,inf),
                  lbx=ca.vertcat(-inf,1.5*p[1],-inf,-inf),ubx=inf)
    pv = [0.7,0.3]

    ref = ca.nlpsol("ref","sqpmethod",qp,{"qpsol":"qrqp","qpsol_options":{"print_iter":False,"print_header":False},
                                          "print_iteration":False,"print_header":False,"print_status":False,
                                          "tol_pr":1e-14,"tol_du":1e-14})
    r = ref(p=p,**bounds)
    R = ca.Function("R",[p],[r["x"],r["f"],r["lam_g"],r["lam_x"]])
    lam_g = R(pv)[2]
    self.assertTrue(lam_g[0]>1e-3 and lam_g[2]<-1e-3 and abs(lam_g[1])>1e-3)
    self.assertTrue(R(pv)[3][1]<-1e-3)

    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"] or not aux_options["dual"]: continue
      if conic in ["nlpsol"]: continue
      print("test_sensitivity",conic,qp_options)
      less_digits = aux_options.get("less_digits",0)
      digits = 7 if conic in ["qrqp","qpoases","daqp","ipqp"] else 4
      solver = ca.qpsol("solver",conic,qp,dict(qp_options,sens_min_lam=1e-6))
      r = solver(p=p,**bounds)
      F = ca.Function("F",[p],[r["x"],r["f"],r["lam_g"],r["lam_x"]])
      self.checkfunction(F,R,inputs=[pv],digits=digits-less_digits)

  def test_sensitivity_equality_zero_multiplier(self):
    # Equality constraint and fixed variable with zero multipliers
    x = ca.MX.sym("x",3)
    p = ca.MX.sym("p")
    qp = {"x":x,"p":p,"f":ca.sumsqr(x-p),"g":x[1]-x[0]}
    R = ca.Function("R",[p],[ca.vertcat(p,p,p)])
    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"] or not aux_options["dual"]: continue
      if conic in ["nlpsol","superscs"]: continue
      print("test_sensitivity_equality_zero_multiplier",conic,qp_options)
      digits = 7 if conic in ["qrqp","qpoases","daqp","ipqp"] else 4
      solver = ca.qpsol("solver",conic,qp,dict(qp_options,sens_min_lam=1e-6,sens_force_equality=True))
      r = solver(p=p,lbg=0,ubg=0,lbx=ca.vertcat(-inf,-inf,p),ubx=ca.vertcat(inf,inf,p))
      F = ca.Function("F",[p],[r["x"]])
      self.checkfunction(F,R,inputs=[0.5],digits=digits-aux_options.get("less_digits",0))

  @requires_conic("daqp")
  def test_daqp_setup_fail(self):
    # Inconsistent equalities: setup_daqp fails after building the LDP
    solver = ca.conic("solver", "daqp", {"h": ca.Sparsity.dense(2, 2), "a": ca.Sparsity.dense(2, 2)},
                   {"error_on_fail": False})
    for i in range(2):
      solver(h=ca.DM.eye(2), g=ca.DM([1, 1]), a=ca.DM([[1, 1], [1, 1]]), lba=ca.DM([1, 2]), uba=ca.DM([1, 2]),
             lbx=-1, ubx=1)
      self.assertFalse(solver.stats()["success"])
      self.assertEqual(solver.stats()["return_status"], -6)

  @requires_conic("qpoases")
  def test_qpoases_sparse_missing_diagonal(self):
    H = ca.DM.triplet([0], [0], ca.DM([1]), 2, 2)
    A = ca.DM([[1, 1]])
    solver = ca.conic("solver", "qpoases", {"h": H.sparsity(), "a": A.sparsity()},
      {"sparse": True, "enableRegularisation": True, "printLevel": "none"})
    res = solver(h=H, g=ca.DM([0, -1]), a=A, lba=1, uba=1, lbx=-10, ubx=10)
    self.checkarray(res["x"], ca.DM([-1, 2]))

  @requires_conic("osqp")
  def test_postpone_expand(self):

    x=ca.MX.sym("x")
    
    J = ca.Function("jac_f", [x, ca.MX(1,1)], [0.5*x], ['x', 'out_r'], ['jac_r_x'],{"always_inline":True})
    f = ca.Function('f', [x], [x**2], ['x'], ['r'], dict(custom_jacobian = J, jac_penalty = 0))
    
    
    qp = {'x':x, 'f':f(x-1)}
    solver = ca.qpsol("solver","osqp",qp,{"print_time":True})
    solver(x0=2)
    solver_qp = solver.find_function("solver_qp")
    self.checkarray(solver_qp(x=2)["H"],0.5)
    self.assertTrue(solver_qp.is_a("MXFunction"))
    
    solver = ca.qpsol("solver","osqp",qp,{"expand":True,"print_time":True})
    solver(x0=2)
    solver_qp = solver.find_function("solver_qp")
    self.checkarray(solver_qp(x=2)["H"],2)
    self.assertTrue(solver_qp.is_a("SXFunction"))
    
    solver = ca.qpsol("solver","osqp",qp,{"print_time":True, "postpone_expand":True})
    solver(x0=2)
    solver_qp = solver.find_function("solver_qp")
    self.checkarray(solver_qp(x=2)["H"],0.5)
    self.assertTrue(solver_qp.is_a("MXFunction"))
    
    solver = ca.qpsol("solver","osqp",qp,{"expand":True,"print_time":True, "postpone_expand":True})
    solver(x0=2)
    solver_qp = solver.find_function("solver_qp")
    self.checkarray(solver_qp(x=2)["H"],0.5)
    self.assertTrue(solver_qp.is_a("SXFunction"))
    
        
@requires_conic("xpress")
class XpressSpecificTests(casadiTestCase):
  """Xpress-specific tests for features not covered by the generic loop."""

  def test_mip_warmstart(self):
    """mip_start=True: warm-start hint accepted, 'User solution' in log."""
    import tempfile, os

    x = ca.MX.sym("x", 3)
    # Binary MILP: minimise -sum(x) s.t. x[0]+x[1]+x[2] <= 2
    # Optimal: any two of the three = 1, cost = -2
    fd, logfile = tempfile.mkstemp(suffix=".log")
    os.close(fd)
    try:
      solver = ca.qpsol("s", "xpress",
                     {"x": x, "f": -ca.sum1(x), "g": x[0] + x[1] + x[2]},
                     {"discrete": [1, 1, 1],
                      "mip_start": True,
                      "log_file": logfile,
                      "xpress": {"OUTPUTLOG": 1}})

      sol = solver(x0=ca.DM([1, 1, 0]), lbx=ca.DM([0, 0, 0]), ubx=ca.DM([1, 1, 1]),
                   lbg=-inf, ubg=2)

      self.assertTrue(solver.stats()["success"], "MIP with mip_start should succeed")
      self.assertAlmostEqual(float(sol["f"]), -2.0, places=6,
                             msg="MILP optimal cost should be -2")

      with open(logfile) as f:
        log = f.read()
      self.assertIn("User solution", log,
                    "Xpress log must contain 'User solution' when mip_start=True")
    finally:
      del solver  # release Xpress log file handle before unlinking
      if os.path.exists(logfile):
        os.unlink(logfile)


  # XPRSiisfirst has an off-by-one heap overflow (libxprs) that corrupts the
  # heap on macOS; compute_iis is opt-in and this test is skipped there.
  @unittest.skipIf(platform.system()=="Darwin", "Xpress XPRSiisfirst corrupts the heap on macOS")
  def test_iis_infeasible_lp(self):
    """IIS rows/cols are returned in get_stats() for an infeasible LP."""
    x = ca.MX.sym("x")
    # Infeasible via constraints: x >= 5 AND -x >= 5 (i.e. x <= -5)
    # Bounds keep x free so CasADi's pre-check passes.
    solver = ca.qpsol("s", "xpress",
                   {"x": x, "f": x, "g": ca.vertcat(x, -x)},
                   {"error_on_fail": False,
                    "compute_iis": True,
                    "xpress": {"OUTPUTLOG": 0}})
    sol = solver(x0=0, lbx=-1e10, ubx=1e10, lbg=ca.DM([5, 5]), ubg=ca.DM([1e10, 1e10]))

    stats = solver.stats()
    self.assertFalse(stats["success"], "Solver should report failure for infeasible LP")
    self.assertIn("iis_rows", stats,
                  "get_stats() must contain 'iis_rows' for infeasible LP")
    self.assertIn("iis_cols", stats,
                  "get_stats() must contain 'iis_cols' for infeasible LP")
    self.assertGreater(len(stats["iis_rows"]), 0,
                       "IIS must identify at least one infeasible row")
    # When no solution is available, x and duals must be NaN (not garbage).
    self.assertTrue(numpy.all(numpy.isnan(numpy.array(sol["x"]).flatten())),
                    "x must be NaN when no primal solution is available")

  @unittest.skipIf(platform.system()=="Darwin", "Xpress XPRSiisfirst corrupts the heap on macOS")
  def test_iis_infeasible_milp(self):
    """IIS is returned in get_stats() for an infeasible MIP."""
    x = ca.MX.sym("x")
    # Binary variable (0/1) with constraint x >= 2 -> infeasible
    solver = ca.qpsol("s", "xpress",
                   {"x": x, "f": x, "g": x},
                   {"discrete": [1],
                    "error_on_fail": False,
                    "compute_iis": True,
                    "xpress": {"OUTPUTLOG": 0}})
    solver(x0=0, lbx=ca.DM([0]), ubx=ca.DM([1]), lbg=2, ubg=1e10)

    stats = solver.stats()
    self.assertFalse(stats["success"])
    self.assertIn("iis_rows", stats)
    self.assertIn("iis_cols", stats)
    self.assertGreater(len(stats["iis_rows"]) + len(stats["iis_cols"]), 0,
                       "IIS must contain at least one row or column")


if __name__ == '__main__':
    unittest.main()
