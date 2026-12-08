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
from helpers import args, casadiTestCase, jacobian_old, memory_heavy, requires_conic, requires_nlpsol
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

  def hpipm_soft_ocp(self):
    """An OCP in HPIPM's layout whose path and terminal constraints are too tight
    to hold; returns the problem, its bounds and the rows of [g; x] to soften"""
    N = 4
    x1 = ca.MX.sym('x1')
    x2 = ca.MX.sym('x2')
    x = ca.vertcat(x1, x2)
    u = ca.MX.sym('u')
    xdot = ca.vertcat(0.6*x1 - 1.11*x2 + 0.3*u-0.03, 0.7*x1+0.01)
    L = x1**2 + 3*x2**2 + 7*u**2 -0.4*x1*x2-0.3*x1*u+u -x1-2*x2
    F = ca.Function('F', [x, u], [x+xdot, L])
    w, lbw, ubw, g, lbg, ubg = [], [], [], [], [], []
    J = 0
    Xs = ca.SX.sym('X', 2, 1, N+1)
    Us = ca.SX.sym('U', 1, 1, N+1)
    for k in range(N):
      w += [Xs[k]]
      if k==0:
        lbw += [-inf, 1]; ubw += [inf, 1]
      elif k==2:
        lbw += [0, -inf]; ubw += [0, inf]
      else:
        lbw += [-inf, -inf]; ubw += [inf, inf]
      w += [Us[k]]
      lbw += [-inf]
      ubw += [0.05 if k==1 else inf]
      xplus, l = F(Xs[k], Us[k])
      J += l
      g += [3*(xplus-Xs[k+1])]; lbg += [0, 0]; ubg += [0, 0]
      g += [0.1*Xs[k][1]-0.05*Us[k]]; lbg += [-0.5*k-0.1]; ubg += [0.02]
    g += [0.1*Xs[-1][1]]; lbg += [0.15]; ubg += [inf]
    J += Xs[-1].T @ Xs[-1]
    w += [Xs[-1]]; lbw += [-inf, -inf]; ubw += [inf, inf]
    prob = {"x": ca.vertcat(*w), "f": J, "g": ca.vertcat(*g)}
    bounds = dict(lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg)
    ng = prob["g"].numel()
    # path rows of g, the terminal row (lower side only: its upper side is
    # infinite), x1 at stage 2 (fixed) and u at stage 1 (upper side only)
    return prob, bounds, [2, 5, 8, 11], 12, ng+6, ng+5

  @requires_conic("hpipm")
  @requires_conic("qpoases")
  def test_hpipm_slacks(self):
    prob, bounds, path, term, x_fixed, u_cap = self.hpipm_soft_ocp()
    n = prob["g"].numel() + prob["x"].numel()
    R, C = [], []
    c = 0
    for r in path[:2]:      # pair: one slack per side
      R += [r, n+r]; C += [c, c+1]; c += 2
    for r in path[2:]:      # sym: one slack on both sides
      R += [r, n+r]; C += [c, c]; c += 1
    R += [term]; C += [c]; c += 1
    R += [x_fixed, n+x_fixed]; C += [c, c+1]; c += 2
    R += [n+u_cap]; C += [c]; c += 1
    S = ca.Sparsity.triplet(2*n, c, R, C)
    s = ca.SX.sym("s", c)
    f_s = ca.dot(ca.DM([1+0.5*j for j in range(c)]), s) + 0.5*ca.sumsqr(s)
    sprob = dict(prob, s=s, f_s=f_s)

    # qpoases on the expanded problem: an active-set reference for HPIPM's native one
    ref = ca.qpsol("ref", "qpoases", sprob, {"S": S, "printLevel": "none"})(**bounds)
    tight = {"iter_max": 100, "res_g_max": 1e-10, "res_b_max": 1e-10,
             "res_d_max": 1e-10, "res_m_max": 1e-10}
    solver = ca.qpsol("solver", "hpipm", sprob, {"S": S, "hpipm": tight})
    sol = solver(**bounds)
    self.assertTrue(solver.stats()["success"])
    for k in ["f", "x", "s", "lam_g", "lam_x", "lam_s"]:
      self.checkarray(sol[k], ref[k], k, digits=8)
    # Interior-point iterates of the compiled code and the VM drift apart ~1e-9
    self.check_codegen(solver, bounds, std="c99", extralibs=["hpipm", "blasfeo"],
                       extra_options=fatrop_flags, digits=8)

    # What HPIPM's soft constraints cannot express
    def make(R, C, ns, f_s=None):
      s = ca.SX.sym("s", ns)
      return ca.qpsol("solver", "hpipm", dict(prob, s=s, f_s=ca.sum1(s) if f_s is None else f_s(s)),
                      {"S": ca.Sparsity.triplet(2*n, ns, R, C), "hpipm": tight})
    with self.assertInException("relaxes more than one row"):
      make([path[0], path[1]], [0, 0], 1)
    with self.assertInException("dynamics constraint"):
      make([0], [0], 1)
    with self.assertInException("relaxed by more than one slack"):
      make([path[0], path[0]], [0, 1], 2)
    with self.assertInException("'hs' must be diagonal"):
      make([path[0], path[1]], [0, 1], 2, lambda s: s[0]*s[1] + ca.sumsqr(s))
    solver = make([path[0], n+path[0]], [0, 1], 2)
    with self.assertInException("'ubs' is finite"):
      solver(ubs=[1, inf], **bounds)
    solver = make([path[0]], [0], 1)
    with self.assertInException("relaxes one side of a row whose other side has a finite bound"):
      solver(**bounds)

  @requires_conic("hpipm")
  @requires_conic("qpoases")
  def test_hpipm_infinite_bounds(self):
    # Infinite bounds used to be kept as +-'inf' (1e8) inequalities, which floor
    # the complementarity residual at 1e8*lam_min: tight tolerances never converged
    N = 4
    x1 = ca.MX.sym('x1')
    x2 = ca.MX.sym('x2')
    x = ca.vertcat(x1, x2)
    u = ca.MX.sym('u')
    xdot = ca.vertcat(0.6*x1 - 1.11*x2 + 0.3*u-0.03, 0.7*x1+0.01)
    L = x1**2 + 3*x2**2 + 7*u**2 -0.4*x1*x2-0.3*x1*u+u -x1-2*x2
    F = ca.Function('F', [x, u], [x+xdot, L])
    w, lbw, ubw, g, lbg, ubg = [], [], [], [], [], []
    J = 0
    Xs = ca.SX.sym('X', 2, 1, N+1)
    Us = ca.SX.sym('U', 1, 1, N+1)
    for k in range(N):
      w += [Xs[k]]
      if k==0:
        lbw += [-inf, 1]; ubw += [inf, 1]
      elif k==2:
        lbw += [0, -inf]; ubw += [0, inf]
      else:
        lbw += [-inf, -inf]; ubw += [inf, inf]
      w += [Us[k]]; lbw += [-inf]; ubw += [inf]
      xplus, l = F(Xs[k], Us[k])
      J += l
      g += [3*(xplus-Xs[k+1])]; lbg += [0, 0]; ubg += [0, 0]
      g += [0.1*Xs[k][1]-0.05*Us[k]]; lbg += [-0.5*k-0.1]; ubg += [2]
    g += [0.1*Xs[-1][1]]; lbg += [0.1]; ubg += [inf]
    J += Xs[-1].T @ Xs[-1]
    w += [Xs[-1]]; lbw += [-inf, -inf]; ubw += [inf, inf]
    prob = {'f': J, 'x': ca.vertcat(*w), 'g': ca.vertcat(*g)}
    bounds = dict(lbx=lbw, ubx=ubw, lbg=lbg, ubg=ubg)

    sol_ref = ca.qpsol('solver', 'qpoases', prob, {"printLevel": "none"})(**bounds)
    options = {"hpipm": {"iter_max": 100, "res_g_max": 1e-10, "res_b_max": 1e-10,
                         "res_d_max": 1e-10, "res_m_max": 1e-10}}
    solver = ca.qpsol('solver', 'hpipm', prob, options)
    sol = solver(**bounds)
    self.assertTrue(solver.stats()["success"])
    self.assertTrue(solver.stats()["iter_count"] < 30)
    for k in ["x", "lam_g", "lam_x", "f"]:
      self.checkarray(sol_ref[k], sol[k], k, digits=8)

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
  def test_ipqp_status_init(self):
    # More constraints than variables: uninitialized status and an undersized KKT iw
    H = ca.DM([[1,-1],[-1,2]]); A = ca.DM([[1,1],[-1,2],[2,1]])
    solver = ca.conic("solver","ipqp",{"h":H.sparsity(),"a":A.sparsity()},{"print_iter":False,"print_header":False,"print_info":False})
    res = solver(h=H,g=ca.DM([-2,-6]),a=A,lbx=0,ubx=ca.inf,lba=-ca.inf,uba=ca.DM([2,2,3]))
    self.assertTrue(solver.stats()["success"])
    self.checkarray(res["x"],ca.DM([2./3,4./3]),digits=6)

  @requires_conic("qrqp")
  def test_qrqp_iter_count(self):
    H = ca.DM([[1,-1],[-1,2]]); A = ca.DM([[1,1],[-1,2],[2,1]])
    solver = ca.conic("solver","qrqp",{"h":H.sparsity(),"a":A.sparsity()},{"print_iter":False,"print_header":False,"print_info":False})
    solver(h=H,g=ca.DM([-2,-6]),a=A,lbx=0,ubx=ca.inf,lba=-ca.inf,uba=ca.DM([2,2,3]))
    self.assertTrue(solver.stats()["success"])
    self.assertTrue(solver.stats()["iter_count"]>0)

  @requires_conic("qrqp")
  def test_qrqp_degenerate(self):
    # Free and duplicated rows: converged at |pr|=3, resp. no search direction
    A = ca.DM([[1,-1,0,0,0],[1,1,0,0,0],[1,1,-1,0,0],[1,2,0,0,0],[1,2,0,-1,0],[1,0,0,0,0],[1,0,0,0,-1]])
    qp1 = dict(h=ca.diag([2,2,0,0,0]),g=ca.DM([-6,-4,2.5,2.5,2.5]),a=A,
               lba=ca.DM([-inf,-inf,-inf,4,-inf,-10,-inf]),uba=ca.DM([2,inf,1,inf,inf,inf,0.5]),
               lbx=ca.DM([-inf,-10,0,0,0]),ubx=ca.DM([inf,10,inf,inf,inf]))
    A = ca.DM([[1,1],[1,-1],[1,2]])
    S_lo = ca.DM([[1,0,0,0,0,0],[0,0,0,0,0,0],[0,0,1,0,0,0],[0,0,0,0,1,0],[0,0,0,0,0,0]])
    S_up = ca.DM([[0,1,0,0,0,0],[0,0,0,0,0,0],[0,0,0,1,0,0],[0,0,0,0,0,1],[0,0,0,0,0,0]])
    I = ca.DM.eye(2)
    qp2 = dict(h=2*ca.DM.eye(8),g=ca.DM([-6,-4]+[0.1]*6),
               a=ca.vertcat(ca.horzcat(A,S_lo[:3,:]),ca.horzcat(A,-S_up[:3,:]),
                            ca.horzcat(I,S_lo[3:,:]),ca.horzcat(I,-S_up[3:,:])),
               lba=ca.DM([-inf,-inf,4]+[-inf]*3+[-10,-10]+[-inf]*2),
               uba=ca.DM([inf]*3+[1,2,inf]+[inf]*2+[0.5,10]),
               lbx=ca.DM([-inf,-inf]+[0]*6),ubx=ca.DM([inf,inf,0.15,0.25,0.35,0.45,0.55,0.65]))
    for args, x_ref, cost_ref in [(qp1, [0.9,1.55,1.45,0,0.4], -3.7625),
                                  (qp2, [-1.15,2.4,0,0.25,0.35,0,0,0], 4.6275)]:
      solver = ca.conic("solver","qrqp",{"h":args["h"].sparsity(),"a":args["a"].sparsity()},
                        {"print_iter":False,"print_header":False})
      res = solver(**args)
      self.assertTrue(solver.stats()["success"])
      self.checkarray(res["x"],ca.DM(x_ref),digits=8)
      self.checkarray(res["cost"],ca.DM(cost_ref),digits=8)
      self.check_codegen(solver,args,std="c99")

  @requires_conic("superscs")
  def test_superscs_small_cost(self):
    # The epigraph variable of 1/2 x'Hx was bounded from below by 1
    opts = {"superscs": {"eps":1e-9,"do_super_scs":1,"verbose":0}}
    H = ca.DM(2)
    solver = ca.conic("solver","superscs",{"h":H.sparsity(),"a":ca.Sparsity(0,1)},opts)
    res = solver(h=H,g=-0.2,lbx=-10,ubx=10)
    self.checkarray(res["x"],ca.DM(0.1),digits=6)
    self.checkarray(res["cost"],ca.DM(-0.01),digits=6)
    H = ca.diag([2,1]); A = ca.DM([[1,0]])
    solver = ca.conic("solver","superscs",{"h":H.sparsity(),"a":A.sparsity()},opts)
    res = solver(h=H,g=ca.DM([-6,1]),a=A,uba=1,lbx=ca.DM([-inf,0]))
    self.checkarray(res["x"],ca.DM([1,0]),digits=6)
    self.checkarray(res["lam_a"],ca.DM(4),digits=6)
    self.checkarray(res["lam_x"],ca.DM([0,-1]),digits=6)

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

  # ---------------------------------------------------------------------
  # Soft constraints (the 'S' option / 'hs', 'gs', 'ubs' / 's', 'lam_s')
  #
  #   lba - S_lo,a s <= A x <= uba + S_up,a s
  #   lbx - S_lo,x s <=   x <= ubx + S_up,x s        0 <= s <= ubs
  #
  # with S = [S_lo; S_up] a 2*(na+nx)-by-ns Sparsity, mirroring nlpsol.
  # The unconstrained optimum of slack_qp() sits at (3, 2). a[0] and the
  # upper bound on x[0] push down on it while a[2] pushes up, so lower AND
  # upper sides end up relaxed once the sides are priced differently. a[1]
  # and the bounds on x[1] stay hard (and inactive, keeping the vertex
  # nondegenerate for the interior-point solvers).
  # ---------------------------------------------------------------------
  def slack_qp(self):
    return {"h": ca.DM([[2, 0], [0, 2]]), "g": ca.DM([-6, -4]),
            "a": ca.DM([[1, 1], [1, -1], [1, 2]]),
            "lba": ca.DM([-inf, -inf, 4.0]), "uba": ca.DM([1.0, 2.0, inf]),
            "lbx": ca.DM([-10, -10]), "ubx": ca.DM([0.5, 10])}

  # The rows of [a; x] that slack_qp() softens: a[0], a[2], x[0]
  slack_rows = [0, 2, 3]

  slack_kinds = ["pair", "sym", "lo", "up",
                 "shared_pair", "shared_sym", "shared_lo", "shared_up"]

  def slack_S(self, kind, n, rows):
    """S = [S_lo; S_up] for 'kind' over 'rows' (indices into [a; x], n = na+nx),
    plus the columns on lower and on upper sides (see nlp.py)"""
    shared = kind.startswith("shared")
    base = kind.replace("shared_", "")
    R, C, lo_cols, up_cols = [], [], [], []
    for k, r in enumerate(rows):
      if base == "pair":
        cl, cu = (0, 1) if shared else (2*k, 2*k+1)
        R += [r, n+r]; C += [cl, cu]
        lo_cols.append(cl); up_cols.append(cu)
      else:
        c = 0 if shared else k
        if base in ("sym", "lo"): R.append(r);   C.append(c); lo_cols.append(c)
        if base in ("sym", "up"): R.append(n+r); C.append(c); up_cols.append(c)
    S = ca.Sparsity.triplet(2*n, max(C)+1, R, C)
    return S, sorted(set(lo_cols)), sorted(set(up_cols))

  def slack_cost(self, name, ns, lo_cols, up_cols):
    """(hs, gs) for
         L1    sum(s)                    L2   s's + 0.1*sum(s)
         wL1   a different weight per column, so a permuted column is visible
         asym  cheap lower sides, expensive upper sides; only for one-sided columns
       or None when the cost does not apply to this layout"""
    if name == "L1": return ca.DM(ns, ns), ca.DM.ones(ns)
    if name == "L2": return 2*ca.DM.eye(ns), 0.1*ca.DM.ones(ns)
    if name == "wL1": return ca.DM(ns, ns), ca.DM([0.4 + 0.3*j for j in range(ns)])
    if name == "asym":
      if set(lo_cols) & set(up_cols): return None
      gs = ca.DM.zeros(ns)
      for j in lo_cols: gs[j] = 0.45
      for j in up_cols: gs[j] = 2.5
      return ca.DM(ns, ns), gs
    raise ValueError(name)

  def slack_cases(self):
    """The factorial: (tag, S, hs, gs, ubs)"""
    qp = self.slack_qp()
    n = qp["a"].size1() + qp["a"].size2()
    for kind in self.slack_kinds:
      S, lo_cols, up_cols = self.slack_S(kind, n, self.slack_rows)
      ns = S.size2()
      for name in ["L1", "L2", "wL1", "asym"]:
        cost = self.slack_cost(name, ns, lo_cols, up_cols)
        if cost is None: continue
        for cap in [None, "finite", "zero"]:
          if cap is not None and name != "L2": continue
          ubs = None
          if cap == "finite": ubs = ca.DM([0.15 + 0.1*j for j in range(ns)])
          if cap == "zero": ubs = ca.DM.zeros(ns)
          tag = "%s/%s%s" % (kind, name, "" if cap is None else "/ubs_"+cap)
          yield tag, S, cost[0], cost[1], ubs

  # The reference relaxes every row, so it is full of redundant rows; an
  # active-set solver like qrqp runs singular on those. HiGHS does not.
  if ca.has_conic("highs"):
    slack_ref_solver = ("highs", {"highs": {"output_flag": False}})
  else:
    slack_ref_solver = ("nlpsol", {"nlpsol": "ipopt", "nlpsol_options": {"print_time": False,
                        "ipopt": {"print_level": 0, "sb": "yes", "tol": 1e-14,
                                  "bound_relax_factor": 0}}})

  def slack_reference(self, qp, S, hs, gs, ubs):
    """Hand-augmented reference. Every row is relaxed here, the empty rows of S
    reproducing the original bound, so agreement is not an artefact of a shared
    layout with the internal de-sugaring."""
    A = qp["a"]
    na, nx = A.shape
    n, ns = na+nx, S.size2()
    Sd = ca.DM.ones(S)
    S_lo, S_up = Sd[:n, :], Sd[n:, :]
    I, Z = ca.DM.eye(nx), ca.DM(na, nx)
    Aaug = ca.vertcat(ca.horzcat(A, S_lo[:na, :]), ca.horzcat(A, -S_up[:na, :]),
                      ca.horzcat(I, S_lo[na:, :]), ca.horzcat(I, -S_up[na:, :]))
    lba = ca.vertcat(qp["lba"], -inf*ca.DM.ones(na), qp["lbx"], -inf*ca.DM.ones(nx))
    uba = ca.vertcat(inf*ca.DM.ones(na), qp["uba"], inf*ca.DM.ones(nx), qp["ubx"])
    if ubs is None: ubs = inf*ca.DM.ones(ns)
    H = ca.diagcat(qp["h"], hs)
    RefSolver, ref_options = self.slack_ref_solver
    solver = ca.conic("reference", RefSolver, {"h": H.sparsity(), "a": Aaug.sparsity()},
                      ref_options)
    r = solver(h=H, g=ca.vertcat(qp["g"], gs), a=Aaug, lba=lba, uba=uba,
               lbx=ca.vertcat(-inf*ca.DM.ones(nx), ca.DM.zeros(ns)),
               ubx=ca.vertcat(inf*ca.DM.ones(nx), ubs))
    self.assertTrue(solver.stats()["success"])
    z, lamZ, lamA = r["x"], r["lam_x"], r["lam_a"]
    return {"cost": r["cost"], "x": z[:nx], "s": z[nx:], "lam_s": lamZ[nx:],
            "lam_a": lamA[:na] + lamA[na:2*na],
            "lam_x": lamZ[:nx] + lamA[2*na:2*na+nx] + lamA[2*na+nx:]}

  def slack_check(self, sol, ref, aux_options, tag, digits=5):
    for k in ["x", "cost"]:
      self.checkarray(sol[k], ref[k], tag + ": " + k, digits=digits)
    # A shared or capped budget need not be unique in s; the objective is
    if aux_options["dual"]:
      for k in ["lam_a", "lam_x", "lam_s"]:
        self.checkarray(sol[k], ref[k], tag + ": " + k, digits=digits)

  def test_slacks(self):
    qp = self.slack_qp()
    for conic, qp_options, aux_options in conics:
      if not aux_options["quadratic"]: continue
      self.message("test_slacks: " + conic)
      # Mapping mistakes show up at O(0.1); interior-point solvers reach ~1e-6
      digits = max(1, 4-aux_options.get("less_digits", 0))
      for tag, S, hs, gs, ubs in self.slack_cases():
        # qrqp cycles between enforcing and dropping a dependent constraint
        if conic == "qrqp" and tag == "up/L2/ubs_finite": continue
        # daqp needs a positive definite Hessian; linearly priced slacks make it singular
        if conic == "daqp" and hs.nnz()==0: continue
        ref = self.slack_reference(qp, S, hs, gs, ubs)
        opts = dict(qp_options)
        opts["S"] = S
        solver = ca.conic("solver", conic,
                          {"h": qp["h"].sparsity(), "a": qp["a"].sparsity(),
                           "hs": hs.sparsity()}, opts)
        args = dict(qp, hs=hs, gs=gs)
        if ubs is not None: args["ubs"] = ubs
        sol = solver(**args)
        self.assertTrue(solver.stats()["success"], conic + " " + tag)
        self.slack_check(sol, ref, aux_options, conic + " " + tag, digits)
        if tag in ["pair/L2/ubs_finite", "shared_sym/L1"]:
          if aux_options["codegen"]:
            self.check_codegen(solver, args, **aux_options["codegen"])
          # A fresh instance: some plugins hot-start from the previous call
          solver = ca.conic("solver", conic, {"h": qp["h"].sparsity(), "a": qp["a"].sparsity(),
                            "hs": hs.sparsity()}, opts)
          self.check_serialize(solver, args)

  def test_slacks_guesses(self):
    # A warm start through x0/s0/lam_*0 must not change the solution
    qp = self.slack_qp()
    S, lo_cols, up_cols = self.slack_S("pair", 5, self.slack_rows)
    hs, gs = self.slack_cost("L2", S.size2(), lo_cols, up_cols)
    solver = ca.conic("solver", "qrqp", {"h": qp["h"].sparsity(), "a": qp["a"].sparsity(),
                      "hs": hs.sparsity()}, {"S": S, "print_iter": False, "print_header": False})
    sol = solver(hs=hs, gs=gs, **qp)
    sol2 = solver(hs=hs, gs=gs, x0=sol["x"], s0=sol["s"], lam_x0=sol["lam_x"],
                  lam_a0=sol["lam_a"], lam_s0=sol["lam_s"], **qp)
    for k in ["x", "s", "cost", "lam_x", "lam_a", "lam_s"]:
      self.checkarray(sol2[k], sol[k], k, digits=10)
    self.check_codegen(solver, dict(qp, hs=hs, gs=gs, x0=sol["x"], s0=sol["s"],
                                    lam_x0=sol["lam_x"], lam_a0=sol["lam_a"],
                                    lam_s0=sol["lam_s"]), std="c99")

  def test_slacks_qpsol(self):
    # The symbolic front-end: 's', 'f_s' and option 'S', as for nlpsol
    qp = self.slack_qp()
    S, lo_cols, up_cols = self.slack_S("pair", 5, self.slack_rows)
    ns = S.size2()
    hs, gs = self.slack_cost("L2", ns, lo_cols, up_cols)
    x = ca.MX.sym("x", 2)
    s = ca.MX.sym("s", ns)
    p = ca.MX.sym("p")
    f = 0.5*ca.bilin(qp["h"], x, x) + ca.dot(qp["g"], x)
    f_s = p*(0.5*ca.bilin(hs, s, s) + ca.dot(gs, s)) + 7
    ref = self.slack_reference(qp, S, 2*hs, 2*gs, None)
    for expand in [False, True]:
      for conic in ["qrqp", "highs"]:
        if not ca.has_conic(conic): continue
        solver = ca.qpsol("solver", conic, {"x": x, "p": p, "s": s, "f": f, "f_s": f_s,
                          "g": ca.mtimes(qp["a"], x)},
                          {"S": S, "expand": expand, "print_time": False})
        self.assertEqual(solver.name_in(), ca.nlpsol_in())
        self.assertEqual(solver.name_out(), ca.nlpsol_out())
        args = dict(p=2, lbx=qp["lbx"], ubx=qp["ubx"], lbg=qp["lba"], ubg=qp["uba"])
        sol = solver(**args)
        digits = 6
        self.checkarray(sol["x"], ref["x"], conic, digits=digits)
        self.checkarray(sol["s"], ref["s"], conic, digits=digits)
        self.checkarray(sol["f"], ref["cost"] + 7, conic, digits=digits)
        self.checkarray(sol["lam_g"], ref["lam_a"], conic, digits=digits)
        self.checkarray(sol["lam_x"], ref["lam_x"], conic, digits=digits)
        self.checkarray(sol["lam_s"], ref["lam_s"], conic, digits=digits)
        if conic == "qrqp": self.check_codegen(solver, args, std="c99")

  def test_slacks_options(self):
    qp = self.slack_qp()
    S, lo_cols, up_cols = self.slack_S("pair", 5, self.slack_rows)
    ns = S.size2()
    hs, gs = self.slack_cost("L2", ns, lo_cols, up_cols)
    st = {"h": qp["h"].sparsity(), "a": qp["a"].sparsity(), "hs": hs.sparsity()}
    ref = self.slack_reference(qp, S, hs, gs, None)

    # 'equality' refers to the user's rows; a softened row is never an equality
    solver = ca.conic("solver", "qrqp", st, {"S": S, "equality": [False, True, False],
                      "print_iter": False, "print_header": False})
    self.checkarray(solver(hs=hs, gs=gs, **qp)["x"], ref["x"], digits=6)

    # 'discrete' refers to the user's variables; the slacks stay continuous
    for conic, qp_options, aux_options in conics:
      if not aux_options["discrete"] or not aux_options["quadratic"]: continue
      # No mixed-integer QP
      if conic == "highs": continue
      opts = dict(qp_options)
      opts["S"] = S
      opts["discrete"] = [True, False]
      solver = ca.conic("solver", conic, st, opts)
      sol = solver(hs=hs, gs=gs, **qp)
      self.assertTrue(solver.stats()["success"], conic)
      self.assertAlmostEqual(float(sol["x"][0]), round(float(sol["x"][0])), 6)
      self.assertTrue(float(ca.mmax(sol["s"])) > 0.1, conic)

    # Native mode is only for plugins that declare it
    with self.assertInException("does not handle slacks natively"):
      ca.conic("solver", "qrqp", st, {"S": S, "expand_slacks": False})

    # Slacks in the psd constraints are part of the API, but not supported
    with self.assertInException("not implemented"):
      ca.conic("solver", "qrqp", dict(st, q=ca.Sparsity.dense(4, 2),
               p=ca.Sparsity.dense(2, 2), qs=ca.Sparsity.dense(4, ns)), {"S": S})

    with self.assertInException("Expected option 'S'"):
      ca.conic("solver", "qrqp", st, {"S": ca.Sparsity(9, ns)})

    solver = ca.conic("solver", "qrqp", st, {"S": S})
    with self.assertInException("UBS"):
      solver(hs=hs, gs=gs, ubs=-1, **qp)

    x = ca.MX.sym("x", 2)
    s = ca.MX.sym("s", ns)
    with self.assertInException("'f' must not depend on 's'"):
      ca.qpsol("solver", "qrqp", {"x": x, "s": s, "f": ca.sumsqr(x) + ca.sum1(s)}, {"S": S})
    with self.assertInException("Option 'S' is required"):
      ca.qpsol("solver", "qrqp", {"x": x, "s": s, "f": ca.sumsqr(x), "f_s": ca.sum1(s)})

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
