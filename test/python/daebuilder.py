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


import subprocess
import os
import unittest
from helpers import casadiTestCase, memory_heavy, requires_integrator, requires_modelicaparser, requires_nlpsol, requires_rootfinder
import glob
import re
import gc

# The onnx python package builds test models
try:
  import onnx  # type: ignore
  have_onnx = True
except ImportError:
  have_onnx = False

# The symbolic ONNX import; absent on WITH_ONNX=OFF builds
try:
  have_graph_onnx = ca.has_graphmodel("onnx")
except Exception:
  have_graph_onnx = False

class Daebuildertests(casadiTestCase):

  def test_reference_fmus(self):
    if "ghc-filesystem" not in ca.CasadiMeta.feature_list(): return
    for name in ["VanDerPol2","VanDerPol3"]:
        fmu_file = "../data/" + name + ".fmu"
        if not os.path.exists(fmu_file):
            print("Skipping test_reference_fmus, resource not available")
            return
        dae = ca.DaeBuilder("car",fmu_file)
        dae.disp(True)
        x0 = ca.SX.sym('x0')
        x1 = ca.SX.sym('x1')
        mu = ca.SX.sym("mu")
        
        x = ca.vertcat(x0,x1)
        c = mu
        f = dae.create('f',['x'],['ode'])
        f_ref = ca.Function('f',[x],[ca.vertcat(x1,1 * ((1 - x0 * x0) * x1) - x0)])
        test_point = [ca.vertcat(1.1,1.3)]
        self.checkfunction(f,f_ref,inputs=[ca.vertcat(1.1,1.3)],digits=7)
        self.check_serialize(f,inputs=test_point)

  def test_fmi3_aliases(self):
    # FMI 3.0 <Alias> elements, without a platform-specific FMU binary
    import tempfile
    md = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="3.0" modelName="aliases" instantiationToken="{0}">
  <ModelExchange modelIdentifier="aliases"/>
  <ModelVariables>
    <Float64 name="time" valueReference="0" causality="independent" variability="continuous"/>
    <Float64 name="x" valueReference="1" causality="local" variability="continuous" initial="exact" start="1">
      <Alias name="a.x" description="x in a"/>
      <Alias name="b.x"/>
    </Float64>
    <Float64 name="der(x)" valueReference="2" causality="local" variability="continuous" derivative="1"/>
  </ModelVariables>
  <ModelStructure>
    <ContinuousStateDerivative valueReference="2" dependencies="1"/>
  </ModelStructure>
</fmiModelDescription>
"""
    with tempfile.TemporaryDirectory() as folder:
      with open(os.path.join(folder, "modelDescription.xml"), "w") as f: f.write(md)
      dae = ca.DaeBuilder("aliases", folder)
      self.assertEqual(dae.aliases("x"), ["a.x", "b.x"])
      self.assertEqual(dae.aliases("der(x)"), [])
    dae = ca.DaeBuilder("m")
    dae.add("y")
    self.assertEqual(dae.aliases("y"), [])

  @memory_heavy() # FMU has a memleak
  def test_fmi3_missing_dependencies(self):
    # A ModelStructure element without the 'dependencies' attribute depends on all knowns: time,
    # states, inputs and parameters. With an empty attribute, on none.
    import tempfile
    md = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="3.0" modelName="missing" instantiationToken="{0}">
  <ModelExchange modelIdentifier="missing"/>
  <ModelVariables>
    <Float64 name="time" valueReference="0" causality="independent" variability="continuous"/>
    <Float64 name="x" valueReference="1" causality="local" variability="continuous" initial="exact" start="1"/>
    <Float64 name="der(x)" valueReference="2" causality="local" variability="continuous" derivative="1"/>
    <Float64 name="u" valueReference="3" causality="input" variability="continuous" start="0"/>
    <Float64 name="p" valueReference="4" causality="parameter" variability="tunable" start="2"/>
    <Float64 name="y1" valueReference="5" causality="output" variability="continuous"/>
    <Float64 name="y2" valueReference="6" causality="output" variability="continuous"/>
    <Float64 name="y3" valueReference="7" causality="output" variability="continuous"/>
  </ModelVariables>
  <ModelStructure>
    <Output valueReference="5"/>
    <Output valueReference="6" dependencies=""/>
    <Output valueReference="7" dependencies="3" dependenciesKind="dependent"/>
    <ContinuousStateDerivative valueReference="2"/>
  </ModelStructure>
</fmiModelDescription>
"""
    with tempfile.TemporaryDirectory() as folder:
      with open(os.path.join(folder, "modelDescription.xml"), "w") as f: f.write(md)
      dae = ca.DaeBuilder("missing", folder)
      knowns = ["time", "x", "u", "p"]
      # Missing: all knowns, also for an element that comes before the state derivatives
      self.assertEqual(dae.jac_sparsity(["y1"], knowns).nnz(), 4)
      self.assertEqual(dae.jac_sparsity(["der(x)"], knowns).nnz(), 4)
      # Empty: none
      self.assertEqual(dae.jac_sparsity(["y2"], knowns).nnz(), 0)
      # Given: those listed
      sp = dae.jac_sparsity(["y3"], knowns)
      self.assertEqual((sp.nnz(), sp.get_col()), (1, [2]))

  def test_fmi3_unlisted_unknown_detect_quad(self):
    # A local variable without a ModelStructure element may depend on every known: with it, no
    # state is taken for a quadrature
    import tempfile
    md = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="3.0" modelName="unlisted" instantiationToken="{{0}}">
  <ModelExchange modelIdentifier="unlisted"/>
  <ModelVariables>
    <Float64 name="time" valueReference="0" causality="independent" variability="continuous"/>
    <Float64 name="x" valueReference="1" causality="local" variability="continuous" initial="exact" start="1"/>
    <Float64 name="der(x)" valueReference="2" causality="local" variability="continuous" derivative="1"/>
    <Float64 name="q" valueReference="3" causality="local" variability="continuous" initial="exact" start="0"/>
    <Float64 name="der(q)" valueReference="4" causality="local" variability="continuous" derivative="3"/>
    <Float64 name="u" valueReference="5" causality="input" variability="continuous" start="0"/>{local}
  </ModelVariables>
  <ModelStructure>
    <ContinuousStateDerivative valueReference="2" dependencies="1"/>
    <ContinuousStateDerivative valueReference="4" dependencies="5"/>
  </ModelStructure>
</fmiModelDescription>
"""
    local = """
    <Float64 name="w" valueReference="6" causality="local" variability="continuous"/>"""
    for with_local in [False, True]:
      with tempfile.TemporaryDirectory() as folder:
        with open(os.path.join(folder, "modelDescription.xml"), "w") as f:
          f.write(md.format(local=local if with_local else ""))
        dae = ca.DaeBuilder("unlisted", folder, {"detect_quad": True})
        if with_local:
          self.assertEqual((dae.x(), dae.q()), (["x", "q"], []))
          self.assertEqual(dae.jac_sparsity(["w"], ["time", "x", "q", "u"]).nnz(), 4)
        else:
          # No right-hand side depends on q
          self.assertEqual((dae.x(), dae.q()), (["x"], ["q"]))

  def test_fmu_export_compile_pack_roundtrip(self):
    # Roundtrip the three packaging steps: export_fmu -> compile_fmu -> pack_fmu, then
    # load the produced .fmu back and check it evaluates like the symbolic model.
    feats = ca.CasadiMeta.feature_list()
    if "ghc-filesystem" not in feats or "libzip" not in feats:
        print("Skipping roundtrip: ghc-filesystem/libzip not available")
        return
    fmi_headers = "../../external_packages/FMI-Standard-3.0/headers"
    if not os.path.exists(os.path.join(fmi_headers, "fmi3Functions.h")):
        print("Skipping roundtrip: FMI-3 headers not available")
        return

    # Build a Van der Pol oscillator
    dae = ca.DaeBuilder("vdp")
    x0 = dae.add("x0")
    x1 = dae.add("x1")
    dae.eq(dae.der(x0), x1)
    dae.eq(dae.der(x1), (1 - x0 * x0) * x1 - x0)
    dae.set_start("x0", 0)
    dae.set_start("x1", 0)

    # Generate the FMU sources, compile them, and pack into a single .fmu
    files = dae.export_fmu()
    try:
        files = dae.compile_fmu(files, {"include_dirs": [fmi_headers]})
    except Exception as e:
        # No usable C compiler: clean up the generated sources and skip
        for local in files.keys():
            if os.path.exists(local):
                os.remove(local)
        print("Skipping roundtrip: C compilation unavailable:", e)
        return
    fmu_file = dae.pack_fmu(files, {"path": "vdp_roundtrip.fmu"})
    self.assertTrue(os.path.exists(fmu_file))
    # pack_fmu removes the loose files it zipped
    self.assertFalse(os.path.exists("vdp.c"))

    # Load the packed FMU back and compare against the symbolic dynamics
    dae2 = ca.DaeBuilder("vdp", fmu_file)
    f = dae2.create("f", ["x"], ["ode"])
    x0s = ca.SX.sym("x0")
    x1s = ca.SX.sym("x1")
    x = ca.vertcat(x0s, x1s)
    f_ref = ca.Function("f_ref", [x], [ca.vertcat(x1s, (1 - x0s * x0s) * x1s - x0s)])
    self.checkfunction(f, f_ref, inputs=[ca.vertcat(1.1, 1.3)], digits=7)

    # Cleanup
    f = None
    dae2 = None
    gc.collect()
    if os.path.exists(fmu_file):
        os.remove(fmu_file)

  def test_fmi_discrete_start(self):
    # Start values of Boolean, integer and enumeration variables, without an FMU binary
    import tempfile
    md3 = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="3.0" modelName="starts" instantiationToken="{0}">
  <ModelExchange modelIdentifier="starts"/>
  <ModelVariables>
    <Boolean name="b" valueReference="1" causality="parameter" variability="fixed" start="true"/>
    <Boolean name="c" valueReference="2" causality="parameter" variability="fixed" start="false"/>
    <Int32 name="n" valueReference="3" causality="parameter" variability="fixed" start="-3"/>
    <Int32 name="m" valueReference="4" causality="parameter" variability="fixed" start="1 2">
      <Dimension start="2"/>
    </Int32>
    <Enumeration name="e" valueReference="5" declaredType="E" causality="parameter" variability="fixed" start="2"/>
    <Float64 name="p" valueReference="6" causality="parameter" variability="fixed" start="1.5"/>
  </ModelVariables>
  <ModelStructure/>
</fmiModelDescription>
"""
    md2 = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="2.0" modelName="starts" guid="{0}" numberOfEventIndicators="0">
  <ModelExchange modelIdentifier="starts"/>
  <ModelVariables>
    <ScalarVariable name="b" valueReference="1" causality="parameter" variability="fixed"><Boolean start="true"/></ScalarVariable>
    <ScalarVariable name="c" valueReference="2" causality="parameter" variability="fixed"><Boolean start="false"/></ScalarVariable>
    <ScalarVariable name="n" valueReference="3" causality="parameter" variability="fixed"><Integer start="-3"/></ScalarVariable>
    <ScalarVariable name="e" valueReference="5" causality="parameter" variability="fixed"><Enumeration declaredType="E" start="2"/></ScalarVariable>
    <ScalarVariable name="p" valueReference="6" causality="parameter" variability="fixed"><Real start="1.5"/></ScalarVariable>
  </ModelVariables>
  <ModelStructure/>
</fmiModelDescription>
"""
    for md in [md3, md2]:
      with tempfile.TemporaryDirectory() as folder:
        with open(os.path.join(folder, "modelDescription.xml"), "w") as f: f.write(md)
        dae = ca.DaeBuilder("starts", folder)
        self.assertEqual(dae.start("b"), [1])
        self.assertEqual(dae.start("c"), [0])
        self.assertEqual(dae.start("n"), [-3])
        self.assertEqual(dae.start("e"), [2])
        self.assertEqual(dae.start("p"), [1.5])
        if dae.has("m"): self.assertEqual(dae.start("m"), [1, 2])

  def test_fmi_infinite_values(self):
    # INF, -INF and NaN as XML Schema (xs:double) spells them, without an FMU binary
    import tempfile
    md3 = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="3.0" modelName="inf" instantiationToken="{0}">
  <ModelExchange modelIdentifier="inf"/>
  <ModelVariables>
    <Float64 name="d" valueReference="1" causality="parameter" variability="tunable" start="INF"/>
    <Float64 name="x" valueReference="2" causality="local" variability="continuous" start="1.5" min="-INF" max="+INF"/>
    <Float64 name="v" valueReference="3" causality="parameter" variability="tunable" start="1.5 -INF NaN INF">
      <Dimension start="4"/>
    </Float64>
  </ModelVariables>
  <ModelStructure/>
</fmiModelDescription>
"""
    md2 = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="2.0" modelName="inf" guid="{0}" numberOfEventIndicators="0">
  <ModelExchange modelIdentifier="inf"/>
  <ModelVariables>
    <ScalarVariable name="d" valueReference="1" causality="parameter" variability="tunable"><Real start="INF"/></ScalarVariable>
    <ScalarVariable name="x" valueReference="2" causality="local" variability="continuous"><Real start="1.5" min="-INF" max="+INF"/></ScalarVariable>
  </ModelVariables>
  <ModelStructure/>
</fmiModelDescription>
"""
    for md in [md3, md2]:
      with tempfile.TemporaryDirectory() as folder:
        with open(os.path.join(folder, "modelDescription.xml"), "w") as f: f.write(md)
        dae = ca.DaeBuilder("inf", folder)
        self.assertEqual(dae.start("d"), [ca.inf])
        self.assertEqual(dae.start("x"), [1.5])
        self.assertEqual(dae.min("x"), -ca.inf)
        self.assertEqual(dae.max("x"), ca.inf)
        if dae.has("v"):
          v = dae.start("v")
          self.assertEqual(len(v), 4)
          self.assertEqual(v[0], 1.5)
          self.assertEqual(v[1], -ca.inf)
          self.assertTrue(v[2] != v[2])  # NaN
          self.assertEqual(v[3], ca.inf)

  @memory_heavy() # FMU has a memleak
  def test_fmi_ls_dae_mode(self):
    # fmi-ls-dae FMU laid out like an OpenModelica --daeMode export: flat <Residual>
    # elements, der(x) among the algebraic variables, and DAE mode switched on by a
    # structural parameter that may only be set in Configuration Mode
    feats = ca.CasadiMeta.feature_list()
    if "ghc-filesystem" not in feats or "libzip" not in feats:
        print("Skipping test_fmi_ls_dae_mode: ghc-filesystem/libzip not available")
        return
    fmi_headers = os.path.abspath("../../external_packages/FMI-Standard-3.0/headers")
    src = "../data/fmi_ls_dae/"
    files = {}
    for local, arc in [("lsdae_test.c", "sources/lsdae_test.c"),
                       ("modelDescription.xml", "modelDescription.xml"),
                       ("fmi-ls-manifest.xml",
                        "extra/org.fmi-standard.fmi-ls-dae/fmi-ls-manifest.xml")]:
        with open(src + local) as f_in, open(local, "w") as f_out: f_out.write(f_in.read())
        files[local] = arc
    try:
        files = ca.DaeBuilder("lsdae_test").compile_fmu(files, {"include_dirs": [fmi_headers]})
    except Exception as e:
        for local in files.keys():
            if os.path.exists(local): os.remove(local)
        print("Skipping test_fmi_ls_dae_mode: C compilation unavailable:", e)
        return
    fmu_file = ca.DaeBuilder("lsdae_test").pack_fmu(files, {"path": "lsdae_test.fmu"})

    # With the manifest: residuals as 'alg', der(x) and z as algebraic variables
    dae = ca.DaeBuilder("lsdae_test", fmu_file)
    self.assertEqual(dae.x(), ["x"])
    self.assertEqual(dae.z(), ["der(x)", "z"])
    self.assertEqual([str(r) for r in dae.alg()], ["_D_DAEres0", "_D_DAEres1"])
    f = dae.create("f", ["x", "z"], ["alg"])
    x = ca.SX.sym("x")
    dx = ca.SX.sym("dx")
    z = ca.SX.sym("z")
    p = ca.SX.sym("p")
    f_ref = ca.Function("f_ref", [x, ca.vertcat(dx, z)],
      [ca.vertcat(z**3 + z - x, 2 * (dx + 2 * x - z))])
    # Residual is evaluated in DAE mode: not zero at an inconsistent point
    test_point = [1.1, ca.vertcat(0.3, 0.7)]
    self.checkfunction(f, f_ref, inputs=test_point, digits=7, hessian=False,
      sens_der=False, evals=1, digits_sens=5)
    self.check_serialize(f, inputs=test_point)

    # Initial equation residuals, from the OpenModelica annotation in the manifest
    self.assertEqual([str(r) for r in dae.outputs("ialg")], ["_D_INITres0"])
    f = dae.create("f", ["x", "p"], ["ialg"])
    f_ref = ca.Function("f_ref", [x, p], [x - p / 2])
    self.checkfunction(f, f_ref, inputs=[1.1, 2.5], digits=7, hessian=False, sens_der=False,
      evals=1, digits_sens=5)

    # The nominals of the continuous states (x(nominal = p)), with the values set
    self.assertEqual(dae.nominal("x"), 1)
    self.assertEqual(dae.get_nominal(["x", "p"]), [2, 1])
    dae.set("p", 3)
    self.assertEqual(dae.get_nominal("x"), 3)

    # Without the manifest: an ordinary ODE FMU, z solved internally
    dae = ca.DaeBuilder("lsdae_test", fmu_file, {"enable_ls_dae": False})
    self.assertEqual(dae.z(), [])
    self.assertEqual(dae.outputs("ialg"), [])
    f = dae.create("f", ["x", "p"], ["ode"])
    xdot = f(1.1, 2.5)
    zs = ca.rootfinder("zs", "newton", ca.Function("g", [z, x], [z**3 + z - x]))(0, 1.1)
    self.checkarray(xdot, -2.5 * 1.1 + zs, digits=10)

    # A structural parameter stays at its start value, and is a constant
    self.assertEqual(dae.causality("_D_daeMode"), "structuralParameter")
    self.assertEqual(dae.p(), ["p"])
    dae.set("_D_daeMode", 0)
    dae.set_start("_D_daeMode", 0)
    self.checkarray(dae.create("f", ["x", "p"], ["ode"])(1.1, 2.5), xdot, digits=10)
    for change in (lambda: dae.set("_D_daeMode", 1), lambda: dae.set_start("_D_daeMode", 1)):
      with self.assertRaisesRegex(RuntimeError, "Cannot change structural parameter _D_daeMode"):
        change()
    with self.assertRaisesRegex(RuntimeError, "can only come from an imported FMU"):
      ca.DaeBuilder("new").add("n", "structuralParameter")

    # A value set for a variable with an initial value reaches the FMU: here the state x,
    # which is no input of the function, so the FMU evaluates at its own value of x
    solve_z = ca.rootfinder("zs", "newton", ca.Function("g", [z, x], [z**3 + z - x]))
    dae = ca.DaeBuilder("lsdae_test", fmu_file, {"enable_ls_dae": False})
    self.checkarray(dae.create("f", ["p"], ["ode"])(2.5), -2.5 * 1 + solve_z(0, 1), digits=10)
    dae.set("x", 3)
    self.checkarray(dae.create("f", ["p"], ["ode"])(2.5), -2.5 * 3 + solve_z(0, 3), digits=10)

    # Cleanup
    f = None
    dae = None
    gc.collect()
    if os.path.exists(fmu_file):
        os.remove(fmu_file)

  @memory_heavy() # FMU has a memleak
  def test_fmi_ls_dae_missing_dependencies(self):
    # A missing 'dependencies' attribute means dependent on all knowns, also on parameters:
    # a sparsity without them gives a wrong, zero derivative
    feats = ca.CasadiMeta.feature_list()
    if "ghc-filesystem" not in feats or "libzip" not in feats:
        print("Skipping test_fmi_ls_dae_missing_dependencies: ghc-filesystem/libzip not available")
        return
    fmi_headers = os.path.abspath("../../external_packages/FMI-Standard-3.0/headers")
    src = "../data/fmi_ls_dae/"
    files = {}
    for local, arc in [("lsdae_test.c", "sources/lsdae_test.c"),
                       ("modelDescription.xml", "modelDescription.xml"),
                       ("fmi-ls-manifest.xml",
                        "extra/org.fmi-standard.fmi-ls-dae/fmi-ls-manifest.xml")]:
        with open(src + local) as f_in, open(local, "w") as f_out:
          text = f_in.read()
          if local == "fmi-ls-manifest.xml":
            # The second residual, 2*(der(x) + p*x - z), and an empty attribute on the first
            text, n = re.subn(r'(<Residual valueReference="7") dependencies="[^"]*" dependenciesKind="[^"]*"', r"\1", text)
            self.assertEqual(n, 1)
            text, n = re.subn(r'(<Residual valueReference="6") dependencies="[^"]*" dependenciesKind="[^"]*"', r'\1 dependencies=""', text)
            self.assertEqual(n, 1)
          f_out.write(text)
        files[local] = arc
    try:
        files = ca.DaeBuilder("lsdae_test").compile_fmu(files, {"include_dirs": [fmi_headers]})
    except Exception as e:
        for local in files.keys():
            if os.path.exists(local): os.remove(local)
        print("Skipping test_fmi_ls_dae_missing_dependencies: C compilation unavailable:", e)
        return
    fmu_file = ca.DaeBuilder("lsdae_test").pack_fmu(files, {"path": "lsdae_missing_deps.fmu"})

    dae = ca.DaeBuilder("lsdae_test", fmu_file)
    f = dae.create("f", ["x", "z", "p"], ["alg"])
    J = f.factory("J", f.name_in(), ["jac:alg:p", "jac:alg:x", "jac:alg:z"])
    x, z, p = 1.1, ca.DM([0.3, 0.7]), 2.5
    [dp, dx, dz] = J(x, z, p)
    # The missing attribute gives the true derivatives
    self.checkarray(dp[1], 2 * x, digits=5)
    self.checkarray(dx[1], 2 * p, digits=5)
    self.checkarray(dz[1, :], ca.DM([[2, -2]]), digits=5)
    # The empty attribute, however, is a promise of no dependencies at all
    self.assertEqual(dp[0, :].nnz(), 0)
    self.assertEqual(dx[0, :].nnz(), 0)
    self.assertEqual(dz[0, :].nnz(), 0)

    # Cleanup
    f = None
    J = None
    dae = None
    gc.collect()
    if os.path.exists(fmu_file):
        os.remove(fmu_file)

  @memory_heavy() # FMU has a memleak
  def test_fmu_local_outputs(self):
    # A local variable, which the FMU gives no dependencies for, as an output: it depends on
    # all knowns
    feats = ca.CasadiMeta.feature_list()
    if "ghc-filesystem" not in feats or "libzip" not in feats:
        print("Skipping test_fmu_local_outputs: ghc-filesystem/libzip not available")
        return
    fmi_headers = os.path.abspath("../../external_packages/FMI-Standard-3.0/headers")
    src = "../data/fmi_ls_dae/"
    files = {}
    for local, arc in [("lsdae_test.c", "sources/lsdae_test.c"),
                       ("modelDescription.xml", "modelDescription.xml"),
                       ("fmi-ls-manifest.xml",
                        "extra/org.fmi-standard.fmi-ls-dae/fmi-ls-manifest.xml")]:
        with open(src + local) as f_in, open(local, "w") as f_out: f_out.write(f_in.read())
        files[local] = arc
    try:
        files = ca.DaeBuilder("lsdae_test").compile_fmu(files, {"include_dirs": [fmi_headers]})
    except Exception as e:
        for local in files.keys():
            if os.path.exists(local): os.remove(local)
        print("Skipping test_fmu_local_outputs: C compilation unavailable:", e)
        return
    fmu_file = ca.DaeBuilder("lsdae_test").pack_fmu(files, {"path": "lsdae_local_outputs.fmu"})

    # ODE mode: z is a local variable, solved for inside the FMU from z^3 + z = x
    dae = ca.DaeBuilder("lsdae_test", fmu_file, {"enable_ls_dae": False})
    opts = {"scheme_in": ["x", "p"], "scheme_out": ["y"],
            "scheme": {"x": ["x"], "p": ["p"], "y": ["z"]},
            "uses_directional_derivatives": False, "uses_adjoint_derivatives": False}
    f = dae.create("f", ["x", "p"], ["y"], opts)
    x, p = 1.1, 2.5
    z = float(f(x, p))
    self.checkarray(z**3 + z, x, digits=10)
    J = f.factory("J", ["x", "p"], ["jac:y:x", "jac:y:p"])
    dzdx, dzdp = J(x, p)
    self.checkarray(dzdx, 1 / (3 * z**2 + 1), digits=5)
    self.assertEqual(dzdp.nnz(), 1)
    self.checkarray(dzdp, 0, digits=8)

    # Cleanup
    f = None
    J = None
    dae = None
    gc.collect()
    if os.path.exists(fmu_file):
        os.remove(fmu_file)

  @memory_heavy() # FMU has a memleak
  def test_cstr(self):
    fmu_file = "../data/cstr.fmu"
    if not os.path.exists(fmu_file):
        print("Skipping test_fmu_zip, resource not available")
        return
    unzipped_name = "cstr"
    unzipped_path = os.path.join(os.getcwd(), unzipped_name)
    import shutil
    if os.path.isdir(unzipped_path): shutil.rmtree(unzipped_path)
    import zipfile
    with zipfile.ZipFile(fmu_file, 'r') as zip_ref:
        zip_ref.extractall(unzipped_name)
    dae = ca.DaeBuilder("cstr",unzipped_name)
    f = dae.create('f',['x','u'],['ode'])
    # The 'aux'  funcitonality requires stats availability even without nuermical evaluation
    f.stats()
    dae = None
    
    C_A = ca.SX.sym('C_A')
    C_B = ca.SX.sym('C_B')
    V = 1
    k = 0.5
    
    q_in = ca.SX.sym('q_in')
    C_A_in = ca.SX.sym('C_A_in')
    C_B_in = ca.SX.sym('C_B_in')

    x = ca.vertcat(C_A,C_B)
    u = ca.vertcat(C_A_in,C_B_in,q_in)    
    ode = ca.vertcat((q_in*(C_A_in - C_A) - V*k*C_A*C_B)/V,(q_in*(C_B_in - C_B) + V*k*C_A*C_B)/V)


    f_ref = ca.Function('f',[x,u],[ode],['x','u'],['ode'])
    
    test_point = [ca.vertcat(1.1,1.3),ca.vertcat(1.7,1.11,1.13)]
    self.checkfunction(f,f_ref,inputs=test_point,digits=4,hessian=False,evals=1)
    print(f.stats())
      
  @memory_heavy() # FMU has a memleak
  def test_fmu_boolean(self):
    # Boolean parameters of an FMI 3.0 FMU: passed to the FMU before initialization, and read back
    feats = ca.CasadiMeta.feature_list()
    if "ghc-filesystem" not in feats or "libzip" not in feats:
        print("Skipping test_fmu_boolean: ghc-filesystem/libzip not available")
        return
    fmi_headers = os.path.abspath("../../external_packages/FMI-Standard-3.0/headers")
    src = "../data/fmu_boolean/"
    files = {}
    for local, arc in [("booleans.c", "sources/booleans.c"),
                       ("modelDescription.xml", "modelDescription.xml")]:
        with open(src + local) as f_in, open(local, "w") as f_out: f_out.write(f_in.read())
        files[local] = arc
    try:
        files = ca.DaeBuilder("booleans").compile_fmu(files, {"include_dirs": [fmi_headers]})
    except Exception as e:
        for local in files.keys():
            if os.path.exists(local): os.remove(local)
        print("Skipping test_fmu_boolean: C compilation unavailable:", e)
        return
    fmu_file = ca.DaeBuilder("booleans").pack_fmu(files, {"path": "booleans.fmu"})

    # der(x) = (b ? 2 : 1)*u + (c ? 10 : 0) + 100*d[1] + 200*d[2] + 400*d[3], with the start
    # values b = true, c = false, d = {false, true, false}
    dae = ca.DaeBuilder("booleans", fmu_file)
    self.assertEqual(dae.get(["b", "c", "d"]), [True, False, [False, True, False]])
    f = dae.create("f", ["x", "u"], ["ode"])
    self.checkarray(f(1, 3), 206)
    # Set all: two scalars and an array in one call
    dae.set("b", False)
    dae.set("c", True)
    dae.set(["d"], [1, 0, 1])
    self.assertEqual(dae.get(["b", "c", "d"]), [False, True, [True, False, True]])
    f = dae.create("f", ["x", "u"], ["ode"])
    self.checkarray(f(1, 3), 513)
    self.check_serialize(f, inputs=[1, 3])

    # Cleanup
    f = None
    dae = None
    gc.collect()
    if os.path.exists(fmu_file):
        os.remove(fmu_file)

  @memory_heavy() # FMU has a memleak
  def test_fmu_unlisted_known(self):
    # FMI 3.0 allows a known in a directional or adjoint derivative only if the dependencies
    # list it. Time is an input of the Function, but the FMU lists it for no unknown: its
    # seed must not reach the FMU, which then reports an error.
    feats = ca.CasadiMeta.feature_list()
    if "ghc-filesystem" not in feats or "libzip" not in feats:
        print("Skipping test_fmu_unlisted_known: ghc-filesystem/libzip not available")
        return
    fmi_headers = os.path.abspath("../../external_packages/FMI-Standard-3.0/headers")
    src = "../data/fmu_unlisted_known/"
    files = {}
    for local, arc in [("unlisted_known.c", "sources/unlisted_known.c"),
                       ("modelDescription.xml", "modelDescription.xml")]:
        with open(src + local) as f_in, open(local, "w") as f_out: f_out.write(f_in.read())
        files[local] = arc
    try:
        files = ca.DaeBuilder("unlisted_known").compile_fmu(files, {"include_dirs": [fmi_headers]})
    except Exception as e:
        for local in files.keys():
            if os.path.exists(local): os.remove(local)
        print("Skipping test_fmu_unlisted_known: C compilation unavailable:", e)
        return
    fmu_file = ca.DaeBuilder("unlisted_known").pack_fmu(files, {"path": "unlisted_known.fmu"})
    dae = ca.DaeBuilder("unlisted_known", fmu_file)
    t = ca.SX.sym("t")
    x = ca.SX.sym("x", 2)
    u = ca.SX.sym("u")
    f_ref = ca.Function("f_ref", [t, x, u], [ca.vertcat(2 * x[1], 3 * x[0] + 5 * x[1] + u)])
    test_point = [0.5, ca.vertcat(1.1, 0.3), 0.7]
    for adjoint in [False, True]:
        f = dae.create("f", ["t", "x", "u"], ["ode"],
          {"uses_directional_derivatives": True, "uses_adjoint_derivatives": adjoint})
        self.checkfunction(f, f_ref, inputs=test_point, digits=10, hessian=False,
          sens_der=False, evals=1)
    # The local c, which the derivatives of the FMU refuse: a Jacobian from factory follows
    # the choice of finite differences of the Function it is made from
    f = dae.create("f", ["t", "x", "u"], ["y"],
      {"scheme_out": ["y"], "scheme": {"t": ["time"], "x": ["a", "b"], "u": ["u"], "y": ["c"]},
       "uses_directional_derivatives": False, "uses_adjoint_derivatives": False})
    J = f.factory("J", ["t", "x", "u"], ["jac:y:x", "jac:y:u"])
    dcdx, dcdu = J(*test_point)
    self.checkarray(dcdx, ca.DM([[1, 0]]), digits=5)
    self.checkarray(dcdu, 2, digits=5)

  def test_fmi2_independent_var_order(self):
    # Check FMI index conversion without a platform-specific FMU binary (#4270).
    import tempfile
    import xml.etree.ElementTree as ET
    for time_name in ["time", "t"]:
      for time_position in [None, 0, 2, 4]:
        with self.subTest(time_name=time_name, time_position=time_position):
          names = ["u", "x", "dx", "y"]
          if time_position is not None:
            names.insert(time_position, time_name)
          root = ET.Element("fmiModelDescription", fmiVersion="2.0",
                            modelName="test", guid="test", numberOfEventIndicators="0")
          ET.SubElement(root, "ModelExchange", modelIdentifier="test")
          variables = ET.SubElement(root, "ModelVariables")
          for name in names:
            causality = {"u": "input", "y": "output", time_name: "independent"}.get(name, "local")
            node = ET.SubElement(variables, "ScalarVariable", name=name,
                                valueReference=str(names.index(name)),
                                causality=causality, variability="continuous")
            attrs = {}
            if name == "dx":
              attrs["derivative"] = str(names.index("x")+1)
            elif name in ["u", "x"]:
              attrs["start"] = "0"
            ET.SubElement(node, "Real", **attrs)
          structure = ET.SubElement(root, "ModelStructure")
          for group, name in [("Outputs", "y"), ("Derivatives", "dx")]:
            node = ET.SubElement(structure, group)
            ET.SubElement(node, "Unknown", index=str(names.index(name)+1),
                          dependencies=str(names.index("x")+1))
          with tempfile.TemporaryDirectory() as directory:
            ET.ElementTree(root).write(os.path.join(directory, "modelDescription.xml"))
            dae = ca.DaeBuilder("test", directory)
            self.assertEqual(dae.x(), ["x"])
            self.assertEqual(dae.u(), ["u"])
            self.assertEqual(dae.y(), ["y"])
            self.assertEqual(dae.w(), ["dx", "y"])
            # issue #3304: without an independent variable, time is implicitly present
            self.assertEqual(dae.all("t"), ["time"] if time_position is None else [time_name])
            self.assertEqual(dae.der(), ["dx"])
            dae = ca.DaeBuilder("test", directory, {"ignore_time": True})
            self.assertEqual(dae.all("t"), [])

  @memory_heavy() # FMU has a memleak
  def test_indendent_var(self):
    if os.name!="posix": return
    if sys.platform=="darwin": return # Was produced on linux
    fmu_file = "../data/car_t_fmu2.fmu"
    if not os.path.exists(fmu_file):
        print("Skipping test_indendent_var, resource not available")
        return
    unzipped_name = "car"
    unzipped_path = os.path.join(os.getcwd(), unzipped_name)
    import shutil
    if os.path.isdir(unzipped_path): shutil.rmtree(unzipped_path)
    import zipfile
    with zipfile.ZipFile(fmu_file, 'r') as zip_ref:
        zip_ref.extractall(unzipped_name)
    dae = ca.DaeBuilder("car",unzipped_name)
    dae.disp(True)
    
    #self.assertEqual(dae.t(),"time")
    self.assertEqual(dae.u(),["u_susp", "v_road", "x_road"])
    self.assertEqual(dae.y(),["x_body_squared"])
    self.assertEqual(dae.x(),["ContState1", "ContState2", "ContState3", "ContState4"])
    self.assertEqual(dae.p(),["Fc_susp", "d_susp", "d_tire", "k_susp", "k_tire", "m_body", "m_susp"])
    self.assertEqual(dae.w(),["x_body_squared", "Deriv1", "Deriv2", "Deriv3", "Deriv4"])
    f = dae.create('f',['t','u','x'],['ode','y'])
    t = ca.SX.sym("t")
    
    
    u_susp = ca.SX.sym("u_susp")
    v_road = ca.SX.sym("v_road")
    x_road = ca.SX.sym("x_road")
    u = ca.vertcat(u_susp,v_road,x_road)

    x_body = ca.SX.sym("x_body")
    x_susp = ca.SX.sym("x_susp")
    v_body = ca.SX.sym("v_body")
    v_susp = ca.SX.sym("v_susp")
    x = ca.vertcat(x_body,x_susp,v_body,v_susp)

    Fc_susp = ca.SX.sym("Fc_susp")
    d_susp = ca.SX.sym("d_susp")
    d_tire = ca.SX.sym("d_tire")
    k_susp = ca.SX.sym("k_susp")
    k_tire = ca.SX.sym("k_tire")
    m_body = ca.SX.sym("m_body")
    m_susp = ca.SX.sym("m_susp")

    p = ca.vertcat(Fc_susp, d_susp, d_tire, k_susp, k_tire, m_body, m_susp)
    m_body_num = 2500
    m_susp_num = 320
    k_susp_num = 80000
    k_tire_num = 0.5*500000
    d_susp_num = 350
    d_tire_num = 15020
    Fc_susp_num = 100
    p_num = ca.vertcat(Fc_susp_num, d_susp_num, d_tire_num, k_susp_num, k_tire_num, m_body_num, m_susp_num)

    road_force = k_tire*(x_road-x_susp)  + d_tire*(v_road-v_susp)
    x_body_der = v_body
    x_susp_der = v_susp
    v_body_der = 1/m_body * (- d_susp*(v_body-v_susp) - Fc_susp*ca.tanh(10*(v_body-v_susp)) - k_susp*(x_body-x_susp)  + u_susp)+t
    v_susp_der = 1/m_susp * ( d_susp*(v_body-v_susp) + Fc_susp*ca.tanh(10*(v_body-v_susp)) + k_susp*(x_body-x_susp)  + road_force - u_susp)

    x_der = ca.vertcat(x_body_der,x_susp_der,v_body_der,v_susp_der)
    y = x_body**2

    f_ref = ca.Function('f',[t,u,x],[ca.substitute(x_der,p,p_num),ca.substitute(y,p,p_num)])
    
    u_num = [0.1,0.3,1.7]
    x_num = [1.8,1.5,1.9,1.9]
    
    self.checkfunction_light(f,f_ref,inputs=[0,u_num,x_num])
    self.checkfunction_light(f,f_ref,inputs=[0.5,u_num,x_num])

    f = dae.create('f',['t','u','x','p'],['ode','y'])
    f_ref = ca.Function('f',[t,u,x,p],[x_der,y])
    
    self.checkfunction_light(f,f_ref,inputs=[0.5,u_num,x_num,1.1*p_num])
    x_body_squared = ca.SX.sym("x_body_squared")
    Deriv1 = ca.SX.sym("Deriv1")
    Deriv2 = ca.SX.sym("Deriv2")
    Deriv3 = ca.SX.sym("Deriv3")
    Deriv4 = ca.SX.sym("Deriv4")
    w = ca.vertcat(x_body_squared,Deriv1,Deriv2,Deriv3,Deriv4)

    f_ref = ca.Function('f',[t,u,x,p,w],[w[1:],w[0]])
    
    with self.assertInException("Unsupported input: 'w'"):
        dae.create('f',['t','u','x','p','w'],['ode','y'])


  def test_rumoca(self):
    if "rumoca" not in ca.CasadiMeta.feature_list(): return
    rumoca = os.path.join(ca.GlobalOptions.getCasadiPath(),'rumoca')
    rumoca_exe = os.path.join(ca.GlobalOptions.getCasadiPath(),'rumoca.exe')
    if os.path.exists(rumoca) or os.path.exists(rumoca_exe):
        p = subprocess.run([rumoca,"-t","../assets/casadi_daebuilder.jinja","-m", "../assets/hello_world.mo"]) 

  def test_fmu_zip(self):
    fmu_file = "../data/VanDerPol2.fmu"
    if not os.path.exists(fmu_file):
        print("Skipping test_fmu_zip, resource not available")
        return
    unzipped_name = "VanDerPol2"
    unzipped_path = os.path.join(os.getcwd(), unzipped_name)
    unzipped_count = None
    for serialize_mode in ["link","embed"]:
        for use_zip in [True]:#,False]:
            if use_zip:
                if "ghc-filesystem" in ca.CasadiMeta.feature_list():
                    unzipped_count = len(glob.glob(unzipped_name+"*.unzipped"))
                    dae = ca.DaeBuilder("cstr",fmu_file,{"resource_serialize_mode": serialize_mode})
                    # Unzip dir is there
                    self.assertEqual(len(glob.glob(unzipped_name+"*.unzipped")),unzipped_count+1)
                else:
                    with self.assertInException("passing fmu files to DaeBuilder is unsupported"):
                        dae = ca.DaeBuilder("cstr",fmu_file)
                    continue
            else:
                import shutil
                if os.path.isdir(unzipped_path): shutil.rmtree(unzipped_path)
                import zipfile
                with zipfile.ZipFile(fmu_file, 'r') as zip_ref:
                    zip_ref.extractall(unzipped_name)
                print('Unzipped %s into %s' % (fmu_file, unzipped_path))
                dae = ca.DaeBuilder("cstr",unzipped_path)
            dae.disp(True)
            f = dae.create('f',['x'],['ode'])
            dae = None
            
            x0 = ca.SX.sym('x0')
            x1 = ca.SX.sym('x1')
            mu = ca.SX.sym("mu")
            
            x = ca.vertcat(x0,x1)
            c = mu
            f_ref = ca.Function('f',[x],[ca.vertcat(x1,1 * ((1 - x0 * x0) * x1) - x0)])
            test_point = [ca.vertcat(1.1,1.3)]

            self.checkfunction_light(f,f_ref,inputs=test_point,digits=7)
            
            f.save('f.casadi')
            
            f = None
            
            f = ca.Function.load("f.casadi")
            self.checkfunction_light(f,f_ref,inputs=test_point,digits=7)
            
            # Type decay, so test twice
            f.save('f.casadi')
            self.checkfunction_light(f,f_ref,inputs=test_point,digits=7)
            f = None
            f = ca.Function.load("f.casadi")
            self.checkfunction(f,f_ref,inputs=test_point,hessian=False,digits=7,evals=1)
            
            f = None
            gc.collect()
            if unzipped_count is not None:
                # Unzip dir is gone
                self.assertEqual(len(glob.glob(unzipped_name+"*.unzipped")),unzipped_count)
  
  @requires_rootfinder("kinsol")
  @requires_rootfinder("newton")
  @requires_nlpsol("ipopt")
  @requires_integrator("cvodes")
  @memory_heavy()
  def test_fmu_demo(self):
        # Use FMU to create a CasADi/DaeBuilder instance

        from time import time

        t1 = time()
        fmu_file = '../data/vdp.fmu'
        if not os.path.exists(fmu_file):
            print("Skipping test_fmu_demo, resource not available")
            return
        dae = ca.DaeBuilder('vdp', fmu_file)
        dae.disp(True)

        print('FMU ({}) provides directional derivatives: {}'.format(fmu_file, dae.provides_directional_derivative()))

        # Get state vector, initial conditions, bounds
        x = dae.x()
        lbx = dae.min(x)
        ubx = dae.max(x)
        x0 = dae.start(x)
        print('x: ', x)
        print('lbx: ', lbx)
        print('ubx: ', ubx)
        print('x0: ', x0)

        # Get free control, bounds
        u = dae.u()
        lbu = dae.min(u)
        ubu = dae.max(u)
        print('u: ', u)
        print('lbu: ', lbu)
        print('ubu: ', ubu)

        # Evaluate ODE right-hand-side
        f = dae.create('f', ['x', 'u'], ['ode'])
        print(f)
        # Evaluate the function numerically
        u_test = 0.4
        xdot_test = f(x0, u_test)
        print('xdot_test: ', xdot_test)



        # Alternative ODE right-hand-side function with u fixed
        dae.set('u', 0.4)
        f_no_u = dae.create('f_no_u', ['x'], ['ode'])
        print(f_no_u)
        # Evaluate the function numerically
        xdot_test_no_u = f_no_u(x0)
        print('xdot_test_no_u: ', xdot_test_no_u)

        # Evaluate ODE right-hand-side with auxilliary field
        f_with_aux = dae.create('f_with_aux', ['x', 'u'], ['ode'],
                       dict(aux = ['x1', 'x2', 'u']))
        print(f_with_aux)
        # After evaluation, the aux variables are in the stats field:
        u_test = 0.4
        xdot_test_with_aux = f_with_aux(x0, u_test)
        print('xdot_test_with_aux: ', xdot_test_with_aux)
        print(f_with_aux.stats())

        # A function that calculates the ODE and two Jacobian blocks:
        J = dae.create('J', ['x', 'u'], ['ode', 'jac_ode_x', 'jac_ode_u'],
                      dict(verbose = True, parallelization = 'openmp'))
        print(J)

        # Evaluate Jacobian
        xdot_test, A_test, B_test = J(x0, u_test)
        print('xdot_test: ', xdot_test)
        print('A_test: ', A_test)
        print('B_test: ', B_test)

        # A function that calculates the ODE and two Jacobian blocks:
        J_fd = dae.create('J_fd', ['x', 'u'], ['ode', 'jac_ode_x', 'jac_ode_u'],
                      dict(verbose = True,
                           parallelization = 'openmp',
                           enable_ad = False))
        print(J_fd)

        # Evaluate Jacobian
        xdot_fd, A_fd, B_fd = J_fd(x0, u_test)
        print('xdot_fd: ', xdot_fd)
        print('A_fd: ', A_fd)
        print('B_fd: ', B_fd)


        # Create a function that calculate the Hessian of a linear
        # combination of "ode" with respect to x and u: 
        H = dae.create('H', ['x', 'u', 'adj_ode'],
                       ['jac_adj_x_x', 'jac_adj_x_u', 'jac_adj_u_u'],
                       dict(verbose = True, parallelization = 'openmp'))
        print(H)
        # Evaluate Hessian
        # Evaluate Jacobian
        H_xx, H_xu, H_uu = H(x0, u_test, 1)
        print('H_xx: ', H_xx)
        print('H_xu: ', H_xu)
        print('H_uu: ', H_uu)



        import numpy as np
        # Create an integrator for simulating the ODE over 10 s using CVODES
        T = 10.
        tgrid = np.linspace(0., T, 100)
        dae.set_min(x[0], -np.inf) # relax lower bound on x1
        daefun = dae.create('daefun')
        sim = ca.integrator('sim', 'cvodes', daefun, 0, tgrid)




        # Call integrator instance
        r = sim(x0 = x0, u = u_test)
        x_traj_sim = r['xf'].full()



        # Create a new Simulator with support for forward sensitivities
        fwd_sim = ca.integrator('fwd_sim', 'cvodes', daefun, 0, tgrid, dict(nfwd = 1, verbose = False, print_stats = True, second_order_correction = False))
        print(fwd_sim)
        # Let's calculate sensitivity w.r.t. x1, i.e. use a forward seed [1, 0] for x0:
        seed_x0 = ca.DM([1, 0])
        fwd_test = fwd_sim(x0 = ca.horzcat(x0, seed_x0),
                          u = ca.horzcat(u_test, 0))
        # The directional derivatives can be found in column 1, 3, 5, etc. of `xf` for the different grid points.
        # (column 0, 2, 4, etc corresponds to nondifferentiated xf, for each grid point)
        print('dxf/dx0 * seed_x0 [AD, forward] = ', fwd_test['xf'][:, 1::2])
        # We can compare this result with a finite difference perturbation
        pert = 1e-3
        pert_sim = sim(x0=x0 + pert * seed_x0, u=u_test)
        x_pert_sim = pert_sim['xf']
        print('dxf/dx0 * seed_x0 [FD] = ', (x_pert_sim - x_traj_sim) / pert)



        # Create a new Simulator with support for adjoint sensitivities
        adj_sim = ca.integrator('adj_sim', 'cvodes', daefun, 0, tgrid, dict(nadj = 1, verbose = False, print_stats = True, second_order_correction = True, print_time = True))
        print(adj_sim)
        # Let's calculate sensitivity of xf[0] w.r.t. u at all the grid points, i.e. use an adjoint seed [1, 0] for xf:
        seed_xf = ca.DM.zeros(2, 100)
        seed_xf[:, -1] =  ca.DM([1, 0])  # We seed the state at the last grid point only
        adj_test = adj_sim(x0 = x0, adj_xf = seed_xf, u = u_test)
        print('trans(dxf/du) * seed_xf (AD, adjoint) = ', adj_test['adj_u'])

        fwd_adj_sim = ca.integrator('fwd_adj_sim', 'cvodes', daefun, 0, tgrid, dict(nfwd = 1, nadj = 1, verbose = False, print_stats = True, second_order_correction = False))
        print(fwd_adj_sim)
        # Let's calculate sensitivity of d(xf[0])/dx1 w.r.t. u at all the grid points, i.e. combining the seeds for forward and adjoint sensitivitiy analysis above
        fwd_adj_test = fwd_adj_sim(x0 = ca.horzcat(x0, seed_x0), adj_xf = ca.horzcat(seed_xf, ca.DM.zeros(seed_xf.shape)), u = ca.horzcat(u_test, 0))
        print('d(trans(dxf/du) * seed_xf)/dx0 * seed_x0 (AD, forward-over-adjoint) = ', fwd_adj_test['adj_u'][:,1::2])

        # Number of integrator steps
        N = 50
        # Size of the finite elements
        h = T/N

        # Let us use a 4th order collocation discretization using Legendre roots, cf. 
        # Nonlinear Programming: Concepts, Algorithms, and Applications to Chemical Processes
        # by Lorenz Biegler (2010)
        d = 3
        # The roots can be queried from CasADi or looked up in the above textbook
        tau_root = np.append(0, ca.collocation_points(d, 'legendre'))
        # Coefficients of the collocation equation
        C = np.zeros((d+1,d+1))
        # Coefficients of the continuity equation
        D = np.zeros(d+1)
        # Coefficients of the quadrature function
        B = np.zeros(d+1)
        # Construct polynomial basis
        for j in range(d+1):
            # Construct Lagrange polynomials
            p = np.poly1d([1])
            for r in range(d+1):
                if r != j:
                    p *= np.poly1d([1, -tau_root[r]]) / (tau_root[j]-tau_root[r])
            # Evaluate at the final time to get the coefficients of the continuity equation
            D[j] = p(1.0)
            # Evaluate the time derivative to get the coefficients of the continuity equation
            pder = np.polyder(p)
            for r in range(d+1): C[j,r] = pder(tau_root[r])
            # Evaluate the integral of the polynomial to get the coefficients of the quadrature function
            pint = np.polyint(p)
            B[j] = pint(1.0)
        print('tau_root: ', tau_root)
        print('C: ', C)
        print('D: ', D)
        print('B: ', B)

        # Symbolic expression for the controls (piecewise constant)
        U = ca.MX.sym('U',len(u))
        # Symbolic expressions for the states at each collocation point
        X = [ca.MX.sym('X_' + str(j), len(x)) for j in range(d+1)]
        # Define the collocation equations
        g = []
        for j in range(1,d+1):
          # Expression for the state derivative at the collocation point
          xdot_j = 0
          for r in range (d+1): xdot_j += C[r,j]*X[r]
          # Append collocation equations
          g.append(h*f(X[j],U) - xdot_j)
        # Concatenate constraints
        g = ca.vertcat(*g)
        # Form a root-finding function, implicitly defining X[1:] as a function of U, X[0]
        X_unknown = ca.vertcat(*X[1:])
        rfp = ca.Function('rfp', [X_unknown, X[0], U], [g], ['V', 'X0', 'U'], ['res'])

        # We can solve this system of equations using Sundials/KINSOL
        ifcn = ca.rootfinder('ifcn', 'kinsol', rfp, dict(print_level = 1))
        # Take a single step of the integrator
        v0 = ca.repmat(x0, d, 1)
        v0 = ifcn(v0, x0, u_test)
        # State at each collocation point
        x_all = ca.reshape(v0, len(x), d)
        # Prepend initial state
        x_all = ca.horzcat(x0, x_all)
        # Also calculate the state at the end
        xf = x_all @  D
        # Print solution
        print('x_all: ', x_all)
        print('xf: ', xf)

        # We can also use CasADi's native Newton solver
        ifcn = ca.rootfinder('ifcn', 'newton', rfp, dict(print_iteration = True))
        # Take a single step of the integrator
        v0 = ca.repmat(x0, d, 1)
        v0 = ifcn(v0, x0, u_test)
        # State at each collocation point
        x_all = ca.reshape(v0, len(x), d)
        # Prepend initial state
        x_all = ca.horzcat(x0, x_all)
        # Also calculate the state at the end
        xf = x_all @  D
        # Print solution
        print('x_all: ', x_all)
        print('xf: ', xf)

        # We can solve this system of equations using Sundials/KINSOL
        print(rfp)
        ifcn = ca.rootfinder('ifcn', 'kinsol', rfp, dict(print_level = 1))
        print(ifcn)
        # Differentiate Newton solver
        jac_ifcn = ifcn.jacobian()
        sol = jac_ifcn(V0 = v0, X0 = x0, U = u_test)
        # Jacobian of state at collocation points w.r.t. U
        print('jac_V_U = ', sol['jac_V_U'])
        # Jacobian of state at collocation points w.r.t. X0
        print('jac_V_X0 = ', sol['jac_V_X0'])

        # Compare with finite differences
        pert = 1e-3
        # Perturn u
        v0_pert = ifcn(ca.repmat(x0, d, 1), x0, u_test + pert)
        jac_V_U_fd = (v0_pert - v0) / pert
        print('jac_V_U (FD) = ', jac_V_U_fd)
        # Perturb x1
        v0_pert = ifcn(ca.repmat(x0, d, 1), x0 + ca.DM([pert, 0]), u_test)
        jac_V_X0_fd1 = (v0_pert - v0) / pert
        # Perturb x2
        v0_pert = ifcn(ca.repmat(x0, d, 1), x0 + ca.DM([0, pert]), u_test)
        jac_V_X0_fd2 = (v0_pert - v0) / pert
        print('jac_V_X0 (FD) = ', ca.horzcat(jac_V_X0_fd1, jac_V_X0_fd2))

        # Let's create a CasADi function for simulating the whole trajectory using Kinsol
        ifcn = ca.rootfinder('ifcn', 'kinsol', rfp)
        x0_in = ca.MX.sym('x0', len(x))
        u_all = []
        xk = x0_in
        x_all = [x0_in]
        for k in range(N):
            # Symbolic expression for the control for the interval
            uk = ca.MX.sym('u' + str(k), len(u))
            u_all.append(uk)
            # Solve rootfinding problem, using previous step as guess
            vk = ifcn(ca.repmat(xk,d,1), xk, uk)
            # Reshape and prepend initial state
            vk = ca.reshape(vk, len(x), d)
            vk = ca.horzcat(xk, vk)
            # Get the state at the end
            xk = vk @  D
            # Save trajectory
            x_all.append(xk)
        # Embed in a CasADi Function
        irksim = ca.Function('irksim', [x0_in, ca.vcat(u_all)], [ca.hcat(x_all)],
                                 ['x0', 'u'], ['x'])
        # Evaluate the function
        x_traj = irksim(x0, u_test).full()

        # A nonlinear equation solver is a differentiable object in CasADi.
        # We can differentiate it analytically to get the Jacobian-times-vector product:
        fwd_irksim = irksim.forward(1)
        # Let's calculate sensitivity w.r.t. x1, i.e. use a forward seed [1, 0] for x0:
        seed_x0 = ca.DM([1, 0])
        fwd_test = fwd_irksim(x0 = x0, u = u_test, fwd_x0 = seed_x0)
        print('fwd_x (AD, forward) = ', fwd_test['fwd_x'])
        # We can compare this result with a finite difference perturbation
        pert = 1e-3
        x_pert = irksim(x0 + pert * seed_x0, u_test).full()
        print('fwd_x (FD) = ', (x_pert - x_traj) / pert)

        # Now let's to a reverse mode AD, i.e. a transposed-Jacobian-times-vector product
        adj_irksim = irksim.reverse(1)
        # We seed the last entry in x2
        seed_x = ca.DM.zeros(2, N + 1)
        seed_x[1, N] = 1
        adj_test = adj_irksim(x0 = x0, u = u_test, adj_x = seed_x)
        print('adj_x0 (AD, reverse) = ', adj_test['adj_x0'])
        print('adj_u (AD, reverse) = ', adj_test['adj_u'])

        # We can check that the result is consistent with forward mode AD:
        print('Forward mode: derivative of x[1, N] w.r.t. x0[0] = ', fwd_test['fwd_x'][1, N])
        print('Reverse mode: derivative of x[1, N] w.r.t. x0[0] = ', adj_test['adj_x0'][0])

        # We can also calculate the full Jacobian of x w.r.t. x0 and u:
        jac_irksim = irksim.jacobian()
        jac_test = jac_irksim(x0 = x0, u = u_test)
        print('jac_x_x0 = ', jac_test['jac_x_x0'])
        print('jac_x_u = ', jac_test['jac_x_u'])

        # We will construct an NLP incrementally, starting with no decision variables, 
        # and constraints, and zero objective
        w = []
        g = []
        J = 0
        # Loop over all control intervals, constructing the NLP and x, u trajectories
        U_all = []
        X_all = []
        xk = ca.MX(x0)
        for k in range(N):
            # Symbolic expression for the control for the interval
            uk = ca.MX.sym('u' + str(k), len(u))
            U_all.append(uk)
            w.append(uk)
            # States at each collocation point for the interval
            Xc = [xk]
            for j in range(1, d + 1):
                xkj = ca.MX.sym('x' + str(k) + '_' + str(j), len(x))
                Xc.append(xkj)
                X_all.append(xkj)
                w.append(xkj)
            # Collect the collocation equations
            for j in range(1,d+1):
              # Expression for the state derivative at the collocation point
              xdot_j = 0
              for r in range (d+1): xdot_j += C[r,j]*Xc[r]
              # Append collocation equations
              g.append(h*f(Xc[j],uk) - xdot_j)
            # State at the end of the interval
            xk_end = 0
            for j in range(0,d+1): xk_end = xk_end + D[j] * Xc[j]
            # New variable for the state at the end of the interval
            xk = ca.MX.sym('x' + str(k + 1), len(x))
            X_all.append(xk)
            w.append(xk)
            # Enforce continuity
            g.append(xk_end - xk)
            # Add contributions to the objective
            J = J + ca.sumsqr(uk) + ca.sumsqr(xk)
        # Concatenate vectors
        w = ca.vcat(w)
        g = ca.vcat(g)
        X_all = ca.hcat(X_all)
        U_all = ca.hcat(U_all)
        # Create mappings from (u, x) -> (w) and back
        to_w = ca.Function('to_w', [X_all, U_all], [w], ['x', 'u'], ['w'])
        from_w = ca.Function('from_w', [w], [X_all, U_all], ['w'], ['x', 'u'])
        # Form the NLP
        nlp = dict(x = w, f = J, g = g)


        # Let's form the Jacobian of g w.r.t. w
        t0 = time()
        jac_g_w = ca.jacobian(g, w)
        print('Symbolic expression for Jacobian of g w.r.t w formed in %g s' % (time() - t0))
        # Create a function for evaluation
        t0 = time()
        jfcn = ca.Function('jfcn', [w], [jac_g_w], ['w'], ['jac_g_w'])
        print('Jacobian function formed in %g s' % (time() - t0))
        # Evaluate function
        w_test = to_w(u = u_test, x = x0)['w']
        t0 = time()
        J_test = jfcn(w_test)
        print('Jacobian evaluated in %g s' % (time() - t0))

        # Create an IPOPT instance, using L-BFGS
        opts = dict(ipopt = dict(hessian_approximation = 'exact', linear_solver = 'mumps'))
        solver = ca.nlpsol('solver', 'ipopt', nlp, opts)



        # Generate initial guess for w
        w0 = to_w(u = 0, x = x0)['w']
        # Lower bound for w
        lbw = to_w(u = lbu, x = lbx)['w']
        # Upper bound for w
        ubw = to_w(u = ubu, x = ubx)['w']
        # Solve NLP
        sol = solver(x0 = w0, lbx = lbw, ubx = ubw, lbg = 0, ubg = 0)


  def test_stats_available_bug(self):
        fmu_file = '../data/VanDerPol2.fmu'
        if not os.path.exists(fmu_file):
            print("Skipping test_fmu_demo, resource not available")
            return
        dae = ca.DaeBuilder('vdp', fmu_file)
        dae.get("x1")
        dae.disp(True)

  def test_w_fmu(self):
        fmu_file = '../data/VanDerPol2.fmu'
        if not os.path.exists(fmu_file):
            print("Skipping test_fmu_demo, resource not available")
            return
        dae = ca.DaeBuilder('vdp', fmu_file)
        dae.get("x1")
        dae.disp(True)
        
        ca.DM.rng(1)
        x0 = ca.DM.rand(2)
        u0 = ca.DM.rand()
        
        #dae.dependent_fun('f',['c','p','u','x'],['w']) # Not
        f = dae.create('f',['x','u'],['ode'],{"aux": dae.w()})

        r1 = f(x0,u0)
        s1 = f.stats()["aux"]
        s1 = ca.vertcat(s1['der(x0)'],s1['der(x1)'])

        f.save('f.casadi')
        f2 = ca.Function.load('f.casadi')
        r2 = f2(x0,u0)
        s2 = f2.stats()["aux"]
        s2 = ca.vertcat(s2['der(x0)'],s2['der(x1)'])
                
        self.checkarray(r1,r2)
        self.checkarray(s1,s2)

  def test_w(self):
    dae = ca.DaeBuilder('test')
    
    dae.disp(True)
    
    # Causality: 'parameter' 'calculated_parameter' 'input' 'output' 'local' 'independent'
    # variability: 'constant' 'fixed' 'tunable' 'discrete' 'continuous'
    
    u = dae.add('u','input','continuous')
    u_val = 1.1
    
    # Constants
    c0 = dae.add('c0','parameter','fixed')
    c0_val = 0.97
    dae.set('c0',c0_val)
    c1 = dae.add('c1','output','constant')
    c1_val = 0.17
    dae.set('c1',c1_val)
    c2 = dae.add('c2','local','constant')
    c2_val = 0.19
    dae.set('c2',c2_val)
    c_val = ca.vertcat(c0_val,c1_val,c2_val)
    
    dae.get('c2')
    self.checkarray(dae.get('c2'),c2_val)

    # Parameters
    p = dae.add('p','parameter','tunable')
    p_val = 1.3
    dae.set('p',p_val)
    
    x0 = dae.add('x0','output','continuous')
    x0_val = 1.7
    x1 = dae.add('x1','local','continuous')
    x1_val = 1.9

    dae.eq(dae.der(x0),x0*x1)    
    dae.eq(dae.der(x1),x1+u+p*c0)
    
    # Calculated parameters
    #d0 = dae.add('d0','calculatedParameter','tunable')
    #dae.eq(d0, p**2+c0+c1+c2)
    #dae.add_d('foo',p**2+c0+c1+c2)
    
    w0 = dae.add('w0','output','continuous')
    w1 = dae.add('w1','local','continuous')
    
    dae.eq(w0,ca.sin(x1))
    dae.eq(w1,w0**2+u)
    
    x2 = dae.add('x2','local','continuous')
    x2_val = 1.11
    dae.eq(dae.der(x2),3*w1)
    
    x_val = ca.vertcat(x0_val,x1_val,x2_val)
    

    z0 = dae.add('z0','output','continuous')
    z1 = dae.add('z1','local','continuous')
    z0_val = 2.11
    z1_val = 3.13
    z_val = ca.vertcat(z0_val,z1_val)
    
    dae.eq(0,x1-2*z0)
    dae.eq(0,x1-3*z1+z0)

    
    dae.disp(True)
    
    f = dae.create('f',['p','u','x'],['y'])
    
    f.disp(True)
    
    with self.assertInException('Initialization failed since variables [p, c0] are free'):
        dae.dependent_fun('f',['u','x'],['w'])
    f = dae.dependent_fun('f',['c','p','u','x'],['w'])
    print(f)
    
    w_val = f(c_val,p_val,u_val,x_val)
    self.checkarray(
        w_val,
        ca.vertcat(x0_val*x1_val,x1_val+u_val+p_val*c0_val,ca.sin(x1_val),ca.sin(x1_val)**2+u_val,3*(ca.sin(x1_val)**2+u_val))
    )
    f = dae.create('f',['u','x'],['ode'])
    CORRECTION = 0 # Looks like a bug
    self.checkarray(
        f(u_val,x_val),
        ca.vertcat(x0_val*x1_val,x1_val+u_val+CORRECTION*p_val*c0_val,3*(ca.sin(x1_val)**2+u_val))
    )
    
    f = dae.create('f',['p','u','x'],['ode'])
    self.checkarray(
        f(p_val,u_val,x_val),
        ca.vertcat(x0_val*x1_val,x1_val+u_val+p_val*c0_val,3*(ca.sin(x1_val)**2+u_val))
    )
        
    f = dae.create('f',['p','u','x','w'],['ode'])
    self.checkarray(
        f(p_val,u_val,x_val,w_val),
        ca.vertcat(x0_val*x1_val,x1_val+u_val+p_val*c0_val,3*(ca.sin(x1_val)**2+u_val))
    )
    CORRECTION = 1 # Why is this not 2?
    self.checkarray(
        f(p_val,u_val,x_val,2*w_val),
        ca.vertcat(CORRECTION*x0_val*x1_val,CORRECTION*(x1_val+u_val+p_val*c0_val),2*3*(ca.sin(x1_val)**2+u_val))
    )
    f = dae.create('f',['p','u','x','z'],['alg'])
    self.checkarray(
        f(p_val,u_val,x_val,z_val),
        ca.vertcat((-(x1_val-(2.*z0_val))),(-((x1_val-(3*z1_val))+z0_val)))
    )
    f = dae.create('f',['p','u','x','z'],['y'])
    self.checkarray(
        f(p_val,u_val,x_val,z_val),
        ca.vertcat(c1_val,x0_val,ca.sin(x1_val),z0_val)
    )
    print(dae.export_fmu())

  def test_has_beq(self):
    dae = ca.DaeBuilder('m')
    x = dae.add('x')
    w = dae.add('w')
    dae.eq(w, ca.sin(x))
    self.assertTrue(dae.has_beq('w'))
    self.assertFalse(dae.has_beq('x'))
    with self.assertRaisesRegex(RuntimeError, "'x' has no binding equation"):
      dae.beq('x')

  def test_empty_dimension(self):
    dae = ca.DaeBuilder('m')
    e = dae.add('e', dict(dimension=[0]))
    self.assertEqual(e.shape, (0, 1))
    self.assertEqual(dae.numel('e'), 0)
    self.assertEqual(dae.start('e'), [])

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_empty_array(self):
    """An array without elements is a variable without elements."""
    dae = ca.DaeBuilder('m', '../data/EmptyArray.bmo')
    self.assertEqual(dae.numel('e'), 0)
    self.assertEqual(dae.var('e').shape, (0, 1))
    self.assertEqual(dae.numel('x'), 1)

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_repeated_lhs(self):
    """a = b and a = c: one binding equation for a, the other equation stays a residual."""
    dae = ca.DaeBuilder('m', '../data/RepeatedLhs.bmo')
    a, b, c, u, x = [dae.var(n) for n in ['a', 'b', 'c', 'u', 'x']]
    self.assertEqual(len(dae.alg()), 1)
    f = ca.Function('f', [a, b, c, u, x],
      [dae.beq('a') - b, dae.beq('c') - 2 * u, dae.beq('der(x)') - (a - x), ca.fabs(dae.alg()[0])])
    self.checkarray(ca.vertcat(*f(3, 4, 5, 6, 7)), ca.DM([0, 0, 0, 2]))

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_residuals(self):
    """explicit_equations false: the equations of the model as residuals, unknowns in z."""
    import numpy
    dae = ca.DaeBuilder('forms', '../data/ResidualForms.bmo', dict(explicit_equations=False))
    self.assertEqual(dae.x(), ['h', 'i'])
    self.assertEqual(sorted(dae.z()), sorted(list('abcdefg') + ['der(h)', 'der(i)']))
    self.assertEqual(dae.w(), [])
    self.assertEqual(dae.init_lhs(), [])
    names = list('abcdefghi') + ['der(h)', 'der(i)']
    val = dict(zip(names, [2, 4, 7, 5, 1, 3, -2, 6, 8, 9, 10]))
    f = ca.Function('f', [dae.var(n) for n in names],
      [ca.vertcat(*dae.alg()), ca.vertcat(*dae.outputs('ialg'))])
    alg, ialg = f(*[val[n] for n in names])
    # a*b = 6, c*d = 0, sin(e) = 0, f = -g, g = 0, der(h) = h, der(i) = i
    ref = [2*4 - 6, 7*5, numpy.sin(1), 3 + -2, -2, 9 - 6, 10 - 8]
    self.checkarray(ca.fabs(alg), ca.fabs(ca.DM(ref)))
    # h = -i, i = 3
    self.checkarray(ca.fabs(ialg), ca.fabs(ca.DM([6 + 8, 8 - 3])))
    # A DAE function of the residual form
    g = dae.create('g', ['x', 'z'], ['alg'])
    self.assertEqual(g.size1_out(0), 7)

  def test_eq_residuals(self):
    """explicit_equations false: eq() keeps the equations as written."""
    def build(opts):
      dae = ca.DaeBuilder('m', '', opts)
      x = dae.add('x')
      y = dae.add('y')
      u = dae.add('u', 'input')
      dae.eq(dae.der(x) * y, -x + u)
      dae.eq(y, x ** 2 + 1)
      return dae
    # Default: y = x^2 + 1 is the binding equation of y, the other equation a residual
    dae = build({})
    self.assertEqual(dae.x(), [])
    self.assertEqual(dae.z(), ['x', 'der(x)'])
    self.assertEqual(dae.w(), ['y'])
    self.assertEqual(len(dae.alg()), 1)
    # Kept as written: two residuals, x a state, its derivative and y in z
    dae = build(dict(explicit_equations=False))
    self.assertEqual(dae.x(), ['x'])
    self.assertEqual(dae.z(), ['y', 'der(x)'])
    self.assertEqual(dae.w(), [])
    self.assertEqual(dae.u(), ['u'])
    names = ['x', 'y', 'der(x)', 'u']
    f = ca.Function('f', [dae.var(n) for n in names],
      [ca.vertcat(*dae.alg()), ca.vertcat(*dae.ode())])
    alg, ode = f(2, 3, 5, 7)
    self.checkarray(alg, ca.DM([5 * 3 - (-2 + 7), 3 - (2 ** 2 + 1)]))
    self.checkarray(ode, ca.DM([5]))
    # A DAE function of the residual form
    g = dae.create('g', ['x', 'z', 'u'], ['ode', 'alg'])
    r = g(x=2, z=ca.vertcat(3, 5), u=7)
    self.checkarray(r['ode'], ca.DM([5]))
    self.checkarray(r['alg'], ca.DM([10, -2]))
    # der(x) on the right-hand side: by default a new variable der_x with der(x) = der_x
    for opts in [{}, dict(explicit_equations=False)]:
      dae = ca.DaeBuilder('m', '', opts)
      x = dae.add('x')
      y = dae.add('y')
      dae.eq(y, dae.der(x) + x)
      dae.eq(0, y - 1)
      self.assertEqual(dae.x(), ['x'])
      if opts:
        self.assertEqual(dae.z(), ['y', 'der(x)'])
        self.assertEqual(dae.w(), [])
        self.assertFalse(dae.has('der_x'))
        self.assertEqual(len(dae.alg()), 2)
      else:
        self.assertEqual(dae.z(), ['der_x'])
        self.assertEqual(dae.w(), ['der(x)', 'y'])
        self.assertEqual(len(dae.alg()), 1)

  def test_attribute_expr(self):
    dae = ca.DaeBuilder('m')
    p = dae.add('p', 'parameter', 'tunable')
    x = dae.add('x', dict(dimension=[2]))
    self.assertTrue(dae.attribute_expr('min', 'x').is_empty())
    dae.set_attribute_expr('min', 'x', 2 * p)
    self.checkarray(ca.evalf(ca.substitute(dae.attribute_expr('min', 'x'), p, 3)), ca.DM([6, 6]))
    dae.set_attribute_expr('start', 'x', ca.vertcat(p, -p))
    self.assertEqual(dae.attribute_expr('start', 'x').shape, (2, 1))
    # A number replaces the expression
    dae.set_attribute('min', 'x', 0)
    self.assertTrue(dae.attribute_expr('min', 'x').is_empty())
    with self.assertRaisesRegex(RuntimeError, 'must be scalar or have 2 elements'):
      dae.set_attribute_expr('max', 'x', ca.vertcat(p, p, p))
    with self.assertRaisesRegex(RuntimeError, 'No expression for attribute value'):
      dae.set_attribute_expr('value', 'x', p)

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_attribute_expr(self):
    """min, max, nominal and start given by expressions; no start value is no start value."""
    import math
    dae = ca.DaeBuilder('m', '../data/ExpressionAttributes.bmo')
    p = dae.var('p')
    def at(e, val=2.0):
      return float(ca.evalf(ca.substitute(e, p, val)))
    self.assertEqual(at(dae.attribute_expr('min', 'x')), 2)
    self.assertEqual(at(dae.attribute_expr('max', 'x')), 4)
    self.assertTrue(ca.is_equal(dae.attribute_expr('nominal', 'x'), dae.var('q')))
    self.assertEqual(at(dae.attribute_expr('start', 'x')), 3)
    self.assertEqual(at(dae.attribute_expr('start', 'q')), 6)
    # Numbers stay numbers
    self.assertTrue(dae.attribute_expr('min', 'y').is_empty())
    self.assertEqual(dae.min('y'), 0)
    self.assertEqual(dae.start('y'), [4])
    self.assertEqual(dae.start('p'), [2])
    # No start value: r (a parameter left to the user) and z
    self.assertTrue(math.isnan(dae.start('r')[0]))
    self.assertTrue(math.isnan(dae.start('z')[0]))

  def test_has_attribute(self):
    dae = ca.DaeBuilder('m')
    dae.add('x', dict(nominal=1, min=-ca.inf))
    dae.add('y')
    self.assertEqual([dae.has_attribute(a, 'x') for a in ['min', 'max', 'nominal', 'start']],
                     [True, False, True, False])
    self.assertFalse(any(dae.has_attribute(a, 'y') for a in ['min', 'max', 'nominal', 'start']))
    dae.set_attribute('start', 'y', 0)
    self.assertTrue(dae.has_attribute('start', 'y'))
    p = dae.add('p', 'parameter', 'tunable')
    dae.set_attribute_expr('max', 'y', p)
    self.assertTrue(dae.has_attribute('max', 'y'))
    with self.assertRaisesRegex(RuntimeError, 'has_attribute not available for value'):
      dae.has_attribute('value', 'y')

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_has_attribute(self):
    """An attribute given with its default value is given."""
    dae = ca.DaeBuilder('m', '../data/GivenAttributes.bmo')
    attrs = ['min', 'max', 'nominal', 'start']
    self.assertEqual([dae.has_attribute(a, 'x') for a in attrs], [True, False, True, True])
    self.assertEqual(dae.nominal('x'), 1)
    self.assertEqual([dae.has_attribute(a, 'y') for a in attrs], [False, False, True, False])
    self.assertEqual([dae.has_attribute(a, 'z') for a in attrs], [False] * 4)
    self.assertTrue(dae.has_attribute('start', 'p'))
    self.assertEqual([dae.has_attribute(a, 'n') for a in attrs], [False, False, False, True])
    self.assertEqual([dae.has_attribute(a, 'm') for a in attrs], [True, True, False, True])

  def test_annotations(self):
    dae = ca.DaeBuilder('m')
    dae.add('x')
    self.assertEqual(dae.annotations('x'), {})
    a = {'org.example': {'Attributes': {'flag': 'true'}, 'Nested': {'Inner': {'v': '1'}}}}
    dae.set_annotations('x', a)
    self.assertEqual(dae.annotations('x'), a)

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_fixed(self):
    # lacemodelica gives fixed as the FMI initial attribute, for an input as an annotation
    dae = ca.DaeBuilder('m', '../data/Fixed.bmo')
    self.assertEqual([dae.initial(n) for n in ['x', 'y', 'z']], ['exact', 'approx', 'calculated'])
    self.assertEqual(dae.annotations('u'),
                     {'org.lacemodelica.modelica': {'Attributes': {'fixed': 'true'}}})
    self.assertEqual(dae.annotations('z'), {})

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_delay(self):
    """y = 2*delay(u, d): the delayed value is an input, with the arguments of delay."""
    for explicit in [True, False]:
      dae = ca.DaeBuilder('m', '../data/Delay.bmo', dict(explicit_equations=explicit))
      self.assertEqual(dae.delayed(), ['__delay_0'])
      self.assertEqual(dae.u(), ['u', '__delay_0'])
      [expr] = dae.outputs('delay_expr')
      [time] = dae.outputs('delay_time')
      self.assertTrue(ca.is_equal(expr, dae.var('u')))
      self.assertTrue(ca.is_equal(time, dae.var('d')))
      eq = dae.var('y') - dae.beq('y') if explicit else dae.alg()[0]
      f = ca.Function('f', [dae.var('y'), dae.var('__delay_0')], [eq])
      self.checkarray(f(6, 3), ca.DM(0))

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica(self):
    """Test loading .bmo files via the LaceModelica plugin."""
    # Load from BMO file
    dae_bmo = ca.DaeBuilder('from_bmo', '../data/DerVariable.bmo')

    # Create equivalent DaeBuilder symbolically
    dae_sym = ca.DaeBuilder('symbolic')
    x = dae_sym.add('x', 'local', 'continuous')
    y = dae_sym.add('y', 'local', 'continuous')
    dx_dt = dae_sym.add('dx_dt', 'local', 'continuous')
    dy_dt = dae_sym.add('dy_dt', 'local', 'continuous')
    dae_sym.eq(dae_sym.der(x), -0.5 * x + y)
    dae_sym.eq(dae_sym.der(y), x - 0.3 * y)
    dae_sym.eq(dx_dt, dae_sym.der(x))
    dae_sym.eq(dy_dt, dae_sym.der(y))

    # Create functions and compare numerical results
    f_bmo = dae_bmo.create('f_bmo', ['x'], ['ode'])
    f_sym = dae_sym.create('f_sym', ['x'], ['ode'])

    import numpy as np
    for x_test in [[1.0, 2.0], [0.0, 0.0], [2.5, 1.5], [-1.0, 3.0]]:
        self.checkfunction_light(f_bmo,f_sym,inputs=[x_test])

    # Test temporary directory cleanup
    temp_dirs = glob.glob('DerVariable.bmo.*.temp')
    self.assertEqual(len(temp_dirs), 1)
    temp_dir = temp_dirs[0]

    # Release references and force garbage collection
    dae_bmo = None
    dae_sym = None
    f_bmo = None
    f_sym = None
    gc.collect()

    # Verify temp directory was cleaned up
    self.assertFalse(os.path.exists(temp_dir), "Temp dir not cleaned up: {}".format(temp_dir))

  @requires_modelicaparser('lacemodelica')
  def test_basemodelica_residual_forms(self):
    """Simplification changes a residual: x*y - 0 is x*y, which is no difference of x and y."""
    import numpy
    dae = ca.DaeBuilder('forms', '../data/ResidualForms.bmo')

    # a*b = 6, c*d = 0 and sin(e) = 0 stay implicit
    alg = ca.vertcat(*dae.alg())
    self.assertEqual(alg.numel(), 3)
    syms = [dae.var(n) for n in 'abcde']
    f = ca.Function('f', [ca.vertcat(*syms)], [ca.fabs(alg)])
    self.checkarray(f(ca.DM([2, 3, 0, 5, 0])), ca.DM.zeros(3), 'at a solution')
    self.checkarray(f(ca.DM([2, 4, 7, 5, 1])), ca.fabs(ca.DM([2, 35, numpy.sin(1)])), 'away from a solution')

    # f = -g is not f = g, and g = 0 stays an equation when the residual is g
    self.checkarray(ca.evalf(ca.substitute(dae.beq('f'), dae.var('g'), 2.0)), ca.DM(-2.0), 'f = -g')
    self.checkarray(ca.evalf(dae.beq('g')), ca.DM(0.0), 'g = 0')

    # The same goes for an initial equation
    self.assertEqual([str(v) for v in dae.init_lhs()], ['h', 'i'])
    [h_init, i_init] = dae.init_rhs()
    self.checkarray(ca.evalf(ca.substitute(h_init, dae.var('i'), 2.0)), ca.DM(-2.0), 'h = -i')
    self.checkarray(ca.evalf(i_init), ca.DM(3.0), 'i = 3')


  @unittest.skipUnless(have_onnx and have_graph_onnx, "needs onnx and the ONNX symbolic import")
  def test_onnx_array_variables(self):
    """An FMU folder with an ONNX graph (fmi-ls-onnx-serialization) and array variables:
    a variable is the vector of its elements in row-major (FMI) order"""
    import tempfile
    import numpy
    from onnx import helper, numpy_helper, TensorProto  # type: ignore
    md = """<?xml version="1.0" encoding="UTF-8"?>
<fmiModelDescription fmiVersion="3.0" modelName="arrays" instantiationToken="{0}">
  <ModelExchange modelIdentifier="arrays"/>
  <ModelVariables>
    <Float64 name="k" valueReference="1" causality="parameter" variability="tunable" start="0.5"/>
    <Float64 name="A" valueReference="2" causality="local" variability="continuous"
      start="1 2 3 4 5 6"><Dimension start="2"/><Dimension start="3"/></Float64>
    <Float64 name="der(A)" valueReference="3" causality="local" variability="continuous"
      derivative="2"><Dimension start="2"/><Dimension start="3"/></Float64>
    <Float64 name="B" valueReference="4" causality="local" variability="continuous">
      <Dimension start="2"/><Dimension start="2"/><Dimension start="2"/></Float64>
    <Float64 name="der(B)" valueReference="5" causality="local" variability="continuous"
      derivative="4"><Dimension start="2"/><Dimension start="2"/><Dimension start="2"/></Float64>
  </ModelVariables>
  <ModelStructure/>
</fmiModelDescription>
"""
    # der(A) = k * A * W2 and der(B) = B * W3, elementwise; B starts at Bs (an output)
    W2 = 1 + numpy.arange(6.).reshape(2, 3)
    W3 = 1 + numpy.arange(8.).reshape(2, 2, 2) / 10
    Bs = numpy.arange(8.).reshape(2, 2, 2) - 3
    vi = lambda n, s: helper.make_tensor_value_info(n, TensorProto.DOUBLE, s)
    graph = helper.make_graph(
      [helper.make_node("Mul", ["k", "A"], ["kA"]), helper.make_node("Mul", ["kA", "W2"], ["kAW"]),
       helper.make_node("Sub", ["der(A)", "kAW"], ["eq[0]"]),
       helper.make_node("Mul", ["B", "W3"], ["BW"]), helper.make_node("Sub", ["der(B)", "BW"], ["eq[1]"]),
       helper.make_node("Identity", ["Bs"], ["start[3]"])],
      "arrays", [vi("k", []), vi("A", [2, 3]), vi("der(A)", [2, 3]), vi("B", [2, 2, 2]),
                 vi("der(B)", [2, 2, 2])],
      [vi("eq[0]", [2, 3]), vi("eq[1]", [2, 2, 2]), vi("start[3]", [2, 2, 2])],
      [numpy_helper.from_array(W2, "W2"), numpy_helper.from_array(W3, "W3"),
       numpy_helper.from_array(Bs, "Bs")])
    model = helper.make_model(graph, opset_imports=[helper.make_opsetid("", 18)])
    model.ir_version = 8
    with tempfile.TemporaryDirectory() as folder:
      with open(os.path.join(folder, "modelDescription.xml"), "w") as f: f.write(md)
      ls = os.path.join(folder, "extra", "org.lacemodelica.ls-onnx-serialization")
      os.makedirs(ls)
      onnx.save(model, os.path.join(ls, "model.onnx"))
      dae = ca.DaeBuilder("arrays", folder)
    self.assertEqual(dae.var("A").shape, (6, 1))
    self.assertEqual(dae.start("A"), [1, 2, 3, 4, 5, 6])
    self.assertEqual(dae.start("B"), list(Bs.ravel()))
    names = ["k", "A", "der(A)", "B", "der(B)"]
    res = ca.Function("res", [dae.var(n) for n in names], [ca.vertcat(*dae.alg())])
    rng = numpy.random.default_rng(7)
    k, A, B = 0.7, rng.normal(size=(2, 3)), rng.normal(size=(2, 2, 2))
    # Zero at a solution, with the variables in row-major order
    self.checkarray(res(k, A.ravel(), (k * A * W2).ravel(), B.ravel(), (B * W3).ravel()),
                    ca.DM.zeros(14), "solution")
    # and the residuals themselves away from one (0 = eq[k], so with the sign of -eq[k])
    dA, dB = rng.normal(size=(2, 3)), rng.normal(size=(2, 2, 2))
    r = numpy.array(res(k, A.ravel(), dA.ravel(), B.ravel(), dB.ravel())).ravel()
    ref = numpy.concatenate([(dA - k * A * W2).ravel(), (dB - B * W3).ravel()])
    self.checkarray(numpy.sort(r), numpy.sort(-ref), "residuals", digits=12)

if __name__ == '__main__':
    unittest.main()
