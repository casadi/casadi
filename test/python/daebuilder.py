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

  def fmu_source(self, fmu_file):
    # The .fmu itself if it can be unzipped by CasADi, else an extracted copy
    if ca.has_archiver("libzip"): return fmu_file
    import tempfile, zipfile, shutil
    folder = tempfile.mkdtemp()
    self.addCleanup(shutil.rmtree, folder, True)
    with zipfile.ZipFile(fmu_file, 'r') as zip_ref: zip_ref.extractall(folder)
    return folder

  def fmu_pack(self, dae, files, path):
    # pack_fmu if CasADi can zip, else move the files into an FMU folder
    if ca.has_archiver("libzip"): return dae.pack_fmu(files, {"path": path})
    import tempfile, shutil
    folder = tempfile.mkdtemp()
    self.addCleanup(shutil.rmtree, folder, True)
    for local, arc in files.items():
      os.makedirs(os.path.dirname(os.path.join(folder, arc)), exist_ok=True)
      shutil.move(local, os.path.join(folder, arc))
    return folder

  def test_reference_fmus(self):
    if "ghc-filesystem" not in ca.CasadiMeta.feature_list(): return
    for name in ["VanDerPol2","VanDerPol3"]:
        fmu_file = "../data/" + name + ".fmu"
        if not os.path.exists(fmu_file):
            print("Skipping test_reference_fmus, resource not available")
            return
        dae = ca.DaeBuilder("car",self.fmu_source(fmu_file))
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
    if "ghc-filesystem" not in ca.CasadiMeta.feature_list():
        print("Skipping roundtrip: ghc-filesystem not available")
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
    fmu_file = self.fmu_pack(dae, files, "vdp_roundtrip.fmu")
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
    if os.path.isfile(fmu_file):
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
    if "ghc-filesystem" not in ca.CasadiMeta.feature_list():
        print("Skipping test_fmu_boolean: ghc-filesystem not available")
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
    fmu_file = self.fmu_pack(ca.DaeBuilder("booleans"), files, "booleans.fmu")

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
    if os.path.isfile(fmu_file):
        os.remove(fmu_file)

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
    unzipped_new = None
    for serialize_mode in ["link","embed"]:
        for use_zip in [ca.has_archiver("libzip") or "ghc-filesystem" not in ca.CasadiMeta.feature_list()]:
            if use_zip:
                if "ghc-filesystem" in ca.CasadiMeta.feature_list():
                    # Track this unzip dir: other tests' dirs may linger (Windows DLL locks)
                    unzipped_before = set(glob.glob(unzipped_name+"*.unzipped"))
                    dae = ca.DaeBuilder("cstr",fmu_file,{"resource_serialize_mode": serialize_mode})
                    # Unzip dir is there
                    unzipped_new = set(glob.glob(unzipped_name+"*.unzipped")) - unzipped_before
                    self.assertEqual(len(unzipped_new),1)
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
            if unzipped_new is not None:
                # Unzip dir is gone
                self.assertFalse(unzipped_new & set(glob.glob(unzipped_name+"*.unzipped")))
  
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
        dae = ca.DaeBuilder('vdp', self.fmu_source(fmu_file))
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
        dae = ca.DaeBuilder('vdp', self.fmu_source(fmu_file))
        dae.get("x1")
        dae.disp(True)

  def test_w_fmu(self):
        fmu_file = '../data/VanDerPol2.fmu'
        if not os.path.exists(fmu_file):
            print("Skipping test_fmu_demo, resource not available")
            return
        dae = ca.DaeBuilder('vdp', self.fmu_source(fmu_file))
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

  def test_fmu_time_input_serialize(self):
        fmu_file = '../data/VanDerPol2.fmu'
        if not os.path.exists(fmu_file):
            print("Skipping test_fmu_time_input_serialize, resource not available")
            return
        dae = ca.DaeBuilder('vdp', self.fmu_source(fmu_file))
        f = dae.create('f',['t','x'],['ode'])
        f2 = ca.Function.deserialize(f.serialize())
        self.checkarray(f2(0.5,ca.vertcat(1.1,1.3)),f(0.5,ca.vertcat(1.1,1.3)))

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

  def test_prune(self):
    # Unused parameters and controls are dropped, used ones kept
    for prune_p, prune_u in [(True, True), (True, False), (False, True)]:
      dae = ca.DaeBuilder("m")
      x = dae.add("x", "local", "continuous")
      u1 = dae.add("u1", "input")
      dae.add("u2", "input")
      p1 = dae.add("p1", "parameter", "tunable")
      dae.add("p2", "parameter", "tunable")
      dae.eq(dae.der(x), -p1*x + u1)
      dae.prune(prune_p, prune_u)
      self.assertEqual(dae.p(), ["p1"] if prune_p else ["p1", "p2"])
      self.assertEqual(dae.u(), ["u1"] if prune_u else ["u1", "u2"])
    f = dae.create("f", ["x", "u", "p"], ["ode"])
    xs = ca.SX.sym("x")
    us = ca.SX.sym("u")
    ps = ca.SX.sym("p", 2)
    f_ref = ca.Function("f_ref", [xs, us, ps], [-ps[0]*xs + us])
    self.checkfunction_light(f, f_ref, inputs=[1.3, 0.7, ca.DM([2, 5])])

  def test_error_wrapping(self):
    # Errors name the DaeBuilder method that failed
    d = ca.DaeBuilder("m")
    x = d.add("x", "local", "continuous")
    u = d.add("u", "input")
    d.eq(d.der(x), -x + u)
    a = ca.MX.sym("a")
    unknown = 'No such variable: "foo"'
    enum = "No such enum: 'foo'"
    cases = [("inputs", lambda: d.inputs("foo"), enum), ("outputs", lambda: d.outputs("foo"), enum),
             ("time", lambda: d.time(), "No explicit time variable"),
             ("load_fmi_description", lambda: d.load_fmi_description("nonexistent/md.xml"), "Could not open file"),
             ("provides_directional_derivatives", lambda: d.provides_directional_derivatives(), "only applies to imported standard FMUs"),
             ("export_fmu", lambda: d.export_fmu({"foo": 1}), "No such option: foo"),
             ("all", lambda: d.all("foo"), enum), ("set_all", lambda: d.set_all("foo", ["x"]), enum),
             ("reorder", lambda: d.reorder("x", ["foo"]), unknown),
             ("add", lambda: d.add("y", "local", "foo"), enum),
             ("add", lambda: d.add("y", "foo"), enum), ("add", lambda: d.add("y", "foo", {}), enum),
             ("add", lambda: d.add("y", {"foo": 1}), "No such option: foo"),
             ("add", lambda: d.add("y", "local", "continuous", a, {}), "Name must match expression"),
             ("eq", lambda: d.eq(a, 1), 'No such variable: "a"'), ("when", lambda: d.when(x > 0, ["foo"]), unknown),
             ("assign", lambda: d.assign("foo", 1), unknown), ("reinit", lambda: d.reinit("foo", 1), unknown),
             ("set_init", lambda: d.set_init("foo", 1), unknown), ("var", lambda: d.var("foo"), unknown),
             ("der", lambda: d.der("foo"), unknown), ("der", lambda: d.der("u"), "No derivative expression for u"),
             ("der", lambda: d.der(["foo"]), unknown), ("der", lambda: d.der(a), 'No such variable: "a"'),
             ("has_beq", lambda: d.has_beq("foo"), unknown), ("eliminate", lambda: d.eliminate("foo"), enum),
             ("sort", lambda: d.sort("foo"), enum), ("causality", lambda: d.causality("foo"), unknown),
             ("categories", lambda: d.categories("foo"), unknown), ("set_causality", lambda: d.set_causality("x", "foo"), enum),
             ("variability", lambda: d.variability("foo"), unknown), ("set_variability", lambda: d.set_variability("x", "foo"), enum),
             ("category", lambda: d.category("foo"), unknown), ("set_category", lambda: d.set_category("x", "foo"), enum),
             ("add_lc", lambda: d.add_lc("lc", ["foo"]), enum),
             ("create", lambda: d.create("f", ["foo"], ["ode"]), 'Cannot process "foo" as input'),
             ("add_fun", lambda: d.add_fun("g", ["a"], ["a*2"], {}), 'No such variable: "a"'),
             ("fun", lambda: d.fun("foo"), "No such function: 'foo'"),
             ("transition", lambda: d.transition("t", 0), "Illegal event index"),
             ("attribute", lambda: d.attribute("foo", "x"), enum), ("attribute", lambda: d.attribute("foo", ["x"]), enum),
             ("set_attribute", lambda: d.set_attribute("foo", "x", 1), enum),
             ("set_attribute", lambda: d.set_attribute("foo", ["x"], [1]), enum)]
    for attr in ["min", "max", "nominal", "start"]:
      cases += [(attr, lambda attr=attr: getattr(d, attr)("foo"), unknown),
                (attr, lambda attr=attr: getattr(d, attr)(["foo"]), unknown),
                ("set_" + attr, lambda attr=attr: getattr(d, "set_" + attr)("foo", 1), unknown),
                ("set_" + attr, lambda attr=attr: getattr(d, "set_" + attr)(["foo"], [1]), unknown)]
    cases += [("set_start", lambda: d.set_start("foo", [1, 2]), unknown),
              ("set", lambda: d.set("foo", 1), unknown), ("set", lambda: d.set("foo", "a"), unknown),
              ("set", lambda: d.set(["foo"], [1]), unknown), ("set", lambda: d.set(["foo"], ["a"]), unknown),
              ("get", lambda: d.get("foo"), unknown), ("get", lambda: d.get(["foo"]), unknown),
              ("jac_sparsity", lambda: d.jac_sparsity(["foo"], ["x"]), unknown),
              ("compile_fmu", lambda: d.compile_fmu({"nonexistent.c": "sources/nonexistent.c"}), ""),
              ("pack_fmu", lambda: d.pack_fmu({"nonexistent.c": "sources/nonexistent.c"}), ""),
              ("oracle", lambda: d.oracle(True, True, True), "Incompatible options")]
    for name, fun, msg in cases:
      with self.assertInException("Error in DaeBuilder::" + name + " for 'm'"):
        fun()
      with self.assertInException(msg):
        fun()
    g = ca.Function("g", [a], [2 * a])
    d.add_fun(g)
    with self.assertInException("Function 'g' already exists"):
      d.add_fun(g)

  def test_fmux_cstr(self):
    # Symbolic FMUX (JModelica) model description with hierarchical names
    import tempfile, shutil
    for fn in ["cstr.xml", "cstr_old.xml"]:
      with tempfile.TemporaryDirectory() as folder:
        shutil.copy("../../docs/examples/xml_files/" + fn, os.path.join(folder, "modelDescription.xml"))
        dae = ca.DaeBuilder("cstr", folder)
      self.assertEqual(dae.x(), ["cost", "cstr.T", "cstr.c"])
      self.assertEqual(dae.u(), ["u"])
      # Dependent parameters from their binding equations
      d = dae.dependent_fun("d", [], ["d"])()["d"]
      self.checkarray(d[dae.d().index("cstr.F0")], 0.1/60, digits=12)
      f = dae.create("f", ["x", "u", "d"], ["ode"])
      x = ca.SX.sym("x", 3)
      u = ca.SX.sym("u")
      T, c = x[1], x[2]
      F0, c0, V, k0, EdivR, T0 = 0.1/60, 1000, 100, 1.2e9, 8750, 350
      dH, rho, Cp, U, r = -5e4, 1000, 239, 915.6, 0.219
      rate = k0*c*ca.exp(-EdivR/T)
      ode = ca.vertcat(F0*(T0-T)/V - dH/(rho*Cp)*rate + 2*U/(r*rho*Cp)*(u-T), F0*(c0-c)/V - rate)
      f_ref = ca.Function("f_ref", [x, u], [ode])
      test_point = [ca.DM([0, 330, 900]), 290]
      self.checkarray(f(*test_point, d)[1:], f_ref(*test_point), digits=8)

  def test_fmux_expressions(self):
    # Expressions of a symbolic FMUX model description, against SX
    import tempfile
    def qn(name):
      return "".join('<exp:QualifiedNamePart name="%s"/>' % p for p in name.split("."))
    def ident(name): return "<exp:Identifier>%s</exp:Identifier>" % qn(name)
    def op(name, *args): return "<exp:%s>%s</exp:%s>" % (name, "".join(args), name)
    def lit(kind, v): return "<exp:%s>%s</exp:%s>" % (kind, v, kind)
    def var(name, causality="internal", category=None, xn=None):
      s = '<ScalarVariable name="%s" valueReference="0" variability="continuous" causality="%s">' % (name, causality)
      s += '<Real start="0"/><QualifiedName>%s</QualifiedName>' % qn(xn or name)
      if category: s += "<VariableCategory>%s</VariableCategory>" % category
      return s + "</ScalarVariable>"
    def load(rhs):
      vars_ = [var("a.u", "input")]
      eqs = ""
      for i, e in enumerate(rhs):
        vars_ += [var("x%d" % i), var("der(x%d)" % i, category="derivative", xn="x%d" % i)]
        eqs += "<equ:Equation>%s</equ:Equation>" % op("Sub", op("Der", ident("x%d" % i)), e)
      md = ('<?xml version="1.0" encoding="UTF-8"?>\n<fmiModelDescription fmiVersion="1.0" modelName="m" guid="{0}">'
            '<ModelVariables>%s</ModelVariables><equ:DynamicEquations>%s</equ:DynamicEquations></fmiModelDescription>'
            % ("".join(vars_), eqs))
      with tempfile.TemporaryDirectory() as folder:
        with open(os.path.join(folder, "modelDescription.xml"), "w") as f: f.write(md)
        return ca.DaeBuilder("m", folder)
    u, t = ident("a.u"), op("Time")
    u_ = ca.SX.sym("u")
    t_ = ca.SX.sym("t")
    cases = [(op("Add", u, t), u_ + t_), (op("Acos", u), ca.acos(u_)), (op("Asin", u), ca.asin(u_)),
             (op("Atan", u), ca.atan(u_)), (op("Cos", u), ca.cos(u_)), (op("Div", u, t), u_ / t_),
             (op("Exp", u), ca.exp(u_)), (op("Log", u), ca.log(u_)),
             (op("Not", op("LogLt", u, t)), ca.logic_not(u_ < t_)),
             (op("LogLeq", u, t), u_ <= t_), (op("LogGeq", u, t), u_ >= t_), (op("LogGt", u, t), u_ > t_),
             (op("Max", u, t), ca.fmax(u_, t_)), (op("Min", u, t), ca.fmin(u_, t_)), (op("Mul", u, t), u_ * t_),
             (op("Neg", u), -u_), (op("Pow", u, lit("IntegerLiteral", 3)), u_**3), (op("Pre", u), u_),
             (lit("RealLiteral", 1.5), ca.SX(1.5)), (lit("BooleanLiteral", 1), ca.SX(1)),
             (lit("Instant", 2.5), ca.SX(2.5)), (op("Sin", u), ca.sin(u_)), (op("Sqrt", u), ca.sqrt(u_)),
             (op("Sub", u, t), u_ - t_), (op("Tan", u), ca.tan(u_)), (op("TimedVariable", u), u_),
             (op("NoEvent", op("LogLt", u, t), u, t), ca.if_else(u_ < t_, u_, t_)),
             ("<fun:If><fun:Condition>%s</fun:Condition><fun:Statements>%s</fun:Statements>"
              "<fun:Else>%s</fun:Else></fun:If>" % (op("LogGt", u, t), u, t), ca.if_else(u_ > t_, u_, t_))]
    dae = load([e for e, _ in cases])
    self.assertEqual(dae.u(), ["a.u"])
    f = dae.create("f", ["t", "x", "u"], ["ode"])
    f_ref = ca.Function("f_ref", [t_, u_], [ca.vertcat(*[r for _, r in cases])])
    for tv, uv in [(0.7, 0.3), (0.2, 0.6)]:
      self.checkarray(f(tv, 0, uv), f_ref(tv, uv), digits=12)
    for rhs, msg in [(lit("StringLiteral", "hello"), "hello"), (op("Foo", u), "Unknown node: Foo"),
                     ("<fun:Foo/>", "expression is supposed to")]:
      with self.assertInException(msg):
        load([rhs])

  def test_export_import_alg(self):
    # A DAE with algebraic equations through export_fmu and its serialized oracle
    dae = ca.DaeBuilder("dalg")
    x = dae.add("x", "local", "continuous", {"start": 1})
    z = dae.add("z", "local", "continuous")
    u = dae.add("u", "input")
    w = dae.add("w", "local", "continuous")
    dae.eq(w, ca.sin(x))
    dae.eq(dae.der(x), -z + w)
    dae.eq(0, z - x**2 - u)
    files = dae.export_fmu()
    for local in files.keys():
      if local.endswith(".c") or local.endswith(".h"): os.remove(local)
    files = {k: v for k, v in files.items() if os.path.exists(k)}
    path = self.fmu_pack(dae, files, "dalg.fmu")
    dae2 = ca.DaeBuilder("dalg", self.fmu_source(path) if path.endswith(".fmu") else path)
    f = dae.create("f", ["x", "z", "u"], ["ode", "alg"])
    f2 = dae2.create("f", ["x", "z", "u"], ["ode", "alg"])
    for v in [[0.3, 0.2, 0.1], [1.1, -0.4, 2]]:
      for r, r2 in zip(f(*v), f2(*v)):
        self.checkarray(r, r2, digits=12)
    dae2 = None
    gc.collect()
    if os.path.isfile(path): os.remove(path)

  def test_lifted_calls(self):
    # Derivatives with function calls lifted into w match those of the unlifted calls
    a = ca.MX.sym("a")
    b = ca.MX.sym("b")
    g = ca.Function("g", [a, b], [ca.sin(a) * b, a**2 * b, a + 3])
    dae = ca.DaeBuilder("m")
    x = dae.add("x", "local", "continuous")
    u = dae.add("u", "input")
    r = g(x * u, 2.)
    dae.eq(dae.der(x), r[0] + r[1] * u)
    dae.add_lc("l", ["ode", "wdef"])
    dae.lift(True, True)
    self.assertEqual(len(dae.w()), 5)
    s_in = ["x", "u", "w", "lam_ode", "lam_wdef"]
    s_out = ["jac_wdef_w", "hess_l_w_w", "jac_ode_w", "jac_wdef_x", "hess_l_x_w"]
    f_lifted = dae.create("f_lifted", s_in, s_out, False, True)
    f_ref = dae.create("f_ref", s_in, s_out, False, False)
    args = [0.3, 0.7, ca.DM([0.1, 0.2, 0.3, 0.4, 0.5]), 1.3, ca.DM([-1, -0.5, 0.7, 0.5, 1])]
    for name, r_lifted, r_ref in zip(s_out, f_lifted(*args), f_ref(*args)):
      self.checkarray(r_lifted, r_ref, name, digits=12)
    with self.assertInException("Lifted calls cannot be used if dependent variables are eliminated"):
      dae.create("f", ["x", "u"], ["ode"], False, True)

  def test_lifted_calls_cross_hessian(self):
    # Hessian blocks between two lifted inputs of the same call
    a = ca.MX.sym("a")
    b = ca.MX.sym("b")
    g = ca.Function("g", [a, b], [ca.sin(a) * b, a**2 * b, a + 3])
    dae = ca.DaeBuilder("m")
    x = dae.add("x", "local", "continuous")
    u = dae.add("u", "input")
    r = g(x * u, x + u)
    dae.eq(dae.der(x), r[0] + r[1] * u)
    dae.add_lc("l", ["ode", "wdef"])
    dae.lift(True, True)
    self.assertEqual(len(dae.w()), 6)
    s_in = ["x", "u", "w", "lam_ode", "lam_wdef"]
    s_out = ["hess_l_w_w"]
    f_lifted = dae.create("f_lifted", s_in, s_out, False, True)
    f_ref = dae.create("f_ref", s_in, s_out, False, False)
    args = [0.3, 0.7, ca.DM([0.1, 0.2, 0.3, 0.4, 0.5, 0.6]), 1.3,
            ca.DM([-1, -0.5, 0.7, 0.5, 1, 0.2])]
    self.checkarray(f_lifted(*args), f_ref(*args), digits=12)

  def test_set_category_variability(self):
    # Moving variables between categories, directly or via their variability
    dae = ca.DaeBuilder("m")
    x = dae.add("x", "local", "continuous")
    dae.add("q", "local", "continuous")
    dae.add("t2", "local", "continuous")
    u = dae.add("u", "input")
    dae.eq(dae.der(x), -x + u)
    dae.eq(dae.der(dae.var("q")), x)
    dae.eq(dae.der(dae.var("t2")), 1)
    st = lambda n: (dae.category(n), dae.causality(n), dae.variability(n))
    for cat, ref in [("c", ("c", "parameter", "fixed")), ("p", ("p", "parameter", "tunable")),
                     ("u", ("u", "input", "continuous")), ("p", ("p", "parameter", "tunable")),
                     ("c", ("c", "parameter", "fixed")), ("u", ("u", "input", "continuous"))]:
      dae.set_category("u", cat)
      self.assertEqual(st("u"), ref)
    for var, ref in [("fixed", "c"), ("tunable", "p"), ("continuous", "u")]:
      dae.set_variability("u", var)
      self.assertEqual(dae.category("u"), ref)
    for cat in ["u", "p", "c"]:
      dae.set_category("u", cat)
      with self.assertInException("The variability of u, which is of"):
        dae.set_variability("u", "discrete")
    for n, cat in [("q", "q"), ("q", "x"), ("q", "q"), ("t2", "t"), ("q", "t"), ("t2", "x"), ("q", "")]:
      dae.set_category(n, cat)
      self.assertEqual(dae.category(n), cat)
      if (n, cat) == ("q", "t"):
        # The previous time variable, not in any right-hand-side, has no category anymore
        self.assertEqual(dae.category("t2"), "")
    self.assertEqual(dae.all("t"), [])
    with self.assertInException("Cannot change category of x from 'x' to 'q'"):
      dae.set_category("x", "q")
    with self.assertInException("Cannot change variability of x, which is of category 'x'"):
      dae.set_variability("x", "discrete")

  def test_eq_forms(self):
    # Broadcasting, sparse sides and derivatives in right-hand-sides
    dae = ca.DaeBuilder("m")
    X = dae.add("X", "local", "continuous", {"dimension": [2]})
    u = dae.add("u", "input")
    y = dae.add("y", "local", "continuous")
    s = dae.add("s", "local", "continuous")
    dae.eq(dae.der(X), -u)
    dae.eq(y, dae.der(s) + u)
    self.assertEqual(dae.x(), ["X", "s"])
    self.assertEqual(dae.z(), ["der_s"])
    f = dae.create("f", ["x", "z", "u"], ["ode"])
    self.checkarray(f([1, 2, 3], 0.5, 2), ca.DM([-2, -2, 0.5]))
    with self.assertInException("Mismatched dimensions: 2 vs 3"):
      dae.eq(dae.der(X), ca.MX.ones(3))
    with self.assertInException("Left-hand-side must be a column vector"):
      dae.eq(ca.MX.ones(1, 2), 1)
    with self.assertInException("No such option: foo"):
      dae.eq(y, 1, {"foo": 1})
    # An explicit equation followed by an ODE for the same variable
    dae = ca.DaeBuilder("m")
    x = dae.add("x", "local", "continuous")
    dae.eq(x, 3)
    dae.eq(dae.der(x), -x)
    self.assertEqual(dae.x(), ["x"])
    f = dae.create("f", ["x"], ["ode", "alg"])
    self.checkarray(f(1)[0], -1)
    self.checkarray(f(1)[1], -2)
    # Structurally zero sides
    dae = ca.DaeBuilder("m")
    v = dae.add("v", "local", "continuous", {"dimension": [3]})
    dae.eq(dae.der(v), ca.MX(ca.Sparsity(3, 1)))
    dae.eq(ca.MX(ca.Sparsity(1, 1)), v[0])
    f = dae.create("f", ["x"], ["ode", "alg"])
    self.checkarray(f([1, 2, 3])[0], ca.DM.zeros(3))
    self.checkarray(f([1, 2, 3])[1], -1)

  def test_tear(self):
    # Iteration variables from the res__<iv> naming convention move to the end of z
    dae = ca.DaeBuilder("m")
    a = dae.add("a", "local", "continuous")
    b = dae.add("b", "local", "continuous")
    c = dae.add("c", "local", "continuous")
    for n in ["u1", "u2", "u3"]: dae.add(n, "input")
    dae.eq(0, a - 1)
    dae.eq(0, c - 2)
    dae.eq(dae.add("res__b", "local", "continuous"), b - 3)
    dae.eq(dae.add("res__u2", "local", "continuous"), dae.var("u2") - 4)
    dae.eq(dae.add("res__foo", "local", "continuous"), 0)
    self.assertEqual(dae.z(), ["a", "b", "c"])
    with self.assertInAnyOutput("Cannot process residual variable: res__foo"):
      dae.tear()
    self.assertEqual(dae.z(), ["a", "c", "b", "u2"])
    self.assertEqual(dae.u(), ["u1", "u3"])
    # Hold markers: unknown ones are skipped, known ones are not supported
    dae = ca.DaeBuilder("m")
    a = dae.add("a", "local", "continuous")
    b = dae.add("b", "local", "continuous")
    for n in ["hr", "hi"]: dae.add(n, "parameter", "fixed")
    dae.eq(0, a - 1)
    dae.eq(dae.add("res__b__hr__hi", "local", "continuous"), b - 3)
    for n in ["res__a__foo", "res__a__hr__foo"]:
      dae.eq(dae.add(n, "local", "continuous"), 0)
    with self.assertOutputs([], ["Cannot process residual variable: res__a__foo",
                                 "Cannot process residual variable: res__a__hr__foo",
                                 "Failed to evaluate hold variables"]):
      dae.tear()
    self.assertEqual(dae.z(), ["a", "b"])

  def test_sort_eliminate(self):
    # Dependent variables defined out of order, scalar and vector-valued
    for opts in [{}, {"dimension": [2]}]:
      dae = ca.DaeBuilder("m")
      x = dae.add("x", "local", "continuous", opts)
      u = dae.add("u", "input")
      w2 = dae.add("w2", "local", "continuous", opts)
      w1 = dae.add("w1", "local", "continuous", opts)
      q = dae.add("q", "local", "continuous")
      dae.eq(w2, 2 * w1)
      dae.eq(w1, x + u)
      dae.eq(dae.der(x), -w2)
      dae.eq(dae.der(q), u)
      self.assertEqual(dae.w(), ["w2", "w1", "der(x)", "der(q)"])
      dae.sort("w")
      self.assertEqual(dae.w(), ["w1", "w2", "der(x)", "der(q)"])
      f_ref = dae.create("f_ref", ["x", "u"], ["ode"])
      dae.eliminate("w")
      self.assertEqual(dae.w(), [])
      f = dae.create("f", ["x", "q", "u"], ["ode"])
      self.checkarray(f(1, 0, 2)[:-1], f_ref(1, 2)[:-1])
      self.checkarray(f(1, 0, 2)[-1], 2)
      # Time derivative of an expression, with der(x) now eliminated
      F = ca.Function("F", [x, u], [dae.der(3 * x + x * x)])
      self.checkarray(F(1, 2), ca.DM.ones(x.size1()) * (3 + 2 * 1) * -2 * (1 + 2))
      for fun, msg in [(dae.sort, "Sorting not supported for category x"),
                       (dae.eliminate, "Elimination not supported for category x")]:
        with self.assertInException(msg):
          fun("x")

  @memory_heavy() # FMU has a memleak
  def test_fmu_derivative_options(self):
    # Jacobians and Hessians of the reference FMUs with the FmuFunction options
    x0 = ca.SX.sym("x0")
    x1 = ca.SX.sym("x1")
    x = ca.vertcat(x0, x1)
    lam = ca.SX.sym("lam", 2)
    ode = ca.vertcat(x1, (1 - x0 * x0) * x1 - x0)
    J_ref = ca.Function("J_ref", [x], [ca.jacobian(ode, x)])
    H_ref = ca.Function("H_ref", [x, lam], [ca.hessian(ca.dot(lam, ode), x)[0]])
    pt = ca.DM([1.1, 1.3])
    lv = ca.DM([0.7, -0.4])
    fd = {"uses_directional_derivatives": False}
    for name in ["VanDerPol2", "VanDerPol3"]:
      fmu_file = "../data/" + name + ".fmu"
      if not os.path.exists(fmu_file):
        print("Skipping test_fmu_derivative_options, resource not available")
        return
      dae = ca.DaeBuilder("vdp", self.fmu_source(fmu_file))
      import tempfile, shutil
      tmp = tempfile.mkdtemp()
      self.addCleanup(shutil.rmtree, tmp, True)
      val_file = os.path.join(tmp, "val.txt")
      cases = [({}, 6), (dict(fd, fd_method="central"), 3), (dict(fd, fd_method="smoothing"), 3),
               ({"validate_forward": True, "validate_ad_file": val_file}, 6), ({"validate_hessian": True}, 6),
               ({"make_symmetric": False}, 6), ({"new_jacobian": False, "new_hessian": False, "new_forward": False}, 6),
               ({"hessian_coloring": False}, 6), ({"parallelization": "thread"}, 6), ({"print_progress": True}, 6),
               ({"step": 1e-5, "fd_flip": True}, 5)]
      if name == "VanDerPol2":
        # One-sided differences: for FMI 3 the diagonal Hessian entries are off by a factor 1.5
        cases += [(fd, 3), (dict(fd, fd_method="backward"), 3), ({"enable_ad": False}, 3)]
      for opts, digits in cases:
        f = dae.create("f", ["x"], ["ode"], opts)
        self.checkarray(f.jacobian()(pt, 0), J_ref(pt), str(opts), digits=digits)
        H = dae.create("h", ["x", "adj_ode"], ["jac_adj_x_x"], opts)
        self.checkarray(ca.densify(H(pt, lv)), H_ref(pt, lv), str(opts), digits=digits)
      self.assertTrue(os.path.exists(val_file))
      with self.assertInException("Inconsistent options"):
        dae.create("f", ["x"], ["ode"], dict(fd, validate_forward=True))

  def test_transition(self):
    self.message("DaeBuilder: transition functions of when equations")
    dae = ca.DaeBuilder("ball")
    self.assertTrue(dae.transition("tr").is_null())
    h = dae.add("h")
    v = dae.add("v")
    dae.eq(dae.der(h), v)
    dae.eq(dae.der(v), -9.81)
    dae.when(h < 0, [dae.reinit("v", -0.8 * v)])
    # A single event: dummy index input
    f = dae.transition("tr")
    self.assertEqual(f.name_in(), ["index", "t", "x", "z", "p", "u"])
    self.checkarray(f(0, 0, [-0.1, -3], 0, 0, 0)[0], ca.DM([-0.1, 2.4]))
    dae.when(v < -10, [dae.reinit("h", 5)])
    # Several events: switch over the event index
    f = dae.transition("tr")
    for i, ref in [(0, [-0.1, 2.4]), (1, [5, -3])]:
      self.checkarray(f(i, 0, [-0.1, -3], 0, 0, 0)[0], ca.DM(ref))
      fi = dae.transition("tr", i)
      self.assertEqual(fi.name_in(), ["t", "x", "z", "p", "u"])
      self.checkarray(fi(0, [-0.1, -3], 0, 0, 0)[0], ca.DM(ref))

  def test_reorder(self):
    self.message("DaeBuilder: reorder, initial and when equations in disp")
    dae = ca.DaeBuilder("m")
    a = dae.add("a")
    b = dae.add("b")
    c = dae.add("c")
    dae.eq(dae.der(a), b)
    dae.eq(dae.der(b), -a)
    dae.eq(dae.der(c), a)
    dae.reorder("x", ["c", "a", "b"])
    self.assertEqual(dae.x(), ["c", "a", "b"])
    self.checkarray(dae.create("f", ["x"], ["ode"])([1, 2, 3]), ca.DM([2, 3, -2]))
    with self.assertInException("Cannot reorder x: 2 elements provided for 3 components"):
      dae.reorder("x", ["c", "a"])
    with self.assertInException("Cannot reorder x: b is missing"):
      dae.reorder("x", ["c", "a", "a"])
    dae.set_init("a", 2 * b)
    self.assertEqual([str(e) for e in dae.init_lhs()], ["a"])
    self.assertTrue(ca.is_equal(dae.init_rhs()[0], 2 * b, 1))
    dae.when(a < 0, [dae.reinit("b", 0)])
    with self.assertOutput(["Initial equations:", "a := (2.*b)", "When equations:", "b := 0"], []):
      dae.disp(True)

  def test_set_get_reset(self):
    self.message("DaeBuilder: string values, reset and functions of dependent variables")
    dae = ca.DaeBuilder("m")
    dae.add("s", "local", {"type": "String"})
    dae.add("t", "local", {"type": "String"})
    x = dae.add("x")
    w = dae.add("w")
    dae.eq(w, 2 * x)
    dae.eq(dae.der(x), w)
    dae.set("s", "foo")
    self.assertEqual(dae.get("s"), "foo")
    dae.set(["s", "t"], ["a", "b"])
    dae.set("x", 3.)
    self.assertEqual(dae.get(["s", "t", "x"]), ["a", "b", 3])
    dae.reset()
    r = dae.get(["s", "x"])
    self.assertEqual(r[0], "")
    self.assertFalse(ca.DM(r[1]).is_regular())
    with self.assertInException("Dimension mismatch"):
      dae.set(["s"], ["a", "b"])
    g = dae.add_fun("g", ["x"], ["w"])
    self.checkarray(g(3), 6)
    self.assertTrue(dae.has_fun("g"))
    self.assertFalse(dae.has_fun("h"))
    self.assertEqual(dae.fun("g").name(), "g")
    with self.assertInException("Cannot find dependent 'x'"):
      dae.add_fun("h", ["x"], ["x"])
    with self.assertInException("No such function: 'h'"):
      dae.fun("h")

  def test_accessors(self):
    self.message("DaeBuilder: sizes, variable meta data, default experiment and set_all")
    dae = ca.DaeBuilder("m")
    dae.add("t", "independent")
    x = dae.add("x")
    q = dae.add("q")
    z = dae.add("z")
    u = dae.add("u", "input")
    dae.add("p", "parameter", "tunable")
    dae.add("c", "parameter", "fixed")
    y = dae.add("y", "output")
    w = dae.add("w")
    dae.eq(w, x * u)
    dae.eq(dae.der(x), w)
    dae.eq(dae.der(q), x**2)
    dae.eq(0, z - x)
    dae.eq(y, x + z)
    dae.when(x < 0, [dae.reinit("x", 1)])
    sizes = [dae.nx(), dae.nz(), dae.nq(), dae.nzero(), dae.ny(), dae.nu(), dae.np(), dae.nc(), dae.nd(), dae.nw()]
    self.assertEqual(sizes, [2, 1, 0, 1, 1, 1, 1, 1, 0, 4])
    self.assertTrue(dae.has_t())
    self.assertTrue(dae.symbolic())
    self.assertEqual(dae.der(), ["der(x)", "der(q)"])
    self.assertEqual(dae.der(["x", "q"]), ["der(x)", "der(q)"])
    self.assertEqual(dae.initial_unknowns(), [])
    self.assertEqual(dae.all()[:9], ["t", "x", "q", "z", "u", "p", "c", "y", "w"])
    self.assertEqual(dae.ddef(), [])
    self.assertEqual([str(e) for e in dae.wdef()], ["(x*u)", "w", "sq(x)", "(x+z)"])
    self.assertEqual(str(dae.beq("w")), "(x*u)")
    self.assertEqual(str(dae.der(ca.vertcat(x, q))), "vertcat(der(x), der(q))")
    self.assertEqual(str(dae.der(2 * x)), "(2.*der(x))")
    with self.assertOutputs([], ["DaeBuilder::pre has not been implemented"]):
      self.assertEqual(dae.pre(["x"]), ["x"])
      self.assertEqual(str(dae.pre(x)), "x")
    dae.sanity_check()
    # Variable meta data
    dae.set_value_reference("x", 42)
    dae.set_description("x", "state")
    dae.set_unit("x", "m")
    dae.set_display_unit("x", "mm")
    self.assertEqual([dae.value_reference("x"), dae.description("x"), dae.unit("x"), dae.display_unit("x")],
                     [42, "state", "m", "mm"])
    self.assertEqual([dae.type("x"), dae.type("x", 2), dae.dimension("x"), dae.categories("x")],
                     ["Float64", "real", [1], ["x"]])
    dae.set_type("u", "Int32")
    self.assertEqual([dae.type("u"), dae.type("u", 2)], ["Int32", "integer"])
    self.assertEqual(dae.initial("y"), "calculated")
    dae.set_initial("y", "exact")
    self.assertEqual(dae.initial("y"), "exact")
    dae.set_min(["q"], [1])
    dae.set_max("q", 3)
    dae.set_max(["q"], [4])
    dae.set_nominal("q", 5)
    dae.set_nominal(["q"], [6])
    dae.set_start("q", [7])
    dae.set_start(["q"], [8])
    self.assertEqual([dae.min("q"), dae.max(["q"]), dae.nominal("q"), dae.start(["q"])], [1, [4], 6, [8]])
    # Default experiment
    for a in ["start_time", "stop_time", "tolerance", "step_size"]:
      self.assertFalse(ca.DM(getattr(dae, a)()).is_regular())
      getattr(dae, "set_" + a)(0.5)
      self.assertEqual(getattr(dae, a)(), 0.5)
    # Change category contents
    dae.set_all("y", ["x"])
    self.assertEqual(dae.y(), ["x"])
    dae.set_all("p", [])
    self.assertEqual(dae.c(), ["c", "p"])
    dae.set_all("x", ["x"])
    self.assertEqual(dae.x(), ["x"])
    for v, msg in [("u", "Duplicate names"), ("ode", "Setting category 'ode' not supported"),
                   ("w", "Cannot automatically remove 'w' from category 'w'")]:
      with self.assertInException(msg):
        dae.set_all(v, ["u", "u"] if v == "u" else [])
    self.assertEqual(dae.fun(), [])

  def test_attributes(self):
    self.message("DaeBuilder: attributes of scalar and vector-valued variables")
    dae = ca.DaeBuilder("m")
    v = dae.add("v", "local", "continuous", {"dimension": [3]})
    s = dae.add("s", "local", "continuous")
    dae.set_attribute("start", "v", 2.0)
    self.assertEqual(dae.attribute("start", ["v"]), [2, 2, 2])
    dae.set_attribute("start", ["v", "s"], [1, 2, 3, 4])
    self.assertEqual(dae.attribute("start", ["v", "s"]), [1, 2, 3, 4])
    self.assertEqual(dae.attribute("start", "s"), 4)
    dae.set_attribute("value", ["v"], [5, 6, 7])
    self.assertEqual(dae.attribute("value", ["v"]), [5, 6, 7])
    dae.set_attribute("value", "v", 1.0)
    self.assertEqual(dae.attribute("value", ["v"]), [1, 1, 1])
    dae.set_attribute("min", ["v", "s"], [-1, -2])
    self.assertEqual(dae.attribute("min", ["s"]), [-2])
    dae.set_attribute("max", "s", 3.0)
    dae.set_attribute("nominal", "s", 5.0)
    self.assertEqual([dae.attribute(a, "s") for a in ["max", "nominal"]], [3, 5])
    for fun, msg in [(lambda: dae.attribute("min", ["v"]), "Variable v is not scalar"),
                     (lambda: dae.attribute("min", "v"), "Variable v is not scalar"),
                     (lambda: dae.set_attribute("min", ["v", "s"], [1, 2, 3]),
                      "Argument is of length 3, expected number of elements (2) or number of variables (2)"),
                     (lambda: dae.attribute("stringvalue", "s"), "Cannot handle: stringvalue"),
                     (lambda: dae.attribute("stringvalue", ["s"]), "Cannot handle: stringvalue"),
                     (lambda: dae.set_attribute("stringvalue", "s", 1.0), "Cannot handle: stringvalue")]:
      with self.assertInException(msg):
        fun()

  @memory_heavy() # FMU has a memleak
  def test_fmu_derivative_options2(self):
    self.message("FmuFunction: seeds, adjoints, validation reports, io schemes and change_option")
    x0 = ca.SX.sym("x0")
    x1 = ca.SX.sym("x1")
    x = ca.vertcat(x0, x1)
    lam = ca.SX.sym("lam", 2)
    ode = ca.vertcat(x1, (1 - x0 * x0) * x1 - x0)
    J_ref = ca.Function("J_ref", [x], [ca.jacobian(ode, x)])
    H_ref = ca.Function("H_ref", [x, lam], [ca.hessian(ca.dot(lam, ode), x)[0]])
    pt = ca.DM([1.1, 1.3])
    lv = ca.DM([0.7, -0.4])
    import tempfile, shutil
    tmp = tempfile.mkdtemp()
    self.addCleanup(shutil.rmtree, tmp, True)
    for name in ["VanDerPol2", "VanDerPol3"]:
      fmu_file = "../data/" + name + ".fmu"
      if not os.path.exists(fmu_file):
        print("Skipping test_fmu_derivative_options2, resource not available")
        return
      dae = ca.DaeBuilder("vdp", self.fmu_source(fmu_file))
      fmi3 = name == "VanDerPol3"
      cases = [{"nfwd": 2, "nadj": 2}, {"asymmetric_hessian_coloring": True},
               {"enable_forward_jacobian": True}, {"parallelization": "serial"}]
      if fmi3:
        cases += [{"uses_adjoint_derivatives": True}, {"enable_adjoint_hessian": True},
                  {"enable_adjoint_jacobian": True}]
      else:
        for opts, msg in [({"uses_adjoint_derivatives": True}, "FMU does not provide support for adjoint derivatives"),
                          ({"enable_adjoint_jacobian": True}, "Inconsistent options")]:
          with self.assertInException(msg):
            dae.create("f", ["x"], ["ode"], opts)
      for opts in cases:
        f = dae.create("f", ["x"], ["ode"], opts)
        self.checkarray(f.jacobian()(pt, 0), J_ref(pt), str(opts), digits=6)
        self.checkarray(f.reverse(1)(pt, 0, lv), ca.mtimes(J_ref(pt).T, lv), str(opts), digits=6)
        H = dae.create("h", ["x", "adj_ode"], ["jac_adj_x_x"], opts)
        self.checkarray(ca.densify(H(pt, lv)), H_ref(pt, lv), str(opts), digits=6)
      if not fmi3:
        with self.assertInException("Adjoint derivatives not supported for Fmu2"):
          dae.create("h", ["x", "adj_ode"], ["jac_adj_x_x"], {"enable_adjoint_hessian": True})(pt, lv)
      # Deprecated option names
      for old, new in [("validate_ad", "validate_forward"), ("check_hessian", "validate_hessian")]:
        with self.assertOutputs([], ["Option '%s' has been renamed '%s'" % (old, new)]):
          dae.create("f", ["x"], ["ode"], {old: True})
      # AD vs FD discrepancies, as warnings or to a file (new points: the FMU caches evaluations)
      opts = {"validate_forward": True, "reltol": 1e-30, "abstol": 0}
      with self.assertOutputs([], ["Inconsistent derivatives of der(x1) w.r.t. x0", "Values for step size"]):
        dae.create("f", ["x", "adj_ode"], ["jac_adj_x_x"], opts)(ca.DM([1.2, 0.9]), lv)
      val_file = os.path.join(tmp, name + "_val.txt")
      dae.create("f", ["x", "adj_ode"], ["jac_adj_x_x"], dict(opts, validate_ad_file=val_file))(ca.DM([1.3, 0.8]), lv)
      with open(val_file) as vf:
        self.assertTrue(vf.read().startswith("Output Input Value Nominal Min Max AD FD Step Offset Stencil\nder("))
      # Jacobian, forward and adjoint io schemes
      g = dae.create("g", ["x"], ["jac_ode_x", "ode"])
      Jg, og = g(pt)
      self.checkarray(Jg, J_ref(pt))
      self.checkarray(og, ca.DM([1.3, -1.373]), digits=12)
      g = dae.create("g", ["x", "fwd_x"], ["fwd_ode"])
      self.checkarray(g(pt, lv), ca.mtimes(J_ref(pt), lv), digits=6)
      g = dae.create("g", ["x", "adj_ode"], ["jac_adj_x_x", "jac_adj_x_adj_ode"])
      self.checkarray(ca.densify(g(pt, lv)[0]), H_ref(pt, lv), digits=6)
      self.checkarray(ca.densify(g(pt, lv)[1]), J_ref(pt).T, digits=6)
      for n_in, n_out, msg in [(["x"], ["foo"], "Unsupported output: 'foo'"),
                               (["foo"], ["ode"], "Unsupported input: 'foo'"),
                               (["x"], ["jac_foo_x"], "Unsupported output: 'foo'")]:
        with self.assertInException(msg):
          dae.create("g", n_in, n_out)
      # Options changed after construction
      f = dae.create("f", ["x"], ["ode"])
      for o, v in [("print_progress", True), ("step", 1e-5), ("fd_method", "central"),
                   ("uses_directional_derivatives", False), ("enable_forward_jacobian", True),
                   ("fd_flip", True), ("make_symmetric", False)]:
        f.change_option(o, v)
      with self.assertOutput(["Jacobian calculation, thread 1/1: Seeding variable 2/2"], []):
        self.checkarray(f.jacobian()(pt, 0), J_ref(pt), digits=6)
      with self.assertInException("Can only change Hessian coloring if both colorings are available"):
        f.change_option("hessian_coloring", False)
      for o in ["uses_adjoint_derivatives", "enable_adjoint_hessian"]:
        if fmi3:
          f.change_option(o, True)
        else:
          with self.assertInException("FMU does not provide support for adjoint derivatives"):
            f.change_option(o, True)

  @memory_heavy() # FMU has a memleak
  def test_fmu_parameters(self):
    self.message("FMU: parameter values passed before initialization, get and aux")
    x0 = ca.SX.sym("x0")
    x1 = ca.SX.sym("x1")
    mu = ca.SX.sym("mu")
    x = ca.vertcat(x0, x1)
    f_ref = ca.Function("f_ref", [x, mu], [ca.vertcat(x1, mu * (1 - x0 * x0) * x1 - x0)])
    pt = ca.DM([1.1, 1.3])
    for name in ["VanDerPol2", "VanDerPol3"]:
      fmu_file = "../data/" + name + ".fmu"
      if not os.path.exists(fmu_file):
        print("Skipping test_fmu_parameters, resource not available")
        return
      dae = ca.DaeBuilder("vdp", self.fmu_source(fmu_file))
      self.assertEqual(dae.get(["x0", "x1", "mu"]), [2, 0, 1])
      dae.set("mu", 2.0)
      self.checkarray(dae.create("f", ["x"], ["ode"])(pt), f_ref(pt, 2), digits=12)
      self.assertEqual(dae.get(["mu", "x0"]), [2, 2])
      stats = dae.create("f", ["x"], ["ode"], {"aux": ["mu", "der(x0)"]}).stats()
      self.assertEqual(stats["aux"], {"mu": 2, "der(x0)": 0})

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

  def test_transition_single_event_index(self):
    dae = ca.DaeBuilder('bb')
    h = dae.add('h', dict(start=5))
    v = dae.add('v', dict(start=0))
    dae.eq(dae.der(h), v)
    dae.eq(dae.der(v), -9.81)
    dae.when(h < 0, [dae.reinit('v', -0.8*v)])
    f = dae.transition('tr')
    self.assertEqual(f.size_in(0), (1, 1))
    self.assertEqual(f.nnz_in(0), 0)
    self.checkarray(f(index=0, x=ca.vertcat(0, -2))["post_x"], ca.DM([0, 1.6]))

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


  def test_sort_reversed_dependencies(self):
    # sort returned early when each variable depended only on later ones
    dae = ca.DaeBuilder('d')
    x = dae.add('x', 'input')
    w0 = dae.add('w0', 'local')
    w1 = dae.add('w1', 'local')
    w2 = dae.add('w2', 'local')
    dae.eq(w0, w1 + 1)
    dae.eq(w1, w2 * 3)
    dae.eq(w2, 2 * x)
    dae.sort('w')
    self.assertEqual(dae.w(), ['w2', 'w1', 'w0'])
    dae.sort('w')
    self.assertEqual(dae.w(), ['w2', 'w1', 'w0'])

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
