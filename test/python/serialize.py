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
#LH9JCUD52HXU
import casadi as ca
import os
import casadi as c
import numpy
import unittest
from types import *
from helpers import casadiTestCase, memory_heavy
import random
from collections import defaultdict
import sys
import pickle
import struct

def encode_bytes(b):
    return "".join(chr(97 + c % 16) + chr(97 + c // 16) for c in b)

class FooSX():
    def __init__(self):
        self.a = ca.SX.sym("a")
        self.b = self.a +1

class FooMX():
    def __init__(self):
        self.a = ca.MX.sym("a")
        self.b = self.a +1
        
class SerializeTests(casadiTestCase):


  @memory_heavy()
  def test_compat(self):
  
    dir = "serialize_3.5.5"
    if not os.path.isdir(dir):
        return
    
    errors = {}
    
    inputs = defaultdict(list)
    outputs = defaultdict(list)
    names = os.listdir(dir)
    functions = [n for n in names if n.endswith(".casadi")]
    for n in names:
        data = inputs if "_in" in n else outputs
        data[n.split("_")[0]].append(n)
    for fun in functions:
      try:
          f = ca.Function.load(os.path.join(dir,fun))
      except Exception as e:
          if "DllLibrary::init_handle" in str(e):
            continue
          if "DeSerialization of Integrator failed" in str(e):
            continue
          if "DeSerialization of Rootfinder failed" in str(e):
            continue
          
          msg = str(e)
          skip = False
          for token in msg.split():
            if token.startswith("libcasadi_"):
              parts = token.strip("'\"").split("_", 2)
              if len(parts) == 3:
                kind, plugin = parts[1], parts[2]
                checker = getattr(ca, "has_" + kind, None)
                if checker and not checker(plugin):
                  skip = True
                  break
          if skip:
            continue
          raise Exception(msg)

      key = fun.split(".")[0]
      for in_name,out_name in zip(sorted(inputs[key]),sorted(outputs[key])):
          inp = f.generate_in(os.path.join(dir,in_name))
          outp_ref = f.generate_out(os.path.join(dir,out_name))
          outp = f.call(inp)
          self.assertEqual(len(outp),len(outp_ref))
          for name,o,o_ref in zip(f.name_out(),outp,outp_ref):
            digits = 15
            if "SuperscsInterface" in str(f):
                # issue #3339: references predate superscs multipliers
                if name.startswith("lam_"): continue
                digits = 7
            if sys.platform=="darwin":
                digits = 7 # Bug?
            if sys.platform=="win32":
                digits = 7 # Bug?
            self.checkarray(o,o_ref,digits=digits,failmessage=fun+"/"+str(f))
            
  def test_identity(self):
    obj = ["foo",{"foo":"bar"},[{"a":3},{"b":9}],["a",5],{"foo": ["a",5]},{"foo": [["a",5],["b",2]]},[["a",5],["b",2]],[[["a",5],["b",2]]]]
    
    def check_equal(a,b):
        if isinstance(a,dict):
            assert list(sorted(a.keys()))==list(sorted(b.keys()))
            for k in a.keys():
                check_equal(a[k],b[k])
        elif isinstance(a,list):
            assert(len(a)==len(b))
            for i in range(len(a)):
                check_equal(a[i],b[i])
        else:
            assert a==b
        
    for e in obj:
        ss = ca.StringSerializer()
        ss.pack(e)
        
        ds = ca.StringDeserializer(ss.encode())
        r = ds.unpack()
        
        print(e,r)
        check_equal(e,r)
      
      
  def test_pickling_context(self):
    for f in [FooSX(),FooMX()]:
    
        with self.assertInException("ca.global_pickle_context"):
            pickle.dumps(f)

        with ca.global_pickle_context():
            serialized = pickle.dumps(f)

        with self.assertInException("ca.global_unpickle_context"):
            pickle.loads(serialized)

        with ca.global_unpickle_context():
            f_ref = pickle.loads(serialized)
            
        self.checkarray(ca.evalf(ca.jacobian(f_ref.b,f_ref.a)),1)

  def test_typed_unpack(self):
    self.message("Serializer: typed unpack of every serialization type")
    x = ca.MX.sym("x", 2)
    xs = ca.SX.sym("x", 2)
    f = ca.Function("f", [x], [2*x])
    ls = ca.Linsol("ls", "qr", ca.Sparsity.dense(2, 2))
    cases = [("sparsity", ca.Sparsity.lower(3)), ("dm", ca.DM([1, 2])), ("linsol", ls), ("function", f),
             ("generictype", {"a": 3}), ("int", 5), ("double", 2.5), ("string", "foo"), ("mx", x), ("sx", xs),
             ("sparsity_vector", [ca.Sparsity.dense(2), ca.Sparsity.diag(2)]), ("dm_vector", [ca.DM(1), ca.DM([3, 4])]),
             ("function_vector", [f, f]), ("generictype_vector", [{"a": 1}, {"b": "c"}]),
             ("double_vector", [1.5, 2.5]), ("string_vector", ["a", "b"]), ("mx_vector", [x, 2*x]),
             ("sx_vector", [xs, 2*xs])]
    ss = ca.StringSerializer()
    for _, o in cases:
      ss.pack(o)
    ds = ca.StringDeserializer(ss.encode())
    for t, o in cases:
      r = getattr(ds, "unpack_" + t)()
      self.assertEqual(str(r), str(o))

    # Temporaries packed one after another must not alias
    ss = ca.StringSerializer()
    for i in range(5):
      ss.pack({"a": i})
      ss.pack(ca.Sparsity.dense(i+1))
    ds = ca.StringDeserializer(ss.encode())
    for i in range(5):
      self.assertEqual(ds.unpack(), {"a": i})
      self.assertEqual(ds.unpack().size1(), i+1)

    # A type mismatch names both types
    for t, o in cases:
      ss = ca.StringSerializer()
      ss.pack(o)
      ds = ca.StringDeserializer(ss.encode())
      wrong = "dm" if t != "dm" else "sparsity"
      with self.assertInException("Expected to find a '%s', but encountered a '%s' instead." % (wrong, t)):
        getattr(ds, "unpack_" + wrong)()

    # Messages over a connected serializer/deserializer pair
    ss = ca.StringSerializer()
    ss.pack(x)
    ds = ca.StringDeserializer(ss.encode())
    ss.connect(ds)
    ds.connect(ss)
    x1 = ds.unpack()
    ss.pack(ca.sin(x))
    ds.decode(ss.encode())
    self.assertEqual(str(ds.unpack()), "sin(x)")
    ss.reset()
    ds.reset()

    with self.assertInException("Unknown option: 'foo'"):
      ca.StringSerializer({"foo": 1})
    with self.assertInException("Could not open 'nonexist.bin'"):
      ca.FileDeserializer("nonexist.bin")
    ss = ca.StringSerializer()
    ss.pack(1)
    ss.pack(2)
    ds = ca.StringDeserializer(ss.encode())
    ds.unpack()
    with self.assertInException("current string not fully consumed yet"):
      ds.decode("abc")

  
  
  def test_truncated(self):
    x = ca.SX.sym("x", 2)
    f = ca.Function("f", [x], [ca.sin(x)*x[0]])
    s = f.serialize()
    for n in [40, 41, 100, len(s)//2, len(s)-1]:
      with self.assertInException("unexpected end of stream"):
        ca.Function.deserialize(s[:n])
    ss = ca.StringSerializer()
    ss.pack(ca.DM([1, 2, 3]))
    s = ss.encode()
    with self.assertInException("unexpected end of stream"):
      ca.StringDeserializer(s[:-3]).unpack()
    # Data too short to hold the sanity check still fails it
    for s in ["not a function", "abc"]:
      with self.assertInException("sanity check failed"):
        ca.Function.deserialize(s)

  def test_reference_of_other_type(self):
    x = ca.SX.sym("x")
    ss = ca.StringSerializer()
    ss.pack(ca.Sparsity.lower(3))
    ss.pack(x*x)
    # Let the reference to x point to the sparsity pattern instead
    s = ss.encode().replace(encode_bytes(b"r" + struct.pack("<q", 2)), encode_bytes(b"r" + struct.pack("<q", 0)))
    ds = ca.StringDeserializer(s)
    ds.unpack()
    with self.assertInException("reference to an object of another type"):
      ds.unpack()

  def test_mx_op_code(self):
    x = ca.MX.sym("x")
    for e, kind, codes in [(ca.sin(x), "Unary", [ca.OP_ADD, -1]), (x*ca.sin(x), "Binary", [ca.OP_SIN])]:
      tag = encode_bytes((kind + "MX::op").encode())
      s = ca.Function("f", [x], [e]).serialize({"debug": True})
      # Operation code follows the tag and an 'i' decoration
      i = s.find(tag) + len(tag) + 2
      for c in codes:
        with self.assertInException("Not a " + kind.lower() + " operation"):
          ca.Function.deserialize(s[:i] + encode_bytes(struct.pack("<i", c)) + s[i+8:])

  def test_linsol_qr_permutation(self):
    A = ca.MX.sym("A", 3, 3)
    b = ca.MX.sym("b", 3)
    s = ca.Function("f", [A, b], [ca.solve(A, b, "qr")]).serialize()
    p = encode_bytes(struct.pack("<qqqq", 3, 0, 1, 2))
    i = s.rfind(p)
    with self.assertInException("invalid permutations"):
      ca.Function.deserialize(s[:i] + encode_bytes(struct.pack("<qqqq", 3, 1000000, 0, 1)) + s[i+len(p):])

  def test_resource(self):
    self.message("Resource: directory resources")
    r = ca.Resource("../data")
    self.assertEqual(str(r), 'DirResource("../data")')
    self.assertEqual(r.path(), "../data")
    self.assertEqual(r.class_name(), "DirResource")
    self.assertEqual(str(ca.Resource("")), 'DirResource("")')
    r.change_option("serialize_mode", "embed")
    r.change_option("serialize_mode", "link")
    with self.assertInException("Invalid serialization mode: foo. Pick 'link' or 'embed'."):
      r.change_option("serialize_mode", "foo")
    with self.assertInException("Option 'foo' does not exist"):
      r.change_option("foo", 1)
    if ca.has_filesystem("ghc") and not ca.has_archiver("libzip"):
      with self.assertInException("manually unzip it into a directory"):
        ca.Resource("../data/vdp.fmu")

if __name__ == '__main__':
    unittest.main()
