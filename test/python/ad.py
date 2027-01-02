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
from numpy import random, array
import unittest
from types import *
from helpers import casadiTestCase, codegen_check_digits, hessian_old, jacobian_old, known_bug, memory_heavy
import itertools
import os
import sys
import warnings

warnings.filterwarnings("ignore",category=DeprecationWarning)

class ADtests(casadiTestCase):

  def setUp(self):
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    z=ca.SX.sym("z")
    w=ca.SX.sym("w")

    out=ca.SX(6,1)
    out[0,0]=x
    out[2,0]=x+2*y**2
    out[4,0]=x+2*y**3+3*z**4
    out[5,0]=w

    inp=ca.SX(6,1)
    inp[0,0]=x
    inp[2,0]=y
    inp[4,0]=z
    inp[5,0]=w

    sp = ca.Sparsity(1,6,[0, 1, 1, 2, 2, 3, 4],[0, 0, 0, 0]).T
    spT = ca.Sparsity(6,1,[0, 4],[0, 2, 4, 5]).T

    self.sxinputs = {
       "column" : {
            "dense": [ca.vertcat(*[x,y,z,w])],
            "sparse": [inp] }
        , "row": {
            "dense":  [ca.vertcat(*[x,y,z,w]).T],
            "sparse": [inp.T]
       }, "matrix": {
          "dense": [c.reshape(ca.vertcat(*[x,y,z,w]),2,2)],
          "sparse": [c.reshape(inp,3,2)]
        }
    }

    self.mxinputs = {
       "column" : {
            "dense": [ca.MX.sym("xyzw",4,1)],
            "sparse": [ca.MX.sym("xyzw",sp)]
        },
        "row" : {
            "dense": [ca.MX.sym("xyzw",1,4)],
            "sparse": [ca.MX.sym("xyzw",spT)]
        },
        "matrix": {
            "dense": [ca.MX.sym("xyzw",2,2)],
            "sparse": [ca.MX.sym("xyzw",c.reshape(inp,3,2).sparsity())]
        }
    }

    def temp1(xyz):
      X=ca.MX(6,1)
      X[0,0]=xyz.nz[0]
      X[2,0]=xyz.nz[0]+2*xyz.nz[1]**2
      X[4,0]=xyz.nz[0]+2*xyz.nz[1]**3+3*xyz.nz[2]**4
      X[5,0]=xyz.nz[3]
      return [X]

    def temp2(xyz):
      X=ca.MX(1,6)
      X[0,0]=xyz.nz[0]
      X[0,2]=xyz.nz[0]+2*xyz.nz[1]**2
      X[0,4]=xyz.nz[0]+2*xyz.nz[1]**3+3*xyz.nz[2]**4
      X[0,5]=xyz.nz[3]
      return [X]

    def testje(xyz):
      print(ca.vertcat(*[xyz.nz[0],xyz.nz[0]+2*xyz.nz[1]**2,xyz.nz[0]+2*xyz.nz[1]**3+3*xyz.nz[2]**4,xyz.nz[3]]).shape)

    self.mxoutputs = {
       "column": {
        "dense":  lambda xyz: [ca.vertcat(*[xyz.nz[0],xyz.nz[0]+2*xyz.nz[1]**2,xyz.nz[0]+2*xyz.nz[1]**3+3*xyz.nz[2]**4,xyz.nz[3]])],
        "sparse": temp1
        }, "row": {
        "dense": lambda xyz: [ca.horzcat(*[xyz.nz[0],xyz.nz[0]+2*xyz.nz[1]**2,xyz.nz[0]+2*xyz.nz[1]**3+3*xyz.nz[2]**4,xyz.nz[3]])],
        "sparse": temp2
       },
       "matrix": {
          "dense": lambda xyz: [c.reshape(ca.vertcat(*[xyz.nz[0],xyz.nz[0]+2*xyz.nz[1]**2,xyz.nz[0]+2*xyz.nz[1]**3+3*xyz.nz[2]**4,xyz.nz[3]]),(2,2))],
          "sparse": lambda xyz: [c.reshape(temp1(xyz)[0],(3,2))]
       }
    }


    self.sxoutputs = {
       "column": {
        "dense": [ca.vertcat(*[x,x+2*y**2,x+2*y**3+3*z**4,w])],
        "sparse": [out]
        }, "row": {
          "dense":  [ca.vertcat(*[x,x+2*y**2,x+2*y**3+3*z**4,w]).T],
          "sparse": [out.T]
      }, "matrix" : {
          "dense":  [c.reshape(ca.vertcat(*[x,x+2*y**2,x+2*y**3+3*z**4,w]),2,2)],
          "sparse": [c.reshape(out,3,2)]
      }
    }

    self.jacobians = {
      "dense" : {
        "dense" : lambda x,y,z,w: array([[1,0,0,0],[1,4*y,0,0],[1,6*y**2,12*z**3,0],[0,0,0,1]]),
        "sparse" : lambda x,y,z,w: array([[1,0,0,0],[0,0,0,0],[1,4*y,0,0],[0,0,0,0],[1,6*y**2,12*z**3,0],[0,0,0,1]])
        }
      ,
      "sparse" : {
        "dense" : lambda x,y,z,w: array([[1,0,0,0,0,0],[1,0,4*y,0,0,0],[1,0,6*y**2,0,12*z**3,0],[0,0,0,0,0,1]]),
        "sparse" : lambda x,y,z,w:  array([[1,0,0,0,0,0],[0,0,0,0,0,0],[1,0,4*y,0,0,0],[0,0,0,0,0,0],[1,0,6*y**2,0,12*z**3,0],[0,0,0,0,0,1]])
      }
    }

  def test_SXeval_sx(self):
    n=array([1.2,2.3,7,1.4])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            self.message("eval_sx on SX. Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
            f=ca.Function("f", self.sxinputs[inputshape][inputtype],self.sxoutputs[outputshape][outputtype])
            f_in = ca.DM(f.sparsity_in(0),n)
            r = f(f_in)
            J = self.jacobians[inputtype][outputtype](*n)

            seeds = [[1,0,0,0],[0,2,0,0],[1.2,4.8,7.9,4.6]]

            y = ca.SX.sym("y",f.sparsity_in(0))

            fseeds = [ca.DM(f.sparsity_in(0),x) for x in seeds]
            aseeds = [ca.DM(f.sparsity_out(0),x) for x in seeds]
            res = f(y)
            fwdsens = ca.forward([res], [y], [[x] for x in fseeds])
            adjsens = ca.reverse([res], [y], [[x] for x in aseeds])
            fwdsens = [x[0] for x in fwdsens]
            adjsens = [x[0] for x in adjsens]

            fe = ca.Function("fe", [y], [res])

            re = fe(f_in)

            self.checkarray(r,re)

            for sens,seed in zip(fwdsens,fseeds):
              fe = ca.Function("fe", [y],[sens])
              re = fe(f_in)
              self.checkarray(c.vec(re),J @ c.vec(seed),"AD")

            for sens,seed in zip(adjsens,aseeds):
              fe = ca.Function("fe", [y],[sens])
              re = fe(f_in)
              self.checkarray(c.vec(re),J.T @ c.vec(seed),"AD")

  def test_MXeval_mx(self):
    n=array([1.2,2.3,7,1.4])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            self.message("eval_mx on MX. Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
            f=ca.Function("f", self.mxinputs[inputshape][inputtype],self.mxoutputs[outputshape][outputtype](self.mxinputs[inputshape][inputtype][0]))
            f_in = ca.DM(f.sparsity_in(0),n)
            r = f(f_in)
            J = self.jacobians[inputtype][outputtype](*n)

            seeds = [[1,0,0,0],[0,2,0,0],[1.2,4.8,7.9,4.6]]

            y = ca.MX.sym("y",f.sparsity_in(0))

            fseeds = [ca.DM(f.sparsity_in(0),x) for x in seeds]
            aseeds = [ca.DM(f.sparsity_out(0),x) for x in seeds]
            res = f(y)
            fwdsens = ca.forward([res],[y], [[x] for x in fseeds])
            adjsens = ca.reverse([res],[y], [[x] for x in aseeds])
            fwdsens = [x[0] for x in fwdsens]
            adjsens = [x[0] for x in adjsens]

            fe = ca.Function('fe', [y], [res])

            re = fe(f_in)

            self.checkarray(r,re)

            for sens,seed in zip(fwdsens,fseeds):
              fe = ca.Function("fe", [y],[sens])
              re = fe(f_in)
              self.checkarray(c.vec(re),J @ c.vec(seed),"AD")

            for sens,seed in zip(adjsens,aseeds):
              fe = ca.Function("fe", [y],[sens])
              re = fe(f_in)
              self.checkarray(c.vec(re),J.T @ c.vec(seed),"AD")

  @known_bug()  # Not implemented
  def test_MXeval_sx(self):
    n=array([1.2,2.3,7,1.4])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            self.message("eval_sx on MX. Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
            f=ca.Function("f", self.mxinputs[inputshape][inputtype],self.mxoutputs[outputshape][outputtype](self.mxinputs[inputshape][inputtype][0]))
            f_in = [n]+[array(0)]*(f.n_in()-1)
            f_out = f.call(f_in)
            r = f_out[0]
            J = self.jacobians[inputtype][outputtype](*n)

            seeds = [[1,0,0,0],[0,2,0,0],[1.2,4.8,7.9,4.6]]

            y = ca.SX.sym("y",f.sparsity_in(0))

            fseeds = [ca.DM(f.sparsity_in(0),x) for x in seeds]
            aseeds = [ca.DM(f.sparsity_out(0),x) for x in seeds]
            res = f(y)
            fwdsens = ca.forward([res],[y],[[x] for x in fseeds])
            adjsens = ca.reverse([res],[y],[[x] for x in aseeds])
            fwdsens = [x[0] for x in fwdsens]
            adjsens = [x[0] for x in adjsens]

            fe = ca.Function("fe", [y], [res])

            fe_in = [n]+[array(0)]*(fe.n_in()-1)
            fe_out = fe.call(fe_in)

            self.checkarray(r,fe_out[0])

            for sens,seed in zip(fwdsens,fseeds):
              fe = ca.Function("fe", [y],[sens])
              fe_in = [n]+[array(0)]*(fe.n_in()-1)
              fe_out = fe.call(fe_in)
              self.checkarray(c.vec(fe_out[0].T),J @ c.vec(seed.T),"AD")

            for sens,seed in zip(adjsens,aseeds):
              fe = ca.Function("fe", [y],[sens])
              fe_in = [n]+[array(0)]*(fe.n_in()-1)
              fe_out = fe.call(fe_in)
              self.checkarray(c.vec(fe_out[0].T),J.T @ c.vec(seed.T),"AD")

  def test_MXeval_sx_reduced(self):
    n=array([1.2,2.3,7,1.4])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            self.message("eval_sx on MX. Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
            f=ca.Function("f", self.mxinputs[inputshape][inputtype],self.mxoutputs[outputshape][outputtype](self.mxinputs[inputshape][inputtype][0]))
            f_in = ca.DM(f.sparsity_in(0),n)
            r = f(f_in)

            y = ca.SX.sym("y",f.sparsity_in(0))

            res = f(y)
            fwdsens = ca.forward([res],[y],[])
            adjsens = ca.reverse([res],[y],[])

            fe = ca.Function("fe", [y],[res])

            re = f(f_in)

            self.checkarray(r,re)

  def test_Jacobian(self):
    n=array([1.2,2.3,7,4.6])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            for mode in ["forward","reverse"]:
              self.message(" %s Jacobian on SX. Input %s %s, Output %s %s" % (mode,inputtype,inputshape,outputtype,outputshape) )
              opts = {}
              opts["ad_weight"] = 0 if mode=='forward' else 1
              opts["ad_weight_sp"] = 0 if mode=='forward' else 1
              f=ca.Function("f", self.sxinputs[inputshape][inputtype],self.sxoutputs[outputshape][outputtype], opts)
              Jf = jacobian_old(f, 0, 0)
              J_in = ca.DM(f.sparsity_in(0),n)
              Jout,_ = Jf(J_in)
              J = self.jacobians[inputtype][outputtype](*n)
              self.checkarray(array(Jout),J,"Jacobian\n Mode: %s\n Input: %s %s\n Output: %s %s"% (mode, inputshape, inputtype, outputshape, outputtype))

  def test_jacobianSX(self):
    n=array([1.2,2.3,7,4.6])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            self.message("jacobian on SX (SCT). Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
            Jf=ca.Function("Jf",
              self.sxinputs[inputshape][inputtype],
              [
                  ca.jacobian(
                    ca.SX(self.sxoutputs[outputshape][outputtype][0]),
                    ca.SX(self.sxinputs[inputshape][inputtype][0])
                  )
              ]
            )
            J_in = ca.DM(Jf.sparsity_in(0),n)
            J_out = Jf(J_in)
            J = self.jacobians[inputtype][outputtype](*n)
            self.checkarray(array(J_out),J,"jacobian")

  def test_jacsparsity(self):
    n=array([1.2,2.3,7,4.6])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            self.message("jacsparsity on SX. Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
            f=ca.Function("f", self.sxinputs[inputshape][inputtype],self.sxoutputs[outputshape][outputtype])
            J = self.jacobians[inputtype][outputtype](*n)
            self.checkarray(ca.DM.ones(f.jac_sparsity(0, 0)),array(J!=0,int),"jacsparsity")

  def test_JacobianMX(self):
    n=array([1.2,2.3,7,4.6])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            for mode in ["forward","reverse"]:
              self.message("adj AD on MX. Input %s %s, Output %s %s" % (inputtype,inputshape,outputtype,outputshape) )
              opts = {}
              opts["ad_weight"] = 0 if mode=='forward' else 1
              opts["ad_weight_sp"] = 0 if mode=='forward' else 1
              f=ca.Function("f", self.mxinputs[inputshape][inputtype],self.mxoutputs[outputshape][outputtype](self.mxinputs[inputshape][inputtype][0]), opts)
              Jf = jacobian_old(f, 0, 0)
              J_in = ca.DM(f.sparsity_in(0),n)
              J_out,_ = Jf(J_in)
              J = self.jacobians[inputtype][outputtype](*n)
              self.checkarray(J_out,J,"Jacobian\n Mode: %s\n Input: %s %s\n Output: %s %s"% (mode, inputshape, inputtype, outputshape, outputtype))

  def test_MX_reverse_scalar_broadcast(self):
    x = ca.MX.sym("x", 2)
    b = ca.MX.sym("b")
    J = ca.jacobian(x + b, b, {"allow_forward": False})
    self.checkarray(ca.evalf(J), ca.DM.ones(2))

    # Default jacobian: reverse mode with differently sparse seeds
    fs = []
    for X in [ca.SX, ca.MX]:
      x = X.sym("x", 2)
      b = X.sym("b")
      z = X.sym("z", 50)
      y = ca.vertcat(x + b, b - x, x - b, ca.sum1(z))
      fs.append(ca.Function("f", [x, b, z], [ca.jacobian(y, ca.vertcat(x, b, z))]))
    self.assertTrue(fs[1].sparsity_out(0) == fs[0].sparsity_out(0))
    self.checkfunction_light(fs[1], fs[0], inputs=[[2, 3], 5, list(range(50))])

  def test_empty_direction(self):
    # issue #4573
    A = ca.DM([[1, 2], [3, 4]])
    v = [ca.DM([5, 6]), ca.DM([7, 8])]
    for i in range(3):
      V = ca.horzcat(*(v[:i] + [ca.DM(2, 1)] + v[i:]))
      for tr in [False, True]:
        fs = []
        for X in [ca.SX, ca.MX]:
          x = X.sym("x", 2)
          a = X.sym("a")
          fs.append(ca.Function("f", [x, a], [ca.jtimes(ca.mtimes(A, x) * a, x, V, tr)]))
        self.checkfunction_light(fs[1], fs[0], inputs=[[2, 3], 10])

    # Different number of inputs and outputs
    fseed = [[ca.DM(2, 1), ca.DM(1, 1)], [v[0], 2]]
    aseed = [[ca.DM(2, 1), ca.DM(1, 1), ca.DM(2, 1)], [v[0], 2, v[1]]]
    fs = []
    for X in [ca.SX, ca.MX]:
      x = X.sym("x", 2)
      a = X.sym("a")
      ex = [ca.mtimes(A, x) * a, a**2, x]
      fwd = ca.forward(ex, [x, a], fseed)[1]
      adj = ca.reverse(ex, [x, a], aseed)[1]
      fs.append(ca.Function("f", [x, a], fwd + adj))
    self.checkfunction_light(fs[1], fs[0], inputs=[[2, 3], 10])

  def test_jacsparsityMX(self):
    n=array([1.2,2.3,7,4.6])
    for inputshape in ["column","row","matrix"]:
      for outputshape in ["column","row","matrix"]:
        for inputtype in ["dense","sparse"]:
          for outputtype in ["dense","sparse"]:
            for mode in ["forward","reverse"]:
              self.message(" %s jacobian on MX (SCT). Input %s %s, Output %s %s" % (mode,inputtype,inputshape,outputtype,outputshape) )
              opts = {}
              opts["ad_weight"] = 0 if mode=='forward' else 1
              opts["ad_weight_sp"] = 0 if mode=='forward' else 1
              f=ca.Function("f", self.mxinputs[inputshape][inputtype],self.mxoutputs[outputshape][outputtype](self.mxinputs[inputshape][inputtype][0]), opts)
              Jf = jacobian_old(f, 0, 0)
              J_in = ca.DM(f.sparsity_in(0),n)
              J_out,_ = Jf(J_in)
              J = self.jacobians[inputtype][outputtype](*n)
              self.checkarray(array(J_out),J,"jacobian")
              self.checkarray(array(ca.DM.ones(f.jac_sparsity(0, 0))),array(J!=0,int),"jacsparsity")



  def test_hessian(self):
    self.message("Jacobian chaining")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")
    z=ca.SX.sym("z")
    n=array([1.2,2.3,7])
    f=ca.Function("f", [ca.vertcat(*[x,y,z])],[ca.vertcat(*[x+2*y**3+3*z**4])])
    J = jacobian_old(f, 0, 0)
    m=ca.MX.sym("m",3,1)
    JT,_ = J(m)
    JT = ca.Function("JT", [m],[JT.T])
    JT(n)
    H = jacobian_old(JT, 0, 0)
    H(n)
    #H_out = H(H_in)

    #print array(JT_out[0])
    #print array(H_out[0])

  def test_bugshape(self):
    self.message("shape bug")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    inp=ca.SX(5,1)
    inp[0,0]=x
    inp[3,0]=y

    f=ca.Function("f", [inp],[ca.vertcat(*[x+y,x,y])])
    J = jacobian_old(f, 0, 0)
    J(ca.DM(f.sparsity_in(0),[2,7]))

    self.assertEqual(f.size1_out(0),3,"Jacobian shape bug")
    self.assertEqual(f.size2_out(0),1,"Jacobian shape bug")


  def test_bugglibc(self):
    self.message("Code that used to throw a glibc error")
    x=ca.SX.sym("x")
    y=ca.SX.sym("y")

    inp=ca.SX(5,1)
    inp[0,0]=x
    inp[3,0]=y

    f=ca.Function("f", [inp],[ca.vertcat(*[x+y,x,y])])
    J = jacobian_old(f, 0, 0)
    J_in = ca.DM(f.sparsity_in(0),[2,7])
    J_out,_ = J(J_in)

    f=ca.Function("f", [inp],[ca.vertcat(*[x+y,x,y])])
    J = jacobian_old(f, 0, 0)

  @memory_heavy()
  def test_MX(self):

    x = ca.MX.sym("x",2)
    y = ca.MX.sym("y",2,2)

    f1 = ca.Function("f1", [x,y],[x+y[0,0],y @ x])
    
    f1_noninline = ca.Function("f1", [x,y],[x+y[0,0],y @ x],{"never_inline":True})

    f2 = ca.Function("f2", [x,y],[ca.MX.zeros(0,2) @ x])

    f3 = ca.Function("f3", [x,y],[ca.MX.zeros(0,0),y @ x])

    f4 = ca.Function("f4", [x,y],[ca.MX.zeros(0,2),y @ x])

    ndir = 2

    in1 = [x,y]
    v1 = [ca.DM([1.1,1.3]),ca.DM([[0.7,1.5],[2.1,0.9]])]

    xs = self.mxinputs["column"]["sparse"][0]
    xy = ca.vertcat(c.vec(y),y[:,0])
    in2 = [xs,y]
    v2 = [ca.DM(xs.sparsity(),[1.2,2.3,7,1.4]),v1[1]]

    eye_x0 = x[0]*ca.DM.eye(2)

    w=x[:]
    w[1]*=2

    w2=x[:]
    w2[1]*=x[0]

    ww=x[:]
    ww[[0,1]]*=x

    wwf=x[:]
    wwf[[1,0]]*=x

    wwr=x[:]
    wwr[[0,0,1,1]]*=2

    yy=y[:,:]

    yy[:,0] = x

    yy2=y[:,:]

    yy2[:,0] = x**2

    yyy=y[:,:]

    yyy[[1,0],0] = x

    yyy2=y[:,:]

    yyy2[[1,0],0] = x**2


    def remove_first(x):
      ret = ca.DM(x)
      if ret.numel()>0:
        ret[0,0] = ca.DM(1,1)
        return ret.sparsity()
      else:
        return ret.sparsity()

    def remove_last(x):
      ret = ca.DM(x)
      if ret.nnz()>0:
        ret[ret.sparsity().row()[-1],ret.sparsity().get_col()[-1]] = ca.DM(1,1)
        return ret.sparsity()
      else:
        return x

    spmods = [lambda x: x , remove_first, remove_last]

    # TODO: sparse seeding

    y_nz = ca.sin(y)
    y_nz.nz[[2,1]] = ca.vertcat(x[1],x[0])

    y_nzx = ca.sin(x)
    y_nzx.nz[1] = x[0]**2

    y_nzs = ca.sin(y)
    y_nzs.nz[y[:,0]] = ca.vertcat(x[1],x[0])

    y_nzxs = ca.sin(x)
    y_nzxs.nz[y[1,0]] = x[0]**2

    # nz[] double entry
    # add

    xx = ca.horzcat(ca.sin(x),ca.cos(x))

    # Smooth hat function spline. epsilon is baked in as a constant so the only
    # differentiable dependence is on x. At v1[0]=[1.1,1.3] with epsilon=0.2 the
    # first axis sits inside an epsilon-ball and the second in the bulk, so both
    # branches of the weight kernel are exercised. The Function does not inline,
    # so expanding to SX leaves a call node behind.
    shf_grid = [[0., 1., 2., 3.], [0., 1., 2., 3.]]
    shf_c = [0.3, -1.1, 2.0, 0.4, 1.7, -0.6, 0.9, 2.2,
             -0.5, 1.2, 0.1, -1.4, 2.5, 0.8, -0.2, 1.9]
    shf_out = ca.shf_spline("shf", shf_grid, shf_c, 2, 1)(x, 0.2)

    for inputs,values,out, jac, with_sx, std in [
          (in1,v1,shf_out,ca.jacobian(shf_out,x),True,"c89"),
          (in1,v1,c.sparsity_cast(x**2,ca.sparsify(ca.DM([[0,1],[1,0]])).sparsity()),2*c.sparsity_cast(x,ca.sparsify(ca.DM([[0,0],[1,0],[0,1],[0,0]])).sparsity()),True,"c89"),
          (in1,v1,f1_noninline.call([x**2,y])[1],y*2*ca.vertcat(*[x.T,x.T]),True,"c89"),
          (in1,[v1[0],ca.DM([[1,1.5],[0,0.9]])],xx[y[:,0],:],ca.blockcat([[0,ca.cos(x[1])],[ca.cos(x[0]),0],[0,-ca.sin(x[1])],[-ca.sin(x[0]),0]]),False,"c99"),
          (in1,[v1[0],ca.DM([[1,1.5],[0,0.9]])],xx[:,y[:,0]],ca.blockcat([[-ca.sin(x[0]),0],[0,-ca.sin(x[1])],[ca.cos(x[0]),0],[0,ca.cos(x[1])]]),False,"c99"),
          (in1,[v1[0],ca.DM([[1,1.5],[0,0.9]])],xx[y[:,0],y[:,0]],ca.blockcat([[0,-ca.sin(x[1])],[-ca.sin(x[0]),0],[0,ca.cos(x[1])],[ca.cos(x[0]),0]]),False,"c99"),
          (in1,v1,y_nz,ca.blockcat([[ca.MX(1,1),ca.MX(1,1)],[1,ca.MX(1,1)],[ca.MX(1,1),1],[ca.MX(1,1),ca.MX(1,1)]]),True,"c89"),
          (in1,v1,y_nzx,ca.blockcat([[ca.cos(x[0]),ca.MX(1,1)],[2*x[0],ca.MX(1,1)]]),True,"c89"),
          (in1,[ca.DM([2,1]),v1[1]],y.nz[x],ca.DM(2,2),False,"c99"),
          (in1,[v1[0],ca.DM([[1,1.5],[0,0.9]])],ca.sin(x).nz[y[:,0]],ca.blockcat([[0,ca.cos(x[1])],[ca.cos(x[0]),0]]),False,"c99"),
          (in1,[v1[0],ca.DM([[2,1.5],[1,0.9]])],y_nzs,ca.blockcat([[0,0],[1,0],[0,1],[0,0]]),False,"c99"),
          (in1,[v1[0],ca.DM([[0,1.5],[1,0.9]])],y_nzxs,ca.blockcat([[ca.cos(x[0]),0],[2*x[0],0]]),False,"c99"),
          (in1,[v1[0],ca.DM([[1,1.5],[1,0.9]])],x.nz[y[:,0]],ca.blockcat([[0,1],[0,1]]),False,"c99"),
          (in1,v1,x,ca.DM.eye(2),True,"c89"),
          (in1,v1,x.T,ca.DM.eye(2),True,"c89"),
          (in1,v1,x**2,2*c.diag(x),True,"c89"),
          (in1,v1,(x**2).attachAssert(True),2*c.diag(x),True,"c89"),
          (in1,v1,(x**2).T,2*c.diag(x),True,"c89"),
          (in1,v1,c.reshape(x,(1,2)),ca.DM.eye(2),True,"c89"),
          (in1,v1,c.reshape(x**2,(1,2)),2*c.diag(x),True,"c89"),
          (in1,v1,x+y.nz[0],ca.DM.eye(2),True,"c89"),
          (in1,v1,x+y[0,0],ca.DM.eye(2),True,"c89"),
          (in1,v1,x+x,2*ca.DM.eye(2),True,"c89"),
          (in1,v1,x**2+x,2*c.diag(x)+ca.DM.eye(2),True,"c89"),
          (in1,v1,x*x,2*c.diag(x),True,"c89"),
          (in1,v1,x*y.nz[0],ca.DM.eye(2)*y.nz[0],True,"c89"),
          (in1,v1,x*y[0,0],ca.DM.eye(2)*y[0,0],True,"c89"),
          (in1,v1,x[0],ca.DM.eye(2)[0,:],True,"c89"),
          (in1,v1,(x**2)[0],ca.horzcat(*[2*x[0],ca.MX(1,1)]),True,"c89"),
          (in1,v1,x[0]+x[1],ca.DM.ones(1,2),True,"c89"),
          (in1,v1,ca.sin(ca.repmat(x**2,1,3)),ca.repmat(ca.cos(c.diag(x**2))*2*c.diag(x),3,1),True,"c89"),
          (in1,v1,ca.sin(ca.repsum((x**2).T,1,2)),ca.cos(x[0]**2+x[1]**2)*2*x.T,True,"c89"),
          (in1,v1,ca.vertcat(*[x[1],x[0]]),ca.sparsify(ca.DM([[0,1],[1,0]])),True,"c89"),
          (in1,v1,ca.vertsplit(x,[0,1,2])[1],ca.sparsify(ca.DM([[0,1]])),True,"c89"),
          (in1,v1,ca.vertcat(*[x[1]**2,x[0]**2]),ca.blockcat([[ca.MX(1,1),2*x[1]],[2*x[0],ca.MX(1,1)]]),True,"c89"),
          (in1,v1,ca.vertsplit(x**2,[0,1,2])[1],ca.blockcat([[ca.MX(1,1),2*x[1]]]),True,"c89"),
          (in1,v1,ca.vertsplit(x**2,[0,1,2])[1]**3,ca.blockcat([[ca.MX(1,1),6*x[1]**5]]),True,"c89"),
          (in1,v1,ca.horzcat(*[x[1],x[0]]).T,ca.sparsify(ca.DM([[0,1],[1,0]])),True,"c89"),
          (in1,v1,ca.horzcat(*[x[1]**2,x[0]**2]).T,ca.blockcat([[ca.MX(1,1),2*x[1]],[2*x[0],ca.MX(1,1)]]),True,"c89"),
          (in1,v1,ca.diagcat(*[x[1]**2,y,x[0]**2]),
            ca.blockcat(  [[ca.MX(1,1),2*x[1]]] + ([[ca.MX(1,1),ca.MX(1,1)]]*14)  + [[2*x[0],ca.MX(1,1)]] )
          ,True,"c89"),
          (in1,v1,ca.horzcat(*[x[1]**2,x[0]**2]).T,ca.blockcat([[ca.MX(1,1),2*x[1]],[2*x[0],ca.MX(1,1)]]),True,"c89"),
          (in1,v1,x[[0,1]],ca.sparsify(ca.DM([[1,0],[0,1]])),True,"c89"),
          (in1,v1,(x**2)[[0,1]],2*c.diag(x),True,"c89"),
          (in1,v1,x[[0,0,1,1]],ca.sparsify(ca.DM([[1,0],[1,0],[0,1],[0,1]])),True,"c89"),
          (in1,v1,(x**2)[[0,0,1,1]],ca.blockcat([[2*x[0],ca.MX(1,1)],[2*x[0],ca.MX(1,1)],[ca.MX(1,1),2*x[1]],[ca.MX(1,1),2*x[1]]]),True,"c89"),
          (in1,v1,wwr,ca.sparsify(ca.DM([[2,0],[0,2]])),True,"c89"),
          (in1,v1,x[[1,0]],ca.sparsify(ca.DM([[0,1],[1,0]])),True,"c89"),
          (in1,v1,x[[1,0],0],ca.sparsify(ca.DM([[0,1],[1,0]])),True,"c89"),
          (in1,v1,w,ca.sparsify(ca.DM([[1,0],[0,2]])),True,"c89"),
          (in1,v1,w2,ca.blockcat([[1,ca.MX(1,1)],[x[1],x[0]]]),True,"c89"),
          (in1,v1,ww,2*c.diag(x),True,"c89"),
          (in1,v1,wwf,ca.vertcat(*[x[[1,0]].T,x[[1,0]].T]),True,"c89"),
          (in1,v1,yy[:,0],ca.DM.eye(2),True,"c89"),
          (in1,v1,yy2[:,0],2*c.diag(x),True,"c89"),
          (in1,v1,yyy[:,0],ca.sparsify(ca.DM([[0,1],[1,0]])),True,"c89"),
          (in1,v1,y @ x,y,True,"c89"),
          (in1,v1,ca.sum1(ca.mac(eye_x0,y,eye_x0)),ca.horzcat(c.diag(y)+1,ca.MX(2,1)),True,"c89"),
          (in1,v1,ca.sum1(ca.mac(y,eye_x0,eye_x0)),ca.horzcat(c.diag(y)+1,ca.MX(2,1)),True,"c89"),
          (in2,v2,xs.T @ xy,ca.project(xy.T,xs.sparsity().T),True,"c89"),
          (in2,v2,xy.T @ xs,ca.project(xy.T,xs.sparsity().T),True,"c89"),
          (in1,v1,x.T @ y.T,y,True,"c89"),
          (in1,v1,ca.mac(y,x,ca.DM.zeros(ca.Sparsity.triplet(2,1,[1],[0]))),y[ca.Sparsity.triplet(2,2,[1,1],[0,1])],True,"c89"),
          (in1,v1,ca.mac(x.T,y.T,ca.DM.zeros(ca.Sparsity.triplet(2,1,[1],[0]).T)),y[ca.Sparsity.triplet(2,2,[1,1],[0,1])],True,"c89"),
          (in1,v1,y[ca.Sparsity.triplet(2,2,[0,1,1],[0,0,1])] @ x,y[ca.Sparsity.triplet(2,2,[0,1,1],[0,0,1])],True,"c89"),
          (in1,v1,x.T @ y[ca.Sparsity.triplet(2,2,[0,1,1],[0,0,1])].T,y[ca.Sparsity.triplet(2,2,[0,1,1],[0,0,1])],True,"c89"),
          (in1,v1,y @ x**2,y*2*ca.vertcat(*[x.T,x.T]),True,"c89"),
          (in1,v1,ca.sin(x),c.diag(ca.cos(x)),True,"c89"),
          (in1,v1,ca.sin(x**2),c.diag(ca.cos(x**2)*2*x),True,"c89"),
          (in1,v1,x*y[:,0],c.diag(y[:,0]),True,"c89"),
          (in1,v1,x*y.nz[[0,1]],c.diag(y.nz[[0,1]]),True,"c89"),
          (in1,v1,x*y.nz[[1,0]],c.diag(y.nz[[1,0]]),True,"c89"),
          (in1,v1,x*y[[0,1],0],c.diag(y[[0,1],0]),True,"c89"),
          (in1,v1,x*y[[1,0],0],c.diag(y[[1,0],0]),True,"c89"),
          (in1,v1,c.dot(x,x),(2*x).T,True,"c89"),
          (in1,v1,c.dot(x**2,x),(3*x**2).T,True,"c89"),
          # det: linear (det = 2*x0 - x1) and nonlinear (det = x0*x1 - 1)
          (in1,v1,c.det(ca.horzcat(*[x,ca.DM([1,2])])),ca.DM([[2,-1]]),True,"c89"),
          (in1,v1,c.det(ca.horzcat(ca.vertcat(x[0],1),ca.vertcat(1,x[1]))),ca.horzcat(x[1],x[0]),True,"c89"),
          (in1,v1,f1.call(in1)[1],y,True,"c89"),
          (in1,v1,f1.call([x**2,y])[1],y*2*ca.vertcat(*[x.T,x.T]),True,"c89"),
          (in1,v1,f2.call(in1)[0],ca.DM.zeros(0,2),True,"c89"),
          (in1,v1,f2(x**2,y),ca.DM.zeros(0,2),True,"c89"),
          (in1,v1,f3.call(in1)[0],ca.DM.zeros(0,2),True,"c89"),
          (in1,v1,f3.call([x**2,y])[0],ca.DM.zeros(0,2),True,"c89"),
          (in1,v1,f4.call(in1)[0],ca.DM.zeros(0,2),True,"c89"),
          (in1,v1,f4.call([x**2,y])[0],ca.DM.zeros(0,2),True,"c89"),
          #(in1,v1,f1([x**2,[]])[1],DM.zeros(2,2),True,"c89"),
          #(in1,v1,f1([[],y])[1],DM.zeros(2,2),True,"c89"),
          (in1,v1,ca.vertcat(*[x,ca.DM(0,1)]),ca.DM.eye(2),True,"c89"),
          (in1,v1,ca.project(x**2, ca.sparsify(ca.DM([0,1])).sparsity()),ca.blockcat([[ca.MX(1,1),ca.MX(1,1)],[ca.MX(1,1),2*x[1]]]),True,"c89"),
          (in1,v1,c.dot(x,y[:,0]),y[:,0].T,True,"c89"),
          (in1,v1,x.nz[ca.DM([[1,0]])].T*y.nz[ca.DM([[0,2]])],ca.blockcat([[ca.MX(1,1),y.nz[0]],[y.nz[2],ca.MX(1,1)]]),True,"c89"),
          (in1,v1,x.nz[c.diag([1,0])]*y.nz[c.diag([0,2])],ca.blockcat([[ca.MX(1,1),y.nz[0]],[ca.MX(1,1),ca.MX(1,1)],[ca.MX(1,1),ca.MX(1,1)],[y.nz[2],ca.MX(1,1)]]),True,"c89"),
          # Kron: out = kron(x, y), shape (4, 2). jac wrt x is built column by
          # column: column-block i contains y in the rows belonging to x[i]'s
          # outer block, zeros elsewhere.
          (in1,v1,c.kron(x,y),
                  ca.horzcat(c.vec(ca.vertcat(y,ca.MX(2,2))), c.vec(ca.vertcat(ca.MX(2,2),y))),
                  True,"c89"),
          # Kron: swapped operand order. kron(y, x) — each y[r,s] scales an
          # eye(2) block in the column direction of the jacobian.
          (in1,v1,c.kron(y,x),
                  ca.vertcat(y[0,0]*ca.DM.eye(2), y[1,0]*ca.DM.eye(2),
                          y[0,1]*ca.DM.eye(2), y[1,1]*ca.DM.eye(2)),
                  True,"c89"),
          # KronContract inner: out = kron_contract(kron(x,y), y, True) is
          # sumsqr(y) * x by direct computation. jac wrt x = sumsqr(y) * I.
          (in1,v1,c.kron_contract(c.kron(x,y),y,True),
                  ca.sumsqr(y)*ca.DM.eye(2),
                  True,"c89"),
          # KronContract outer: out = kron_contract(kron(x,y), x, False) is
          # sumsqr(x) * y by direct computation. jac wrt x = 2*vec(y) @ x.T.
          (in1,v1,c.kron_contract(c.kron(x,y),x,False),
                  2*c.vec(y) @ x.T,
                  True,"c89"),
          (in1,v1,ca.sum1(c.diag(x) @ y),y.T,True,"c89"),
          (in1,v1,ca.sum2(y @ c.diag(x)),y,True,"c89"),
          (in1,v1,ca.sum1(ca.sum2(y @ c.diag(x))),ca.horzcat(y[0,0]+y[1,0],y[0,1]+y[1,1]),True,"c89"),
          (in1,v1,ca.sum2(ca.vertcat(x.T**2,ca.MX(1,2))),ca.vertcat(2*x.T,ca.MX(1,2)),True,"c89"),
          (in1,v1,ca.sum1(ca.horzcat(x**2,ca.MX(2,1))),ca.vertcat(2*x.T,ca.MX(1,2)),True,"c89"),

     ]:
      fun = ca.Function("fun", inputs,[out])
      out_eval_mx = fun.call([e+1e-300 for e in inputs],True,False)[0] 
      with self.codegen_batch():
        for out in [out,out_eval_mx]:
            self.check_eval_mx(out)
            fun = ca.Function("fun", inputs,[out,jac])

            fun_ad = [ca.Function("fun", inputs,[out,jac], {'ad_weight':w, 'ad_weight_sp':w}) for w in [0,1]]


            fun_out = fun.call(values)


            if with_sx:
              funsx = fun.expand("expand_fun")
              funsx_ad = [f.expand('expand_'+f.name()) for f in fun_ad]
              funsx_out = funsx.call(values)
              self.checkarray(fun_out[0],funsx_out[0])
              self.checkarray(fun_out[1],funsx_out[1])
            else:
              funsx_ad = None
            if "pow" in str(out) and os.name=='nt':
              pass # Known bug #3038
            else:
              self.check_codegen(fun,inputs=values,std=std,digits=codegen_check_digits)
            self.check_serialize(fun,inputs=values)

            J_ = fun_out[1]

            def vec(l):
              ret = []
              for i in l:
                ret.extend(i)
              return ret

            storage2 = {}
            storage = {}

            vf_mx = None

            for f in [fun] + ([fun.expand('expand_'+fun.name())] if with_sx else []):
              d1 = f.forward(ndir)
              d2 = f.reverse(ndir)

              num_in = f.n_in()
              num_out = f.n_out()

              # evalThings
              for sym in [ca.MX.sym, ca.SX.sym]:
                if f.is_a('MXFunction') and sym==ca.SX.sym: continue
                if f.is_a('SXFunction') and sym==ca.MX.sym: continue

                # dense
                for spmod,spmod2 in itertools.product(spmods,repeat=2):
                  fseeds = [[sym("f",spmod(f.sparsity_in(i))) for i in range(f.n_in())]  for d in range(ndir)]
                  aseeds = [[sym("a",spmod2(f.sparsity_out(i)))  for i in range(f.n_out())] for d in range(ndir)]
                  inputss = [sym("i",f.sparsity_in(i)) for i in range(f.n_in())]

                  res = f.call(inputss,not f.is_a("SXFunction"))
                  fwdsens = ca.forward(res,inputss,fseeds,dict(always_inline=not f.is_a("SXFunction")))
                  adjsens = ca.reverse(res,inputss,aseeds,dict(always_inline=not f.is_a("SXFunction")))

                  fseed = [ca.DM(fseeds[d][0].sparsity(),random.random(fseeds[d][0].nnz())) for d in range(ndir) ]
                  aseed = [ca.DM(aseeds[d][0].sparsity(),random.random(aseeds[d][0].nnz())) for d in range(ndir) ]
                  vf = ca.Function("vf", inputss+vec([fseeds[i]+aseeds[i] for i in range(ndir)]),list(res) + vec([list(fwdsens[i])+list(adjsens[i]) for i in range(ndir)]))

                  vf_in = list(values)
                  offset = len(inputss)

                  for d in range(ndir):
                    vf_in.append(fseed[d])
                    for i in range(len(values)-1):
                      vf_in.append(0)

                    vf_in.append(aseed[d])
                    vf_in.append(0)

                  vf_out = vf.call(vf_in)
                  if sym is ca.MX.sym:
                      self.check_eval_mx([ca.vvcat(e) for e in fwdsens])
                      self.check_eval_mx([ca.vvcat(e) for e in adjsens])
                  if "pow" in str(out) and os.name=='nt':
                    pass # Known bug #3038
                  else:
                    self.check_codegen(vf,inputs=vf_in,std=std,digits=codegen_check_digits)
                  self.check_serialize(vf,inputs=vf_in)

                  offset = len(res)
                  for d in range(ndir):
                    seed = array(fseed[d].T).ravel()
                    sens = array(vf_out[offset+0].T).ravel()
                    offset+=len(inputss)
                    self.checkarray(sens,J_ @ seed,"eval Fwd %d %s" % (d,str(type(f))+str(sym)))

                    seed = array(aseed[d].T).ravel()
                    sens = array(vf_out[offset+0].T).ravel()
                    offset+=len(inputss)

                    self.checkarray(sens,J_.T @ seed,"eval Adj %d %s" % (d,str([vf_out[i] for i in range(vf.n_out())])))


                  assert(offset==vf.n_out())

                  # Complete random seeding
                  random.seed(1)
                  vf_in = []
                  for i in range(vf.n_in()):
                    vf_in.append(ca.DM(vf.sparsity_in(i),random.random(vf.nnz_in(i))))

                  vf_out = vf.call(vf_in)
                  if "pow" in str(out) and os.name=='nt':
                    pass # Known bug #3038
                  else:
                    self.check_codegen(vf,inputs=vf_in,std=std,digits=codegen_check_digits)
                  self.check_serialize(vf,inputs=vf_in)
                  storagekey = (spmod,spmod2)
                  if not(storagekey in storage):
                    storage[storagekey] = []
                  storage[storagekey].append(vf_out)

                  # Added to make sure that the same seeds are used for SX and MX
                  if sym is ca.MX.sym:
                    vf_mx = vf

                # Second order sensitivities
                for sym2 in [ca.MX.sym, ca.SX.sym]:

                  if vf.is_a('MXFunction') and sym2==ca.SX.sym: continue
                  if vf.is_a('MXFunction') and sym2==ca.MX.sym: continue

                  for spmod_2,spmod2_2 in itertools.product(spmods,repeat=2):
                    fseeds2 = [[sym2("f",vf_mx.sparsity_in(i)) for i in range(vf.n_in())] for d in range(ndir)]  # pyright: ignore[reportOptionalMemberAccess]
                    aseeds2 = [[sym2("a",vf_mx.sparsity_out(i))  for i in range(vf.n_out()) ] for d in range(ndir)]  # pyright: ignore[reportOptionalMemberAccess]
                    inputss2 = [sym2("i",vf_mx.sparsity_in(i)) for i in range(vf.n_in())]  # pyright: ignore[reportOptionalMemberAccess]

                    res2 = vf.call(inputss2,not vf.is_a("SXFunction"))
                    fwdsens2 = ca.forward(res2,inputss2,fseeds2,dict(always_inline=not vf.is_a("SXFunction")))
                    adjsens2 = ca.reverse(res2,inputss2,aseeds2,dict(always_inline=not vf.is_a("SXFunction")))

                    if sym2 is ca.MX.sym:
                        self.check_eval_mx([ca.vvcat(e) for e in fwdsens2])
                        self.check_eval_mx([ca.vvcat(e) for e in adjsens2])

                    vf2 = ca.Function("vf2", inputss2+vec([fseeds2[i]+aseeds2[i] for i in range(ndir)]),list(res2) + vec([list(fwdsens2[i])+list(adjsens2[i]) for i in range(ndir)]))

                    random.seed(1)
                    vf2_in = []
                    for i in range(vf2.n_in()):
                      vf2_in.append(ca.DM(vf2.sparsity_in(i),random.random(vf2.nnz_in(i))))

                    vf2_out = vf2.call(vf2_in)
                    if "pow" in str(out) and os.name=='nt':
                      pass # Known bug #3038
                    else:
                      self.check_codegen(vf2,inputs=vf2_in,std=std,digits=codegen_check_digits)
                    self.check_serialize(vf2,inputs=vf2_in)
                    storagekey = (spmod,spmod2)
                    if not(storagekey in storage2):
                      storage2[storagekey] = []
                    storage2[storagekey].append(vf2_out)

            # Remainder of eval testing
            for store,order in [(storage,"first-order"),(storage2,"second-order")]:
              for stk,st in list(store.items()):
                for i in range(len(st)-1):
                  for k,(a,b) in enumerate(zip(st[0],st[i+1])):
                    if b.numel()==0 and ca.sparsify(a).nnz()==0: continue
                    if a.numel()==0 and ca.sparsify(b).nnz()==0: continue
                    self.checkarray(ca.sparsify(a),ca.sparsify(b),("%s, output(%d)" % (order,k)))

            for expand in [False] + ([True] if with_sx else []):
              #  jacobian()
              for mode in ["forward","reverse"]:
                ind = 0 if mode=='forward' else 1
                f = funsx_ad[ind] if expand else fun_ad[ind]  # pyright: ignore[reportOptionalSubscript]

                Jf = jacobian_old(f, 0, 0)
                Jf_out = Jf.call(values)

                if "pow" in str(out) and os.name=='nt':
                  pass # Known bug #3038
                else:
                  self.check_codegen(Jf,inputs=values,std=std,digits=codegen_check_digits)
                self.check_serialize(Jf,inputs=values)
                self.checkarray(Jf_out[0],J_)
                self.checkarray(ca.DM.ones(Jf.sparsity_out(0)),ca.DM.ones(J_.sparsity()),str(out)+str(mode))
                self.checkarray(ca.DM.ones(f.jac_sparsity(0, 0)),ca.DM.ones(J_.sparsity()))

            # Scalarized
            if out.is_empty(): continue
            # Hessian symmetry exploitation requires a dense input
            if not inputs[0].is_dense(): continue
            s_i  = out.sparsity().row()[0]
            s_j  = out.sparsity().get_col()[0]
            s_k = s_i*out.size2()+s_j
            H_ = None

            for expand in [False] + ([True] if with_sx else []):
              for mode in ["forward","reverse"]:
                w = 0 if mode=='forward' else 1
                f = ca.Function("fun", inputs,[out[s_i,s_j],jac[s_k,:].T], {'ad_weight':w, 'ad_weight_sp':w})
                if expand: f=f.expand('expand_'+f.name())
                f_out = f.call(values)
                J_ = f_out[1]

                Hf = hessian_old(f, 0, 0)
                Hf_out = Hf.call(values)
                if "pow" in str(out) and os.name=='nt':
                  pass # Known bug #3038
                else:
                  self.check_codegen(Hf,inputs=values,std=std,digits=codegen_check_digits)
                self.check_serialize(Hf,inputs=values)
                if H_ is None:
                  H_ = Hf_out[0]
                self.checkarray(Hf_out[0],H_,failmessage=("mode: %s" % mode))

  def test_repmat(self):
    X = ca.MX.sym("x",2,2)

    for e in[X.T+ca.repmat(ca.MX.zeros(2,1),1,2)]:
    
        for weight in [0,1]:

            F = ca.Function('f',[ca.vec(X)],[e],{"ad_weight_sp": weight})
            J0 = F.jac_sparsity(0,0,False)
            
            J0.spy()

            J1 = F.expand().jac_sparsity(0,0,False)
            
            J1.spy()
            
            assert J0==J1

  def test_bicoloring(self):
    self.message("jacobian with dense rows and dense columns")
    def fishbone(X, n, kind):
      x = X.sym("x", n)
      T = X.sym("T")
      p = X.sym("p", 2)
      e = [T*ca.sin(x[i]*x[i+1]) + p[0]*x[i]**2 for i in range(n-1)]
      if kind==1: e += [ca.sumsqr(x)*T, ca.sum1(ca.cos(x))]
      if kind==2: e = [ca.sin(x[i])*x[i+1] for i in range(n-1)] + [ca.sumsqr(x)]
      if kind==3: e += [ca.sumsqr(x)*T, x[0]-x[-1]]
      return ca.vertcat(*e), ca.vertcat(x, T, p)
    for kind in range(4):
      for n in [2, 3, 7, 40]:
        e, w = fishbone(ca.SX, n, kind)
        ref = ca.Function("ref", [w], [ca.jacobian(e, w, {"allow_reverse": False})])
        v = ca.DM(numpy.random.default_rng(n).standard_normal(w.shape[0]))
        for X in [ca.SX, ca.MX]:
          e, w = fishbone(X, n, kind)
          J = ca.jacobian(e, w)
          self.assertTrue(J.sparsity()==ref.sparsity_out(0))
          self.checkarray(ca.Function("f", [w], [J])(v), ref(v), digits=12)
    # Unidirectional coloring needs n directions
    e, w = fishbone(ca.SX, 20000, 1)
    self.assertEqual(ca.jacobian(e, w).nnz(), 6*20000-3)

  def test_transposed_seeds(self):
    self.message("forward/reverse with seeds transposed with respect to the arguments")
    for X in [ca.SX, ca.MX]:
      x = X.sym("x", 2)
      e = ca.vertcat(ca.sin(x[0])*x[1], x[0]**2)
      v = X.sym("v", 2)
      w = X.sym("w", 2)
      ref = ca.Function("ref", [x, v, w], [ca.jtimes(e, x, v), ca.jtimes(e, x, w, True)])
      fsens = ca.forward([e], [x], [[v.T]])[0][0]
      asens = ca.reverse([e], [x], [[w.T]])[0][0]
      f = ca.Function("f", [x, v, w], [fsens, asens])
      args = [ca.DM([0.3, 0.7]), ca.DM([1, 2]), ca.DM([3, -1])]
      for a, b in zip(f.call(args), ref.call(args)):
        self.checkarray(ca.vec(a), ca.vec(b))

if __name__ == '__main__':
    unittest.main()
