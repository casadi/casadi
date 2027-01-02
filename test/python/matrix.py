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
from casadi import mtimes
import casadi as ca
import numpy as np
from numpy import inf, pi
import casadi as c
import numpy
from numpy import eye, linalg, arange, matrix
import unittest
from types import *
from numpy import array
from helpers import casadiTestCase, check_matrix, jacobian_old, requires_linsol, skip, systemswig
from casadi.tools import capture_stdout
import re
import os
import numpy
from itertools import *

class Matrixtests(casadiTestCase):
  def test_constructorlol(self):
    self.message("List of list constructor")
    a=ca.DM(array([[1,2,3],[4,5,6],[7,8,9]]))
    b=ca.DM([[1,2,3],[4,5,6],[7,8,9]])
    self.checkarray(a,b,"List of list constructor")

  def test_sum(self):
    self.message("sum")
    D=ca.DM([[1,2,3],[4,5,6],[7,8,9]])
    self.checkarray(c.sum1(D),array([[12,15,18]]),'sum()')
    self.checkarray(c.sum2(D),array([[6,15,24]]).T,'sum()')


  def test_inv(self):
    self.message("Matrix inverse")
    a = ca.DM([[1,2],[1,3]])
    self.checkarray(c.inv(a) @ a,eye(2),"DM inverse")

  def test_trans(self):
    self.message("trans")
    a = ca.DM(0,1)
    b = a.T
    self.assertEqual(b.size1(),1)
    self.assertEqual(b.size2(),0)

  def test_vertcat(self):
    self.message("vertcat")
    A = ca.DM.ones(2,3)
    B = ca.DM(4,3)
    C = ca.vertcat(A,B)

    self.checkarray(C.shape,(6,3),"vertcat shape")
    self.assertEqual(C.nnz(),A.nnz(),"vertcat size")

    self.assertRaises(RuntimeError,lambda : ca.horzcat(A,B))

  def test_horzcat(self):
    self.message("horcat")
    A = ca.DM.ones(3,2)
    B = ca.DM(3,4)
    C = ca.horzcat(A,B)

    self.checkarray(C.shape,(3,6),"horzcat shape")
    self.assertEqual(C.nnz(),A.nnz(),"vertcat size")

    self.assertRaises(RuntimeError,lambda : ca.vertcat(A,B))

  def test_diagcat(self):

    x = ca.MX.sym("x",2,2)
    y = ca.MX.sym("y",ca.Sparsity.lower(3))
    z = ca.MX.sym("z",4,2)

    L = [x,y,z]

    fMX = ca.Function("fMX", L,[ca.diagcat(*L)])

    LSX = [ ca.SX.sym("",i.sparsity()) for i in L ]
    fSX = ca.Function("fSX", LSX,[ca.diagcat(*LSX)])

    for f in [fMX,fSX]:
      for i in range(3):
        f_in[i]=list(range(f.nnz_in(i)))  # pyright: ignore[reportUndefinedVariable]

    self.checkfunction(fMX,fSX)

  def test_veccat(self):
    self.message("vecccat")
    A = ca.DM(2,3)
    A[0,1] = 2
    A[1,0] = 1
    A[1,2] = 3
    B = ca.DM(3,1)
    B[0,0] = 4
    B[1,0] = 5
    B[2,0] = 6
    C = ca.veccat(*[A,B])

    self.checkarray(C.shape,(9,1),"veccat shape")
    self.assertEqual(C.nnz(),A.nnz()+B.nnz(),"veccat size")

    self.checkarray(tuple(C.nonzeros()),tuple(arange(1,7)),"numbers shape")

  def test_slicestepnegative(self):
    self.message("Slice step negative")
    a1 = [1,2,3,4,5]
    a2 = ca.DM(a1)

    self.checkarray(a2[0:4:-1,0],ca.DM(a1[0:4:-1])) # gives empty set
    self.checkarray(a2[4:0:-1,0],ca.DM(a1[4:0:-1])) # gives [5, 4, 3, 2]
    self.checkarray(a2[0:4:-2,0],ca.DM(a1[0:4:-2])) # gives empty set
    self.checkarray(a2[4:0:-2,0],ca.DM(a1[4:0:-2])) # gives [5, 4, 3, 2]
    self.checkarray(a2[1:4:-2,0],ca.DM(a1[1:4:-2])) # gives empty set
    self.checkarray(a2[4:1:-2,0],ca.DM(a1[4:1:-2])) # gives [5, 4, 3, 2]
    self.checkarray(a2[0:3:-2,0],ca.DM(a1[0:3:-2])) # gives empty set
    self.checkarray(a2[3:0:-2,0],ca.DM(a1[3:0:-2])) # gives [5, 4, 3, 2]
    self.checkarray(a2[::-1,0],ca.DM(a1[::-1])) # gives [5, 4, 3, 2, 1]
    self.checkarray(a2[::1,0],ca.DM(a1[::1])) # gives [1,2,3,4,5]
    self.checkarray(a2[2::-1,0],ca.DM(a1[2::-1])) # gives [3,2,1]
    self.checkarray(a2[:2:-1,0],ca.DM(a1[:2:-1])) # gives [5,4]
    self.checkarray(a2[-1::-1,0],ca.DM(a1[-1::-1])) # gives [5,4,3,2,1]
    self.checkarray(a2[:-1:-1,0],ca.DM(a1[:-1:-1])) # gives []

  def test_slice_scalar_shortcut(self):
    a1 = np.array([1, 2, 3, 4, 5])
    x = ca.SX.sym("x", 5)
    for s in [slice(-1, 0), slice(-2, 1, 3), slice(0, 1, -2), slice(2, -1, -3),
              slice(None, 0, -1), slice(None, 3, -2), slice(None, 4, -1)]:
      self.checkarray(ca.DM(a1)[s, 0], ca.DM(a1[s]))
      self.checkarray(ca.DM(a1).nz[s], ca.DM(a1[s]))
      self.checkarray(ca.Function("f", [x], [x[s, 0]])(ca.DM(a1)), ca.DM(a1[s]))

  def test_slice_negative_step_past_front(self):
    x = ca.SX.sym("x", 5)
    for X in [ca.DM([1, 2, 3, 4, 5]), x, ca.MX.sym("x", 5)]:
      for s in [slice(-1, -8, -1), slice(2, -7, -2)]:
        with self.assertInException("out of bounds"):
          X[s, 0]
        with self.assertInException("out of bounds"):
          X.nz[s]

  def test_slice_reverse_empty(self):
    for X in [ca.DM(0, 3), ca.SX(0, 3), ca.MX(0, 3)]:
      self.assertEqual(X[::-1, :].shape, np.zeros((0, 3))[::-1, :].shape)
      self.assertEqual(X[::-1, ::-1].shape, np.zeros((0, 3))[::-1, ::-1].shape)
      self.assertEqual(X.T[:, ::-1].shape, np.zeros((3, 0))[:, ::-1].shape)
      self.assertEqual(X.nz[::-1].shape, (0, 1))

  def test_indexingOutOfBounds(self):
    self.message("Indexing out of bounds")
    y = ca.DM.zeros(4, 5)
    self.assertRaises(RuntimeError,lambda : y[12,0] )
    self.assertRaises(RuntimeError,lambda : y[12,12] )
    self.assertRaises(RuntimeError,lambda : y[0,12] )
    self.assertRaises(RuntimeError,lambda : y[12,:] )
    self.assertRaises(RuntimeError,lambda : y[12:15,0] )
    self.assertRaises(RuntimeError,lambda : y[:,12] )
    self.assertRaises(RuntimeError,lambda : y[0,12:15] )
    y[-1,2]
    self.assertRaises(RuntimeError,lambda : y[-12,2] )
    y[-3:-1,2]
    self.assertRaises(RuntimeError,lambda : y[-12:-9,2] )

    def test():
      y[12,0] = 0
    self.assertRaises(RuntimeError,test)
    def test():
      y[12,12] = 0
    self.assertRaises(RuntimeError,test)
    def test():
      y[0,12] = 0
    self.assertRaises(RuntimeError,test)
    def test():
      y[12,:] = 0
    self.assertRaises(RuntimeError,test)
    def test():
      y[12:15,0] = 0
    self.assertRaises(RuntimeError,test)
    def test():
      y[:,12] = 0
    self.assertRaises(RuntimeError,test)
    def test():
      y[0,12:15] = 0
    self.assertRaises(RuntimeError,test)
    y[-1,2] = 0
    def test():
      y[-12,2] = 0
    self.assertRaises(RuntimeError,test)
    y[-3:-1,2] = 0
    def test():
      y[-12:-9,2] = 0
    self.assertRaises(RuntimeError,test)

  def huge_slice(self):
    self.message("huge slice")
    a = ca.SX.sym("a",ca.Sparsity.diag(50000))

    a[:,:]

  def test_nonmonotonous_indexing(self):
    self.message("non-monotonous indexing")
    # Regression test for #354
    A = ca.DM([[1,2,3],[4,5,6],[7,8,9]])
    B = A[[0,2,1],0]
    self.checkarray(ca.DM([1,7,4]),B,"non-monotonous")

    B = A[0,[0,2,1]]
    self.checkarray(ca.DM([1,3,2]).T,B,"non-monotonous")

  def test_IM_indexing(self):
    self.message("IM")
    A = ca.DM(2,2)
    A[0,0] = 1
    A[1,1] = 3
    A[0,1] = 2
    A[1,0] = 4


    B = ca.DM([1,2,3,4,5])

    B_ = B[A]

    self.checkarray(B_,ca.DM([[2,3],[5,4]]),"matrix indexing")

    B[A] = ca.DM([[1,2],[3,4]])

    self.checkarray(B,ca.DM([1,1,2,4,3]),"matrix indexing assignement")

    #B[A].set(DM([[10,20],[30,40]]))

    #self.checkarray(B,DM([1,10,20,40,30]),"Imatrix indexing setting")

    B = ca.DM([1,2,3,4,5])

    B_ = B[A]

    self.checkarray(array(B_),ca.DM([[2,3],[5,4]]),"Imatrix indexing")

    B[A] = ca.DM([[1,2],[3,4]])

    self.checkarray(array(B),ca.DM([1,1,2,4,3]),"Imatrix indexing assignement")

    B = ca.DM(5,1)

    self.assertRaises(Exception, lambda : B.nz[A])

  def test_sparsity_indexing(self):
    self.message("sparsity")

    B = ca.DM([[1,2,3,4,5],[6,7,8,9,10]])

    A = ca.DM([[1,1,0,0,0],[0,0,1,0,0]])
    A = ca.sparsify(A)
    sp = A.sparsity()


    self.checkarray(B[sp],ca.DM([[1,2,0,0,0],[0,0,8,0,0]]),"sparsity indexing")

    B[sp] = -4

    self.checkarray(B,ca.DM([[-4,-4,3,4,5],[6,7,-4,9,10]]),"sparsity indexing assignement")

    B = ca.DM([[1,2,3,4,5],[6,7,8,9,10]])

    B[sp] = 2*B

    self.checkarray(B,ca.DM([[2,4,3,4,5],[6,7,16,9,10]]),"Imatrix indexing assignement")

    self.assertRaises(Exception, lambda : B[ca.Sparsity.dense(4,4)])

  def test_index_setting(self):
    self.message("index setting")
    B = ca.DM([1,2,3,4,5])

    B[0] = 8
    self.checkarray(B,ca.DM([8,2,3,4,5]),"index setting")
    B[1,0] = 4
    self.checkarray(B,ca.DM([8,4,3,4,5]),"index setting")
    B[:,0] = 7
    self.checkarray(B,ca.DM([7,7,7,7,7]),"index setting")
    #B[0].set(3)
    #self.checkarray(B,DM([3,7,7,7,7]),"index setting")
    #B[0].setAll(4)
    #self.checkarray(B,DM([4,4,4,4,4]),"index setting")


  def test_issue298(self):
    self.message("Issue #298")
    a = ca.DM(4,1)
    b = c.reshape(a,2,2)
    self.assertEqual(type(a),type(b))

  def test_det(self):
    self.message("Determinant")
    npy_det = numpy.linalg.det

    a = ca.DM(1,1)
    a[0,0] = 5
    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(5):
      a[i,i] = i+1

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(4):
      a[i,i] = i+1
    a[0,4] = 3
    a[4,0] = 7

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(5):
      for j in range(5):
        a[i,j] = i+j

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(4):
      for j in range(5):
        a[i,j] = i+j

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(5):
      for j in range(4):
        a[i,j] = i+j

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(4):
      for j in range(5):
        a[i,j] = i+j
    a[4,1] = 12

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(5):
      for j in range(4):
        a[i,j] = i+j
    a[1,4] = 12

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(4):
      for j in range(5):
        a[i,j] = i+j
    a[4,2] = 12

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(5,5)
    for i in range(5):
      for j in range(4):
        a[i,j] = i+j
    a[2,4] = 12

    self.checkarray(ca.det(a),npy_det(a),"det()")

    a = ca.DM(50,50)
    for i in range(50):
      a[i,i] = i+1

    self.checkarray(ca.det(a)/npy_det(a),1,"det()")

  @skip(not ca.GlobalOptions.getSimplificationOnTheFly())
  def test_inv_sparsity(self):
    self.message("sparsity pattern of inverse")

    n = 8

    sp = ca.Sparsity.lower(n)

    x  = ca.SX(sp,ca.vertcat(*[ca.SX.sym("a%d" % i) for i in range(sp.nnz())]))


    x_ = ca.DM.ones(x.sparsity())

    I_ = ca.DM.ones(ca.inv(x).sparsity())

    # For a reducible matrix, struct(A^(-1)) = struct(A)
    self.checkarray(x_,I_,"inv")

    sp = ca.Sparsity.lower(n)

    x = ca.SX.sym("a", sp)
    x[0,n-1] = 1


    I_ = ca.DM.ones(ca.inv(x).sparsity())

    # An irreducible matrix has a dense inverse in general
    self.checkarray(ca.DM.ones(n,n),I_,"inv")

    x = ca.SX.sym("a", sp)
    x[0,int(n/2)] = 1

    s_ = ca.DM.ones(sp)
    s_[:,:int(n/2)+1] = 1

    I_ = ca.DM.ones(ca.inv_minor(x).sparsity())

    s_ = ca.densify(s_)
    T_ = ca.densify(I_)
    # An irreducible matrix does not have to be dense per se
    self.checkarray(s_,I_,"inv")

  def test_mtimes(self):
    A = ca.DM.ones((4,3))
    B = ca.DM.ones((3,8))
    C = ca.DM.ones((8,7))

    self.assertRaises(RuntimeError,lambda : mtimes([]))

    D = mtimes([A])

    self.assertEqual(D.shape[0],4)
    self.assertEqual(D.shape[1],3)

    D = mtimes([A,B])

    self.assertEqual(D.shape[0],4)
    self.assertEqual(D.shape[1],8)

    D = mtimes([A,B,C])

    self.assertEqual(D.shape[0],4)
    self.assertEqual(D.shape[1],7)

  def test_remove(self):
    self.message("remove")
    B = ca.DM([[1,2,3,4],[5,6,7,8],[9,10,11,12],[13,14,15,16],[17,18,19,20]])

    A = ca.DM(B)
    A.remove([],[])
    self.checkarray(A, B,"remove nothing")

    A = ca.DM(B)
    A.remove([],[1])
    self.checkarray(A, ca.DM([[1,3,4],[5,7,8],[9,11,12],[13,15,16],[17,19,20]]),"remove a column")

    A = ca.DM(B)
    A.remove([0,3],[1])
    self.checkarray(A, ca.DM([[5,7,8],[9,11,12],[17,19,20]]),"remove a column and two rows ")

  def test_comparisons(self):
    m = ca.DM
    A = m([[5,4],[2,1]])

    for c in [6,6.0,ca.DM([6]),np.array([6]),matrix(6)]:
      self.checkarray(A<=c,m([[1,1],[1,1]]),"<=")
      self.checkarray(A<c,m([[1,1],[1,1]]),"<")
      self.checkarray(A>c,m([[0,0],[0,0]]),">")
      self.checkarray(A>=c,m([[0,0],[0,0]]),">=")
      self.checkarray(A==c,m([[0,0],[0,0]]),"==")
      self.checkarray(A!=c,m([[1,1],[1,1]]),"!=")

      self.checkarray(c>=A,m([[1,1],[1,1]]),"<=")
      self.checkarray(c>A,m([[1,1],[1,1]]),"<")
      self.checkarray(c<A,m([[0,0],[0,0]]),">")
      self.checkarray(c<=A,m([[0,0],[0,0]]),">=")
      self.checkarray(c==A,m([[0,0],[0,0]]),"==")
      self.checkarray(c!=A,m([[1,1],[1,1]]),"!=")

    for c in [5,5.0,ca.DM([5]),np.array([5])]+([matrix(5)] if check_matrix else []):
      self.checkarray(A<=c,m([[1,1],[1,1]]),"<=")
      self.checkarray(A<c,m([[0,1],[1,1]]),"<")
      self.checkarray(A>c,m([[0,0],[0,0]]),">")
      self.checkarray(A>=c,m([[1,0],[0,0]]),">=")
      self.checkarray(A==c,m([[1,0],[0,0]]),"==")
      self.checkarray(A!=c,m([[0,1],[1,1]]),"!=")

      self.checkarray(c>=A,m([[1,1],[1,1]]),"<=")
      self.checkarray(c>A,m([[0,1],[1,1]]),"<")
      self.checkarray(c<A,m([[0,0],[0,0]]),">")
      self.checkarray(c<=A,m([[1,0],[0,0]]),">=")
      self.checkarray(c==A,m([[1,0],[0,0]]),"==")
      self.checkarray(c!=A,m([[0,1],[1,1]]),"!=")

    for c in [4,4.0,ca.DM([4]),np.array([4]),matrix(4)]:
      self.checkarray(A<=c,m([[0,1],[1,1]]),"<=")
      self.checkarray(A<c,m([[0,0],[1,1]]),"<")
      self.checkarray(A>c,m([[1,0],[0,0]]),">")
      self.checkarray(A>=c,m([[1,1],[0,0]]),">=")
      self.checkarray(A==c,m([[0,1],[0,0]]),"==")
      self.checkarray(A!=c,m([[1,0],[1,1]]),"!=")

      self.checkarray(c>=A,m([[0,1],[1,1]]),"<=")
      self.checkarray(c>A,m([[0,0],[1,1]]),"<")
      self.checkarray(c<A,m([[1,0],[0,0]]),">")
      self.checkarray(c<=A,m([[1,1],[0,0]]),">=")
      self.checkarray(c==A,m([[0,1],[0,0]]),"==")
      self.checkarray(c!=A,m([[1,0],[1,1]]),"!=")

    for c in [1,1.0,ca.DM([1]),np.array([1]),matrix(1)]:
      self.checkarray(A<=c,m([[0,0],[0,1]]),"<=")
      self.checkarray(A<c,m([[0,0],[0,0]]),"<")
      self.checkarray(A>c,m([[1,1],[1,0]]),">")
      self.checkarray(A>=c,m([[1,1],[1,1]]),">=")
      self.checkarray(A==c,m([[0,0],[0,1]]),"==")
      self.checkarray(A!=c,m([[1,1],[1,0]]),"!=")

      self.checkarray(c>=A,m([[0,0],[0,1]]),"<=")
      self.checkarray(c>A,m([[0,0],[0,0]]),"<")
      self.checkarray(c<A,m([[1,1],[1,0]]),">")
      self.checkarray(c<=A,m([[1,1],[1,1]]),">=")
      self.checkarray(c==A,m([[0,0],[0,1]]),"==")
      self.checkarray(c!=A,m([[1,1],[1,0]]),"!=")

    for c in [0,ca.DM([0]),np.array([0]),matrix(0)]:
      self.checkarray(A<=c,m([[0,0],[0,0]]),"<=")
      self.checkarray(A<c,m([[0,0],[0,0]]),"<")
      self.checkarray(A>c,m([[1,1],[1,1]]),">")
      self.checkarray(A>=c,m([[1,1],[1,1]]),">=")
      self.checkarray(A==c,m([[0,0],[0,0]]),"==")
      self.checkarray(A!=c,m([[1,1],[1,1]]),"!=")

      self.checkarray(c>=A,m([[0,0],[0,0]]),"<=")
      self.checkarray(c>A,m([[0,0],[0,0]]),"<")
      self.checkarray(c<A,m([[1,1],[1,1]]),">")
      self.checkarray(c<=A,m([[1,1],[1,1]]),">=")
      self.checkarray(c==A,m([[0,0],[0,0]]),"==")
      self.checkarray(c!=A,m([[1,1],[1,1]]),"!=")

  def test_truth(self):
    self.assertTrue(bool(ca.DM([1])))
    self.assertFalse(bool(ca.DM([0])))
    self.assertTrue(bool(ca.DM([0.2])))
    self.assertTrue(bool(ca.DM([-0.2])))
    self.assertRaises(Exception, lambda : bool(ca.DM([2.0,3])))
    self.assertRaises(Exception, lambda : bool(ca.DM()))

  def test_listslice(self):
    def check(d,rowbase,colbase):
      for col in permutations(colbase):
        for row in permutations(rowbase):
          r = ca.DM.zeros(len(row),len(col))
          for i,ii in enumerate(row):
            for j,jj in enumerate(col):
              r[i,j] = d[ii,jj]
          self.checkarray(d[row,col],r,"%s[%s,%s]" % (repr(d),str(row),str(col)))


    # get1
    check(ca.DM(ca.Sparsity.dense(3,3),list(range(3*3))),[0,1,2],[0,1,2])
    check(ca.DM(ca.Sparsity.dense(4,4),list(range(4*4))),[0,1,3],[0,2,3])
    check(ca.DM(ca.Sparsity.dense(3,3),list(range(3*3))),[0,0,1],[0,0,1])
    check(ca.DM(ca.Sparsity.dense(3,3),list(range(3*3))),[0,0,2],[0,0,2])
    check(ca.DM(ca.Sparsity.dense(3,3),list(range(3*3))),[1,1,2],[1,1,2])

    sp = ca.Sparsity.lower(4)
    d = ca.DM(sp,list(range(sp.nnz())))
    check(d,[0,1,3],[0,2,3])
    check(d.T,[0,1,3],[0,2,3])

    sp = ca.Sparsity.rowcol([0,1,2],[0,1],4,4)
    d = ca.DM(sp,list(range(sp.nnz())))
    check(d,[0,3],[0,2])

    # get2
    check(ca.DM(ca.Sparsity.dense(2,2),list(range(2*2))),[0,0,0],[0,0,0])
    check(ca.DM(ca.Sparsity.dense(2,2),list(range(2*2))),[0,0,1],[0,0,1])
    check(ca.DM(ca.Sparsity.dense(2,2),list(range(2*2))),[1,1,0],[1,1,0])
    check(ca.DM(ca.Sparsity.dense(2,2),list(range(2*2))),[1,1,1],[1,1,1])

    sp = ca.Sparsity.lower(3)
    d = ca.DM(sp,list(range(sp.nnz())))
    check(d,[0,1,2],[0,1,2])
    check(d.T,[0,1,2],[0,1,2])

    sp = ca.Sparsity.rowcol([0,2],[0,1],4,4)
    d = ca.DM(sp,list(range(sp.nnz())))
    check(d,[0,1,3],[0,2,3])

  def test_sparsesym(self):
    # feature removed in 73f407e
    return
    self.message("sparsesym")
    D = ca.DM([[1,2,-3],[2,-1,0],[-3,0,5]])
    D = ca.sparsify(D)

    i = D.getSym()
    #self.checkarray(list(i),[1,2,-1,-3,5])
    A = 2*D
    A.setSym(i)
    self.checkarray(A,D)

  def test_diagcat(self):
    self.message("diagcat")
    C = ca.diagcat(*[ca.DM([[-1.4,-3.2],[-3.2,-28]]),ca.DM([[15,-12,2.1],[-12,16,-3.8],[2.1,-3.8,15]]),1.8,-4.0])
    r = ca.DM([[-1.4,-3.2,0,0,0,0,0],[-3.2,-28,0,0,0,0,0],[0,0,15,-12,2.1,0,0],[0,0,-12,16,-3.8,0,0],[0,0,2.1,-3.8,15,0,0],[0,0,0,0,0,1.8,0],[0,0,0,0,0,0,-4]])
    r = ca.sparsify(r)
    self.checkarray(C,r)

  def test_diag_sparse(self):
    self.message("diag sparse")

    for n in [[0,1,0,0,2,3,4,5,6,0],[1,2,3,0],[0,1,2,3]]:
      d = ca.DM(n)
      D = ca.DM(n)
      d = ca.sparsify(d)
      m = c.diag(d)
      M = ca.sparsify(c.diag(D))

      self.checkarray(m.sparsity().colind(),M.sparsity().colind())
      self.checkarray(m.sparsity().row(),M.sparsity().row())

  def test_sprank(self):
    self.message("sprank")

    a = ca.DM([[1,0,0],[0,1,0],[0,0,1]])
    a = ca.sparsify(a)
    self.assertEqual(ca.sprank(a),3)

    a = ca.DM([[1,0,0],[0,0,0],[0,0,1]])
    a = ca.sparsify(a)
    self.assertEqual(ca.sprank(a),2)

    a = ca.DM([[0,0,0],[0,0,0],[0,0,1]])
    a = ca.sparsify(a)
    self.assertEqual(ca.sprank(a),1)

    a = ca.DM([[0,0,0],[0,0,0],[0,0,0]])
    a = ca.sparsify(a)
    self.assertEqual(ca.sprank(a),0)

    self.assertEqual(ca.sprank(ca.DM.ones(1,3)),1)
    self.assertEqual(ca.sprank(ca.DM.ones(3,1)),1)
    self.assertEqual(ca.sprank(ca.DM.ones(2,3)),2)
    self.assertEqual(ca.sprank(ca.DM.ones(3,2)),2)
    self.assertEqual(ca.sprank(ca.DM.ones(3,3)),3)
    self.assertEqual(ca.sprank(ca.DM.ones(3,3)),3)

    A = ca.DM(6,4)
    A[0,0] = 1
    A[1,2] = 1
    A[2,2] = 1
    A[5,3] = 1

    self.assertEqual(ca.sprank(A),3)

  def test_cross(self):
    self.message("cross products")

    crossc = c.cross

    self.checkarray(crossc(ca.DM([1,0,0]),ca.DM([0,1,0])),ca.DM([0,0,1]))

    self.checkarray(crossc(ca.DM([1.1,1.3,1.7]),ca.DM([2,3,13])),ca.DM([11.8,-10.9,0.7]))
    self.checkarray(crossc(ca.DM([1.1,1.3,1.7]).T,ca.DM([2,3,13]).T),ca.DM([11.8,-10.9,0.7]).T)

    self.checkarray(crossc(ca.DM([[1.1,1.3,1.7],[1,0,0],[0,0,1],[4,5,6]]),ca.DM([[2,3,13],[0,1,0],[0,0,1],[1,0,1]])),ca.DM([[11.8,-10.9,0.7],[0,0,1],[0,0,0],[5,2,-5]]))
    self.checkarray(crossc(ca.DM([[1.1,1.3,1.7],[1,0,0],[0,0,1],[4,5,6]]).T,ca.DM([[2,3,13],[0,1,0],[0,0,1],[1,0,1]]).T),ca.DM([[11.8,-10.9,0.7],[0,0,1],[0,0,0],[5,2,-5]]).T)

    self.checkarray(crossc(ca.DM([[1.1,1.3,1.7],[1,0,0],[0,0,1],[4,5,6]]),ca.DM([[2,3,13],[0,1,0],[0,0,1],[1,0,1]]),2),ca.DM([[11.8,-10.9,0.7],[0,0,1],[0,0,0],[5,2,-5]]))

    self.checkarray(crossc(ca.DM([[1.1,1.3,1.7],[1,0,0],[0,0,1],[4,5,6]]).T,ca.DM([[2,3,13],[0,1,0],[0,0,1],[1,0,1]]).T,1),ca.DM([[11.8,-10.9,0.7],[0,0,1],[0,0,0],[5,2,-5]]).T)

  def test_is_regular(self):
    self.assertTrue(ca.DM([1,2]).is_regular())
    self.assertFalse(ca.DM([1,inf]).is_regular())
    self.assertFalse(ca.DM.nan(2).is_regular())

  def test_sizes(self):
    self.assertEqual(ca.Sparsity.diag(10).nnz_diag(),10)
    self.assertEqual(ca.Sparsity.diag(10).nnz_upper(),10)
    self.assertEqual(ca.Sparsity.diag(10).nnz_lower(),10)
    self.assertEqual(ca.Sparsity.dense(10,10).nnz_lower(),10*11/2)
    self.assertEqual(ca.Sparsity.dense(10,10).nnz_upper(),10*11/2)
    self.assertEqual(ca.Sparsity.dense(10,10).nnz_diag(),10)

    self.assertEqual(ca.sparsify(ca.DM([[1,1,0],[1,0,1],[0,0,0]])).nnz_diag(),1)
    self.assertEqual(ca.sparsify(ca.DM([[1,1,0],[1,0,1],[0,0,0]])).nnz_lower(),2)
    self.assertEqual(ca.sparsify(ca.DM([[1,1,0],[1,0,1],[0,0,0]])).nnz_upper(),3)

  def test_tril2symm(self):
    a = ca.DM(ca.Sparsity.upper(3),list(range(ca.Sparsity.upper(3).nnz()))).T
    s = ca.tril2symm(a)
    self.checkarray(s,ca.DM([[0,1,3],[1,2,4],[3,4,5]]))

    with self.assertRaises(Exception):
      ca.tril2symm(ca.DM.ones(5,3))

    print(ca.DM.ones(5,5).nnz_upper()-ca.DM.ones(5,5).nnz_diag())

    with self.assertRaises(Exception):
      ca.tril2symm(ca.DM.ones(5,5))

  def test_not_null(self):
    x = ca.MX.sym('x',3,1)
    sp = ca.Sparsity.upper(2)
    ca.MX(sp,x)

  def test_segfault(self):
    x = ca.MX.sym('x',10,1)
    sp = ca.Sparsity.upper(2)
    y = ca.triu2symm(ca.MX(sp,x[1:4]))
    f = ca.Function("f", [x],[y])

  def test_append_empty(self):
    a = ca.vertcat(ca.DM(0,0),ca.DM(0,2))

    self.assertEqual(a.size1(),0)
    self.assertEqual(a.size2(),2)

    a = ca.vertcat(ca.DM(0,0),ca.DM(2,0),ca.DM(3,0))

    self.assertEqual(a.size1(),5)
    self.assertEqual(a.size2(),0)

  def test_vertcat_empty(self):
    a = ca.DM(0,2)
    v = ca.vertcat(a,a)

    self.assertEqual(v.size1(),0)
    self.assertEqual(v.size2(),2)

    a = ca.DM(2,0)
    v = ca.vertcat(a,a)

    self.assertEqual(v.size1(),4)
    self.assertEqual(v.size2(),0)

  def test_vertsplit(self):
    a = ca.DM(ca.Sparsity.upper(5),list(range(int(5*6/2)))).T
    v = ca.vertsplit(a,[0,2,4,5])

    self.assertEqual(len(v),3)
    self.checkarray(v[0],ca.DM([[0,0,0,0,0],[1,2,0,0,0]]))
    self.checkarray(v[1],ca.DM([[3,4,5,0,0],[6,7,8,9,0]]))
    self.checkarray(v[2],ca.DM([[10,11,12,13,14]]))

    v = ca.vertsplit(a)
    self.assertEqual(len(v),a.size1())
    self.checkarray(v[0],ca.DM([[0,0,0,0,0]]))
    self.checkarray(v[1],ca.DM([[1,2,0,0,0]]))
    self.checkarray(v[2],ca.DM([[3,4,5,0,0]]))
    self.checkarray(v[3],ca.DM([[6,7,8,9,0]]))
    self.checkarray(v[4],ca.DM([[10,11,12,13,14]]))

    v = ca.vertsplit(a,[0,2,4,5])
    self.assertEqual(len(v),3)
    self.checkarray(v[0],ca.DM([[0,0,0,0,0],[1,2,0,0,0]]))
    self.checkarray(v[1],ca.DM([[3,4,5,0,0],[6,7,8,9,0]]))
    self.checkarray(v[2],ca.DM([[10,11,12,13,14]]))

    v = ca.vertsplit(a,[0,0,3,5])
    self.assertEqual(len(v),3)
    self.assertEqual(v[0].size1(),0)
    self.assertEqual(v[0].size2(),5)
    self.checkarray(v[1],ca.DM([[0,0,0,0,0],[1,2,0,0,0],[3,4,5,0,0]]))
    self.checkarray(v[2],ca.DM([[6,7,8,9,0],[10,11,12,13,14]]))

  def test_horzsplit(self):
    a = ca.DM(ca.Sparsity.upper(5),list(range(int(5*6/2)))).T
    v = ca.horzsplit(a,[0,2,4,5])

    self.assertEqual(len(v),3)
    self.checkarray(v[0],ca.DM([[0,0],[1,2],[3,4],[6,7],[10,11]]))
    self.checkarray(v[1],ca.DM([[0,0],[0,0],[5,0],[8,9],[12,13]]))
    self.checkarray(v[2],ca.DM([[0],[0],[0],[0],[14]]))

    v = ca.horzsplit(a)
    self.assertEqual(len(v),a.size1())
    self.checkarray(v[0],ca.DM([0,1,3,6,10]))
    self.checkarray(v[1],ca.DM([0,2,4,7,11]))
    self.checkarray(v[2],ca.DM([0,0,5,8,12]))
    self.checkarray(v[3],ca.DM([0,0,0,9,13]))
    self.checkarray(v[4],ca.DM([0,0,0,0,14]))

    v = ca.horzsplit(a,[0,2,4,5])
    self.assertEqual(len(v),3)
    self.checkarray(v[0],ca.DM([[0,0],[1,2],[3,4],[6,7],[10,11]]))
    self.checkarray(v[1],ca.DM([[0,0],[0,0],[5,0],[8,9],[12,13]]))
    self.checkarray(v[2],ca.DM([[0],[0],[0],[0],[14]]))

    v = ca.horzsplit(a,[0,0,3,5])
    self.assertEqual(len(v),3)
    self.assertEqual(v[0].size1(),5)
    self.assertEqual(v[0].size2(),0)
    self.checkarray(v[1],ca.DM([[0,0,0],[1,2,0],[3,4,5],[6,7,8],[10,11,12]]))
    self.checkarray(v[2],ca.DM([[0,0],[0,0],[0,0],[9,0],[13,14]]))

  def test_blocksplit(self):
    a = ca.DM(ca.Sparsity.upper(5),list(range(int(5*6/2)))).T
    v = ca.blocksplit(a,[0,2,4,5],[0,1,3,5])

    self.checkarray(v[0][0],ca.DM([0,1]))
    self.checkarray(v[0][1],ca.DM([[0,0],[2,0]]))
    self.checkarray(v[1][0],ca.DM([3,6]))
    self.checkarray(ca.blockcat(v),a)

  def test_solve(self):
    import random

    spA = [
      ca.Sparsity.dense(1,1)
    ]

    for n in range(2,5):
      spA+= [
        ca.Sparsity.diag(n),
        ca.Sparsity.dense(n,n),
        ca.Sparsity.lower(n),
        ca.Sparsity.lower(n).T,
        ca.Sparsity.banded(n,1),
        ca.diagcat(*[ca.Sparsity.diag(n),ca.Sparsity.dense(n,n)]),
        ca.diagcat(*[ca.Sparsity.diag(n),ca.Sparsity.lower(n)]),
        ca.diagcat(*[ca.Sparsity.diag(n),ca.Sparsity.lower(n).T]),
        ca.diagcat(*[ca.Sparsity.lower(n),ca.Sparsity.lower(n).T]),
        ca.Sparsity.diag(n)+ca.Sparsity.rowcol([0],[n-1],n,n),
        ca.Sparsity.diag(n)+ca.Sparsity.rowcol([0,n-1],[n-1,0],n,n),
        ca.Sparsity.diag(n)+ca.Sparsity.triplet(n,n,[0],[n-1]),
        ca.Sparsity.diag(n)+ca.Sparsity.triplet(n,n,[0,n-1],[n-1,0]),
      ]

    for sA in spA:

      random.seed(1)
      a = ca.DM(sA,[random.random() for i in range(sA.nnz())])
      A = ca.SX.sym("a",a.sparsity())
      for sB in [ ca.Sparsity.dense(a.size1(),1), ca.vertcat(ca.Sparsity.dense(1,1),ca.Sparsity(a.size1()-1,1)),ca.Sparsity.lower(a.size1()),ca.Sparsity.lower(a.size1()).T]:

        b = ca.DM(sB,[random.random() for i in range(sB.nnz())])
        B = ca.SX.sym("B",b.sparsity())
        C = ca.solve(A,B)

        f = ca.Function("f", [A,B],[C])


        c = f(a,b)

        c_ref = ca.DM(linalg.solve(a,b))
        c_ref = ca.sparsify(c_ref)

        print(sA.dim(), sB.dim())



        #try:
        print("foo",c,c_ref)
        self.checkarray(c,c_ref)
        #self.assertTrue(min((IM.ones(c_ref.sparsity())-IM.ones(c.sparsity())).nonzeros())==0)
        #except Exception as e:
        #  c.print_dense()
        #  print("sol:")
        #  c.sparsity().spy()
        #  print("ref:")
        #  c_ref.sparsity().spy()
        #  c_ref.print_dense()
        #  a.print_dense()
        #  raise e

  def test_kron(self):
    a = ca.sparsify(ca.DM([[1,0,6],[2,7,0]]))
    b = ca.sparsify(ca.DM([[1,0,0],[2,3,7],[0,0,9],[1,12,13]]))

    c_ = c.kron(a,b)

    self.assertEqual(c_.size1(),a.size1()*b.size1())
    self.assertEqual(c_.size2(),a.size2()*b.size2())
    self.assertEqual(c_.nnz(),a.nnz()*b.nnz())

    self.checkarray(c_,numpy.kron(a,b))

  def test_vec_kron(self):
    A = ca.SX.sym("A",2,3)
    B = ca.SX.sym("B",4,5)
    P = ca.SX.sym("P",A.size2(),B.size1())

    f = ca.Function("f", [ca.vec(P.T),A,B],[ca.vec(mtimes([A,P,B]).T)])

    J = jacobian_old(f, 0, 0)
    J_in = []
    J_in.append(numpy.random.rand(*ca.vec(P.T).shape))
    J_in.append(numpy.random.rand(*A.shape))
    J_in.append(numpy.random.rand(*B.shape))

    res, _  =  J(*J_in)

    ref =  ca.kron(J_in[1],J_in[2].T)

    self.checkarray(res,ref)

  def test_repmat(self):
    a = ca.DM([[1,2],[3,4],[5,6]])
    self.checkarray(ca.repmat(a,2,3),ca.kron(ca.DM.ones(2,3),a))

  def test_triu(self):
    a = ca.DM([[1,2],[3,4]])
    b = ca.triu(a)
    self.checkarray(b, ca.DM([[1,2],[0,4]]) )


  def test_tril(self):
    a = ca.DM([[1,2],[3,4]])
    b = ca.tril(a)
    self.checkarray(b, ca.DM([[1,0],[3,4]]) )

  def test_nz(self):
    a = ca.sparsify(ca.DM([[1,2],[0,0],[3,4]]))
    self.checkarray(a.nz[:], ca.DM([1,3,2,4]) )
    self.checkarray(len(a.nz), 4 )
    self.checkarray(a.nz[:-1], ca.DM([1,3,2]) )
    self.checkarray(a.nz[0], ca.DM([1]) )

  def test_norm_inf_mul(self):
    numpy.random.seed(0)

    A = numpy.random.random((10,2))
    B = numpy.random.random((2,8))

    self.checkarray(ca.norm_inf_mul(A,B),ca.norm_inf(A @ B))
    self.checkarray(ca.DM(ca.norm_0_mul(A,B)),mtimes(A,B).nnz())

    # Sparse
    for i in range(5):
      A[numpy.random.randint(A.shape[0]),numpy.random.randint(A.shape[1])] = 0
      B[numpy.random.randint(B.shape[0]),numpy.random.randint(B.shape[1])] = 0

    A = ca.sparsify(A)
    B = ca.sparsify(B)

    self.checkarray(ca.norm_inf_mul(A,B),ca.norm_inf(A @ B))
    self.checkarray(ca.DM(ca.norm_0_mul(A,B)),mtimes(A,B).nnz())


    A = numpy.random.random((8,2))
    B = numpy.random.random((2,10))

    self.checkarray(ca.norm_inf_mul(A,B),ca.norm_inf(A @ B))
    self.checkarray(ca.DM(ca.norm_0_mul(A,B)),mtimes(A,B).nnz())

    # Sparse
    for i in range(5):
      A[numpy.random.randint(A.shape[0]),numpy.random.randint(A.shape[1])] = 0
      B[numpy.random.randint(B.shape[0]),numpy.random.randint(B.shape[1])] = 0

    A = ca.sparsify(A)
    B = ca.sparsify(B)

    self.checkarray(ca.norm_inf_mul(A,B),ca.norm_inf(A @ B))
    self.checkarray(ca.DM(ca.norm_0_mul(A,B)),mtimes(A,B).nnz())

  def  test_mul3_issue_1465(self):

    w2 = ca.SX.sym("w",2,1)
    w3 = ca.SX.sym("w",3,1)
    Q = np.eye(2)

    mtimes(w2.T,Q)
    w2.T @ Q
    with self.assertInException("Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2."):
      mtimes(w3.T,Q)
    with self.assertInException("Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2."):
      w3.T @ Q

    mtimes([w2.T,Q,w2])
    with self.assertInException("Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2."):
      mtimes([w3.T,Q,w2])
    with self.assertInException("Matrix product with incompatible dimensions. Lhs is 1x2 and rhs is 3x1."): 
      mtimes([w2.T,Q,w3])
    with self.assertInException("Matrix product with incompatible dimensions. Lhs is 1x3 and rhs is 2x2."):
      mtimes([w3.T,Q,w3])

    with self.assertInException("unsupported operand type(s) for @: 'SX' and 'NoneType'"):
      w2.T @ None # pyright: ignore[reportCallIssue,reportArgumentType, reportOperatorIssue]
    
    proto = "casadi_mtimes(casadi::Sparsity const &" if systemswig else "mtimes(Sparsity,Sparsity,str)"
    with self.assertInException(proto):
      mtimes(w2,None) # pyright: ignore[reportCallIssue,reportArgumentType]
  
    with self.assertInException(proto):
      mtimes(w2.T,Q,None) # pyright: ignore[reportCallIssue,reportArgumentType]

    with self.assertInException(proto):
      mtimes(w2.T,Q,w2) # pyright: ignore[reportCallIssue,reportArgumentType]

  def test_chol(self):
    numpy.random.seed(0)

    for i in range(4):
      A = numpy.random.random((3,3))
      H = A @ A.T

      R = ca.chol(H)

      assert R.is_triu()
      self.checkarray(R.T @ R,H)
  def test_skew(self):
    x = ca.DM([1,7,13])
    self.checkarray(ca.inv_skew(ca.skew(x)),x)
    y = ca.DM([0.2,0.9,0.4])
    self.checkarray(ca.skew(x) @ y,ca.cross(x,y))

  def test_nz_overflow(self):
    d = ca.DM([2,3])
    r = d.nz[:]
    self.checkarray(r,d)

  def test_DMcrash(self):
    with self.assertRaises(Exception):
      ca.DM([ca.DM([1,2]),ca.DM([1,2])])  # pyright: ignore[reportCallIssue,reportArgumentType]
    a = ca.DM([ca.DM([1]),ca.DM([2])])  # pyright: ignore[reportCallIssue,reportArgumentType]
    self.checkarray(a,ca.DM([1,2]))

  def test_sparsity_operation(self):
    L = [ca.DM(1), ca.DM(ca.Sparsity(1,1),1), ca.DM(ca.Sparsity(2,1),1), ca.DM(ca.Sparsity.dense(2,1),1)]

    for a in L:
      for b in L:
        c = a*b

        if a.nnz()==0 or b.nnz()==0:
          self.assertTrue(c.nnz()==0)
        else:
          self.assertTrue(c.nnz()>0)

    self.assertTrue(ca.sum2(ca.DM(ca.Sparsity(1,1),1)).nnz()==0)

  def test_matlab_operations(self):

    data = [ np.array([[1,3],[11,17]]) , np.array([[1,3]]) ,np.array([[1],[3]]), np.array([[3]])]

    for A in data:
      B = ca.reshape(ca.DM(A),A.shape)  # pyright: ignore[reportCallIssue,reportArgumentType]
      #self.checkarray(np.cumsum(A),cumsum(B))
      self.checkarray(np.cumsum(A,0),ca.cumsum(B,0))
      self.checkarray(np.cumsum(A,1),ca.cumsum(B,1))

      Bs = ca.MX.sym("B",B.shape)
      A0 = ca.cumsum(B,0)
      A1 = ca.cumsum(B,1)

      self.checkarray(np.cumsum(A,0),ca.evalf(ca.cumsum(ca.MX(B),0)))
      self.checkarray(np.cumsum(A,1),ca.evalf(ca.cumsum(B,1)))

      f = ca.Function("f",[Bs],[A0,A1])
      self.checkfunction(f,f.expand(),inputs = [B])
      self.check_codegen(f,inputs=[B],check_serialize=True)

      #self.checkarray(np.diff(A),diff(B))

      #self.checkarray(np.diff(A,1),diff(B,1))
      #self.checkarray(np.diff(A,2),diff(B,2))

      self.checkarray(np.diff(A,1,0),ca.diff(B,1,0))
      #self.checkarray(np.diff(A,1,1),diff(B,1,1))


  def test_singular_repmat(self):
    for X in [ca.DM, ca.SX, ca.MX, ca.Sparsity]:
      for n_b in [0,2]:
        for m_b in [0,2]:
          b = X(n_b, m_b)

          for n in [0,3]:
            for m in [0,3]:
              self.assertEqual(ca.repmat(b, n, m).shape,(n_b * n, m_b * m))


  def test_serialize(self):
    for a in [ca.DM(), ca.DM(2), ca.DM([1,2]),ca.DM([[1,2],[3,4],[5,6]])]:
      b = ca.DM.deserialize(a.serialize())
      self.checkarray(a,b)

  def test_iterable(self):
    a = ca.DM([1,2,3])
    b = list(iter(a.nz))
    self.checkarray(a,ca.DM(b))  # pyright: ignore[reportCallIssue,reportArgumentType]

    with self.assertInException("CasADi matrices are not iterable"):
      iter(a)

    # issue #2756: iteration protocol expects TypeError for non-iterables
    for x in [a, ca.SX.sym("x",2), ca.MX.sym("x",2)]:
      with self.assertRaises(TypeError):
        iter(x)

  def test_toarray(self):
    # issue #2951: toarray avoids a transpose; check layout and values
    A = ca.DM([[1,2,0],[0,4,5]])
    for a in [A, ca.sparsify(A), ca.tril(ca.DM([[1,2],[3,4]])), ca.DM([1,2,3]), ca.DM([1,2,3]).T, ca.DM(3), ca.DM(3,0), ca.DM(0,3)]:
      r = a.toarray()
      assert isinstance(r, np.ndarray)
      self.assertTrue(r.flags["C_CONTIGUOUS"])
      self.assertEqual(r.shape, a.shape)
      self.checkarray(r, np.array(a.full()))
    v = ca.DM([1,2,3]).toarray(True)
    assert isinstance(v, np.ndarray)
    self.assertEqual(v.shape, (3,))
    self.assertEqual(ca.DM(3).toarray(True), 3.0)

  def test_from_file(self):
    a = ca.sparsify(ca.DM([[1,0,-6,5,0],[4,0,-4e-301,9.3e-18,0]]))

    a.print_dense()

    a[0,4] = 0
    a[1,1] = 0
    a.to_file("test.mtx")

    with self.assertInException("foobar.mtx"):
      ca.DM.from_file("foobar.mtx")
    b = ca.DM.from_file("test.mtx")

    self.assertTrue(a.sparsity()==b.sparsity())
    self.checkarray(a,b)

    a.to_file("test.txt")
    b = ca.DM.from_file("test.txt")
    self.checkarray(a,b)

    for s in ["1 00 -6 5 0\n4 0 -4e-301 9.3e-18 00\n",
              "1 00 -6 5 0\n4 0 -4e-301 9.3e-18 00",
              "1 00 -6 5 0 \n4 0 -4e-301 9.3e-18 00   ",
              "1\t00\t-6\t5\t0\t\n4 0 -4e-301 9.3e-18 00\n",
              "1 00 -6 5 0\n%foobar\n4 0 -4e-301 9.3e-18 00\n"]:

      with open("test2.txt","w") as f:
        f.write(s)
      b = ca.DM.from_file("test2.txt")
      self.assertTrue(a.sparsity()==b.sparsity())
      self.assertTrue(float(ca.norm_1(a-b))==0)

    with open("test.txt","w") as f:
      f.write("1 aa 6\n4 8 9e-18\n")


    with self.assertInException("Parsing"):
      ca.DM.from_file("test.txt")

    a = ca.DM([3, inf, -inf, np.nan])
    a.to_file("test.txt")
    b = ca.DM.from_file("test.txt")
    self.checkarray(a,b)

    for s in [(0, 0), (0, 3), (3, 0)]:
      ca.DM(*s).to_file("test.txt")
      self.assertEqual(ca.DM.from_file("test.txt").shape, s)
  def test_norm_2(self):
    a = np.array([1,2,3])
    r = np.linalg.norm(a)
    for M in [ca.DM,ca.MX,ca.SX]:
      self.checkarray(ca.evalf(ca.norm_2(M(a))),r)
      self.checkarray(ca.evalf(ca.norm_2(M(a).T)),r)

  def test_ldl(self):
    numpy.random.seed(1)
    ca.DM.rng(1)
    H = ca.diagcat(ca.DM.rand(5,5),ca.DM.rand(5,5))
    H = H+H.T+2*ca.DM.eye(10)

    p = np.random.permutation(10)
    H = H[p,p]


    [D,Lt,p] = ca.ldl(H)
    P = ca.DM.eye(10)[:,p]

    F = ca.sqrt(ca.diag(D)) @ (ca.DM.eye(10)+Lt) @ P.T
    print(H-F.T @ F)
    self.assertTrue(ca.norm_fro(H-F.T @ F)<=1e-14)


  def test_im_bugs(self):
    a = ca.vertcat(1,2)
    self.assertTrue(isinstance(a,ca.DM))
    self.checkarray(c.linspace(1,3,10),c.linspace(1.0,3.0,10))

  def test_linspace(self):
    # CasADi's linspace must agree bit-for-bit with numpy.linspace, for
    # DM (numeric) and for MX/SX after Function evaluation. This pins down
    # the FP recipe so future refactors (incl. MX node-count optimizations)
    # cannot silently change the numerics.
    cases = [(1.0, 3.0), (-2.5, 7.25), (0.0, 1.0), (1e10, 1e-10), (-1.0, 1.0)]
    sizes = [2, 3, 5, 10, 100, 1001]
    for a, b in cases:
      for n in sizes:
        ref = numpy.linspace(a, b, n)

        dm = numpy.array(c.linspace(ca.DM(a), ca.DM(b), n)).ravel()
        self.assertTrue(numpy.array_equal(dm, ref),
                        "DM linspace mismatch a=%g b=%g n=%d" % (a, b, n))

        x = ca.MX.sym('x'); y = ca.MX.sym('y')
        f = ca.Function('f', [x, y], [c.linspace(x, y, n)])
        mx = numpy.array(f(a, b)).ravel()
        self.assertTrue(numpy.array_equal(mx, ref),
                        "MX linspace mismatch a=%g b=%g n=%d" % (a, b, n))

        x = ca.SX.sym('x'); y = ca.SX.sym('y')
        f = ca.Function('f', [x, y], [c.linspace(x, y, n)])
        sx = numpy.array(f(a, b)).ravel()
        self.assertTrue(numpy.array_equal(sx, ref),
                        "SX linspace mismatch a=%g b=%g n=%d" % (a, b, n))

  def test_linspace_matrix(self):
    for sa, sb in [((2, 1), (2, 1)), ((2, 3), (2, 3)), ((1, 1), (2, 1))]:
      for n in [1, 2, 3, 5]:
        x = ca.SX.sym("x", *sa); y = ca.SX.sym("y", *sb)
        ref = ca.Function("ref", [x, y], [c.linspace(x, y, n)])
        x = ca.MX.sym("x", *sa); y = ca.MX.sym("y", *sb)
        f = ca.Function("f", [x, y], [c.linspace(x, y, n)])
        self.checkfunction_light(f, ref, inputs=[ca.DM.rand(*sa), ca.DM.rand(*sb)])
    x = ca.MX.sym("x", 2, 3); y = ca.MX.sym("y", 2, 3)
    self.assertEqual(ca.n_nodes(c.linspace(x, y, 5)), ca.n_nodes(c.linspace(x, y, 1000)))

  def test_linspace_mx_node_count(self):
    # MX linspace should yield O(1) graph nodes regardless of nsteps.
    x = ca.MX.sym('x'); y = ca.MX.sym('y')
    n_small = ca.n_nodes(c.linspace(x, y, 5))
    n_large = ca.n_nodes(c.linspace(x, y, 1000))
    # Allow some slack but reject O(n) growth.
    self.assertTrue(n_large < n_small + 5,
                    "MX linspace node count grew with nsteps: %d -> %d"
                    % (n_small, n_large))

  def test_permutation(self):
    n = 10
    numpy.random.seed(1)
    p = np.random.permutation(n)
    S = ca.Sparsity.permutation(p)
    self.checkarray(ca.DM(p).T,S.permutation_vector())
    self.assertTrue(S.is_permutation())
    v = ca.DM.rand(n)
    self.checkarray(S @ v, v[p])
    S = ca.Sparsity.permutation(p, True)
    self.checkarray(((S @ v))[p], v)

  def test_sparsity_orthonormality(self):
    alltests = [('is_orthonormal_rows',True),('is_orthonormal_columns',True),('is_selection',True),('is_orthonormal_rows',False),('is_orthonormal_columns',False),('is_selection',False),('is_permutation',),('is_orthonormal',False),('is_orthonormal',True)]
    
    def check_properties(S,prop):
      for p in prop:
        assert p in alltests
      for t in alltests:
        quality = t in prop
        method = getattr(S,t[0])
        result = method(*t[1:])
        self.assertEqual(quality,result,"Call %s expected to return %s" % (str(t),str(quality)))
        
    for S in [ca.sparsify(ca.DM([[0,0,0,0,0],
                           [0,0,0,0,0],
                           [0,0,0,0,0],
                           [0,0,0,0,0]])),
              ca.sparsify(ca.DM([[0,0,0,0,0],
                           [0,1,0,0,0],
                           [0,0,0,0,0],
                           [0,0,0,0,0]])),
              ca.sparsify(ca.DM([[0,0,0,0,0],
                           [0,1,0,0,0],
                           [0,0,0,1,0],
                           [0,0,0,0,0]]))]:
      check_properties(S.sparsity(), [('is_orthonormal_rows',True),('is_orthonormal_columns',True),('is_selection',True),('is_orthonormal',True)]) 

    for S in [ca.sparsify(ca.DM([[0,0,0,0,0],
                           [0,1,1,0,0],
                           [0,0,0,0,0],
                           [0,0,0,0,0]])),
              ca.sparsify(ca.DM([[0,1,0,0],
                           [1,0,0,0],
                           [0,1,1,0],
                           [0,0,0,0],
                           [0,0,0,1]])),
              ca.sparsify(ca.DM([[0,0,0,0,0],
                           [0,1,0,0,0],
                           [0,1,0,0,0],
                           [0,0,0,0,0]]))]:
      check_properties(S.sparsity(), []) 
    
    S = ca.sparsify(ca.DM([[0,1,0,0,0],
                     [1,0,0,0,0],
                     [0,0,1,0,0],
                     [0,0,0,1,0]]))
    check_properties(S.sparsity(), [('is_orthonormal_rows',True),('is_orthonormal_columns',True),('is_selection',True),('is_orthonormal_rows',False),('is_selection',False),('is_orthonormal',True)])
    
    S = ca.sparsify(ca.DM([[0,1,0,0],
                     [1,0,0,0],
                     [0,0,1,0],
                     [0,0,0,1]]))
    check_properties(S.sparsity(), [('is_orthonormal_rows',True),('is_orthonormal_columns',True),('is_selection',True),('is_orthonormal_rows',False),('is_orthonormal_columns',False),('is_selection',False),('is_permutation',),('is_orthonormal',True),('is_orthonormal',False)])

    S = ca.sparsify(ca.DM([[0,1,0,0],
                     [1,0,0,0],
                     [0,0,1,0],
                     [0,0,0,0],
                     [0,0,0,1]]))
    check_properties(S.sparsity(), [('is_orthonormal_rows',True),('is_orthonormal_columns',True),('is_selection',True),('is_orthonormal_columns',False),('is_orthonormal',True)])
    
  def test_permutation_solve(self):
    n = 10
    numpy.random.seed(1)
    ca.DM.rng(1)
    p = np.random.permutation(n)
    P = ca.Sparsity.permutation(p)
    fs = []
    for X in [ca.SX,ca.MX]:
      x = X.sym("x",P)
      b = X.sym("b",n)
      assert x.sparsity().is_orthonormal()
      nz = ca.sparsity_cast(x, ca.Sparsity.dense(n))
      f = ca.Function("f",[x,b],[ca.solve(x,b)])
      f.generate('f.c')
      fs.append(f)    
    x0 = ca.DM.rand(x.sparsity())
    b0 = ca.DM.rand(b.sparsity())
    res0 = fs[0](x0,b0)
    res1 = fs[1](x0,b0)
    self.checkarray(res0,res1)

  def test_permutation_inv(self):
    n = 10
    numpy.random.seed(1)
    ca.DM.rng(1)
    p = np.random.permutation(n)
    P = ca.Sparsity.permutation(p)
    fs = []
    for X in [ca.SX,ca.MX]:
      x = X.sym("x",P)
      f = ca.Function("f",[x],[ca.solve(x,X.eye(n))])
      f.generate('f.c')
      fs.append(f)    
    x0 = ca.DM(P,ca.DM.rand(n))
    res0 = fs[0](x0)
    res1 = fs[1](x0)
    self.checkarray(res0,res1)

    fs = []
    for X in [ca.SX,ca.MX]:
      x = X.sym("x",P)
      f = ca.Function("f",[x],[ca.inv(x)])
      f.disp(True)
      fs.append(f)    
    x0 = ca.DM(P,ca.DM.rand(n))
    res0 = fs[0](x0)
    res1 = fs[1](x0)
    self.checkarray(res0,res1)


  def test_diagonal_solve(self):
    # Diagonal and scalar systems need no solve node
    b_ = ca.DM([[1,2],[3,-1],[2,4]])
    for sp in [ca.Sparsity.dense(1,1), ca.Sparsity.diag(3)]:
      fs = []
      for X in [ca.SX,ca.MX]:
        x = X.sym("x",sp)
        b = X.sym("b",sp.size1(),2)
        fs.append(ca.Function("f",[x,b],[ca.solve(x,b),ca.densify(ca.inv(x))]))
      f = fs[1]
      self.assertFalse(any(f.instruction_id(k)==ca.OP_SOLVE for k in range(f.n_instructions())))
      self.checkfunction(fs[1],fs[0],inputs=[ca.DM(sp,[2,-3,4][:sp.nnz()]),b_[:sp.size1(),:]])
    
  def test_mac_identity_sparsity(self):
    # SX reference: a symbolic t*I never takes the identity or scalar shortcut
    x = ca.SX.sym("x", 2, 2)
    t = ca.SX.sym("t")
    z = ca.SX.sym("z", ca.Sparsity.lower(2))
    a = t * ca.SX.eye(2)
    ref = ca.Function("ref", [x, t, z], [ca.mac(a, x, z), ca.mac(x, a, z)])
    x0 = ca.DM([[1, 3], [2, 4]])
    z0 = ca.DM(ca.Sparsity.lower(2), [5, 6, 7])
    for X in [ca.DM, ca.SX]:
      x, z = X(x0), X(z0)
      for y, r in zip([ca.mac(X.eye(2), 3*x, z), ca.mac(3*x, X.eye(2), z), ca.mac(X(3), x, z), ca.mac(x, X(3), z)],
                      ref(x0, 3, z0)*2):
        self.assertEqual(y.sparsity(), r.sparsity())
        self.checkarray(ca.DM(y), r)

  def test_mac_simplify(self):
    n = 10
    numpy.random.seed(1)
    ca.DM.rng(1)
    p = np.random.permutation(n)
    P = ca.Sparsity.permutation(p)
    fs = []
    for X in [ca.SX,ca.MX]:
      b = X.sym("b",n)
      x = X.sym("x",P)
      f = ca.Function("f",[x,b],[x @ b])
      f.generate('f.c')
      fs.append(f)  
    x0 = ca.DM(P,ca.DM.rand(n))
    b0 = ca.DM.rand(b.sparsity())
    res0 = fs[0](x0,b0)
    res1 = fs[1](x0,b0)
    self.checkarray(res0,res1)
    

  def test_logsumexp_empty(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      self.checkarray(ca.evalf(ca.logsumexp(T(0, 1))), ca.DM(-inf))
      self.checkarray(ca.evalf(ca.logsumexp(T(0, 1), T(0.1))), ca.DM(-inf))

  def test_linspace_nsteps(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      with self.assertInException("must be nonnegative"):
        ca.linspace(T(0), T(1), -1)
      self.assertEqual(ca.linspace(T(0), T(1), 0).shape, (np.linspace(0, 1, 0).size, 1))
      self.assertEqual(ca.linspace(T.ones(1, 2), 2*T.ones(1, 2), 0).shape, (0, 2))

  def test_linspace_dims(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      for a, b in [(T(ca.DM([1, 2])), T(ca.DM([1, 2, 3]))), (T(ca.DM([1, 2])), T(ca.DM([[1, 2]]))),
                   (T.ones(2, 2), T(0, 0))]:
        for n in [1, 2, 3]:
          with self.assertInException("must have the same shape"):
            ca.linspace(a, b, n)
    # A scalar endpoint takes the shape of the other
    for a, b in [(3, [1, 2]), ([1, 2], 3), (1, ca.DM(0, 0))]:
      for n in [1, 2, 3]:
        A, B = ca.DM(a), ca.DM(b)
        ref = ca.linspace(ca.repmat(A, B.size1(), B.size2()) if A.is_scalar() else A,
                          ca.repmat(B, A.size1(), A.size2()) if B.is_scalar() else B, n)
        for T in [ca.SX, ca.MX]:
          x = T.sym("x", A.sparsity()); y = T.sym("y", B.sparsity())
          f = ca.Function("f", [x, y], [ca.linspace(x, y, n)])
          self.checkarray(f(A, B), ref)
        self.checkarray(ca.linspace(A, B, n), ref)

  def test_qr_shapes(self):
    for T in [ca.DM, ca.SX]:
      for n, m in [(2, 0), (3, 1), (3, 2), (0, 0)]:
        A = T.ones(n, m)
        Q, R = ca.qr(A)
        self.assertEqual(Q.shape, (n, m))
        self.assertEqual(R.shape, (m, m))

  def test_inv_singular(self):
    for A in [ca.DM.ones(3, 3), ca.DM([[2, 1, 1], [1, 1, 1], [1, 1, 1]]), ca.DM([[1, 2], [2, 4]])]:
      n = A.size1()
      for X in [ca.inv(A), ca.inv_minor(A), ca.solve(A, ca.DM.ones(n, 1))]:
        self.assertTrue(X.is_dense())
        self.assertFalse(np.isfinite(X.nonzeros()).any())
    self.checkarray(ca.inv(ca.DM([[2, 1], [1, 1]])), ca.DM([[1, -1], [-1, 2]]))

  def test_cumsum_tall(self):
    # Down the columns in linear time
    import time
    x = ca.DM(ca.Sparsity.lower(3), [1, 2, 3, 4, 5, 6])
    xs = ca.SX.sym("x", x.sparsity())
    ref = ca.Function("ref", [xs], [ca.cumsum(xs, 0), ca.cumsum(xs, 1)])
    self.checkarray(ca.cumsum(x, 0), ref(x)[0])
    self.checkarray(ca.cumsum(x, 1), ref(x)[1])
    t0 = time.time()
    r = ca.cumsum(ca.DM.ones(64000, 3), 0)
    # Headroom for instrumented (coverage) builds; quadratic takes far longer
    self.assertLess(time.time() - t0, 5.0)
    self.checkarray(r[-1, :], ca.DM([[64000, 64000, 64000]]))

  def test_densify_value(self):
    self.checkarray(ca.densify(ca.DM(ca.Sparsity.diag(2), 1), 5), ca.DM([[1, 5], [5, 1]]))

  def test_polyval_sparse(self):
    self.checkarray(ca.polyval(ca.DM([1, 2]), ca.DM(ca.Sparsity.diag(2), 1)),
      ca.DM([[3, 2], [2, 3]]))
    x = ca.MX.sym("x")
    f = ca.Function("f", [x], [ca.polyval(ca.MX(ca.DM([[1, 2]])), x)])
    self.checkarray(f(3), ca.DM(5))

  def test_polyval_empty(self):
    x = ca.DM([[1, 2], [3, 4]])
    for T in [ca.DM, ca.SX, ca.MX]:
      self.checkarray(ca.evalf(ca.polyval(T(0, 1), T(x))), np.polyval([], np.array(x)))

  def test_det_empty(self):
    ref = ca.DM(np.linalg.det(np.zeros((0, 0))))
    self.checkarray(ca.det(ca.DM(0, 0)), ref)
    self.checkarray(ca.DM(ca.det(ca.SX(0, 0))), ref)

  def test_det_empty_column(self):
    self.checkarray(ca.det(ca.DM(ca.Sparsity.triplet(2, 2, [0, 1], [0, 0]), [1, 2])), ca.DM(0))

  def test_negative_size_checks(self):
    with self.assertInException("must be a multiple of n"):
      ca.repsum(ca.DM([1, 2, 3]), 2)
    with self.assertInException("Dimensions must be non-negative"):
      ca.MX.sym("x", -1, 1)

  def test_inplace(self):
    n = 10
    x = ca.MX.sym("x",n)
    y = ca.MX(ca.Sparsity.diag(n),x)
    f = ca.Function('f',[x],[y])
    self.assertTrue(f.sz_w()==n)


  def test_split_n_zero(self):
    x = ca.DM.ones(2, 4)
    with self.assertInException("must be a multiple of n"):
      ca.horzsplit_n(x, 0)
    with self.assertInException("must be a multiple of n"):
      ca.vertsplit_n(x.T, 0)

  def test_diagsplit_offset_lengths(self):
    with self.assertInException("offset1 and offset2 must have the same length"):
      ca.diagsplit(ca.DM.ones(4, 4), 1, 2)

  def test_vertcat_columns(self):
    with self.assertInException("Mismatching number of columns"):
      ca.vertcat(ca.DM.ones(1, 2), ca.DM.ones(1, 3))
    with self.assertInException("Mismatching number of columns"):
      ca.blockcat([[ca.DM(1), ca.DM(2)], [ca.DM(3)]])
    self.assertEqual(ca.blockcat([[ca.DM(1), ca.DM(2)], [ca.DM.ones(1, 2)]]).shape, (2, 2))

  def test_concat_empty_dims(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      with self.assertInException("ismatch"):
        ca.vertcat(T(0, 3), T(2, 0))
      with self.assertInException("ismatch"):
        ca.vertcat(T(0, 1), T(3, 0))
      with self.assertInException("ismatch"):
        ca.horzcat(T(1, 0), T(0, 1))
      # 0-by-0 is compatible with any shape
      self.assertEqual(ca.vertcat(T(0, 0), T.ones(2, 3), T(0, 0)).shape, (2, 3))
      self.assertEqual(ca.horzcat(T(0, 0), T.ones(2, 3), T(0, 0)).shape, (2, 3))
      self.assertEqual(ca.vertcat(T(0, 3), T.ones(2, 3)).shape, (2, 3))
      self.assertEqual(ca.horzcat(T(2, 0), T.ones(2, 3)).shape, (2, 3))

  def test_empty_horizontal_multiple(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      for x, y in [((3, 0), (3, 1)), ((0, 0), (0, 1)), ((0, 3), (0, 1)), ((2, 0), (2, 2))]:
        self.assertEqual((T(*x) + T.ones(*y)).shape, x)
        self.assertEqual(ca.times(T.ones(*y), T(*x)).shape, x)

  def test_repsum_empty(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      for s, n, m in [((0, 0), 1, 1), ((2, 0), 2, 1), ((0, 6), 1, 3), ((4, 0), 2, 1)]:
        self.assertEqual(ca.repsum(T(*s), n, m).shape, (s[0]//n, s[1]//m))

  def test_mmax_empty(self):
    for s in [(0, 0), (0, 3), (2, 0)]:
      for x in [ca.DM(*s), ca.SX.sym("x", *s), ca.MX.sym("x", *s)]:
        for f in [ca.mmax, ca.mmin]:
          with self.assertInException("argument must be nonempty"):
            f(x)

  def test_user_errors_vector_args(self):
    for T in [ca.DM, ca.SX, ca.MX]:
      A = T.ones(2, 2)
      with self.assertInException("bilin: x must be a vector, got 2x2"):
        ca.bilin(A, T.ones(2, 2), T.ones(2, 1))
      with self.assertInException("bilin: y must be a vector, got 0x0"):
        ca.bilin(A, T.ones(2, 1), T(0, 0))
      with self.assertInException("rank1: x must be a vector, got 2x2"):
        ca.rank1(A, T(1), T.ones(2, 2), T.ones(2, 1))
      with self.assertInException("rank1: alpha must be a scalar, got 2x1"):
        ca.rank1(A, T.ones(2, 1), T.ones(2, 1), T.ones(2, 1))

  def test_split_user_errors(self):
    x = ca.DM.ones(2, 4)
    for offset in [[1, 4], [0, 3, 2, 4]]:
      with self.assertInException("must start at 0, be nondecreasing and end at 4"):
        ca.horzsplit(x, offset)
    for incr in [0, -1]:
      with self.assertInException("must be positive"):
        ca.horzsplit(x, incr)
    with self.assertInException("must be positive"):
      ca.blocksplit(ca.DM.ones(4, 4), 0, 2)
    with self.assertInException("must start at 0, be nondecreasing and end at 4"):
      ca.diagsplit(ca.DM.ones(4, 4), [0, 1, 3], [0, 2, 4])
    with self.assertInException("Reshape mismatch"):
      ca.reshape(ca.DM.eye(2), ca.Sparsity.dense(4, 2))
    with self.assertInException("sparsity_cast"):
      ca.sparsity_cast(ca.DM.eye(2), ca.Sparsity.dense(3, 1))

  def test_repmat_negative(self):
    with self.assertInException("must be non-negative"):
      ca.repmat(ca.DM([1, 2]), -1)

  def test_blockcat_empty_diagsplit_offblock(self):
    self.assertEqual(ca.blockcat([]).shape, (0, 0))
    self.assertEqual(ca.blockcat([[]]).shape, (0, 0))
    self.assertEqual(ca.blockcat([[], [ca.DM(1)]]).shape, (1, 1))
    for X in [ca.DM([[1, 2], [3, 4]]), ca.SX.sym("x", 2, 2), ca.Sparsity.dense(2, 2)]:
      with self.assertInException("outside the diagonal blocks"):
        ca.diagsplit(X, 1)
    with self.assertInException("outside the diagonal blocks is unsupported"):
      ca.diagsplit(ca.MX.sym("x", 2, 2), 1)

  def test_triplet_empty(self):
    self.assertEqual(ca.DM.triplet([], [], ca.DM(0, 1)).shape, (0, 0))

  def test_triplet_default_size(self):
    A = ca.DM.triplet([0, 1], [1, 0], ca.DM([5, 6]))
    self.assertEqual(A.shape, (2, 2))
    self.checkarray(A, ca.DM([[0, 5], [6, 0]]))

  def test_eye_negative(self):
    for X in [ca.DM, ca.SX, ca.MX]:
      with self.assertRaisesRegex(Exception, "Dimensions must be non-negative"):
        X.eye(-1)

  def test_set_nz_structural_zero(self):
    # A structural-zero scalar writes 0 to every selected nonzero, as it does for a single index
    for X in [ca.DM, ca.SX]:
      a = X([1, 2, 3])
      a.nz[[0, 2]] = X(1, 1)
      b = X([1, 2, 3])
      for k in [0, 2]:
        b.nz[k] = X(1, 1)
      self.assertEqual(a.sparsity(), b.sparsity())
      self.checkarray(ca.evalf(a), ca.evalf(b))
      with self.assertInException("in_range"):
        a.nz[[0, 5]] = X(1, 1)

  def test_index_near_max(self):
    m = 2**63 - 1
    for X in [ca.DM, ca.SX, ca.MX]:
      a = X([1, 2, 3])
      for k in [m, m - 1, [m], [m - 1]]:
        with self.assertRaises(RuntimeError):
          a.nz[k]
        with self.assertRaises(RuntimeError):
          a[k]
        with self.assertRaises(RuntimeError):
          a.nz[k] = 7

  def test_resize_keeps_nonzeros(self):
    A = ca.sparsify(ca.DM([[1, 0, 2], [3, 4, 0], [0, 5, 6]]))
    x = ca.SX.sym("x", A.sparsity())
    for nrow, ncol in [(2, 2), (1, 3), (3, 1), (2, 4), (4, 2), (0, 0)]:
      ref = ca.DM(nrow, ncol)
      r, c = min(nrow, 3), min(ncol, 3)
      ref[:r, :c] = A[:r, :c]
      B = ca.DM(A)
      B.resize(nrow, ncol)
      self.assertEqual(B.nnz(), len(B.nonzeros()))
      self.checkarray(B, ref)
      y = ca.SX(x)
      y.resize(nrow, ncol)
      self.assertEqual(y.nnz(), len(y.nonzeros()))
      self.checkarray(ca.Function("f", [x], [y])(A), ref)

  def test_qr_solve_dimensions(self):
    A = ca.DM([[4, 1, 0], [1, 3, 1], [0, 1, 2]])
    V, R, beta, prinv, pc = ca.qr_sparse(A)
    for tr in [False, True]:
      for b in [ca.DM([1, 2]), ca.DM([1, 2, 3, 4])]:
        with self.assertInException("'b' has wrong number of rows"):
          ca.qr_solve(b, V, R, beta, prinv, pc, tr)
    b = ca.DM([1, 2, 3])
    with self.assertInException("'pc' has wrong dimension"):
      ca.qr_solve(b, V, R, beta, prinv, pc[:2])
    with self.assertInException("'beta' has wrong dimension"):
      ca.qr_solve(b, V, R, ca.DM(ca.Sparsity(1, 3), []), prinv, pc)
    with self.assertInException("must be permutations"):
      ca.qr_solve(b, V, R, beta, prinv, [0, 1, 9])
    with self.assertInException("must be permutations"):
      ca.qr_solve(b, V, R, beta, [0, 1, 9], pc)

  def test_ldl_solve_inputs(self):
    A = ca.DM([[4, 1, 0], [1, 3, 1], [0, 1, 2]])
    D, LT, p = ca.ldl(A)
    b = ca.DM([1, 2, 3])
    with self.assertInException("'D' has wrong dimension"):
      ca.ldl_solve(b, ca.DM(ca.Sparsity(3, 1), []), LT, p)
    for q in [[0, 1, 7], [0, 0, 1]]:
      with self.assertInException("'p' must be a permutation"):
        ca.ldl_solve(b, D, LT, q)

  def test_unary_binary_op_check(self):
    for X in [ca.DM, ca.SX, ca.MX]:
      x = X(2) if X is ca.DM else X.sym("x")
      for op in [ca.OP_ADD, 256 + ca.OP_SIN, -1]:
        with self.assertInException("Not a unary operation"):
          X.unary(op, x)
      for op in [ca.OP_SIN, 256 + ca.OP_ADD, 300]:
        with self.assertInException("Not a binary operation"):
          X.binary(op, x, x)

  def test_horzsplit_n(self):
    self.assertTrue(len(ca.horzsplit_n(ca.DM.rand(1,6),2))==2)
    self.assertTrue(len(ca.vertsplit_n(ca.DM.rand(6),2))==2)
    self.assertTrue(len(ca.horzsplit_n(ca.DM(0,0),2))==2)
    self.assertTrue(len(ca.vertsplit_n(ca.DM(0,0),2))==2)
    with self.assertRaises(Exception):
       ca.horzsplit_n(ca.DM.rand(1,5),2)
    with self.assertRaises(Exception):
       ca.vertsplit_n(ca.DM.rand(5),2)

  def test_dm_symbolic_api_errors(self):
    self.message("symbolic-only API raises for DM")
    x = ca.DM([[1, 2], [3, 4]])
    s = ca.DM(3)
    for name, f in [
        ("is_leaf", lambda: s.is_leaf()), ("is_commutative", lambda: s.is_commutative()),
        ("op", lambda: s.op()), ("is_op", lambda: s.is_op(0)),
        ("has_duplicates", lambda: s.has_duplicates()), ("reset_input", lambda: s.reset_input()),
        ("element_hash", lambda: s.element_hash()), ("get_output", lambda: s.get_output(0)),
        ("which_function", lambda: s.which_function()), ("which_output", lambda: s.which_output()),
        ("name", lambda: s.name()), ("dep", lambda: s.dep(0)), ("n_dep", lambda: s.n_dep()),
        ("set_max_depth", lambda: ca.DM.set_max_depth(2)), ("get_max_depth", lambda: ca.DM.get_max_depth()),
        ("jacobian", lambda: ca.jacobian(x, x)), ("hessian", lambda: ca.hessian(s, s)),
        ("substitute", lambda: ca.substitute(x, x, x)), ("substitute", lambda: ca.substitute([x], [x], [x])),
        ("depends_on", lambda: ca.depends_on(x, x)), ("symvar", lambda: ca.symvar(x)),
        ("taylor", lambda: ca.taylor(x, x)), ("mtaylor", lambda: ca.mtaylor(x, x, x)),
        ("mtaylor", lambda: ca.mtaylor(x, x, x, 1, [1])),
        ("n_nodes", lambda: ca.n_nodes(x)), ("print_operator", lambda: ca.print_operator(x, ["a"])),
        ("poly_coeff", lambda: ca.poly_coeff(x, x)), ("poly_roots", lambda: ca.poly_roots(ca.DM([1, 2, 1]))),
        ("eig_symbolic", lambda: ca.eig_symbolic(x)), ("which_depends", lambda: ca.which_depends(x, x)),
        ("jacobian_sparsity", lambda: ca.jacobian_sparsity(x, x)), ("sym", lambda: ca.DM.sym("x")),
        ("gauss_quadrature", lambda: ca.gauss_quadrature(x, x, 0, 1)),
        ("extract_parametric", lambda: ca.extract_parametric(x, x)),
        ("separate_linear", lambda: ca.separate_linear(x, x, x)),
        ("forward", lambda: ca.forward([x], [x], [[x]])), ("reverse", lambda: ca.reverse([x], [x], [[x]])),
        ("extract", lambda: ca.extract([x])), ("shared", lambda: ca.shared([x])),
        ("which_jump", lambda: ca.which_jump(x, x)), ("pw_const", lambda: ca.pw_const(s, x, x)),
        ("pw_lin", lambda: ca.pw_lin(s, x, x)), ("expand", lambda: ca.expand(x)),
        ("get_input", lambda: ca.DM.get_input(ca.Function("f", [], []))),
        ("transform", lambda: ca.transform(x)), ("transform", lambda: ca.transform(x, [["simplify"]])),
        ("transform", lambda: ca.transform([x])), ("transform", lambda: ca.transform([x], [["simplify"]])),
        ("substitute_inplace", lambda: ca.substitute_inplace([x], [x], [x])),
        ("contains_all", lambda: ca.contains_all([x], [x])), ("contains_any", lambda: ca.contains_any([x], [x]))]:
      with self.assertRaisesRegex(Exception, "'%s' not defined for DM" % name):
        f()
    self.assertTrue(s.is_smooth())
    self.assertFalse(s.is_symbolic())
    self.assertFalse(s.is_valid_input())
    for f in [s.is_call, s.is_output, s.has_output]:
      self.assertFalse(f())
    for f in [x.is_call, x.is_output, x.has_output]:
      with self.assertRaisesRegex(Exception, "only defined for scalar expressions"):
        f()
    self.checkarray(x, ca.simplify(x))

  def test_dm_misc_api(self):
    self.message("assorted DM methods against numpy")
    x = ca.DM([[1, 2], [3, 4]])
    X = numpy.array(x)
    self.checkarray(numpy.linalg.solve(X, X.T), ca.mldivide(x, x.T))
    self.checkarray(X.T @ numpy.linalg.inv(X), ca.mrdivide(x.T, x))
    self.checkarray(X / 2, ca.mrdivide(x, 2))
    self.checkarray(X / 2, ca.mldivide(2, x))
    self.checkarray(X + 2 * numpy.outer([1, 1], [1, 0]), ca.rank1(x, 2, ca.DM([1, 1]), ca.DM([1, 0])))
    self.checkarray(numpy.full((2, 3), numpy.inf), ca.DM.inf((2, 3)))
    self.assertTrue(numpy.all(numpy.isnan(numpy.array(ca.DM.nan((2, 3))))))
    self.assertEqual(ca.DM.rand((2, 3)).shape, (2, 3))
    r = ca.DM.rand(ca.Sparsity.lower(3))
    self.assertTrue(r.sparsity() == ca.Sparsity.lower(3))
    self.checkarray(ca.DM([[0, 1], [2, 0]]), ca.DM.triplet([0, 1], [1, 0], ca.DM([1, 2]), (2, 2)))
    y = ca.DM(x)
    y.resize(3, 3)
    self.checkarray(ca.DM([[1, 2, 0], [3, 4, 0], [0, 0, 0]]), y)
    y = ca.DM(x)
    y.enlarge(3, 3, [0, 2], [0, 2])
    self.checkarray(ca.DM([[1, 0, 2], [0, 0, 0], [3, 0, 4]]), y)
    y = ca.DM(x)
    y.reserve(10)
    y.reserve(10, 3)
    y.clear()
    self.assertEqual(y.shape, (0, 0))
    self.assertEqual(x.print_split(), (["1", "3", "2", "4"], []))
    with capture_stdout() as out:
      ca.DM(3).print_scalar()
      x[:, 0].print_vector()
      x.print_sparse()
    self.assertEqual(out[0], "3[1, 3]sparse: 2-by-2, 4 nnz\n (0, 0) -> 1\n (1, 0) -> 3\n (0, 1) -> 2\n (1, 1) -> 4")
    with self.assertRaisesRegex(Exception, "Not a scalar"):
      x.print_scalar()
    self.checkarray(2 * X, ca.conditional(ca.DM(1), [x, 2 * x], 3 * x))
    self.checkarray(3 * X, ca.conditional(ca.DM(5), [x, 2 * x], 3 * x))
    with self.assertRaisesRegex(Exception, "scalar"):
      ca.conditional(x, [x], x)
    with self.assertRaisesRegex(Exception, "Short-circuiting .conditional. not supported"):
      ca.conditional(ca.DM(1), [x], x, True)

  def test_dm_sparse_ops(self):
    self.message("DM/SX reductions and structural ops on sparse arguments against numpy")
    D = ca.DM(ca.Sparsity.diag(2), 2)
    B = ca.DM([[1, 2], [3, 4]])
    Bn = numpy.array(B)
    x = ca.SX.sym("x", 2)
    for M, a, b in [(ca.DM([1, 1]), 1, 1), (ca.DM([0, 1]), 0, 1), (ca.DM([0, 0]), 0, 0), (ca.DM(ca.Sparsity.diag(2)), 0, 0)]:
      self.checkarray(ca.DM(a), ca.logic_all(M))
      self.checkarray(ca.DM(b), ca.logic_any(M))
    f = ca.Function("f", [x], [ca.logic_all(x), ca.logic_any(x)])
    for v, a, b in [([1, 1], 1, 1), ([0, 1], 0, 1), ([0, 0], 0, 0)]:
      self.checkarray(ca.DM([a, b]), ca.vertcat(*f(v)))
    self.checkarray(numpy.sum(numpy.array(D) * Bn), ca.dot(D, B))
    self.checkarray(numpy.sum(numpy.array(D) * Bn), ca.evalf(ca.dot(ca.SX(D), ca.SX(B))))
    self.checkarray(numpy.max(numpy.abs(Bn)), ca.norm_inf(B))
    self.checkarray(5, ca.norm_2(ca.DM([3, 4])))
    with self.assertRaisesRegex(Exception, "2-norms currently only supported for vectors"):
      ca.norm_2(B)
    for A in [ca.DM([[1, 2, 3], [4, 5, 7]]), ca.DM([[1, 2], [3, 4], [5, 7]])]:
      self.checkarray(numpy.linalg.pinv(numpy.array(A)), ca.pinv(A))
      self.checkarray(numpy.linalg.pinv(numpy.array(A)), ca.evalf(ca.pinv(ca.SX(A))))
    self.assertTrue(ca.is_equal(ca.SX(ca.Sparsity.diag(2), 1), ca.SX(ca.DM.eye(2)), 1))
    self.assertTrue(ca.is_equal(ca.DM(ca.Sparsity.diag(2), 1), ca.DM.eye(2)))
    P = ca.project(B, ca.Sparsity.diag(2), True)
    self.assertTrue(P.sparsity() == ca.Sparsity.diag(2))
    self.checkarray(numpy.diag(numpy.diag(Bn)), P)
    self.checkarray(Bn.reshape(4, 1, order="F"), ca.reshape(B, ca.Sparsity.dense(4, 1)))
    self.checkarray(numpy.cumsum(Bn, 0), ca.cumsum(B, 0))
    self.checkarray(numpy.cumsum(Bn, 1), ca.cumsum(B, 1))
    U = ca.unite(ca.DM(ca.Sparsity.diag(2), 1), ca.DM(ca.Sparsity.triplet(2, 2, [1], [0]), 5))
    self.checkarray(numpy.array([[1, 0], [5, 1]]), U)
    self.assertEqual(U.nnz(), 3)
    for p in [[1, 2, 0], [1, 2, 1]]:
      R = ca.polyval(ca.DM(p), D)
      self.checkarray(numpy.polyval(p, numpy.array(D)), R)
      self.assertEqual(R.nnz(), 2 if p[-1] == 0 else 4)
    self.assertEqual(ca.diagcat().shape, (0, 0))
    self.checkarray(numpy.array([[0, 0], [0, 0], [1, 2]]), ca.diagcat(ca.DM(2, 0), ca.DM([1, 2]).T))
    self.checkarray(B, ca.simplify(B))

  @requires_linsol("lapackqr")
  def test_dm_linsol_variants(self):
    self.message("DM inv/pinv/det with an explicit linear solver")
    A = ca.DM([[2, 1], [1, 3]])
    An = numpy.array(A)
    B = ca.DM([[1, 2, 3], [4, 5, 7]])
    Bn = numpy.array(B)
    for ls in ["qr", "ldl", "csparse", "lapackqr"]:
      self.checkarray(numpy.linalg.inv(An), ca.inv(A, ls, {}))
      if ls in ["qr", "csparse"]:
        self.checkarray(numpy.linalg.det(An), ca.det(A, ls, {}))
      self.checkarray(numpy.linalg.pinv(Bn), ca.pinv(B, ls, {}))
      self.checkarray(numpy.linalg.pinv(Bn.T), ca.pinv(B.T, ls, {}))
    for a, b in zip(ca.cse([A, B]), [A, B]):
      self.checkarray(b, a)

  def test_blas_registry(self):
    self.message("BLAS plugin registry queries")
    self.assertTrue(ca.has_blas("reference"))
    self.assertFalse(ca.has_blas("no_such_blas"))
    self.assertTrue(len(ca.doc_blas("reference")) > 0)
    self.assertEqual(ca.GlobalOptions.getDefaultBlas(), "reference")
    ca.load_blas("reference")


  def test_matrix_printing(self):
    self.message("printing of large, sparse and scientific matrices")
    D = ca.DM(numpy.arange(1600.0).reshape(40, 40))
    rows = str(D).strip().split("\n")
    self.assertEqual(len(rows), 7)
    self.assertEqual(rows[3].strip(), "...,")
    self.assertTrue(rows[0].startswith("[[0, 1, 2, ..., 37, 38, 39],"))
    self.assertTrue(rows[-1].endswith("1597, 1598, 1599]]"))
    S = ca.DM(ca.Sparsity.diag(1100), numpy.arange(1100.0))
    s = str(S)
    self.assertTrue("\n ...\n" in s)
    self.assertTrue("(1099, 1099) -> 1099" in s)
    self.assertEqual(s.count("->"), 6)
    with capture_stdout() as out:
      ca.DM(ca.Sparsity(2, 3)).print_sparse()
    self.assertEqual(out[0], "all zero sparse: 2-by-3")
    try:
      ca.DM.set_scientific(True)
      with capture_stdout() as out:
        ca.DM(ca.Sparsity.diag(2), [1.5, 2]).print_sparse()
      self.assertEqual(out[0], "sparse: 2-by-2, 2 nnz\n (0, 0) -> 1.500000e+00\n (1, 1) -> 2.000000e+00")
    finally:
      ca.DM.set_scientific(False)
    D = ca.DM([[1, 2], [3, 4]])
    self.checkarray(D, +D)
    with self.assertRaisesRegex(Exception, "Only allowed for scalars and vectors"):
      ca.DM(ca.Sparsity.dense(2, 2), ca.DM([[1, 2], [3, 4]]))
    self.checkarray(ca.DM([1, 0, 2]), ca.DM(ca.Sparsity.dense(3, 1), ca.sparsify(ca.DM([1, 0, 2]))))
    for X in [ca.DM, ca.SX]:
      a = X(numpy.array([[1.0, 2, 3, 4], [5, 6, 7, 8]]))
      b = X(numpy.array([[1.0], [2]]))
      self.checkarray(numpy.array(ca.evalf(a)) + numpy.array([[1.0], [2]]), ca.evalf(a + b))
      self.checkarray(numpy.array(ca.evalf(a)) * numpy.array([[1.0], [2]]), ca.evalf(b * a))
      self.assertEqual((X(0, 4) + X(0, 2)).shape, (0, 4))
      self.assertEqual((X(0, 2) + X(0, 4)).shape, (0, 4))

  def test_qr_ldl_solve(self):
    self.message("sparse QR and LDL factor/solve against numpy")
    A = numpy.array([[4.0, 1, 0, 0], [1, 3, 0.5, 0], [0, 0.5, 2, 1], [0, 0, 1, 5]])
    b = numpy.array([[1.0, 2], [3, 4], [5, 6], [7, 8]])
    for X in [ca.DM, ca.SX]:
      As = ca.sparsify(X(A))
      V, R, beta, prinv, pc = ca.qr_sparse(As)
      for tr in [False, True]:
        x = ca.evalf(ca.qr_solve(X(b), V, R, beta, prinv, pc, tr))
        self.checkarray(numpy.linalg.solve(A.T if tr else A, b), x)
      with self.assertRaisesRegex(Exception, "'beta' has wrong dimension"):
        ca.qr_solve(X(b), V, R, X(beta)[:2], prinv, pc)
      D, LT, p = ca.ldl(As)
      self.checkarray(numpy.linalg.solve(A, b), ca.evalf(ca.ldl_solve(X(b), D, LT, p)))
      with self.assertRaisesRegex(Exception, "'p' has wrong dimension"):
        ca.ldl_solve(X(b), D, LT, p[:2])

  def test_dm_export_code(self):
    self.message("matlab export of DM values")
    def export(x, opts):
      with capture_stdout() as out:
        x.export_code("matlab", opts)
      return out[0]
    def nz(s, name):
      line = s[s.index(name + "_nz = "):]
      line = line[:line.index(";")]
      if "ones(" in line:
        m = re.match(r".*ones\(1, (\d+)\)\*(\S+)", line)
        assert m is not None
        n, v = m.groups()
        return [float(v)] * int(n)
      return [float(e) for e in line.split("[")[1].split("]")[0].replace("...", " ").split()]
    self.assertEqual(export(ca.DM(0.5), {"name": "a", "indent_level": 1}),
                     "  a = 5.0000000000000000e-01;\n")
    A = ca.DM([[1, 2], [3, 4]])
    s = export(A, {})
    self.assertEqual(nz(s, "m"), [1, 3, 2, 4])
    self.assertTrue(s.endswith("m = reshape(m_nz, 2, 2);\n"))
    s = export(ca.DM.ones(3, 2) * 7, {"name": "c"})
    self.assertEqual(nz(s, "c"), [7.0] * 6)
    v = ca.DM(numpy.arange(25.0))
    self.assertEqual(nz(export(v, {"name": "v"}), "v"), list(numpy.arange(25.0)))
    S = ca.DM(ca.Sparsity.lower(2), [1, 0, 3])
    s = export(S, {"name": "S", "indent_level": 2, "spoof_zero": True})
    self.assertEqual(nz(s, "S"), [1, 1e-200, 3])
    for l in s.strip("\n").split("\n"):
      self.assertTrue(l.startswith("    "), l)
    self.assertTrue("S = sparse(S_i, S_j, S_nz, 2, 2);" in s)
    self.assertTrue("S_i = [1, 2, 2];" in s and "S_j = [1, 1, 2];" in s)
    for opts, msg in [({"foo": 1}, "Unknown option 'foo'"), ({"inline": True}, "Inline not supported")]:
      with self.assertRaisesRegex(Exception, msg):
        export(A, opts)
    with self.assertRaisesRegex(Exception, "Only matlab"):
      A.export_code("python")

  def test_linsol_api(self):
    self.message("Linsol factorization API with projected arguments")
    A = ca.DM([[4, 1, 0], [1, 3, 1], [0, 1, -2]])
    An = numpy.array(A)
    S = ca.Sparsity.dense(3, 3)
    sol = ca.Linsol("s", "ldl", S)
    self.assertEqual(sol.plugin_name(), "ldl")
    self.assertTrue(len(ca.Linsol.doc("ldl")) > 0)
    self.assertEqual(ca.doc_linsol("ldl"), ca.Linsol.doc("ldl"))
    As = ca.sparsify(A)
    sol.sfact(As)
    sol.nfact(As)
    ev = numpy.linalg.eigvalsh(An)
    self.assertEqual(sol.neig(As), int(numpy.sum(ev < 0)))
    self.assertEqual(sol.rank(As), numpy.linalg.matrix_rank(An))
    self.checkarray(numpy.linalg.solve(An, [1, 2, 3]), sol.solve(As, ca.DM([1, 2, 3])))
    with self.assertRaisesRegex(Exception, "Linear system saved to 'LinsolQr_t_debug.m'"):
      t = ca.Linsol("t", "qr", S, {"regularity_check": True})
      t.nfact(ca.DM.zeros(3, 3))
    with open("LinsolQr_t_debug.m") as f:
      self.assertTrue("A = sparse(A_i, A_j, A_v, A_m, A_n);" in f.read())
    os.remove("LinsolQr_t_debug.m")

       
  def test_cumsum_axis(self):
    for X in [ca.DM([1, 2, 3]), ca.SX.sym("x", 3), ca.MX.sym("x", 3)]:
      for axis in [2, 5, -2]:
        with self.assertRaisesRegex(Exception, "Axis argument invalid"):
          ca.cumsum(X, axis)

  def test_minor_range(self):
    for X in [ca.DM([[1, 2], [3, 4]]), ca.SX.sym("x", 2, 2)]:
      for i, j in [(-1, 0), (0, -1), (2, 0), (0, 2)]:
        with self.assertRaisesRegex(Exception, "index out of range"):
          ca.minor(X, i, j)
        with self.assertRaisesRegex(Exception, "index out of range"):
          ca.cofactor(X, i, j)
    with self.assertRaisesRegex(Exception, "index out of range"):
      ca.minor(ca.DM(3), 1, 0)

  def test_mpower_range(self):
    for X in [ca.DM.eye(2), ca.SX.sym("x", 2, 2), ca.MX.sym("x", 2, 2)]:
      for p in [-2.0**63, 2.0**63, float("nan")]:
        with self.assertRaises(Exception):
          ca.mpower(X, p)
    x = ca.SX.sym("x", 2, 2)
    f = ca.Function("f", [x], [ca.mpower(x, -3), ca.mpower(x, 5)])
    A = ca.DM([[2, 1], [0, 3]])
    self.checkarray(f(A)[0], ca.mpower(A, -3))
    self.checkarray(f(A)[1], ca.mpower(A, 5))

  def test_sparsity_vector_size(self):
    with self.assertRaisesRegex(Exception, "Size mismatch"):
      ca.DM(ca.Sparsity.dense(2, 2), ca.DM([1, 2, 3]))

if __name__ == '__main__':
    unittest.main()
