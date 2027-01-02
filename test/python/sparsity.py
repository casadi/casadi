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
import casadi as c
import numpy
import unittest
import os
from casadi.tools import capture_stdout
from types import *
from numpy import array
from helpers import casadiTestCase, jacobian_old, memory_heavy, systemswig
import numpy
import random

class Sparsitytests(casadiTestCase):
  def test_union(self):
    self.message("Sparsity union")
    nza = set([  (0,0),
             (0,1),
             (2,0),
             (3,1)])
    nzb = set([  (0,2),
             (0,0),
             (2,2)])

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    b = ca.Sparsity(4,5)
    for i in nzb:
      b.add_nz(i[0],i[1])

    c =a.unite(b)

    c = a + b
    self.assertEqual(c.nnz(),len(nza.union(nzb)))
    for k in range(c.nnz()):
      ind = (c.row(k),c.get_col()[k])
      self.assertTrue(ind in nza or ind in nzb)

  def test_intersection(self):
    self.message("Sparsity intersection")
    nza = set([  (0,0),
             (0,1),
             (2,0),
             (3,1),
             (2,3)])
    nzb = set([  (0,2),
             (0,0),
             (2,2),
             (2,3)])

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    b = ca.Sparsity(4,5)
    for i in nzb:
      b.add_nz(i[0],i[1])

    c=a.intersect(b)
    for k in range(c.nnz()):
      ind = (c.row(k),c.get_col()[k])
      self.assertTrue(ind in nza and ind in nzb)

    c = a * b
    self.assertEqual(c.nnz(),len(nza.intersection(nzb)))
    for k in range(c.nnz()):
      ind = (c.row(k),c.get_col()[k])
      self.assertTrue(ind in nza and ind in nzb)

  def test_get_nzDense(self):
    self.message("get_nzDense")
    nza = set([  (0,0),(0,1),(2,0),(3,1)])

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    A = ca.DM.ones(a)
    Ad = ca.DM(array(A))
    for i in a.find():
      self.assertEqual(Ad.nz[i],1)

  def test_find_nonzero(self):
    numpy.random.seed(0)
    d = self.randDM(20,10,0.6)
    sp = d.sparsity()

    sp2 = ca.Sparsity.nonzeros(20,10,sp.find())
    self.assertTrue(sp==sp2)

  def test_enlarge(self):
    self.message("enlarge")
    import numpy
    self.message(":dense")
    #sp = Sparsity(3,4,[1,2,1],[0,2,2,3])
    sp = ca.Sparsity.dense(3,4)

    col = [1,2,4]
    row = [0,3,4,6]
    sp.enlarge(7,8,col,row)

    z = numpy.zeros((7,8))
    for i in col:
      for j in row:
        z[i,j]=1

    self.checkarray(ca.DM.ones(sp),z,"enlarge")
    self.message(":sparse")
    sp = ca.Sparsity(4,3,[0,2,2,3],[1,2,1]).T
    n = ca.DM.ones(sp)
    z = numpy.zeros((7,8))
    for i in range(3):
      for j in range(4):
          z[col[i],row[j]]= n[i,j]
    sp.enlarge(7,8,[1,2,4],[0,3,4,6])

    self.checkarray(ca.DM.ones(sp),z,"enlarge")

  def tomatrix(self,s):
    d = ca.DM.ones(s)
    for k in range(d.nnz()):
      d.nz[k] = k+1
    return d

  def test_NZ(self):
    self.message("NZ constructor")
    nza = [  (0,0),
             (0,1),
             (2,0),
             (2,3),
             (2,4),
             (3,1)]

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    b = ca.Sparsity.triplet(4,5,[i[0] for i in nza],[i[1] for i in nza])
    self.checkarray(self.tomatrix(a),self.tomatrix(b),"rowcol")

  def test_rowcol(self):
    self.message("rowcol constructor")

    r = [0,1,3]
    c = [1,4]
    a = ca.Sparsity(4,5)
    for i in r:
      for j in c:
        a.add_nz(i,j)

    b = ca.Sparsity.rowcol(r,c,4,5)
    self.checkarray(self.tomatrix(a),self.tomatrix(b),"rowcol")

  def test_reshape(self):
    self.message("Reshape")
    nza = set([  (0,0),
             (0,1),
             (2,0),
             (2,3),
             (2,4),
             (3,1)])

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    A=self.tomatrix(a).full()
    B=self.tomatrix(ca.reshape(a,2,10)).full()
    B_=numpy.reshape(A.T,(10,2)).T

    self.checkarray(B,B_,"reshape")

  def test_vec(self):
    return # This test doesn't make much sense
    self.message("vec")
    nza = set([  (0,0),
             (0,1),
             (2,0),
             (2,3),
             (2,4),
             (3,1)])

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    A=self.tomatrix(a).full()
    B=self.tomatrix(ca.vec(a)).full()
    B_=numpy.reshape(A,(20,1))

    self.checkarray(B,B_,"reshape")


  def test_refcount(self):
      x = ca.DM(ca.Sparsity.lower(4),5)
      s = (x @ x).sparsity()
      self.assertEqual(s.numel(),16)

  def test_splower(self):
    sp = ca.Sparsity(4,3,[0,2,2,3],[1,2,1])
    print(array(sp))
    print(array(ca.tril(sp)))
    print(sp.get_lower())


  def test_diag(self):
    self.message("diag")
    A = ca.Sparsity(5,5)
    A.add_nz(1,1)
    A.add_nz(2,4)
    A.add_nz(3,3)

    sp, mapping = A.get_diag()
    B = ca.DM.ones(sp)

    self.checkarray(array([[0],[1],[0],[1],[0]]),B,"get_diag(matrix)")
    self.checkarray(array([0,1]),array(list(mapping)),"get_diag(vector)")

    #print B

    A = ca.Sparsity(5,1)
    A.add_nz(1,0)
    A.add_nz(2,0)
    A.add_nz(4,0)

    sp, mapping = A.get_diag()
    B = ca.DM.ones(sp)

    self.checkarray(array([[0,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,0,0],[0,0,0,0,1]]),B,"get_diag(vector)")

    self.checkarray(array([0,1,2]),array(list(mapping)),"get_diag(vector)")

    A = ca.Sparsity(1,5)
    A.add_nz(0,1)
    A.add_nz(0,2)
    A.add_nz(0,4)

    sp, mapping = A.get_diag()
    B = ca.DM.ones(sp)

    self.checkarray(array([[0,0,0,0,0],[0,1,0,0,0],[0,0,1,0,0],[0,0,0,0,0],[0,0,0,0,1]]),B,"get_diag(vector)")

    self.checkarray(array([0,1,2]),array(list(mapping)),"get_diag(vector)")

  def test_sparsityindex(self):
    self.message("sparsity indexing")
    nza = set([  (0,0),
             (0,1),
             (2,0),
             (2,3),
             (3,3),
             (2,4),
             (3,1),
             (4,1)])

    a = ca.Sparsity(5,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    b = ca.MX.sym("b",a)

    self.assertRaises(Exception,lambda: b[ca.Sparsity.diag(3)])

    d = ca.Sparsity.diag(5)
    c = b[d]

    self.assertTrue(c.sparsity()==d)

    f = ca.Function('f', [b],[c])
    fin = ca.DM(b.sparsity(),list(range(1,len(nza)+1)))
    f_out = f(fin)

    self.checkarray(ca.DM(f_out.nonzeros()),ca.DM([1,0,0,7,0]),"sparsity index")

  def test_get_ccs(self):
    self.message("CCS format")
    nza = set([  (0,0),
             (0,1),
             (2,0),
             (2,3),
             (3,3),
             (2,4),
             (3,1)])

    a = ca.Sparsity(4,5)
    for i in nza:
      a.add_nz(i[0],i[1])

    A1, B1= a.get_ccs()

    A2, B2 = (a.T).get_crs()

    print(A1, B1)
    print(A2, B2)

  def test_dm_diagcat_dense(self):
    self.message("Dulmage-Mendelsohn")
    random.seed(0)
    numpy.random.seed(0)
    for k in range(20):
      Ai = [self.randDM(d,d,1) for i,d in enumerate ([random.randint(1,10) for j in range(10)])]
      A = ca.diagcat(*Ai)

      #A.sparsity().spy()
      perm =  numpy.random.permutation(list(range(A.size1())))

      AP = A[perm,perm]
      #AP.sparsity().spy()

      ret, rowperm, colperm, rowblock, colblock, coarse_rowblock, coarse_colblock = AP.sparsity().btf()

      Ar = AP[rowperm,colperm]

      ST = Ar.sparsity()

      blocks = []
      acc = -1
      mc = 0
      for i in range(0,Ar.size1()):
        mc = max(ST.row()[ST.colind()[i+1]-1],mc)
        if mc==i:
          blocks.append(i-acc)
          acc = i

      truth = [i.size1() for i in Ai]
      tryme = blocks

      truth.sort()
      tryme.sort()

      self.checkarray(truth,tryme)

  def test_scc_diagcat_sparse(self):
    self.message("scc")
    random.seed(0)
    numpy.random.seed(0)
    for k in range(20):
      Ai = [self.randDM(d,d,0.6,symm=True) for i,d in enumerate ([random.randint(1,10) for j in range(10)])]
      A = ca.diagcat(*Ai)

      #A.sparsity().spy()
      perm =  numpy.random.permutation(list(range(A.size1())))

      AP = A[perm,perm]
      #AP.sparsity().spy()

      n,p,r = AP.sparsity().scc()

      Ar = AP[p,p]

      #print "permute"
      #Ar.sparsity().spy()

      ST = Ar.sparsity()

      blocks = []
      acc = -1
      mc = 0
      for i in range(0,Ar.size1()):
        mc = max(ST.row()[ST.colind()[i+1]-1],mc)
        if mc==i:
          blocks.append(i-acc)
          acc = i

      truth = [i.size1() for i in Ai]
      tryme = blocks

      self.assertTrue(n>=len(truth))
      self.assertTrue(n>=len(tryme))

  def test_dm(self):

    A = ca.DM(6,4)
    A[0,0] = 1
    A[1,2] = 1
    A[2,2] = 1
    A[5,3] = 1

    ret, rowperm, colperm, rowblock, colblock, coarse_rowblock, coarse_colblock = A.sparsity().btf()

    # Checked with CSparse
    self.checkarray(ca.DM([ret]),ca.DM([4]))
    self.checkarray(rowperm,ca.DM([2, 3, 4, 1, 0, 5]).T)
    self.checkarray(colperm,ca.DM([ 2,0,3,1]).T)
    self.checkarray(rowblock,ca.DM([ 0, 4,5,6,6]).T)
    self.checkarray(colblock,ca.DM([ 0, 1,2,3,4]).T)
    self.checkarray(coarse_rowblock,ca.DM([ 0, 3,4,6,6]).T)
    self.checkarray(coarse_colblock,ca.DM([ 0, 1,3,3,4]).T)


    A = ca.DM(6,4)
    A[0,0] = 1
    A[1,2] = 1
    A[2,2] = 1
    A[5,3] = 1
    A[4,1] = 1
    A[3,0] = 1

    A.sparsity().spy()

    ret, rowperm, colperm, rowblock, colblock, coarse_rowblock, coarse_colblock = A.sparsity().btf()

    # Checked with CSparse
    self.checkarray(ca.DM([ret]),ca.DM([3]))
    self.checkarray(rowperm,ca.DM([2,3,0,1,4,5]).T)
    self.checkarray(colperm,ca.DM([ 0, 2, 1, 3]).T)
    self.checkarray(rowblock,ca.DM([ 0, 4,5,6]).T)
    self.checkarray(colblock,ca.DM([ 0, 2,3,4]).T)
    self.checkarray(coarse_rowblock,ca.DM([ 0, 2, 4,6,6]).T)
    self.checkarray(coarse_colblock,ca.DM([ 0, 2,4,4,4]).T)

    A = ca.DM(6,4)
    A[0,0] = 1
    A[1,2] = 1
    A[2,2] = 1
    A[5,3] = 1
    A[4,1] = 1
    A[3,0] = 1
    A = A + ca.DM.eye(6)[:,:4]

    A.sparsity().spy()

    ret, rowperm, colperm, rowblock, colblock, coarse_rowblock, coarse_colblock = A.sparsity().btf()

    # Checked with CSparse
    self.checkarray(ca.DM([ret]),ca.DM([1]))
    self.checkarray(rowperm,ca.DM([4, 5, 0, 1, 2, 3]).T)
    self.checkarray(colperm,ca.DM([ 0, 1, 2, 3]).T)
    self.checkarray(rowblock,ca.DM([ 0, 6]).T)
    self.checkarray(colblock,ca.DM([ 0, 4]).T)
    self.checkarray(coarse_rowblock,ca.DM([ 0, 2, 6,6,6]).T)
    self.checkarray(coarse_colblock,ca.DM([ 0, 4,4,4,4]).T)


  def test_jacsparsityHierarchical(self):

    X = ca.SX.sym("X",100)
    P = ca.SX.sym("P",1000)

    optvar = ca.vertcat(*[X,P])

    p = ca.SX.sym("p")

    g = ca.Function('g', [optvar,p],[X*p], {'verbose':True})

    J = jacobian_old(g, 0, 0)

    self.assertTrue(ca.DM(J.sparsity_out(0))[:,:X.nnz()].sparsity()==ca.Sparsity.diag(100))

    X = ca.SX.sym("X",100)
    P = ca.SX.sym("P",1000)

    p = ca.SX.sym("p")

    g = ca.Function('g', [X,P,p],[ca.vertcat(*[X*p,P])], {'verbose':True})

    J = jacobian_old(g, 0, 0)

    self.assertTrue(ca.DM(J.sparsity_out(0))[:X.nnz(),:].sparsity()==ca.Sparsity.diag(100))

  @memory_heavy()
  def test_jacsparsityHierarchicalSymm(self):
    ca.GlobalOptions.setHierarchicalSparsity(False)
    sp = ca.Sparsity.banded(4129,1)

    x = ca.MX.sym("x",sp.size1())

    H = ca.bilin(ca.MX.ones(sp),x,x)
    sp2 = ca.hessian(H,x)[0].sparsity()
    self.assertTrue(sp==sp2)


  def test_rowcol(self):
    n = 3

    s = ca.Sparsity.rowcol([n-1,0],[0,n-1],n,n)
    self.checkarray(s.colind(),[0,2,2,4])
    self.checkarray(s.row(),[0,2,0,2])

  def test_inverse(self):
    numpy.random.seed(0)
    d = self.randDM(20,20,0.6,symm=True)
    sp = d.sparsity()

    for sp in [sp,ca.Sparsity.dense(4,4),ca.Sparsity(4,4),ca.Sparsity.lower(4),ca.Sparsity.lower(4).T]:

      d = ca.DM.ones(sp)

      dt = ca.sparsify(1-d)
      dt = ca.DM.ones(dt.sparsity())

      trial = ca.DM.ones(sp.pattern_inverse())

      d.print_dense()
      dt.print_dense()
      trial.print_dense()

      self.checkarray(trial,dt)

  def test_kron(self):
    a = ca.sparsify(ca.DM([[1,0,6],[2,7,0]]))
    b = ca.sparsify(ca.DM([[1,0,0],[2,3,7],[0,0,9],[1,12,13]]))

    c_ = c.kron(a.sparsity(),b.sparsity())

    self.assertEqual(c_.size1(),a.size1()*b.size1())
    self.assertEqual(c_.size2(),a.size2()*b.size2())
    self.assertEqual(c_.nnz(),a.nnz()*b.nnz())

    self.checkarray(ca.DM(c_,1),ca.DM(c.kron(a,b).sparsity(),1))

  def test_nz_method(self):
    n = 20
    m = 25
    import random
    random.seed(0)
    numpy.random.seed(0)
    d = self.randDM(n,m,0.5)
    D = ca.densify(ca.vec(d))
    dn = ca.DM(d.nonzeros())
    sp = d.sparsity()
    z = np.unique([random.randint(0,n*m-1) for i in range(200)])
    zres = sp.get_nz(z)
    A = dn[[e for e in zres if e>=0]]
    B = D[[e for e,k in zip(z,zres) if k>=0]]
    self.checkarray(A,B)
    self.assertFalse(np.any(D[[e for e,k in zip(z,zres) if k==-1]]))

  def test_serialize(self):
    for a in [ca.Sparsity(), ca.Sparsity.dense(4,5), ca.Sparsity.lower(5)]:
      b = ca.Sparsity.deserialize(a.serialize())
      if a.is_null():
        self.assertTrue(b.is_null())
      else:
        self.checkarray(ca.DM(a,1),ca.DM(b,1))

  def test_null_operand(self):
    # #4486: a null Sparsity where a matrix is expected used to abort the interpreter
    null = ca.Sparsity()
    for x in [ca.DM(1), ca.SX.sym("x"), ca.MX.sym("x")]:
      with self.assertRaises(TypeError):
        x * null
      with self.assertRaises(TypeError):
        null * x
    with self.assertRaises(TypeError if systemswig else NotImplementedError):
      ca.mtimes(ca.DM(1), null)
    with self.assertRaises(TypeError if systemswig else NotImplementedError):
      ca.vertcat(ca.DM(1), null)
    # A non-null pattern still converts to a matrix of ones
    self.checkarray(ca.DM(2) * ca.Sparsity.dense(2, 2), 2 * ca.DM.ones(2, 2))

  def test_is_subset(self):

      pairs = [ (ca.Sparsity.lower(3), ca.Sparsity.dense(3,3)),
                (ca.Sparsity.diag(3), ca.Sparsity.dense(3,3)),
                (ca.Sparsity.diag(3), ca.Sparsity.lower(3)),
                (ca.Sparsity(3,3), ca.Sparsity.lower(3)),
      ]

      for L,R in pairs:
        self.assertTrue(L.is_subset(R))
        self.assertFalse(R.is_subset(L))

  def test_is_compactible(self):
    self.message("is_compactible")
    # A sparsity is compactible iff its nonzero pattern is the Cartesian
    # product of a row subset and a column subset; the CCS buffer then
    # equals a column-major dense row.size() x col.size() matrix.

    # Cartesian (0,1), (2,1), (0,3), (2,3) -- compactible with row {0,2}, col {1,3}
    sp = ca.Sparsity(4, 5)
    sp.add_nz(0, 1); sp.add_nz(2, 1)
    sp.add_nz(0, 3); sp.add_nz(2, 3)
    is_compact, row_support, col_support = sp.is_compactible()
    self.assertTrue(is_compact)
    self.checkarray(row_support, [0, 2])
    self.checkarray(col_support, [1, 3])

    # Drop one nonzero: not a Cartesian product anymore.
    sp_partial = ca.Sparsity(4, 5)
    sp_partial.add_nz(0, 1); sp_partial.add_nz(2, 1); sp_partial.add_nz(2, 3)
    self.assertFalse(sp_partial.is_compactible()[0])

    # rowcol() builds a compactible pattern by construction.
    sp_rc = ca.Sparsity.rowcol([0, 2], [1, 3], 4, 5)
    is_compact, rs, cs = sp_rc.is_compactible()
    self.assertTrue(is_compact)
    self.checkarray(rs, [0, 2])
    self.checkarray(cs, [1, 3])

    # Empty sparsity: trivially compactible with empty row/col support.
    sp_empty = ca.Sparsity(3, 4)
    is_compact, rs, cs = sp_empty.is_compactible()
    self.assertTrue(is_compact)
    self.checkarray(rs, [])
    self.checkarray(cs, [])

    # Dense sparsity: row support = all rows, col support = all cols.
    sp_dense = ca.Sparsity.dense(3, 4)
    is_compact, rs, cs = sp_dense.is_compactible()
    self.assertTrue(is_compact)
    self.checkarray(rs, [0, 1, 2])
    self.checkarray(cs, [0, 1, 2, 3])

    # Diagonal of a 4x4: nonempty rows/cols both = {0..3} but nnz=4 != 16.
    sp_diag = ca.Sparsity.diag(4)
    self.assertFalse(sp_diag.is_compactible()[0])

  def test_star_coloring_cutoff(self):
    sp = ca.Sparsity.dense(4, 4)
    for ordering in [0, 1]:
      self.assertTrue(sp.star_coloring(ordering, 2).is_null())
      self.assertTrue(sp.star_coloring2(ordering, 2).is_null())
      self.assertEqual(sp.star_coloring(ordering, 4).size2(), 4)
    for new_algo in [False, True]:
      coloring, _ = sp.star_coloring_new({"cutoff": 2, "new_algo": new_algo})
      self.assertTrue(coloring.is_null())

  def test_compressed_dense_short_form(self):
    for sp in [ca.Sparsity.dense(2, 3), ca.Sparsity.dense(2, 0), ca.Sparsity.dense(1, 1)]:
      v = sp.compress(False)
      self.assertEqual(len(v), 3)
      self.assertTrue(ca.Sparsity.compressed(v) == sp)

  def test_repr_el_range(self):
    sp = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3])
    self.assertEqual(sp.repr_el(3), "nonzero index 3 (row 0, col 3)")
    for k in [-1, 4, 5]:
      with self.assertRaisesRegex(Exception, "out of range for 4 nonzeros"):
        sp.repr_el(k)

  def test_get_nz_range(self):
    for sp in [ca.Sparsity.dense(2, 2), ca.Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3])]:
      with self.assertRaisesRegex(Exception, "out of bounds"):
        sp.get_nz([0, 99])
    self.assertEqual(ca.Sparsity.dense(2, 2).get_nz([3, -1]), [3, -1])

  def test_star_coloring_symmetric(self):
    for sp in [ca.Sparsity.upper(3), ca.Sparsity.dense(2, 3)]:
      for f in [sp.star_coloring, sp.star_coloring2]:
        with self.assertRaisesRegex(Exception, "requires a symmetric pattern"):
          f()

  def test_star_coloring_greedy(self):
    self.message("star coloring against the plain greedy algorithm, and large dense patterns")
    rng = random.Random(1)
    for k in range(300):
      n, d = rng.randint(1, 9), rng.random()
      e = set((i, j) for i in range(n) for j in range(n) if rng.random() < d)
      e |= set((j, i) for (i, j) in e)
      nb = [sorted(j for (i, j) in e if i==v) for v in range(n)]
      color = {}
      for v in range(n):
        used = set(color[w] for w in nb[v] if w in color)
        for w in nb[v]:
          for x in nb[w]:
            if x in color and (w not in color or any(color.get(y)==color[w] for y in nb[x] if y!=w)):
              used.add(color[x])
        color[v] = min(set(range(n)) - used)
      sp = ca.Sparsity.triplet(n, n, [i for i, _ in e], [j for _, j in e])
      r, c = sp.star_coloring(0).get_triplet()
      self.assertEqual(dict(zip(r, c)), color)
    # The time of star_coloring grew with the fourth power of the size of a dense pattern
    sp = ca.Sparsity.dense(500, 500)
    for coloring in [sp.star_coloring(0), sp.star_coloring(1)]:
      self.assertEqual((coloring.shape, coloring.nnz()), ((500, 500), 500))

  def test_star_coloring_hubs(self):
    self.message("star coloring of a band with dense rows and columns")
    for n in [2000, 50000]:
      r = [i for i in range(n) for j in range(n-5, n)]
      c = [j for i in range(n) for j in range(n-5, n)]
      sp = ca.Sparsity.banded(n, 5) + ca.Sparsity.triplet(n, n, r+c, c+r)
      coloring = sp.star_coloring()
      self.assertEqual(coloring.shape, (n, 16))
      if n>2000: continue
      cr, cc = coloring.get_triplet()
      color = dict(zip(cr, cc))
      e = list(zip(*sp.get_triplet()))
      count = {}
      for (i, j) in e:
        count[(i, color[j])] = count.get((i, color[j]), 0) + 1
      for (i, j) in e:
        self.assertTrue(count[(i, color[j])] == 1 or count[(j, color[i])] == 1)

  def test_banded_wide(self):
    self.assertTrue(ca.Sparsity.banded(4, 5) == ca.Sparsity.dense(4, 4))
    self.assertTrue(ca.Sparsity.banded(4, 3) == ca.Sparsity.dense(4, 4))
    self.assertEqual(ca.Sparsity.banded(0, 2).shape, (0, 0))
    with self.assertRaisesRegex(Exception, "should be smaller than size"):
      ca.Sparsity.band(4, 4)

  def test_density_empty(self):
    for sp in [ca.Sparsity(0, 3), ca.Sparsity(0, 0), ca.Sparsity.dense(3, 0)]:
      self.assertEqual(sp.density(), 100)

  def test_triplet_bounds_message(self):
    with self.assertRaisesRegex(Exception, r"Row index \(2\) out of bounds \[0,2\["):
      ca.Sparsity.triplet(2, 2, [2], [0])

  def test_triplet_ordered(self):
    # Ordered entries need no work vector with one element per row
    big = 2**50
    sp = ca.Sparsity.triplet(big, 2, [3, big-1, 0], [0, 0, 1])
    self.assertEqual(sp.colind(), [0, 2, 3])
    self.assertEqual(sp.row(), [3, big-1, 0])
    # Same pattern and mapping as the general route; duplicates are still merged
    row, col = [1, 2, 0, 3], [0, 0, 2, 2]
    for invert in [False, True]:
      sp, mapping = ca.Sparsity.triplet(4, 3, row, col, invert)
      self.assertEqual(mapping, [0, 1, 2, 3])
      ref, mapping = ca.Sparsity.triplet(4, 3, row[::-1], col[::-1], invert)
      self.assertEqual(mapping, [3, 2, 1, 0])
      self.assertTrue(sp == ref)
    sp, mapping = ca.Sparsity.triplet(4, 3, [1, 1, 2], [0, 0, 1], False)
    self.assertEqual((sp.nnz(), mapping), (2, [0, 2]))

  def test_veccat_sparse(self):
    # No memory for the zeros, also with SX and DM
    sp = ca.Sparsity(2**50, 1, [0, 2], [3, 2**49])
    for X in [ca.SX, ca.MX, ca.DM]:
      v = ca.veccat(X(sp, 2), 1, X(sp, 3))
      self.assertEqual(v.shape, (2**51+1, 1))
      self.assertEqual(v.sparsity().row(), [3, 2**49, 2**50, 2**50+4, 2**50+1+2**49])
      nz = ca.evalf(v.nz[:]) if X is ca.MX else ca.DM(v.nz[:])
      self.assertEqual(nz.full().ravel().tolist(), [2, 2, 1, 3, 3])
    # Same shapes as with more than one column
    for X in [ca.SX, ca.DM]:
      self.assertEqual(ca.vertcat(X(3, 0), X(2, 1), X(0, 0), X(0, 1)).shape, (5, 1))
      with self.assertRaisesRegex(Exception, "Mismatching number of columns"):
        ca.vertcat(X(2, 1), X(2, 2))

  def test_scc_square(self):
    with self.assertRaisesRegex(Exception, "Expected a square pattern"):
      ca.Sparsity.dense(2, 3).scc()

  def test_permutation_empty(self):
    # The empty list is the permutation of zero elements; is_permutation read past an empty set
    for invert in [False, True]:
      sp = ca.Sparsity.permutation([], invert)
      self.assertEqual(sp.size(), (0, 0))
      self.assertTrue(sp.is_permutation())

  def test_numel_overflow(self):
    # numel() = nrow*ncol must fit casadi_int; it used to wrap, making an empty pattern dense
    sp = ca.Sparsity(2**62, 1)
    self.assertEqual(sp.numel(), 2**62)
    self.assertFalse(sp.is_dense())
    for nrow, ncol in [(2**62, 2), (2**62, 4)]:
      with self.assertRaisesRegex(Exception, "more entries than casadi_int can count"):
        ca.Sparsity(nrow, ncol)

  def test_dims_overflow(self):
    # Factories sized their vectors by ncol+1 and nrow*ncol before checking that these fit casadi_int
    big = 2**63-1
    for f in [lambda: ca.Sparsity(8, big), lambda: ca.Sparsity.dense(8, big),
              lambda: ca.Sparsity.dense(big, 8), lambda: ca.Sparsity.diag(big),
              lambda: ca.Sparsity.upper(big), lambda: ca.Sparsity.lower(2**32),
              lambda: ca.Sparsity.rowcol([], [1], 4, big), lambda: ca.Sparsity.triplet(4, big, [], []),
              lambda: ca.Sparsity.compressed([4, big, 0]), lambda: ca.reshape(ca.Sparsity(0, 0), 2**62, 4)]:
      with self.assertRaisesRegex(Exception, "than casadi_int can count"):
        f()
    with self.assertRaisesRegex(Exception, "position of band"):
      ca.Sparsity.band(4, -2**63)
    self.assertEqual(ca.Sparsity.banded(4, -2**63).nnz(), 0)

  def test_reshape_infer(self):
    # A negative dimension is inferred from the other one
    sp = ca.Sparsity.lower(3)
    for nrow, ncol in [(-1, 1), (1, -1), (-1, 3), (9, -1)]:
      r = ca.reshape(sp, nrow, ncol)
      self.assertEqual(r.numel(), 9)
      self.assertTrue(r == ca.reshape(sp, r.size1(), r.size2()))
    self.assertEqual(ca.reshape(ca.MX.sym("x", 6), 2, -1).shape, (2, 3))
    with self.assertRaisesRegex(Exception, "than casadi_int can count"):
      ca.reshape(ca.Sparsity(0, 0), -1, 2**63-1)

  def test_concat_dims_overflow(self):
    # Summed and multiplied dimensions wrapped, e.g. vertcat of four 2**62-by-1 patterns was 0-by-1
    big = ca.Sparsity(2**62, 1)
    for f in [lambda: ca.vertcat(big, big, big, big), lambda: ca.diagcat(big, big, big, big),
              lambda: ca.repmat(big, 4, 1), lambda: ca.kron(big, ca.Sparsity(4, 1)),
              lambda: ca.kron(ca.Sparsity(4, 1), big),
              lambda: ca.kron(ca.Sparsity(2**40, 1), ca.Sparsity(2**40, 1))]:
      with self.assertRaisesRegex(Exception, "than casadi_int can count"):
        f()
    self.assertEqual(ca.vertcat(big, ca.Sparsity(2**62-1, 1)).size1(), 2**63-1)
    self.assertEqual(ca.kron(ca.Sparsity(2**31, 1), ca.Sparsity(2**31, 1)).size1(), 2**62)

  def test_banded_union_of_bands(self):
    # banded(n, p) is the union of band(n, k) for k in [-p, p]; it used to be built that way, in O(n*p*nnz)
    for n in range(6):
      for p in range(-2, n + 2):
        ref = ca.Sparsity(n, n)
        for k in range(-min(p, n - 1), min(p, n - 1) + 1):
          ref = ref + ca.Sparsity.band(n, k)
        self.assertTrue(ca.Sparsity.banded(n, p) == ref)
    self.assertTrue(ca.Sparsity.banded(300, 300) == ca.Sparsity.dense(300, 300))

  def test_singleton_storage_checked(self):
    # 0-by-0 and 1-by-1 patterns skipped the storage checks, so a 1-by-1 with row 5 was a dense scalar
    for args in [(0, 0, [2], [3, 8]), (1, 1, [0, 1], [5]), (1, 1, [3, 1], [0]), (1, 1, [0, 1], [-1])]:
      with self.assertRaises(Exception):
        ca.Sparsity(*args)
    with self.assertRaises(Exception):
      ca.Sparsity.compressed([0, 0, 2, 3, 8])
    self.assertTrue(ca.Sparsity(1, 1, [0, 1], [0]) == ca.Sparsity.dense(1, 1))
    self.assertTrue(ca.Sparsity(1, 1, [0, 0], []) == ca.Sparsity(1, 1))
    self.assertTrue(ca.Sparsity(0, 0, [0], []) == ca.Sparsity(0, 0))

  def test_amd_permutation(self):
    # amd wrote past its workspace: it had no room for the elements it creates
    rng = random.Random(1)
    for k in range(200):
      n = rng.randint(1, 10)
      d = rng.random()
      e = set((i, j) for i in range(n) for j in range(n) if rng.random() < d)
      e |= set((j, i) for (i, j) in e)
      if not e: continue
      r, c = zip(*sorted(e))
      sp = ca.Sparsity.triplet(n, n, list(r), list(c))
      self.assertEqual(sorted(sp.amd()), list(range(n)))

  def test_star_coloring_recovery(self):
    # star_coloring2 indexed the transpose mapping by row instead of by nonzero
    rng = random.Random(1)
    for k in range(1000):
      n = rng.randint(1, 12)
      d = rng.random()
      e = set((i, j) for i in range(n) for j in range(n) if rng.random() < d)
      e |= set((j, i) for (i, j) in e)
      if not e: continue
      r, c = zip(*sorted(e))
      sp = ca.Sparsity.triplet(n, n, list(r), list(c))
      for coloring in [sp.star_coloring(0), sp.star_coloring(1), sp.star_coloring2(0), sp.star_coloring2(1)]:
        cr, cc = coloring.get_triplet()
        color = dict(zip(cr, cc))
        self.assertEqual(sorted(color), list(range(n)))
        count = {}
        for (i, j) in e:
          count[(i, color[j])] = count.get((i, color[j]), 0) + 1
        # Each nonzero is alone in its row among the columns of its color, or its transpose is
        for (i, j) in e:
          self.assertTrue(count[(i, color[j])] == 1 or count[(j, color[i])] == 1)

  def test_erase_repeated_columns(self):
    # A repeated column index made erase(rr, cc) skip the columns after it
    sp = ca.Sparsity.dense(3, 3)
    for rr, cc in [([0, 2], [0, 0, 1]), ([2, 0, 2], [1, 0, 1, 0]), ([0, 0, 2], [-3, 1, 1])]:
      a = ca.Sparsity(sp)
      m = a.erase(rr, cc)
      b = ca.Sparsity(sp)
      mb = b.erase(sorted(set(i % 3 for i in rr)), sorted(set(j % 3 for j in cc)))
      self.assertTrue(a == b)
      self.assertEqual(list(m), list(mb))

  def test_pmult_permutation(self):
    # pmult took any vector for p, and wrote out of bounds with invert_permutation
    sp = ca.Sparsity.lower(3)
    for p in [[0, 1, 1], [0, 1, 5], [0, 1, -1]]:
      for invert in [False, True]:
        with self.assertRaises(RuntimeError):
          sp.pmult(p, True, True, invert)
    self.assertTrue(sp.pmult([2, 0, 1], True, True, True) == sp.sub([2, 0, 1], [2, 0, 1])[0])

  def test_dfs_arguments(self):
    # dfs wrote outside xi for a start node or a stack top out of range
    sp = ca.Sparsity.lower(3)
    for j, top, n in [(-1, 3, 3), (3, 3, 3), (0, 0, 3), (0, 30, 3), (0, 3, 1)]:
      with self.assertRaises(RuntimeError):
        sp.dfs(j, top, [0] * n, [0] * n, [], [False] * n)
    top, xi, pstack, marked = sp.dfs(0, 3, [0] * 3, [0] * 3, [], [False] * 3)
    self.assertEqual(top, 0)
    self.assertEqual(sorted(xi[top:]), [0, 1, 2])
    self.assertEqual(list(marked), [True] * 3)

  def test_compressed_inconsistent(self):
    # A vector with as many nonzeros as entries was taken as dense without looking at it
    for v in [[2, 2, 0, 4, 4], [2, 2, 0, 3, 4], [2, 1, 0, 2, 1, 1], [2, 1, 0, 2, 1, 0], [2, 1, 0, 2, 5, 0],
              [1, 4, 1, 2, 8, 0, 4]]:
      with self.assertRaises(RuntimeError):
        ca.Sparsity.compressed(v)
    self.assertTrue(ca.Sparsity.compressed([2, 2, 0, 2, 4]) == ca.Sparsity.dense(2, 2))
    self.assertTrue(ca.Sparsity.compressed([2, 1, 0, 2, 1, 0], True) == ca.Sparsity.dense(2, 1))
    for sp in [ca.Sparsity.dense(2, 3), ca.Sparsity.lower(3), ca.Sparsity(0, 2)]:
      self.assertTrue(ca.Sparsity.compressed(sp.compress()) == sp)
      self.assertTrue(ca.Sparsity.compressed(sp.compress(False)) == sp)

  def test_is_stacked_overflow(self):
    # n times the number of columns of y overflowed
    self.assertFalse(ca.Sparsity(1, 0).is_stacked(ca.Sparsity.dense(1, 4), 2**62))
    self.assertFalse(ca.Sparsity(1, 0).is_stacked(ca.Sparsity(1, 4), 2**62))
    self.assertTrue(ca.Sparsity.dense(2, 4).is_stacked(ca.Sparsity.dense(2, 2), 2))
    self.assertTrue(ca.Sparsity(2, 0).is_stacked(ca.Sparsity(2, 0), 5))
    self.assertTrue(ca.Sparsity(2, 0).is_stacked(ca.Sparsity.dense(2, 3), 0))

  def test_btf_lower(self):
    # The fine blocks of btf are block lower triangular, as the documentation now says
    rng = random.Random(1)
    for k in range(100):
      m, n = rng.randint(1, 6), rng.randint(1, 6)
      d = rng.random()
      e = [(i, j) for i in range(m) for j in range(n) if rng.random() < d]
      if not e: continue
      r, c = zip(*e)
      sp = ca.Sparsity.triplet(m, n, list(r), list(c))
      nb, rowperm, colperm, rowblock, colblock, _, _ = sp.btf()
      rowblk, colblk = {}, {}
      for b in range(nb):
        for q in range(rowblock[b], rowblock[b + 1]): rowblk[rowperm[q]] = b
        for q in range(colblock[b], colblock[b + 1]): colblk[colperm[q]] = b
      for (i, j) in e:
        self.assertTrue(rowblk[i] >= colblk[j])

  def test_eq_foreign_operand(self):
    # issue #4407: comparing against an unrelated type follows the Python data
    # model (NotImplemented -> False) instead of raising NotImplementedError.
    sp = ca.Sparsity.diag(3)
    self.assertFalse(sp == 3)
    self.assertTrue(sp != 3)
    self.assertTrue(sp == ca.Sparsity.diag(3))
    self.assertFalse(ca.Slice(1) == "s")
    self.assertTrue(ca.Slice(1) != "s")
    with self.assertRaises(TypeError):
      _ = sp + 3  # expect-error: reportOperatorIssue

  def test_slice_zero_step(self):
    with self.assertInException("step must be non-zero"):
      ca.Slice(0, 5, 0)
    with self.assertInException("step must be non-zero"):
      _ = ca.Slice(1, 5, 1) * 0
    with self.assertInException("step must be non-zero"):
      _ = ca.DM([10, 20, 30, 40, 50])[ca.Slice(0, 5, 0)]
    with self.assertInException("step must be non-zero"):
      _ = ca.Slice(2, 2, 0).is_scalar(5)

  def test_erase(self):
    self.message("erase with negative and unsorted indices")
    sp0 = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0, 2], [0, 0, 2, 3, 3])
    A = numpy.array(ca.DM(sp0, 1))
    for rr, lin in [([2, 0], [2, 0]), ([-1, 1], [11, 1]), ([0, 2, 6, 9, 11], [0, 2, 6, 9, 11])]:
      sp = ca.Sparsity(sp0)
      mapping = sp.erase(rr)
      ref = A.copy()
      for k in lin: ref[k % 3, k // 3] = 0
      self.checkarray(ref, numpy.array(ca.DM(sp, 1)), "erase")
      self.assertEqual(mapping, [k for k, (r, c) in enumerate(zip(sp0.row(), sp0.get_col())) if ref[r, c]])
    for rr, cc, rref, cref in [([-1], [0, -1], [2], [0, 3]), ([2, 0], [3, 0], [0, 2], [0, 3])]:
      sp = ca.Sparsity(sp0)
      sp.erase(rr, cc)
      ref = A.copy()
      for r in rref:
        for c in cref: ref[r, c] = 0
      self.checkarray(ref, numpy.array(ca.DM(sp, 1)), "erase")
    sp = ca.Sparsity(0, 3)
    self.assertEqual(sp.erase([]), [])
    with self.assertRaisesRegex(Exception, "Out of bounds"):
      ca.Sparsity(sp0).erase([12])

  def test_get_nz_block(self):
    self.message("get_nz(rr, cc) and sub with negative indices")
    sp = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0, 2], [0, 0, 2, 3, 3])
    rr, cc = [2, 0, 1], [3, 0, 1]
    ref = []
    for c in cc:
      for r in rr:
        ref.append(sp.get_nz(r, c))
    self.assertEqual(sp.get_nz(rr, cc), ref)
    self.assertTrue(-1 in ref)
    s, mapping = sp.sub([-1, 0, 5], ca.Sparsity.dense(3, 1))
    s1, mapping1 = sp.sub([11, 0, 5], ca.Sparsity.dense(3, 1))
    self.assertTrue(s == s1)
    self.assertEqual(mapping, mapping1)

  def test_append(self):
    self.message("append and appendColumns")
    a = ca.Sparsity.triplet(3, 1, [0, 2], [0, 0])
    b = ca.Sparsity.triplet(2, 1, [1], [0])
    M = ca.Sparsity.triplet(2, 2, [0, 1], [1, 0])
    for x, y in [(a, b), (b, a), (a, ca.Sparsity(0, 0)), (ca.Sparsity(0, 0), a), (a, ca.Sparsity(0, 1)),
                 (ca.Sparsity(0, 1), b), (M, ca.Sparsity.dense(1, 2)), (M, M)]:
      s = ca.Sparsity(x)
      s.append(y)
      ref = y if x.numel() == 0 and x.size2() == 0 else ca.vertcat(x, y) if y.size2() else x
      self.assertTrue(s == ref)
    with self.assertRaisesRegex(Exception, "column"):
      ca.Sparsity(a).append(M)
    for x, y in [(M, M), (a, a), (M, ca.Sparsity(0, 0)), (ca.Sparsity(0, 0), M), (M, ca.Sparsity(2, 0)),
                 (ca.Sparsity(2, 0), M)]:
      s = ca.Sparsity(x)
      s.appendColumns(y)
      ref = y if x.numel() == 0 and x.size1() == 0 else ca.horzcat(x, y) if y.size1() else x
      self.assertTrue(s == ref)
    with self.assertRaisesRegex(Exception, "row"):
      ca.Sparsity(a).appendColumns(M)

  def test_enlarge_negative(self):
    self.message("enlargeRows/enlargeColumns with negative indices")
    sp0 = ca.Sparsity.triplet(2, 2, [0, 1], [1, 0])
    for nrow, rr, rref in [(4, [1, -1], [1, 3]), (4, [-3, 3], [1, 3])]:
      sp = ca.Sparsity(sp0)
      sp.enlargeRows(nrow, rr)
      ref = numpy.zeros((nrow, 2))
      ref[rref, :] = numpy.array(ca.DM(sp0, 1))
      self.checkarray(ref, numpy.array(ca.DM(sp, 1)), "enlargeRows")
    for ncol, cc, cref in [(5, [0, -1], [0, 4]), (5, [-5, 4], [0, 4])]:
      sp = ca.Sparsity(sp0)
      sp.enlargeColumns(ncol, cc)
      ref = numpy.zeros((2, ncol))
      ref[:, cref] = numpy.array(ca.DM(sp0, 1))
      self.checkarray(ref, numpy.array(ca.DM(sp, 1)), "enlargeColumns")

  def test_misc_queries(self):
    self.message("assorted Sparsity queries")
    sp = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0, 2], [0, 0, 2, 3, 3])
    A = numpy.array(ca.DM(sp, 1))
    d, mapping = sp.makeDense()
    self.assertTrue(d.is_dense() and d.shape == sp.shape)
    self.assertEqual(mapping, [r + 3 * c for r, c in zip(sp.row(), sp.get_col())])
    self.assertTrue(sp.rowsSequential())
    self.assertTrue(sp.rowsSequential(False))
    s = ca.Sparsity(sp)
    mapping = list(range(sp.nnz()))
    mapping = s.removeDuplicates(mapping)
    self.assertTrue(s == sp)
    self.assertEqual(mapping, list(range(sp.nnz())))
    self.assertTrue(sp.is_transpose(sp.T))
    self.assertFalse(sp.is_transpose(sp))
    self.assertEqual(sp.size(1), 3)
    self.assertEqual(sp.size(2), 4)
    with self.assertRaisesRegex(Exception, "Axis must be 1 or 2"):
      sp.size(3)
    self.assertEqual(sp.rows(), 3)
    self.assertEqual(sp.columns(), 4)
    with self.assertRaisesRegex(Exception, "out of range"):
      sp.row(5)
    with self.assertRaisesRegex(Exception, "out of range"):
      sp.colind(5)
    info = sp.info()
    self.assertEqual(info["colind"], sp.colind())
    self.assertEqual(info["row"], sp.row())
    self.assertEqual((info["nrow"], info["ncol"]), (3, 4))
    self.assertEqual(ca.Sparsity().info(), {})
    self.assertTrue(sp.is_equal(3, 4, sp.colind(), sp.row()))
    self.assertFalse(sp.is_equal(3, 4, [0, 1, 1, 2, 4], [0, 1, 0, 2]))
    u = ca.Sparsity.unit(4, 2)
    self.checkarray(numpy.array([[0], [0], [1], [0]]), numpy.array(ca.DM(u, 1)), "unit")
    S = ca.Sparsity.triplet(4, 4, [0, 1, 2, 0, 3, 1], [0, 1, 2, 2, 0, 3])
    B = numpy.array(ca.DM(S, 1))
    self.assertEqual(S.bw_upper(), max(c - r for r, c in zip(*numpy.nonzero(B))))
    self.assertEqual(S.bw_lower(), max(r - c for r, c in zip(*numpy.nonzero(B))))
    self.assertEqual(S.get_upper(), [k for k, (r, c) in enumerate(zip(S.row(), S.get_col())) if r <= c])
    y = ca.Sparsity.triplet(3, 4, [0, 1, 2, 0], [0, 1, 2, 2])
    for f0x, fx0, ref in [(False, False, sp + y), (True, True, sp * y), (True, False, sp), (False, True, y)]:
      self.assertTrue(sp.combine(y, f0x, fx0) == ref)

  def test_etree(self):
    self.message("elimination tree against a dense reference")
    S = ca.Sparsity.triplet(5, 5, [0, 1, 3, 2, 4, 3, 4, 0, 4], [0, 1, 1, 2, 2, 3, 3, 3, 4])
    S = S + S.T
    for ata in [False, True]:
      M = numpy.array(ca.DM(S, 1))
      if ata: M = M.T @ M
      # parent[j] = min{i > j : L[i, j] != 0} of the symbolic Cholesky factor
      n = 5
      L = numpy.tril(M) != 0
      for j in range(n):
        for i in range(j + 1, n):
          if L[i, j]:
            for k in range(i + 1, n):
              if L[k, j]: L[k, i] = True
      parent = [next((i for i in range(j + 1, n) if L[i, j]), -1) for j in range(n)]
      self.assertEqual(S.etree(ata), parent)

  def test_star_coloring_new(self):
    self.message("star_coloring_new recovers every nonzero of a symmetric matrix")
    numpy.random.seed(1)
    for sp in [ca.Sparsity.banded(6, 1), ca.Sparsity.diag(4), ca.Sparsity.dense(3, 3),
               ca.Sparsity.triplet(5, 5, [0, 1, 2, 3, 4, 0, 4, 1, 3], [0, 1, 2, 3, 4, 4, 0, 3, 1])]:
      H = numpy.array(ca.DM(sp, 1)) * numpy.random.rand(*sp.shape)
      H = H + H.T
      for opts in [{}, {"new_algo": True}, {"largest_first": False}]:
        coloring, which = sp.star_coloring_new(opts)
        HS = H @ numpy.array(ca.DM(coloring, 1))
        rows, cols = sp.row(), sp.get_col()
        k_of = {(r, c): k for k, (r, c) in enumerate(zip(rows, cols))}
        for k, (r, c) in enumerate(zip(rows, cols)):
          if which[k] >= 0:
            self.checkarray(H[r, c], HS[r, which[k]], "star_coloring_new")
          else:
            kt = k_of[(c, r)]
            self.checkarray(H[c, r], HS[c, which[kt]], "star_coloring_new")

    rng = numpy.random.RandomState(5)
    pats = []
    for k in range(20):
      M = rng.rand(10, 10) < 0.25
      M = M | M.T | numpy.eye(10, dtype=bool)
      r, c = numpy.nonzero(M)
      pats.append(ca.Sparsity.triplet(10, 10, list(map(int, r)), list(map(int, c))))
    for sp in pats:
      H = numpy.array(ca.DM(sp, 1)) * rng.rand(10, 10)
      H = H + H.T
      for opts in [{"new_algo": True}, {"new_algo": True, "largest_first": False}, {}]:
        coloring, which = sp.star_coloring_new(opts)
        HS = H @ numpy.array(ca.DM(coloring, 1))
        rows, cols = sp.row(), sp.get_col()
        k_of = {(r, c): k for k, (r, c) in enumerate(zip(rows, cols))}
        for k, (r, c) in enumerate(zip(rows, cols)):
          kk, rr = (k, r) if which[k] >= 0 else (k_of[(c, r)], c)
          self.checkarray(H[r, c], HS[rr, which[kk]], "star_coloring_new")
    with capture_stdout() as out:
      ca.Sparsity.diag(3).star_coloring_new({"foo": 1})
    self.assertTrue("Unknown option 'foo' for star_coloring_new" in out[1] or "Unknown option 'foo'" in out[0])
    with self.assertRaisesRegex(Exception, "Expected symmetric matrix"):
      ca.Sparsity.dense(2, 3).star_coloring_new()
    S = ca.Sparsity.dense(3, 3).uni_coloring(ca.Sparsity.dense(3, 3))
    self.assertEqual(S.size2(), 3)
    self.assertEqual(ca.Sparsity.diag(5).largest_first(), [0, 1, 2, 3, 4])

  def test_slice_nested_all(self):
    # Nested Slice::all(outer, len) must handle non-divisible steps, negative steps,
    # unbounded slices, wrong-direction empty slices, and zero steps without looping forever.
    self.assertEqual(ca.Slice(1, 5, 2).all(ca.Slice(0, 15, 5), 15), [1, 3, 6, 8, 11, 13])
    self.assertEqual(ca.Slice(0, 2, 1).all(ca.Slice(0, 5, 2), 6), [0, 1, 2, 3, 4, 5])
    self.assertEqual(ca.Slice(0, 3, 2).all(ca.Slice(0, 8, 3), 8), [0, 2, 3, 5, 6, 8])
    self.assertEqual(ca.Slice(0, 3, 2).all(ca.Slice(0, 5, 2), 6), [0, 2, 2, 4, 4, 6])
    self.assertEqual(ca.Slice(0, 2, 1).all(ca.Slice(5, 0, -2), 10), [5, 6, 3, 4, 1, 2])
    self.assertEqual(ca.Slice(0, 2, 1).all(ca.Slice(5, 2, 1), 10), [])
    self.assertEqual(ca.Slice(3, 1, 1).all(ca.Slice(0, 4, 2), 10), [])
    self.assertEqual(ca.Slice(0, 2, 1).all(ca.Slice(), 4), [0, 1, 1, 2, 2, 3, 3, 4])
    # Unbounded and negative start/stop, against Python range slicing
    for inner, outer in [(slice(None, None, -1), slice(None, None, -2)), (slice(-3, None), slice(-5, -1)),
                         (slice(1, -1), slice(None, -2, 2)), (slice(None, 2), slice(-2, None))]:
      self.assertEqual(ca.Slice(inner).all(outer, 6),
                       [o + i for o in range(6)[outer] for i in range(6)[inner]])
    with self.assertRaisesRegex(Exception, "Slice step must be non-zero"):
      ca.Slice(0, 2, 1).all(ca.Slice(0, 4, 0), 10)
    with self.assertRaisesRegex(Exception, "Slice step must be non-zero"):
      ca.Slice(0, 2, 0).all(ca.Slice(0, 4, 2), 10)
    with self.assertRaisesRegex(Exception, "out of bounds"):
      ca.Slice(0, 2, 1).all(ca.Slice(0, 20, 2), 10)

  def test_export_code(self):
    self.message("matlab export of a pattern")
    sp = ca.Sparsity.triplet(3, 2, [0, 2, 1], [0, 0, 1])
    with capture_stdout() as out:
      sp.export_code("matlab", {"name": "B", "indent_level": 1, "nonzeros": ["5", "6", "7"]})
    s = out[0]
    self.assertEqual(s, "  B_m = 3;\n  B_n = 2;\n  B_j = [1, 1, 2];\n  B_i = [1, 3, 2];\n"
                        "  B_v = [5, 6, 7];\n  B = sparse(B_i, B_j, B_v, B_m, B_n);\n")
    with capture_stdout() as out:
      sp.export_code("matlab", {"as_matrix": False, "inline": False})
    s = out[0]
    self.assertEqual(s, "sp_m = 3;\nsp_n = 2;\nsp_j = [1, 1, 2];\nsp_i = [1, 3, 2];\nsp_v = ones(size(sp_i));\n")
    for opts, msg in [({"foo": 1}, "Unknown option 'foo'"), ({"inline": True}, "Inline not supported")]:
      with self.assertRaisesRegex(Exception, msg):
        sp.export_code("matlab", opts)
    with self.assertRaisesRegex(Exception, "Only matlab"):
      sp.export_code("python")
    sp.spy_matlab("spy_test.m")
    with open("spy_test.m") as f:
      lines = f.read()
    self.assertTrue("A = sparse(A_i, A_j, A_v, A_m, A_n);" in lines)
    self.assertTrue(lines.rstrip().endswith("spy(A);"))
    os.remove("spy_test.m")

  def test_to_file(self):
    self.message("MatrixMarket round trip")
    sp = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3])
    sp.to_file("sp_test.mtx")
    self.assertTrue(ca.Sparsity.from_file("sp_test.mtx") == sp)
    os.remove("sp_test.mtx")
    with self.assertRaisesRegex(Exception, "format"):
      sp.to_file("sp_test.foo")



  def test_misc_queries2(self):
    self.message("unsorted get_nz, column-only pmult, is_reshape, verbose disp")
    sp = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3])
    lin = [9, 0, 7, 2, 5]
    ref = [sp.get_nz(k % 3, k // 3) for k in lin]
    self.assertEqual(sp.get_nz(lin), ref)
    p = [2, 0, 3, 1]
    A = numpy.array(ca.DM(sp, 1))
    self.checkarray(A[:, numpy.argsort(p)], numpy.array(ca.DM(sp.pmult(p, False, True, False), 1)))
    self.checkarray(A[:, p], numpy.array(ca.DM(sp.pmult(p, False, True, True), 1)))
    for y, ref in [(ca.Sparsity.triplet(6, 2, [0, 2, 1, 3], [0, 0, 1, 1]), True),
                   (ca.Sparsity.triplet(6, 2, [0, 2, 1, 5], [0, 0, 1, 1]), False),
                   (ca.Sparsity.triplet(2, 6, [0, 0, 1, 1], [0, 1, 3, 4]), True),
                   (ca.Sparsity.triplet(2, 6, [0, 0, 1, 1], [0, 1, 3, 5]), False)]:
      self.assertEqual(sp.is_reshape(y), ref)
      self.assertEqual(sp.is_reshape(y), ca.reshape(ca.DM(sp, 1), y.size1(), y.size2()).sparsity() == y)
    s = sp.str(True)
    self.assertTrue("colind: [0, 2, 2, 3, 4]" in s)
    self.assertTrue("row:    [0, 2, 1, 0]" in s)

  def test_amd_btf_random(self):
    self.message("amd and btf on larger random patterns")
    numpy.random.seed(1)
    for n, dens in [(30, 0.1), (60, 0.05), (100, 0.2), (200, 0.02), (50, 0.5)]:
      A = numpy.random.rand(n, n) < dens
      S = ca.sparsify(ca.DM(A + A.T + numpy.eye(n))).sparsity()
      self.assertEqual(sorted(S.amd()), list(range(n)))
    for m in [5, 12, 20]:
      T = 4*numpy.eye(m) - numpy.eye(m, k=1) - numpy.eye(m, k=-1)
      L = numpy.kron(numpy.eye(m), T) - numpy.kron(numpy.eye(m, k=1) + numpy.eye(m, k=-1), numpy.eye(m))
      S = ca.sparsify(ca.DM(L)).sparsity()
      p = S.amd()
      self.assertEqual(sorted(p), list(range(m*m)))
      Lp, _ = S.ldl(True)
      Ln, _ = S.ldl(False)
      self.assertTrue(Lp.nnz() < Ln.nnz())
      self.assertEqual(Lp.nnz(), S.sub(p, p)[0].ldl(False)[0].nnz())
    n = 40
    A = numpy.eye(n)
    A[[0, 5], :] = 1
    A[:, [0, 5]] = 1
    p = ca.sparsify(ca.DM(A)).sparsity().amd()
    self.assertEqual(sorted(p[-2:]), [0, 5])
    for n in [10, 30]:
      for k in range(20):
        A = (numpy.random.rand(n, n) < 0.15) + numpy.eye(n)
        A = A[numpy.random.permutation(n), :]
        S = ca.sparsify(ca.DM(A)).sparsity()
        nb, rowperm, colperm, rowblock, colblock, _, _ = S.btf()
        self.assertEqual(rowblock, colblock)
        blk = numpy.zeros(n, dtype=int)
        for b in range(nb):
          blk[rowblock[b]:rowblock[b+1]] = b
        P = A[rowperm, :][:, colperm]
        for i, j in zip(*numpy.nonzero(P)):
          self.assertTrue(blk[i] >= blk[j])
        self.assertTrue(all(P[i, i] for i in range(n)))

  def test_misc_queries3(self):
    self.message("combine, uni_coloring default transpose, permutation_vector, hash_sparsity")
    a = ca.Sparsity.triplet(3, 3, [0, 1, 2, 0], [0, 1, 1, 2])
    b = ca.Sparsity.triplet(3, 3, [0, 2, 2], [0, 1, 2])
    self.assertTrue(a.combine(b, True, True) == a * b)
    self.assertTrue(a.combine(b, False, False) == a + b)
    self.assertTrue(a.combine(b, True, False) == a)
    self.assertTrue(a.combine(b, False, True) == b)
    for s in [a, b, ca.Sparsity.banded(5, 1), ca.Sparsity.dense(3, 4)]:
      c = s.uni_coloring()
      self.assertTrue(c == s.uni_coloring(s.T))
      S = numpy.array(ca.DM(s, 1))
      for k in range(c.size2()):
        cols = c.row()[c.colind()[k]:c.colind()[k+1]]
        self.assertTrue(numpy.all(S[:, cols].sum(axis=1) <= 1))
      self.assertEqual(ca.hash_sparsity(s.size1(), s.size2(), s.colind(), s.row()), s.hash())
    p = [2, 0, 3, 1]
    P = ca.Sparsity.permutation(p)
    self.assertEqual(P.permutation_vector(True), P.row())
    self.assertEqual(P.permutation_vector(), p)
    with self.assertRaisesRegex(Exception, "non-permutation"):
      a.permutation_vector()
    with self.assertRaisesRegex(Exception, "not recognised"):
      ca.Sparsity.from_file("sp_test.mtx", "foo")

  def test_is_stacked(self):
    self.message("is_stacked against repmat")
    y = ca.Sparsity.triplet(3, 2, [0, 2, 1], [0, 0, 1])
    z = ca.Sparsity.triplet(3, 2, [0, 1, 1], [0, 0, 1])
    for n in [1, 2, 3]:
      self.assertTrue(ca.repmat(y, 1, n).is_stacked(y, n))
      self.assertTrue(ca.repmat(ca.Sparsity.dense(3, 2), 1, n).is_stacked(ca.Sparsity.dense(3, 2), n))
      for x in [ca.horzcat(*([y]*(n-1) + [z])), ca.horzcat(*([z] + [y]*(n-1))), ca.repmat(y, 1, n+1),
                ca.repmat(y, 2, n), ca.horzcat(*[y]*(n-1) + [ca.Sparsity.triplet(3, 2, [0, 1, 2], [0, 1, 1])])]:
        self.assertFalse(x.is_stacked(y, n))

  def test_enlarge_unordered(self):
    # A non-increasing column map used to leave the nonzeros in place
    for X in [ca.Sparsity.dense(2, 2), ca.DM([[1, 2], [3, 4]]), ca.MX.sym("x", 2, 2)]:
      with self.assertRaisesRegex(Exception, "strictly increasing"):
        X.enlarge(3, 3, [0, 2], [2, 0])

  def test_argument_errors(self):
    # Mistakes in the arguments say what is wrong, not "Notify the CasADi developers"
    sp = ca.Sparsity.triplet(3, 4, [0, 2, 1, 0], [0, 0, 2, 3])
    for f, msg in [(lambda: ca.reshape(ca.Sparsity.diag(2), ca.Sparsity.dense(4, 1)), "Reshape mismatch"),
                   (lambda: ca.sparsity_cast(ca.Sparsity.dense(2, 2), ca.Sparsity.dense(3, 1)), "nonzero count"),
                   (lambda: sp.sub([0, 2], ca.Sparsity.dense(3, 1)), "nonzero count"),
                   (lambda: ca.Sparsity.compressed([]), "dimensions"),
                   (lambda: ca.Sparsity.compressed([2, 3, 0]), "too short"),
                   (lambda: ca.Sparsity.dense(2, 2).pmult([0, 1, 2], True, False), "Permutation of length 3"),
                   (lambda: ca.Sparsity.dense(2, 2).pmult([0, 1, 2], False, True), "Permutation of length 3"),
                   (lambda: ca.Sparsity.dense(3, 3).enlarge(4, 4, [0, 2, 1], [0, 1, 2]), "Row indices")]:
      with self.assertRaisesRegex(Exception, msg) as e:
        f()
      self.assertNotIn("Notify the CasADi developers", str(e.exception))

if __name__ == '__main__':
    unittest.main()
