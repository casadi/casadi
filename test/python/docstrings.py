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
from helpers import casadiTestCase, systemswig
import itertools


class DocStrings(casadiTestCase):

  def test_1(self):
    doc = ca.Function.jacobian.__doc__ or ""
    print(doc)
    self.assertTrue("Calculate all Jacobian blocks Generates a function that take" not in doc)

  def test_2(self):
    doc = ca.cse.__doc__ or ""
    self.assertTrue("Common subexpression elimination" in doc)

  @unittest.skipIf(systemswig, "docstrings come from the casadi SWIG fork")
  def test_3(self):
    doc = ca.nlpsol.__doc__ or ""
    self.assertTrue("Create an NLP solver" in doc)
    self.assertTrue("WORHP" in doc)
    
  def test_4(self):
    doc = ca.conic.__doc__ or ""
    self.assertTrue("Second-order cone constraints" in doc)
    self.assertTrue("olves QPs using a Mehrotra predictor-corrector interior poi" in doc)
    self.assertTrue("min_lam" in doc)
    self.assertTrue("dump_out" in doc)
    self.assertTrue("CONIC_A" in doc)
    
  def test_5(self):
    doc = ca.collocation_interpolators.__doc__ or ""
    self.assertTrue("A collocation method" in doc)

  def test_6(self):
    doc = ca.adj.__doc__ or ""
    self.assertTrue("Adjugate" in doc)

  def test_7(self):
    doc = ca.taylor.__doc__ or ""
    self.assertTrue("sin(x)" in doc)
    
  def test_8(self):
    doc = ca.erfinv.__doc__ or ""
    self.assertTrue("Inverse error function" in doc)


if __name__ == '__main__':
    unittest.main()
