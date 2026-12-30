/*
 *    This file is part of CasADi.
 *
 *    CasADi -- A symbolic framework for dynamic optimization.
 *    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
 *                            KU Leuven. All rights reserved.
 *    Copyright (C) 2011-2014 Greg Horn
 *
 *    CasADi is free software; you can redistribute it and/or
 *    modify it under the terms of the GNU Lesser General Public
 *    License as published by the Free Software Foundation; either
 *    version 3 of the License, or (at your option) any later version.
 *
 *    CasADi is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *    Lesser General Public License for more details.
 *
 *    You should have received a copy of the GNU Lesser General Public
 *    License along with CasADi; if not, write to the Free Software
 *    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 *
 */


#ifndef CASADI_VECTOR_MATH_HPP
#define CASADI_VECTOR_MATH_HPP

#include "casadi_common.hpp"

/// \cond INTERNAL
namespace casadi {

  /** \brief Evaluate an elementwise operation with the vector math library of the system

      f[i] = op(x[incx*i], y[incy*i]) for i in [0, n), with incx and incy 0 or 1.
      For a unary operation, incx is 1 and y is ignored.

      Returns false, and leaves f untouched, when the operation has to be evaluated
      number by number. Call it when GlobalOptions::vector_math is set. */
  bool vector_math(casadi_int op, const double* x, casadi_int incx,
    const double* y, casadi_int incy, double* f, casadi_int n);

} // namespace casadi
/// \endcond

#endif // CASADI_VECTOR_MATH_HPP
