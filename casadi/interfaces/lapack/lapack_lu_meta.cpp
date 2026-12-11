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


/// \cond INTERNAL
      #include "lapack_lu.hpp"
      #include <string>

      const std::string casadi::LapackLu::meta_doc=
      "\n"
"\n"
"\n"
"This class solves the linear system ``A.x=b`` by making an LU factorization of A:  ``A = L.U``, with L lower and U upper triangular\n"
"\n"
"Extra doc: https://github.com/casadi/casadi/wiki/L_22h \n"
"\n"
"\n"
">List of available options\n"
"\n"
"+-----------------------------+---------+----------------------------------+\n"
"|             Id              |  Type   |           Description            |\n"
"+=============================+=========+==================================+\n"
"| allow_equilibration_failure | OT_BOOL | Non-fatal error when             |\n"
"|                             |         | equilibration fails              |\n"
"+-----------------------------+---------+----------------------------------+\n"
"| equilibration               | OT_BOOL | Equilibrate the matrix           |\n"
"+-----------------------------+---------+----------------------------------+\n"
"\n"
"\n"
"\n"
"\n"
;
/// \endcond
