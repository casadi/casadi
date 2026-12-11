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
      #include "fatrop_conic_interface.hpp"
      #include <string>

      const std::string casadi::FatropConicInterface::meta_doc=
      "\n"
"\n"
"Interface to Fatrop Solver\n"
"\n"
"In order to use this interface, you must:\n"
"\n"
"\n"
"\n"
"- Decision variables must only by state and control, and the variable ordering must be [x0 u0 x1 u1...]\n"
"\n"
"\n"
"\n"
"- The constraints must be in order: [gap0 lincon0 gap1 lincon1]\n"
"\n"
"\n"
"gap: Ak+1 = Ak xk + Bk uk lincon: yk= Ck xk + Dk uk\n"
"\n"
"\n"
"\n"
"::\n"
"\n"
"  A0 B0 -I\n"
"  C0 D0\n"
"         A1 B1 -I\n"
"         C1 D1\n"
"  \n"
"\n"
"\n"
"\n"
"where I must be a diagonal sparse matrix\n"
"\n"
"\n"
"- Either supply all of N, nx, ng, nu options or rely on automatic detection\n"
"\n"
"\n"
"Extra doc: https://github.com/casadi/casadi/wiki/L_27g \n"
"\n"
"\n"
"\n"
">List of available options\n"
"\n"
"+---------------------+--------------+-------------------------------------+\n"
"|         Id          |     Type     |             Description             |\n"
"+=====================+==============+=====================================+\n"
"| N                   | OT_INT       | OCP horizon                         |\n"
"+---------------------+--------------+-------------------------------------+\n"
"| fatrop              | OT_DICT      | Options to be passed to fatrop      |\n"
"+---------------------+--------------+-------------------------------------+\n"
"| ng                  | OT_INTVECTOR | Number of non-dynamic constraints,  |\n"
"|                     |              | length N+1                          |\n"
"+---------------------+--------------+-------------------------------------+\n"
"| nu                  | OT_INTVECTOR | Number of controls, length N        |\n"
"+---------------------+--------------+-------------------------------------+\n"
"| nx                  | OT_INTVECTOR | Number of states, length N+1        |\n"
"+---------------------+--------------+-------------------------------------+\n"
"| structure_detection | OT_STRING    | NONE | auto | manual                |\n"
"+---------------------+--------------+-------------------------------------+\n"
"\n"
"\n"
"\n"
"\n"
;
/// \endcond
