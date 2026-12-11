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
      #include "mosek_interface.hpp"
      #include <string>

      const std::string casadi::MosekInterface::meta_doc=
      "\n"
"\n"
"\n"
"Interface to the MOSEK Optimizer for sparse Linear, Quadratic, \n"
"Mixed-Integer, Second-Order Cone and Semidefinite Programs. See https://www.mosek.com  for details and the MOSEK reference manual for the list of parameters\n"
" that may be passed via the ``mosek`` option dict (e.g. ``MSK_IPAR_LOG``, ``MSK_DPAR_INTPNT_QO_TOL_REL_GAP``).\n"
"\n"
"Extra doc: https://github.com/casadi/casadi/wiki/L_mosek \n"
"\n"
"\n"
">List of available options\n"
"\n"
"+-------------+---------+--------------------------------------------------+\n"
"|     Id      |  Type   |                   Description                    |\n"
"+=============+=========+==================================================+\n"
"| detect_socp | OT_BOOL | Pass psd constraints with the sparsity of soc()  |\n"
"|             |         | as second-order cones, verifying at runtime that |\n"
"|             |         | they have the values of soc() [true]. If false,  |\n"
"|             |         | or if any block lacks that sparsity, all blocks  |\n"
"|             |         | are passed as generic psd cones, which is slower |\n"
"|             |         | for second-order cones.                          |\n"
"+-------------+---------+--------------------------------------------------+\n"
"| mosek       | OT_DICT | Options to be passed to MOSEK. Each entry's key  |\n"
"|             |         | is the MOSEK parameter name (e.g.                |\n"
"|             |         | \"MSK_IPAR_LOG\",                                  |\n"
"|             |         | \"MSK_DPAR_INTPNT_QO_TOL_REL_GAP\"); the value's   |\n"
"|             |         | type must match the parameter's type (int        |\n"
"|             |         | parameters take int, dpar take double, spar take |\n"
"|             |         | string).                                         |\n"
"+-------------+---------+--------------------------------------------------+\n"
"\n"
"\n"
"\n"
"\n"
;
/// \endcond
