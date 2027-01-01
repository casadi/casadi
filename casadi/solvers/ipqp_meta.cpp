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
      #include "ipqp.hpp"
      #include <string>

      const std::string casadi::Ipqp::meta_doc=
      "\n"
"\n"
"\n"
"Solves QPs using a Mehrotra predictor-corrector interior point method\n"
"\n"
"Extra doc: https://github.com/casadi/casadi/wiki/L_23c \n"
"\n"
"\n"
">List of available options\n"
"\n"
"+-----------------------+-----------+--------------------------------------+\n"
"|          Id           |   Type    |             Description              |\n"
"+=======================+===========+======================================+\n"
"| co_tol                | OT_DOUBLE | Complementarity tolerance [1e-8].    |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| constr_viol_tol       | OT_DOUBLE | Constraint violation tolerance       |\n"
"|                       |           | [1e-8]. Alias for pr_tol.            |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| du_tol                | OT_DOUBLE | Dual tolerance [1e-8].               |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| dual_inf_tol          | OT_DOUBLE | Dual feasibility violation tolerance |\n"
"|                       |           | [1e-8]. Alias for du_tol.            |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| linear_solver         | OT_STRING | A custom linear solver creator       |\n"
"|                       |           | function [default: ldl]              |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| linear_solver_options | OT_DICT   | Options to be passed to the linear   |\n"
"|                       |           | solver                               |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| max_iter              | OT_INT    | Maximum number of iterations [1000]. |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| min_lam               | OT_DOUBLE | Smallest multiplier treated as       |\n"
"|                       |           | inactive for the initial active set  |\n"
"|                       |           | [0].                                 |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| mu_tol                | OT_DOUBLE | Relative complementarity tolerance   |\n"
"|                       |           | [1e-8].                              |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| pr_tol                | OT_DOUBLE | Primal tolerance [1e-8].             |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| print_header          | OT_BOOL   | Print header [true].                 |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| print_info            | OT_BOOL   | Print info [true].                   |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"| print_iter            | OT_BOOL   | Print iterations [true].             |\n"
"+-----------------------+-----------+--------------------------------------+\n"
"\n"
"\n"
"\n"
"\n"
;
/// \endcond
