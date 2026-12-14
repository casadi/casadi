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


#ifndef CASADI_ONNX_FUNCTION_HPP
#define CASADI_ONNX_FUNCTION_HPP

#include "function.hpp"

namespace casadi {

  /** \defgroup main_onnx Title
      \par

      Black-box numerical evaluation of an ONNX model.

      A model is evaluated by a runtime backend (e.g. ONNX Runtime) selected by name; the
      graph internals are opaque to CasADi. Construct one through the GraphBuilder facade.

      \snippetdoc onnx_function.dox L_2j7

      Unless is_diff_in is supplied, forward seed inputs or adjoint outputs determine
      differentiability. Embedded signatures take precedence over sibling files.
      Without derivative signatures, all inputs are differentiable by default.

      These free functions query and manage the runtime backend plugin registry.

      \identifier{2j7} */

  ///@{
  /** \brief Check if a given ONNX runtime backend is available

  \snippetdoc onnx_function.dox L_2j8

      \identifier{2j8} */
  CASADI_EXPORT bool has_onnxbackend(const std::string& solver);

  /** \brief Load an ONNX runtime backend

  \snippetdoc onnx_function.dox L_2j9

      \identifier{2j9} */
  CASADI_EXPORT void load_onnxbackend(const std::string& solver);

  /** \brief List available ONNX runtime backends

  \snippetdoc onnx_function.dox L_2ja

      \identifier{2ja} */
  CASADI_EXPORT std::vector<std::string> onnxbackend_solvers();

  /** \brief Get documentation for an ONNX runtime backend

  \snippetdoc onnx_function.dox L_2jb

      \identifier{2jb} */
  CASADI_EXPORT std::string onnxbackend_doc(const std::string& solver);
  ///@}

} // namespace casadi

#endif // CASADI_ONNX_FUNCTION_HPP
