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


#ifndef CASADI_INTERPOLANT_HPP
#define CASADI_INTERPOLANT_HPP

#include "function.hpp"

namespace casadi {


  /** \defgroup main_interpolant Title
      \par

   * An interpolant function for lookup table data
   *
   * \param[in] name label for the resulting Function
   * \param[in] solver name of the plugin
   * \param[in] grid collection of 1D grids whose outer product
   *            defines the full N-D rectangular grid
   * \param[in] values flattened vector of all values
   *            for all gridpoints
   *
   * Examples in 1D and 2D; the values of a 2D grid are flattened in column-major order.
   *
   * \snippetdoc interpolant.dox L_21p
   *
   *  ### General information
   *  @copydoc general_Interpolant
   *  \pluginssection{Interpolant}
   * \author Joel Andersson
   * \date 2016

      \identifier{21p} */

  /** \defgroup interpolant Title
  * @copydoc main_interpolant
  *  @{
  */

  /** \if EXPANDED
  * @copydoc main_interpolant
  * \endif
  */
  ///@{
  CASADI_EXPORT Function interpolant(const std::string& name,
                                     const std::string& solver,
                                     const std::vector<std::vector<double> >& grid,
                                     const std::vector<double>& values,
                                     const Dict& opts=Dict());
  /** \brief Parametric variant of interpolant
   * 
   * The resulting function will have an additional argument for the coefficients
   * 
   * By default, derivatives wrt the coefficients are not supported (zero).
   * Some interpolant plugins may support the `inline=true` which enables correct derivatives
   * 
   *
   \snippetdoc interpolant.dox L_1p3

      \identifier{1p3} */
  CASADI_EXPORT Function interpolant(const std::string& name,
                                     const std::string& solver,
                                     const std::vector<std::vector<double> >& grid,
                                     casadi_int m=1,
                                     const Dict& opts=Dict());
  ///@}

  /** \brief Parametric variant of interpolant
   * 
   * The resulting function will have additional arguments for the grid and coefficients
   *
   * By default, derivatives wrt the coefficients are not supported (zero).
   * Some interpolant plugins may support the `inline=true` which enables correct derivatives
   *
   \snippetdoc interpolant.dox L_1p4

      \identifier{1p4} */
  CASADI_EXPORT Function interpolant(const std::string& name,
                                     const std::string& solver,
                                     const std::vector<casadi_int>& grid_dims,
                                     casadi_int m=1,
                                     const Dict& opts=Dict());

  /** \brief Parametric variant of interpolant
   * 
   * The resulting function will have an additional argument for the grid
   * 
   * By default, derivatives wrt the coefficients are not supported (zero).
   * Some interpolant plugins may support the `inline=true` which enables correct derivatives

   \snippetdoc interpolant.dox L_1p5

      \identifier{1p5} */
  CASADI_EXPORT Function interpolant(const std::string& name,
                                     const std::string& solver,
                                     const std::vector<casadi_int>& grid_dims,
                                     const std::vector<double>& values,
                                     const Dict& opts=Dict());

  /// Check if a particular plugin is available
  CASADI_EXPORT bool has_interpolant(const std::string& name);

  /// Explicitly load a plugin dynamically
  CASADI_EXPORT void load_interpolant(const std::string& name);

  /// Get the documentation string for a plugin
  CASADI_EXPORT std::string doc_interpolant(const std::string& name);

  /** @} */

} // namespace casadi

#endif // CASADI_INTERPOLANT_HPP
