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
   * \lang{python}
   * \doctest
   * >>> xgrid = np.linspace(1, 6, 6)
   * >>> V = [-1, -1, -2, -3, 0, 2]
   * >>> LUT = interpolant("LUT", "bspline", [xgrid], V)
   * >>> print(LUT(2.5))
   * -1.35
   * >>> xgrid = np.linspace(-5, 5, 11)
   * >>> ygrid = np.linspace(-4, 4, 9)
   * >>> X, Y = np.meshgrid(xgrid, ygrid, indexing="ij")
   * >>> R = np.sqrt(5*X**2 + Y**2) + 1
   * >>> V = np.sin(R)/R
   * >>> LUT = interpolant("LUT", "bspline", [xgrid, ygrid], V.ravel(order="F"))
   * >>> print(LUT([0.5, 1]))
   * 0.245507
   * \enddoctest
   * \endlang
   *
   * \lang{matlab}
   * \doctest
   * >> xgrid = 1:6;
   * >> V = [-1 -1 -2 -3 0 2];
   * >> LUT = interpolant('LUT', 'bspline', {xgrid}, V);
   * >> LUT(2.5)
   * -1.35
   * >> xgrid = -5:5;
   * >> ygrid = -4:4;
   * >> [X, Y] = ndgrid(xgrid, ygrid);
   * >> R = sqrt(5*X.^2 + Y.^2) + 1;
   * >> V = sin(R)./R;
   * >> LUT = interpolant('LUT', 'bspline', {xgrid, ygrid}, V(:));
   * >> LUT([0.5 1])
   * 0.245507
   * \enddoctest
   * \endlang
   *
   * \lang{julia}
   * \doctest
   * julia> xgrid = collect(1.0:6.0);
   * julia> V = [-1, -1, -2, -3, 0, 2];
   * julia> LUT = ca.interpolant("LUT", "bspline", [xgrid], V);
   * julia> LUT(2.5)
   * DM(-1.35)
   * julia> xgrid = collect(-5.0:5.0);
   * julia> ygrid = collect(-4.0:4.0);
   * julia> R = [sqrt(5x^2 + y^2) + 1 for x in xgrid, y in ygrid];
   * julia> V = sin.(R) ./ R;
   * julia> LUT = ca.interpolant("LUT", "bspline", [xgrid, ygrid], vec(V));
   * julia> LUT([0.5, 1])
   * DM(0.245507)
   * \enddoctest
   * \endlang
   *
   * \lang{java}
   * \doctest
   * jshell> double[] xgrid = {1, 2, 3, 4, 5, 6};
   * jshell> double[] V = {-1, -1, -2, -3, 0, 2};
   * jshell> import org.casadi.Function;
   * jshell> Function LUT = ca.interpolant("LUT", "bspline", new double[][] {xgrid}, V);
   * jshell> LUT.invoke(2.5)
   * -1.35
   * jshell> xgrid = new double[11]; for (int i = 0; i < 11; i++) xgrid[i] = i - 5;
   * jshell> double[] ygrid = new double[9]; for (int j = 0; j < 9; j++) ygrid[j] = j - 4;
   * jshell> V = new double[11 * 9];
   * jshell> for (int j = 0; j < 9; j++) {
   *    ...>   for (int i = 0; i < 11; i++) {
   *    ...>     double R = Math.sqrt(5 * xgrid[i] * xgrid[i] + ygrid[j] * ygrid[j]) + 1;
   *    ...>     V[i + 11 * j] = Math.sin(R) / R;
   *    ...>   }
   *    ...> }
   * jshell> LUT = ca.interpolant("LUT", "bspline", new double[][] {xgrid, ygrid}, V);
   * jshell> LUT.invoke(ca.DM(List.of(0.5, 1)))
   * 0.245507
   * \enddoctest
   * \endlang
   *
   * \lang{javascript}
   * \doctest
   * > const xgrid = [1, 2, 3, 4, 5, 6];
   * > const V = [-1, -1, -2, -3, 0, 2];
   * > const LUT = ca.interpolant("LUT", "bspline", [xgrid], V);
   * > LUT(2.5)
   * -1.35
   * > const xg = Array.from({length: 11}, (_, i) => i - 5), yg = Array.from({length: 9}, (_, j) => j - 4);
   * > const V2 = yg.flatMap(y => xg.map(x => {
   * ...   const R = Math.sqrt(5*x*x + y*y) + 1;
   * ...   return Math.sin(R)/R;
   * ... }));
   * > const LUT2 = ca.interpolant("LUT", "bspline", [xg, yg], V2);
   * > LUT2([0.5, 1])
   * 0.245507
   * \enddoctest
   * \endlang
   *
   * \lang{csharp}
   * \doctest
   * > double[] xgrid = { 1, 2, 3, 4, 5, 6 };
   * > double[] V = { -1, -1, -2, -3, 0, 2 };
   * > var LUT = ca.interpolant("LUT", "bspline", new[] { xgrid }, V);
   * > LUT.eval<DM>(2.5)
   * -1.35
   * > xgrid = Enumerable.Range(-5, 11).Select(i => (double)i).ToArray();
   * > double[] ygrid = Enumerable.Range(-4, 9).Select(j => (double)j).ToArray();
   * > V = ygrid.SelectMany(y => xgrid.Select(x => {
   * .   double R = Math.Sqrt(5*x*x + y*y) + 1;
   * .   return Math.Sin(R)/R;
   * . })).ToArray();
   * > LUT = ca.interpolant("LUT", "bspline", new[] { xgrid, ygrid }, V);
   * > LUT.eval<DM>(new double[] { 0.5, 1 })
   * 0.245507
   * \enddoctest
   * \endlang
   *
   * \lang{rust}
   * \doctest
   * let xgrid: Vec<f64> = (1..=6).map(|i| i as f64).collect();
   * let v = vec![-1.0, -1.0, -2.0, -3.0, 0.0, 2.0];
   * let lut = ca::interpolant("LUT", "bspline", vec![xgrid], v);
   * let r: ca::DM = lut.eval([2.5]);
   * println!("{r}");
   * //> -1.35
   * let xgrid: Vec<f64> = (-5..=5).map(|i| i as f64).collect();
   * let ygrid: Vec<f64> = (-4..=4).map(|j| j as f64).collect();
   * let v: Vec<f64> = ygrid.iter().flat_map(|y| xgrid.iter().map(move |x| {
   *     let r = (5.0 * x * x + y * y).sqrt() + 1.0;
   *     r.sin() / r
   * })).collect();
   * let lut = ca::interpolant("LUT", "bspline", vec![xgrid, ygrid], v);
   * let r: ca::DM = lut.eval([vec![0.5, 1.0]]);
   * println!("{r}");
   * //> 0.245507
   * \enddoctest
   * \endlang
   *
   *  \generalsection{Interpolant}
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
