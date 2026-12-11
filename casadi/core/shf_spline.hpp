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

#ifndef CASADI_SHF_SPLINE_HPP
#define CASADI_SHF_SPLINE_HPP

#include "function.hpp"

namespace casadi {
  /** \brief Smooth Hat Function (SHF) spline with fixed table values
   *
   * Approximates the piecewise-linear interpolant of a look-up table by a
   * k-times continuously differentiable spline that coincides with the table
   * exactly outside epsilon-neighbourhoods of the interior grid points, and
   * converges to it as epsilon goes to zero. The coefficients are the table
   * values themselves; there is no fitting step.
   *
   * The resulting Function has inputs (x, eps) and one output of size m-by-1.
   * eps holds one absolute half-width per axis and must stay below half the
   * smallest grid spacing of the axis it applies to. Only x is differentiable.
   *
   * Example: a 1D table with kinks at 1 and 2, smoothed with k=2 and eps=0.2.
   * At 0.5 the spline equals the linear interpolant; at the kink in 1 it is
   * rounded off, and its derivative goes continuously from 1 to -1.
   *
   * \lang{python}
   * \doctest
   * >>> F = shf_spline("F", [[0, 1, 2, 3]], [0, 1, 0, 2], 2, 1)
   * >>> F
   * Function(F:(x,#eps)->(f) SHFSplineFunction)
   * >>> print(F(0.5, 0.2), F(1, 0.2))
   * 0.5 0.925
   * >>> x = MX.sym("x")
   * >>> dF = Function("dF", [x], [jacobian(F(x, 0.2), x)])
   * >>> print(dF(0.75), dF(0.9), dF(1), dF(1.25))
   * 1 0.6875 0 -1
   * \enddoctest
   * \endlang
   *
   * \lang{matlab}
   * \doctest
   * >> F = shf_spline('F', {[0 1 2 3]}, [0 1 0 2], 2, 1)
   * F:(x,#eps)->(f) SHFSplineFunction
   * >> disp([F(0.5, 0.2), F(1, 0.2)])
   * [[0.5, 0.925]]
   * >> x = MX.sym('x');
   * >> dF = Function('dF', {x}, {jacobian(F(x, 0.2), x)});
   * >> disp([dF(0.75), dF(0.9), dF(1), dF(1.25)])
   * [[1, 0.6875, 0, -1]]
   * \enddoctest
   * \endlang
   *
   * \lang{julia}
   * \doctest
   * julia> F = ca.shf_spline("F", [[0.0, 1, 2, 3]], [0.0, 1, 0, 2], 2, 1)
   * Function(F:(x,#eps)->(f) SHFSplineFunction)
   * julia> F(0.5, 0.2), F(1, 0.2)
   * (0.5, 0.925)
   * julia> x = ca.MX.sym("x");
   * julia> dF = ca.Function("dF", [x], [ca.jacobian(F(x, 0.2), x)]);
   * julia> dF(0.75), dF(0.9), dF(1), dF(1.25)
   * (1, 0.6875, 0, -1)
   * \enddoctest
   * \endlang
   *
   * \lang{java}
   * \doctest
   * jshell> Function F = ca.shf_spline("F", new double[][] {{0, 1, 2, 3}}, new double[] {0, 1, 0, 2}, 2, 1);
   * jshell> F
   * F:(x,#eps)->(f) SHFSplineFunction
   * jshell> List.of(F.invoke(0.5, 0.2), F.invoke(1, 0.2))
   * [0.5, 0.925]
   * jshell> MX x = MX.sym("x");
   * jshell> Function dF = ca.Function("dF", List.of(x), List.of(ca.jacobian((MX) F.invoke(x, 0.2), x)));
   * jshell> List.of(dF.invoke(0.75), dF.invoke(0.9), dF.invoke(1), dF.invoke(1.25))
   * [1, 0.6875, 0, -1]
   * \enddoctest
   * \endlang
   *
   * \lang{javascript}
   * \doctest
   * > const F = ca.shf_spline("F", [[0, 1, 2, 3]], [0, 1, 0, 2], 2, 1);
   * > F
   * F:(x,#eps)->(f) SHFSplineFunction
   * > [F(0.5, 0.2), F(1, 0.2)]
   * [ 0.5, 0.925 ]
   * > const x = ca.MX.sym("x");
   * > const dF = ca.Function("dF", [x], [ca.jacobian(F(x, 0.2), x)]);
   * > [dF(0.75), dF(0.9), dF(1), dF(1.25)]
   * [ 1, 0.6875, 0, -1 ]
   * \enddoctest
   * \endlang
   *
   * \lang{csharp}
   * \doctest
   * > var F = ca.shf_spline("F", new[] { new double[] { 0, 1, 2, 3 } }, new double[] { 0, 1, 0, 2 }, 2, 1);
   * > F
   * F:(x,#eps)->(f) SHFSplineFunction
   * > (F.eval<DM>(0.5, 0.2), F.eval<DM>(1, 0.2))
   * (0.5, 0.925)
   * > MX x = MX.sym("x");
   * > var dF = ca.Function("dF", new[] { x }, new[] { ca.jacobian(F.eval<MX>(x, 0.2), x) });
   * > (dF.eval<DM>(0.75), dF.eval<DM>(0.9), dF.eval<DM>(1), dF.eval<DM>(1.25))
   * (1, 0.6875, 0, -1)
   * \enddoctest
   * \endlang
   *
   * \lang{rust}
   * \doctest
   * let f = ca::shf_spline("F", vec![vec![0.0, 1.0, 2.0, 3.0]], vec![0.0, 1.0, 0.0, 2.0], 2, 1);
   * println!("{f}");
   * //> F:(x,#eps)->(f) SHFSplineFunction
   * let (a, b): (ca::DM, ca::DM) = (f.eval((0.5, 0.2)), f.eval((1, 0.2)));
   * println!("{a} {b}");
   * //> 0.5 0.925
   * let x = ca::MX::sym("x");
   * let fx: ca::MX = f.eval((&x, 0.2));
   * let df = ca::Function::new("dF", vec![&x], vec![ca::jacobian(&fx, &x)]);
   * let r: Vec<ca::DM> = [0.75, 0.9, 1.0, 1.25].iter().map(|&v| df.eval([v])).collect();
   * println!("{} {} {} {}", r[0], r[1], r[2], r[3]);
   * //> 1 0.6875 0 -1
   * \enddoctest
   * \endlang

      \identifier{2qr} */
  CASADI_EXPORT Function shf_spline(const std::string& name,
    const std::vector< std::vector<double> >& grid,
    const std::vector<double>& values,
    casadi_int k, casadi_int m,
    const Dict& opts=Dict());

  /** \brief Smooth Hat Function (SHF) spline with parametric table values
   *
   * Like shf_spline with fixed values, but the table values arrive as an
   * additional (non-differentiable) input: inputs are (x, C, eps).

      \identifier{2qs} */
  CASADI_EXPORT Function shf_spline(const std::string& name,
    const std::vector< std::vector<double> >& grid,
    casadi_int k, casadi_int m,
    const Dict& opts=Dict());

} // namespace casadi

#endif // CASADI_SHF_SPLINE_HPP
