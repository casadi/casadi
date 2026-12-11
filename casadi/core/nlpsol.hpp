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



#ifndef CASADI_NLPSOL_HPP
#define CASADI_NLPSOL_HPP

#include "function.hpp"

namespace casadi {

  /** \defgroup main_nlpsol Title
      \par

      Create an NLP solver

      Returns a Function that solves the parametric nonlinear program (NLP)
      \verbatim

      min          F(x, p)
      x

      subject to
      LBX <=   x    <= UBX
      LBG <= G(x, p) <= UBG
      p  == P

      nx: number of decision variables
      ng: number of constraints
      np: number of parameters

      \endverbatim

      The problem is given as a dictionary with fields "x" (decision variables, a dense vector),
      "f" (scalar objective), and optionally "p" (parameters, dense vector) and "g" (constraint
      expression, dense vector). All entries must be of one symbolic type (SX or MX). A missing "f"
      is taken as 0 and a missing "g" as an empty vector; any other field name is an error, as is a
      symbol in "f" or "g" that is not part of "x" or "p". The problem can also be given as a
      Function with inputs "x", "p" and outputs "f", "g" (for instance one created with external),
      as the name of a shared library or a ".c" file (compiled on the fly with clang) containing
      such a function named "nlp", as an Importer, or as an NlpBuilder (an .nl file).

      The returned Function has inputs x0, p, lbx, ubx, lbg, ubg, lam_x0, lam_g0 (see nlpsol_in)
      and outputs x, f, g, lam_x, lam_g, lam_p (see nlpsol_out). Call it with keyword arguments
      (returns a dictionary) or positionally with all 8 inputs (returns a tuple). Omitted inputs
      take their defaults: -inf for lbx and lbg, +inf for ubx and ubg, 0 otherwise (see
      nlpsol_default_in). A scalar passed for a vector input is broadcast to every entry. An input
      with lb > ub, lb = +inf or ub = -inf raises an "Ill-posed problem" error.

      Multiplier convention: lam_x and lam_g are the Lagrange multipliers of the bound constraints
      on x and g; a multiplier is negative when the lower bound is active and positive when the
      upper bound is active, such that grad_x f + jac_x(g)' lam_g + lam_x = 0 at the solution.
      lam_p is the multiplier of p == P, i.e. minus the gradient of the optimal objective with
      respect to p. lam_x0 and lam_g0 are only used by solvers that support warm starts.

      When the solver does not converge, the result still holds the last iterate and
      stats() reports "success" False and the plugin-specific "return_status"; with option
      "error_on_fail" True an exception is raised instead (default False for nlpsol).

      Options common to all plugins (the plugin options follow in the tables below):
      - "expand": convert an MX problem to SX before creating the derivative functions
        (default false). Usually faster evaluation; fails on nodes without SX support.
      - "print_time": print a timing table after each call (default true for nlpsol).
      - "error_on_fail": raise on an unsuccessful solve (default false).
      - "calc_lam_x", "calc_lam_p", "calc_f", "calc_g": recompute lam_x (from the stationarity
        condition), lam_p, f and g in the base class from the solution returned by the plugin
        (defaults false, true, false, false). "calc_multipliers" sets calc_lam_x and calc_lam_p.
      - "bound_consistency": after the solve, clip x and g to their bounds and set each multiplier
        to the sign of its active bound, or 0 when both bounds are infinite (default false).
      - "discrete": list of nx booleans marking integer variables; requires a plugin with integer
        support, otherwise an error at construction.
      - "equality": list of ng booleans hinting which constraints have equal bounds.
      - "warn_initial_bounds": warn when x0 violates lbx or ubx (default false).
      - "iteration_callback": a Function (typically a Callback) with the nlpsol output scheme as
        inputs, called every "iteration_callback_step" iterations with the current iterate.
      - "detect_simple_bounds": move entries of g that are bounds on a single variable into the
        simple bounds lbx/ubx (default false).
      - "verbose", "monitor", "show_eval_warnings", "common_options", "specific_options": control
        diagnostics and the options of the generated derivative functions.

      Plugin options are passed in a nested dictionary under the plugin name (e.g.
      {"ipopt": {"print_level": 0}}) or dotted ("ipopt.print_level"). The call to the returned
      Function can be embedded in an MX expression and differentiated: the sensitivities of the
      primal-dual solution with respect to any input follow from the KKT conditions.

      \snippetdoc nlpsol.dox L_21q

      \generalsection{Nlpsol}
      \pluginssection{Nlpsol}

      \author Joel Andersson
      \date 2011-2015

      \identifier{21q} */

  /** \defgroup nlpsol Title
  * @copydoc main_nlpsol
  *  @{
  */

  /** \if EXPANDED
  * @copydoc main_nlpsol
  * \endif
  */
  ///@{
  CASADI_EXPORT Function nlpsol(const std::string& name, const std::string& solver,
                                const SXDict& nlp, const Dict& opts=Dict());
  CASADI_EXPORT Function nlpsol(const std::string& name, const std::string& solver,
                                const MXDict& nlp, const Dict& opts=Dict());
  CASADI_EXPORT Function nlpsol(const std::string& name, const std::string& solver,
                                const std::string& fname, const Dict& opts=Dict());
  CASADI_EXPORT Function nlpsol(const std::string& name, const std::string& solver,
                                const Importer& compiler, const Dict& opts=Dict());
  CASADI_EXPORT Function nlpsol(const std::string& name, const std::string& solver,
                                const NlpBuilder& nl, const Dict& opts=Dict());
  CASADI_EXPORT Function nlpsol(const std::string& name, const std::string& solver,
                                const Function& nlp, const Dict& opts=Dict());
  ///@}

  /** \brief Get the input scheme of NLP solvers

      Returns the names of the 8 inputs of a Function created by nlpsol, in order:
      x0, p, lbx, ubx, lbg, ubg, lam_x0, lam_g0.

  * \if EXPANDED
  * @copydoc scheme_NlpsolInput
  * \endif

      \lang{python}
      \doctest
      >>> nlpsol_in()
      ['x0', 'p', 'lbx', 'ubx', 'lbg', 'ubg', 'lam_x0', 'lam_g0']
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> nlpsol_in()
      x0
      p
      lbx
      ubx
      lbg
      ubg
      lam_x0
      lam_g0
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> ca.nlpsol_in()
      8-element Vector{String}:
       "x0"
       "p"
       "lbx"
       "ubx"
       "lbg"
       "ubg"
       "lam_x0"
       "lam_g0"
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> ca.nlpsol_in()
      [x0, p, lbx, ubx, lbg, ubg, lam_x0, lam_g0]
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > ca.nlpsol_in()
      [
        'x0',     'p',
        'lbx',    'ubx',
        'lbg',    'ubg',
        'lam_x0', 'lam_g0'
      ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > ca.nlpsol_in()
      ["x0", "p", "lbx", "ubx", "lbg", "ubg", "lam_x0", "lam_g0"]
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      println!("{:?}", ca::nlpsol_in());
      //> ["x0", "p", "lbx", "ubx", "lbg", "ubg", "lam_x0", "lam_g0"]
      \enddoctest
      \endlang

      \sa nlpsol_out, nlpsol_n_in, nlpsol_default_in

      \identifier{1sy} */
  CASADI_EXPORT std::vector<std::string> nlpsol_in();

  /** \brief Get the output scheme of NLP solvers

      Returns the names of the 6 outputs of a Function created by nlpsol, in order:
      x, f, g, lam_x, lam_g, lam_p.

  * \if EXPANDED
  * @copydoc scheme_NlpsolOutput
  * \endif

      \lang{python}
      \doctest
      >>> nlpsol_out()
      ['x', 'f', 'g', 'lam_x', 'lam_g', 'lam_p']
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> nlpsol_out()
      x
      f
      g
      lam_x
      lam_g
      lam_p
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> ca.nlpsol_out()
      6-element Vector{String}:
       "x"
       "f"
       "g"
       "lam_x"
       "lam_g"
       "lam_p"
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> ca.nlpsol_out()
      [x, f, g, lam_x, lam_g, lam_p]
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > ca.nlpsol_out()
      [ 'x', 'f', 'g', 'lam_x', 'lam_g', 'lam_p' ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > ca.nlpsol_out()
      ["x", "f", "g", "lam_x", "lam_g", "lam_p"]
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      println!("{:?}", ca::nlpsol_out());
      //> ["x", "f", "g", "lam_x", "lam_g", "lam_p"]
      \enddoctest
      \endlang

      \sa nlpsol_in, nlpsol_n_out

      \identifier{1sz} */
  CASADI_EXPORT std::vector<std::string> nlpsol_out();

  /** \brief Get the name of an NLP solver input by index

      \param ind Index in 0..nlpsol_n_in()-1; any other value gives an empty string

  * \if EXPANDED
  * @copydoc scheme_NlpsolInput
  * \endif

      \lang{python}
      \doctest
      >>> nlpsol_in(0), nlpsol_in(7), repr(nlpsol_in(8))
      ('x0', 'lam_g0', "''")
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> nlpsol_in(0), nlpsol_in(7), isempty(nlpsol_in(8))
      x0
      lam_g0
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> ca.nlpsol_in(0), ca.nlpsol_in(7), ca.nlpsol_in(8)
      ("x0", "lam_g0", "")
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> ca.nlpsol_in(0)
      "x0"
      jshell> ca.nlpsol_in(7)
      "lam_g0"
      jshell> ca.nlpsol_in(8)
      ""
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > [ca.nlpsol_in(0), ca.nlpsol_in(7), ca.nlpsol_in(8)]
      [ 'x0', 'lam_g0', '' ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > (ca.nlpsol_in(0), ca.nlpsol_in(7), ca.nlpsol_in(8))
      ("x0", "lam_g0", "")
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      println!("{:?}", (ca::nlpsol_in_at(0), ca::nlpsol_in_at(7), ca::nlpsol_in_at(8)));
      //> ("x0", "lam_g0", "")
      \enddoctest
      \endlang

      \identifier{1t0} */
  CASADI_EXPORT std::string nlpsol_in(casadi_int ind);

  /** \brief Get the name of an NLP solver output by index

      \param ind Index in 0..nlpsol_n_out()-1; any other value gives an empty string

  * \if EXPANDED
  * @copydoc scheme_NlpsolOutput
  * \endif

      \lang{python}
      \doctest
      >>> nlpsol_out(0), nlpsol_out(5), repr(nlpsol_out(6))
      ('x', 'lam_p', "''")
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> nlpsol_out(0), nlpsol_out(5), isempty(nlpsol_out(6))
      x
      lam_p
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> ca.nlpsol_out(0), ca.nlpsol_out(5), ca.nlpsol_out(6)
      ("x", "lam_p", "")
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> ca.nlpsol_out(0)
      "x"
      jshell> ca.nlpsol_out(5)
      "lam_p"
      jshell> ca.nlpsol_out(6)
      ""
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > [ca.nlpsol_out(0), ca.nlpsol_out(5), ca.nlpsol_out(6)]
      [ 'x', 'lam_p', '' ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > (ca.nlpsol_out(0), ca.nlpsol_out(5), ca.nlpsol_out(6))
      ("x", "lam_p", "")
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      println!("{:?}", (ca::nlpsol_out_at(0), ca::nlpsol_out_at(5), ca::nlpsol_out_at(6)));
      //> ("x", "lam_p", "")
      \enddoctest
      \endlang

      \identifier{1t1} */
  CASADI_EXPORT std::string nlpsol_out(casadi_int ind);

  /** \brief Number of NLP solver inputs

      \snippetdoc nlpsol.dox L_1t2

      \identifier{1t2} */
  CASADI_EXPORT casadi_int nlpsol_n_in();

  /** \brief Number of NLP solver outputs

      \snippetdoc nlpsol.dox L_1t3

      \identifier{1t3} */
  CASADI_EXPORT casadi_int nlpsol_n_out();

  ///@{
  /** \brief Default value of an NLP solver input

      The value used for an input that is not passed when calling an NLP solver Function:
      -inf for lbx and lbg, +inf for ubx and ubg, 0 for x0, p, lam_x0 and lam_g0.

      \param ind Input index as in nlpsol_in; without argument, the list of all 8 defaults

      \snippetdoc nlpsol.dox L_1t4

      \identifier{1t4} */
  CASADI_EXPORT double nlpsol_default_in(casadi_int ind);
  CASADI_EXPORT std::vector<double> nlpsol_default_in();
  ///@}

  /** \brief Get all options of an NLP solver plugin

      Returns the names of the plugin-specific options only; the options shared by all plugins
      (e.g. "print_time", "calc_lam_x") are not included. Raises an error for an unknown plugin.

      \snippetdoc nlpsol.dox L_1t5

      \sa nlpsol_option_type, nlpsol_option_info

      \identifier{1t5} */
  CASADI_EXPORT std::vector<std::string> nlpsol_options(const std::string& name);

  /** \brief Get the type of an option of an NLP solver plugin

      \param name Plugin name
      \param op Option name; an unknown option raises an error
      \return Type name such as "OT_INT", "OT_BOOL", "OT_DICT"

      \snippetdoc nlpsol.dox L_1t6

      \identifier{1t6} */
  CASADI_EXPORT std::string nlpsol_option_type(const std::string& name, const std::string& op);

  /** \brief Get the documentation string of an option of an NLP solver plugin

      \param name Plugin name
      \param op Option name; an unknown option raises an error

      \snippetdoc nlpsol.dox L_1t7

      \identifier{1t7} */
  CASADI_EXPORT std::string nlpsol_option_info(const std::string& name, const std::string& op);

  /** \brief Check if an NLP solver plugin is available

      Tries to load the plugin \p name if it is not loaded yet; false when it is not found.

      \snippetdoc nlpsol.dox L_2pb

      \identifier{2pb} */
  CASADI_EXPORT bool has_nlpsol(const std::string& name);

  /** \brief Explicitly load an NLP solver plugin

      Normally plugins are loaded on first use; this raises an error when the plugin cannot be
      found.

      \snippetdoc nlpsol.dox L_2pc

      \identifier{2pc} */
  CASADI_EXPORT void load_nlpsol(const std::string& name);

  /** \brief Get the documentation string of an NLP solver plugin

      The text includes the plugin-specific option table.

      \snippetdoc nlpsol.dox L_2pd

      \identifier{2pd} */
  CASADI_EXPORT std::string doc_nlpsol(const std::string& name);

  /** @} */

#ifndef SWIG
/// Input arguments of an NLP function
enum NLPInput {
  /// Decision variable
  NL_X,
  /// Fixed parameter
  NL_P,
  /// Number of NLP inputs
  NL_NUM_IN
};

/// Shortname for onput arguments of an NLP function
const std::vector<std::string> NL_INPUTS = {"x", "p"};

/// Output arguments of an NLP function
enum NLPOutput {
  /// Objective function
  NL_F,
  /// Constraint function
  NL_G,
  /// Number of NLP outputs
  NL_NUM_OUT
};

/// Shortname for output arguments of an NLP function
const std::vector<std::string> NL_OUTPUTS = {"f", "g"};

/// Input arguments of an NLP Solver
enum NlpsolInput {
  /// Decision variables, initial guess (nx x 1), default 0
  NLPSOL_X0,
  /// Value of fixed parameters (np x 1), default 0
  NLPSOL_P,
  /// Decision variables lower bound (nx x 1), default -inf
  NLPSOL_LBX,
  /// Decision variables upper bound (nx x 1), default +inf
  NLPSOL_UBX,
  /// Constraints lower bound (ng x 1), default -inf
  NLPSOL_LBG,
  /// Constraints upper bound (ng x 1), default +inf
  NLPSOL_UBG,
  /// Lagrange multipliers for bounds on X, initial guess (nx x 1), default 0
  NLPSOL_LAM_X0,
  /// Lagrange multipliers for bounds on G, initial guess (ng x 1), default 0
  NLPSOL_LAM_G0,
  NLPSOL_NUM_IN
};

/// Output arguments of an NLP Solver
enum NlpsolOutput {
  /// Decision variables at the optimal solution (nx x 1)
  NLPSOL_X,
  /// Cost function value at the optimal solution (1 x 1)
  NLPSOL_F,
  /// Constraints function at the optimal solution (ng x 1)
  NLPSOL_G,
  /// Lagrange multipliers for bounds on X at the solution (nx x 1); negative for an active
  /// lower bound, positive for an active upper bound
  NLPSOL_LAM_X,
  /// Lagrange multipliers for bounds on G at the solution (ng x 1); same sign convention
  NLPSOL_LAM_G,
  /// Lagrange multipliers for p == P at the solution (np x 1): minus the gradient of the
  /// optimal cost with respect to p
  NLPSOL_LAM_P,
  NLPSOL_NUM_OUT
};
#endif // SWIG

} // namespace casadi

#endif // CASADI_NLPSOL_HPP
