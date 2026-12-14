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


#ifndef CASADI_CONIC_HPP
#define CASADI_CONIC_HPP

#include "function.hpp"

namespace casadi {

  /** \defgroup main_conic Title
      \par

      Create a QP solver

      Returns a Function that solves the convex quadratic program (QP)

      \verbatim
      min          1/2 x' H x + g' x
      x

      subject to
      LBA <= A x <= UBA
      LBX <= x   <= UBX

      resize(Q x, np, np) + P >= 0 (psd)

      with :
      H sparse (n x n) positive definite
      g dense  (n x 1)
      A sparse (nc x n)
      Q sparse symmetric (np^2 x n)
      P sparse symmetric (np x nq)

      n: number of decision variables (x)
      nc: number of constraints (A)
      nq: shape of psd constraint matrix

      \endverbatim

      Whether an indefinite H is detected depends on the plugin: some raise an error, others
      return a stationary point. Second-order cone constraints can be added as psd constraints
      through the helper function soc: || x ||_2 <= y is equivalent to soc(x, y) being psd, with
      soc(x, y) = [y*I x; x' y] (Schur complement). Only some plugins support psd constraints.

      conic is the low-level form: the problem is given by the sparsity patterns of "h" and "a"
      (and optionally "q", "p"), and the numerical values are passed at every call. At least one
      of "h" and "a" is needed; a missing "h" means a linear objective (LP) and a missing "a" means
      no linear constraints. "h" must have a square, symmetric sparsity pattern. Inputs are h, g,
      a, lba, uba, lbx, ubx, x0, lam_x0, lam_a0, q, p (see conic_in); outputs are x, cost, lam_a,
      lam_x (see conic_out). Omitted inputs default to -inf (lba, lbx), +inf (uba, ubx) or 0.

      qpsol is the symbolic form: a dictionary with fields "x" (dense vector), "f" (scalar),
      optionally "p" (parameters) and "g" (dense vector), as for nlpsol. The matrices H, g, A and
      the constant terms are obtained by symbolic differentiation and evaluated at every call at
      x0 and p; "f" must be quadratic and "g" linear in "x", this is NOT checked: other
      expressions are silently replaced by their second order (f) or first order (g) expansion
      around x0. The returned Function has the nlpsol input and output scheme (x0, p, lbx, ubx,
      lbg, ubg, lam_x0, lam_g0 -> x, f, g, lam_x, lam_g, lam_p); lam_p is always NaN.

      Multiplier convention as for nlpsol: a multiplier is negative when the lower bound is
      active and positive when the upper bound is active, such that H x + g + A' lam_a + lam_x = 0.

      To silence a solver, set "print_time" False plus the plugin's own options, e.g.
      {"print_iter": False, "print_header": False, "print_info": False} for qrqp or
      {"printLevel": "none"} for qpoases (its copyright notice is printed regardless).

      Options common to all plugins ("error_on_fail" defaults to true for QP solvers, so a failed
      solve raises; with false the plugin result is returned and stats() reports "success"):
      - "discrete": list of n booleans marking integer variables; needs a plugin with integer
        support (e.g. cplex, gurobi, highs), otherwise an error at construction.
      - "equality": list of nc booleans hinting which linear constraints have equal bounds.
      - "print_problem": print the numerical problem data at every call (default false).
      - "print_time": print a timing table after each call (default false).
      - "expand" (qpsol only): convert an MX problem to SX (default false).
      - "sens_min_lam", "sens_linsol", "sens_linsol_options": used when differentiating the
        solver Function (a call embedded in an MX expression): a bound is treated as active when
        its multiplier exceeds "sens_min_lam" in magnitude (default 0) and the KKT system is
        solved with linear solver "sens_linsol" (default "qr").
      The plugin options follow in the tables below.

      \snippetdoc conic.dox L_21n

      \generalsection{Conic}
      \pluginssection{Conic}

      \author Joel Andersson
      \date 2011-2015

      \identifier{21n} */

  /** \defgroup conic Title
  * @copydoc main_conic
  *  @{
  */

  /** \if EXPANDED
  * @copydoc main_conic
  * \endif
  */
  ///@{
  CASADI_EXPORT Function conic(const std::string& name, const std::string& solver,
                               const SpDict& qp, const Dict& opts=Dict());
  CASADI_EXPORT Function qpsol(const std::string& name, const std::string& solver,
                               const SXDict& qp, const Dict& opts=Dict());
  CASADI_EXPORT Function qpsol(const std::string& name, const std::string& solver,
                               const MXDict& qp, const Dict& opts=Dict());
  ///@}

  /** \brief Get the input scheme of QP solvers

      Returns the names of the 12 inputs of a Function created by conic, in order:
      h, g, a, lba, uba, lbx, ubx, x0, lam_x0, lam_a0, q, p. A Function created by qpsol
      uses the nlpsol scheme instead.

      \snippetdoc conic.dox L_1ee

      \sa conic_out, conic_n_in, nlpsol_in

      \identifier{1ee} */
  CASADI_EXPORT std::vector<std::string> conic_in();

  /** \brief Get the output scheme of QP solvers

      Returns the names of the 4 outputs of a Function created by conic, in order:
      x, cost, lam_a, lam_x.

      \snippetdoc conic.dox L_1ef

      \sa conic_in, conic_n_out

      \identifier{1ef} */
  CASADI_EXPORT std::vector<std::string> conic_out();

  /** \brief Get the name of a QP solver input by index

      \param ind Index in 0..conic_n_in()-1; any other value gives an empty string

      \snippetdoc conic.dox L_1eg

      \identifier{1eg} */
  CASADI_EXPORT std::string conic_in(casadi_int ind);

  /** \brief Get the name of a QP solver output by index

      \param ind Index in 0..conic_n_out()-1; any other value gives an empty string

      \snippetdoc conic.dox L_1eh

      \identifier{1eh} */
  CASADI_EXPORT std::string conic_out(casadi_int ind);

  /** \brief Get the number of QP solver inputs

      \snippetdoc conic.dox L_1ei

      \identifier{1ei} */
  CASADI_EXPORT casadi_int conic_n_in();

  /** \brief Get the number of QP solver outputs

      \snippetdoc conic.dox L_1ej

      \identifier{1ej} */
  CASADI_EXPORT casadi_int conic_n_out();

  /** \brief Get all options of a QP solver plugin

      Returns the names of the plugin-specific options only; the options shared by all plugins
      (e.g. "print_time", "discrete") are not included. Raises an error for an unknown plugin.

      \snippetdoc conic.dox L_1ek

      \sa conic_option_type, conic_option_info

      \identifier{1ek} */
  CASADI_EXPORT std::vector<std::string> conic_options(const std::string& name);

  /** \brief Get the type of an option of a QP solver plugin

      \param name Plugin name
      \param op Option name; an unknown option raises an error
      \return Type name such as "OT_INT", "OT_BOOL", "OT_STRING"

      \snippetdoc conic.dox L_1el

      \identifier{1el} */
  CASADI_EXPORT std::string conic_option_type(const std::string& name, const std::string& op);

  /** \brief Get the documentation string of an option of a QP solver plugin

      \param name Plugin name
      \param op Option name; an unknown option raises an error

      \snippetdoc conic.dox L_1em

      \identifier{1em} */
  CASADI_EXPORT std::string conic_option_info(const std::string& name, const std::string& op);

  /** \brief Check if a QP solver plugin is available

      Tries to load the plugin \p name if it is not loaded yet; false when it is not found.

      \snippetdoc conic.dox L_2od

      \identifier{2od} */
  CASADI_EXPORT bool has_conic(const std::string& name);

  /** \brief Explicitly load a QP solver plugin

      Normally plugins are loaded on first use; this raises an error when the plugin cannot be
      found.

      \snippetdoc conic.dox L_2oe

      \identifier{2oe} */
  CASADI_EXPORT void load_conic(const std::string& name);

  /** \brief Get the documentation string of a QP solver plugin

      The text includes the plugin-specific option table.

      \snippetdoc conic.dox L_2of

      \identifier{2of} */
  CASADI_EXPORT std::string doc_conic(const std::string& name);

  /** \brief Generate native code in the interfaced language for debugging

      Writes a standalone problem description in the solver's own language (e.g. a script for
      the solver's native API) for a Function created by conic. Only some plugins implement
      this; the others raise an error.

      \param f Function created by conic (not qpsol)
      \param filename Output file name

      \snippetdoc conic.dox L_2og

      \identifier{2og} */
  CASADI_EXPORT void conic_debug(const Function& f, const std::string &filename);

  /** \brief Generate native code in the interfaced language for debugging, to a stream

  \snippetdoc conic.dox L_2oh

      \identifier{2oh} */
  CASADI_EXPORT void conic_debug(const Function& f, std::ostream &file);

  /** @} */

#ifndef SWIG
/// Input arguments of a QP problem
enum ConicInput {
  /// The square matrix H: sparse, (n x n). Only the lower triangular part is actually used.
  /// The matrix is assumed to be symmetrical.
  CONIC_H,
  /// The vector g: dense,  (n x 1)
  CONIC_G,
  /// The matrix A: sparse, (nc x n) - product with x must be dense.
  CONIC_A,
  /// dense, (nc x 1), default -inf
  CONIC_LBA,
  /// dense, (nc x 1), default +inf
  CONIC_UBA,
  /// dense, (n x 1), default -inf
  CONIC_LBX,
  /// dense, (n x 1), default +inf
  CONIC_UBX,
  /// dense, (n x 1), initial guess, default 0
  CONIC_X0,
  /// dense, (n x 1), initial guess for the multipliers of the simple bounds, default 0
  CONIC_LAM_X0,
  /// dense, (nc x 1), initial guess for the multipliers of the linear constraints, default 0
  CONIC_LAM_A0,
  /// The matrix Q: sparse symmetric, (np^2 x n)
  CONIC_Q,
  /// The matrix P: sparse symmetric, (np x np)
  CONIC_P,
  CONIC_NUM_IN};

/// Output arguments of an QP Solver
enum ConicOutput {
  /// The primal solution
  CONIC_X,
  /// The optimal cost
  CONIC_COST,
  /// The dual solution corresponding to linear bounds; negative for an active lower bound,
  /// positive for an active upper bound
  CONIC_LAM_A,
  /// The dual solution corresponding to simple bounds; same sign convention
  CONIC_LAM_X,
  CONIC_NUM_OUT};
#endif // SWIG

} // namespace casadi

#endif // CASADI_CONIC_HPP
