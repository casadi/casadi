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


#ifndef CASADI_INTEGRATOR_HPP
#define CASADI_INTEGRATOR_HPP

#include "function.hpp"
#include "linsol.hpp"
#include "rootfinder.hpp"
#include "casadi_enum.hpp"

namespace casadi {

  /** \defgroup main_integrator Title
      \par

      Create an ODE/DAE integrator
      Solves an initial value problem (IVP) coupled to a terminal value problem
      with differential equation given as an implicit ODE coupled to an algebraic
      equation and a set of quadratures:

      \verbatim
      Initial conditions at t=t0
      x(t0)  = x0
      q(t0)  = 0

      Forward integration from t=t0 to t=tf
      der(x) = fx(x, z, p, u, t)                  Forward ODE
      0 = fz(x, z, p, u, t)                  Forward algebraic equations
      der(q) = fq(x, z, p, u, t)                  Forward quadratures

      Terminal conditions at t=tf
      rx(tf)  = rx0
      rq(tf)  = 0

      Backward integration from t=tf to t=t0
      der(rx) = gx(rx, rz, rp, x, z, p, t)        Backward ODE
      0 = gz(rx, rz, rp, x, z, p, t)        Backward algebraic equations
      der(rq) = gq(rx, rz, rp, x, z, p, t)        Backward quadratures

      where we assume that both the forward and backwards integrations are index-1
      (i.e. dfz/dz, dgz/drz are invertible) and furthermore that
      gx, gz and gq have a linear dependency on rx, rz and rp.

      \endverbatim

      The DAE is given as a dictionary with the fields "x" (differential state), "ode"
      (its right-hand side, same size as "x") and optionally "t" (time, scalar), "z" (algebraic
      variables) with "alg" (residual, same size as "z"), "p" (parameters), "u" (controls, piecewise
      constant on the output grid), "quad" (quadrature right-hand side) and "zero" (event
      indicators, experimental). Every entry must be a dense vector; row vectors are flattened
      to columns. Any other field name is an error, as is a symbol in an output that is not an
      input. The DAE can also be given as a Function with the full input scheme t, x, z, p, u
      and output scheme ode, alg, quad, zero (see dyn_in and dyn_out), empty where unused.
      The pure ODE integrators (cvodes, rk, erk, rosenbrock) reject a problem with "z".

      Time grid: integrator(name, solver, dae, opts) integrates from t0 = 0 to tf = 1;
      integrator(name, solver, dae, t0, tf, opts) to a single output time tf; and
      integrator(name, solver, dae, t0, tout, opts) returns the solution at every time in the
      list \p tout. The grid must be increasing but need not contain t0; including it gives the
      initial state as the first output column. t0 > tf integrates backwards in time. The legacy
      options "t0", "tf", "grid" and "output_t0" are deprecated and emit a warning.

      The returned Function has inputs x0, z0, p, u, adj_xf, adj_zf, adj_qf (see integrator_in)
      and outputs xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u (see integrator_out). With N output
      times, x0, z0 and p are column vectors, u has one column per output time (the control on
      the interval ending at that time; a single column is broadcast), and xf, zf, qf have one
      column per output time. z0 is the initial guess for the algebraic variables; it must be
      consistent for the Sundials solvers to converge. Omitted inputs are zero. The adj_* inputs
      and outputs are empty unless option "nadj" is positive: then adj_xf, adj_zf and adj_qf
      take one adjoint seed per output time and adj_x0, adj_p and adj_u return the corresponding
      adjoint sensitivities, i.e. adj_x0 is the gradient of sum(adj_xf .* xf) + sum(adj_qf .* qf)
      with respect to x0. Option "nfwd" adds, in the same way, forward sensitivity columns to
      every input and output. Without these options derivatives are obtained by embedding the
      call in an MX expression and differentiating (sensitivity equations are created on demand).

      Options common to all plugins (the plugin options follow in the tables below):
      - "nfwd", "nadj": number of forward and adjoint sensitivity directions built into the
        Function (default 0).
      - "expand": convert an MX DAE to SX before creating derivative functions (default false).
      - "print_stats": print integrator statistics after each call; stats() returns them.
      - "transition", "max_event_iter", "max_events", "event_tol": event handling for a DAE
        with "zero" indicators (experimental, see event_in and event_out).
      - "augmented_options": options passed to the integrator created for sensitivities.
      - "print_time", "verbose", "monitor", "common_options", "specific_options": diagnostics and
        options of the generated derivative functions, as for nlpsol.

      \snippetdoc integrator.dox L_21k

      \generalsection{Integrator}
      \pluginssection{Integrator}

      \author Joel Andersson
      \date 2011-2015

      \identifier{21k} */
  /** \defgroup integrator Title
  * @copydoc main_integrator
  *  @{
  */

  /** \if EXPANDED
  * @copydoc main_integrator
  * \endif
  */
  ///@{
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const SXDict& dae, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const MXDict& dae, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const Function& dae, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const SXDict& dae, double t0, const std::vector<double>& tout, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const MXDict& dae, double t0, const std::vector<double>& tout, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const Function& dae, double t0, const std::vector<double>& tout, const Dict& opts=Dict());
#ifndef SWIGMATLAB
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const SXDict& dae, double t0, double tf, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const MXDict& dae, double t0, double tf, const Dict& opts=Dict());
  CASADI_EXPORT Function integrator(const std::string& name, const std::string& solver,
    const Function& dae, double t0, double tf, const Dict& opts=Dict());
#endif // SWIGMATLAB
  ///@}

  /** \brief Check if an integrator plugin is available

      Tries to load the plugin \p name if it is not loaded yet; false when it is not found.

      \snippetdoc integrator.dox L_2oi

      \identifier{2oi} */
  CASADI_EXPORT bool has_integrator(const std::string& name);

  /** \brief Explicitly load an integrator plugin

      Normally plugins are loaded on first use; this raises an error when the plugin cannot be
      found.

      \snippetdoc integrator.dox L_2oj

      \identifier{2oj} */
  CASADI_EXPORT void load_integrator(const std::string& name);

  /** \brief Get the documentation string of an integrator plugin

      The text includes the plugin-specific option table.

      \snippetdoc integrator.dox L_2ok

      \identifier{2ok} */
  CASADI_EXPORT std::string doc_integrator(const std::string& name);

  /** \brief Get the input scheme of integrators

      Returns the names of the 7 inputs of a Function created by integrator, in order:
      x0, z0, p, u, adj_xf, adj_zf, adj_qf.

      \snippetdoc integrator.dox L_7b

      \sa integrator_out, integrator_n_in

      \identifier{7b} */
  CASADI_EXPORT std::vector<std::string> integrator_in();

  /** \brief Get the output scheme of integrators

      Returns the names of the 7 outputs of a Function created by integrator, in order:
      xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u.

      \snippetdoc integrator.dox L_7c

      \sa integrator_in, integrator_n_out

      \identifier{7c} */
  CASADI_EXPORT std::vector<std::string> integrator_out();

  /** \brief Get the name of an integrator input by index

      \param ind Index in 0..integrator_n_in()-1; any other value gives an empty string

      \snippetdoc integrator.dox L_7d

      \identifier{7d} */
  CASADI_EXPORT std::string integrator_in(casadi_int ind);

  /** \brief Get the name of an integrator output by index

      \param ind Index in 0..integrator_n_out()-1; any other value gives an empty string

      \snippetdoc integrator.dox L_7e

      \identifier{7e} */
  CASADI_EXPORT std::string integrator_out(casadi_int ind);

  /** \brief Get the number of integrator inputs

      \snippetdoc integrator.dox L_7f

      \identifier{7f} */
  CASADI_EXPORT casadi_int integrator_n_in();

  /** \brief Get the number of integrator outputs

      \snippetdoc integrator.dox L_7g

      \identifier{7g} */
  CASADI_EXPORT casadi_int integrator_n_out();

  /** \brief Get the input scheme of a DAE function

      Returns the names of the 5 inputs of a DAE Function as expected by integrator, in order:
      t, x, z, p, u. These are also the dictionary keys accepted by integrator.

      \snippetdoc integrator.dox L_25p

      \sa dyn_out, integrator

      \identifier{25p} */
  CASADI_EXPORT std::vector<std::string> dyn_in();

  /** \brief Get the output scheme of a DAE function

      Returns the names of the 4 outputs of a DAE Function as expected by integrator, in order:
      ode, alg, quad, zero.

      \snippetdoc integrator.dox L_25q

      \sa dyn_in, integrator

      \identifier{25q} */
  CASADI_EXPORT std::vector<std::string> dyn_out();

  /** \brief Get the name of a DAE function input by index

      \param ind Index in 0..dyn_n_in()-1; any other value gives an empty string

      \snippetdoc integrator.dox L_25r

      \identifier{25r} */
  CASADI_EXPORT std::string dyn_in(casadi_int ind);

  /** \brief Get the name of a DAE function output by index

      \param ind Index in 0..dyn_n_out()-1; any other value gives an empty string

      \snippetdoc integrator.dox L_25s

      \identifier{25s} */
  CASADI_EXPORT std::string dyn_out(casadi_int ind);

  /** \brief Get the number of inputs of a DAE function

      \snippetdoc integrator.dox L_25t

      \identifier{25t} */
  CASADI_EXPORT casadi_int dyn_n_in();

  /** \brief Get the number of outputs of a DAE function

      \snippetdoc integrator.dox L_25u

      \identifier{25u} */
  CASADI_EXPORT casadi_int dyn_n_out();

  /** \brief Get the input scheme of an event transition function

      Returns the names of the inputs of the Function passed as option "transition" to
      integrator: index (of the triggered "zero" indicator), t, x, z, p, u.

      \snippetdoc integrator.dox L_2b4

      \sa event_out

      \identifier{2b4} */
  CASADI_EXPORT std::vector<std::string> event_in();

  /** \brief Get the output scheme of an event transition function

      Returns the names of the outputs of a transition Function: post_x, post_z, the values of
      x and z right after the event.

      \snippetdoc integrator.dox L_2b5

      \sa event_in

      \identifier{2b5} */
  CASADI_EXPORT std::vector<std::string> event_out();
  /** @} */

#ifndef SWIG
/// Inputs of the symbolic representation of the DAE
enum DynIn {
  DYN_T,
  DYN_X,
  DYN_Z,
  DYN_P,
  DYN_U,
  DYN_NUM_IN};

/// Outputs of the symbolic representation of the DAE
enum DynOut {
  DYN_ODE,
  DYN_ALG,
  DYN_QUAD,
  DYN_ZERO,
  DYN_NUM_OUT};

/// Inputs of an event transition function
enum EventIn {
  EVENT_INDEX,
  EVENT_T,
  EVENT_X,
  EVENT_Z,
  EVENT_P,
  EVENT_U,
  EVENT_NUM_IN};

/// Outputs of an event transition function
enum EventOut {
  EVENT_POST_X,
  EVENT_POST_Z,
  EVENT_NUM_OUT};

/// Input arguments of an integrator
enum IntegratorInput {
  /// Differential state at the initial time
  INTEGRATOR_X0,
  /// Initial guess for the algebraic variable at the initial time
  INTEGRATOR_Z0,
  /// Parameters
  INTEGRATOR_P,
  /// Piecewise constant control, a new control interval starts at each output time
  INTEGRATOR_U,
  /// Adjoint seeds corresponding to the states at the output times
  INTEGRATOR_ADJ_XF,
  /// Adjoint seeds corresponding to the algebraic variables at the output times
  INTEGRATOR_ADJ_ZF,
  /// Adjoint seeds corresponding to the quadratures at the output times
  INTEGRATOR_ADJ_QF,
  /// Number of input arguments of an integrator
  INTEGRATOR_NUM_IN
};

/// Output arguments of an integrator
enum IntegratorOutput {
  /// Differential state at all output times
  INTEGRATOR_XF,
  /// Algebraic variable at all output times
  INTEGRATOR_ZF,
  /// Quadrature state at all output times
  INTEGRATOR_QF,
  /// Adjoint sensitivities corresponding to the initial state
  INTEGRATOR_ADJ_X0,
  /// Adjoint sensitivities corresponding to the algebraic variable guess
  INTEGRATOR_ADJ_Z0,
  /// Adjoint sensitivities corresponding to the parameter vector
  INTEGRATOR_ADJ_P,
  /// Adjoint sensitivities corresponding to the control vector
  INTEGRATOR_ADJ_U,
  /// Number of output arguments of an integrator
  INTEGRATOR_NUM_OUT
};

///@{
/// Number of entries in enums
template<> struct enum_traits<DynIn> {
  static const size_t n_enum = DYN_NUM_IN;
};
template<> struct enum_traits<DynOut> {
  static const size_t n_enum = DYN_NUM_OUT;
};
template<> struct enum_traits<EventIn> {
  static const size_t n_enum = EVENT_NUM_IN;
};
template<> struct enum_traits<EventOut> {
  static const size_t n_enum = EVENT_NUM_OUT;
};
///@}

///@{
/// Convert to string
CASADI_EXPORT std::string to_string(DynIn v);
CASADI_EXPORT std::string to_string(DynOut v);
CASADI_EXPORT std::string to_string(EventIn v);
CASADI_EXPORT std::string to_string(EventOut v);
///@}

#endif // SWIG

} // namespace casadi

#endif // CASADI_INTEGRATOR_HPP
