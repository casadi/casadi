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

#ifndef CASADI_OPTISTACK_HPP
#define CASADI_OPTISTACK_HPP

#include "function.hpp"
#include "callback.hpp"

namespace casadi {

typedef DM native_DM;

class OptiNode;
class OptiSol;
class OptiAdvanced;
class OptiCallback;
/** \brief A simplified interface for NLP modeling/solving

    Opti collects decision variables, parameters, an objective and constraints written in
    natural syntax, builds an nlpsol (or qpsol) instance from them and gives numerical
    access to the solution. The bookkeeping of flattening variables into one vector and
    constraints into bounds is hidden.

    Workflow:
      - Declare symbols with variable() and parameter(); they are plain MX symbols.
      - State the problem with minimize() and subject_to().
      - Pick a numerical back-end with solver().
      - Give parameters a value with set_value(), optionally a guess with set_initial().
      - Call solve(); it returns an OptiSol snapshot whose value() evaluates expressions.

    Opti is stateful: every call above mutates the instance, and the problem is rebuilt
    lazily at the next solve(). An OptiSol is a copy taken at the time of solve(), so later
    changes to the Opti do not affect it. Only symbols created by this instance may appear
    in its expressions; raw MX.sym symbols or symbols of another Opti raise an error.

    The constructor argument selects the problem class: "nlp" (default, solved with nlpsol)
    or "conic" (quadratic programs and SOCPs, solved with qpsol).

    An iteration callback can be registered with opti.callback(fh); fh is called with the
    iteration number after every solver iteration, and opti.debug.value() inside it returns
    the current iterate. Calling opti.callback() without argument removes it.

    \snippetdoc optistack.dox L_16

    Parametric problems are re-solved by changing parameter values:

    \snippetdoc optistack.dox L_16_2

    An iteration callback:

    \snippetdoc optistack.dox L_16_3

    \sa OptiSol, OptiAdvanced, nlpsol, qpsol

    \date 2017
    \author Joris Gillis, Erik Lambrechts, Joel Andersson

    \identifier{16} */
class CASADI_EXPORT Opti
  : public SWIG_IF_ELSE(PrintableCommon, Printable<Opti>),
  public SharedObject {
  friend class InternalOptiCallback;
public:

  /** \brief Create an empty Opti context

      \param problem_type "nlp" (default): general nonlinear program, solved with an nlpsol
             plugin. "conic": quadratic program or SOCP, solved with a qpsol plugin; the
             objective must then be quadratic and the constraints linear or second-order cone.
             Any other string raises an error.

      \lang{python}
      \doctest
      >>> opti = Opti()
      >>> opti.nx, opti.np, opti.ng
      (0, 0, 0)
      >>> opti = Opti("conic")
      >>> x = opti.variable(2)
      >>> opti.minimize(sumsqr(x-1))
      >>> opti.subject_to(x[0]+x[1] <= 1)
      >>> opti.solver("qrqp", {"print_time": False, "print_iter": False,
      ...                      "print_header": False, "print_info": False})
      >>> opti.solve().value(x)
      array([0.5, 0.5])
      >>> try:
      ...   Opti("lp")
      ... except Exception as e:
      ...   print(str(e).splitlines()[-1])
      Specified problem type 'lp'unknown. Choose 'nlp' (default) or 'conic'.
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> opti = Opti(); fprintf('%d %d %d\n', opti.nx, opti.np, opti.ng)
      0 0 0
      >> opti = Opti('conic'); x = opti.variable(2);
      >> opti.minimize(sumsqr(x-1)); opti.subject_to(x(1)+x(2) <= 1);
      >> opts = struct('print_time', false, 'print_iter', false, 'print_header', false);
      >> opts.print_info = false; opti.solver('qrqp', opts);
      >> sol = opti.solve(); disp(sol.value(x)')
      0.5000 0.5000
      >> try, Opti('lp'); catch e, disp(contains(e.message, 'Specified problem type')); end
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> opti = ca.Opti();
      julia> ca.nx(opti), ca.np(opti), ca.ng(opti)
      (0, 0, 0)
      julia> opti = ca.Opti("conic");
      julia> x = ca.variable(opti, 2);
      julia> ca.minimize(opti, ca.sumsqr(x - 1))
      julia> ca.subject_to(opti, x[1] + x[2] <= 1)
      julia> ca.solver(opti, "qrqp", Dict("print_time" => false, "print_iter" => false,
                                           "print_header" => false, "print_info" => false))
      julia> ca.value(ca.solve(opti), x)
      2-element Vector{Float64}:
       0.5
       0.5
      julia> try
                 ca.Opti("lp")
             catch e
                 println(last(split(sprint(showerror, e), "\n")))
             end
      Specified problem type 'lp'unknown. Choose 'nlp' (default) or 'conic'.
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> Opti opti = ca.Opti();
      jshell> List.of(opti.nx(), opti.np(), opti.ng())
      [0, 0, 0]
      jshell> opti = ca.Opti("conic");
      jshell> MX x = opti.variable(2);
      jshell> opti.minimize(ca.sumsqr(x.minus(1)));
      jshell> opti.subject_to(ca.le(x.get(0).plus(x.get(1)), 1));
      jshell> opti.solver("qrqp", Map.of("print_time", false, "print_iter", false,
         ...>                         "print_header", false, "print_info", false));
      jshell> opti.solve().value(x)
      [0.5, 0.5]
      jshell> ca.Opti("lp")
      |  Exception org.casadi.CasadiException: ...Specified problem type 'lp'unknown. Choose 'nlp' (default) or 'conic'...
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > let opti = ca.Opti();
      > [opti.nx(), opti.np(), opti.ng()]
      [ 0, 0, 0 ]
      > opti = ca.Opti("conic")
      Opti {
        instance #...
        #variables: 0 (nx = 0)
        #parameters: 0 (np = 0)
        #constraints: 0 (ng = 0)
        CasADi solver needs updating.
      }
      > const x = opti.variable(2);
      > opti.minimize(ca.sumsqr(ca.minus(x, 1)));
      > opti.subject_to(ca.le(ca.plus(x[0], x[1]), 1));
      > opti.solver("qrqp", {print_time: false, print_iter: false,
      ...                    print_header: false, print_info: false});
      > opti.solve().value(x)
      [0.5, 0.5]
      > ca.Opti("lp")
      Uncaught Error: ...Specified problem type 'lp'unknown. Choose 'nlp' (default) or 'conic'...
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var opti = ca.Opti();
      > (opti.nx, opti.np, opti.ng)
      (0, 0, 0)
      > opti = ca.Opti("conic");
      > MX x = opti.variable(2);
      > opti.minimize(ca.sumsqr(x - 1));
      > opti.subject_to(x[0] + x[1] <= 1);
      > opti.solver("qrqp", new Dict { ["print_time"] = false, ["print_iter"] = false,
      .                                                     ["print_header"] = false, ["print_info"] = false });
      > opti.solve().value(x)
      [0.5, 0.5]
      > ca.Opti("lp")
      CasADi.SwigException: ...Specified problem type 'lp'unknown. Choose 'nlp' (default) or 'conic'...
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let opti = ca::Opti::default();
      println!("{:?}", (opti.nx(), opti.np(), opti.ng()));
      //> (0, 0, 0)
      let opti = ca::Opti::new("conic");
      let x = opti.variable_vec(2);
      opti.minimize(ca::sumsqr(&x - 1.0));
      opti.subject_to(ca::le(x.at(0) + x.at(1), 1.0));
      opti.solver_with("qrqp", dict!{"print_time" => false, "print_iter" => false,
          "print_header" => false, "print_info" => false}, None);
      println!("{}", opti.solve().value(&x));
      //> [0.5, 0.5]
      let e = ca::catch(|| ca::Opti::new("lp")).unwrap_err();
      println!("{}", e.message.lines().last().unwrap());
      //> Specified problem type 'lp'unknown. Choose 'nlp' (default) or 'conic'.
      \enddoctest
      \endlang

      \identifier{17} */
  Opti(const std::string& problem_type="nlp");

  /** \brief Create a decision variable (symbol)

      Returns an MX symbol of the requested shape, registered with this Opti instance.
      Variables are stacked into the solver's x vector in order of creation, so the order
      of variable() calls determines the layout of x and of lam_x. A variable that does not
      appear in the objective or the constraints is simply left out of the problem, but
      asking for its value after solve() raises an error.

      With attribute "symmetric" (square shapes only) the returned expression is a
      symmetric matrix built from n*(n+1)/2 underlying scalars.

      The default initial guess is 0; change it with set_initial().

      \param n Number of rows (default 1)
      \param m Number of columns (default 1)
      \param attribute "full" (default) or "symmetric"; anything else raises an error
      \return A dense MX symbol of shape n-by-m

      \snippetdoc optistack.dox L_18

      \identifier{18} */
  MX variable(casadi_int n=1, casadi_int m=1, const std::string& attribute="full");
  /// Create a decision variable with a given sparsity pattern; only "full" is supported
  MX variable(const Sparsity& sp, const std::string& attribute="full");
  /// Register an existing MX symbol as a decision variable of this instance
  MX variable(const MX& symbol, const std::string& attribute="full");

  /** \brief Create a parameter (symbol); fixed during optimization

      Returns an MX symbol that is held constant by the solver. Each parameter that appears
      in the problem must be given a numerical value with set_value() before solve(),
      otherwise solve() raises an error naming the parameter. The order of creation does
      not matter for the result.

      \param n Number of rows (default 1)
      \param m Number of columns (default 1)
      \param attribute "full" (default) or "symmetric"
      \return A dense MX symbol of shape n-by-m

      \snippetdoc optistack.dox L_19

      \identifier{19} */
  MX parameter(casadi_int n=1, casadi_int m=1, const std::string& attribute="full");
  /// Create a parameter with a given sparsity pattern
  MX parameter(const Sparsity& sp, const std::string& attribute="full");
  /// Register an existing MX symbol as a parameter of this instance
  MX parameter(const MX& symbol, const std::string& attribute="full");

  /** \brief Set the objective

      The objective must be a scalar expression in the variables and parameters of this
      instance; a non-scalar raises an error. The default objective is 0. Each call replaces
      the previous objective. Dual variables (opti.dual, opti.lam_g) may not appear in it.

      \param f Scalar MX expression to minimize
      \param linear_scale The solver sees f divided by this factor (default 1)

      \snippetdoc optistack.dox L_1a

      \identifier{1a} */
  void minimize(const MX& f, double linear_scale=1);

  /// @{
  /** \brief Add constraints

      \p g is a comparison expression built with ==, <=, >= (< and > behave as <= and >=).
      Vector expressions give one constraint per element; both sides may be vectors of the
      same shape or a scalar that is broadcast. Each call appends to the constraint set.

      Recognized forms and how they reach the solver:
        - g(x,p) <= b(p), b(p) <= g(x,p), g(x,p) == b(p): one side free of decision variables
          becomes the bound (lbg/ubg) and the other side the constraint expression g.
        - lb(p) <= (g(x,p) <= ub(p)): a chained inequality whose outer sides are free of
          decision variables becomes a double-bounded constraint lb <= g <= ub (one row).
          Both bounds may be vectors. In Python the inner comparison must be parenthesized,
          because the plain chain 0 <= x <= 1 asks for the truth value of an MX and raises
          an error; bounded() builds the same expression.
        - g1(x,p) <= g2(x,p), g1(x,p) == g2(x,p): both sides depend on variables, giving
          g1-g2 <= 0 or g1-g2 == 0.
      A double-bounded constraint on a pure decision variable, such as -1 <= (x <= 1), is
      still passed as a constraint row; set the nlpsol option "detect_simple_bounds" in
      solver() to have it moved to the variable bounds lbx/ubx.

      Errors: a constant comparison, an empty or fully sparse expression, a symbol not
      declared by this instance, and dual variables all raise an error immediately. A square
      matrix comparison A >= B is interpreted as a semidefinite constraint, which "nlp" does
      not support: vectorize the matrix with vec(A) for an elementwise constraint. An
      expression without comparison operator is accepted but rejected at solve().

      \param g Constraint expression, or a list of them (each added in turn)
      \param linear_scale Scalar or same-shape matrix; the solver sees g divided by it
      \param options Dict with optional entries "meta" (dict stored in the user_dict of the
             constraint) and "stacktrace"; any other key raises an error

      \lang{python}
      \doctest
      >>> opti = Opti()
      >>> x = opti.variable(3)
      >>> y = opti.variable()
      >>> p = opti.parameter()
      >>> opti.subject_to(x >= 0)
      >>> opti.subject_to(x[0] + x[1] == p)
      >>> opti.subject_to(-1 <= (y <= 1))
      >>> opti.subject_to([y >= x[2], y*x[0] >= 1])
      >>> opti.ng
      7
      >>> print(opti.lbg, opti.ubg)
      vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1) vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      >>> try:
      ...   opti.subject_to(0 <= y <= 1)
      ... except Exception as e:
      ...   print("Can only determine truth value of a numeric MX" in str(e))
      True
      >>> try:
      ...   opti.subject_to(MX(2) <= 3)
      ... except Exception as e:
      ...   print(str(e).splitlines()[-1])
      You passed a constant to `subject_to`. You need a symbol to form a constraint.
      >>> try:
      ...   opti.subject_to(MX.sym("w") <= 3)
      ... except Exception as e:
      ...   print("MX symbol 'w' of shape 1x1, declared outside of Opti" in str(e))
      True
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> opti = Opti(); x = opti.variable(3); y = opti.variable(); p = opti.parameter();
      >> opti.subject_to(x >= 0);
      >> opti.subject_to(x(1) + x(2) == p);
      >> opti.subject_to(-1 <= y <= 1);
      >> opti.subject_to({y >= x(3), y*x(1) >= 1});
      >> opti.ng
      7
      >> opti.lbg, opti.ubg
      vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1)
      vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      >> try, opti.subject_to(MX(2) <= 3); catch e, disp(contains(e.message, 'a constant')); end
      1
      >> w = MX.sym('w');
      >> try, opti.subject_to(w <= 3); catch e, disp(contains(e.message, 'outside of Opti')); end
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> opti = ca.Opti();
      julia> x = ca.variable(opti, 3);
      julia> y = ca.variable(opti);
      julia> p = ca.parameter(opti);
      julia> ca.subject_to(opti, x >= 0)
      julia> ca.subject_to(opti, x[1] + x[2] == p)
      julia> ca.subject_to(opti, -1 <= (y <= 1))
      julia> ca.subject_to(opti, [y >= x[3], y*x[1] >= 1])
      julia> ca.ng(opti)
      7
      julia> print(ca.lbg(opti), " ", ca.ubg(opti))
      vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1) vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      julia> try
                 ca.subject_to(opti, 0 <= y <= 1)
             catch e
                 println(typeof(e))
             end
      TypeError
      julia> try
                 ca.subject_to(opti, ca.MX(2) <= 3)
             catch e
                 println(last(split(sprint(showerror, e), "\n")))
             end
      You passed a constant to `subject_to`. You need a symbol to form a constraint.
      julia> try
                 ca.subject_to(opti, ca.MX.sym("w") <= 3)
             catch e
                 msg = "MX symbol 'w' of shape 1x1, declared outside of Opti"
                 println(occursin(msg, sprint(showerror, e)))
             end
      true
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> Opti opti = ca.Opti();
      jshell> MX x = opti.variable(3);
      jshell> MX y = opti.variable();
      jshell> MX p = opti.parameter();
      jshell> opti.subject_to(ca.ge(x, 0));
      jshell> opti.subject_to(ca.eq(x.get(0).plus(x.get(1)), p));
      jshell> opti.subject_to(ca.le(-1, ca.le(y, 1)));
      jshell> opti.subject_to(List.of(ca.ge(y, x.get(2)), ca.ge(y.times(x.get(0)), 1)));
      jshell> opti.ng()
      7
      jshell> System.out.println(opti.lbg() + " " + opti.ubg())
      vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1) vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      jshell> opti.subject_to(ca.le(ca.MX(2), 3));
      |  Exception org.casadi.CasadiException: ...You passed a constant to `subject_to`. You need a symbol to form a constraint...
      jshell> opti.subject_to(ca.le(MX.sym("w"), 3));
      |  Exception org.casadi.CasadiException: ...MX symbol 'w' of shape 1x1, declared outside of Opti...
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const opti = ca.Opti();
      > const x = opti.variable(3);
      > const y = opti.variable();
      > const p = opti.parameter();
      > opti.subject_to(ca.ge(x, 0));
      > opti.subject_to(ca.eq(ca.plus(x[0], x[1]), p));
      > opti.subject_to(ca.le(-1, ca.le(y, 1)));
      > opti.subject_to([ca.ge(y, x[2]), ca.ge(ca.times(y, x[0]), 1)]);
      > opti.ng()
      7
      > console.log(String(opti.lbg()), String(opti.ubg()))
      vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1) vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      > opti.subject_to(ca.le(ca.MX(2), 3))
      Uncaught Error: ...You passed a constant to `subject_to`. You need a symbol to form a constraint...
      > opti.subject_to(ca.le(ca.MX.sym("w"), 3))
      Uncaught Error: ...MX symbol 'w' of shape 1x1, declared outside of Opti...
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var opti = ca.Opti();
      > MX x = opti.variable(3);
      > MX y = opti.variable();
      > MX p = opti.parameter();
      > opti.subject_to(x >= 0);
      > opti.subject_to(x[0] + x[1] == p);
      > opti.subject_to(-1 <= (y <= 1));
      > opti.subject_to(new[] { y >= x[2], y*x[0] >= 1 });
      > opti.ng
      7
      > Console.WriteLine(opti.lbg + " " + opti.ubg)
      vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1) vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      > opti.subject_to(ca.MX(2) <= 3)
      CasADi.SwigException: ...You passed a constant to `subject_to`. You need a symbol to form a constraint...
      > opti.subject_to(MX.sym("w") <= 3)
      CasADi.SwigException: ...MX symbol 'w' of shape 1x1, declared outside of Opti...
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let opti = ca::Opti::default();
      let x = opti.variable_vec(3);
      let y = opti.variable();
      let p = opti.parameter();
      opti.subject_to(ca::ge(&x, 0.0));
      opti.subject_to(ca::eq(x.at(0) + x.at(1), &p));
      opti.subject_to(ca::le(-1.0, ca::le(&y, 1.0)));
      opti.subject_to_list(vec![ca::ge(&y, x.at(2)), ca::ge(&y * x.at(0), 1.0)]);
      println!("{}", opti.ng());
      //> 7
      println!("{} {}", opti.lbg(), opti.ubg());
      //> vertcat(zeros(3x1), opti..._p_1, -1, -inf, 1) vertcat(inf(3x1), opti..._p_1, 1, 0, inf)
      let e = ca::catch(|| opti.subject_to(ca::le(ca::MX::new(2.0), 3.0))).unwrap_err();
      println!("{}", e.message.lines().last().unwrap());
      //> You passed a constant to `subject_to`. You need a symbol to form a constraint.
      let e = ca::catch(|| opti.subject_to(ca::le(ca::MX::sym("w"), 3.0))).unwrap_err();
      println!("{}", e.message.contains("MX symbol 'w' of shape 1x1, declared outside of Opti"));
      //> true
      \enddoctest
      \endlang

      Elementwise constraints on matrices need vec(); options attach metadata:

      \lang{python}
      \doctest
      >>> opti = Opti()
      >>> A = opti.variable(2, 2)
      >>> opti.subject_to(A >= 0)
      >>> opti.minimize(sumsqr(A))
      >>> opti.solver("ipopt", {"print_time": False}, {"print_level": 0, "sb": "yes"})
      >>> try:
      ...   opti.solve()
      ... except Exception as e:
      ...   print("Psd constraints not implemented yet" in str(e))
      True
      >>> opti.subject_to()
      >>> con = vec(A) >= 0
      >>> opti.subject_to(con, {"meta": {"label": "nonneg"}})
      >>> opti.ng, opti.user_dict(con)["label"]
      (4, 'nonneg')
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> opti = Opti(); A = opti.variable(2, 2);
      >> opti.subject_to(A >= 0); opti.minimize(sumsqr(A));
      >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
      >> try, opti.solve(); catch e, disp(contains(e.message, 'Psd constraints')); end
      1
      >> opti.subject_to(); con = vec(A) >= 0;
      >> opti.subject_to(con, struct('meta', struct('label', 'nonneg')));
      >> d = opti.user_dict(con); fprintf('%d %s\n', opti.ng, d.label)
      4 nonneg
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> opti = ca.Opti();
      julia> A = ca.variable(opti, 2, 2);
      julia> ca.subject_to(opti, A >= 0)
      julia> ca.minimize(opti, ca.sumsqr(A))
      julia> ca.solver(opti, "ipopt", Dict("print_time" => false),
                        Dict("print_level" => 0, "sb" => "yes"))
      julia> try
                 ca.solve(opti)
             catch e
                 println(occursin("Psd constraints not implemented yet", sprint(showerror, e)))
             end
      true
      julia> ca.subject_to(opti)
      julia> con = vec(A) >= 0;
      julia> ca.subject_to(opti, con, Dict("meta" => Dict("label" => "nonneg")))
      julia> ca.ng(opti), ca.user_dict(opti, con)["label"]
      (4, "nonneg")
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> Opti opti = ca.Opti();
      jshell> MX A = opti.variable(2, 2);
      jshell> opti.subject_to(ca.ge(A, 0));
      jshell> opti.minimize(ca.sumsqr(A));
      jshell> opti.solver("ipopt", Map.of("print_time", false), Map.of("print_level", 0, "sb", "yes"));
      jshell> opti.solve()
      |  Exception org.casadi.CasadiException: ...Psd constraints not implemented yet...
      jshell> opti.subject_to();
      jshell> MX con = ca.ge(ca.vec(A), 0);
      jshell> opti.subject_to(con, Map.of("meta", Map.of("label", "nonneg")));
      jshell> List.of(opti.ng(), opti.user_dict(con).get("label"))
      [4, nonneg]
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const opti = ca.Opti();
      > const A = opti.variable(2, 2);
      > opti.subject_to(ca.ge(A, 0));
      > opti.minimize(ca.sumsqr(A));
      > opti.solver("ipopt", {print_time: false}, {print_level: 0, sb: "yes"});
      > opti.solve()
      Uncaught Error: ...Psd constraints not implemented yet...
      > opti.subject_to();
      > const con = ca.ge(ca.vec(A), 0);
      > opti.subject_to(con, {meta: {label: "nonneg"}});
      > [opti.ng(), opti.user_dict(con).label]
      [ 4, 'nonneg' ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var opti = ca.Opti();
      > MX A = opti.variable(2, 2);
      > opti.subject_to(A >= 0);
      > opti.minimize(ca.sumsqr(A));
      > opti.solver("ipopt", new Dict { ["print_time"] = false }, new Dict { ["print_level"] = 0, ["sb"] = "yes" });
      > opti.solve()
      CasADi.SwigException: ...Psd constraints not implemented yet...
      > opti.subject_to();
      > MX con = ca.vec(A) >= 0;
      > opti.subject_to(con, new Dict { ["meta"] = new Dict { ["label"] = "nonneg" } });
      > (opti.ng, opti.user_dict(con)["label"])
      (4, "nonneg")
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let opti = ca::Opti::default();
      let A = opti.variable_mat(2, 2);
      opti.subject_to(ca::ge(&A, 0.0));
      opti.minimize(ca::sumsqr(&A));
      opti.solver_with("ipopt", dict!{"print_time" => false}, dict!{"print_level" => 0, "sb" => "yes"});
      let e = ca::catch(|| opti.solve()).unwrap_err();
      println!("{}", e.message.contains("Psd constraints not implemented yet"));
      //> true
      opti.clear_constraints();
      let con = ca::ge(ca::vec(&A), 0.0);
      opti.subject_to_with(&con, dict!{"meta" => dict!{"label" => "nonneg"}});
      println!("{:?}", (opti.ng(), &opti.user_dict(&con)["label"]));
      //> (4, "nonneg")
      \enddoctest
      \endlang

      \sa bounded, subject_to(), dual, lbg, ubg, g

      \identifier{1b} */
  void subject_to(const MX& g, const Dict& options=Dict());
  void subject_to(const std::vector<MX>& g, const Dict& options=Dict());
  void subject_to(const MX& g, const DM& linear_scale, const Dict& options=Dict());
  void subject_to(const std::vector<MX>& g, const DM& linear_scale, const Dict& options=Dict());
  /// @}

  /** \brief Clear all constraints

      Removes every constraint added so far, including their dual variables, so the problem
      can be restated (typical when the constraint set changes between solves). The objective,
      variables, parameters, values and initial guesses are kept.

      \snippetdoc optistack.dox L_2ms

      \identifier{2ms} */
  void subject_to();

  /** \brief Select the numerical solver and its options

      Must be called before solve(). The solver is (re)constructed lazily at the next solve()
      when this method or the problem structure changed.

      \param solver Name of an nlpsol plugin ("ipopt", "sqpmethod", "bonmin", ...) or,
             for a "conic" Opti, of a qpsol plugin ("qrqp", "qpoases", "osqp", ...)
      \param plugin_options Dict passed as-is to nlpsol/qpsol: CasADi-level options such as
             "print_time", "expand", "detect_simple_bounds", "error_on_fail",
             "iteration_callback", and plugin options that are registered as CasADi options
             (e.g. "qpsol" and "print_iteration" of sqpmethod, "print_iter" of qrqp)
      \param solver_options Dict of the back-end's native options; it is nested under the
             key \p solver, so {"max_iter": 50} here equals {"ipopt": {"max_iter": 50}} in
             \p plugin_options. Opti also sets the nlpsol options "equality" and "discrete"
             unless given explicitly.

      No stability is guaranteed for option names; they belong to the plugins.

      \snippetdoc optistack.dox L_1c

      \sa nlpsol, qpsol, solve

      \identifier{1c} */
  void solver(const std::string& solver,
              const Dict& plugin_options=Dict(),
              const Dict& solver_options=Dict());

  /// @{
  /** \brief Set the initial guess of decision variables or dual variables

      The guess is used as x0 (and lam_g0 for opti.lam_g or opti.dual(con)) at the next
      solve(); the default is 0. \p x may be a variable, a slice of one, or a linear mapping
      of variables such as 10*x[0]; a nonlinear expression raises an error. Parameters are
      refused with a hint to use set_value(). The list form takes assignment expressions
      var==value, as returned by value_variables() or initial(), which makes warm starting a
      one-liner. Calling this method invalidates value() until the next solve().

      \param x Variable (or linear mapping of variables) to initialize
      \param v Numerical value; scalars are broadcast to the shape of \p x

      \snippetdoc optistack.dox L_2mt

      Warm start from a previous solution:

      \snippetdoc optistack.dox L_2mt_2

      \sa set_value, initial, value_variables

      \identifier{2mt} */
  void set_initial(const MX& x, const DM& v);
  void set_initial(const std::vector<MX>& assignments);
  /// @}

  /// @{
  /** \brief Set the value of a parameter

      Every parameter that appears in the problem must have a value before solve(); the
      value stays until changed, so re-solving with new data only needs set_value() and
      solve(). \p x may be a parameter, a slice, or a linear mapping of parameters. Decision
      variables are refused with a hint to use set_initial(). The list form accepts
      assignment expressions par==value, as returned by value_parameters(). Calling this
      method invalidates value() of variables until the next solve().

      \param x Parameter (or linear mapping of parameters)
      \param v Numerical value; scalars are broadcast

      \snippetdoc optistack.dox L_1d

      \sa set_initial, value_parameters

      \identifier{1d} */
  void set_value(const MX& x, const DM& v);
  void set_value(const std::vector<MX>& assignments);
  /// @}

  /** \brief Set the domain of a decision variable

      Marks all scalars of \p x as integer or real (default). The information is passed to
      the solver as the nlpsol/qpsol option "discrete"; a solver without integer support
      raises an error at solve().

      \param x A decision variable (pure symbol, not an expression)
      \param domain "real" or "integer"; anything else raises an error

      \snippetdoc optistack.dox L_27t

      \identifier{27t} */
  void set_domain(const MX& x, const std::string& domain);

  /** \brief Set the linear scaling of a decision variable

      The solver works with (x-offset)/scale instead of x; all user-facing values (value(),
      initial guesses, duals) stay in the original units. Useful when variables differ by
      orders of magnitude.

      \param x Decision variable or linear mapping of variables
      \param scale Scalar or matrix of the shape of \p x (default 1)
      \param offset Scalar or matrix of the shape of \p x (default 0)

      \snippetdoc optistack.dox L_2bs

      \sa x_linear_scale, x_linear_scale_offset, scale_helper

      \identifier{2bs} */
  void set_linear_scale(const MX& x, const DM& scale, const DM& offset=0);

  /** \brief Solve the problem

      Builds (or reuses) the solver, evaluates the bounds for the current parameter values,
      runs the solver from the current initial guess and returns an OptiSol snapshot. Raises
      an error when the solver does not report success (including iteration or time limits,
      see solve_limited()); the latest iterate then remains available through
      opti.debug.value() and opti.value(). Calling solve() again without changing anything
      repeats the same solve from the same initial guess.

      \return OptiSol copy of the problem and its solution

      \snippetdoc optistack.dox L_2mu

      \sa solve_limited, OptiSol, stats, return_status

      \identifier{2mu} */
  OptiSol solve();

  /** \brief Solve the problem, accepting a limit as outcome

      Same as solve(), but does not raise when the solver stopped because of an iteration or
      time limit (unified_return_status "SOLVER_RET_LIMITED"); other failures such as
      infeasibility still raise.

      \snippetdoc optistack.dox L_1e

      \identifier{1e} */
  OptiSol solve_limited();

  /// @{
  /** \brief Evaluate an expression at the current values

      Variables take the latest solver result, parameters their set_value(), dual variables
      the latest multipliers. Before the first solve(), or after set_initial()/set_value()
      changed the state, an expression involving variables raises an error unless every
      variable in it is overruled through \p values; parameter-only expressions always work.
      After a failed solve() the latest iterate is returned (the same holds for
      opti.debug.value()). A variable that does not appear in the problem raises an error.

      \param x Expression in the symbols of this instance (an MX). A DM is returned as is.
             SX expressions are not supported: a NaN matrix of the same sparsity is returned.
      \param values Optional list of assignments var==value (e.g. opti.initial()) that
             overrule the stored values for this evaluation only
      \return The numerical value

      \snippetdoc optistack.dox L_2mv

      \sa initial, value_variables, OptiSol::value

      \identifier{2mv} */
  native_DM value(const MX& x, const std::vector<MX>& values=std::vector<MX>()) const;
  native_DM value(const DM& x, const std::vector<MX>& values=std::vector<MX>()) const;
  native_DM value(const SX& x, const std::vector<MX>& values=std::vector<MX>()) const;
  /// @}

  /** \brief Get the statistics of the last solve

      The dict returned by the nlpsol/qpsol plugin, passed as-is: always "success",
      "return_status" and "unified_return_status", plus plugin-specific entries such as
      "iter_count". Raises an error before the first solve(). No stability is guaranteed for
      the plugin-specific entries.

      \snippetdoc optistack.dox L_1f

      \identifier{1f} */
  Dict stats() const;

  /** \brief Get the return status of the last solve

      The plugin's "return_status" string (e.g. "Solve_Succeeded" or
      "Infeasible_Problem_Detected" for Ipopt), or "unknown" when no solve has happened.
      No stability is guaranteed for the strings.

      \snippetdoc optistack.dox L_1g

      \identifier{1g} */
  std::string return_status() const;

  /** \brief Get assignment expressions for the initial guesses

      One expression value==var per variable and dual variable, holding the current initial
      guess. Pass the list to value() to evaluate an expression at the initial guess, or to
      set_initial() of another Opti instance with the same symbols.

      \snippetdoc optistack.dox L_266

      \identifier{266} */
  std::vector<MX> initial() const;

  /** \brief Get assignment expressions for the latest values

      value_variables() gives value==var for every variable with its latest solver result;
      value_parameters() gives value==par for every parameter with its set value. Both feed
      set_initial()/set_value() to transfer a solution to the next solve or to another Opti.

      \snippetdoc optistack.dox L_267

      \identifier{267} */
  std::vector<MX> value_variables() const;
  std::vector<MX> value_parameters() const;

  /** \brief Scale a helper function constructed via opti.x, opti.g, ...

      Wraps a user-written derivative function so that it operates in the scaled space the
      solver sees (set_linear_scale(), minimize()/subject_to() scales). \p h must be named
      "nlp_jac_g" (inputs x, p; outputs g, jac_g_x) or "nlp_hess_l" (inputs x, p, lam_f,
      lam_g; output the Lagrangian Hessian); other names raise an error. The result can be
      handed to a solver that accepts custom derivative functions.

      \snippetdoc optistack.dox L_2ci

      \identifier{2ci} */
  Function scale_helper(const Function& h) const;

  /** \brief Get the dual variable (Lagrange multiplier) of a constraint

      \p m must be the exact expression object that was passed to subject_to(). The result
      is symbolic; evaluate it with value(). For inequality constraints the dual is
      nonnegative (the sign of lam_g is removed); for equality constraints it equals the
      corresponding entries of lam_g. Keep a reference to the constraint expression when you
      need its dual later.

      \snippetdoc optistack.dox L_1h

      \sa lam_g

      \identifier{1h} */
  MX dual(const MX& m) const;

  /** \brief Number of (scalarised) decision variables

      Counts the nonzeros of all variables that appear in the objective or constraints.
      In Python this is a read-only property.

      \snippetdoc optistack.dox L_268

      \identifier{268} */
  casadi_int nx() const;

  /** \brief Number of (scalarised) parameters

      Counts the nonzeros of all parameters that appear in the problem. In Python this is a
      read-only property.

      \snippetdoc optistack.dox L_269

      \identifier{269} */
  casadi_int np() const;

  /** \brief Number of (scalarised) constraints

      Total number of constraint rows; a double-bounded constraint counts once. In Python
      this is a read-only property.

      \snippetdoc optistack.dox L_26a

      \identifier{26a} */
  casadi_int ng() const;

  /** \brief Get all (scalarised) decision variables as a symbolic column vector

      The vector the solver optimizes over, in order of variable() creation, restricted to
      the variables that appear in the problem. Use it with jacobian(), hessian() or
      to_function(). In Python this is a read-only property.

      \snippetdoc optistack.dox L_26b

      \identifier{26b} */
  MX x() const;

  /** \brief Get all (scalarised) parameters as a symbolic column vector

      Restricted to the parameters that appear in the problem. In Python this is a read-only
      property.

      \snippetdoc optistack.dox L_26c

      \identifier{26c} */
  MX p() const;

  /** \brief Get all (scalarised) constraint expressions as a column vector

      The expression g passed to the solver, with lbg <= g <= ubg. In Python this is a
      read-only property.

      \snippetdoc optistack.dox L_26d

      \identifier{26d} */
  MX g() const;

  /** \brief Get the objective expression

      In Python this is a read-only property.

      \snippetdoc optistack.dox L_26e

      \identifier{26e} */
  MX f() const;

  /** \brief Get all (scalarised) bounds on constraints as a column vector

      lbg() and ubg() are the lower and upper bounds matching g(); they are expressions in
      the parameters (constants otherwise), with -inf/inf for one-sided constraints. In
      Python these are read-only properties.

      \snippetdoc optistack.dox L_26f

      \identifier{26f} */
  MX lbg() const;
  MX ubg() const;

  /// Per-entry scale of x (see set_linear_scale); a Python property
  DM x_linear_scale() const;
  /// Per-entry offset of x (see set_linear_scale); a Python property
  DM x_linear_scale_offset() const;
  /// Per-row scale of g (see subject_to); a Python property
  DM g_linear_scale() const;
  /// Scale of the objective (see minimize); a Python property
  double f_linear_scale() const;

  /** \brief Get all (scalarised) dual variables as a symbolic column vector

      One multiplier per row of g(), as the solver reports them: with Lagrangian
      f + lam_g'*g, an entry is positive when the upper bound is active and negative when
      the lower bound is active, and -lam_g is the sensitivity of the optimal objective to
      the active bound. Useful for the Lagrangian Hessian, warm starting (set_initial) and
      as input or output of to_function(). In Python this is a read-only property.

      \snippetdoc optistack.dox L_1i

      \sa dual

      \identifier{1i} */
  MX lam_g() const;

  /// @{
  /** \brief Create a CasADi Function from the Opti solver

      Packs bounds evaluation, the solver call and the evaluation of \p res into one
      Function, which is much cheaper to call repeatedly than set_value/solve/value. Inputs
      corresponding to parameters supply their values; inputs corresponding to variables or
      dual variables supply the initial guess; anything not listed keeps the value stored in
      the Opti at the time of the call. Outputs are evaluated at the solution.

      A solver failure does not raise by default: the last iterate is returned and the
      Function's stats() report success False. Pass "error_on_fail": True in the
      plugin_options of solver() to raise instead. Function options in \p opts are applied
      to the result; the entry "helper_options" is applied to the internal evaluation
      function.

      \param name Name of the resulting Function
      \param args List of parameters, decision variables and dual variables (or vertcat of
             them); each must be purely symbolic and independent, else an error is raised
      \param res List of expressions evaluated at the solution
      \param name_in Optional input names (same length as \p args)
      \param name_out Optional output names (same length as \p res)
      \param opts Function options

      \snippetdoc optistack.dox L_1j

      \sa nlpsol

      \identifier{1j} */
  Function to_function(const std::string& name,
      const std::vector<MX>& args, const std::vector<MX>& res,
      const Dict& opts = Dict());

  Function to_function(const std::string& name,
      const std::vector<MX>& args, const std::vector<MX>& res,
      const std::vector<std::string>& name_in,
      const std::vector<std::string>& name_out,
      const Dict& opts = Dict());

  /// Same, with inputs and outputs picked by name from a dict of expressions
  Function to_function(const std::string& name,
      const std::map<std::string, MX>& dict,
      const std::vector<std::string>& name_in,
      const std::vector<std::string>& name_out,
      const Dict& opts = Dict());
  /// @}

  #ifndef SWIGMATLAB
  /** \brief Construct a double inequality

      Returns the expression (lb <= expr) <= ub, which subject_to() recognizes as a
      double-bounded constraint lb <= expr <= ub when \p lb and \p ub are free of decision
      variables. Identical to writing lb <= (expr <= ub) by hand; provided because Python's
      chained comparison lb <= expr <= ub raises an error for MX. A static method; the
      instance is not needed.

      \snippetdoc optistack.dox L_1k

      \identifier{1k} */
  static MX bounded(const MX& lb, const MX& expr, const MX& ub) { return (lb<=expr)<= ub; }
  #endif

  /** \brief Get a copy with advanced (debugging) functionality

      Returns an OptiAdvanced deep copy of the current state: same symbols, constraints,
      values and latest solver result, with extra methods such as value() at a non-converged
      iterate, show_infeasibilities(), x_describe()/g_describe() and casadi_solver().
      Changes to the copy do not affect the original. No API stability is guaranteed for the
      extra methods. In Python this is a read-only property: opti.debug.value(x).

      \snippetdoc optistack.dox L_1l

      \sa OptiAdvanced, advanced, copy

      \identifier{1l} */
  OptiAdvanced debug() const;

  /** \brief Get a copy with advanced functionality

      Same as debug(); the name signals use of the unstable OptiAdvanced API rather than
      debugging. In Python this is a read-only property.

      \snippetdoc optistack.dox L_1m

      \identifier{1m} */
  OptiAdvanced advanced() const;

  /** \brief Get a deep copy of the Opti instance

      The copy shares the symbols (so expressions in them stay valid for both) but has its own
      constraints, values, initial guesses and solver state. Updating the copy does not update
      the original.

      \snippetdoc optistack.dox L_1n

      \identifier{1n} */
  Opti copy() const;

  /** \brief Add user data to a symbol or constraint

      Merges \p meta into the dict attached to a variable, parameter, dual variable (or every
      symbol of an expression) or to a constraint expression passed to subject_to(). Opti
      itself stores a "stacktrace" entry there, which is what
      describe()/x_describe() print as "called from".

      \param m Symbol, expression of symbols, or constraint expression
      \param meta Dict entries to add (existing keys are overwritten)

      \snippetdoc optistack.dox L_1o

      \identifier{1o} */
  void update_user_dict(const MX& m, const Dict& meta);
  void update_user_dict(const std::vector<MX>& m, const Dict& meta);
  /** \brief Get the user data of a symbol or constraint

      \param m A single symbol or a constraint expression; other expressions raise an error

      \snippetdoc optistack.dox L_2mw

      \identifier{2mw} */
  Dict user_dict(const MX& m) const;

  /// Readable name of the class
  std::string type_name() const { return "Opti"; }

  /** \brief Print a summary of the instance

      Shows the instance number, the number of variables, parameters and constraints that
      appear in the problem, whether the solver is up to date and the last return status.

      \snippetdoc optistack.dox L_2mx

      \identifier{2mx} */
  void disp(std::ostream& stream, bool more=false) const;

  /// Get string representation
  std::string get_str(bool more=false) const;

  ///@{
  /** \brief Helper methods for callback()

      Do not use directly; use opti.callback(fh) in Python/MATLAB, which wraps a callable in
      an OptiCallback and registers it here. The no-argument form removes the callback.

      \identifier{1p} */
  void callback_class(OptiCallback* callback);
  void callback_class();
  ///@}

#ifndef SWIG
  Opti(const Opti& x);

  /** \brief Destructor

      \identifier{1q} */
  ~Opti() {}

  static Opti create(OptiNode* node);
  /// \cond INTERNAL
  ///@{
  /** \brief  Access a member of the node

      \identifier{1r} */
  OptiNode* operator->();

  /** \brief  Const access a member of the node

      \identifier{1s} */
  const OptiNode* operator->() const;
  ///@}
  /// \endcond

  Opti(OptiNode* node);

#endif // SWIG

};

  /// How subject_to() classified a constraint (MetaCon::type)
  enum ConstraintType {
    OPTI_GENERIC_EQUALITY,  // g1(x,p) == g2(x,p)
    OPTI_GENERIC_INEQUALITY,  // g1(x,p) <= g2(x,p)
    OPTI_EQUALITY, // g(x,p) == bound(p)
    OPTI_INEQUALITY,  // g(x,p) <= bound(p)
    OPTI_DOUBLE_INEQUALITY,  // lb(p) <= g(x,p) <= ub(p)
    OPTI_PSD, // A(x,p) >= b(p)
    OPTI_UNKNOWN};
  /// Kind of an Opti symbol (MetaVar::type)
  enum VariableType {
    OPTI_VAR, // variable
    OPTI_PAR,  // parameter
    OPTI_DUAL_G // dual
  };
  /// Domain of a decision variable (see Opti::set_domain)
  enum DomainType {
    OPTI_DOMAIN_REAL,
    OPTI_DOMAIN_INTEGER
  };


  /// Range [start, stop) of a symbol or constraint in the flattened x or g vector
  struct IndexAbstraction {
    IndexAbstraction() : start(0), stop(0) {}
    casadi_int start;
    casadi_int stop;
  };
  /// Metadata of a constraint, as returned by OptiAdvanced::canon_expr/get_meta_con
  struct MetaCon : IndexAbstraction {
    MetaCon() :  n(1), flipped(false), linear_scale(1) {}
    MX original;  // original expression
    MX canon; // Canonical expression
    ConstraintType type;
    MX lb;
    MX ub;
    casadi_int n;
    bool flipped;
    MX dual_canon;
    MX dual;
    Dict extra;
    DM linear_scale;
  };
  /// Metadata of a symbol, as returned by OptiAdvanced::get_meta
  struct MetaVar : IndexAbstraction {
    std::string attribute;
    casadi_int n;
    casadi_int m;
    VariableType type;
    DomainType domain;
    casadi_int count;
    casadi_int i;
    casadi_int active_i;
    Dict extra;
  };


/** \brief Base class of iteration callbacks for Opti

    Subclass and override call(i), then register with Opti::callback_class. In Python and
    MATLAB, Opti::callback(fh) does this for a plain callable.

    \identifier{2my} */
class OptiCallback {
public:
  OptiCallback() {
  }
  OptiCallback(const OptiCallback& obj) {
    casadi_error("Callback objects cannot be copied");
  }
  /// Called after every solver iteration with the iteration number
  virtual void call(casadi_int i) {
    uout() << "This is a simple callback at iteration" << i << std::endl;
  }
  virtual ~OptiCallback() {}
};

/** \brief Opti with debugging and low-level access

    Obtained through Opti::debug or Opti::advanced; it is a deep copy of the Opti instance
    with the methods below added. No API stability is guaranteed for these methods. Most of
    them bake the problem (flatten variables and constraints) on the fly, so they also work
    on a copy that has not been solved.

    \identifier{2mz} */
class CASADI_EXPORT OptiAdvanced : public Opti {
  friend class InternalOptiCallback;
public:

  OptiAdvanced(const Opti& x);

  /** \brief Destructor

      \identifier{1t} */
  ~OptiAdvanced() {}


  /** \brief Get the underlying nlpsol/qpsol Function

      The solver Function constructed at the last solve() (null before that). Its inputs
      follow the nlpsol convention (x0, p, lbx, ubx, lbg, ubg, lam_x0, lam_g0), and its
      get_function() gives access to the derivative functions. In Python this is a read-only
      property.

      \snippetdoc optistack.dox L_2n0

      \identifier{2n0} */
  Function casadi_solver() const;

  /** \brief Check whether an expression depends on parameters only

      True when no decision variable of this instance appears in \p expr (constants count
      as parametric).

      \snippetdoc optistack.dox L_2n1

      \identifier{2n1} */
  bool is_parametric(const MX& expr) const;

  /// @{
  /** \brief Get the symbols of this instance

      Without argument: every symbol created so far (variables, parameters and the dual
      variables of constraints), whether or not it appears in the problem. With \p expr: the
      symbols of this instance that \p expr depends on, optionally filtered by \p type.
      The result is ordered by creation.

      \snippetdoc optistack.dox L_1u

      \identifier{1u} */
  std::vector<MX> symvar() const;
  std::vector<MX> symvar(const MX& expr) const;
  std::vector<MX> symvar(const MX& expr, VariableType type) const;
  /// @}

  /** \brief Classify a constraint expression (for internal use only)

      Returns the MetaCon that subject_to() would store: the constraint type, canonical
      expression and bounds.

      \snippetdoc optistack.dox L_2n2

      \identifier{2n2} */
  MetaCon canon_expr(const MX& expr) const;

  /// Get meta-data of symbol (for internal use only)
  MetaVar get_meta(const MX& m) const;

  /// Get meta-data of symbol (for internal use only)
  MetaCon get_meta_con(const MX& m) const;

  /// Set meta-data of an expression
  void set_meta(const MX& m, const MetaVar& meta);

  /// Set meta-data of an expression
  void set_meta_con(const MX& m, const MetaCon& meta);

  /// Raise an error unless \p m is a symbol of this instance that appears in the problem
  void assert_active_symbol(const MX& m) const;

  /** \brief Get the symbols of a given type that appear in the problem

      Empty before the problem has been baked (solve, or any method that bakes).

      \snippetdoc optistack.dox L_2n3

      \identifier{2n3} */
  std::vector<MX> active_symvar(VariableType type) const;
  /// Initial guesses (or parameter values) of the symbols returned by active_symvar
  std::vector<DM> active_values(VariableType type) const;

  /** \brief Get the variable that owns entry i of the flattened x vector

      \snippetdoc optistack.dox L_2n4

      \identifier{2n4} */
  MX x_lookup(casadi_index i) const;
  /** \brief Get the constraint expression that owns row i of g

      \snippetdoc optistack.dox L_2n5

      \identifier{2n5} */
  MX g_lookup(casadi_index i) const;

  /// Row of the reduced g for row i of g when "detect_simple_bounds" is active (-1 if moved)
  casadi_index g_index_reduce_g(casadi_index i) const;
  /// Index into x when row i of g was reduced to a simple bound (-1 otherwise)
  casadi_index g_index_reduce_x(casadi_index i) const;
  /// Row of g for row i of the reduced g
  casadi_index g_index_unreduce_g(casadi_index i) const;

  /** \brief Describe entry i of the flattened x vector

      Human-readable description of the variable owning x[i] (name, shape, and where it was
      created in Python/MATLAB), plus the position inside the variable. Use it to trace
      NaN/Inf reports of a solver back to the source.

      \param opts "max_stacktrace_depth" (default 1)

      \snippetdoc optistack.dox L_2n6

      \identifier{2n6} */
  std::string x_describe(casadi_index i, const Dict& opts=Dict()) const;
  /** \brief Describe row i of the constraint vector g

      \snippetdoc optistack.dox L_2n7

      \identifier{2n7} */
  std::string g_describe(casadi_index i, const Dict& opts=Dict()) const;
  /** \brief Describe an expression in terms of this instance

      For a symbol: its kind, name, shape and origin, or a note that it belongs to another
      Opti instance or was declared outside of Opti. For a constraint: its shape and origin.
      For another expression: the symbols it depends on.

      \snippetdoc optistack.dox L_2n8

      \identifier{2n8} */
  std::string describe(const MX& x, casadi_index indent=0, const Dict& opts=Dict()) const;

  /** \brief Print the constraints violated at the latest iterate

      For every row of g whose violation max(g-ubg, lbg-g) is at least \p tol, prints the
      bounds, the value, the violation and the description of the constraint (also in scaled
      units when scaling is active). Requires a solve; typically called after an infeasible
      solve through opti.debug.

      \param tol Violation threshold (default 0, which also lists rounding-level violations)
      \param opts Passed to g_describe

      \snippetdoc optistack.dox L_2n9

      \identifier{2n9} */
  void show_infeasibilities(double tol=0, const Dict& opts=Dict()) const;

  /** \brief Prepare the solver arguments (first half of solve)

      Checks the constraints and parameter values and fills arg() with x0, p, lam_g0, lbg
      and ubg. solve_actual() then runs the solver on such a dict, and res() stores its
      result so that value() works. Together they allow custom solver invocations.

      \snippetdoc optistack.dox L_2na

      \identifier{2na} */
  void solve_prepare();
  /// Run the solver on an argument dict (see solve_prepare)
  DMDict solve_actual(const DMDict& args);

  /// Solver arguments prepared by solve_prepare (x0, p, lam_g0, lbg, ubg)
  DMDict arg() const;
  /// Store a solver result dict as the latest values (marks the instance solved)
  void res(const DMDict& res);
  /// Result dict of the latest solve (x, f, g, lam_x, lam_g, lam_p)
  DMDict res() const;
  /** \brief Get the constraint expressions as passed to subject_to

      \snippetdoc optistack.dox L_2nb

      \identifier{2nb} */
  std::vector<MX> constraints() const;
  /// Objective expression; same as f()
  MX objective() const;

  /// Copy of the instance with the problem baked (see bake)
  OptiAdvanced baked_copy() const;

  /// Raise an error if an objective or constraints are present
  void assert_empty() const;


  /** \brief Fix the structure of the optimization problem

      Flattens the active variables, parameters and constraints into the x, p, g, lbg and ubg
      vectors and builds the bounds function. Called automatically by solve() and the
      accessors; raises an error when neither an objective nor a constraint is set.

      \identifier{2nc} */
  void bake();

  bool problem_dirty_;
  /// Flag that the problem structure changed since the last bake
  void mark_problem_dirty(bool flag=true);
  /// True when the problem must be baked again before solving
  bool problem_dirty() const;

  bool solver_dirty_;
  /// Flag that the solver must be reconstructed (solver() was called)
  void mark_solver_dirty(bool flag=true);
  /// True when the solver must be reconstructed
  bool solver_dirty() const;

  bool solved_;
  /// Set or clear the solved state
  void mark_solved(bool flag=true);
  /// True when a solver result is available for value()
  bool solved() const;

  /// Raise an error unless solved()
  void assert_solved() const;
  /// Raise an error when the problem is dirty
  void assert_baked() const;

  /// Sequence number of this Opti instance in the process; prefixes the symbol names
  casadi_int instance_number() const;

protected:
  OptiAdvanced() {}
};

/** \brief Snapshot of an Opti problem and its solution

    Returned by Opti::solve and Opti::solve_limited. It is a deep copy made at that moment:
    later set_value/set_initial/subject_to calls on the Opti do not change what value()
    returns, so several OptiSol objects can be kept and compared. The API is guaranteed to
    be stable.

    \snippetdoc optistack.dox L_1v

    \date 2017
    \author Joris Gillis, Erik Lambrechts

    \identifier{1v} */
class CASADI_EXPORT OptiSol : public SWIG_IF_ELSE(PrintableCommon, Printable<OptiAdvanced>) {
  friend class OptiNode;
  public:
    std::string type_name() const {return "OptiSol";}
    void disp(std::ostream& stream, bool more=false) const;
    std::string get_str(bool more=false) const;
    /// @{
    /** \brief Evaluate an expression at the solution

        Same as Opti::value on the snapshot: variables take their optimal values, parameters
        the values used for the solve, dual variables the multipliers. \p values overrules
        individual symbols for this evaluation only, e.g. opti.initial() to evaluate at the
        initial guess.

        \param x Expression (MX) in the symbols of the Opti; a DM is returned as is
        \param values Optional list of assignments var==value

        \snippetdoc optistack.dox L_2nd

        \identifier{2nd} */
    native_DM value(const MX& x, const std::vector<MX>& values=std::vector<MX>()) const;
    native_DM value(const DM& x, const std::vector<MX>& values=std::vector<MX>()) const;
    native_DM value(const SX& x, const std::vector<MX>& values=std::vector<MX>()) const;
    /// @}

    /** \brief Get assignment expressions for the optimal solution

        value_variables() gives value==var for every variable, value_parameters() value==par
        for every parameter. Pass them to Opti::set_initial / Opti::set_value to warm start
        the next solve.

        \snippetdoc optistack.dox L_2ne

        \identifier{2ne} */
    std::vector<MX> value_variables() const;
    std::vector<MX> value_parameters() const;

    /** \brief Get the solver statistics of this solve

        The dict returned by the nlpsol/qpsol plugin, passed as-is ("success",
        "return_status", "iter_count", ...). No stability is guaranteed for the entries.

        \snippetdoc optistack.dox L_1w

        \identifier{1w} */
    Dict stats() const;

    /** \brief Get the Opti copy this solution belongs to

        An Opti holding the state at the time of the solve; opti.debug on it gives the
        OptiAdvanced accessors. In Python this is a read-only property.

        \snippetdoc optistack.dox L_2nf

        \identifier{2nf} */
    Opti opti() const { return optistack_; } // NOLINT(cppcoreguidelines-slicing)

  protected:
    OptiSol(const Opti& opti);
    OptiAdvanced optistack_;
};


} // namespace casadi

#endif // CASADI_OPTI_HPP
