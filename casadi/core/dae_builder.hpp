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


#ifndef CASADI_DAE_BUILDER_HPP
#define CASADI_DAE_BUILDER_HPP

#include "function.hpp"

namespace casadi {

// Forward declarations
class DaeBuilderInternal;

/** \brief A symbolic representation of a differential-algebraic equations model

    A DaeBuilder holds a list of uniquely named model variables with FMI-style meta data
    (causality, variability, type, start value, bounds, unit, ...) together with the model
    equations. The model is either built symbolically with `add`, `eq`, `when` and friends,
    or imported from an FMU / `modelDescription.xml` (constructor with a path,
    `load_fmi_description`). Numerical evaluation goes through the function factory
    `create`, which returns differentiable Function objects.

    Every variable belongs to at most one CasADi category, derived from its causality,
    variability and defining equation:

    <H3>Variables:  </H3>
    \verbatim
    t:      independent variable (usually time)
    c:      constants
    p:      parameters
    d:      dependent parameters (time independent)
    u:      controls
    w:      dependent variables  (time dependent)
    x:      differential states
    z:      algebraic variables
    q:      quadrature states
    y:      outputs
    \endverbatim

    <H3>Equations:  </H3>
    \verbatim
    differential equations: \dot{x} ==  ode(...)
    algebraic equations:          0 ==  alg(...)
    quadrature equations:   \dot{q} == quad(...)
    dependent parameters:         d == ddef(d_prev,p)
    dependent variables:          w == wdef(w_prev,x,z,u,p,t)
    output equations:             y == ydef(...)
    initial equations:     init_lhs == init_rhs(...)
    events:      when when_cond < 0: when_lhs := when_rhs
    \endverbatim

    The category names (`"x"`, `"ode"`, ...) are the strings accepted by `all`, `inputs`,
    `outputs`, `create` and the other category-based members. Internal helper variables
    (named `der(x)`, `__alg__0`, `__assign__..`, `__when__0`, ...) are created as equations
    are added; they show up in `all()`.

    \snippetdoc dae_builder.dox L_5c

    \date 2012-2021
    \author Joel Andersson

    \identifier{5c} */
class CASADI_EXPORT DaeBuilder
  : public SharedObject,
    public SWIG_IF_ELSE(PrintableCommon, Printable<DaeBuilder>) {
 public:

  /// Readable name of the class
  std::string type_name() const {return "DaeBuilder";}

  /// Default constructor: a null instance, not usable until assigned
  DaeBuilder();

  /** \brief Construct a DaeBuilder instance

      Without \p path, the instance starts empty and the model is built symbolically with
      `add` and `eq`. With \p path, the model description is imported immediately:

      - a directory containing `modelDescription.xml` (an unzipped FMU),
      - a `.fmu` archive (requires a build with `WITH_GHC_FILESYSTEM=ON`; it is unzipped to
        a temporary directory that is removed once nothing references it any more),
      - a `.bmo` Base Modelica file (requires the `lacemodelica` ModelicaParser plugin).

      An imported standard FMU is not symbolic (`symbolic()` is false): equations are
      evaluated by calling the FMU binary, so `create` is available but `oracle`, `eq`,
      `eliminate` etc. are not.

      \param name Instance name; used as default function name prefix by `create()`,
        `transition()` and `export_fmu`
      \param path Model to import, see above; empty for a symbolic model
      \param opts Options (any other key is an error):
        - `"debug"` (bool, false): print debug information during import and enable FMU
          logging
        - `"fmutol"` (double, 0): tolerance passed to the FMU
        - `"ignore_time"` (bool, false): do not expose the hidden time variable of an
          imported model that declares no independent variable
        - `"detect_quad"` (bool, false): classify differential states that do not appear in
          any right-hand side as quadrature states `q`
        - `"resource_serialize_mode"` (string): how an imported FMU is serialized with
          functions created from it, `"link"` or `"embed"`
        - `"enable_ls_dae"` (bool, true): honour the DAE layered standard of an FMU
        - `"enable_ls_serialization"` (bool, true): honour the serialization layered
          standard of an FMU

      \lang{python}
      \doctest
      >>> dae = DaeBuilder("rocket")
      >>> dae.name(), dae.symbolic(), dae.all()
      ('rocket', True, [])
      >>> try:
      ...   DaeBuilder("m", "/nonexistent/path")
      ... except RuntimeError:
      ...   print("import failed")
      import failed
      >>> try:
      ...   DaeBuilder("m", "", dict(foo=True))
      ... except Exception as e:
      ...   print("No such option" in str(e))
      True
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> dae = DaeBuilder('rocket');
      >> dae.name(), isempty(dae.all())
      rocket
      1
      >> try, DaeBuilder('m', '/nonexistent/path'); failed = false; catch e, failed = true; end
      >> failed
      1
      >> try, DaeBuilder('m', '', struct('foo', true)); catch e, msg = e.message; end
      >> contains(msg, 'No such option')
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> dae = ca.DaeBuilder("rocket");
      julia> ca.name(dae), ca.symbolic(dae), ca.all(dae)
      ("rocket", true, String[])
      julia> try
                 ca.DaeBuilder("m", "/nonexistent/path")
             catch e
                 println("import failed")
             end
      import failed
      julia> try
                 ca.DaeBuilder("m", "", Dict("foo" => true))
             catch e
                 println(occursin("No such option", sprint(showerror, e)))
             end
      true
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> DaeBuilder dae = ca.DaeBuilder("rocket");
      jshell> List.of(dae.name(), dae.symbolic(), dae.all())
      [rocket, true, []]
      jshell> ca.DaeBuilder("m", "/nonexistent/path")
      |  Exception org.casadi.CasadiException: ...
      jshell> ca.DaeBuilder("m", "", Map.of("foo", true))
      |  Exception org.casadi.CasadiException: ...No such option...
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const dae = ca.DaeBuilder("rocket");
      > [dae.name(), dae.symbolic(), dae.all()]
      [ 'rocket', true, [] ]
      > ca.DaeBuilder("m", "/nonexistent/path")
      Uncaught Error: ...
      > ca.DaeBuilder("m", "", {foo: true})
      Uncaught Error: ...No such option...
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var dae = ca.DaeBuilder("rocket");
      > (dae.name(), dae.symbolic(), dae.all())
      ("rocket", true, [])
      > ca.DaeBuilder("m", "/nonexistent/path")
      CasADi.SwigException: ...
      > ca.DaeBuilder("m", "", new Dict { ["foo"] = true })
      CasADi.SwigException: ...No such option...
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let dae = ca::DaeBuilder::new("rocket");
      println!("{:?}", (dae.name(), dae.symbolic(), dae.all()));
      //> ("rocket", true, [])
      if ca::catch(|| ca::DaeBuilder::new_with("m", "/nonexistent/path", None)).is_err() {
          println!("import failed");
      }
      //> import failed
      let e = ca::catch(|| ca::DaeBuilder::new_with("m", "", dict!{"foo" => true})).unwrap_err();
      println!("{}", e.message.contains("No such option"));
      //> true
      \enddoctest
      \endlang

      \sa load_fmi_description, symbolic

      \identifier{2ko} */
  explicit DaeBuilder(const std::string& name, const std::string& path = "",
    const Dict& opts = Dict());

  /** \brief Name of instance

      \snippetdoc dae_builder.dox L_5d

      \identifier{5d} */
  const std::string& name() const;

  /** @name Variables and equations */
  ///@{
  /** \brief Expression for independent variable (usually time)

      Only available when an independent variable has been declared explicitly with
      `add(name, "independent")` or imported from the model description; otherwise an error
      is raised. Without an explicit declaration a hidden variable named `"time"` exists in
      `all()` but is not categorized as `t`.

      \snippetdoc dae_builder.dox L_2by

      \sa has_t, t_new

      \identifier{2by} */
  const MX& time() const;

  /** \brief Independent variable (usually time)

      Name of the independent variable as a list: empty when none has been declared,
      otherwise a single name. Equivalent to `all("t")`.

      \sa time, has_t

      \identifier{2bz} */
  std::vector<std::string> t_new() const {return all("t");}

  /** \brief Differential states

      Names of the variables of category `x`, in category order. Equivalent to `all("x")`.
      A continuous variable becomes a differential state once its time derivative is given
      a defining equation with `eq`; it is an algebraic variable `z` before that.

      \snippetdoc dae_builder.dox L_5f

      \sa z, q, nx, all, inputs

      \identifier{5f} */
  std::vector<std::string> x() const {return all("x");}

  /** \brief Outputs

      Names of the variables with causality `"output"`, in category order. Equivalent to
      `all("y")`. Outputs are also members of another category (`x`, `w`, `z`, ...);
      `outputs("y")` gives their expressions.

      \snippetdoc dae_builder.dox L_2fu

      \sa set_causality, set_all, ny, outputs

      \identifier{2fu} */
  std::vector<std::string> y() const {return all("y");}

  /** \brief Algebraic variables

      Names of the variables of category `z`, in category order. Equivalent to `all("z")`.
      Every continuous `local` or `output` variable starts in this category and leaves it
      when it gets a defining equation (`w`) or an equation for its derivative (`x`).

      \sa x, w, nz, eq

      \identifier{2fv} */
  std::vector<std::string> z() const {return all("z");}

  /** \brief Quadrature states

      Names of the variables of category `q`: differential states that do not appear in any
      right-hand side. Equivalent to `all("q")`. A state is only placed here by
      `set_category(name, "q")` or automatically with the constructor option
      `"detect_quad"`.

      \snippetdoc dae_builder.dox L_2fw

      \sa set_category, x, nq

      \identifier{2fw} */
  std::vector<std::string> q() const {return all("q");}

  /** \brief Input expressions for a specific category

      The symbolic expressions of the variables of an input category, in category order.

      \param cat One of `"t"`, `"c"`, `"p"`, `"d"`, `"w"`, `"u"`, `"x"`, `"z"`, `"q"`;
        an output category such as `"ode"` is an error
      \return List of (column vector) expressions, one per variable; empty when the
        category is empty

      \lang{python}
      \doctest
      >>> dae = DaeBuilder("m")
      >>> x = dae.add("x")
      >>> z = dae.add("z")
      >>> u = dae.add("u", "input")
      >>> dae.eq(dae.der(x), -x + z*u)
      >>> dae.eq(0, x - 2*z)
      >>> dae.inputs("x"), dae.inputs("z"), dae.inputs("u"), dae.inputs("p")
      ([MX(x)], [MX(z)], [MX(u)], [])
      >>> try:
      ...   dae.inputs("ode")
      ... except Exception as e:
      ...   print("not an input category" in str(e))
      True
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z'); u = dae.add('u', 'input');
      >> dae.eq(dae.der(x), -x + z*u); dae.eq(0, x - 2*z);
      >> cellfun(@disp, dae.inputs('x')), cellfun(@disp, dae.inputs('z'))
      x
      z
      >> cellfun(@disp, dae.inputs('u')), disp(numel(dae.inputs('p')))
      u
      0
      >> try, dae.inputs('ode'); catch e, disp(contains(e.message, 'not an input category')); end
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> dae = ca.DaeBuilder("m");
      julia> x = ca.add(dae, "x");
      julia> z = ca.add(dae, "z");
      julia> u = ca.add(dae, "u", "input");
      julia> ca.eq(dae, ca.der(dae, x), -x + z*u)
      julia> ca.eq(dae, 0, x - 2*z)
      julia> ca.inputs(dae, "x"), ca.inputs(dae, "z"), ca.inputs(dae, "u"), ca.inputs(dae, "p")
      (MX[x], MX[z], MX[u], MX[])
      julia> try
                 ca.inputs(dae, "ode")
             catch e
                 println(occursin("not an input category", sprint(showerror, e)))
             end
      true
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> DaeBuilder dae = ca.DaeBuilder("m");
      jshell> MX x = dae.add("x");
      jshell> MX z = dae.add("z");
      jshell> MX u = dae.add("u", "input");
      jshell> dae.eq(dae.der(x), x.unaryMinus().plus(z.times(u)));
      jshell> dae.eq(0, x.minus(ca.times(2, z)));
      jshell> List.of(dae.inputs("x"), dae.inputs("z"), dae.inputs("u"), dae.inputs("p"))
      [[x], [z], [u], []]
      jshell> dae.inputs("ode")
      |  Exception org.casadi.CasadiException: ...not an input category...
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const dae = ca.DaeBuilder("m");
      > const x = dae.add("x");
      > const z = dae.add("z");
      > const u = dae.add("u", "input");
      > dae.eq(dae.der(x), ca.minus(ca.times(z, u), x));
      > dae.eq(0, ca.minus(x, ca.times(2, z)));
      > [dae.inputs("x"), dae.inputs("z"), dae.inputs("u"), dae.inputs("p")]
      [ [ x ], [ z ], [ u ], [] ]
      > dae.inputs("ode")
      Uncaught Error: ...not an input category...
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var dae = ca.DaeBuilder("m");
      > MX x = dae.add("x"), z = dae.add("z"), u = dae.add("u", "input");
      > dae.eq(dae.der(x), -x + z*u);
      > dae.eq(0, x - 2*z);
      > (dae.inputs("x"), dae.inputs("z"), dae.inputs("u"), dae.inputs("p"))
      ([x], [z], [u], [])
      > dae.inputs("ode")
      CasADi.SwigException: ...not an input category...
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let dae = ca::DaeBuilder::new("m");
      let x = dae.add("x");
      let z = dae.add("z");
      let u = dae.add_causality("u", "input");
      dae.eq(dae.der_with(&x), -&x + &z * &u);
      dae.eq(0.0, &x - 2.0 * &z);
      println!("{:?}", (dae.inputs("x"), dae.inputs("z"), dae.inputs("u"), dae.inputs("p")));
      //> ([x], [z], [u], [])
      let e = ca::catch(|| dae.inputs("ode")).unwrap_err();
      println!("{}", e.message.contains("not an input category"));
      //> true
      \enddoctest
      \endlang

      \sa outputs, var, all

      \identifier{2fx} */
  std::vector<MX> inputs(const std::string& cat) const;

  /** \brief Output expressions for a specific category

      The defining expressions of an equation category, in the order of the corresponding
      input category: `"ode"` (right-hand sides of the states `x`), `"alg"` (residuals),
      `"quad"` (right-hand sides of `q`), `"zero"` (zero-crossing functions of the when
      equations), `"ddef"` and `"wdef"` (binding expressions of `d` and `w`), `"y"`
      (expressions of the outputs).

      \param cat One of the output categories above; an input category is an error
      \return List of expressions, empty when the category is empty

      \snippetdoc dae_builder.dox L_2fy

      \sa inputs, wdef, ddef, create

      \identifier{2fy} */
  std::vector<MX> outputs(const std::string& cat) const;

#ifdef WITH_DEPRECATED_FEATURES
  /// [DEPRECATED] Replaced with outputs("ode")
  std::vector<MX> ode() const {return outputs("ode");}

  /// [DEPRECATED] Replaced with outputs("alg")
  std::vector<MX> alg() const {return outputs("alg");}

  /// [DEPRECATED] Replaced with outputs("quad")
  std::vector<MX> quad() const {return outputs("quad");}

  /// [DEPRECATED] Replaced with outputs("zero")
  std::vector<MX> zero() const {return outputs("zero");}

  /// [DEPRECATED] Replaced with outputs("y")
  std::vector<MX> ydef() const {return outputs("y");}

  /// [DEPRECATED] Replaced with set_all("y", name)
  void set_y(const std::vector<std::string>& name) {set_all("y", name);}
#endif // WITH_DEPRECATED_FEATURES

  /** \brief Free controls

      Names of the variables of category `u` (causality `"input"`), in category order.
      Equivalent to `all("u")`.

      \sa p, nu, set_category

      \identifier{5n} */
  std::vector<std::string> u() const {return all("u");}

  /** \brief Parameters

      Names of the variables of category `p` (causality `"parameter"`, variability
      `"tunable"`, floating-point type), in category order. Equivalent to `all("p")`.

      \snippetdoc dae_builder.dox L_5o

      \sa c, u, np, set_variability

      \identifier{5o} */
  std::vector<std::string> p() const {return all("p");}

  /** \brief Named constants

      Names of the variables of category `c` (fixed parameters and constants), in category
      order. Equivalent to `all("c")`. Constants are never function inputs: `create`
      substitutes their current value, see `set`.

      \sa p, cdef, set, nc

      \identifier{5p} */
  std::vector<std::string> c() const {return all("c");}

  /** \brief Definitions of named constants

      The binding expressions of the constants `c`, one per entry of `c()`. Only constants
      that have a binding equation (imported from a symbolic model description) are
      supported; a constant without one raises an error.

      \sa c, ddef, wdef

      \identifier{5q} */
  std::vector<MX> cdef() const;

  /** \brief Dependent parameters

      Names of the variables of category `d` (causality `"calculatedParameter"`, or
      `"local"` with `"fixed"`/`"tunable"` variability), in category order. Equivalent to
      `all("d")`. They are defined by binding equations and are calculated by
      `dependent_fun`.

      \sa ddef, dependent_fun, nd

      \identifier{5r} */
  std::vector<std::string> d() const {return all("d");}

  /** \brief Definitions of dependent parameters

      The binding expressions of the dependent parameters, one per entry of `d()`.
      Interdependencies are allowed but must be non-cyclic (see `sort`). Equivalent to
      `outputs("ddef")`. A dependent parameter without a binding equation raises an error.

      \sa d, wdef, sort, eliminate

      \identifier{5s} */
  std::vector<MX> ddef() const;

  /** \brief Dependent variables

      Names of the variables of category `w`, in category order. Equivalent to `all("w")`.
      A variable becomes dependent when it is the left-hand side of an explicit equation
      `eq(v, expr)`; the derivative variables `der(x)` of the states are dependent variables
      too.

      \snippetdoc dae_builder.dox L_5t

      \sa wdef, dependent_fun, eliminate, nw

      \identifier{5t} */
  std::vector<std::string> w() const {return all("w");}

  /** \brief Dependent variables and corresponding definitions

      The binding expressions of the dependent variables, one per entry of `w()`.
      Interdependencies are allowed but must be non-cyclic (see `sort`). Equivalent to
      `outputs("wdef")`.

      \sa w, ddef, sort, eliminate

      \identifier{5u} */
  std::vector<MX> wdef() const;

  /** \brief Initial conditions, left-hand-side

      The variable expressions that have an initial equation, in the order the equations
      were set with `set_init`; `init_rhs()` holds the matching right-hand sides.

      \snippetdoc dae_builder.dox L_2b1

      \sa init_rhs, set_init

      \identifier{2b1} */
  std::vector<MX> init_lhs() const;

  /** \brief Initial conditions, right-hand-side

      The right-hand sides of the initial equations, matching `init_lhs()`.

      \sa init_lhs, set_init

      \identifier{2b2} */
  std::vector<MX> init_rhs() const;

#ifdef WITH_DEPRECATED_FEATURES
  /// [DEPRECATED] Renamed "y"
  std::vector<std::string> outputs() const {return y();}

  /// [DEPRECATED] Renamed "der"
  std::vector<std::string> derivatives() const {return der();}
#endif // WITH_DEPRECATED_FEATURES

  /** \brief Model structure: initial unknowns

      Names of the variables listed under `InitialUnknowns` in the model structure of an
      imported model description. Empty for a symbolically constructed model.

      \sa load_fmi_description, der

      \identifier{63} */
  std::vector<std::string> initial_unknowns() const;

  /** @name Variables and equations */
  ///@{

  /** \brief Is there a time variable?

      True when an independent variable has been declared explicitly (or imported), i.e.
      when `t_new()` is non-empty.

      \sa time, t_new

      \identifier{64} */
  bool has_t() const;

  /** \brief Differential states

      Number of variables of category `x`, i.e. the length of `x()`. Vector-valued
      variables count once.

      \snippetdoc dae_builder.dox L_65

      \sa x

      \identifier{65} */
  casadi_int nx() const;

  /** \brief Algebraic variables

      Number of variables of category `z`, i.e. the length of `z()`.

      \sa z

      \identifier{66} */
  casadi_int nz() const;

  /** \brief Quadrature states

      Number of variables of category `q`, i.e. the length of `q()`.

      \sa q

      \identifier{67} */
  casadi_int nq() const;

  /** \brief Zero-crossing functions

      Number of event indicators, one per `when` equation; the length of
      `outputs("zero")`.

      \sa when, transition

      \identifier{2cb} */
  casadi_int nzero() const;

  /** \brief Output variables

      Number of output variables, i.e. the length of `y()`.

      \sa y

      \identifier{68} */
  casadi_int ny() const;

  /** \brief Free controls

      Number of variables of category `u`, i.e. the length of `u()`.

      \sa u

      \identifier{69} */
  casadi_int nu() const;

  /** \brief Parameters

      Number of variables of category `p`, i.e. the length of `p()`.

      \sa p

      \identifier{6a} */
  casadi_int np() const;

  /** \brief Named constants

      Number of variables of category `c`, i.e. the length of `c()`.

      \sa c

      \identifier{6b} */
  casadi_int nc() const;

  /** \brief Dependent parameters

      Number of variables of category `d`, i.e. the length of `d()`.

      \sa d

      \identifier{6c} */
  casadi_int nd() const;

  /** \brief Dependent variables

      Number of variables of category `w`, i.e. the length of `w()`.

      \sa w

      \identifier{6d} */
  casadi_int nw() const;
  ///@}

  /** @name Symbolic modeling
   *  Formulate a dynamic system model
   */
  ///@{

  /** \brief Add a new model variable

      Creates a variable with FMI 3.0 causality and variability and returns its symbolic
      expression, a dense column vector with `numel` elements (the product of the
      dimensions). The category follows from causality and variability and may change later
      when equations are added:

      - `"parameter"`: `"tunable"` gives `p` (`c` for non-floating-point types),
        `"fixed"` gives `c`; other variabilities are an error
      - `"calculatedParameter"`: `d`; requires `"fixed"` or `"tunable"`
      - `"input"`: `u`; requires `"continuous"` or `"discrete"`
      - `"output"` and `"local"`: `"constant"` gives `c`, `"discrete"` gives a state `x`
        with zero derivative, `"continuous"` gives `z` until an equation defines the
        variable (`w`) or its derivative (`x`); `"local"` also accepts `"fixed"` and
        `"tunable"` (`d`)
      - `"independent"`: `t`; requires `"continuous"`, at most one per model

      Variables with causality `"output"` are additionally listed in `y()`. Unless the first
      variable is the independent one, a hidden variable `"time"` is created first.

      \param name Unique variable name; reusing a name is an error
      \param causality `"parameter"`, `"calculatedParameter"`, `"input"`, `"output"`,
        `"local"` or `"independent"`
      \param variability `"constant"`, `"fixed"`, `"tunable"`, `"discrete"` or
        `"continuous"`
      \param opts Attributes (any other key is an error):
        - `"dimension"` (list of int, `[1]`): shape; a zero entry gives an array without
          elements
        - `"type"` (string, `"Float64"`): FMI 3 type, e.g. `"Float32"`, `"Int32"`,
          `"Boolean"`, `"String"`
        - `"start"` (double or list): start value, scalar is broadcast; also sets the
          current value, see `get`
        - `"min"`, `"max"`, `"nominal"` (double): bounds and scaling
        - `"initial"` (string): `"exact"`, `"approx"`, `"calculated"` or `"na"`;
          default per FMI from causality and variability
        - `"description"`, `"unit"`, `"display_unit"` (string): meta data
      \return Symbolic expression of the new variable, named like the variable

      \snippetdoc dae_builder.dox L_2kp

      \sa eq, der, var, category, set_category

      \identifier{2kp} */
  MX add(const std::string& name,
    const std::string& causality,
    const std::string& variability,
    const Dict& opts=Dict());

  /** \brief Add a new model variable, default variability

      The variability follows the FMI 3.0 default: `"fixed"` for parameters and
      calculated parameters, `"continuous"` for floating-point variables and `"discrete"`
      for any other type (see the `"type"` option).

      \identifier{2kq} */
  MX add(const std::string& name,
    const std::string& causality,
    const Dict& opts=Dict());

  /** \brief Add a new model variable, default variability and causality

      The causality defaults to `"local"`; the variability follows from the type as above,
      so a plain `add(name)` gives a continuous local variable of category `z`.

      \identifier{2kr} */
  MX add(const std::string& name,
    const Dict& opts=Dict());

  /** \brief Add a new model variable, symbolic expression already available

      Registers an existing symbolic primitive instead of creating a new one. \p expr must
      be a pure symbol (`is_symbolic()`) whose name equals \p name; anything else is an
      error. The dimension attribute is not taken from the expression.

      \identifier{2ks} */
  void add(const std::string& name,
    const std::string& causality,
    const std::string& variability,
    const MX& expr,
    const Dict& opts=Dict());

  /** \brief Add a simple equation

      Adds the equation `lhs == rhs` and reclassifies variables accordingly:

      - `lhs` is the derivative of a state (`der(x)`): the equation becomes the ODE of `x`,
        which moves from `z` to `x`; `der(x)` becomes a dependent variable `w`
      - `lhs` is a variable of category `z`: the equation is its binding equation and the
        variable moves to `w`; it must not have a binding equation already
      - `lhs` is a concatenation of such variables: split into one equation per component
      - `lhs` is anything else, typically `0`: an implicit (algebraic) equation
        `0 == lhs - rhs` is added to `outputs("alg")`; a second equation for a variable
        that already has a binding equation is treated this way too

      A derivative `der(x)` that appears in `rhs` before it was defined is replaced by a
      new algebraic variable `der_x` with the trivial ODE `der(x) == der_x`, keeping the
      DAE semi-explicit. Scalar sides are broadcast to the length of the other side;
      sparse sides are densified. Variables appearing in `rhs` are marked as used, so a
      quadrature state `q` referenced there becomes a regular state `x`.

      \param lhs Column vector expression; a parameter, constant or state as left-hand
        side is an error
      \param rhs Column vector expression in model variables only; dimensions must match
        after broadcasting
      \param opts Must be empty

      \snippetdoc dae_builder.dox L_2kt

      \sa der, when, set_init, add

      \identifier{2kt} */
  void eq(const MX& lhs, const MX& rhs, const Dict& opts=Dict());

  /** \brief Add when equations

      Adds an event: whenever the zero-crossing function of \p cond becomes negative, the
      assignments in \p eqs are executed. The condition must be a strict inequality
      `a < b` (or `a > b`); it is stored as the zero-crossing function `a - b` in
      `outputs("zero")`. The event transition can be obtained with `transition`.

      \param cond Strict inequality between model expressions; `<=` or any other
        expression is an error
      \param eqs Names returned by `reinit` or `assign`; may be empty
      \param opts Must be empty

      \snippetdoc dae_builder.dox L_2ku

      \sa reinit, assign, transition, nzero

      \identifier{2ku} */
  void when(const MX& cond, const std::vector<std::string>& eqs, const Dict& opts=Dict());

  /** \brief Assignment inside a when-equation or if-else equation

      Creates a helper variable holding the expression \p val assigned to the variable
      \p name when the event fires, and returns the helper's name for use in `when`.
      Intended for discrete-valued variables; `reinit` is the counterpart for continuous
      states.

      \param name Model variable that receives the value
      \param val Expression in model variables
      \return Name of the created assignment variable, e.g. `__assign__b__`

      \snippetdoc dae_builder.dox L_2kv

      \sa when, reinit

      \identifier{2kv} */
  std::string assign(const std::string& name, const MX& val);

  /** \brief Reinitialize a state inside when-equations

      Creates a helper variable holding the new value \p val of the state \p name after the
      event, and returns the helper's name for use in `when`. Use `pre(v)` for the value
      before the event (currently an identity mapping).

      \param name Model variable that is reinitialized
      \param val Expression in model variables
      \return Name of the created variable, e.g. `__reinit__v__0`

      \snippetdoc dae_builder.dox L_2kw

      \sa when, assign, pre

      \identifier{2kw} */
  std::string reinit(const std::string& name, const MX& val);

  /** \brief Specify the initial equation for a variable

      Sets `name == init_rhs` as initial equation, replacing any previous one for the same
      variable. An empty \p init_rhs removes the initial equation.

      \param name Model variable
      \param init_rhs Expression in model variables, or an empty expression to remove

      \snippetdoc dae_builder.dox L_2kx

      \sa init_lhs, init_rhs

      \identifier{2kx} */
  void set_init(const std::string& name, const MX& init_rhs);

  /** \brief Check if dimensions match

      Raises an error if there is more than one independent variable or if it is not
      scalar. Called by `disp` with `more` set and by `add_lc`.

      \snippetdoc dae_builder.dox L_2ky

      \identifier{2ky} */
  void sanity_check() const;
  ///@}

  /** \brief Reorder variables in a category

      Replaces the ordering of a category by \p v, which must be a permutation of the
      current members: a missing or extra name is an error. The ordering determines the
      order of the entries in the vectors used by `create` (e.g. of `x` and `ode`).

      \param cat Category name, e.g. `"x"`
      \param v All current members of the category, in the new order

      \snippetdoc dae_builder.dox L_2kz

      \sa set_all, all

      \identifier{2kz} */
  void reorder(const std::string& cat, const std::vector<std::string>& v);

  /** \brief Set all variables within a a category

      Makes \p name the complete, ordered content of category \p v, moving variables in and
      out as needed:

      - `"y"`: the listed variables get causality `"output"`, all other outputs become
        `"local"`
      - `"u"`, `"p"`, `"c"`: the listed variables are moved into the category with
        `set_category`; members not listed become constants `c` (for `"u"` and `"p"`)
      - `"x"`, `"q"`: the listed states are moved in; members not listed lose their
        category (they must not appear in any right-hand side)

      Other categories and duplicate names are an error. Names not permitted in the
      category raise the error of `set_category`.

      \param v Category name
      \param name Variables that should form the category, in order

      \snippetdoc dae_builder.dox L_2l0

      \sa reorder, set_category, set_causality

      \identifier{2l0} */
  void set_all(const std::string& v, const std::vector<std::string>& name);

  /** @name Manipulation
   *  Reformulate the dynamic optimization problem.
   */
  ///@{


  /** \brief Eliminate all dependent parameters

      Substitutes the variables of an acyclic category out of all model expressions:
      `"c"`, `"d"` or `"w"` (sorted first with `sort`). The variables keep existing but
      become `calculated` and the category is left empty. For `"q"` the quadrature states
      are turned into regular states `x` instead. Any other category is an error.

      \param cat `"c"`, `"d"`, `"w"` or `"q"`

      \snippetdoc dae_builder.dox L_2l1

      \sa sort, dependent_fun, lift

      \identifier{2l1} */
  void eliminate(const std::string& cat);

  /** \brief Sort dependent parameters

      Reorders an acyclic category (`"c"`, `"d"` or `"w"`) so that every variable comes
      after the ones it depends on, using a block triangular (Dulmage-Mendelsohn)
      decomposition of the dependency pattern. Vector-valued variables are treated as a
      unit. Other categories are an error.

      \param cat `"c"`, `"d"` or `"w"`

      \snippetdoc dae_builder.dox L_2l2

      \sa eliminate, reorder

      \identifier{2l2} */
  void sort(const std::string& cat);

  /** \brief Lift problem formulation by extracting shared subexpressions

      Scans the right-hand sides of the ODEs, quadratures and algebraic equations and
      replaces shared subexpressions and/or embedded function calls by new dependent
      variables named `w_<k>`, appended to `w` with their definitions. The lifted
      definitions become part of `wdef`; `create` with `"w"` as input then exposes them,
      and `create` with `lifted_calls` accounts for the calls in `jac_wdef_w` and Hessians.
      A warning is issued when `w` is non-empty already, which is the case as soon as a
      state has an ODE.

      \param lift_shared Lift subexpressions that are used more than once
      \param lift_calls Lift calls to embedded Function objects, including their arguments

      \snippetdoc dae_builder.dox L_2l3

      \sa eliminate, w, wdef

      \identifier{2l3} */
  void lift(bool lift_shared = true, bool lift_calls = true);

  /** \brief Prune unused controls

      Intended to drop the parameters `p` and/or controls `u` that do not appear in any
      model equation from their categories (the variables themselves remain).

      \param prune_p Consider the parameters `p`
      \param prune_u Consider the controls `u`

      \sa p, u

      \identifier{2l4} */
  void prune(bool prune_p = true, bool prune_u = true);

  /** \brief Identify iteration variables and residual equations using naming convention

      Variables named `res__<iv>` are interpreted as residual equations with iteration
      variable `<iv>` (optionally followed by `__<hold>` markers). The iteration variables
      are removed from `z` and `u` and appended to `z`, so that `z` and `alg` match up.
      Hold markers are not implemented and only produce a warning.

      \sa z, sort

      \identifier{2l5} */
  void tear();
  ///@}

  /** @name Functions
   *  Add or load auxiliary functions
   */
  ///@{

  /** \brief Add a function from loaded expressions

      Creates a Function mapping the model variables \p arg to the binding expressions of
      the dependent variables \p res and stores it in the instance. Stored functions are
      listed by `disp` and retrieved with `fun`.

      \param name Function name; must not exist yet
      \param arg Names of model variables used as inputs
      \param res Names of dependent variables `w`, whose definitions become the outputs;
        any other name is an error
      \param opts Function options
      \return The created function

      \snippetdoc dae_builder.dox L_2l6

      \sa fun, has_fun, gather_fun

      \identifier{2l6} */
  Function add_fun(const std::string& name,
                   const std::vector<std::string>& arg,
                   const std::vector<std::string>& res, const Dict& opts=Dict());

  /** \brief Add an already existing function

      Stores \p f under its own name; a stored function with the same name is an error.

      \snippetdoc dae_builder.dox L_2l7

      \identifier{2l7} */
  Function add_fun(const Function& f);

  /** \brief Add an external function

      Loads the function \p name from the compiled sources or shared library behind
      \p compiler (see `external`) and stores it.

      \identifier{2l8} */
  Function add_fun(const std::string& name, const Importer& compiler,
                   const Dict& opts=Dict());

  /** \brief Does a particular function already exist?

      True when a function with this name has been stored with `add_fun` or `gather_fun`.

      \sa fun, add_fun

      \identifier{2l9} */
  bool has_fun(const std::string& name) const;

  /** \brief Get function by name

      Returns the stored function with this name; an unknown name is an error.

      \snippetdoc dae_builder.dox L_2la

      \sa has_fun, add_fun

      \identifier{2la} */
  Function fun(const std::string& name) const;

  /// Get all functions
  std::vector<Function> fun() const;

  /** \brief Collect embedded functions from the expression graph

      Finds the Function objects called inside the model equations and stores them, so
      that they are listed by `fun()`. Functions whose name is already stored are skipped
      with a warning.

      \param max_depth How deep to look into nested function calls; `-1` for unlimited

      \snippetdoc dae_builder.dox L_2lb

      \sa fun, add_fun

      \identifier{2lb} */
  void gather_fun(casadi_int max_depth = -1);
///@}

  /** @name Import and export
   */
  ///@{
  /// Import existing problem from FMI/XML, alias of load_fmi_description
  void parse_fmi(const std::string& filename) {load_fmi_description(filename); }

  /** \brief Does the FMU provide support for analytic derivatives

      Reads the `providesDirectionalDerivatives` flag of an imported FMU. Calling it on a
      symbolic instance is an error.

      \sa symbolic, load_fmi_description

      \identifier{2lc} */
  bool provides_directional_derivatives() const;

  /// Does the FMU provide support for analytic derivatives (FMI 2 naming)
  bool provides_directional_derivative() const {return provides_directional_derivatives();}

  /** \brief Import problem description from FMI or XML

      Reads a `modelDescription.xml` (FMI 1.0, 2.0 or 3.0) into an empty instance: model
      variables with their attributes, the default experiment (`start_time` etc.), the
      model structure (`der`, `initial_unknowns`, dependencies used by `jac_sparsity`) and,
      for symbolic model descriptions, the equations. A standard FMU results in a
      non-symbolic instance whose functions call the FMU binary found in the FMU
      directory.
      The constructor with a path calls this for `<path>/modelDescription.xml`. An instance
      that already has variables, or a missing file, is an error.

      \param filename Path to the XML file

      \sa DaeBuilder, symbolic, provides_directional_derivatives

      \identifier{2ld} */
  void load_fmi_description(const std::string& filename);

  /** \brief Export instance into an FMU

      Generates the files of an FMI 3.0 model exchange FMU in the current directory: C code
      for the model equations and their derivatives (`<name>.c`, `<name>.h`), the FMI
      wrapper `<name>_wrap.c`, `buildDescription.xml`, `modelDescription.xml` and, with
      serialization, the oracle as `oracle.casadi` plus a layered-standard manifest.
      Quadrature states are not supported. The result maps each local file name to its
      path inside the FMU archive, ready for `compile_fmu` and `pack_fmu`.

      \param opts Options (any other key is an error):
        - `"no_warning"` (bool, false): suppress the "experimental" warning
        - `"with_serialization"` (bool, true): include the serialized oracle
      \return Map local file name to archive path

      \sa compile_fmu, pack_fmu, oracle

      \identifier{2le} */
  Dict export_fmu(const Dict& opts=Dict());

  /** \brief Compile the sources produced by export_fmu

      Compiles all `.c` entries of \p files (through one amalgamation translation unit)
      into a shared library `<name>.<ext>` in the current directory using an Importer
      plugin, and returns the map extended with the binary at its FMI 3 archive location
      `binaries/<platform>/`. The FMI 3 headers must be on the include path.

      \param files the {local_file -> archive path} map returned by export_fmu
      \param opts compile options: `"compiler"` (Importer plugin, default `"shell"`),
        `"compiler_options"` (options for that plugin), `"include_dirs"` (list of
        directories)
      \return the file map augmented with the amalgamation source and compiled binary

      \sa export_fmu, pack_fmu

      \identifier{2iq} */
  Dict compile_fmu(const Dict& files, const Dict& opts=Dict());

  /** \brief Pack files from export_fmu / compile_fmu into a single .fmu archive

      Zips the entries of \p files at their archive paths and removes the local files
      afterwards. Requires a build with `WITH_LIBZIP=ON`.

      \param files the {local_file -> archive path} map to pack
      \param opts packaging options: path (default '<name>.fmu')
      \return Path of the created archive

      \sa export_fmu, compile_fmu

      \identifier{2ir} */
  std::string pack_fmu(const Dict& files, const Dict& opts=Dict());

  /** \brief Add a named linear combination of output expressions

      Declares the name of a linear combination of output categories, so that `create` can
      produce its Hessian blocks `hess_<name>_<in1>_<in2>` with the multipliers
      `lam_<out>` as extra inputs.

      \param name Alphanumeric name
      \param f_out Output categories in the combination, e.g. `["ode", "alg"]`; must be
        non-empty without duplicates

      \lang{python}
      \doctest
      >>> dae = DaeBuilder("m")
      >>> x = dae.add("x")
      >>> z = dae.add("z")
      >>> dae.eq(dae.der(x), -x*z)
      >>> dae.eq(0, z - x**2)
      >>> dae.add_lc("gamma", ["ode", "alg"])
      >>> H = dae.create("H", ["x", "z", "lam_ode", "lam_alg"],
      ...                ["hess_gamma_x_x", "hess_gamma_x_z"])
      >>> H
      Function(H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction)
      >>> H(1, 2, 1, 1)
      (DM(2), DM(-1))
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z');
      >> dae.eq(dae.der(x), -x*z); dae.eq(0, z - x^2);
      >> dae.add_lc('gamma', {'ode', 'alg'});
      >> out = {'hess_gamma_x_x', 'hess_gamma_x_z'};
      >> H = dae.create('H', {'x', 'z', 'lam_ode', 'lam_alg'}, out); disp(H)
      H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction
      >> [Hxx, Hxz] = H(1, 2, 1, 1); disp(Hxx), disp(Hxz)
      2
      -1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> dae = ca.DaeBuilder("m");
      julia> x = ca.add(dae, "x");
      julia> z = ca.add(dae, "z");
      julia> ca.eq(dae, ca.der(dae, x), -x*z)
      julia> ca.eq(dae, 0, z - x^2)
      julia> ca.add_lc(dae, "gamma", ["ode", "alg"])
      julia> H = ca.create(dae, "H", ["x", "z", "lam_ode", "lam_alg"],
                           ["hess_gamma_x_x", "hess_gamma_x_z"])
      Function(H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction)
      julia> H(1, 2, 1, 1)
      (2, -1)
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> DaeBuilder dae = ca.DaeBuilder("m");
      jshell> MX x = dae.add("x");
      jshell> MX z = dae.add("z");
      jshell> dae.eq(dae.der(x), x.unaryMinus().times(z));
      jshell> dae.eq(0, z.minus(x.power(2)));
      jshell> dae.add_lc("gamma", List.of("ode", "alg"));
      jshell> Function H = dae.create("H", List.of("x", "z", "lam_ode", "lam_alg"),
         ...>                            List.of("hess_gamma_x_x", "hess_gamma_x_z"));
      jshell> H
      H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction
      jshell> H.invoke(1, 2, 1, 1)
      [2, -1]
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const dae = ca.DaeBuilder("m");
      > const x = dae.add("x");
      > const z = dae.add("z");
      > dae.eq(dae.der(x), ca.times(ca.minus(0, x), z));
      > dae.eq(0, ca.minus(z, ca.power(x, 2)));
      > dae.add_lc("gamma", ["ode", "alg"]);
      > const H = dae.create("H", ["x", "z", "lam_ode", "lam_alg"],
      ...   ["hess_gamma_x_x", "hess_gamma_x_z"]);
      > H
      H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction
      > H(1, 2, 1, 1)
      [ 2, -1 ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var dae = ca.DaeBuilder("m");
      > MX x = dae.add("x"), z = dae.add("z");
      > dae.eq(dae.der(x), -x*z);
      > dae.eq(0, z - ca.power(x, 2));
      > dae.add_lc("gamma", new[] { "ode", "alg" });
      > var H = dae.create("H", new[] { "x", "z", "lam_ode", "lam_alg" },
      .                   new[] { "hess_gamma_x_x", "hess_gamma_x_z" });
      > H
      H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction
      > H.call([1, 2, 1, 1])
      [2, -1]
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let dae = ca::DaeBuilder::new("m");
      let x = dae.add("x");
      let z = dae.add("z");
      dae.eq(dae.der_with(&x), -&x * &z);
      dae.eq(0.0, &z - ca::power(&x, 2.0));
      dae.add_lc("gamma", vec!["ode", "alg"]);
      let hf = dae.create_io("H", vec!["x", "z", "lam_ode", "lam_alg"], vec!["hess_gamma_x_x", "hess_gamma_x_z"]);
      println!("{hf}");
      //> H:(x,z,lam_ode,lam_alg)->(hess_gamma_x_x,hess_gamma_x_z) MXFunction
      let r: (ca::DM, ca::DM) = hf.eval((1.0, 2.0, 1.0, 1.0));
      println!("{:?}", r);
      //> (2, -1)
      \enddoctest
      \endlang

      \sa create

      \identifier{2lf} */
  void add_lc(const std::string& name, const std::vector<std::string>& f_out);

  /** \brief Construct a function object, legacy syntax

      Same as the overload with options, but with the flags `sx` (expand to an SX function)
      and `lifted_calls` (account for function calls lifted into `w`, see `lift`) instead;
      neither is available for an imported FMU.

      \identifier{2lg} */
  Function create(const std::string& fname,
    const std::vector<std::string>& name_in,
    const std::vector<std::string>& name_out, bool sx, bool lifted_calls = false) const;

  /** \brief  Construct a function object, names provided

      The function factory: builds a Function whose inputs are variable categories and
      whose outputs are equation categories or derivatives of them. Inputs are any of
      `t`, `p`, `d`, `u`, `x`, `z`, `q`, `w`; constants `c` are never inputs, their current
      values (see `set`) are substituted. Outputs are `ode`, `alg`, `quad`, `zero`, `ddef`,
      `wdef`, `y`. Dependent variables `w` and parameters `d` not given as inputs are
      substituted out. Derivative outputs use the Function factory naming with
      underscores: `jac_ode_x` (Jacobian block) or `hess_<lc>_x_x` for a linear
      combination declared with `add_lc`, with the multipliers `lam_ode`, `lam_alg`, ...
      as inputs. The created function is a snapshot: later changes to the instance do not
      affect it. For an imported FMU the function evaluates the FMU binary.

      \param name    Name assigned to the resulting function object
      \param name_in   Names of all the inputs
      \param name_out  Names of all the outputs
      \param opts    Optional settings: Function options for a symbolic model; for an FMU
        also `"aux"` (names of variables reported in `stats()` after evaluation),
        `"enable_ad"`, `"parallelization"` and the other FmuFunction options

      \lang{python}
      \doctest
      >>> dae = DaeBuilder("m")
      >>> x = dae.add("x")
      >>> z = dae.add("z")
      >>> u = dae.add("u", "input")
      >>> p = dae.add("p", "parameter", "tunable")
      >>> c = dae.add("c", "parameter", "fixed", dict(start=3))
      >>> w = dae.add("w")
      >>> y = dae.add("y", "output")
      >>> dae.eq(dae.der(x), -c*x + z*u)
      >>> dae.eq(0, x - p*z**2)
      >>> dae.eq(w, x + z)
      >>> dae.eq(y, w**2)
      >>> f = dae.create("f", ["x", "z", "u", "p"], ["ode", "alg", "y"])
      >>> f
      Function(f:(x,z,u,p)->(ode,alg,y) MXFunction)
      >>> f(1, 2, 3, 4)
      (DM(3), DM(15), DM(9))
      >>> J = dae.create("J", ["x", "z", "u", "p"], ["jac_ode_x", "jac_alg_z"])
      >>> J(1, 2, 3, 4)
      (DM(-3), DM(16))
      >>> dae.create("g", ["x", "z", "w"], ["ode", "wdef"])
      Function(g:(x,z,w[3])->(ode,wdef[3]) MXFunction)
      >>> dae.create("s", ["x", "z", "u", "p"], ["ode"], True)
      Function(s:(x,z,u,p)->(ode) SXFunction)
      >>> try:
      ...   dae.create("f", ["x", "z", "c"], ["ode"])
      ... except Exception as e:
      ...   print('Cannot process "c" as input' in str(e))
      True
      >>> try:
      ...   dae.create("f", ["x", "z"], ["w"])
      ... except Exception as e:
      ...   print('Cannot process "w" as output' in str(e))
      True
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> dae = DaeBuilder('m'); x = dae.add('x'); z = dae.add('z'); u = dae.add('u', 'input');
      >> p = dae.add('p', 'parameter', 'tunable');
      >> c = dae.add('c', 'parameter', 'fixed', struct('start', 3));
      >> w = dae.add('w'); y = dae.add('y', 'output');
      >> dae.eq(dae.der(x), -c*x + z*u); dae.eq(0, x - p*z^2);
      >> dae.eq(w, x + z); dae.eq(y, w^2);
      >> f = dae.create('f', {'x', 'z', 'u', 'p'}, {'ode', 'alg', 'y'}); disp(f)
      f:(x,z,u,p)->(ode,alg,y) MXFunction
      >> [ode, alg, yval] = f(1, 2, 3, 4); disp(ode), disp(alg), disp(yval)
      3
      15
      9
      >> J = dae.create('J', {'x', 'z', 'u', 'p'}, {'jac_ode_x', 'jac_alg_z'});
      >> [J_ode_x, J_alg_z] = J(1, 2, 3, 4); disp(J_ode_x), disp(J_alg_z)
      -3
      16
      >> dae.create('g', {'x', 'z', 'w'}, {'ode', 'wdef'})
      g:(x,z,w[3])->(ode,wdef[3]) MXFunction
      >> dae.create('s', {'x', 'z', 'u', 'p'}, {'ode'}, true)
      s:(x,z,u,p)->(ode) SXFunction
      >> try, dae.create('f', {'x', 'z', 'c'}, {'ode'}); catch e, msg = e.message; end
      >> contains(msg, 'Cannot process "c" as input')
      1
      >> try, dae.create('f', {'x', 'z'}, {'w'}); catch e, msg = e.message; end
      >> contains(msg, 'Cannot process "w" as output')
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> dae = ca.DaeBuilder("m");
      julia> x = ca.add(dae, "x");
      julia> z = ca.add(dae, "z");
      julia> u = ca.add(dae, "u", "input");
      julia> p = ca.add(dae, "p", "parameter", "tunable");
      julia> c = ca.add(dae, "c", "parameter", "fixed", Dict("start" => 3));
      julia> w = ca.add(dae, "w");
      julia> y = ca.add(dae, "y", "output");
      julia> ca.eq(dae, ca.der(dae, x), -c*x + z*u)
      julia> ca.eq(dae, 0, x - p*z^2)
      julia> ca.eq(dae, w, x + z)
      julia> ca.eq(dae, y, w^2)
      julia> f = ca.create(dae, "f", ["x", "z", "u", "p"], ["ode", "alg", "y"])
      Function(f:(x,z,u,p)->(ode,alg,y) MXFunction)
      julia> f(1, 2, 3, 4)
      (3, 15, 9)
      julia> J = ca.create(dae, "J", ["x", "z", "u", "p"], ["jac_ode_x", "jac_alg_z"]);
      julia> J(1, 2, 3, 4)
      (-3, 16)
      julia> ca.create(dae, "g", ["x", "z", "w"], ["ode", "wdef"])
      Function(g:(x,z,w[3])->(ode,wdef[3]) MXFunction)
      julia> ca.create(dae, "s", ["x", "z", "u", "p"], ["ode"], true)
      Function(s:(x,z,u,p)->(ode) SXFunction)
      julia> try
                 ca.create(dae, "f", ["x", "z", "c"], ["ode"])
             catch e
                 println(occursin("Cannot process \"c\" as input", sprint(showerror, e)))
             end
      true
      julia> try
                 ca.create(dae, "f", ["x", "z"], ["w"])
             catch e
                 println(occursin("Cannot process \"w\" as output", sprint(showerror, e)))
             end
      true
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> DaeBuilder dae = ca.DaeBuilder("m");
      jshell> MX x = dae.add("x");
      jshell> MX z = dae.add("z");
      jshell> MX u = dae.add("u", "input");
      jshell> MX p = dae.add("p", "parameter", "tunable");
      jshell> MX c = dae.add("c", "parameter", "fixed", Map.of("start", 3));
      jshell> MX w = dae.add("w");
      jshell> MX y = dae.add("y", "output");
      jshell> dae.eq(dae.der(x), c.unaryMinus().times(x).plus(z.times(u)));
      jshell> dae.eq(0, x.minus(p.times(z.power(2))));
      jshell> dae.eq(w, x.plus(z));
      jshell> dae.eq(y, w.power(2));
      jshell> Function f = dae.create("f", List.of("x", "z", "u", "p"), List.of("ode", "alg", "y"));
      jshell> f
      f:(x,z,u,p)->(ode,alg,y) MXFunction
      jshell> f.invoke(1, 2, 3, 4)
      [3, 15, 9]
      jshell> Function J = dae.create("J", List.of("x", "z", "u", "p"), List.of("jac_ode_x", "jac_alg_z"));
      jshell> J.invoke(1, 2, 3, 4)
      [-3, 16]
      jshell> dae.create("g", List.of("x", "z", "w"), List.of("ode", "wdef"))
      g:(x,z,w[3])->(ode,wdef[3]) MXFunction
      jshell> dae.create("s", List.of("x", "z", "u", "p"), List.of("ode"), true)
      s:(x,z,u,p)->(ode) SXFunction
      jshell> dae.create("f", List.of("x", "z", "c"), List.of("ode"))
      |  Exception org.casadi.CasadiException: ...Cannot process "c" as input...
      jshell> dae.create("f", List.of("x", "z"), List.of("w"))
      |  Exception org.casadi.CasadiException: ...Cannot process "w" as output...
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const dae = ca.DaeBuilder("m");
      > const x = dae.add("x");
      > const z = dae.add("z");
      > const u = dae.add("u", "input");
      > const p = dae.add("p", "parameter", "tunable");
      > const c = dae.add("c", "parameter", "fixed", {start: 3});
      > const w = dae.add("w");
      > const y = dae.add("y", "output");
      > dae.eq(dae.der(x), ca.plus(ca.times(ca.minus(0, c), x), ca.times(z, u)));
      > dae.eq(0, ca.minus(x, ca.times(p, ca.power(z, 2))));
      > dae.eq(w, ca.plus(x, z));
      > dae.eq(y, ca.power(w, 2));
      > const f = dae.create("f", ["x", "z", "u", "p"], ["ode", "alg", "y"]);
      > f
      f:(x,z,u,p)->(ode,alg,y) MXFunction
      > f(1, 2, 3, 4)
      [ 3, 15, 9 ]
      > const J = dae.create("J", ["x", "z", "u", "p"], ["jac_ode_x", "jac_alg_z"]);
      > J(1, 2, 3, 4)
      [ -3, 16 ]
      > dae.create("g", ["x", "z", "w"], ["ode", "wdef"])
      g:(x,z,w[3])->(ode,wdef[3]) MXFunction
      > dae.create("s", ["x", "z", "u", "p"], ["ode"], true)
      s:(x,z,u,p)->(ode) SXFunction
      > dae.create("f", ["x", "z", "c"], ["ode"])
      Uncaught Error: ...Cannot process "c" as input...
      > dae.create("f", ["x", "z"], ["w"])
      Uncaught Error: ...Cannot process "w" as output...
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var dae = ca.DaeBuilder("m");
      > MX x = dae.add("x"), z = dae.add("z"), u = dae.add("u", "input");
      > MX p = dae.add("p", "parameter", "tunable");
      > MX c = dae.add("c", "parameter", "fixed", new Dict { ["start"] = 3 });
      > MX w = dae.add("w"), y = dae.add("y", "output");
      > dae.eq(dae.der(x), -c*x + z*u);
      > dae.eq(0, x - p*ca.power(z, 2));
      > dae.eq(w, x + z);
      > dae.eq(y, ca.power(w, 2));
      > var f = dae.create("f", new[] { "x", "z", "u", "p" }, new[] { "ode", "alg", "y" });
      > f
      f:(x,z,u,p)->(ode,alg,y) MXFunction
      > f.call([1, 2, 3, 4])
      [3, 15, 9]
      > var J = dae.create("J", new[] { "x", "z", "u", "p" }, new[] { "jac_ode_x", "jac_alg_z" });
      > J.call([1, 2, 3, 4])
      [-3, 16]
      > dae.create("g", new[] { "x", "z", "w" }, new[] { "ode", "wdef" })
      g:(x,z,w[3])->(ode,wdef[3]) MXFunction
      > dae.create("s", new[] { "x", "z", "u", "p" }, new[] { "ode" }, true)
      s:(x,z,u,p)->(ode) SXFunction
      > dae.create("f", new[] { "x", "z", "c" }, new[] { "ode" })
      CasADi.SwigException: ...Cannot process "c" as input...
      > dae.create("f", new[] { "x", "z" }, new[] { "w" })
      CasADi.SwigException: ...Cannot process "w" as output...
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let dae = ca::DaeBuilder::new("m");
      let x = dae.add("x");
      let z = dae.add("z");
      let u = dae.add_causality("u", "input");
      let p = dae.add_var("p", "parameter", "tunable");
      let c = dae.add_var_with("c", "parameter", "fixed", dict!{"start" => 3});
      let w = dae.add("w");
      let y = dae.add_causality("y", "output");
      dae.eq(dae.der_with(&x), -&c * &x + &z * &u);
      dae.eq(0.0, &x - &p * ca::power(&z, 2.0));
      dae.eq(&w, &x + &z);
      dae.eq(&y, ca::power(&w, 2.0));
      let f = dae.create_io("f", vec!["x", "z", "u", "p"], vec!["ode", "alg", "y"]);
      println!("{f}");
      //> f:(x,z,u,p)->(ode,alg,y) MXFunction
      let r: (ca::DM, ca::DM, ca::DM) = f.eval((1.0, 2.0, 3.0, 4.0));
      println!("{:?}", r);
      //> (3, 15, 9)
      let jf = dae.create_io("J", vec!["x", "z", "u", "p"], vec!["jac_ode_x", "jac_alg_z"]);
      let r: (ca::DM, ca::DM) = jf.eval((1.0, 2.0, 3.0, 4.0));
      println!("{:?}", r);
      //> (-3, 16)
      println!("{}", dae.create_io("g", vec!["x", "z", "w"], vec!["ode", "wdef"]));
      //> g:(x,z,w[3])->(ode,wdef[3]) MXFunction
      println!("{}", dae.create_io("s", vec!["x", "z", "u", "p"], vec!["ode"]).expand());
      //> s:(x,z,u,p)->(ode) SXFunction
      let e = ca::catch(|| dae.create_io("f", vec!["x", "z", "c"], vec!["ode"])).unwrap_err();
      println!("{}", e.message.contains("Cannot process \"c\" as input"));
      //> true
      let e = ca::catch(|| dae.create_io("f", vec!["x", "z"], vec!["w"])).unwrap_err();
      println!("{}", e.message.contains("Cannot process \"w\" as output"));
      //> true
      \enddoctest
      \endlang

      \sa oracle, add_lc, dependent_fun, transition

      \identifier{6e} */
  Function create(const std::string& name,
    const std::vector<std::string>& name_in,
    const std::vector<std::string>& name_out,
    const Dict& opts=Dict()) const;
  ///@}

  /** \brief Create a function with standard integrator DAE signature

      Shorthand for `create(fname, ["t", "x", "z", "p", "u"], ["ode", "alg", "quad",
      "zero"], opts)`: a function that can be passed directly to `integrator`. Empty
      categories give empty inputs or outputs.

      \param name    Name assigned to the resulting function object
      \param opts    Optional settings

      \snippetdoc dae_builder.dox L_2c0

      \sa transition

      \identifier{2c0} */
  Function create(const std::string& fname, const Dict& opts=Dict()) const;

  /** \brief Create a function with standard integrator DAE signature, default naming

      The function is named `<name>_dae`.

      \identifier{2c1} */
  Function create() const {return create(name() + "_dae");}

  /** \brief Construct a function for evaluating dependent parameters

      Builds a Function that calculates the dependent parameters `d` and/or dependent
      variables `w` from their binding equations, substituting the interdependencies out,
      with the given categories as inputs.

      \param fname Function name
      \param s_in Input categories; a category that is also an output is an error, and
        every variable the definitions depend on must be covered
      \param s_out `"d"`, `"w"` or both; anything else is an error
      \return Function with one (concatenated) output per entry of \p s_out

      \snippetdoc dae_builder.dox L_2lh

      \sa w, d, create, eliminate

      \identifier{2lh} */
  Function dependent_fun(const std::string& fname,
      const std::vector<std::string>& s_in,
      const std::vector<std::string>& s_out) const;

  /** \brief Construct a function describing transition at a specific events

      Builds a Function with inputs `t`, `x`, `z`, `p`, `u` and outputs `post_x`,
      `post_z`: the states after the event with index \p index (0-based, in the order the
      `when` equations were added). Dependent variables are substituted out.

      \param fname Function name
      \param index Event index; out of range is an error

      \snippetdoc dae_builder.dox L_2li

      \sa when, create

      \identifier{2li} */
  Function transition(const std::string& fname, casadi_int index) const;

  /** \brief Construct a function describing transition at any events

      Builds the event function expected by the `"transition"` option of `integrator`,
      with an event `index` as first input: for a single event the function of
      `transition(fname, 0)` with a dummy index input, for several events a `switch` over
      the per-event functions. Without when equations a null Function is returned.

      \snippetdoc dae_builder.dox L_2lj

      \sa when, create

      \identifier{2lj} */
  Function transition(const std::string& fname) const;

  /** \brief Construct an event transition function, default naming

      The function is named `<name>_transition`.

      \identifier{2lk} */
  Function transition() const {return transition(name() + "_transition");}

  ///@{
  /** \brief Get variable expression by name

      The symbolic expression of a model variable: a dense column vector with `numel`
      entries, named after the variable. An unknown name is an error. Also available via
      the call operator.

      \snippetdoc dae_builder.dox L_2ll

      \sa has, all, inputs

      \identifier{2ll} */
  MX var(const std::string& name) const;
  MX operator()(const std::string& name) const {return var(name);}
  ///@}

  /** \brief Model structure: All time derivatives

      Names of all derivative variables, in creation order: the `der(x)` variables created
      by `der` for a symbolic model, or the variables marked as derivatives in an imported
      model structure.

      \snippetdoc dae_builder.dox L_2fz

      \identifier{2fz} */
  std::vector<std::string> der() const;

  /** \brief Get the time derivative of model variables

      The names of the derivative variables of the given variables; a variable without a
      derivative variable is an error.

      \snippetdoc dae_builder.dox L_2lm

      \identifier{2lm} */
  std::vector<std::string> der(const std::vector<std::string>& name) const;

  ///@{
  /** \brief Differentiate an expression with respect to time

      For a model variable `x` the derivative variable `der(x)` is returned, created on
      first use (as an algebraic variable until `eq` gives it a defining equation). For a
      concatenation of variables the derivatives are concatenated; for a general expression
      the chain rule is applied through the derivatives of the variables it depends on. The
      derivative of the independent variable is 1 and that of parameters, constants,
      inputs and discrete variables is 0. The expression must be a column vector in model
      variables.

      \snippetdoc dae_builder.dox L_2ln

      \sa eq, der, var

      \identifier{2ln} */
  MX der(const MX& v) const;
  MX der(const MX& v);
  ///@}

  /** \brief Get the pre-variables of model variables

      Not implemented: returns the names unchanged, with a warning the first time.

      \sa reinit

      \identifier{2lo} */
  std::vector<std::string> pre(const std::vector<std::string>& name) const;

  /** \brief Get the pre-expression given variable expression

      Not implemented: returns the expression unchanged, with a warning the first time.
      Meant for the value of a variable just before an event, as in
      `reinit("v", -0.8*pre(v))`.

      \sa reinit, when

      \identifier{2lp} */
  MX pre(const MX& v) const;

  /** \brief Does a variable have a binding equation?

      A binding equation is the right-hand side of an explicit equation `eq(v, expr)`
      (or an imported one); dependent variables, dependent parameters and defined
      derivatives have one.

      \sa beq, eq

      \identifier{2lq} */
  bool has_beq(const std::string& name) const;

  /** \brief Get the binding equation for a variable

      The right-hand side of the explicit equation defining the variable; a variable
      without binding equation is an error.

      \snippetdoc dae_builder.dox L_2lr

      \sa has_beq, wdef

      \identifier{2lr} */
  MX beq(const std::string& name) const;

  ///@{
  /** \brief Get/set value reference

      The FMI value reference of a variable: imported from the model description, or by
      default the index of the variable in the instance.

      \snippetdoc dae_builder.dox L_2ls

      \identifier{2ls} */
  casadi_int value_reference(const std::string& name) const;
  void set_value_reference(const std::string& name, casadi_int val);
  ///@}

  ///@{
  /** \brief Get/set description

      Free-text description of a variable, also settable with the `"description"` option
      of `add`.

      \snippetdoc dae_builder.dox L_2lt

      \identifier{2lt} */
  std::string description(const std::string& name) const;
  void set_description(const std::string& name, const std::string& val);
  ///@}

  /** \brief Alias names of a variable

      The names of the `<Alias>` elements of a variable in the `modelDescription.xml` of an
      imported FMI 3.0 FMU: other names of the same variable (same value reference), with the
      same value. Empty for a variable without aliases, and for a symbolic instance.

      \sa value_reference, load_fmi_description

      \identifier{2qo} */
  std::vector<std::string> aliases(const std::string& name) const;

  ///@{
  /** \brief Get/set the type

      The variable type in FMI 3 naming (`"Float64"`, `"Float32"`, `"Int32"`, `"Boolean"`,
      `"String"`, ...) or, with \p fmi_version 2, in FMI 2 naming (`"real"`, `"integer"`,
      `"boolean"`, `"string"`, `"enum"`). Setting accepts FMI 3 names; other versions or
      names are an error.

      \snippetdoc dae_builder.dox L_2lu

      \identifier{2lu} */
  std::string type(const std::string& name, casadi_int fmi_version = 3) const;
  void set_type(const std::string& name, const std::string& val);
  ///@}

  /** \brief Get the causality

      One of `"parameter"`, `"calculatedParameter"`, `"input"`, `"output"`, `"local"`,
      `"independent"`.

      \snippetdoc dae_builder.dox L_2lv

      \sa set_causality, variability, category

      \identifier{2lv} */
  std::string causality(const std::string& name) const;

  /** \brief Which categories are possible for a variable?

      The categories `set_category` accepts for the variable given its current category
      and usage; an empty string stands for "no category". Controls, parameters and
      constants can be exchanged freely; states not used in any right-hand side can
      become quadrature states or lose their category.

      \snippetdoc dae_builder.dox L_2lw

      \sa category, set_category

      \identifier{2lw} */
  std::vector<std::string> categories(const std::string& name) const;

  /** \brief Set the causality, if permitted

      The following changes are permitted:

      - For controls `u` (variability `"continuous"`, causality `"input"`), free
        parameters `p` (variability `"tunable"`, causality `"parameter"`) and fixed
        parameters `c` (variability `"fixed"`, causality `"parameter"`), causality can only
        be changed indirectly, by updating the variability
      - Add or remove an output `y` by setting the causality to `"output"` or `"local"`,
        respectively

      No other changes are permitted.

      \snippetdoc dae_builder.dox L_2c2

      \sa causality, set_variability, set_category, set_all

      \identifier{2c2} */
  void set_causality(const std::string& name, const std::string& val);

  /** \brief Get the variability

      One of `"constant"`, `"fixed"`, `"tunable"`, `"discrete"`, `"continuous"`.

      \sa set_variability, causality

      \identifier{2lx} */
  std::string variability(const std::string& name) const;

  /** \brief Set the variability, if permitted

      For controls `u` (variability `"continuous"`, causality `"input"`), free parameters
      `p` (variability `"tunable"`, causality `"parameter"`) and fixed parameters `c`
      (variability `"fixed"`, causality `"parameter"`), update variability in order to
      change the category. Causality is updated accordingly.

      Other changes are not permitted.

      \snippetdoc dae_builder.dox L_2c3

      \sa variability, set_causality, set_category

      \identifier{2c3} */
  void set_variability(const std::string& name, const std::string& val);

  /** \brief Get the variable category

      One of `"t"`, `"c"`, `"p"`, `"d"`, `"w"`, `"u"`, `"x"`, `"z"`, `"q"`,
      `"calculated"` (internal helper variables), or an empty string for no category.

      \sa categories, set_category, causality, variability

      \identifier{2ly} */
  std::string category(const std::string& name) const;

  /** \brief Set the variable category, if permitted

      The following changes are permitted:

      - Controls `u` can be changed to/from tunable parameters `p` or fixed parameters `c`
      - Differential states that do not appear in the right-hand-sides can be changed
        between regular states `x`, quadrature states `q` and no category (empty string)
      - A state can be made the independent variable `t`, replacing the current one

      Other changes are not permitted. Causality and variability is updated accordingly.

      \snippetdoc dae_builder.dox L_2c4

      \sa category, categories, set_all

      \identifier{2c4} */
  void set_category(const std::string& name, const std::string& val);

  ///@{
  /** \brief Get/set the initial property

      The FMI `initial` attribute: `"exact"`, `"approx"`, `"calculated"` or `"na"`. The
      default follows from causality and variability per the FMI specification; it can be
      given with the `"initial"` option of `add`. Other values are an error.

      \snippetdoc dae_builder.dox L_2lz

      \identifier{2lz} */
  std::string initial(const std::string& name) const;
  void set_initial(const std::string& name, const std::string& val);
  ///@}

  ///@{
  /** \brief Get/set the unit

      Unit string of a variable, e.g. `"m/s"`; empty by default. Also settable with the
      `"unit"` option of `add`.

      \snippetdoc dae_builder.dox L_2m0

      \identifier{2m0} */
  std::string unit(const std::string& name) const;
  void set_unit(const std::string& name, const std::string& val);
  ///@}

  ///@{
  /** \brief Get/set the display unit

      Display unit string of a variable; empty by default. Also settable with the
      `"display_unit"` option of `add`.

      \identifier{2m1} */
  std::string display_unit(const std::string& name) const;
  void set_display_unit(const std::string& name, const std::string& val);
  ///@}

  /** \brief Get the number of elements of a variable

      Product of the dimensions, i.e. the length of the variable's column vector
      expression.

      \snippetdoc dae_builder.dox L_2m2

      \sa dimension, var

      \identifier{2m2} */
  casadi_int numel(const std::string& name) const;

  /** \brief Get the dimensions of a variable

      The `"dimension"` list given to `add` (default `[1]`). The expression is always
      flattened to a column vector.

      \sa numel

      \identifier{2m3} */
  std::vector<casadi_int> dimension(const std::string& name) const;

  /** \brief Get the start time

      Start time of the default experiment: imported from the model description or set
      with `set_start_time`; nan when unknown.

      \snippetdoc dae_builder.dox L_2m4

      \sa set_start_time, stop_time

      \identifier{2m4} */
  double start_time() const;

  /// Set the start time of the default experiment
  void set_start_time(double val);

  /// Get the stop time of the default experiment, nan when unknown
  double stop_time() const;

  /// Set the stop time of the default experiment
  void set_stop_time(double val);

  /// Get the tolerance of the default experiment, nan when unknown
  double tolerance() const;

  /// Set the tolerance of the default experiment
  void set_tolerance(double val);

  /// Get the step size of the default experiment, nan when unknown
  double step_size() const;

  /// Set the step size of the default experiment
  void set_step_size(double val);

  // The following routines are not needed in MATLAB and would cause ambiguity
  // Note that a multirow strings can be interpreted as a vector of strings
#if !(defined(SWIG) && defined(SWIGMATLAB))
  /** \brief Get the time derivative of model variables, single variable

      The name of the derivative variable of a single variable, e.g. `der(x)` for `x`.

      \identifier{2m5} */
  std::string der(const std::string& name) const;

  /// Get the pre-variables of model variables, single variable (not implemented)
  std::string pre(const std::string& name) const;

  /** \brief Get an attribute, single variable

      Numerical attribute of a scalar variable, selected by name: `"min"`, `"max"`,
      `"nominal"`, `"start"` or `"value"` (the current value, see `get`). Any other
      attribute name, or a non-scalar variable, is an error.

      \snippetdoc dae_builder.dox L_2m6

      \sa min, max, nominal, start, get

      \identifier{2m6} */
  double attribute(const std::string& a, const std::string& name) const;

  /// Set an attribute, single variable (vector-valued variables get all elements set)
  void set_attribute(const std::string& a, const std::string& name, double val);

  /** \brief Get the lower bound, single variable

      The `"min"` attribute; `-inf` by default. Only scalar variables are supported.

      \snippetdoc dae_builder.dox L_2m7

      \sa set_min, max, nominal

      \identifier{2m7} */
  double min(const std::string& name) const;

  /// Set the lower bound, single variable
  void set_min(const std::string& name, double val);

  /// Get the upper bound, single variable (`inf` by default)
  double max(const std::string& name) const;

  /// Set the upper bound, single variable
  void set_max(const std::string& name, double val);

  /// Get the nominal value, single variable (1 by default)
  double nominal(const std::string& name) const;

  /// Set the nominal value, single variable
  void set_nominal(const std::string& name, double val);

  /** \brief Get the start attribute, single variable

      The start values of a variable as a list with `numel` entries, also for scalars.

      \snippetdoc dae_builder.dox L_2m8

      \sa set_start, get

      \identifier{2m8} */
  std::vector<double> start(const std::string& name) const;

  /// Set the start attribute, single variable (all elements for a vector-valued variable)
  void set_start(const std::string& name, double val);

  /// Set the start attribute, vector argument (length `numel`, or 1 to broadcast)
  void set_start(const std::string& name, const std::vector<double>& val);

  /** \brief Clear all set values

      Resets the current value of every variable to nan (empty for string variables); the
      start attributes are kept.

      \sa set, get

      \identifier{2m9} */
  void reset();

  /** \brief Set the current value, single value

      The current value is what `get` returns and what `create` substitutes for the
      constants `c`; set it before creating functions. A variable's current value is
      initialized from its `"start"` option and is nan when unset. A vector-valued variable
      gets all elements set.

      \snippetdoc dae_builder.dox L_2ma

      The value of a constant is baked into the functions created afterwards:

      \snippetdoc dae_builder.dox L_2ma_2

      \sa get, reset, start, c

      \identifier{2ma} */
  void set(const std::string& name, double val);

  /// Set the current value, single value (string), for variables of type `"String"`
  void set(const std::string& name, const std::string& val);

  /** \brief Evaluate the values for a set of variables at the initial time, single value

      For a symbolic model the current value (see `set`): a number for a scalar, a list
      for a vector-valued variable, a string for a string variable; nan when unset. For an
      imported FMU the value is obtained by evaluating the FMU.

      \sa set, start

      \identifier{2mb} */
  GenericType get(const std::string& name) const;

  /** \brief Symbolic DAE instance?

      True for a symbolically constructed model (or a symbolic model description), false
      for an imported standard FMU whose equations live in a binary.

      \snippetdoc dae_builder.dox L_2mc

      \sa load_fmi_description, oracle

      \identifier{2mc} */
  bool symbolic() const;

#endif  // !SWIGMATLAB

  /// Get an attribute for several variables, concatenated (`"start"`/`"value"` per element)
  std::vector<double> attribute(const std::string& a, const std::vector<std::string>& name) const;

  /// Set an attribute, one value per variable or one value per element
  void set_attribute(const std::string& a, const std::vector<std::string>& name,
    const std::vector<double>& val);

  /// Get the lower bound for several (scalar) variables
  std::vector<double> min(const std::vector<std::string>& name) const;

  /// Set the lower bound for several variables
  void set_min(const std::vector<std::string>& name, const std::vector<double>& val);

  /// Get the upper bound for several (scalar) variables
  std::vector<double> max(const std::vector<std::string>& name) const;

  /// Set the upper bound for several variables
  void set_max(const std::vector<std::string>& name, const std::vector<double>& val);

  /// Get the nominal value for several (scalar) variables
  std::vector<double> nominal(const std::vector<std::string>& name) const;

  /// Set the nominal value for several variables
  void set_nominal(const std::vector<std::string>& name, const std::vector<double>& val);

  /// Get the start attribute for several variables, concatenated
  std::vector<double> start(const std::vector<std::string>& name) const;

  /** \brief Set the start attribute for several variables

      \p val holds either one value per variable (broadcast over the elements) or one value
      per element of all variables concatenated; any other length is an error.

      \identifier{2md} */
  void set_start(const std::vector<std::string>& name, const std::vector<double>& val);

  /// Set the current value for several variables (one per variable or one per element)
  void set(const std::vector<std::string>& name, const std::vector<double>& val);

  /// Set the current value (string) for several string variables
  void set(const std::vector<std::string>& name, const std::vector<std::string>& val);

  /// Evaluate the values for a set of variables at the initial time, one entry per name
  std::vector<GenericType> get(const std::vector<std::string>& name) const;

  /** \brief Check if a particular variable exists

      \snippetdoc dae_builder.dox L_2me

      \sa all, var

      \identifier{2me} */
  bool has(const std::string& name) const;

  /** \brief Get a list of all variables

      Names of all variables in creation order, including the hidden `"time"` variable
      and the internal helper variables created by `eq`, `when`, `assign` and `reinit`.

      \snippetdoc dae_builder.dox L_2mf

      \sa has, x, w

      \identifier{2mf} */
  std::vector<std::string> all() const;

  /** \brief Get a list of all variables of a particular category

      Names of the members of a category in category order; empty for an empty category,
      an unknown category name is an error. `x()`, `z()`, `u()` etc. are shorthands.

      \identifier{2mg} */
  std::vector<std::string> all(const std::string& cat) const;

  /** \brief Get the (cached) oracle, SX or MX

      The Function behind `create` for a symbolic model: inputs are all input categories
      except `c` (whose current values are substituted), outputs are all output categories,
      each as one concatenated vector (empty vectors for empty categories). The oracle is
      cached and rebuilt when variables or equations change. Not available for an imported
      FMU.

      \param sx Return the SX expansion of the oracle instead of the MX graph
      \param elim_w Substitute the dependent variables `w` out and drop them as input
      \param lifted_calls Replace embedded function calls in `wdef` by zeros, for use with
        `create` with `lifted_calls`; incompatible with \p elim_w

      \lang{python}
      \doctest
      >>> dae = DaeBuilder("m")
      >>> x = dae.add("x")
      >>> w = dae.add("w")
      >>> dae.eq(w, sin(x))
      >>> dae.eq(dae.der(x), -w)
      >>> f = dae.oracle()
      >>> f.name(), f.name_in()
      ('mx_oracle', ['t', 'p', 'd', 'w', 'u', 'x', 'z', 'q'])
      >>> f.name_out()
      ['ode', 'alg', 'quad', 'zero', 'ddef', 'wdef', 'y']
      >>> f.size1_in("w"), f.size1_in("p")
      (2, 0)
      >>> dae.oracle(True).class_name(), dae.oracle(False, True).name_in()
      ('SXFunction', ['t', 'p', 'd', 'u', 'x', 'z', 'q'])
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> dae = DaeBuilder('m'); x = dae.add('x'); w = dae.add('w');
      >> dae.eq(w, sin(x)); dae.eq(dae.der(x), -w);
      >> f = dae.oracle();
      >> f.name(), strjoin(cellstr(f.name_in()), ' ')
      mx_oracle
      t p d w u x z q
      >> strjoin(cellstr(f.name_out()), ' ')
      ode alg quad zero ddef wdef y
      >> f.size1_in('w'), f.size1_in('p')
      2
      0
      >> g = dae.oracle(true); disp(g.class_name())
      SXFunction
      >> g = dae.oracle(false, true); disp(strjoin(cellstr(g.name_in()), ' '))
      t p d u x z q
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> dae = ca.DaeBuilder("m");
      julia> x = ca.add(dae, "x");
      julia> w = ca.add(dae, "w");
      julia> ca.eq(dae, w, sin(x))
      julia> ca.eq(dae, ca.der(dae, x), -w)
      julia> f = ca.oracle(dae);
      julia> ca.name(f), ca.name_in(f)
      ("mx_oracle", ["t", "p", "d", "w", "u", "x", "z", "q"])
      julia> ca.name_out(f)
      7-element Vector{String}:
       "ode"
       "alg"
       "quad"
       "zero"
       "ddef"
       "wdef"
       "y"
      julia> ca.size1_in(f, "w"), ca.size1_in(f, "p")
      (2, 0)
      julia> ca.class_name(ca.oracle(dae, true)), ca.name_in(ca.oracle(dae, false, true))
      ("SXFunction", ["t", "p", "d", "u", "x", "z", "q"])
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> DaeBuilder dae = ca.DaeBuilder("m");
      jshell> MX x = dae.add("x");
      jshell> MX w = dae.add("w");
      jshell> dae.eq(w, ca.sin(x));
      jshell> dae.eq(dae.der(x), w.unaryMinus());
      jshell> Function f = dae.oracle();
      jshell> List.of(f.name(), f.name_in())
      [mx_oracle, [t, p, d, w, u, x, z, q]]
      jshell> f.name_out()
      [ode, alg, quad, zero, ddef, wdef, y]
      jshell> List.of(f.size1_in("w"), f.size1_in("p"))
      [2, 0]
      jshell> List.of(dae.oracle(true).class_name(), dae.oracle(false, true).name_in())
      [SXFunction, [t, p, d, u, x, z, q]]
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const dae = ca.DaeBuilder("m");
      > const x = dae.add("x");
      > const w = dae.add("w");
      > dae.eq(w, ca.sin(x));
      > dae.eq(dae.der(x), ca.minus(0, w));
      > const f = dae.oracle();
      > f.name()
      'mx_oracle'
      > f.name_in()
      [
        't', 'p', 'd',
        'w', 'u', 'x',
        'z', 'q'
      ]
      > f.name_out()
      [
        'ode',  'alg',
        'quad', 'zero',
        'ddef', 'wdef',
        'y'
      ]
      > [f.size1_in("w"), f.size1_in("p")]
      [ 2, 0 ]
      > dae.oracle(true).class_name()
      'SXFunction'
      > dae.oracle(false, true).name_in()
      [
        't', 'p', 'd',
        'u', 'x', 'z',
        'q'
      ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > var dae = ca.DaeBuilder("m");
      > MX x = dae.add("x"), w = dae.add("w");
      > dae.eq(w, ca.sin(x));
      > dae.eq(dae.der(x), -w);
      > var f = dae.oracle();
      > (f.name(), f.name_in())
      ("mx_oracle", ["t", "p", "d", "w", "u", "x", "z", "q"])
      > f.name_out()
      ["ode", "alg", "quad", "zero", "ddef", "wdef", "y"]
      > (f.size1_in("w"), f.size1_in("p"))
      (2, 0)
      > (dae.oracle(true).class_name(), dae.oracle(false, true).name_in())
      ("SXFunction", ["t", "p", "d", "u", "x", "z", "q"])
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      let dae = ca::DaeBuilder::new("m");
      let x = dae.add("x");
      let w = dae.add("w");
      dae.eq(&w, ca::sin(&x));
      dae.eq(dae.der_with(&x), -&w);
      let f = dae.oracle();
      println!("{:?}", (f.name(), f.name_in()));
      //> ("mx_oracle", ["t", "p", "d", "w", "u", "x", "z", "q"])
      println!("{:?}", f.name_out());
      //> ["ode", "alg", "quad", "zero", "ddef", "wdef", "y"]
      println!("{:?}", (f.size1_in("w"), f.size1_in("p")));
      //> (2, 0)
      println!("{:?}", (dae.oracle_with(true, None, None).class_name(), dae.oracle_with(false, true, None).name_in()));
      //> ("SXFunction", ["t", "p", "d", "u", "x", "z", "q"])
      \enddoctest
      \endlang

      \sa create, symbolic

      \identifier{2mh} */
  Function oracle(bool sx = false, bool elim_w = false, bool lifted_calls = false) const;

  /** \brief Get Jacobian sparsity

      Structural dependency pattern of the variables \p onames with respect to \p inames,
      one row per output name and one column per input name, taken from the dependency
      information of the model structure. This information comes from an imported model
      description or is computed by `export_fmu`; for a symbolically constructed model it
      is otherwise absent and the pattern has no nonzeros.

      \param onames Names of (derivative or output) variables
      \param inames Names of variables to differentiate with respect to
      \return Sparsity pattern of size `len(onames)` by `len(inames)`

      \snippetdoc dae_builder.dox L_6g

      \sa load_fmi_description, export_fmu

      \identifier{6g} */
  Sparsity jac_sparsity(const std::vector<std::string>& onames,
    const std::vector<std::string>& inames) const;

#ifndef SWIG
  /// Access a member function or object
  const DaeBuilderInternal* operator->() const;

  /// Access a member function or object
  DaeBuilderInternal* operator->();

  /// Check if a particular cast is allowed
  static bool test_cast(const SharedObjectInternal* ptr);

#endif // SWIG
};

} // namespace casadi

#endif // CASADI_DAE_BUILDER_HPP
