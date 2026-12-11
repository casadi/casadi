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

      \lang{python}
      \doctest
      >>> x = SX.sym("x"); p = SX.sym("p")
      >>> dae = {"x": x, "p": p, "ode": -p*x, "quad": x}
      >>> F = integrator("F", "cvodes", dae)
      >>> print(F)
      F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
      >>> r = F(x0=1, p=1)
      >>> r["xf"], r["qf"]
      (DM(0.3679), DM(0.6321))
      >>> F = integrator("F", "rk", dae, 0, [1, 2, 3])
      >>> F(x0=1, p=1)["xf"]
      DM([[0.3679, 0.1353, 0.0498]])
      >>> xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u = F(1, 0, 1, 0, 0, 0, 0)
      >>> xf.shape, zf.shape, adj_x0.shape
      ((1, 3), (0, 3), (0, 0))
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> x = SX.sym('x'); p = SX.sym('p');
      >> dae = struct('x', x, 'p', p, 'ode', -p*x, 'quad', x);
      >> F = integrator('F', 'cvodes', dae); disp(F)
      F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
      >> r = F('x0', 1, 'p', 1); r.xf, r.qf
      0.3679
      0.6321
      >> F = integrator('F', 'rk', dae, 0, [1, 2, 3]);
      >> r = F('x0', 1, 'p', 1); r.xf
      [[0.3679, 0.1353, 0.0498]]
      >> [xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u] = F(1, 0, 1, 0, 0, 0, 0);
      >> size(xf), size(zf), size(adj_x0)
      1 3
      0 3
      0 0
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> x = ca.SX.sym("x"); p = ca.SX.sym("p");
      julia> dae = Dict("x" => x, "p" => p, "ode" => -p*x, "quad" => x);
      julia> F = ca.integrator("F", "cvodes", dae);
      julia> ca.n_in(F), ca.n_out(F), ca.size_in(F, 4)
      (7, 7, (0, 0))
      julia> r = F(x0=1, p=1);
      julia> r["xf"], r["qf"]
      (0.3679, 0.6321)
      julia> F = ca.integrator("F", "rk", dae, 0, [1, 2, 3]);
      julia> F(x0=1, p=1)["xf"]
      DM([[0.3679, 0.1353, 0.0498]])
      julia> xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u = F(1, 0, 1, 0, 0, 0, 0);
      julia> size(xf), size(zf), size(adj_x0)
      ((1, 3), (0, 3), (0, 0))
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> SX x = SX.sym("x"); SX p = SX.sym("p");
      jshell> Map<String, SX> dae = Map.of("x", x, "p", p, "ode", p.unaryMinus().times(x), "quad", x);
      jshell> Function F = ca.integrator("F", "cvodes", dae);
      jshell> System.out.println(F)
      F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
      jshell> Map<String, GenericMatrix> r = F.invoke(Map.of("x0", 1, "p", 1));
      jshell> r.get("xf")
      0.3679
      jshell> r.get("qf")
      0.6321
      jshell> F = ca.integrator("F", "rk", dae, 0, new double[]{1, 2, 3});
      jshell> F.invoke(Map.of("x0", 1, "p", 1)).get("xf")
      [[0.3679, 0.1353, 0.0498]]
      jshell> List<?> res = (List<?>) F.invoke(1, 0, 1, 0, 0, 0, 0);
      jshell> DM xf = (DM) res.get(0), zf = (DM) res.get(1), adj_x0 = (DM) res.get(3);
      jshell> xf.size()
      long[2] { 1, 3 }
      jshell> zf.size()
      long[2] { 0, 3 }
      jshell> adj_x0.size()
      long[2] { 0, 0 }
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const x = ca.SX.sym("x"), p = ca.SX.sym("p");
      > const dae = {x: x, p: p, ode: ca.times(ca.minus(0, p), x), quad: x};
      > let F = ca.integrator("F", "rk", dae);
      > F
      F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
      > const r = F({x0: 1, p: 1});
      > [r.xf, r.qf]
      [ 0.3679, 0.6321 ]
      > F = ca.integrator("F", "rk", dae, 0, [1, 2, 3])
      F:(x0,z0[0],p,u[0x3],...)->(xf[1x3],zf[0x3],qf[1x3],...) RungeKutta
      > F({x0: 1, p: 1}).xf
      [[0.3679, 0.1353, 0.0498]]
      > const [xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u] = F(1, 0, 1, 0, 0, 0, 0);
      > [xf.size(), zf.size(), adj_x0.size()]
      [ [ 1, 3 ], [ 0, 3 ], [ 0, 0 ] ]
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > SX x = SX.sym("x"), p = SX.sym("p");
      > var dae = new SXDict { ["x"] = x, ["p"] = p, ["ode"] = -p*x, ["quad"] = x };
      > var F = ca.integrator("F", "cvodes", dae);
      > F
      F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
      > var r = F.call(new DMDict { ["x0"] = 1, ["p"] = 1 });
      > (r["xf"], r["qf"])
      (0.3679, 0.6321)
      > F = ca.integrator("F", "rk", dae, 0, new double[] { 1, 2, 3 });
      > F.call(new DMDict { ["x0"] = 1, ["p"] = 1 })["xf"]
      [[0.3679, 0.1353, 0.0498]]
      > var (xf, zf, qf, adj_x0, adj_z0, adj_p, adj_u) = F.call([1, 0, 1, 0, 0, 0, 0]);
      > (xf.size(), zf.size(), adj_x0.size())
      ((1, 3), (0, 3), (0, 0))
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      use std::collections::BTreeMap;
      let x = ca::SX::sym("x");
      let p = ca::SX::sym("p");
      let dae = dict!{"x" => &x, "p" => &p, "ode" => -&p * &x, "quad" => &x};
      let f = ca::integrator("F", "cvodes", &dae);
      println!("{f}");
      //> F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...,adj_u[]) ...
      let r: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 1, "p" => 1});
      println!("{:?}", (&r["xf"], &r["qf"]));
      //> (0.3679, 0.6321)
      let f = ca::integrator_grid("F", "rk", &dae, 0.0, vec![1.0, 2.0, 3.0]);
      let r: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 1, "p" => 1});
      println!("{}", r["xf"]);
      //> [[0.3679, 0.1353, 0.0498]]
      let (xf, zf, _qf, adj_x0, _adj_z0, _adj_p, _adj_u): (ca::DM, ca::DM, ca::DM, ca::DM, ca::DM, ca::DM, ca::DM) = f.eval((1, 0, 1, 0, 0, 0, 0));
      println!("{:?}", (xf.size(), zf.size(), adj_x0.size()));
      //> ((1, 3), (0, 3), (0, 0))
      \enddoctest
      \endlang

      \lang{python}
      \doctest
      >>> x = SX.sym("x"); z = SX.sym("z"); u = SX.sym("u")
      >>> F = integrator("F", "idas", {"x": x, "z": z, "ode": -z, "alg": z**2 - x})
      >>> r = F(x0=1, z0=1)
      >>> r["xf"], r["zf"]
      (DM(0.25), DM(0.5))
      >>> F(x0=1, z0=-1)["zf"]
      DM(-1.5)
      >>> F = integrator("F", "rk", {"x": x, "u": u, "ode": u}, 0, [1, 2, 3])
      >>> F(x0=0, u=[1, 2, 3])["xf"], F(x0=0, u=1)["xf"]
      (DM([[1, 3, 6]]), DM([[1, 2, 3]]))
      >>> try:
      ...     integrator("F", "cvodes", {"x": x, "z": z, "ode": -z, "alg": z - x})
      ... except RuntimeError as e:
      ...     print("does not support algebraic variables" in str(e))
      True
      >>> try:
      ...     integrator("F", "cvodes", {"x": x, "ode": vertcat(x, x)})
      ... except RuntimeError as e:
      ...     print("Dimension mismatch for 'ode'" in str(e))
      True
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> x = SX.sym('x'); z = SX.sym('z'); u = SX.sym('u');
      >> F = integrator('F', 'idas', struct('x', x, 'z', z, 'ode', -z, 'alg', z^2 - x));
      >> r = F('x0', 1, 'z0', 1); r.xf, r.zf
      0.25
      0.5
      >> r = F('x0', 1, 'z0', -1); r.zf
      -1.5
      >> F = integrator('F', 'rk', struct('x', x, 'u', u, 'ode', u), 0, [1, 2, 3]);
      >> r = F('x0', 0, 'u', [1 2 3]); disp(r.xf)
      [[1, 3, 6]]
      >> r = F('x0', 0, 'u', 1); disp(r.xf)
      [[1, 2, 3]]
      >> dae = struct('x', x, 'z', z, 'ode', -z, 'alg', z - x);
      >> try, integrator('F', 'cvodes', dae); catch e, msg = e.message; end
      >> contains(msg, 'does not support algebraic variables')
      1
      >> dae = struct('x', x, 'ode', [x; x]);
      >> try, integrator('F', 'cvodes', dae); catch e, msg = e.message; end
      >> contains(msg, 'Dimension mismatch for ''ode''')
      1
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> x = ca.SX.sym("x"); z = ca.SX.sym("z"); u = ca.SX.sym("u");
      julia> dae = Dict("x" => x, "z" => z, "ode" => -z, "alg" => z^2 - x);
      julia> F = ca.integrator("F", "idas", dae);
      julia> r = F(x0=1, z0=1);
      julia> r["xf"], r["zf"]
      (0.25, 0.5)
      julia> F(x0=1, z0=-1)["zf"]
      DM(-1.5)
      julia> F = ca.integrator("F", "rk", Dict("x" => x, "u" => u, "ode" => u), 0, [1, 2, 3]);
      julia> F(x0=0, u=[1 2 3])["xf"]
      DM([[1, 3, 6]])
      julia> F(x0=0, u=1)["xf"]
      DM([[1, 2, 3]])
      julia> try
                 ca.integrator("F", "cvodes", Dict("x" => x, "z" => z, "ode" => -z, "alg" => z - x))
             catch e
                 println(occursin("does not support algebraic variables", sprint(showerror, e)))
             end
      true
      julia> try
                 ca.integrator("F", "cvodes", Dict("x" => x, "ode" => [x; x]))
             catch e
                 println(occursin("Dimension mismatch for 'ode'", sprint(showerror, e)))
             end
      true
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> SX x = SX.sym("x"); SX z = SX.sym("z"); SX u = SX.sym("u");
      jshell> Function F = ca.integrator("F", "idas", Map.of("x", x, "z", z, "ode", z.unaryMinus(), "alg", z.power(2).minus(x)));
      jshell> Map<String, GenericMatrix> r = F.invoke(Map.of("x0", 1, "z0", 1));
      jshell> r.get("xf")
      0.25
      jshell> r.get("zf")
      0.5
      jshell> F.invoke(Map.of("x0", 1, "z0", -1)).get("zf")
      -1.5
      jshell> F = ca.integrator("F", "rk", Map.of("x", x, "u", u, "ode", u), 0, new double[]{1, 2, 3});
      jshell> F.invoke(Map.of("x0", 0, "u", new double[]{1, 2, 3})).get("xf")
      [[1, 3, 6]]
      jshell> F.invoke(Map.of("x0", 0, "u", 1)).get("xf")
      [[1, 2, 3]]
      jshell> ca.integrator("F", "cvodes", Map.of("x", x, "z", z, "ode", z.unaryMinus(), "alg", z.minus(x)))
      |  Exception org.casadi.CasadiException: ...does not support algebraic variables...
      jshell> ca.integrator("F", "cvodes", Map.of("x", x, "ode", ca.vcat(List.of(x, x))))
      |  Exception org.casadi.CasadiException: ...Dimension mismatch for 'ode'...
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const x = ca.SX.sym("x"), z = ca.SX.sym("z"), u = ca.SX.sym("u");
      > let F = ca.integrator("F", "collocation", {x: x, z: z, ode: ca.minus(0, z), alg: ca.minus(ca.power(z, 2), x)});
      > const r = F({x0: 1, z0: 1});
      > [r.xf, r.zf]
      [ 0.25, 0.5 ]
      > F({x0: 1, z0: -1}).zf
      -1.5
      > F = ca.integrator("F", "rk", {x: x, u: u, ode: u}, 0, [1, 2, 3])
      F:(x0,z0[0],p[0],u[1x3],...)->(xf[1x3],zf[0x3],qf[0x3],...) RungeKutta
      > [F({x0: 0, u: [1, 2, 3]}).xf, F({x0: 0, u: 1}).xf]
      [ [[1, 3, 6]], [[1, 2, 3]] ]
      > ca.integrator("F", "rk", {x: x, z: z, ode: ca.minus(0, z), alg: ca.minus(z, x)})
      Uncaught Error: ...do not support algebraic variables...
      > ca.integrator("F", "rk", {x: x, ode: ca.vcat([x, x])})
      Uncaught Error: ...Dimension mismatch for 'ode'...
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > SX x = SX.sym("x"), z = SX.sym("z"), u = SX.sym("u");
      > var F = ca.integrator("F", "idas", new SXDict { ["x"] = x, ["z"] = z, ["ode"] = -z, ["alg"] = ca.power(z, 2) - x });
      > var r = F.call(new DMDict { ["x0"] = 1, ["z0"] = 1 });
      > (r["xf"], r["zf"])
      (0.25, 0.5)
      > F.call(new DMDict { ["x0"] = 1, ["z0"] = -1 })["zf"]
      -1.5
      > F = ca.integrator("F", "rk", new SXDict { ["x"] = x, ["u"] = u, ["ode"] = u }, 0, new double[] { 1, 2, 3 });
      > (F.call(new DMDict { ["x0"] = 0, ["u"] = new double[] { 1, 2, 3 } })["xf"], F.call(new DMDict { ["x0"] = 0, ["u"] = 1 })["xf"])
      ([[1, 3, 6]], [[1, 2, 3]])
      > ca.integrator("F", "cvodes", new SXDict { ["x"] = x, ["z"] = z, ["ode"] = -z, ["alg"] = z - x })
      CasADi.SwigException: ...does not support algebraic variables...
      > ca.integrator("F", "cvodes", new SXDict { ["x"] = x, ["ode"] = ca.vertcat(x, x) })
      CasADi.SwigException: ...Dimension mismatch for 'ode'...
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      use std::collections::BTreeMap;
      let x = ca::SX::sym("x");
      let z = ca::SX::sym("z");
      let u = ca::SX::sym("u");
      let f = ca::integrator("F", "idas", dict!{"x" => &x, "z" => &z, "ode" => -&z, "alg" => ca::power(&z, 2.0) - &x});
      let r: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 1, "z0" => 1});
      println!("{:?}", (&r["xf"], &r["zf"]));
      //> (0.25, 0.5)
      let r: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 1, "z0" => -1});
      println!("{}", r["zf"]);
      //> -1.5
      let f = ca::integrator_grid("F", "rk", dict!{"x" => &x, "u" => &u, "ode" => &u}, 0.0, vec![1.0, 2.0, 3.0]);
      let r1: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 0, "u" => vec![1, 2, 3]});
      let r2: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 0, "u" => 1});
      println!("{:?}", (&r1["xf"], &r2["xf"]));
      //> ([[1, 3, 6]], [[1, 2, 3]])
      let e = ca::catch(|| ca::integrator("F", "cvodes", dict!{"x" => &x, "z" => &z, "ode" => -&z, "alg" => &z - &x})).unwrap_err();
      println!("{}", e.message.contains("does not support algebraic variables"));
      //> true
      let e = ca::catch(|| ca::integrator("F", "cvodes", dict!{"x" => &x, "ode" => ca::vcat(vec![&x, &x])})).unwrap_err();
      println!("{}", e.message.contains("Dimension mismatch for 'ode'"));
      //> true
      \enddoctest
      \endlang

      \lang{python}
      \doctest
      >>> x = SX.sym("x"); p = SX.sym("p")
      >>> dae = {"x": x, "p": p, "ode": -p*x, "quad": x}
      >>> F = integrator("F", "cvodes", dae, {"nadj": 1})
      >>> print(F)
      F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
      >>> r = F(x0=1, p=1, adj_xf=1)
      >>> r["adj_x0"], r["adj_p"]
      (DM(0.3679), DM(-0.3679))
      >>> F = integrator("F", "cvodes", dae)
      >>> pm = MX.sym("p")
      >>> J = Function("J", [pm], [jacobian(F(x0=1, p=pm)["xf"], pm)])
      >>> J(1)
      DM(-0.3679)
      \enddoctest
      \endlang

      \lang{matlab}
      \doctest
      >> x = SX.sym('x'); p = SX.sym('p');
      >> dae = struct('x', x, 'p', p, 'ode', -p*x, 'quad', x);
      >> F = integrator('F', 'cvodes', dae, struct('nadj', 1)); disp(F)
      F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
      >> r = F('x0', 1, 'p', 1, 'adj_xf', 1); r.adj_x0, r.adj_p
      0.3679
      -0.3679
      >> F = integrator('F', 'cvodes', dae); pm = MX.sym('p'); r = F('x0', 1, 'p', pm);
      >> J = Function('J', {pm}, {jacobian(r.xf, pm)}); J(1)
      -0.3679
      \enddoctest
      \endlang

      \lang{julia}
      \doctest
      julia> x = ca.SX.sym("x"); p = ca.SX.sym("p");
      julia> dae = Dict("x" => x, "p" => p, "ode" => -p*x, "quad" => x);
      julia> F = ca.integrator("F", "cvodes", dae, Dict("nadj" => 1));
      julia> ca.size_in(F, 4), ca.size_out(F, 5)
      ((1, 1), (1, 1))
      julia> r = F(x0=1, p=1, adj_xf=1);
      julia> r["adj_x0"], r["adj_p"]
      (0.3679, -0.3679)
      julia> F = ca.integrator("F", "cvodes", dae);
      julia> pm = ca.MX.sym("p");
      julia> J = ca.Function("J", [pm], [ca.jacobian(F(x0=1, p=pm)["xf"], pm)]);
      julia> J(1)
      DM(-0.3679)
      \enddoctest
      \endlang

      \lang{java}
      \doctest
      jshell> SX x = SX.sym("x"); SX p = SX.sym("p");
      jshell> Map<String, SX> dae = Map.of("x", x, "p", p, "ode", p.unaryMinus().times(x), "quad", x);
      jshell> Function F = ca.integrator("F", "cvodes", dae, Map.of("nadj", 1));
      jshell> System.out.println(F)
      F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
      jshell> Map<String, GenericMatrix> r = F.invoke(Map.of("x0", 1, "p", 1, "adj_xf", 1));
      jshell> r.get("adj_x0")
      0.3679
      jshell> r.get("adj_p")
      -0.3679
      jshell> F = ca.integrator("F", "cvodes", dae);
      jshell> MX pm = MX.sym("p");
      jshell> Function J = ca.Function("J", List.of(pm), List.of(ca.jacobian((MX) F.invoke(Map.of("x0", 1, "p", pm)).get("xf"), pm)));
      jshell> J.invoke(1)
      -0.3679
      \enddoctest
      \endlang

      \lang{javascript}
      \doctest
      > const x = ca.SX.sym("x"), p = ca.SX.sym("p");
      > const dae = {x: x, p: p, ode: ca.times(ca.minus(0, p), x), quad: x};
      > let F = ca.integrator("F", "rk", dae, {nadj: 1});
      > F
      F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
      > const r = F({x0: 1, p: 1, adj_xf: 1});
      > [r.adj_x0, r.adj_p]
      [ 0.3679, -0.3679 ]
      > F = ca.integrator("F", "rk", dae)
      F:(x0,z0[0],p,u[0],adj_xf[],adj_zf[],adj_qf[])->(xf,zf[0],qf,adj_x0[],...) RungeKutta
      > const pm = ca.MX.sym("p");
      > const J = ca.Function("J", [pm], [ca.jacobian(F({x0: 1, p: pm}).xf, pm)]);
      > J(1)
      -0.3679
      \enddoctest
      \endlang

      \lang{csharp}
      \doctest
      > SX x = SX.sym("x"), p = SX.sym("p");
      > var dae = new SXDict { ["x"] = x, ["p"] = p, ["ode"] = -p*x, ["quad"] = x };
      > var F = ca.integrator("F", "cvodes", dae, new Dict { ["nadj"] = 1 });
      > F
      F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
      > var r = F.call(new DMDict { ["x0"] = 1, ["p"] = 1, ["adj_xf"] = 1 });
      > (r["adj_x0"], r["adj_p"])
      (0.3679, -0.3679)
      > F = ca.integrator("F", "cvodes", dae);
      > MX pm = MX.sym("p");
      > var J = ca.Function("J", new[] { pm }, new[] { ca.jacobian(F.call(new MXDict { ["x0"] = 1, ["p"] = pm })["xf"], pm) });
      > J.eval<DM>(1)
      -0.3679
      \enddoctest
      \endlang

      \lang{rust}
      \doctest
      use std::collections::BTreeMap;
      let x = ca::SX::sym("x");
      let p = ca::SX::sym("p");
      let dae = dict!{"x" => &x, "p" => &p, "ode" => -&p * &x, "quad" => &x};
      let f = ca::integrator_with("F", "cvodes", &dae, dict!{"nadj" => 1});
      println!("{f}");
      //> F:(x0,z0[0],p,u[0],adj_xf,adj_zf[0],adj_qf)->(xf,zf[0],qf,adj_x0,...,adj_p,adj_u[0]) ...
      let r: BTreeMap<String, ca::DM> = f.eval(dict!{"x0" => 1, "p" => 1, "adj_xf" => 1});
      println!("{:?}", (&r["adj_x0"], &r["adj_p"]));
      //> (0.3679, -0.3679)
      let f = ca::integrator("F", "cvodes", &dae);
      let pm = ca::MX::sym("p");
      let r: BTreeMap<String, ca::MX> = f.eval(dict!{"x0" => 1, "p" => &pm});
      let j = ca::Function::new("J", vec![&pm], vec![ca::jacobian(&r["xf"], &pm)]);
      let v: ca::DM = j.eval([1]);
      println!("{v}");
      //> -0.3679
      \enddoctest
      \endlang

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
