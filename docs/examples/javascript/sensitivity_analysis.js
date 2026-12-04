//
//     MIT No Attribution
//
//     Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl, KU Leuven.
//
//     Permission is hereby granted, free of charge, to any person obtaining a copy of this
//     software and associated documentation files (the "Software"), to deal in the Software
//     without restriction, including without limitation the rights to use, copy, modify,
//     merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
//     permit persons to whom the Software is furnished to do so.
//
//     THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
//     INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
//     PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
//     HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
//     OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//     SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//
//
// JS port of docs/examples/python/sensitivity_analysis.py.
//
// Forward / adjoint / second-order integrator sensitivities obtained with
// Function.factory and compared against finite differences, for an ODE
// (rocket) and a small DAE, with every ODE/DAE integrator plugin.

function rocket(ca) {
  // Time
  const t = ca.SX.sym("t");
  // Parameter
  const u = ca.SX.sym("u");
  // Differential states
  const s = ca.SX.sym("s"), v = ca.SX.sym("v"), m = ca.SX.sym("m");
  const x = ca.vertcat(s, v, m);
  // Constants
  const alpha = 0.05; // friction
  const beta = 0.1;   // fuel consumption rate
  // Differential equation
  const ode = ca.vertcat(
    v,
    ca.rdivide(ca.minus(u, ca.times(alpha, ca.times(v, v))), m),
    ca.times(-beta, ca.times(u, u)));
  // Quadrature
  const quad = ca.plus(ca.power(v, 3), ca.power(ca.minus(ca.minus(3, ca.sin(t)), u), 2));
  // DAE callback function, time length, initial position, parameter
  return { dae: { t: t, x: x, p: u, ode: ode, quad: quad }, tf: 0.5, x0: [0, 0, 1], u0: 0.4 };
}

function simple_dae(ca) {
  const x = ca.SX.sym("x");  // differential state
  const z = ca.SX.sym("z");  // algebraic variable
  const u = ca.SX.sym("u");  // parameter
  // Differential equation
  const ode = ca.plus(ca.plus(ca.plus(ca.times(-1, x), ca.times(0.5, ca.times(x, x))), u), ca.times(0.5, z));
  // Algebraic constraint
  const alg = ca.plus(ca.minus(ca.plus(z, ca.exp(z)), 1.0), x);
  // Quadrature
  const quad = ca.plus(ca.times(x, x), ca.times(3.0, ca.times(u, u)));
  return { dae: { x: x, z: z, p: u, ode: ode, alg: alg, quad: quad }, tf: 5.0, x0: 1.0, u0: 0.4 };
}

async function example(ca, log) {
  log("Testing sensitivity analysis in CasADi");

  // All ODE and DAE integrators to be tested
  const DAE_integrators = ["idas", "collocation"];
  const ODE_integrators = ["cvodes", "rk", ...DAE_integrators];

  for (const [name, problem, Integrators] of [["ODE", rocket, ODE_integrators],
                                              ["DAE", simple_dae, DAE_integrators]]) {
    log("******");
    log("Testing " + name + " example");
    const { dae, tf, x0, u0 } = problem(ca);

    for (const MyIntegrator of Integrators) {
      log("========");
      log("Integrator: " + MyIntegrator);
      log("========");

      // Integrator
      const opts = MyIntegrator === "collocation" ? { rootfinder: "kinsol" } : {};
      const I = ca.integrator("I", MyIntegrator, dae, 0, tf, opts);

      // Integrate to get results
      let res = I({ x0: x0, p: u0 });
      const xf = res.xf, qf = res.qf;
      log("Unperturbed solution: xf = " + xf + ", qf = " + qf);

      // Perturb solution to get a finite difference approximation
      const h = 0.001;
      res = I({ x0: x0, p: u0 + h });
      const fd_xf = ca.rdivide(ca.minus(res.xf, xf), h);
      const fd_qf = ca.rdivide(ca.minus(res.qf, qf), h);
      log("Finite difference approximation: d(xf)/d(p) = " + fd_xf + ", d(qf)/d(p) = " + fd_qf);

      // Calculate once, forward
      const I_fwd = I.factory("I_fwd", ["x0", "z0", "p", "fwd:p"], ["fwd:xf", "fwd:qf"]);
      res = I_fwd({ x0: x0, p: u0, fwd_p: 1 });
      log("Forward sensitivities: d(xf)/d(p) = " + res.fwd_xf + ", d(qf)/d(p) = " + res.fwd_qf);

      // Calculate once, adjoint
      const I_adj = I.factory("I_adj", ["x0", "z0", "p", "adj:qf"], ["adj:x0", "adj:p"]);
      res = I_adj({ x0: x0, p: u0, adj_qf: 1 });
      const adj_x0 = res.adj_x0, adj_p = res.adj_p;
      log("Adjoint sensitivities: d(qf)/d(x0) = " + adj_x0 + ", d(qf)/d(p) = " + adj_p);

      // Perturb adjoint solution to get a finite difference approximation of the second order sensitivities
      res = I_adj({ x0: x0, p: u0 + h, adj_qf: 1 });
      const fd_adj_x0 = ca.rdivide(ca.minus(res.adj_x0, adj_x0), h);
      const fd_adj_p = ca.rdivide(ca.minus(res.adj_p, adj_p), h);
      log("FD of adjoint sensitivities: d2(qf)/d(x0)d(p) = " + fd_adj_x0 + ", d2(qf)/d(p)d(p) = " + fd_adj_p);

      // Forward over adjoint to get the second order sensitivities
      const I_foa = I_adj.factory("I_foa", ["x0", "z0", "p", "adj_qf", "fwd:p"], ["fwd:adj_x0", "fwd:adj_p"]);
      res = I_foa({ x0: x0, p: u0, adj_qf: 1, fwd_p: 1 });
      log("Forward over adjoint sensitivities: d2(qf)/d(x0)d(p) = " + res.fwd_adj_x0 + ", d2(qf)/d(p)d(p) = " + res.fwd_adj_p);

      // Adjoint over adjoint to get the second order sensitivities
      const I_aoa = I_adj.factory("I_aoa", ["x0", "z0", "p", "adj_qf", "adj:adj_p"], ["adj:x0", "adj:p"]);
      res = I_aoa({ x0: x0, p: u0, adj_qf: 1, adj_adj_p: 1 });
      log("Adjoint over adjoint sensitivities: d2(qf)/d(x0)d(p) = " + res.adj_x0 + ", d2(qf)/d(p)d(p) = " + res.adj_p);
    }
  }
}

if (typeof require !== "undefined" && typeof module !== "undefined" && require.main === module) {
  const path = require("path");
  const casadiPath = process.env.CASADI_JS
    || path.resolve(__dirname, "../../../build-wasm/swig/wasm-js/casadi.js");
  require(casadiPath)()
    .then((ca) => example(ca, (...a) => console.log(...a)))
    .catch((e) => { console.error("FATAL:", e.message || e); process.exit(1); });
}

if (typeof module !== "undefined" && module.exports) module.exports = example;
