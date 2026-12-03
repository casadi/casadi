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
// JS port of docs/examples/python/vdp_indirect_multiple_shooting.py.
//
// Indirect multiple shooting for the Van der Pol OCP: derive the optimal
// control from the Hamiltonian, then root-find the node states of the
// augmented (state, costate) ODE so all shooting gaps close and the
// state/costate boundary conditions hold.
//
// JS notes:
//   * matplotlib output is dropped; we log the optimum instead.

async function example(ca, log) {
  // Declare variables
  const x0 = ca.SX.sym("x0"), x1 = ca.SX.sym("x1");
  const x = ca.vertcat(x0, x1);

  // Control
  const u = ca.SX.sym("u");

  // ODE right hand side
  const xdot = ca.vertcat(
    ca.plus(ca.minus(ca.times(ca.minus(1, ca.times(x1, x1)), x0), x1), u),
    x0);

  // Lagrangian
  const L = ca.plus(ca.plus(ca.times(x0, x0), ca.times(x1, x1)), ca.times(u, u));

  // Costate
  const lam = ca.SX.sym("lam", 2);

  // Hamiltonian
  const H = ca.plus(ca.dot(lam, xdot), L);

  // Costate equations
  const ldot = ca.times(-1, ca.gradient(H, x));

  log("Hamiltonian: " + H.str());

  // H is convex quadratic in u: H = u*u + p*u + q; extract p
  let p = ca.gradient(H, u);
  p = ca.substitute(p, u, 0);

  // Unconstrained minimizer u = -p/2, clipped to [-0.75, 1.0]
  let u_opt = ca.times(-0.5, p);
  u_opt = ca.fmin(u_opt, 1.0);
  u_opt = ca.fmax(u_opt, -0.75);
  log("optimal control: " + u_opt.str());

  // Augment f with ldot and substitute the optimal control
  let f = ca.vertcat(xdot, ldot);
  f = ca.substitute(f, u, u_opt);

  // Function for the optimal control given the augmented state
  const xlam = ca.vertcat(x, lam);
  const u_fcn = ca.Function("ufcn", [xlam], [u_opt]);

  // DAE for the augmented dynamics
  const dae = { x: xlam, ode: f };

  const nX = 4;              // augmented state dimension
  const tf = 10.0;          // end time
  const num_nodes = 20;     // shooting nodes

  // Create an integrator (CVodes)
  const iopts = { abstol: 1e-8, reltol: 1e-8 };
  const I = ca.integrator("I", "cvodes", dae, 0, tf / num_nodes, iopts);

  // Variables for the states at each shooting node
  const X = ca.MX.sym("X", nX, num_nodes + 1);

  // Formulate the root finding problem
  const G = [];
  G.push(ca.minus(X[":2,0"], ca.vertcat(0, 1)));  // states fixed, costates free at initial time
  for (let k = 0; k < num_nodes; k++) {
    const XF = I({ x0: X[`:,${k}`] }).xf;
    G.push(ca.minus(XF, X[`:,${k + 1}`]));
  }
  G.push(ca.minus(X[`2:,${num_nodes}`], ca.vertcat(0, 0)));  // costates fixed, states free at final time

  const rfp = { x: ca.vec(X), g: ca.vcat(G) };

  // Root-finding solver (nlpsol; "newton" and "kinsol" are the alternatives
  // the Python original lists)
  const solver = ca.rootfinder("solver", "nlpsol", rfp, {
    nlpsol: "ipopt",
    nlpsol_options: {
      "ipopt.hessian_approximation": "limited-memory",
      "ipopt.print_level": 0,
      print_time: false,
    },
  });

  // Solve the problem
  const X_sol = solver({ x0: 0 }).x;
  log("X_sol = " + X_sol);

  // Time grid for visualization
  const tgrid = [];
  for (let i = 0; i < 100; i++) tgrid.push(tf * i / 99);

  // Simulator to get optimal state and control trajectories
  const simulator = ca.integrator("simulator", "cvodes", dae, 0, tgrid);
  const sol = simulator({ x0: X_sol["0:4"] }).xf;

  // Calculate the optimal control
  const u_traj = u_fcn(sol);

  log("-----");
  log("x trajectory = " + sol["0,:"]);
  log("y trajectory = " + sol["1,:"]);
  log("u trajectory = " + u_traj);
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
