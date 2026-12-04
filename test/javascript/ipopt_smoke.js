// ipopt_smoke.js -- solve a tiny NLP with IPOPT, with and without an
// iteration_callback Callback.
//   minimize (x-1)^2 + (y-2)^2  subject to  x + y >= 1
// Optimum: x=1, y=2, f=0 (the constraint is inactive).

const { assertAlmost, assertArrayAlmostEqual, assertEqual, assertTrue, runTests } = require("./_helpers");

function problem(M) {
  const x = M.SX.sym("x");
  const y = M.SX.sym("y");
  const f = M.plus(M.times(M.minus(x, 1), M.minus(x, 1)), M.times(M.minus(y, 2), M.minus(y, 2)));
  return { x: M.vertcat(x, y), f: f, g: M.plus(x, y) };
}

const bounds = (M) => ({ x0: M.DM([0, 0]), lbg: M.DM(1), ubg: M.DM(Infinity) });

function test_ipopt_solve(M) {
  if (!M.has_nlpsol("ipopt")) { console.log("    (skip -- ipopt not loaded)"); return; }
  const solver = M.nlpsol("solver", "ipopt", problem(M), { ipopt: { print_level: 0, sb: "yes" }, print_time: false });
  const res = solver(bounds(M));
  assertArrayAlmostEqual(res.x.nonzeros(), [1, 2], 6, "x*");
  assertAlmost(res.f.nonzeros()[0], 0, 8, "f*");
  assertTrue(solver.stats().success, "stats().success");
}

function test_ipopt_iteration_callback(M) {
  if (!M.has_nlpsol("ipopt")) { console.log("    (skip -- ipopt not loaded)"); return; }
  const names = ["x", "f", "g", "lam_x", "lam_g", "lam_p"];
  const iterates = [];
  class IterCB extends M.Callback {
    constructor() { super(); this.construct("IterCB", {}); }
    get_n_in() { return 6n; }
    get_n_out() { return 1n; }
    get_name_in(i) { return names[Number(i)]; }
    get_name_out(i) { return "ret"; }
    get_sparsity_in(i) {
      return [M.Sparsity.dense(2), M.Sparsity.dense(1), M.Sparsity.dense(1),
              M.Sparsity.dense(2), M.Sparsity.dense(1), M.Sparsity.dense(0, 1)][Number(i)];
    }
    get_sparsity_out(i) { return M.Sparsity.dense(1); }
    eval(arg) {
      assertEqual(arg.length, 6, "callback receives all six nlpsol outputs");
      iterates.push({ x: arg[0].nonzeros(), f: arg[1].nonzeros()[0] });
      return [M.DM(0)];
    }
  }
  const cb = new IterCB();
  const solver = M.nlpsol("solver", "ipopt", problem(M),
                          { ipopt: { print_level: 0, sb: "yes" }, print_time: false, iteration_callback: cb });
  const res = solver(bounds(M));
  assertArrayAlmostEqual(res.x.nonzeros(), [1, 2], 6, "x*");
  assertTrue(iterates.length >= 2, `callback called every iteration (${iterates.length} calls)`);
  assertArrayAlmostEqual(iterates[0].x, [0, 0], 12, "first iterate is x0");
  assertAlmost(iterates[iterates.length - 1].f, 0, 6, "last iterate is optimal");
}

runTests([
  ["test_ipopt_solve",              test_ipopt_solve],
  ["test_ipopt_iteration_callback", test_ipopt_iteration_callback],
]);
