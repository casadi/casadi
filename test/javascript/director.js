// director.js -- Phase 4.3 director / Callback subclass test.

const path = require("path");
const fs = require("fs");

const wasmDir = path.resolve(__dirname, "../../build-wasm/swig/wasm-js");
const modulePath = path.join(wasmDir, "casadi.js");
if (!fs.existsSync(modulePath)) {
  console.error(`SKIP: ${modulePath} not built.`);
  process.exit(2);
}

function assertEqual(actual, expected, msg) {
  if (actual !== expected) throw new Error(`${msg}: expected ${expected}, got ${actual}`);
}
function assertAlmost(actual, expected, places, msg) {
  if (Math.abs(actual - expected) > Math.pow(10, -places)) {
    throw new Error(`${msg}: expected ${expected}, got ${actual}`);
  }
}

// ----- tests -----

function test_director_construct(M) {
  // Subclass without overriding methods.  Constructor must complete
  // and produce a valid _ptr.
  class PlainCB extends M.Callback {
    constructor() { super(); }
  }
  const cb = new PlainCB();
  const ptr = /** @type {any} */ (cb)._ptr;  // internal handle
  if (typeof ptr !== "number") throw new Error("missing numeric _ptr");
  if (ptr === 0) throw new Error("director ctor returned null _ptr");
}

function test_director_is_null(M) {
  // A freshly-constructed director (before construct() runs) must
  // report is_null=true.  This used to return false due to the
  // C++ multi-inheritance offset bug; Phase 4.3's cast-chain converter
  // in SWIG_WASMJS_ConvertPtr fixes it.
  class PlainCB extends M.Callback {
    constructor() { super(); }
  }
  const cb = new PlainCB();
  if (!cb.is_null()) throw new Error("is_null should be true before construct()");
}

function test_director_eval_override(M) {
  // JS subclass overrides eval to double the input.  C++ Function::call
  // invokes virtual eval on the SwigDirector_Callback, which dispatches
  // to the JS subclass.
  class DoubleCB extends M.Callback {
    constructor() {
      super();
      this.construct("DoubleCB", null);
    }
    get_n_in()  { return 1; }
    get_n_out() { return 1; }
    eval(arg) {
      // arg: the inputs, as an array of DM (C++ std::vector<DM>)
      const x = arg[0].nonzeros()[0];
      return [M.DM(2 * x)];
    }
  }
  const cb = new DoubleCB();
  // Callback subclasses don't get the Function-callable wrap (would
  // require user-side opt-in for `class DoubleCB extends M.Callback`).
  // Use the explicit .call form which always returns the list.
  const out = cb.call([M.DM(3)]);
  assertAlmost(out[0].nonzeros()[0], 6, 8, "eval(3) should be 6");
  // Called from inside an MX graph, as in Python's callback tests
  const y = M.MX.sym("y");
  const F = M.Function("F", [y], [M.times(3, cb.call([y])[0])]);
  assertAlmost(F(M.DM(5)).nonzeros()[0], 30, 8, "3*cb(5) should be 30");
}

function test_director_bad_result(M) {
  // A result that does not convert (a non-list, a list with a non-DM) is
  // an error naming the override -- not silently dropped elements.
  for (const ret of ["not a list", [M.DM(1), 5]]) {
    class BadCB extends M.Callback {
      constructor() { super(); this.construct("BadCB", {}); }
      get_n_in() { return 1; }
      get_n_out() { return 1; }
      // @ts-expect-error -- deliberately returns the wrong type
      eval(arg) { return ret; }
    }
    let msg = "";
    try { new BadCB().call([M.DM(1)]); } catch (e) { msg = String(e.message || e); }
    if (!msg.includes("override of 'eval'") || !msg.includes("type mismatch"))
      throw new Error(`eval returning ${typeof ret === "string" ? ret : "[DM, 5]"}: got "${msg.slice(0, 120)}"`);
  }
}

function test_director_eval_buffer(M) {
  // has_eval_buffer: eval_buffer receives arrays of Float64Array views over casadi's memory
  const seen = [];
  class Sq extends M.Callback {
    constructor(name) { super(); this.construct(name, {}); }
    get_n_out() { return 2; }
    get_sparsity_in(i) { return M.Sparsity.dense(3, 1); }
    get_sparsity_out(i) { return M.Sparsity.dense(3, 1); }
    has_eval_buffer() { return true; }
    eval_buffer(arg, res) {
      seen.push(res.map((r) => r !== null));
      const a = arg[0];
      if (!(a instanceof Float64Array) || a.length !== 3) throw new Error("arg[0]: " + a);
      for (let i = 0; i < a.length; i++) {
        if (res[0]) res[0][i] = a[i] * a[i];
        if (res[1]) res[1][i] = 2 * a[i];
      }
      return 0;
    }
  }
  const f = new Sq("f");
  const [y0, y1] = f([1, 2, 3]);
  assertEqual(String(y0), "[1, 4, 9]", "f(x)[0]");
  assertEqual(String(y1), "[2, 4, 6]", "f(x)[1]");
  // Embedded in an MX graph; the second output is not requested: res[1] is null
  const x = M.MX.sym("x", 3);
  const g = M.Function("g", [x], [M.times(3, f.call([x])[0])]);
  assertEqual(String(g([1, 2, 3])), "[3, 12, 27]", "g(x)");
  assertEqual(JSON.stringify(seen), "[[true,true],[true,false]]", "res requested");
}

function test_director_derivatives(M) {
  // get_forward / get_reverse / get_jacobian overrides; opts arrive as a plain object
  const calls = [];
  class Sq extends M.Callback {
    constructor(name) { super(); this.construct(name, {}); }
    eval(arg) { return [M.times(M.DM(arg[0]), arg[0])]; }
    has_forward(nfwd) { return nfwd == 1; }
    get_forward(nfwd, name, inames, onames, opts) {
      calls.push(["fwd", nfwd, name, inames.join(), onames.join(), opts.derivative_of instanceof M.Function]);
      const x = M.SX.sym("x"), y = M.SX.sym("y", M.Sparsity(1, 1)), xd = M.SX.sym("xd");
      return M.Function(name, [x, y, xd], [M.times(M.times(2, x), xd)], inames, onames, opts);
    }
    has_reverse(nadj) { return nadj == 1; }
    get_reverse(nadj, name, inames, onames, opts) {
      calls.push(["adj", nadj, name, inames.join(), onames.join(), opts.derivative_of instanceof M.Function]);
      const x = M.SX.sym("x"), y = M.SX.sym("y", M.Sparsity(1, 1)), yb = M.SX.sym("yb");
      return M.Function(name, [x, y, yb], [M.times(M.times(2, x), yb)], inames, onames, opts);
    }
    has_jacobian() { return true; }
    get_jacobian(name, inames, onames, opts) {
      calls.push(["jac", name, inames.join(), onames.join(), opts.derivative_of instanceof M.Function]);
      const x = M.SX.sym("x"), y = M.SX.sym("y", M.Sparsity(1, 1));
      return M.Function(name, [x, y], [M.times(2, x)], inames, onames, opts);
    }
  }
  const f = new Sq("f");
  const x = M.MX.sym("x");
  const fx = f.call([x])[0];
  const fwd = M.Function("fwd", [x], [M.jtimes(fx, x, M.MX(1))]);
  assertEqual(String(fwd(3)), "6", "forward");
  assertEqual(String(f.forward(1)(3, 9, 1)), "6", "forward(1)");
  assertEqual(String(f.reverse(1)(3, 9, 1)), "6", "reverse(1)");
  assertEqual(String(f.jacobian()(3, 9)), "6", "jacobian()");
  assertEqual(JSON.stringify(calls), JSON.stringify([
    ["fwd", 1, "fwd1_f", "i0,out_o0,fwd_i0", "fwd_o0", true],
    ["adj", 1, "adj1_f", "i0,out_o0,adj_o0", "adj_i0", true],
    ["jac", "jac_f", "i0,out_o0", "jac_o0_i0", true]]), "derivative calls");
}

// ----- driver -----

const tests = [
  ["test_director_construct",     test_director_construct],
  ["test_director_is_null",       test_director_is_null],
  ["test_director_eval_override", test_director_eval_override],
  ["test_director_bad_result",    test_director_bad_result],
  ["test_director_eval_buffer",   test_director_eval_buffer],
  ["test_director_derivatives",   test_director_derivatives],
];

(async () => {
  const create = require(modulePath);
  const M = await create();
  let pass = 0, fail = 0;
  for (const [name, fn] of tests) {
    try { fn(M); console.log(`ok -- ${name}`); pass++; }
    catch (e) { console.log(`FAIL ${name}: ${e.message}\n${e.stack}`); fail++; }
  }
  console.log(`\n${pass}/${pass + fail} passed`);
  process.exit(fail === 0 ? 0 : 1);
})().catch((e) => { console.error("FATAL:", e); process.exit(1); });
