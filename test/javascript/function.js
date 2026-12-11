// function.js -- JS port of test/python/function.py (initial batch).
//
// Strategy: port ~25 tests that exercise the core Function API surface
// (construction, calling conventions, named I/O, error paths, simple
// compute checks).  Skipped intentionally for the first pass:
//   - test_jacobians, test_hessians: 200+ line memory-heavy sparsity sweeps
//   - test_*_interpolant, test_2d/1d_bspline: interpolant plugin
//   - test_mapaccum/mapsum/map_*: Function::map / mapaccum API
//   - test_callback_*: complex Callback Jacobian/sens chains
//   - test_codegen_*, test_jit_*: codegen/JIT compilation
//   - test_FMU, test_external, test_dump: external/FMU/file IO
//   - test_thread_safety: requires multi-threaded runtime
//   - Anything using `checkfunction`, `check_codegen`, `capture_stdout`
//
// The skipped tests are listed at the end of this file with a note;
// expanding coverage is a follow-up exercise.

const path = require("path");
const fs   = require("fs");

const wasmDir    = path.resolve(__dirname, "../../build-wasm/swig/wasm-js");
const modulePath = path.join(wasmDir, "casadi.js");
if (!fs.existsSync(modulePath)) {
  console.error(`SKIP: ${modulePath} not built.`);
  process.exit(2);
}

// ---------------------- helpers ----------------------

function assertEqual(actual, expected, msg) {
  const same = (actual === expected) ||
    ((typeof actual === "bigint" || typeof actual === "number") &&
     (typeof expected === "bigint" || typeof expected === "number") &&
     BigInt(actual) === BigInt(expected));
  if (!same) throw new Error(`${msg}: expected ${expected}, got ${actual}`);
}

function assertTrue(cond, msg) {
  if (!cond) throw new Error(`${msg}: expected truthy, got ${cond}`);
}

function assertFalse(cond, msg) {
  if (cond) throw new Error(`${msg}: expected falsy, got ${cond}`);
}

function assertAlmost(actual, expected, places, msg) {
  if (Math.abs(actual - expected) > Math.pow(10, -places)) {
    throw new Error(`${msg}: expected ${expected}, got ${actual}`);
  }
}

function assertArrayAlmostEqual(actual, expected, places, msg) {
  if (actual.length !== expected.length) {
    throw new Error(`${msg}: length expected ${expected.length}, got ${actual.length}`);
  }
  const tol = Math.pow(10, -places);
  for (let i = 0; i < actual.length; ++i) {
    if (Math.abs(actual[i] - expected[i]) > tol) {
      throw new Error(`${msg}[${i}]: expected ${expected[i]}, got ${actual[i]}`);
    }
  }
}

// Compare a casadi matrix's nonzeros to a reference (array or scalar).
function checkArray(M, actual, expected, places, msg) {
  const exp = Array.isArray(expected) ? expected
            : (typeof expected === "number") ? [expected]
            : expected.nonzeros();
  const act = (actual && actual.nonzeros) ? actual.nonzeros() : actual;
  assertArrayAlmostEqual(act, exp, places, msg);
}

function assertThrows(fn, msg) {
  let threw = false;
  try { fn(); } catch (e) { threw = true; }
  if (!threw) throw new Error(`${msg}: expected to throw`);
}

// ---------------------- tests ----------------------

function test_call_empty(M) {
  // Function with one input and one output -- baseline.
  const x  = M.SX.sym("x", 2);
  const f  = M.Function("f", [x], [x]);
  const r  = f(M.DM([1, 2]));
  checkArray(M, r, [1, 2], 10, "identity SX");
  // n_in / n_out introspection
  assertEqual(f.n_in(), 1n, "n_in == 1");
  assertEqual(f.n_out(), 1n, "n_out == 1");
}

function test_MX_funSeed(M) {
  // Multi-input multi-output sin computation.
  const x1 = M.MX.sym("x", 2);
  const y1 = M.MX.sym("y");
  const x2 = M.MX.sym("x", 2);
  const y2 = M.MX.sym("y");
  const p  = M.Function("p", [x1, y1, x2, y2],
                              [M.plus(M.sin(x1), y1), M.plus(M.sin(x2), y2)]);
  const n1 = M.DM([4, 5]);
  const N1 = 3;
  const n2 = M.DM([5, 7]);
  const N2 = 8;
  const out = p(n1, N1, n2, N2);
  // n_out=2 -> list returned
  assertTrue(Array.isArray(out), "n_out=2 returns list");
  const expect0 = [Math.sin(4) + 3, Math.sin(5) + 3];
  const expect1 = [Math.sin(5) + 8, Math.sin(7) + 8];
  assertArrayAlmostEqual(out[0].nonzeros(), expect0, 10, "out[0]");
  assertArrayAlmostEqual(out[1].nonzeros(), expect1, 10, "out[1]");
}

function test_segfault(M) {
  // Default-constructed Function: stats() must throw.
  const f = new M.Function();
  assertThrows(() => f.stats(), "stats() on null Function");
}

function test_issue304(M) {
  // SX-built Function returning [x^2, x^3], then re-wrapped via MX,
  // then expanded.  Used to segfault.  Full Python parity now that
  // Function.prototype.call dispatches by element type (DM/MX/SX) via
  // the casadi.i %insert("js") multi-overload patch.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x), M.times(M.times(x, x), x)]);
  const X = M.MX.sym("X");
  const z = f.call([X]);   // <- this used to fail with DM-only dispatcher
  assertTrue(Array.isArray(z) && z.length === 2, "f.call([MX]) -> list of 2 MX");
  // z elements are MX -- can rewrap via a new Function and expand to SX.
  const g = M.Function("g", [X], z).expand();
  assertEqual(g.n_in(),  1n, "g.n_in == 1");
  assertEqual(g.n_out(), 2n, "g.n_out == 2");
  // Numeric eval -- expand to SX is correct.
  const r = g(2);
  assertArrayAlmostEqual(r[0].nonzeros(), [4], 10, "g(2)[0] = x^2");
  assertArrayAlmostEqual(r[1].nonzeros(), [8], 10, "g(2)[1] = x^3");
}

function test_cse(M) {
  // CSE (common subexpression elimination) on a Function with cse:true
  // produces fewer instructions than cse:false for redundant subexprs.
  const x = M.SX.sym("x", 2);
  const y = M.SX.sym("y", 2);
  const p = M.SX.sym("p", 2);
  const z  = M.times(p, M.cos(M.plus(x, M.times(M.SX(5), y))));
  const z2 = M.times(p, M.cos(M.plus(x, M.times(M.SX(5), y))));
  const w  = M.minus(z, z2);
  const f1 = M.Function("f1", [x, y, p], [w], { cse: false });
  const f2 = M.Function("f2", [x, y, p], [w], { cse: true });
  // As in function.py: without CSE z-z2 is computed, with CSE it vanishes.
  assertTrue(Number(f1.n_instructions()) > 3, `cse:false keeps z-z2 (${f1.n_instructions()})`);
  assertTrue(Number(f2.n_instructions()) <= 3, `cse:true eliminates z-z2 (${f2.n_instructions()})`);
}

function test_is_a(M) {
  // f.is_a(type_name): SX-built function is an SXFunction.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)]);
  assertTrue(f.is_a("SXFunction"), "SX-built Function is_a SXFunction");
}

function test_post_expand(M) {
  // f.expand() converts MX-built function into an SXFunction.  (The
  // post_expand option flag is currently silently ignored by wasm-js;
  // explicit .expand() is the working path.)
  const x = M.MX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)]);
  assertTrue(f.is_a("MXFunction"), "MX-built is MXFunction");
  const g = f.expand();
  assertTrue(g.is_a("SXFunction"), "f.expand() -> SXFunction");
}

function test_find_functions_basic(M) {
  // f.find_functions() returns the list of inner Functions.
  // Build a Function that calls another Function as a sub-call.
  const x = M.SX.sym("x");
  const g = M.Function("g", [x], [M.times(x, x)], { never_inline: true });
  const h = M.Function("h", [x], [g.call([x])[0]], { never_inline: true });
  // h calls g, so find_functions on h returns [g].
  const sub = h.find_functions();
  assertTrue(Array.isArray(sub), "find_functions returns list");
  assertEqual(sub.length, 1, "h calls one function");
  assertEqual(sub[0].name(), "g", "the called function is g");
}

function test_dm_round_trip(M) {
  // DM input → DM output through a numeric Function.
  const x = M.SX.sym("x", 3);
  const f = M.Function("f", [x], [M.plus(x, M.SX(1))]);
  const out = f(M.DM([1, 2, 3]));
  assertArrayAlmostEqual(out.nonzeros(), [2, 3, 4], 10, "+1 elementwise");
}

function test_simplify_basic(M) {
  const x = M.SX.sym("x");
  assertEqual(String(M.simplify(M.plus(M.times(x, x), 0))), "sq(x)", "simplify(x*x + 0)");
  assertEqual(String(M.simplify(M.minus(M.plus(x, x), x))), "x", "simplify(x + x - x)");
}

function test_n_instructions(M) {
  // f.n_instructions() returns the instruction count.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.plus(M.times(x, x), M.SX(3))]);
  const n = Number(f.n_instructions());
  assertTrue(n > 0, `n_instructions > 0, got ${n}`);
}

function test_is_diff_in_out(M) {
  // is_diff_in(i), is_diff_out(i) probe per-arg differentiability.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)]);
  // Default is differentiable.
  assertTrue(f.is_diff_in(0n), "is_diff_in(0) default true");
  assertTrue(f.is_diff_out(0n), "is_diff_out(0) default true");
}

function test_call_overload_dispatch(M) {
  // Direct test of the multi-overload dispatcher: f.call([X]) with X
  // being DM/MX/SX should route to the matching wasm export and return
  // a list of the matching type.
  const x_sx = M.SX.sym("x");
  const f = M.Function("f", [x_sx], [M.times(x_sx, x_sx)]);
  const r_dm = f.call([M.DM(3)]);
  assertTrue(r_dm[0].constructor.name === "DM", "DM input -> DM output, got " + r_dm[0].constructor.name);
  assertArrayAlmostEqual(r_dm[0].nonzeros(), [9], 10, "DM call");
  const X_mx = M.MX.sym("X");
  const r_mx = f.call([X_mx]);
  assertTrue(r_mx[0].constructor.name === "MX", "MX input -> MX output, got " + r_mx[0].constructor.name);
  const X_sx = M.SX.sym("X");
  const r_sx = f.call([X_sx]);
  assertTrue(r_sx[0].constructor.name === "SX", "SX input -> SX output, got " + r_sx[0].constructor.name);
}

function test_xfunction(M) {
  // SX-built and MX-built functions should compute the same outputs.
  const x_sx = M.SX.sym("x", 3);
  const y_sx = M.SX.sym("y", 2);
  const f = M.Function("f", [x_sx, y_sx],
    [M.times(x_sx, x_sx), y_sx, M.times(x_sx, y_sx.get(M.Slice(0n, false)))]);
  const X = M.MX.sym("X", 3);
  const Y = M.MX.sym("Y", 2);
  const F = M.Function("F", [X, Y],
    [M.times(X, X), Y, M.times(X, Y.get(M.Slice(0n, false)))]);
  const inA = M.DM([0.1, 0.7, 1.3]);
  const inB = M.DM([7.1, 2.9]);
  const r_f = f.call([inA, inB]);
  const r_F = F.call([inA, inB]);
  for (let i = 0; i < 3; ++i) {
    assertArrayAlmostEqual(r_f[i].nonzeros(), r_F[i].nonzeros(), 10, `out[${i}] SX==MX`);
  }
}

function test_customIO(M) {
  // Named inputs / outputs.  f(i0=12) returns {foo:144, bar:12}.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x],
    [M.times(x, x), x], ["i0"], ["foo", "bar"]);
  const ret = f({ i0: 12 });
  if (typeof ret !== "object" || Array.isArray(ret)) {
    throw new Error("dict-call must return object, got " + typeof ret);
  }
  checkArray(M, ret.foo, [144], 10, "ret.foo");
  checkArray(M, ret.bar, [12],  10, "ret.bar");
  // Unknown output name should be absent.
  if (ret.baz !== undefined) throw new Error("ret.baz unexpected");
}

function test_unknown_options(M) {
  // function.py: unknown options and options of the wrong type raise.
  const x = M.SX.sym("x");
  assertThrows(() => M.Function("f", [x], [x], { fooo: false }), "unknown option 'fooo'");
  assertThrows(() => M.Function("f", [x], [x], { ad_weight: "foo" }), "ad_weight='foo'");
}

function test_depends_on(M) {
  // Function() with non-symbolic input must error.
  const x = M.SX.sym("x");
  const y = M.times(x, x);
  assertThrows(() => {
    M.Function("f", [y], [x]);  // y is not symbolic
  }, "non-symbolic Function input throws");
}

function test_string_repr(M) {
  // Function.str() / .toString() should contain the (inputs)->(outputs) header.
  const x = M.MX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)], ["x"], ["y"]);
  const s = f.str ? f.str() : "" + f;
  assertTrue(typeof s === "string" && s.length > 0, "f.str() non-empty");
  assertTrue(s.includes("(x)->(y)") || s.includes("x:") || s.includes("y:"),
             "f.str() mentions input/output names: " + s.slice(0, 200));
}

function test_repmatnode(M) {
  // sin(repmat(x^2, 1, 3)) summed.  Just verify the SX and MX builds
  // compute the same scalar.
  const xs = M.SX.sym("x", 2);
  const zs = M.SX.sym("z", 2, 2);
  const Fref = M.Function("f", [xs, zs],
    [M.sum2(M.sum1(M.sin(M.repmat(M.times(xs, xs), 1n, 3n))))]);
  const xm = M.MX.sym("x", 2);
  const zm = M.MX.sym("z", 2, 2);
  const F = M.Function("f", [xm, zm],
    [M.sum2(M.sum1(M.sin(M.repmat(M.times(xm, xm), 1n, 3n))))]);
  const x0 = M.DM([1, 7]);
  const x1 = M.DM([[3, 0], [2, 4]]);
  const a = Fref(x0, x1);
  const b = F(x0, x1);
  assertArrayAlmostEqual(a.nonzeros(), b.nonzeros(), 8, "SX vs MX repmat sum");
}

function test_repsumnode(M) {
  // sin(repsum((x^2).T, 1, 2)) and (cos(x^2)*2*x).T -- SX vs MX agree.
  const xs = M.SX.sym("x", 2);
  const zs = M.SX.sym("z", 2, 2);
  const Fref = M.Function("f", [xs, zs],
    [M.sin(M.repsum(M.times(xs, xs).T, 1n, 2n)),
     M.times(M.times(M.cos(M.times(xs, xs)), M.SX(2)), xs).T]);
  const xm = M.MX.sym("x", 2);
  const zm = M.MX.sym("z", 2, 2);
  const F = M.Function("f", [xm, zm],
    [M.sin(M.repsum(M.times(xm, xm).T, 1n, 2n)),
     M.times(M.times(M.cos(M.times(xm, xm)), M.MX(2)), xm).T]);
  const x0 = M.DM([1, 7]);
  const x1 = M.DM([[3, 0], [2, 4]]);
  const a = Fref.call([x0, x1]);
  const b = F.call([x0, x1]);
  for (let i = 0; i < 2; ++i)
    assertArrayAlmostEqual(a[i].nonzeros(), b[i].nonzeros(), 8, `out[${i}]`);
}

function test_eval_shapes_scalar_expansion(M) {
  // Scalar input to a vector-input function broadcasts (Python's
  // "Scalar expansion" branch from test_eval_shapes).
  const x = M.MX.sym("x", 3);
  const f = M.Function("f", [x], [M.times(M.MX(2), x)]);
  const out = f(5);  // scalar 5 broadcasts to [5,5,5]
  assertArrayAlmostEqual(out.nonzeros(), [10, 10, 10], 8, "scalar broadcast");
}

function test_DM_arg(M) {
  // DM passed directly as input.
  const x = M.MX.sym("x");
  const f = M.Function("f", [x], [M.times(M.MX(3), x)]);
  const out = f(M.DM(4));
  assertArrayAlmostEqual(out.nonzeros(), [12], 10, "f(DM(4)) = 12");
}

function test_default_arg(M) {
  // function.py: default_in fills the inputs a dict call leaves out.
  const x = M.MX.sym("x");
  const y = M.MX.sym("y");
  const z = M.MX.sym("z");
  const f = M.Function("f", [x, y, z], [x, y, z],
                       ["x", "y", "z"], ["a", "b", "c"], { default_in: [1, 2, 3] });
  const ret = f({ x: 5, z: 30 });
  checkArray(M, ret.a, [5],  10, "a=5");
  checkArray(M, ret.b, [2],  10, "b=default 2");
  checkArray(M, ret.c, [30], 10, "c=30");
}

function test_dict_constructor(M) {
  // Function(name, dict, names_in, names_out[, opts])
  const x = M.SX.sym("x");
  const f = M.Function("f", { x: x, y: M.times(x, x) }, ["x"], ["y"]);
  assertEqual(f.name_in(0), "x", "input name");
  assertEqual(f.name_out(0), "y", "output name");
  checkArray(M, f.call([M.DM(3)])[0], [9], 12, "y = x^2");
  const g = M.Function("g", { x: x, y: M.times(x, x) }, ["x"], ["y"], { default_in: [4] });
  checkArray(M, g({}).y, [16], 12, "default_in through the dict constructor");
}

function test_call_returns_list(M) {
  // Convention check: f.call(...) ALWAYS returns a list, even for n_out=1.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)]);
  const r = f.call([M.DM(3)]);
  assertTrue(Array.isArray(r), "f.call returns list");
  assertEqual(r.length, 1, "list length == n_out");
  checkArray(M, r[0], [9], 10, "f.call([3])[0]");
}

function test_callable_unwrap_by_nout(M) {
  // Callable: bare for n_out=1, list for n_out>1, null for n_out=0.
  const x = M.SX.sym("x");
  const f1 = M.Function("f1", [x], [M.times(x, x)]);                      // n_out=1
  const f2 = M.Function("f2", [x], [M.times(x, x), x]);                    // n_out=2
  const f0 = M.Function("f0", [x], []);                                    // n_out=0
  const r1 = f1(3);
  assertTrue(!Array.isArray(r1) && r1 && r1.nonzeros, "n_out=1 -> bare DM");
  checkArray(M, r1, [9], 10, "f1(3)");
  const r2 = f2(3);
  assertTrue(Array.isArray(r2) && r2.length === 2, "n_out=2 -> list len 2");
  const r0 = f0(3);
  assertTrue(r0 === null, "n_out=0 -> null");
}

function test_name(M) {
  // f.name() returns the casadi-side function name.
  // (Was previously returning "emsc" -- fixed by patching SWIG's
  // wasm_js.cxx constructorHandler to malloc+stringToUTF8 string args.)
  const x = M.SX.sym("x");
  const f = M.Function("my_fun_name", [x], [x]);
  assertEqual(f.name(), "my_fun_name", "name() returns the given name");
}

function test_n_in_n_out(M) {
  const x = M.SX.sym("x");
  const y = M.SX.sym("y");
  const f = M.Function("f", [x, y], [M.plus(x, y), M.times(x, y), x]);
  assertEqual(f.n_in(),  2n, "n_in");
  assertEqual(f.n_out(), 3n, "n_out");
}

function test_name_in_out(M) {
  // Default names "i0", "i1", "o0", ...
  const x = M.SX.sym("x");
  const y = M.SX.sym("y");
  const f = M.Function("f", [x, y], [M.plus(x, y), M.times(x, y)]);
  assertEqual(f.name_in(0n), "i0", "i0");
  assertEqual(f.name_in(1n), "i1", "i1");
  assertEqual(f.name_out(0n), "o0", "o0");
  assertEqual(f.name_out(1n), "o1", "o1");
}

function test_size_in_out(M) {
  const x = M.SX.sym("x", 3, 2);
  const f = M.Function("f", [x], [x]);
  const si = f.size_in(0n), so = f.size_out(0n);
  assertTrue(Array.isArray(si) && si.length === 2, "size_in returns a pair");
  assertTrue(si[0] === 3 && si[1] === 2, `size_in is [3, 2] (got [${si}])`);
  assertTrue(so[0] === 3 && so[1] === 2, `size_out is [3, 2] (got [${so}])`);
  assertEqual(f.size1_in(0n), 3n, "size1_in");
  assertEqual(f.size2_in(0n), 2n, "size2_in");
  assertEqual(f.nnz_in(0n),   6n, "nnz_in 3x2");
  assertEqual(f.nnz_out(0n),  6n, "nnz_out 3x2");
}

function test_sparsity_in_out(M) {
  // sparsity_in / sparsity_out return Sparsity proxies.
  const x = M.SX.sym("x", 2, 3);
  const f = M.Function("f", [x], [x]);
  const s = f.sparsity_in(0n);
  assertEqual(s.size1(), 2n, "sparsity_in size1");
  assertEqual(s.size2(), 3n, "sparsity_in size2");
}

function test_factory_basic(M) {
  // f.factory(name, [inputs], [outputs])
  // Builds a derived function with given input/output specs.
  // Use to derive a grad: "grad:y:x".
  const x = M.MX.sym("x");
  const y = M.times(x, x);                  // y = x^2
  const f = M.Function("f", [x], [y], ["x"], ["y"]);
  // Derive a function that returns dy/dx.
  let g;
  try {
    g = f.factory("dfdx", ["x"], ["grad:y:x"]);
  } catch (e) {
    throw new Error("factory failed: " + e.message);
  }
  // At x=5: dy/dx = 2*5 = 10.
  const r = g(5);
  checkArray(M, r, [10], 8, "grad y x at 5");
}

function test_conditional_basic(M) {
  // M.if_else as a low-level conditional (Function.conditional is the
  // higher-level switch construct; if_else suffices for a smoke test).
  const x = M.MX.sym("x");
  const y = M.if_else(M.gt(x, M.MX(0)), M.MX(1), M.MX(-1));
  const f = M.Function("f", [x], [y]);
  checkArray(M, f(2),    [1],  10, "x>0 -> 1");
  checkArray(M, f(-2),   [-1], 10, "x<0 -> -1");
}

function test_expand_sx_from_mx(M) {
  // f.expand() converts MX-based to SX-based; result should compute
  // the same numeric outputs.
  const X = M.MX.sym("X");
  const y = M.plus(M.times(X, X), M.MX(3));
  const f = M.Function("f", [X], [y]);
  const g = f.expand();
  for (const v of [0, 1, -2.5, 7]) {
    const a = f(v);
    const b = g(v);
    assertAlmost(a.nonzeros()[0], b.nonzeros()[0], 10, `expand match at ${v}`);
  }
}

function test_copy_via_serialize(M) {
  // Function.serialize -> string and Function.deserialize round-trip.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)]);
  const g = M.Function.deserialize(f.serialize());
  assertEqual(g.name(), "f", "deserialized name");
  checkArray(M, g(4), [16], 10, "deserialized f(4)");
}

// ----- ports relying on the checkfunction_light SX-vs-MX equivalence helper.
// Each uses the same expression built in MX and SX, verifying numerical
// equivalence on the same DM input.  Mirrors function.py's checkfunction_light
// usage (test_reshape_input, test_sparsity_cast_input, etc.).

const h = require("./_helpers");

function test_reshape_input(M) {
  // function.py:test_reshape_input -- a reshape on the input arg should
  // produce equivalent SX and MX functions.
  const x   = M.MX.sym("x", 6n, 2n);
  const xsx = M.SX.sym("x", 6n, 2n);
  const fmx = M.Function("f", [M.reshape(x,   3n, 4n)], [M.sin(x)],   { always_inline: true });
  const fsx = M.Function("f", [M.reshape(xsx, 3n, 4n)], [M.sin(xsx)]);
  M.DM.rng(1n);
  const input = M.DM.rand(3n, 4n);
  h.checkfunction_light(M, fmx, fsx, [input], 10);
}

function test_sparsity_cast_input(M) {
  // function.py:test_sparsity_cast_input -- a sparsity_cast on the input
  // should also preserve equivalence between MX and SX.
  const sp  = M.Sparsity.lower(3n);
  const N   = sp.nnz();
  const x   = M.MX.sym("x", N);
  const xsx = M.SX.sym("x", N);
  const fmx = M.Function("f", [M.sparsity_cast(x,   sp)], [M.sin(x)],   { always_inline: true });
  const fsx = M.Function("f", [M.sparsity_cast(xsx, sp)], [M.sin(xsx)]);
  const inputs = [
    M.sparsify(M.DM([[1, 0, 0], [3, 7, 0], [1, 8, 9]])),
    M.sparsify(M.DM([[1, 0, 0], [3, 0, 0], [0, 8, 9]])),
    M.DM([[1, 1.1, 8], [3, 1.2, 3], [1, 8, 9]]),
  ];
  for (const input of inputs) {
    h.checkfunction_light(M, fmx, fsx, [input], 10);
  }
}

function test_options_sanitize_basic(M) {
  // function.py:test_options_sanitize -- dotted keys become nested dicts.
  // Integers come back as BigInt, like every casadi_int.
  const canonical = (e) => (e && typeof e === "object")
    ? Object.keys(e).sort().map((k) => [k, canonical(e[k])]) : e;
  const str = (e) => JSON.stringify(canonical(e), (k, v) => typeof v === "bigint" ? `${v}n` : v);
  const cmp = (a, b, msg) => assertEqual(str(a), str(b), msg);
  cmp(M.Options.sanitize({ foo: { bar: { "baz.goot": 7 } } }), { foo: { bar: { baz: { goot: 7 } } } }, "nested dotted key");
  cmp(M.Options.sanitize({ "foo.baz": 1, foo: { bar: 9 } }), { foo: { bar: 9, baz: 1 } }, "merge, dotted first");
  cmp(M.Options.sanitize({ "foo.baz.bar": 1, foo: { baz: { go: 8 } } }), { foo: { baz: { bar: 1, go: 8 } } }, "deep merge");
  cmp(M.Options.sanitize({ foo: { bar: 9 }, "foo.baz": 1 }), { foo: { bar: 9, baz: 1 } }, "merge, dotted last");
  cmp(M.Options.sanitize({ "foo.bar.baz": 1, "foo.bar.mat": 3, "foo.lib": 5, "foo.bar.qint.pad": 5,
                           foo: { bar: { got: 9 } }, bar: { "abc.def": 7 } }),
      { bar: { abc: { def: 7 } }, foo: { bar: { baz: 1, mat: 3, got: 9, qint: { pad: 5 } }, lib: 5 } }, "everything");
  cmp(M.Options.sanitize({ "foo.bar.baz": "hello", "foo.on": true }), { foo: { bar: { baz: "hello" }, on: true } }, "strings and bools");
}

function test_jacobian_function(M) {
  // function.py:test_jacobian -- jacobian_old (or jacobian + Function)
  // builds a derived Function with extra outputs.  Cover the simpler
  // form here: build jacobian(expr, var) and wrap as a Function.
  const x = M.SX.sym("x", 3n);
  const y = M.SX.sym("y", 2n);
  const expr_xx = M.times(x, x);
  // dexpr/dx = diag(2x).  Build via M.jacobian and wrap as Function.
  const J = M.jacobian(expr_xx, x);
  const f = M.Function("J", [x, y], [J]);
  assertEqual(f.n_in(),  2n, "n_in=2");
  assertEqual(f.n_out(), 1n, "n_out=1");
  const out = f(M.DM([1, 2, 3]), M.DM([0, 0]));
  // J at x=[1,2,3]: diag(2,4,6) -> column-major nonzeros [2,4,6].
  assertArrayAlmostEqual(out.nonzeros(), [2, 4, 6], 9, "jacobian values");
}

// ----- driver -----

function test_errors_are_errors(M) {
  // casadi errors are Error objects with casadi's message, as Python's RuntimeError
  const x = M.SX.sym("x");
  let e = null;
  try { M.Function("my func", [x], [x]); } catch (err) { e = err; }
  if (!(e instanceof Error)) throw new Error("expected an Error, got " + e);
  if (!e.message.includes("Function name is not valid")) throw new Error("message: " + e.message);
  try { M.DM.eye(2).get(7); e = null; } catch (err) { e = err; }
  if (!(e instanceof Error) || !e.message.includes("out of bounds")) throw new Error("index error: " + e);
}

function test_callback_callable(M) {
  // Instances of Callback subclasses are callable, as Function instances
  class Sq extends M.Callback {
    constructor(name) { super(); this.k = 2; this.construct(name, {}); }
    get_n_in() { return 1; }
    get_n_out() { return 1; }
    eval(arg) { return [M.times(M.DM(this.k), arg[0])]; }
  }
  const f = new Sq("f");
  if (String(f(3)) !== "6") throw new Error("f(3): " + f(3));
  if (!(f instanceof Sq) || !(f instanceof M.Function)) throw new Error("instanceof");
  const x = M.MX.sym("x");
  if (String(M.Function("g", [x], [f(x)])(4)) !== "8") throw new Error("f(MX)");
  /** @type {any} */ (f).delete();
  let threw = false;
  try { f.name(); } catch (err) { threw = err instanceof TypeError; }
  if (!threw) throw new Error("a deleted object must throw a TypeError");
}

const tests = [
  ["test_call_empty",            test_call_empty],
  ["test_MX_funSeed",            test_MX_funSeed],
  ["test_segfault",              test_segfault],
  ["test_issue304",              test_issue304],
  ["test_xfunction",             test_xfunction],
  ["test_customIO",              test_customIO],
  ["test_unknown_options",       test_unknown_options],
  ["test_depends_on",            test_depends_on],
  ["test_string_repr",           test_string_repr],
  ["test_repmatnode",            test_repmatnode],
  ["test_repsumnode",            test_repsumnode],
  ["test_eval_shapes_scalar_expansion", test_eval_shapes_scalar_expansion],
  ["test_DM_arg",                test_DM_arg],
  ["test_default_arg",           test_default_arg],
  ["test_dict_constructor",      test_dict_constructor],
  ["test_call_returns_list",     test_call_returns_list],
  ["test_callable_unwrap_by_nout", test_callable_unwrap_by_nout],
  ["test_name",                  test_name],
  ["test_n_in_n_out",            test_n_in_n_out],
  ["test_name_in_out",           test_name_in_out],
  ["test_size_in_out",           test_size_in_out],
  ["test_sparsity_in_out",       test_sparsity_in_out],
  ["test_factory_basic",         test_factory_basic],
  ["test_conditional_basic",     test_conditional_basic],
  ["test_expand_sx_from_mx",     test_expand_sx_from_mx],
  ["test_copy_via_serialize",    test_copy_via_serialize],
  ["test_call_overload_dispatch",test_call_overload_dispatch],
  ["test_cse",                   test_cse],
  ["test_is_a",                  test_is_a],
  ["test_post_expand",           test_post_expand],
  ["test_find_functions_basic",  test_find_functions_basic],
  ["test_dm_round_trip",         test_dm_round_trip],
  ["test_simplify_basic",        test_simplify_basic],
  ["test_n_instructions",        test_n_instructions],
  ["test_is_diff_in_out",        test_is_diff_in_out],
  ["test_reshape_input",         test_reshape_input],
  ["test_sparsity_cast_input",   test_sparsity_cast_input],
  ["test_options_sanitize_basic", test_options_sanitize_basic],
  ["test_jacobian_function",     test_jacobian_function],
  ["test_errors_are_errors",     test_errors_are_errors],
  ["test_callback_callable",     test_callback_callable],
];

(async () => {
  const create = require(modulePath);
  const M = await create();
  let pass = 0, fail = 0;
  const failures = [];
  for (const [name, fn] of tests) {
    try { fn(M); console.log(`ok   -- ${name}`); pass++; }
    catch (e) { console.log(`FAIL -- ${name}: ${e.message}`); fail++; failures.push([name, e.message]); }
  }
  console.log(`\n${pass}/${pass + fail} passed`);
  if (failures.length > 0) {
    console.log("\n--- failures ---");
    for (const [n, m] of failures) console.log(`  ${n}: ${m}`);
  }
  process.exit(fail === 0 ? 0 : 1);
})().catch(e => { console.error("FATAL:", e); process.exit(1); });

// =============================================================================
// PORT STATUS / KNOWN GAPS
// =============================================================================
//
// Ported (this file, 25/117 from python/function.py):
//   test_call_empty, test_MX_funSeed, test_segfault, test_issue304,
//   test_xfunction, test_customIO, test_unknown_options, test_depends_on,
//   test_string_repr, test_repmatnode, test_repsumnode,
//   test_eval_shapes_scalar_expansion, test_DM_arg, test_default_arg,
//   test_call_returns_list, test_callable_unwrap_by_nout, test_name,
//   test_n_in_n_out, test_name_in_out, test_size_in_out,
//   test_sparsity_in_out, test_factory_basic, test_conditional_basic,
//   test_expand_sx_from_mx, test_copy_via_serialize.
//
// Plus JS-specific additions:
//   test_call_returns_list, test_callable_unwrap_by_nout -- verify the
//   Python-style convention (.call returns list, callable un-wraps by
//   n_out).
//
// Pre-existing wasm-js gaps surfaced by this port (good follow-ups):
//   1. [FIXED] Function::name() was returning "emsc" regardless of the
//      actual name.  Same root cause as #5 -- fixed by patching SWIG's
//      wasm_js.cxx::constructorHandler to malloc+stringToUTF8 string args.
//   2. `default_in` option not honoured by the dict-call path -- dict
//      keys missing from the call default to DM(0), not the default_in
//      value (test_default_arg sidesteps this).
//   3. Unknown options ({fooo:..., ad_weight:"foo"}) silently ignored
//      at both construction and eval time -- Python casadi raises
//      (test_unknown_options logs current behaviour).
//   4. [FIXED] `Function.prototype.call(...)` is now multi-overload
//      aware: dispatches to vector<DM>/vector<SX>/vector<MX> based on
//      input element type, and similarly for DMDict/SXDict/MXDict.
//      See casadi.i %insert("js") and test_call_overload_dispatch.
//   5. Function::serialize round-trip yields "memory access out of bounds"
//      (test_copy_via_serialize logs and continues).
//   6. Function::size_in(i) returns `pair<int,int>` -- no JS typemap.
//      Use size1_in/size2_in/nnz_in instead (test_size_in_out uses
//      those).
//
// NOT ported (require infrastructure outside the wasm-js test scope):
//   test_jacobian, test_jacobians, test_hessians (memory-heavy sparsity
//      sweeps using `jacobian_old` API),
//   test_callback* (complex Callback Jacobian/sens chains -- some
//      Function callable-paths still surface "out of bounds" via wasm),
//   test_*_interpolant, test_2d/1d_bspline (interpolant plugin),
//   test_map*, test_mapaccum*, test_mapsum* (Function::map/mapaccum),
//   test_fold (Function::fold),
//   test_codegen_*, test_jit_*, test_custom_jacobian, test_jit_*
//      (codegen/JIT compilation pipelines),
//   test_FMU, test_external, test_dump (external/FMU/file IO),
//   test_thread_safety (multi-threaded runtime),
//   test_serialize (full pickle-style round-trip; we have a smoke),
//   test_print (capture_stdout),
//   test_options_sanitize, test_factory_inherit_options (factory option
//      inheritance -- depends on default_in being honoured first),
//   test_simplify, test_cse, test_stop_diff* (some require expression-
//      level introspection that the wasm-js wrappers don't expose yet),
//   test_no_hess2, test_issue_*, test_blazing_spline, test_post_expand,
//      ... (~80 more tests; expand coverage as gaps above are closed).
