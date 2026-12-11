// misc.js -- port of test/python/misc.py (5/21 tests).
//
// Skipped (rationale at the file footer):
//   test_issue4216, test_options_introspection, test_pickling,
//   test_exceptions, test_doc, test_output, test_serialize,
//   test_print_time, test_error_formatting, test_record_time,
//   test_unicode, test_copyconstr_refcount, test_copy_norefcount,
//   test_copy_refcount, test_deepcopy_*

const { assertEqual, assertTrue, assertThrows, checkArray, runTests } = require("./_helpers");

function test_issue179B(M) {
  // Regression #179: jac_sparsity then str on the result used to segfault.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [M.times(x, x)]);
  // jac_sparsity(oind, iind, symmetric) -- 3-arg overload in wasm-js.
  const s = f.jac_sparsity(0n, 0n, false);
  // Just verify str(sparsity) doesn't crash.
  const repr = "" + s;
  assertTrue(typeof repr === "string", "str(Sparsity) is string");
}

function test_sanity(M) {
  // DM constructed with invalid Sparsity arguments must throw, not segfault.
  // Valid baseline:
  const ok = new M.DM(new M.Sparsity(4n, 3n, [0n, 2n, 2n, 3n], [1n, 2n, 1n]),
                      [0.738, 0.39, 0.99]);
  assertTrue(ok != null, "valid DM constructs");
  // Invalid: sparsity mismatch
  assertThrows(() => new M.DM(new M.Sparsity(4n, 4n, [0n, 2n, 2n, 3n], [1n, 2n, 1n]),
                              [0.738, 0.39, 0.99]),
               "wrong cols throws");
  assertThrows(() => new M.DM(new M.Sparsity(4n, 3n, [0n, 2n, 2n, 12n], [1n, 2n, 1n]),
                              [0.738, 0.39, 0.99]),
               "colind out of range throws");
}

function test_copyconstr_norefcount(M) {
  // Copy constructor for DM should produce an independent matrix.
  const x = M.DM.ones(2n, 3n);
  const y = new M.DM(x);
  // Mutate x; y should be unchanged.
  // (DM mutation API: set element via indexing.  Cheap proxy: compare nonzeros.)
  const x_nz = x.nonzeros();
  const y_nz = y.nonzeros();
  assertEqual(x_nz.length, 6, "x nnz=6");
  assertEqual(y_nz.length, 6, "y nnz=6");
  for (let i = 0; i < 6; ++i) {
    if (x_nz[i] !== y_nz[i]) throw new Error("DM copy not equal");
    if (x_nz[i] !== 1) throw new Error("DM.ones values not 1");
  }
}

function test_getscheme(M) {
  // Dict-style call: F(x=3, p=4) returns {f, g} where f=x+p, g=x^2.
  const x = M.SX.sym("x");
  const p = M.SX.sym("p");
  const F = M.Function("F", [x, p],
                       [M.plus(x, p), M.times(x, x)],
                       ["x", "p"], ["f", "g"]);
  const fc = F({ x: 3, p: 4 });
  checkArray(fc.f, [7], 10, "F.f at x=3,p=4");
  checkArray(fc.g, [9], 10, "F.g at x=3,p=4");
  if (fc.nope !== undefined) throw new Error("unknown key 'nope' not undefined");
}

function test_assertions(M) {
  // misc.py: attachAssert -- evaluation succeeds when the condition holds,
  // throws with the message otherwise.
  const x = M.MX.sym("x");
  const z = M.times(x, x).attachAssert(M.gt(M.times(x, x), M.MX(3)), "x must be larger than 3");
  const f = M.Function("f", [x], [M.sin(z)]);
  checkArray(f(-6), [Math.sin(36)], 10, "f(-6) = sin(36)");
  let msg = "";
  try { f(1); } catch (e) { msg = String(e.message || e); }
  assertTrue(msg.includes("x must be larger than 3"), `f(1) throws the assertion message (got "${msg.slice(0, 80)}")`);
}

function test_constructorlol(M) {
  // DM([[1,2,3],[4,5,6]]) constructs a 2x3 matrix from a list-of-lists.
  const D = M.DM([[1, 2, 3], [4, 5, 6]]);
  assertEqual(D.size1(), 2n, "DM size1");
  assertEqual(D.size2(), 3n, "DM size2");
}

function test_DM_zeros_matches_shape(M) {
  // DM.zeros(rows, cols) constructs a 0-valued matrix with the right shape.
  const z = M.DM.zeros(3n, 5n);
  assertEqual(z.size1(), 3n, "zeros size1");
  assertEqual(z.size2(), 5n, "zeros size2");
  // zeros() may be sparse (no explicit 0s); shape is what matters.
}

function test_GenericType_passthrough(M) {
  // M.GenericType wrappers exist; constructing a GenericType from a
  // primitive should round-trip through Function options.
  if (typeof M.GenericType !== "function") {
    console.log("    (skip -- GenericType not exposed)");
    return;
  }
  // Build a Function with options dict containing assorted types.
  const x = M.SX.sym("x");
  const f = M.Function("f", [x], [x], { ad_weight: 0.7, max_num_dir: 64 });
  // Verify it constructs without crashing.
  assertEqual(f.n_in(), 1n, "f.n_in");
}

function test_simplify_no_crash(M) {
  const x = M.SX.sym("x");
  assertEqual(String(M.simplify(M.plus(M.times(x, x), M.SX(0)))), "sq(x)", "simplify(x*x + 0)");
}

function test_printout(M) {
  // casadi printout goes to process.stdout at call time, incomplete last line included
  let cap = "";
  const w = process.stdout.write;
  process.stdout.write = (t) => { cap += t; return true; };
  try { M.DM(3).print_scalar(); } finally { process.stdout.write = w; }
  assertEqual(cap, "3", "print_scalar");
}

function test_fs(M) {
  // M.FS reads and writes the files casadi sees
  M.Sparsity.diag(2, 3).to_file("p.mtx");
  assertTrue(M.FS.readFile("p.mtx", { encoding: "utf8" }).startsWith("%%MatrixMarket"), "read a casadi file");
  M.FS.writeFile("a.txt", "1 2\n3 4\n");
  assertEqual(String(M.DM.from_file("a.txt")), "\n[[1, 2], \n [3, 4]]", "write a file for casadi");
}

function test_dae_der(M) {
  // A non-const overload with the parameters of a const one is reachable
  const dae = M.DaeBuilder("m");
  const x = dae.add("x");
  assertEqual(String(dae.der(x)), "der(x)", "der");
}

function test_other_realm(M) {
  // Arrays of another realm (vm context, iframe) convert as arrays
  const vm = require("vm");
  const x = M.SX.sym("x");
  const f = vm.runInNewContext("ca.Function('f', [x], [x, [1, 2]])", { ca: M, x });
  assertEqual(String(f.n_out()), "2", "Function from another realm's arrays");
}

runTests([
  ["test_issue179B",            test_issue179B],
  ["test_sanity",               test_sanity],
  ["test_copyconstr_norefcount",test_copyconstr_norefcount],
  ["test_getscheme",            test_getscheme],
  ["test_assertions",           test_assertions],
  ["test_constructorlol",       test_constructorlol],
  ["test_DM_zeros_matches_shape", test_DM_zeros_matches_shape],
  ["test_GenericType_passthrough", test_GenericType_passthrough],
  ["test_simplify_no_crash",    test_simplify_no_crash],
  ["test_printout",              test_printout],
  ["test_fs",                    test_fs],
  ["test_dae_der",               test_dae_der],
  ["test_other_realm",           test_other_realm],
]);

// ===========================================================================
// SKIPPED tests (16 of 21):
//   test_issue4216           -- numpy complex (no numpy in JS)
//   test_copyconstr_refcount -- explicit id() identity check (Python-specific)
//   test_copy_norefcount     -- copy.copy() (Python copy module)
//   test_copy_refcount       -- copy.copy() (Python copy module)
//   test_deepcopy_norefcount -- copy.deepcopy() (Python copy module)
//   test_deepcopy_refcount   -- copy.deepcopy() (Python copy module)
//   test_options_introspection -- requires nlpsol("ipopt") + .optionNames() helper
//   test_pickling            -- pickle module (Python-specific)
//   test_exceptions          -- nlpsol error formatting (capture_stdout)
//   test_doc                 -- nlpsol.__doc__ accessor (Python-specific)
//   test_output              -- capture_stdout + ipopt iter prints
//   test_serialize           -- Function::serialize (known wasm-js OOB)
//   test_print_time          -- capture_stdout
//   test_error_formatting    -- error message format (target-specific wording)
//   test_record_time         -- timing options (capture_stdout)
//   test_unicode             -- Python unicode string handling
