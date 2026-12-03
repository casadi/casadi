// output_args.js -- functions that return extra values through output
// arguments (issue #4525).  The wrapper returns a JS array: the natural
// return value (if any) first, then every output argument, matching the
// tuple casadi.d.ts declares.

const { assertEqual, assertTrue, checkArray, runTests } = require("./_helpers");

function assertTuple(r, n, msg) {
  assertTrue(Array.isArray(r), `${msg}: returns an array (got ${typeof r} ${r})`);
  assertEqual(r.length, n, `${msg}: tuple length`);
}

function assertInts(actual, expected, msg) {
  assertTrue(Array.isArray(actual), `${msg}: is an array`);
  assertEqual(actual.length, expected.length, `${msg}: length`);
  for (let i = 0; i < expected.length; ++i) assertEqual(actual[i], expected[i], `${msg}[${i}]`);
}

function test_hessian_SX(M) {
  const x0 = M.SX.sym("x0"), x1 = M.SX.sym("x1");
  const x = M.vertcat(x0, x1);
  const r = M.hessian(M.times(M.dot(x, x), x0), x);  // f = x0^3 + x0*x1^2
  assertTuple(r, 2, "hessian(SX)");
  const [H, g] = r;
  assertTrue(H instanceof M.SX && g instanceof M.SX, "hessian(SX) -> [SX, SX]");
  const F = M.Function("F", [x], [H, g]);
  const [Hv, gv] = F.call([M.DM([1, 2])]);
  checkArray(M.densify(Hv), [6, 4, 4, 2], 12, "H at (1,2)");
  checkArray(gv, [7, 4], 12, "g at (1,2)");
}

function test_hessian_MX(M) {
  const x = M.MX.sym("x", 2);
  const [H, g] = M.hessian(M.dot(x, x), x, {});
  assertTrue(H instanceof M.MX && g instanceof M.MX, "hessian(MX) -> [MX, MX]");
  const [Hv, gv] = M.Function("F", [x], [H, g]).call([M.DM([3, 5])]);
  checkArray(M.densify(Hv), [2, 0, 0, 2], 12, "H");
  checkArray(gv, [6, 10], 12, "g");
}

function test_linear_coeff(M) {
  const x = M.SX.sym("x", 2);
  const r = M.linear_coeff(M.plus(M.times(2, x), 1), x);
  assertTuple(r, 2, "linear_coeff");
  const [A, b] = r;
  checkArray(M.evalf(M.densify(A)), [2, 0, 0, 2], 12, "A");
  checkArray(M.evalf(b), [1, 1], 12, "b");
}

function test_quadratic_coeff(M) {
  const x0 = M.SX.sym("x0"), x1 = M.SX.sym("x1");
  const x = M.vertcat(x0, x1);
  // 0.5*x'*[[2,0],[0,4]]*x + [1,1]'*x + 3
  const e = M.plus(M.plus(M.plus(M.times(x0, x0), M.times(2, M.times(x1, x1))),
                          M.plus(x0, x1)), 3);
  const r = M.quadratic_coeff(e, x);
  assertTuple(r, 3, "quadratic_coeff");
  const [A, b, c] = r;
  checkArray(M.evalf(M.densify(A)), [2, 0, 0, 4], 12, "A");
  checkArray(M.evalf(b), [1, 1], 12, "b");
  checkArray(M.evalf(c), [3], 12, "c");
}

function test_qr(M) {
  const A = M.DM([[1, 2], [3, 4]]);
  const r = M.qr(A);
  assertTuple(r, 2, "qr");
  const [Q, R] = r;
  assertTrue(Q instanceof M.DM && R instanceof M.DM, "qr -> [DM, DM]");
  checkArray(M.mtimes(Q, R), A.nonzeros(), 12, "Q*R == A");
  checkArray(M.densify(M.mtimes(M.transpose(Q), Q)), [1, 0, 0, 1], 12, "Q'Q == I");
}

function test_separate_linear(M) {
  const x = M.SX.sym("x");
  const p = M.SX.sym("p");
  const r = M.separate_linear(M.plus(M.plus(M.times(3, x), M.sin(p)), M.times(x, x)), x, p);
  assertTuple(r, 3, "separate_linear");
  r.forEach((e, i) => assertTrue(e instanceof M.SX, `separate_linear[${i}] is SX`));
}

function test_extract_parametric(M) {
  const x = M.SX.sym("x");
  const p = M.SX.sym("p");
  const r = M.extract_parametric(M.times(M.sin(p), x), p);
  assertTuple(r, 3, "extract_parametric");
  const [expr, symbols, parametric] = r;
  assertTrue(expr instanceof M.SX, "expr is SX");
  assertTrue(Array.isArray(symbols) && Array.isArray(parametric), "symbols/parametric are arrays");
  assertEqual(symbols.length, parametric.length, "one symbol per parametric expression");
}

function test_sparsity_get_triplet(M) {
  const r = M.Sparsity.lower(3).get_triplet();
  assertTuple(r, 2, "get_triplet");
  assertInts(r[0], [0, 1, 2, 1, 2, 2], "row");
  assertInts(r[1], [0, 0, 0, 1, 1, 2], "col");
}

function test_sparsity_get_ccs(M) {
  const [colind, row] = M.Sparsity.lower(3).get_ccs();
  assertInts(colind, [0, 3, 5, 6], "colind");
  assertInts(row, [0, 1, 2, 1, 2, 2], "row");
}

function test_sparsity_transpose_mapping(M) {
  const r = M.Sparsity.lower(3).transpose();
  assertTuple(r, 2, "transpose");
  const [sp, mapping] = r;
  assertTrue(sp instanceof M.Sparsity, "transpose -> Sparsity");
  assertTrue(sp.is_triu(), "transpose(lower) is upper");
  assertInts(mapping, [0, 1, 3, 2, 4, 5], "mapping");
}

function test_sparsity_btf(M) {
  // casadi_int natural return + six vector outputs
  const r = M.Sparsity.diag(3).btf();
  assertTuple(r, 7, "btf");
  assertEqual(typeof r[0], "bigint", "btf: block count is a bigint");
  assertEqual(r[0], 3, "btf: three diagonal blocks");
  for (let i = 1; i < 7; ++i) assertTrue(Array.isArray(r[i]), `btf[${i}] is an array`);
}

function test_sparsity_scc(M) {
  const [n, index, offset] = M.Sparsity.diag(2).scc();
  assertEqual(n, 2, "scc: two components");
  assertEqual(index.length, 2, "scc: index");
  assertInts(offset, [0, 1, 2], "scc: offset");
}

function test_sparsity_is_compactible(M) {
  // bool natural return + two vector outputs
  const r = M.Sparsity.dense(3, 4).is_compactible();
  assertTuple(r, 3, "is_compactible");
  assertEqual(r[0], true, "is_compactible(dense)");
}

function test_many_calls(M) {
  // The packed output array is freed on every call
  const A = M.DM([[1, 2], [3, 4]]);
  for (let i = 0; i < 20000; ++i) M.qr(A);
}

runTests([
  ["test_hessian_SX",                 test_hessian_SX],
  ["test_hessian_MX",                 test_hessian_MX],
  ["test_linear_coeff",               test_linear_coeff],
  ["test_quadratic_coeff",            test_quadratic_coeff],
  ["test_qr",                         test_qr],
  ["test_separate_linear",            test_separate_linear],
  ["test_extract_parametric",         test_extract_parametric],
  ["test_sparsity_get_triplet",       test_sparsity_get_triplet],
  ["test_sparsity_get_ccs",           test_sparsity_get_ccs],
  ["test_sparsity_transpose_mapping", test_sparsity_transpose_mapping],
  ["test_sparsity_btf",               test_sparsity_btf],
  ["test_sparsity_scc",               test_sparsity_scc],
  ["test_sparsity_is_compactible",    test_sparsity_is_compactible],
  ["test_many_calls",                 test_many_calls],
]);
