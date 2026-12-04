using System;
using System.Collections.Generic;
using System.Linq;

namespace CasADi.Tests {

/// <summary>Calling a Function: f.eval&lt;T&gt;(...) is the adaptive form (Python's f(...)), f.call(...) the
/// strongly typed one</summary>
public class EvalTest : CasadiTestCase {
  // f(x, p) = (x * p, x + p), outputs named y and z
  static Function two() {
    SX x = SX.sym("x"), p = SX.sym("p");
    return new Function("f", new[] { x, p }, new[] { x * p, x + p }, new[] { "x", "p" }, new[] { "y", "z" });
  }

  static Function one() {
    MX x = MX.sym("x", 2);
    return new Function("g", new[] { x }, new[] { 2 * x });
  }

  public void test_single_output() {
    DM y = one().eval<DM>(new double[] { 1, 2 });
    checkarray(y, ca.DM(new double[] { 2, 4 }));
    SX x = SX.sym("x");
    var sq = new Function("sq", new[] { x }, new[] { x * x });
    Check.Near(9.0, sq.eval<double>(3));
  }

  public void test_tuple_outputs() {
    var (y, z) = two().eval<(DM, DM)>(3.0, 4.0);
    checkarray(y, 12);
    checkarray(z, 7);
    (double yd, double zd) = two().eval<(double, double)>(3, 4);
    Check.Near(12, yd);
    Check.Near(7, zd);
    // hessian through a Function with two outputs, as Python's H, g = f(x)
    SX v = SX.sym("v", 2);
    var (H, g) = ca.hessian(ca.dot(v, v) * v[0], v);
    var hf = new Function("hf", new[] { v }, new[] { H, g });
    var (Hn, gn) = hf.eval<(DM, DM)>(new double[] { 1, 2 });
    checkarray(Hn, ca.DM(new double[,] { { 6, 4 }, { 4, 2 } }));
    checkarray(gn, ca.DM(new double[] { 7, 4 }));
  }

  public void test_named() {
    DMDict r = two().eval<DMDict>(("x", 3.0), ("p", 4.0));
    checkarray(r["y"], 12);
    checkarray(r["z"], 7);
    MX a = MX.sym("a"), b = MX.sym("b");
    MXDict s = two().eval<MXDict>(("x", a), ("p", b));
    Check.True(s["y"] is MX && s.Count == 2);
    var f = new Function("fs", new[] { a, b }, new[] { s["y"], s["z"] });
    checkarray(f.call(2.0, 5.0)[0], 10);
    // named inputs, positional outputs; a missing input is 0 (its default)
    var (y, z) = two().eval<(DM, DM)>(("x", 3.0));
    checkarray(y, 0);
    checkarray(z, 3);
    // call(dict) returns the named type
    DMDict c = two().call(new Dictionary<string, DM> { ["x"] = 3, ["p"] = 4 });
    checkarray(c["y"], 12);
  }

  public void test_symbolic_or_numeric_by_T() {
    Function f = two();
    SX x = SX.sym("x");
    // numbers and SX: SX evaluation, the numbers promoted
    var (y, z) = f.eval<(SX, SX)>(x, 2.0);
    Check.True(ca.depends_on(y, x));
    checkarray(new Function("t", new[] { x }, new[] { y, z }).call(5.0)[0], 10);
    // numbers only, but MX asked for: MX evaluation of constants
    MX m = f.eval<(MX, MX)>(3.0, 4.0).Item1;
    checkarray(ca.evalf(m), 12);
    // mixed numeric inputs are promoted to DM: double, int, double[], DM
    checkarray(one().eval<DM>(new double[] { 1, 2 }), ca.DM(new double[] { 2, 4 }));
    var (p, q) = two().eval<(DM, DM)>(ca.DM(3), 4);
    checkarray(p, 12);
    checkarray(q, 7);
  }

  public void test_wrong_outputs_throw() {
    assertInException("f has 2 outputs; eval<DM> takes 1", () => two().eval<DM>(1.0, 2.0));
    assertInException("g has 1 output; eval<(DM, DM)> takes 2", () => one().eval<(DM, DM)>(new double[] { 1, 2 }));
    assertInException("eval<double> takes a scalar", () => one().eval<double>(new double[] { 1, 2 }));
    // a symbolic input cannot be evaluated numerically, and kinds are not mixed
    assertInException("input 0 is MX, which does not convert to DM", () => one().eval<DM>(MX.sym("q", 2)));
    assertInException("input 0 is SX, which does not convert to MX", () => one().eval<MX>(SX.sym("q", 2)));
    assertInException("outputs of one kind", () => two().eval<(SX, MX)>(1.0, 2.0));
    assertInException("either all arguments are (name, value) pairs or none", () => two().eval<DMDict>(("x", 1.0), 2.0));
  }

  public void test_call_unchanged_Call_removed() {
    var (y, z) = two().call(3.0, 4.0);
    checkarray(y, 12);
    checkarray(z, 7);
    // Call returned output 0 and dropped the rest: gone, eval<T> says how many outputs it takes
    Check.True(typeof(Function).GetMethods().All(m => m.Name != "Call"), "Function.Call still exists");
  }

  class Twice : Callback {
    public Twice() { construct("twice"); }
    public override List<DM> eval_dm(IReadOnlyList<DM> arg) => new List<DM> { 2 * arg[0] };
  }

  public void test_callback_eval_dm() {
    var cb = new Twice();
    Check.Near(6.0, cb.eval<double>(3.0));
    MX x = MX.sym("x");
    var g = new Function("g", new[] { x }, new[] { cb.eval<MX>(x) * x });
    Check.Near(18.0, g.eval<double>(3.0));
    GC.KeepAlive(cb);
  }
}

}
