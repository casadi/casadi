using System.Collections.Generic;
using CasADi;
using CasADi.Tests;
using static CasADi.ca;

// User code lives outside namespace CasADi: there, the class names are found only through the using
// directives, next to the members using static brings in
namespace UserCode {

/// <summary>using static CasADi.ca, as Python's from casadi import *: free functions without ca.,
/// while the class names still name the classes (the factories ca.DM(...) must not hide them)</summary>
public class UsingStaticTest {
  public void test_class_names_and_free_functions() {
    SX x = SX.sym("x");
    MX m = MX.sym("m", 2);
    DM z = DM.zeros(2, 1);
    Sparsity sp = Sparsity.dense(2, 2);
    Function f = new Function("f", new[] { x }, new[] { sin(x) * pi + pow(x, 2) });
    Check.Near(System.Math.Sin(3) * System.Math.PI + 9, (double)f.call([3.0])[0], 1e-9);
    Check.Equal(2L, sp.size1());
    Check.Equal(2L, m.numel());
    Check.Near(new double[] { 0, 0 }, z);
    Check.Near(new double[] { 1, 2, 3 }, vertcat(1, 2, 3));
    // The factories named like the classes are still there, behind the ca. prefix
    Check.Near(new double[] { 1, 2 }, ca.DM(new double[] { 1, 2 }));
    Check.Equal("g", ca.Function("g", new[] { x }, new[] { x }).name());
    Check.Equal(1L, ca.Sparsity(1, 1).size1());
  }
}

}
