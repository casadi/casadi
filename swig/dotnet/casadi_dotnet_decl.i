// Python's names; and/or/not would read as C# keywords in docs
%rename(logic_and) casadi_and;
%rename(logic_or) casadi_or;
%rename(logic_not) casadi_not;
%rename(logic_all) casadi_all;
%rename(logic_any) casadi_any;
// vertcat(a, b) takes the parts (params, below), vcat(list) a list, as in Python
%rename(vcat) casadi_vertcat;
%rename(hcat) casadi_horzcat;
%rename(dcat) casadi_diagcat;
%rename(vvcat) casadi_veccat;

// C# operators are defined on the proxies below; the C++ ones stay unwrapped
%rename(uminus) operator-() const;
%rename(uplus) operator+() const;
%rename(plus) casadi::Sparsity::operator+;
%rename(times) casadi::Sparsity::operator*;
%rename(minus) casadi::Slice::operator-;
%rename(times) casadi::Slice::operator*;
%ignore operator==;
%ignore operator!=;
%ignore casadi::DaeBuilder::operator();

// DM from a list of SX constants: rarely used, and it would make ca.DM([1, 2, 3]) ambiguous with DM(double[])
%ignore casadi::Matrix<double>::Matrix(const std::vector<casadi::SXElem>&);

// x.T as Python's
%feature("dotnet:property") T;

// Java's names for the Python dunders
%rename(hash) __hash__;
%rename(nonzero) __nonzero__;

// In C#, MX extends GenMX, not SharedObject: a WeakRef of an MX upcasts in C++
%extend casadi::WeakRef {
  WeakRef(const casadi::MX& shared) { return new casadi::WeakRef(shared); }
}

// C++ streams and raw pointers have no C# form
%ignore casadi::StreamStateGuard;
%ignore casadi::normalized_setup;
%ignore casadi::normalized_in;
%ignore casadi::conic_debug(const Function&, std::ostream&);
%ignore casadi::Options::best_matches;
%ignore casadi::to_slice2;
%ignore casadi::hash_sparsity(casadi_int, casadi_int, const casadi_int*, const casadi_int*);
%ignore deserialize(std::istream&);
%ignore deserialize(DeserializingStream&);
%ignore serialize(SerializingStream&) const;
%ignore test_cast;

// Interface-internal macros
%ignore CASADI_INT_TYPE_STR; %ignore MNAME; %ignore L_INT; %ignore L_BOOL; %ignore LL; %ignore LR;
%ignore L_DICT; %ignore L_DOUBLE; %ignore L_STR; %ignore LABEL; %ignore SWIG_IND1;

// casadi printout goes through Console.Out and Console.Error, so .NET redirections see it
%{
namespace casadi {
  typedef void (*dotnet_write_t)(const char* s, int n, int error);
  typedef void (*dotnet_flush_t)(int error);
  static dotnet_write_t dotnet_write = 0;
  static dotnet_flush_t dotnet_flush = 0;
  static void dotnetlogger(const char* s, std::streamsize num, bool error) {
    if (!dotnet_write) return Logger::writeDefault(s, num, error);
    dotnet_write(s, static_cast<int>(num), error ? 1 : 0);
  }
  static void dotnetflush(bool error) {
    if (!dotnet_flush) return Logger::flushDefault(error);
    dotnet_flush(error ? 1 : 0);
  }
} // namespace casadi
%}
%wrapper %{
extern "C" SWIGEXPORT void casadi_dotnet_logger(casadi::dotnet_write_t write, casadi::dotnet_flush_t flush) {
  casadi::dotnet_write = write;
  casadi::dotnet_flush = flush;
  casadi::Logger::writeFun = casadi::dotnetlogger;
  casadi::Logger::flush = casadi::dotnetflush;
}
%}
%insert("dotnetmodule") %{
  [System.Runtime.InteropServices.UnmanagedFunctionPointer(System.Runtime.InteropServices.CallingConvention.Cdecl)]
  internal delegate void SwigLogWrite(System.IntPtr s, int n, int error);
  [System.Runtime.InteropServices.UnmanagedFunctionPointer(System.Runtime.InteropServices.CallingConvention.Cdecl)]
  internal delegate void SwigLogFlush(int error);
  [System.Runtime.InteropServices.DllImport(SwigNative.Lib, CallingConvention = System.Runtime.InteropServices.CallingConvention.Cdecl)]
  static extern void casadi_dotnet_logger(SwigLogWrite write, SwigLogFlush flush);
  // Kept alive for the whole process: C++ holds pointers to them
  static readonly SwigLogWrite logWrite = (s, n, error) =>
    (error != 0 ? System.Console.Error : System.Console.Out).Write(System.Runtime.InteropServices.Marshal.PtrToStringUTF8(s, n));
  static readonly SwigLogFlush logFlush = error => (error != 0 ? System.Console.Error : System.Console.Out).Flush();
  internal static void InstallLogger() { casadi_dotnet_logger(logWrite, logFlush); }
%}
%insert("dotnetinit") %{
    ca.InstallLogger();
%}

// Opti values return as DM (implicitly convertible to double, double[], double[,])
%typemap(out, doc="DM", tsstub_out="DM", noblock=1, fragment="casadi_all") casadi::native_DM {
  if(!($result = swig::from< casadi::DM >($1))) SWIG_exception_fail(SWIG_TypeError,"Failed to convert output to type 'DM'.");
}

// Factories of the array constructors, next to the generated ones of the C++ constructors (in the base
// class of ca, so that using static CasADi.ca leaves DM.zeros and SX.sym alone):
// ca.DM([1, 2, 3]) is a column, ca.DM([[1, 2], [3, 4]]) a matrix from its rows
%insert("dotnetfactories") %{
  public static DM DM(double[] x) => new DM(x);
  public static DM DM(double[][] rows) => new DM(rows);
  public static DM DM(double[,] x) => new DM(x);
  public static SX SX(double[] x) => new SX(x);
  public static SX SX(double[][] rows) => new SX(rows);
  public static SX SX(double[,] x) => new SX(x);
  public static MX MX(double[] x) => new MX(x);
  public static MX MX(double[][] rows) => new MX(rows);
  public static MX MX(double[,] x) => new MX(x);
%}

// The free functions live in the module class ca: using static CasADi.ca; then sin(x), vertcat(a, b)
%insert("dotnetmodule") %{
  public const double inf = double.PositiveInfinity;
  public const double nan = double.NaN;
  public const double pi = System.Math.PI;

  // pow as in System.Math (casadi's name is power)
  public static double pow(double x, double n) => System.Math.Pow(x, n);
  public static DM pow(DM x, DM n) => power(x, n);
  public static SX pow(SX x, SX n) => power(x, n);
  public static MX pow(MX x, MX n) => power(x, n);

  // Python's names
  public static double fabs(double x) => System.Math.Abs(x);
  public static DM fabs(DM x) => abs(x);
  public static SX fabs(SX x) => abs(x);
  public static MX fabs(MX x) => abs(x);
  public static DM vcat(System.Collections.Generic.IEnumerable<double> x) => new DM(System.Linq.Enumerable.ToArray(x));
  public static DM hcat(System.Collections.Generic.IEnumerable<double> x) => new DM(System.Linq.Enumerable.ToArray(x)).T;

  /// <summary>Readable text of any value casadi returns, as Python's str(): dictionaries
  /// (call results, stats(), options), lists, arrays and casadi objects</summary>
  public static string str(object x) {
    switch (x) {
      case null: return "None";
      case string s: return "'" + s + "'";
      case bool b: return b ? "True" : "False";
      case double d: return d.ToString("R", System.Globalization.CultureInfo.InvariantCulture);
      case float f: return ((double)f).ToString("R", System.Globalization.CultureInfo.InvariantCulture);
      case System.IFormattable n when !(x is System.Enum): return n.ToString(null, System.Globalization.CultureInfo.InvariantCulture);
      case SwigObject o: return o.ToString();
      case double[,] m: {
        var rows = new System.Collections.Generic.List<string>();
        for (int i = 0; i < m.GetLength(0); ++i) {
          var r = new System.Collections.Generic.List<string>();
          for (int j = 0; j < m.GetLength(1); ++j) r.Add(str(m[i, j]));
          rows.Add("[" + string.Join(", ", r) + "]");
        }
        return "[" + string.Join(", ", rows) + "]";
      }
      case System.Collections.IDictionary d: {
        var items = new System.Collections.Generic.List<string>();
        foreach (System.Collections.DictionaryEntry e in d) items.Add(str(e.Key) + ": " + str(e.Value));
        return "{" + string.Join(", ", items) + "}";
      }
      case System.Runtime.CompilerServices.ITuple t: {
        var items = new System.Collections.Generic.List<string>();
        for (int i = 0; i < t.Length; ++i) items.Add(str(t[i]));
        return "(" + string.Join(", ", items) + ")";
      }
      case System.Collections.IEnumerable e: {
        var items = new System.Collections.Generic.List<string>();
        foreach (object v in e) items.Add(str(v));
        return "[" + string.Join(", ", items) + "]";
      }
    }
    return x.ToString();
  }

  // Concatenations of nothing are empty DMs, as in Python
  public static DM vertcat() => new DM(0, 1);
  public static DM horzcat() => new DM(1, 0);
  public static DM diagcat() => new DM(0, 0);
  public static DM veccat() => new DM(0, 1);
  // Concatenations with any number of arguments, as Python's vertcat(a, b)
  public static DM vertcat(params DM[] x) => x.Length == 0 ? new DM(0, 1) : vcat((System.Collections.Generic.IEnumerable<DM>)x);
  public static SX vertcat(params SX[] x) => vcat((System.Collections.Generic.IEnumerable<SX>)x);
  public static MX vertcat(params MX[] x) => vcat((System.Collections.Generic.IEnumerable<MX>)x);
  public static DM horzcat(params DM[] x) => x.Length == 0 ? new DM(1, 0) : hcat((System.Collections.Generic.IEnumerable<DM>)x);
  public static SX horzcat(params SX[] x) => hcat((System.Collections.Generic.IEnumerable<SX>)x);
  public static MX horzcat(params MX[] x) => hcat((System.Collections.Generic.IEnumerable<MX>)x);
  public static DM diagcat(params DM[] x) => x.Length == 0 ? new DM(0, 0) : dcat((System.Collections.Generic.IEnumerable<DM>)x);
  public static SX diagcat(params SX[] x) => dcat((System.Collections.Generic.IEnumerable<SX>)x);
  public static MX diagcat(params MX[] x) => dcat((System.Collections.Generic.IEnumerable<MX>)x);
  public static Sparsity vertcat(params Sparsity[] x) => vcat((System.Collections.Generic.IEnumerable<Sparsity>)x);
  public static Sparsity horzcat(params Sparsity[] x) => hcat((System.Collections.Generic.IEnumerable<Sparsity>)x);
  public static Sparsity diagcat(params Sparsity[] x) => dcat((System.Collections.Generic.IEnumerable<Sparsity>)x);
  public static Sparsity veccat(params Sparsity[] x) => vvcat((System.Collections.Generic.IEnumerable<Sparsity>)x);
  public static DM veccat(params DM[] x) => x.Length == 0 ? new DM(0, 1) : vvcat((System.Collections.Generic.IEnumerable<DM>)x);
  public static SX veccat(params SX[] x) => vvcat((System.Collections.Generic.IEnumerable<SX>)x);
  public static MX veccat(params MX[] x) => vvcat((System.Collections.Generic.IEnumerable<MX>)x);
%}

// Values by name: every string-keyed map is a Dict<T> (so new() { ... } works); the named ones are results
%pragma(dotnet) mapclass="Dict"
// Dicts typed as object (values of a Dict) come back as Dict too
%pragma(dotnet) dicttype="Dict"
%insert("dotnet") %{
/// <summary>Values by name, as casadi's std::map&lt;std::string, T&gt;</summary>
public class Dict<T> : System.Collections.Generic.Dictionary<string, T> {
  public Dict() {}
  public Dict(System.Collections.Generic.IDictionary<string, T> d) : base(d) {}
}
/// <summary>Options and other values by name (casadi's Dict): bool, long, double, string, arrays, lists,
/// nested Dicts and casadi objects</summary>
public class Dict : Dict<object> {
  public Dict() {}
  public Dict(System.Collections.Generic.IDictionary<string, object> d) : base(d) {}
  public override string ToString() => ca.str(this);
}
/// <summary>Values by name (casadi's DMDict): inputs and outputs of a Function call</summary>
public class DMDict : Dict<DM> {
  public DMDict() {}
  public DMDict(System.Collections.Generic.IDictionary<string, DM> d) : base(d) {}
  public override string ToString() => ca.str(this);
}
/// <summary>SX expressions by name (casadi's SXDict)</summary>
public class SXDict : Dict<SX> {
  public SXDict() {}
  public SXDict(System.Collections.Generic.IDictionary<string, SX> d) : base(d) {}
  public override string ToString() => ca.str(this);
}
/// <summary>MX expressions by name (casadi's MXDict)</summary>
public class MXDict : Dict<MX> {
  public MXDict() {}
  public MXDict(System.Collections.Generic.IDictionary<string, MX> d) : base(d) {}
  public override string ToString() => ca.str(this);
}
/// <summary>Lists of names by name (casadi's AuxOut), e.g. the aux argument of Function.factory</summary>
public class AuxOut : Dict<System.Collections.Generic.IEnumerable<string>> {
  public AuxOut() {}
  public AuxOut(System.Collections.Generic.IDictionary<string, System.Collections.Generic.IEnumerable<string>> d) : base(d) {}
}
%}

// var (a, b) = f.call(x, y): the outputs of a call (any List) unpack into variables, as in Python
%insert("dotnet") %{
public static class SwigListDeconstruct {
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b) {
    Check(l, 2); a = l[0]; b = l[1];
  }
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b, out T c) {
    Check(l, 3); a = l[0]; b = l[1]; c = l[2];
  }
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b, out T c, out T d) {
    Check(l, 4); a = l[0]; b = l[1]; c = l[2]; d = l[3];
  }
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b, out T c, out T d, out T e) {
    Check(l, 5); a = l[0]; b = l[1]; c = l[2]; d = l[3]; e = l[4];
  }
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b, out T c, out T d, out T e, out T f) {
    Check(l, 6); a = l[0]; b = l[1]; c = l[2]; d = l[3]; e = l[4]; f = l[5];
  }
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b, out T c, out T d, out T e, out T f, out T g) {
    Check(l, 7); a = l[0]; b = l[1]; c = l[2]; d = l[3]; e = l[4]; f = l[5]; g = l[6];
  }
  public static void Deconstruct<T>(this System.Collections.Generic.List<T> l, out T a, out T b, out T c, out T d, out T e, out T f, out T g, out T h) {
    Check(l, 8); a = l[0]; b = l[1]; c = l[2]; d = l[3]; e = l[4]; f = l[5]; g = l[6]; h = l[7];
  }
  static void Check<T>(System.Collections.Generic.List<T> l, int n) {
    if (l.Count != n) throw new System.ArgumentException("cannot unpack " + l.Count + " values into " + n + " variables");
  }
}
%}

// opti.callback(f): f(iteration) at every iteration, as Python's opti.callback(fh); f is any C# method
// taking a long (or a lambda). OptiCallback and callback_class are the plumbing behind it, hidden from
// users. As Python's self._cb, the Opti keeps the wrapper of f alive (C++ holds only a pointer).
%feature("dotnet:internal") casadi::OptiCallback;
%feature("dotnet:internal") casadi::Opti::callback_class;
%extend casadi::Opti {
  %proxycode %{
  OptiCallback swigCallback;
  /// <summary>Call f(iteration) at every solver iteration, as Python's opti.callback(fh):
  /// opti.callback(MyMonitor) with void MyMonitor(long iter), or opti.callback(i => ...)</summary>
  public void callback(System.Action<long> f) {
    var cb = new SwigCallback(f);
    callback_class(cb);
    swigCallback = cb;
  }
  /// <summary>Remove the iteration callback</summary>
  public void callback() {
    callback_class();
    swigCallback = null;
  }
  sealed class SwigCallback : OptiCallback {
    readonly System.Action<long> f;
    public SwigCallback(System.Action<long> f) { this.f = f; }
    internal override void call(long i) => f(i);
  }
  %}
}

// opti.bounded(lb, x, ub) on the instance, as in Python (C++ has it static)
%ignore casadi::Opti::bounded;
%rename(bounded) casadi::Opti::swig_bounded;
%extend casadi::Opti {
  casadi::MX swig_bounded(const casadi::MX& lb, const casadi::MX& expr, const casadi::MX& ub) const {
    return casadi::Opti::bounded(lb, expr, ub);
  }
}

// Arithmetic, comparisons and indexing of the matrix types; numbers and arrays convert implicitly
%define %dotnet_matrix_ops(T)
  public static T operator +(T x, T y) => ca.plus(x, y);
  public static T operator -(T x, T y) => ca.minus(x, y);
  /// <summary>Elementwise product, as Python's *; ca.mtimes is the matrix product</summary>
  public static T operator *(T x, T y) => ca.times(x, y);
  public static T operator /(T x, T y) => ca.rdivide(x, y);
  /// <summary>Remainder with the sign of x, as C#'s % on doubles: ca.fmod(x, y)</summary>
  public static T operator %(T x, T y) => ca.fmod(x, y);
  public static T operator -(T x) => ca.minus(new T(0.0), x);
  public static T operator +(T x) => x;
  /// <summary>Elementwise equality as an expression (x == y in constraints), as in Python; not a
  /// reference comparison: test for null with x is null</summary>
  public static T operator ==(T x, T y) => ca.eq(x, y);
  public static T operator !=(T x, T y) => ca.ne(x, y);
  public static T operator <(T x, T y) => ca.lt(x, y);
  public static T operator <=(T x, T y) => ca.le(x, y);
  public static T operator >(T x, T y) => ca.gt(x, y);
  public static T operator >=(T x, T y) => ca.ge(x, y);

  /// <summary>Entry k (0-based, column-major; negative counts from the end)</summary>
  public T this[long k] {
    get => get(new DM((double)k));
    set => set(new DM((double)k), value);
  }
  // An int literal matches this exactly (it would be ambiguous between long and Index)
  public T this[int k] {
    get => this[(long)k];
    set => this[(long)k] = value;
  }
  /// <summary>Entry k counted from the end with ^: x[^1] is the last entry</summary>
  public T this[System.Index k] {
    get => this[k.IsFromEnd ? -(long)k.Value : k.Value];
    set => this[k.IsFromEnd ? -(long)k.Value : k.Value] = value;
  }
  /// <summary>Entries in a range of linear indices, e.g. x[1..3], x[^2..]</summary>
  public T this[Slice k] {
    get => get(k);
    set => set(k, value);
  }
  /// <summary>Entries at the given linear indices</summary>
  public T this[System.Collections.Generic.IReadOnlyList<long> k] {
    get => get(SwigIndex(k));
    set => set(SwigIndex(k), value);
  }
  /// <summary>Entry (i, j), 0-based</summary>
  public T this[long i, long j] {
    get => get(new DM((double)i), new DM((double)j));
    set => set(new DM((double)i), new DM((double)j), value);
  }
  public T this[Slice i, Slice j] {
    get => get(i, j);
    set => set(i, j, value);
  }
  public T this[long i, Slice j] {
    get => get(new Slice(i), j);
    set => set(new Slice(i), j, value);
  }
  public T this[Slice i, long j] {
    get => get(i, new Slice(j));
    set => set(i, new Slice(j), value);
  }
  /// <summary>Rows/columns at index lists, as Python's x[1, [0, 10, 20]]</summary>
  public T this[long i, System.Collections.Generic.IReadOnlyList<long> j] {
    get => get(ca.DM((double)i), SwigIndex(j));
    set => set(ca.DM((double)i), SwigIndex(j), value);
  }
  public T this[System.Collections.Generic.IReadOnlyList<long> i, long j] {
    get => get(SwigIndex(i), ca.DM((double)j));
    set => set(SwigIndex(i), ca.DM((double)j), value);
  }
  public T this[System.Collections.Generic.IReadOnlyList<long> i, System.Collections.Generic.IReadOnlyList<long> j] {
    get => get(SwigIndex(i), SwigIndex(j));
    set => set(SwigIndex(i), SwigIndex(j), value);
  }
  public T this[Slice i, System.Collections.Generic.IReadOnlyList<long> j] {
    get => get(i, SwigIndex(j));
    set => set(i, SwigIndex(j), value);
  }
  public T this[System.Collections.Generic.IReadOnlyList<long> i, Slice j] {
    get => get(SwigIndex(i), j);
    set => set(SwigIndex(i), j, value);
  }

  /// <summary>The entries in the pattern sp, as Python's x[sp]</summary>
  public T this[Sparsity sp] {
    get => get(sp);
    set => set(sp, value);
  }
  // Index lists: arrays and the lists casadi returns (e.g. Sparsity.scc)
  static DM SwigIndex(System.Collections.Generic.IReadOnlyList<long> k) =>
    k is long[] a ? (DM)a : (DM)System.Linq.Enumerable.ToArray(k);

  /// <summary>The nonzeros, as Python's x.nz: x.nz[k], x.nz[1..3], x.nz[[0, 2]], x.nz.Count</summary>
  public Nonzeros nz => new Nonzeros(this);
  public sealed class Nonzeros {
    readonly T x;
    internal Nonzeros(T x) { this.x = x; }
    public long Count => x.nnz();
    public T this[long k] {
      get => x.get_nz(new DM((double)k));
      set => x.set_nz(new DM((double)k), value);
    }
    public T this[int k] {
      get => this[(long)k];
      set => this[(long)k] = value;
    }
    public T this[System.Index k] {
      get => this[k.IsFromEnd ? -(long)k.Value : k.Value];
      set => this[k.IsFromEnd ? -(long)k.Value : k.Value] = value;
    }
    public T this[Slice k] {
      get => x.get_nz(k);
      set => x.set_nz(k, value);
    }
    public T this[System.Collections.Generic.IReadOnlyList<long> k] {
      get => x.get_nz(SwigIndex(k));
      set => x.set_nz(SwigIndex(k), value);
    }
  }

  public override string ToString() => str();
%enddef

// Host values convert to DM through DM's own conversion only: the constructor dispatcher would also
// try std::vector<std::vector<double>> and turn a 1xn array into an nx1 one
%extend casadi::Matrix<double> {
  static casadi::Matrix<double> swig_from_value(const casadi::Matrix<double>& x) { return x; }
}
%extend casadi::Matrix<double> {
  %proxycode %{
  // Arrays convert in C++, as the copy constructor does for any numeric value (shape kept)
  internal static DM FromValue(object x) => SwigRT.Call1<DM>(SwigNative.swigcs_DM_swig_from_value, 1, x);
  /// <summary>A column vector, as Python's DM([1, 2, 3])</summary>
  public DM(double[] x) : base(SwigRT.Owned.Pending) {
    // null reaches C++, which rejects it (SwigException), as for any other null argument
    if (x != null && x.Length == 0) SwigRT.Construct(this, SwigNative.swigcs_new_DM, 0L, 1L);
    else SwigRT.Construct(this, SwigNative.swigcs_DM_swig_from_value, x);
  }
  /// <summary>A dense matrix, row by row, as Python's DM([[1, 2], [3, 4]])</summary>
  public DM(double[,] x) : base(SwigRT.Owned.Pending) {
    SwigRT.Construct(this, SwigNative.swigcs_DM_swig_from_value, x);
  }
  /// <summary>A dense matrix from its rows, as Python's DM([[1, 2], [3, 4]]): DM([[1, 2], [3, 4]])</summary>
  public DM(double[][] rows) : this(Rows(rows)) {}
  internal static double[,] Rows(double[][] rows) {
    if (rows == null) return null;
    for (int i = 0; i < rows.Length; ++i)
      if (rows[i] == null) throw new System.ArgumentException("row " + i + " is null", nameof(rows));
    int nr = rows.Length, nc = nr == 0 ? 0 : rows[0].Length;
    var m = new double[nr, nc];
    for (int i = 0; i < nr; ++i) {
      if (rows[i].Length != nc) throw new System.ArgumentException("rows of different lengths: " + nc + " and " + rows[i].Length);
      for (int j = 0; j < nc; ++j) m[i, j] = rows[i][j];
    }
    return m;
  }
  public static implicit operator DM(double x) => new DM(x);
  /// <summary>A column vector</summary>
  public static implicit operator DM(double[] x) => x is null ? null : new DM(x);
  public static implicit operator DM(long[] x) => x is null ? null : x.Length == 0 ? new DM(0, 1) : FromValue(x);
  public static implicit operator DM(double[,] x) => x is null ? null : new DM(x);
  public static implicit operator DM(System.Collections.Generic.List<double> x) => x is null ? null : (DM)x.ToArray();
  public static explicit operator double(DM x) => x.to_double();
  /// <summary>Dense values, row by row (as Java's full())</summary>
  public double[,] full() => ToArray();
  /// <summary>Dense values, row by row</summary>
  public double[,] ToArray() {
    long nr = size1(), nc = size2();
    double[] d = ca.densify(this).nonzeros().ToArray();
    double[,] r = new double[nr, nc];
    for (long j = 0; j < nc; ++j) for (long i = 0; i < nr; ++i) r[i, j] = d[i + j * nr];
    return r;
  }
  %}
  %proxycode {
  %dotnet_matrix_ops(DM)
  }
}
%extend casadi::Matrix<casadi::SXElem> {
  %proxycode %{
  public static implicit operator SX(double x) => new SX(x);
  public static implicit operator SX(DM x) => new SX(x);
  public static implicit operator SX(double[] x) => new SX((DM)x);
  public static implicit operator SX(double[,] x) => new SX((DM)x);
  public static explicit operator double(SX x) => x.to_double();
  /// <summary>A constant column vector / dense matrix (row by row)</summary>
  public SX(double[] x) : base(SwigRT.Owned.Pending) { SwigRT.Construct(this, SwigNative.swigcs_new_SX, new DM(x)); }
  public SX(double[,] x) : base(SwigRT.Owned.Pending) { SwigRT.Construct(this, SwigNative.swigcs_new_SX, new DM(x)); }
  public SX(double[][] rows) : base(SwigRT.Owned.Pending) { SwigRT.Construct(this, SwigNative.swigcs_new_SX, new DM(rows)); }
  %}
  %proxycode {
  %dotnet_matrix_ops(SX)
  }
}
%extend casadi::MX {
  %proxycode %{
  public static implicit operator MX(double x) => new MX(x);
  public static implicit operator MX(DM x) => new MX(x);
  public static implicit operator MX(double[] x) => new MX((DM)x);
  public static implicit operator MX(double[,] x) => new MX((DM)x);
  public static explicit operator double(MX x) => x.to_double();
  /// <summary>A constant column vector / dense matrix (row by row)</summary>
  public MX(double[] x) : base(SwigRT.Owned.Pending) { SwigRT.Construct(this, SwigNative.swigcs_new_MX, new DM(x)); }
  public MX(double[,] x) : base(SwigRT.Owned.Pending) { SwigRT.Construct(this, SwigNative.swigcs_new_MX, new DM(x)); }
  public MX(double[][] rows) : base(SwigRT.Owned.Pending) { SwigRT.Construct(this, SwigNative.swigcs_new_MX, new DM(rows)); }
  %}
  %proxycode {
  %dotnet_matrix_ops(MX)
  }
}

// Ranges index like Python slices: x[1..3], x[^1], x[..]
%extend casadi::Slice {
  %proxycode %{
  // No implicit long -> Slice: an integer argument would be ambiguous between the Slice and DM index overloads
  /// <summary>One entry counted with an Index, e.g. x[.., ^1]</summary>
  public static implicit operator Slice(System.Index i) => new Slice(i.IsFromEnd ? -(long)i.Value : i.Value);
  public static implicit operator Slice(System.Range r) {
    long start = r.Start.IsFromEnd ? -r.Start.Value : r.Start.Value;
    long stop = r.End.IsFromEnd ? (r.End.Value == 0 ? long.MaxValue : -r.End.Value) : r.End.Value;
    return new Slice(start, stop);
  }
  public override string ToString() => str();
  %}
}

%extend casadi::Sparsity {
  %proxycode %{
  /// <summary>Union of the patterns (unite), as Python's +</summary>
  public static Sparsity operator +(Sparsity x, Sparsity y) => x.plus(y);
  /// <summary>Intersection of the patterns (intersect), as Python's *</summary>
  public static Sparsity operator *(Sparsity x, Sparsity y) => x.times(y);
  /// <summary>Same pattern (is_equal), as Python's ==</summary>
  public static bool operator ==(Sparsity x, Sparsity y) => x is null ? y is null : !(y is null) && x.is_equal(y);
  public static bool operator !=(Sparsity x, Sparsity y) => !(x == y);
  public override bool Equals(object o) => o is Sparsity s && is_equal(s);
  public override int GetHashCode() => hash().GetHashCode();
  public override string ToString() => str();
  %}
}

// Printing shows casadi's description, as Python's str() and Java's toString()
// (SharedObject covers Function, Opti, DaeBuilder, Importer, Linsol, XmlFile, Resource, ...)
%extend casadi::SharedObject {
  %proxycode %{
  public override string ToString() => str();
  %}
}
// Classes with their own str() (C# str() is not virtual, SharedObject's would print nothing)
%extend casadi::Opti {
  %proxycode %{
  public override string ToString() => str();
  %}
}
%extend casadi::OptiSol {
  %proxycode %{
  public override string ToString() => str();
  %}
}
%extend casadi::NlpBuilder {
  %proxycode %{
  public override string ToString() => str();
  %}
}

// Opti records the C# caller of variable/parameter/subject_to in the user dict ("stacktrace"),
// as Python, MATLAB and Java do; error messages then point at the user's code
%rename(swig_variable) casadi::Opti::variable;
%rename(swig_parameter) casadi::Opti::parameter;
%rename(swig_subject_to) casadi::Opti::subject_to;
%extend casadi::Opti {
  %proxycode %{
  static Dict SwigStacktrace(bool all) {
    var st = new System.Collections.Generic.List<object>();
    foreach (var fr in new System.Diagnostics.StackTrace(1, true).GetFrames()) {
      var m = fr.GetMethod();
      if (m == null || m.DeclaringType == null || typeof(Opti).IsAssignableFrom(m.DeclaringType)) continue;
      st.Add(new Dict {
        ["file"] = System.IO.Path.GetFileName(fr.GetFileName() ?? ""),
        ["line"] = (long)fr.GetFileLineNumber(),
        ["name"] = m.Name });
      if (!all) break;
    }
    return new Dict { ["stacktrace"] = st };
  }
  static Dict SwigOpts(System.Collections.Generic.IDictionary<string, object> o) =>
    o == null ? new Dict() : o as Dict ?? new Dict(o);

  /// <summary>Create a decision variable (symbol): n x m, with an attribute ("full", "symmetric")</summary>
  public MX variable(long n = 1, long m = 1, string attribute = "full") {
    MX r = swig_variable(n, m, attribute);
    update_user_dict(r, SwigStacktrace(false));
    return r;
  }
  public MX variable(Sparsity sp, string attribute = "full") {
    MX r = swig_variable(sp, attribute);
    update_user_dict(r, SwigStacktrace(false));
    return r;
  }
  public MX variable(MX symbol, string attribute = "full") {
    MX r = swig_variable(symbol, attribute);
    update_user_dict(r, SwigStacktrace(false));
    return r;
  }
  /// <summary>Create a parameter (symbol): fixed during optimization, set with set_value</summary>
  public MX parameter(long n = 1, long m = 1, string attribute = "full") {
    MX r = swig_parameter(n, m, attribute);
    update_user_dict(r, SwigStacktrace(false));
    return r;
  }
  public MX parameter(Sparsity sp, string attribute = "full") {
    MX r = swig_parameter(sp, attribute);
    update_user_dict(r, SwigStacktrace(false));
    return r;
  }
  public MX parameter(MX symbol, string attribute = "full") {
    MX r = swig_parameter(symbol, attribute);
    update_user_dict(r, SwigStacktrace(false));
    return r;
  }
  /// <summary>Add constraints: g is a (chained) comparison such as x &gt;= 0 or 0 &lt;= x &lt;= 1</summary>
  public void subject_to(MX g, System.Collections.Generic.IDictionary<string, object> options = null) {
    try { swig_subject_to(g, SwigOpts(options)); } finally { update_user_dict(g, SwigStacktrace(true)); }
  }
  public void subject_to(System.Collections.Generic.IEnumerable<MX> g, System.Collections.Generic.IDictionary<string, object> options = null) {
    var l = new System.Collections.Generic.List<MX>(g);
    try { swig_subject_to(l, SwigOpts(options)); } finally { update_user_dict(l, SwigStacktrace(true)); }
  }
  public void subject_to(MX g, DM linear_scale, System.Collections.Generic.IDictionary<string, object> options = null) {
    try { swig_subject_to(g, linear_scale, SwigOpts(options)); } finally { update_user_dict(g, SwigStacktrace(true)); }
  }
  public void subject_to(System.Collections.Generic.IEnumerable<MX> g, DM linear_scale, System.Collections.Generic.IDictionary<string, object> options = null) {
    var l = new System.Collections.Generic.List<MX>(g);
    try { swig_subject_to(l, linear_scale, SwigOpts(options)); } finally { update_user_dict(l, SwigStacktrace(true)); }
  }
  /// <summary>Clear all constraints (the objective, variables, parameters and values are kept)</summary>
  public void subject_to() => swig_subject_to();
  %}
}

// A C# override that is cancelled (throws OperationCanceledException, as
// CancellationToken.ThrowIfCancellationRequested() does) interrupts casadi, as KeyboardInterrupt in a
// Python callback: the solve stops instead of counting a failed evaluation, also with
// iteration_callback_ignore_errors
%feature("director:cancel") "throw casadi::KeyboardInterruptException();";

// Callback's numeric override is eval_dm (as in Rust): Function.eval<T>(...) is how a Function is called
%rename(eval_dm) casadi::Callback::eval;

// Callback.eval_buffer: arg and res reach the override as lists of ReadOnlyMemory<double> /
// Memory<double> over casadi's own storage (no copy; Empty for an absent input or output),
// valid while the call runs: res[0].Span[i] = arg[0].Span[i] * arg[0].Span[i]
%{
namespace casadi {
  SwigRV* dotnet_buffers(double** p, const std::vector<casadi_int>& sz) {
    SwigRV* r = SWIG_Guest_NewList(sz.size());
    for (size_t i = 0; i < sz.size(); ++i) r->items[i] = SWIG_Guest_NewF64Buffer(p[i], sz[i]);
    return r;
  }
  // Pointers and lengths of a list of buffers (as received from casadi) or nulls
  bool dotnet_from_buffers(SwigRV* l, std::vector<double*>& p, std::vector<casadi_int>& sz) {
    if (!l || l->kind != SWIG_RV_LIST) return false;
    p.assign(l->items.size(), 0);
    sz.assign(l->items.size(), 0);
    for (size_t i = 0; i < l->items.size(); ++i) {
      SwigRV* e = l->items[i];
      if (!e || e->kind == SWIG_RV_NIL) continue;
      if (e->kind != SWIG_RV_BUF) return false;
      p[i] = static_cast<double*>(e->ptr);
      sz[i] = static_cast<casadi_int>(e->rows);
    }
    return true;
  }
} // namespace casadi
%}
%define %dotnet_buffers(PTR, SIZES, CSTYPE)
%typemap(cstype) (PTR, SIZES) CSTYPE
%typemap(directorin, noblock=1) (PTR, SIZES) {
  $input = casadi::dotnet_buffers(const_cast<double**>($1), $2);
}
%typemap(in, noblock=1) (PTR, SIZES) (std::vector<double*> p, std::vector<casadi_int> sz) {
  if (!casadi::dotnet_from_buffers($input, p, sz)) SWIG_exception_fail(SWIG_TypeError, "Expected a list of buffers received from casadi");
  $1 = ($1_ltype)casadi::get_ptr(p);
  $2 = &sz;
}
%enddef
%dotnet_buffers(const double** arg, const std::vector<casadi_int>& sizes_arg, "System.Collections.Generic.IReadOnlyList<System.ReadOnlyMemory<double>>")
%dotnet_buffers(double** res, const std::vector<casadi_int>& sizes_res, "System.Collections.Generic.IReadOnlyList<System.Memory<double>>")

// Bit-vector dependency propagation (C++'s f(arg, res) and f.rev(arg, res) on bvec_t): each bit of
// a ulong is one direction, 64 at once; f.sp_forward(arg, res) and f.sp_reverse(arg, res) work on
// one ulong[] per input/output (null: not propagated), in place as in C++
%feature("dotnet:internal") casadi::Function::swig_sp_forward;
%feature("dotnet:internal") casadi::Function::swig_sp_reverse;
%extend casadi::Function {
  std::vector< std::vector<casadi_int> > swig_sp_forward(const std::vector< std::vector<casadi_int> >& arg) const {
    casadi_assert(arg.size()==$self->n_in(), "sp_forward: expected " + casadi::str($self->n_in()) + " inputs, got " + casadi::str(arg.size()));
    std::vector< std::vector<casadi::bvec_t> > a(arg.size()), r($self->n_out());
    std::vector<const casadi::bvec_t*> ap(arg.size(), 0);
    std::vector<casadi::bvec_t*> rp(r.size(), 0);
    for (casadi_int i=0; i<$self->n_in(); ++i) {
      if (arg[i].empty() && $self->nnz_in(i)>0) continue;
      casadi_assert(arg[i].size()==$self->nnz_in(i), "sp_forward: input " + casadi::str(i) + " has "
        + casadi::str($self->nnz_in(i)) + " nonzeros, got " + casadi::str(arg[i].size()) + " seeds");
      a[i].assign(arg[i].begin(), arg[i].end());
      ap[i] = casadi::get_ptr(a[i]);
    }
    for (casadi_int i=0; i<$self->n_out(); ++i) {
      r[i].assign($self->nnz_out(i), 0);
      rp[i] = casadi::get_ptr(r[i]);
    }
    (*$self)(ap, rp);
    std::vector< std::vector<casadi_int> > ret(r.size());
    for (size_t i=0; i<r.size(); ++i) ret[i].assign(r[i].begin(), r[i].end());
    return ret;
  }
  std::vector< std::vector<casadi_int> > swig_sp_reverse(const std::vector< std::vector<casadi_int> >& arg,
                                                         const std::vector< std::vector<casadi_int> >& res) const {
    casadi_assert(arg.size()==$self->n_in(), "sp_reverse: expected " + casadi::str($self->n_in()) + " inputs, got " + casadi::str(arg.size()));
    casadi_assert(res.size()==$self->n_out(), "sp_reverse: expected " + casadi::str($self->n_out()) + " outputs, got " + casadi::str(res.size()));
    std::vector< std::vector<casadi::bvec_t> > a(arg.size()), r(res.size());
    std::vector<casadi::bvec_t*> ap(arg.size(), 0), rp(res.size(), 0);
    for (casadi_int i=0; i<$self->n_in(); ++i) {
      if (arg[i].empty() && $self->nnz_in(i)>0) continue;
      casadi_assert(arg[i].size()==$self->nnz_in(i), "sp_reverse: input " + casadi::str(i) + " has "
        + casadi::str($self->nnz_in(i)) + " nonzeros, got " + casadi::str(arg[i].size()) + " seeds");
      a[i].assign(arg[i].begin(), arg[i].end());
      ap[i] = casadi::get_ptr(a[i]);
    }
    for (casadi_int i=0; i<$self->n_out(); ++i) {
      if (res[i].empty() && $self->nnz_out(i)>0) continue;
      casadi_assert(res[i].size()==$self->nnz_out(i), "sp_reverse: output " + casadi::str(i) + " has "
        + casadi::str($self->nnz_out(i)) + " nonzeros, got " + casadi::str(res[i].size()) + " seeds");
      r[i].assign(res[i].begin(), res[i].end());
      rp[i] = casadi::get_ptr(r[i]);
    }
    casadi_assert($self->rev(ap, rp)==0, "sp_reverse: propagation failed");
    // the inputs, then the outputs (cleared by the propagation)
    std::vector< std::vector<casadi_int> > ret(a.size() + r.size());
    for (size_t i=0; i<a.size(); ++i) ret[i].assign(a[i].begin(), a[i].end());
    for (size_t i=0; i<r.size(); ++i) ret[a.size()+i].assign(r[i].begin(), r[i].end());
    return ret;
  }
  %proxycode %{
  static System.Collections.Generic.List<long[]> SwigSeeds(System.Collections.Generic.IReadOnlyList<ulong[]> x) {
    var r = new System.Collections.Generic.List<long[]>();
    foreach (ulong[] a in x) r.Add(a == null ? new long[0] : System.Array.ConvertAll(a, v => unchecked((long)v)));
    return r;
  }
  static void SwigSeedsBack(System.Collections.Generic.List<long> from, ulong[] to) {
    if (to == null) return;
    for (int k = 0; k < to.Length; ++k) to[k] = unchecked((ulong)from[k]);
  }
  /// <summary>Forward dependency propagation, as C++'s f(arg, res) on bvec_t: res[i][k] gets the
  /// bits of all input seeds output nonzero k depends on (64 directions per ulong); one array per
  /// input/output, holding its nonzeros (null: none)</summary>
  public void sp_forward(System.Collections.Generic.IReadOnlyList<ulong[]> arg, System.Collections.Generic.IReadOnlyList<ulong[]> res) {
    var r = swig_sp_forward(SwigSeeds(arg));
    for (int i = 0; i < r.Count && i < res.Count; ++i) SwigSeedsBack(r[i], res[i]);
  }
  /// <summary>Reverse dependency propagation, as C++'s f.rev(arg, res) on bvec_t: the bits of
  /// res[i][k] are added to the inputs it depends on, and res is cleared</summary>
  public void sp_reverse(System.Collections.Generic.IReadOnlyList<ulong[]> arg, System.Collections.Generic.IReadOnlyList<ulong[]> res) {
    var r = swig_sp_reverse(SwigSeeds(arg), SwigSeeds(res));
    for (int i = 0; i < arg.Count; ++i) SwigSeedsBack(r[i], arg[i]);
    for (int i = 0; i < res.Count; ++i) SwigSeedsBack(r[arg.Count + i], res[i]);
  }
  %}
}

// An array packs as the vector it is: pack(new long[] {...}) would otherwise be ambiguous between
// pack(IEnumerable<long>) and pack(DM) (arrays convert to DM implicitly)
%extend casadi::SerializerBase {
  %proxycode %{
  /// <summary>Packs a vector of integers</summary>
  public void pack(long[] e) => pack((System.Collections.Generic.IEnumerable<long>)e);
  /// <summary>Packs a vector of doubles</summary>
  public void pack(double[] e) => pack((System.Collections.Generic.IEnumerable<double>)e);
  %}
}

// Generic unpack, as Python's and Java's: the next item, whatever its type
%extend casadi::DeserializerBase {
  %proxycode %{
  /// <summary>Unpacks the next item, whatever its type</summary>
  public object unpack() {
    string name = SerializerBase.type_to_string(pop_type());
    var m = GetType().GetMethod("blind_unpack_" + name, System.Type.EmptyTypes);
    if (m == null) throw new System.InvalidOperationException("cannot unpack " + name);
    try {
      return m.Invoke(this, null);
    } catch (System.Reflection.TargetInvocationException e) when (e.InnerException != null) {
      System.Runtime.ExceptionServices.ExceptionDispatchInfo.Capture(e.InnerException).Throw();
      throw;
    }
  }
  %}
}

// Plugins and headers next to the casadi_dotnet library (as Java's NativeLoader directory)
%{
#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif
#include <sys/stat.h>
namespace casadi {
  static std::string dotnet_library_directory() {
    std::string path;
#ifdef _WIN32
    HMODULE h = 0;
    char buf[MAX_PATH];
    if (GetModuleHandleExA(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS | GET_MODULE_HANDLE_EX_FLAG_UNCHANGED_REFCOUNT,
                           reinterpret_cast<LPCSTR>(&dotnet_library_directory), &h)
        && GetModuleFileNameA(h, buf, MAX_PATH)) path = buf;
#else
    Dl_info info;
    if (dladdr(reinterpret_cast<void*>(&dotnet_library_directory), &info) && info.dli_fname) path = info.dli_fname;
#endif
    size_t k = path.find_last_of("/\\");
    return k == std::string::npos ? std::string() : path.substr(0, k);
  }
  static bool dotnet_is_dir(const std::string& p) {
    struct stat s;
    return stat(p.c_str(), &s) == 0 && (s.st_mode & S_IFDIR);
  }
} // namespace casadi
%}
%init %{
  {
    std::string dir = casadi::dotnet_library_directory();
    if (!dir.empty()) {
      casadi::GlobalOptions::setCasadiPath(dir);
      for (const char* rel : {"/include", "/../include"}) {
        if (casadi::dotnet_is_dir(dir + rel)) {
          casadi::GlobalOptions::setCasadiIncludePath(dir + rel);
          break;
        }
      }
    }
  }
%}

// Calling a Function, as in Python: f.call([a, b]) or f.call(dict) is the strongly typed form (all
// outputs, as List<T> or a dict), f.eval<T>(...) the adaptive one, as Python's f(...): T says what
// comes back and decides numeric (DM, double) or symbolic (SX, MX) evaluation; the inputs are promoted
// to that kind.
//   DM y = f.eval<DM>(x, 2.0);  var (H, g) = f.eval<(DM, DM)>(x);  MXDict r = f.eval<MXDict>(("x", a), ("p", b));
%extend casadi::Function {
  %proxycode %{
  /// <summary>Evaluate, as Python's f(...): T is what comes back and decides numeric or symbolic evaluation.
  /// T = DM or double (a scalar output): numeric; SX or MX: symbolic; a tuple such as (DM, DM) for that
  /// many outputs; DMDict, SXDict or MXDict for all outputs by name. The arguments are the inputs in order,
  /// or ("name", value) pairs; each is promoted to the kind of T (a double, double[], DM, SX or MX).
  /// Throws when T does not match the outputs, e.g. "f has 2 outputs; eval&lt;DM&gt; takes 1".</summary>
  public T eval<T>(params object[] args) {
    System.Type t = typeof(T);
    System.Type kind = SwigEvalKind(t, t);
    bool named = args != null && args.Length > 0 && SwigEvalNamed(args[0]);
    if (args == null) args = new object[] { null };
    // Outputs, by position and by name
    System.Collections.IList res;
    if (named) {
      var d = new System.Collections.Generic.Dictionary<string, object>();
      foreach (object a in args) {
        if (!SwigEvalNamed(a)) throw new System.ArgumentException("eval<" + SwigTypeName(t) + ">: either all arguments are (name, value) pairs or none");
        var p = (System.Runtime.CompilerServices.ITuple)a;
        d[(string)p[0]] = SwigEvalInput(p[1], kind, "input '" + p[0] + "'");
      }
      res = SwigEvalNamedCall(d, kind);
    } else {
      var l = new System.Collections.ArrayList();
      for (int i = 0; i < args.Length; ++i) l.Add(SwigEvalInput(args[i], kind, "input " + i));
      res = SwigEvalCall(l, kind);
    }
    long n = n_out();
    if (typeof(System.Collections.IDictionary).IsAssignableFrom(t)) {
      var r = (System.Collections.IDictionary)System.Activator.CreateInstance(t);
      for (int i = 0; i < n; ++i) r[name_out(i)] = res[i];
      return (T)r;
    }
    if (typeof(System.Runtime.CompilerServices.ITuple).IsAssignableFrom(t)) {
      System.Type[] el = t.GetGenericArguments();
      if (n != el.Length) throw new System.ArgumentException(name() + " has " + n + " output" + (n == 1 ? "" : "s") + "; eval<" + SwigTypeName(t) + "> takes " + el.Length);
      object[] items = new object[el.Length];
      for (int i = 0; i < el.Length; ++i) items[i] = SwigEvalOutput(res[i], el[i], i);
      return (T)System.Activator.CreateInstance(t, items);
    }
    if (n != 1) throw new System.ArgumentException(name() + " has " + n + " outputs; eval<" + SwigTypeName(t) + "> takes 1");
    return (T)SwigEvalOutput(res[0], t, 0);
  }

  /// <summary>The kind of evaluation (DM, SX or MX) a result type asks for</summary>
  static System.Type SwigEvalKind(System.Type t, System.Type whole) {
    if (t == typeof(DM) || t == typeof(double) || t == typeof(DMDict)) return typeof(DM);
    if (t == typeof(SX) || t == typeof(SXDict)) return typeof(SX);
    if (t == typeof(MX) || t == typeof(MXDict)) return typeof(MX);
    if (t.IsGenericType && typeof(System.Runtime.CompilerServices.ITuple).IsAssignableFrom(t) && t.Name.StartsWith("ValueTuple")) {
      System.Type k = null;
      foreach (System.Type e in t.GetGenericArguments()) {
        if (typeof(System.Runtime.CompilerServices.ITuple).IsAssignableFrom(e)) k = null;
        else {
          System.Type ek = SwigEvalKind(e, whole);
          if (k != null && ek != k) throw new System.ArgumentException("eval<" + SwigTypeName(whole) + ">: outputs of one kind (DM/double, SX or MX)");
          k = ek;
          continue;
        }
        throw new System.ArgumentException("eval<" + SwigTypeName(whole) + ">: tuples of at most 7 outputs");
      }
      if (k != null) return k;
    }
    throw new System.ArgumentException("eval<" + SwigTypeName(whole) + ">: T is DM, double, SX, MX, a tuple of these, DMDict, SXDict or MXDict");
  }

  static bool SwigEvalNamed(object a) =>
    a is System.Runtime.CompilerServices.ITuple p && p.Length == 2 && p[0] is string;

  /// <summary>An input promoted to the kind of evaluation</summary>
  static object SwigEvalInput(object x, System.Type kind, string what) {
    if (x is SX || x is MX) {
      if (x.GetType() == kind) return x;
      throw new System.ArgumentException("eval: " + what + " is " + x.GetType().Name + ", which does not convert to " + kind.Name
        + (kind == typeof(DM) ? " (numeric evaluation; ask for SX or MX results to evaluate symbolically)" : ""));
    }
    DM d;
    switch (x) {
      case DM m: d = m; break;
      case double v: d = new DM(v); break;
      case float v: d = new DM(v); break;
      case int v: d = new DM(v); break;
      case long v: d = new DM(v); break;
      case double[] v: d = v; break;
      case double[,] v: d = v; break;
      case long[] v: d = v; break;
      case System.Collections.Generic.List<double> v: d = v; break;
      case null: throw new System.ArgumentException("eval: " + what + " is null");
      default: throw new System.ArgumentException("eval: " + what + " is a " + x.GetType().Name + "; expected DM, double, double[], SX or MX");
    }
    if (kind == typeof(DM)) return d;
    if (kind == typeof(SX)) return new SX(d);
    return new MX(d);
  }

  System.Collections.IList SwigEvalCall(System.Collections.ArrayList l, System.Type kind) {
    if (kind == typeof(DM)) return call(System.Linq.Enumerable.Cast<DM>(l));
    if (kind == typeof(SX)) return call(System.Linq.Enumerable.Cast<SX>(l));
    return call(System.Linq.Enumerable.Cast<MX>(l));
  }

  System.Collections.IList SwigEvalNamedCall(System.Collections.Generic.Dictionary<string, object> d, System.Type kind) {
    var r = new System.Collections.ArrayList();
    System.Collections.IDictionary o;
    if (kind == typeof(DM)) o = call(new DMDict(System.Linq.Enumerable.ToDictionary(d, e => e.Key, e => (DM)e.Value)));
    else if (kind == typeof(SX)) o = call(new SXDict(System.Linq.Enumerable.ToDictionary(d, e => e.Key, e => (SX)e.Value)));
    else o = call(new MXDict(System.Linq.Enumerable.ToDictionary(d, e => e.Key, e => (MX)e.Value)));
    for (int i = 0; i < n_out(); ++i) r.Add(o[name_out(i)]);
    return r;
  }

  object SwigEvalOutput(object y, System.Type t, int i) {
    if (t != typeof(double)) return y;
    var d = (DM)y;
    if (!d.is_scalar()) throw new System.ArgumentException(name() + ": output " + i + " (" + name_out(i) + ") is " + d.size1() + "x" + d.size2() + "; eval<double> takes a scalar");
    return d.to_double();
  }

  static string SwigTypeName(System.Type t) {
    if (t.IsGenericType && t.Name.StartsWith("ValueTuple"))
      return "(" + string.Join(", ", System.Array.ConvertAll(t.GetGenericArguments(), SwigTypeName)) + ")";
    return t == typeof(double) ? "double" : t.Name;
  }

  public override string ToString() => str();
  %}
}
