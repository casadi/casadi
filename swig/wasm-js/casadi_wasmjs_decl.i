// Python's names
%rename(logic_and) casadi_and;
%rename(logic_or) casadi_or;
%rename(logic_not) casadi_not;
%rename(logic_all) casadi_all;
%rename(logic_any) casadi_any;
%rename(nonzero) __nonzero__;
// Operators are named functions (no operator overloading in JS): -x is uminus(x)
%rename(uminus) operator-() const;
%rename(uplus) operator+() const;

// casadi printout goes to process.stdout / process.stderr (node) at call time, as Python's
// sys.stdout, so it can be redirected and keeps its order with console.log; browsers get
// whole lines on console.log / console.error
%{
#include <emscripten/em_js.h>
EM_JS(void, casadi_wasmjs_write, (const char* s, int n, int error), {
  const t = UTF8ToString(s, n);
  if (typeof process !== "undefined" && process.stdout && process.stdout.write) {
    (error ? process.stderr : process.stdout).write(t);
    return;
  }
  const k = error ? "__casadi_err" : "__casadi_out";
  let b = (globalThis[k] || "") + t, i;
  while ((i = b.indexOf("\n")) >= 0) {
    (error ? console.error : console.log)(b.slice(0, i));
    b = b.slice(i + 1);
  }
  globalThis[k] = b;
});
namespace casadi {
  static void wasmjslogger(const char* s, std::streamsize num, bool error) {
    casadi_wasmjs_write(s, static_cast<int>(num), error ? 1 : 0);
  }
  static void wasmjsflush(bool error) {}
  static struct WasmjsLogger {
    WasmjsLogger() { Logger::writeFun = wasmjslogger; Logger::flush = wasmjsflush; }
  } wasmjs_logger;
} // namespace casadi
%}

// Linsol: only as the element of a std::vector in the serializer API
%fragment(SWIG_Traits_frag(casadi::Linsol));

// Director typemaps; after %casadi_typemaps (last registered wins)

%casadi_director_class(casadi::Sparsity)
%casadi_director_class(casadi::Matrix<double>)
%casadi_director_class(casadi::MX)
%casadi_director_class(casadi::Matrix<casadi::SXElem>)
%casadi_director_class(casadi::Matrix<casadi_int>)
%casadi_director_class(casadi::Function)
%casadi_director_class(casadi::Slice)
%casadi_director_class(casadi::SXElem)
// No GenericType: JS sees plain values

%casadi_director_vec(casadi::Sparsity)
%casadi_director_vec(casadi::Matrix<double>)
%casadi_director_vec(casadi::MX)
%casadi_director_vec(casadi::Matrix<casadi::SXElem>)
%casadi_director_vec(casadi::Function)

%casadi_director_vec_str

// jsout for every dict-shaped return type
%casadi_dict_jsout(casadi::GenericType)
%casadi_dict_jsout(casadi::Sparsity)
%casadi_dict_jsout(casadi::Matrix<double>)
%casadi_dict_jsout(casadi::MX)
%casadi_dict_jsout(casadi::Matrix<casadi::SXElem>)
%casadi_dict_jsout(std::vector<std::string>)
%casadi_dict_jsout(std::vector< casadi::Sparsity >)
%casadi_dict_jsout(std::vector< casadi::Matrix<double> >)
%casadi_dict_jsout(std::vector< casadi::MX >)
%casadi_dict_jsout(std::vector< casadi::Matrix<casadi::SXElem> >)

// eval_buffer: arg and res reach JS as arrays of Float64Array views over the wasm heap (null for a null)
%{
namespace casadi {
  EM_VAL wasmjs_buffers(double** p, const std::vector<casadi_int>& sz) {
    emscripten::val r = emscripten::val::array();
    for (size_t i = 0; i < sz.size(); ++i) {
      r.call<void>("push", p[i] ? emscripten::val(emscripten::typed_memory_view(
        static_cast<size_t>(sz[i]), p[i])) : emscripten::val::null());
    }
    return r.release_ownership();
  }
  // Pointers and lengths of an array of Float64Array views over the wasm heap
  bool wasmjs_from_buffers(EM_VAL h, std::vector<double*>& p, std::vector<casadi_int>& sz) {
    if (!h) return false;
    emscripten::val a = SWIG_WASMJS_Borrow(h);
    if (!SWIG_WASMJS_IsArray(a)) return false;
    emscripten::val heap = emscripten::val(emscripten::typed_memory_view(0, static_cast<double*>(0)))["buffer"];
    emscripten::val f64 = emscripten::val::global("Float64Array");
    size_t n = a["length"].as<size_t>();
    p.resize(n);
    sz.resize(n);
    for (size_t i = 0; i < n; ++i) {
      emscripten::val b = a[i];
      p[i] = 0;
      sz[i] = 0;
      if (b.isNull() || b.isUndefined()) continue;
      if (!b.instanceof(f64) || !b["buffer"].strictlyEquals(heap)) return false;
      p[i] = reinterpret_cast<double*>(b["byteOffset"].as<uintptr_t>());
      sz[i] = b["length"].as<casadi_int>();
    }
    return true;
  }
} // namespace casadi
%}
%define %wasmjs_buffers(PTR, SIZES)
%typemap(ctype) (PTR, SIZES) "EM_VAL"
%typemap(directorin, noblock=1) (PTR, SIZES) {
  $input = casadi::wasmjs_buffers(const_cast<double**>($1), $2);
}
%typemap(in, tsstub_in="(Float64Array | null)[]", noblock=1) (PTR, SIZES) (std::vector<double*> p, std::vector<casadi_int> sz) {
  if (!casadi::wasmjs_from_buffers($input, p, sz)) SWIG_exception_fail(SWIG_TypeError, "Expected an array of Float64Array views over the wasm heap");
  $1 = casadi::get_ptr(p);
  $2 = &sz;
}
%enddef
%wasmjs_buffers(const double** arg, const std::vector<casadi_int>& sizes_arg)
%wasmjs_buffers(double** res, const std::vector<casadi_int>& sizes_res)

%insert("stubs") %{
// --- casadi-specific TypeScript type aliases ---
export type Dict         = Record<string, GenericType>;
export type DMDict       = Record<string, DM>;
export type MXDict       = Record<string, MX>;
export type SXDict       = Record<string, SX>;
export type SparsityDict = Record<string, Sparsity>;

// --- Input-position coercion unions (analog of Python pyi's _DM / _SX / _MX).
// The .d.ts names of the casadi.i types (T_NAME) are the bare class names (DM / SX / MX / ...);
// the wasm_js.cxx d.ts emitter rewrites bare identifiers to their `_`
// aliases at input positions only, so users can pass JS-natural values
// (numbers, arrays, Sparsity patterns) where DM/SX/MX is expected.  Output
// positions stay as the bare class (DM/SX/MX) so return-type narrowing
// works.
export type _DM = boolean | bigint | number | DM | Sparsity | number[] | number[][];
export type _SX = SX | _DM;
export type _MX = MX | _DM;
export type _IM = IM | bigint | number | number[] | number[][];
export type _SXElem = SXElem | number;
export type _Slice = Slice | number | bigint;
// TS 4.1+ permits inline array/object types in recursive aliases, but a
// bare reference like `_GenericType[]` triggers TS2456 (circular).  Use
// the inline-array form to break the cycle the compiler can see through.
export type _GenericType = boolean | bigint | number | string | Function
                         | readonly _GenericType[]
                         | { readonly [k: string]: _GenericType };
export type _MIndex = number | bigint | bigint[] | boolean[] | Sparsity | DM;

// Note: DMVector / MXVector / SXVector are NOT type aliases here -- they
// collide with the SWIG-emitted std::vector wrapper classes at the top
// of the d.ts (export class DMVector { ... }).  Functions accepting
// std::vector<DM> use `_DM[]` (input) / `DM[]` (output) via the emitter's
// coercion-union rewrite.  Users who want the wrapper class still get
// `new DMVector(arr)` via the class declaration.
export type DMVectorDict = Record<string, DM[]>;
export type MXVectorDict = Record<string, MX[]>;
export type SXVectorDict = Record<string, SX[]>;
export type IM           = any;  // casadi::Matrix<casadi_int>: no JS-side class today
export type native_DM    = Float64Array;
// Serialization + internal-impl classes -- not exposed to JS.
export type SerializingStream    = any;
export type DeserializingStream  = any;
export type SharedObjectInternal = any;
// Enums that aren't auto-wrapped.
export type ConstraintType = number;
export type VariableType   = number;
export type DomainType     = number;

// ---------------------------------------------------------------------
// Declarations of the JS-side shims below (%insert("js")), whose calling
// convention differs from the wrapped C++; their generated stubs are
// suppressed with %feature("wasmjs:nostub").
//
// Concat family, as in Python: vertcat(a, b, c) takes the parts as
// arguments, vcat([a, b, c]) takes a list (same for hcat, dcat).
export function vertcat(...v: Sparsity[]): Sparsity;
export function vertcat(...v: _DM[]): DM;
export function vertcat(...v: _SX[]): SX;
export function vertcat(...v: _MX[]): MX;
export function horzcat(...v: Sparsity[]): Sparsity;
export function horzcat(...v: _DM[]): DM;
export function horzcat(...v: _SX[]): SX;
export function horzcat(...v: _MX[]): MX;
export function diagcat(...v: Sparsity[]): Sparsity;
export function diagcat(...v: _DM[]): DM;
export function diagcat(...v: _SX[]): SX;
export function diagcat(...v: _MX[]): MX;
export function vcat(v: Sparsity[]): Sparsity;
export function vcat(v: _DM[]): DM;
export function vcat(v: _SX[]): SX;
export function vcat(v: _MX[]): MX;
export function hcat(v: Sparsity[]): Sparsity;
export function hcat(v: _DM[]): DM;
export function hcat(v: _SX[]): SX;
export function hcat(v: _MX[]): MX;
export function dcat(v: Sparsity[]): Sparsity;
export function dcat(v: _DM[]): DM;
export function dcat(v: _SX[]): SX;
export function dcat(v: _MX[]): MX;
export function veccat(...v: Sparsity[]): Sparsity;
export function veccat(...v: _DM[]): DM;
export function veccat(...v: _SX[]): SX;
export function veccat(...v: _MX[]): MX;
export function vvcat(v: Sparsity[]): Sparsity;
export function vvcat(v: _DM[]): DM;
export function vvcat(v: _SX[]): SX;
export function vvcat(v: _MX[]): MX;

// The file system casadi reads and writes (emscripten's FS, in memory).
export const FS: any;

// fabs, as Python's.
export const fabs: typeof abs;

// x.nz[k], x.nz["a:b"], x.nz.length: the nonzeros, as Python's x.nz.
export interface DM__class { readonly nz: any; }
export interface SX__class { readonly nz: any; }
export interface MX__class { readonly nz: any; }

// Instances of Callback subclasses are callable, as Function instances.
export interface Callback__class extends Function__class {}

// opti.callback(f), as in Python: f(iteration) at every iteration.
export interface Opti__class { callback(fh?: ((i: number) => void) | null): void; }

// x.T is a getter, as in Python.
export interface DM__class { readonly T: DM; }
export interface SX__class { readonly T: SX; }
export interface MX__class { readonly T: MX; }
export interface Sparsity__class { readonly T: Sparsity; }

// Function instances are callable, as in Python: f(a, b, ...) takes the
// inputs as arguments and returns null, the output, or the list of
// outputs, depending on n_out; f({name: value}) returns a dict.
export interface Function__class {
  (arg: Record<string, _DM>): Record<string, DM>;
  (arg: Record<string, _SX>): Record<string, SX>;
  (arg: Record<string, _MX>): Record<string, MX>;
  (...args: any[]): any;
}

// Runtime factory shape.
//
// At runtime, `require("./casadi")` returns an async factory function
// (the SWIG `module.exports = async function createcasadi() {...}`
// pattern, see build-wasm/swig/wasm-js/casadi.js).  The factory loads
// the underlying wasm module and returns an object whose properties
// are ALL the exports declared above (`DM`, `SX`, `vertcat`, ...).
//
// Static .ts consumers use the named-export form
// (`import { DM } from "./casadi"`) and never call the factory --
// that path is fine because the d.ts shape AND the JS runtime shape
// happen to agree on the *names* of the exports.
//
// Runtime .js consumers (and TS callers that want to invoke the
// factory) use:
//   const create = require("./casadi");
//   const ca = await create();
//   ca.DM.sym("x");
// To make `ca` typed against the same export shape, the factory's
// return-type is declared self-referentially via
// `typeof import("./casadi")`.  No double bookkeeping needed.
declare const createcasadi: () => Promise<typeof import("./casadi")>;
export default createcasadi;
%}

// d.ts: inputs widen to _<name>, outputs stay bare (GenericType unwraps)
// Declared by hand in the stubs block above
%feature("wasmjs:nostub") casadi::casadi_vertcat;
%feature("wasmjs:nostub") casadi::casadi_horzcat;
%feature("wasmjs:nostub") casadi::casadi_diagcat;
%feature("wasmjs:nostub") casadi::casadi_veccat;
%feature("wasmjs:nostub") T;

%ts_alias_in(DM)
%ts_alias_in(SX)
%ts_alias_in(MX)
%ts_alias_in(IM)
%ts_alias_in(SXElem)
%ts_alias_in(Slice)
%ts_alias_in(GenericType)
%ts_alias_in(MIndex)

%ts_alias_out(GenericType)

// JS-side ergonomics, emitted after the class definitions
%insert("js") %{
  /* Coerce bare numbers/arrays into matrix proxies (jsarg typemaps),
     so `plus(x, 2)` works. */
  /* A JS value that converts to a matrix: a number, or an array (of
     arrays) of numbers.  An array of matrices does not -- it belongs to
     the std::vector overloads. */
  const __numlike = (v) => typeof v === "number" || typeof v === "bigint" ||
    (Array.isArray(v) && v.every(__numlike));
  /* A JS value that converts to an integer matrix (IM): an integer, or an (typed) array of them */
  const __intlike = (v) => Number.isInteger(v) || typeof v === "bigint" ||
    (Array.isArray(v) && v.every(__intlike)) || (ArrayBuffer.isView(v) && !(v instanceof DataView));
  const __coerce = (v, Cls) =>
    (v === null || v === undefined ||
     (typeof v === "object" && v._swig_type !== undefined && !(v instanceof DM && Cls !== DM))) ? v : new Cls(v);
  /* A list of matrices as the widest type among them (DM -> SX -> MX), as Python promotes */
  const __promote = (arr) => {
    if (!Array.isArray(arr)) return arr;
    const Cls = arr.some((e) => e instanceof MX) ? MX : arr.some((e) => e instanceof SX) ? SX : null;
    return Cls ? arr.map((e) => e instanceof Cls ? e : new Cls(e)) : arr;
  };

  /* Element indexing (wired by %feature("wasmjs:index")), mirroring
     Python: x[k], x[k]=v, x["a:b"], x["0::3"], x["a:b,j"], x.nz[k]
     all route to casadi's 0-based get/set/get_nz/set_nz. */
  const __isIdxKey = (k) => typeof k === "string" && k.length > 0 &&
    (k.charCodeAt(0) === 45 || k.charCodeAt(0) === 58 ||  // '-' or ':'
     (k.charCodeAt(0) >= 48 && k.charCodeAt(0) <= 57));   // digit
  const __idxPart = (s) => {
    if (s.indexOf(":") < 0) return Number(s);
    if (s === ":") return new Slice();
    const p = s.split(":");
    /* Python-style open bounds: "0::3" / ":b" / "1:".  Empty start -> 0;
       empty stop -> the Slice unboundedness sentinel (int64 max, see
       slice.hpp) -- exactly what Python maps a `None` stop to. */
    const start = p[0] === "" ? 0 : Number(p[0]);
    const stop = p[1] === "" ? 9223372036854775807n : Number(p[1]);
    return p.length >= 3 ? new Slice(start, stop, Number(p[2]))
                         : new Slice(start, stop);
  };
  const __idxArgs = (k) => k.split(",").map(__idxPart);
  const __NZ_HANDLER = {
    get(t, k, r) {
      if (k === "length") return Number(t.nnz());
      return __isIdxKey(k) ? t.get_nz(__idxPart(k)) : Reflect.get(t, k, r);
    },
    set(t, k, v, r) { if (__isIdxKey(k)) { t.set_nz(__idxPart(k), v); return true; } return Reflect.set(t, k, v, r); },
  };
  const __INDEX_HANDLER = {
    get(t, k, r) {
      if (k === "__indexed") return true;
      if (k === "nz") return new Proxy(t, __NZ_HANDLER);
      if (__isIdxKey(k)) return t.get(...__idxArgs(k));
      return Reflect.get(t, k, r);
    },
    set(t, k, v, r) {
      if (__isIdxKey(k)) { t.set(...__idxArgs(k), v); return true; }
      return Reflect.set(t, k, v, r);
    },
  };
  const __mkIndex = (o) =>
    (o === null || typeof o !== "object" || o.__indexed) ? o : new Proxy(o, __INDEX_HANDLER);

  /* x.T as a getter, matching Python. */
  for (const Cls of [DM, MX, SX, Sparsity]) {
    const __orig_T = Cls.prototype.T;
    if (!__orig_T) continue;
    Object.defineProperty(Cls.prototype, "T", {
      get() { return __orig_T.call(this); },
      configurable: true,
    });
  }

  /* Concat family, mirroring Python: vertcat(a, b, c) is variadic,
     vcat([a, b, c]) takes a list (same for horzcat/hcat, diagcat/dcat, veccat/vvcat). */
  const __cat_variadic = (orig) => function (...args) {
    return orig.call(this, __promote(args));
  };
  const __cat_list = (orig) => function (arr) {
    return orig.call(this, __promote(arr));
  };
  for (const [variadic, list] of [
    ["horzcat", "hcat"],
    ["vertcat", "vcat"],
    ["diagcat", "dcat"],
    ["veccat", "vvcat"],
  ]) {
    const fn = __m[variadic];
    __m[variadic] = __cat_variadic(fn).bind(__m);
    __m[list]     = __cat_list(fn).bind(__m);
  }

  /* Mixed input lists ([DM(0), mx, ...]) must dispatch as the widest
     element type; the generated per-element probes are exact-class, so
     pre-coerce JS-side (matches Python's implicit DM->MX/SX promotion). */
  const __origFnCall = Function.prototype.call;
  Function.prototype.call = function (arg, ...rest) {
    return __origFnCall.call(this, __promote(arg), ...rest);
  };

  /* fabs, as Python's */
  __m.fabs = __m.abs;

  /* The file system casadi reads and writes (emscripten FS: in memory) */
  __m.FS = M.FS;

  // Preserve symbolic lists before permissive scalar-matrix overloads accept arrays.
  const __origExportGraph = __m.export_graph;
  __m.export_graph = function (expression, ...args) {
    if (Array.isArray(expression)) {
      const Cls = expression.every(e => e instanceof SX) ? SXVector
        : expression.every(e => e instanceof MX) ? MXVector : null;
      if (Cls) {
        const vector = __arr_to_vec(expression, Cls);
        try { return __origExportGraph.call(this, vector, ...args); }
        finally { vector.delete(); }
      }
    }
    return __origExportGraph.call(this, expression, ...args);
  };

  /* Function instances are directly callable, mirroring Python:
     f(a, b) positional with n_out-shaped return (0 -> null, 1 -> bare,
     >1 -> list); f({name: v}) dict-in/dict-out.  The dict check must
     exclude casadi types, which are objects too.  Generic machinery
     (prototype transfer, FinalizationRegistry handoff, re-wrap of
     methods returning bare instances) is __callable_class, backend-emitted. */
  const __invoke = (f) => function (...args) {
    if (args.length === 1) {
      const a = args[0];
      if (a && typeof a === "object" && !Array.isArray(a)
          && !(a instanceof DM) && !(a instanceof MX) && !(a instanceof SX)
          && !(a instanceof DMVector) && !(a instanceof MXVector) && !(a instanceof SXVector)
          && !(a instanceof Sparsity) && (typeof IM === "undefined" || !(a instanceof IM)))
        return f.call(a);
    }
    const r = f.call(args);
    const n = Number(f.n_out());
    return n === 0 ? null : n === 1 ? r[0] : r;
  };
  Function = __m.Function = __callable_class(Function, __fr_casadi_Function, __invoke);

  /* Instances of Callback subclasses are callable too: a callable Proxy of
     the director object, which keeps the fields and receives the upcalls */
  const __OrigCallback = Callback;
  Callback = __m.Callback = new Proxy(__OrigCallback, {
    apply: (target, self, args) => Reflect.construct(target, args),
    construct(target, args, newTarget) {
      const o = Reflect.construct(target, args, newTarget);
      if (newTarget === __OrigCallback) return o;
      // node's util.inspect looks at the target of a proxy
      const insp = Symbol.for("nodejs.util.inspect.custom");
      const fn = () => {};
      fn[insp] = (...a) => (o[insp] ? o[insp](...a) : String(o));
      return new Proxy(fn, {
        apply: (t, self, a) => __invoke(o)(...a),
        get: (t, k) => Reflect.get(o, k),
        set: (t, k, v) => Reflect.set(o, k, v),
        has: (t, k) => k in o,
        deleteProperty: (t, k) => Reflect.deleteProperty(o, k),
        defineProperty: (t, k, d) => Reflect.defineProperty(o, k, d),
        getOwnPropertyDescriptor: (t, k) => {
          const d = Reflect.getOwnPropertyDescriptor(o, k);
          if (d) d.configurable = true;
          return d;
        },
        ownKeys: () => Reflect.ownKeys(o),
        getPrototypeOf: () => Reflect.getPrototypeOf(o),
        setPrototypeOf: (t, p) => Reflect.setPrototypeOf(o, p),
      });
    },
  });

  /* opti.callback(f): f(iteration) at every solver iteration, as Python's
     opti.callback(fh); opti.callback() removes it.  The Opti keeps the
     OptiCallback alive (C++ holds only a pointer), as Python's self._cb. */
  Opti.prototype.callback = function (fh) {
    if (fh === undefined || fh === null) {
      this.callback_class();
      this.__cb = null;
      return;
    }
    class Helper extends OptiCallback { call(i) { fh(i); } }
    this.__cb = new Helper();
    this.callback_class(this.__cb);
  };

  /* Opti records the JS caller of variable/parameter/subject_to in the user
     dict ("stacktrace"), as Python, MATLAB, Java and C# do; error messages
     then point at the user's code */
  const __stacktrace = (all) => {
    const st = [];
    for (const l of String(new Error().stack).split("\n").slice(1)) {
      const m = l.match(/at (?:(.*?) \()?(.+?):(\d+):\d+\)?$/);
      if (!m || /casadi(_wasm)?\.js$/.test(m[2])) continue;
      st.push({file: m[2].split(/[\\/]/).pop(), line: Number(m[3]), name: m[1] || "<module>"});
      if (!all) break;
    }
    return {stacktrace: st};
  };
  for (const k of ["variable", "parameter"]) {
    const orig = Opti.prototype[k];
    Opti.prototype[k] = function (...args) {
      const r = orig.apply(this, args);
      this.update_user_dict(r, __stacktrace(false));
      return r;
    };
  }
  const __subject_to = Opti.prototype.subject_to;
  Opti.prototype.subject_to = function (...args) {
    try {
      return __subject_to.apply(this, args);
    } finally {
      if (args.length) {
        try { this.update_user_dict(args[0], __stacktrace(true)); } catch (e) { /* the call's own error stands */ }
      }
    }
  };
%}
%insert("js") "wasm-js/load_plugins.js"

// Accept a bare JS number/array where SX/MX/DM is expected
%typemap(jstypecheck) casadi::Matrix<casadi::SXElem>, const casadi::Matrix<casadi::SXElem>&, casadi::Matrix<casadi::SXElem>&
  "(M._swig_can_SX(__unwrap($input)) || __numlike($input) || $input instanceof DM)";
%typemap(jsarg) casadi::Matrix<casadi::SXElem>, const casadi::Matrix<casadi::SXElem>&, casadi::Matrix<casadi::SXElem>&
  "__unwrap(__coerce($input, SX))";
%typemap(jstypecheck) casadi::MX, const casadi::MX&, casadi::MX&
  "(M._swig_can_MX(__unwrap($input)) || __numlike($input) || $input instanceof DM)";
%typemap(jsarg) casadi::MX, const casadi::MX&, casadi::MX&
  "__unwrap(__coerce($input, MX))";
%typemap(jstypecheck) casadi::Matrix<double>, const casadi::Matrix<double>&, casadi::Matrix<double>&
  "(M._swig_can_DM(__unwrap($input)) || __numlike($input))";
%typemap(jsarg) casadi::Matrix<double>, const casadi::Matrix<double>&, casadi::Matrix<double>&
  "__unwrap(__coerce($input, DM))";
// An integer matrix (indices) is an integer, an array of them or a DM
%typemap(jstypecheck) casadi::Matrix<casadi_int>, const casadi::Matrix<casadi_int>&
  "(__intlike($input) || $input instanceof DM)";

// Element indexing via the __mkIndex Proxy
%feature("wasmjs:index") casadi::Matrix<casadi::SXElem>;
%feature("wasmjs:index") casadi::MX;
%feature("wasmjs:index") casadi::Matrix<double>;

// Opti values return as DM
%typemap(out, doc="DM", tsstub_out="DM", noblock=1, fragment="casadi_all") casadi::native_DM {
  if(!($result = swig::from< casadi::DM >($1))) SWIG_exception_fail(SWIG_TypeError,"Failed to convert output to type 'DM'.");
}
