/*
 *    This file is part of CasADi.
 *
 *    CasADi -- A symbolic framework for dynamic optimization.
 *    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
 *                            KU Leuven. All rights reserved.
 *    Copyright (C) 2011-2014 Greg Horn
 *
 *    CasADi is free software; you can redistribute it and/or
 *    modify it under the terms of the GNU Lesser General Public
 *    License as published by the Free Software Foundation; either
 *    version 3 of the License, or (at your option) any later version.
 *
 *    CasADi is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
 *    Lesser General Public License for more details.
 *
 *    You should have received a copy of the GNU Lesser General Public
 *    License along with CasADi; if not, write to the Free Software
 *    Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301  USA
 *
 */

#ifndef CASADI_CALLBACK_HPP
#define CASADI_CALLBACK_HPP

#include "function.hpp"

namespace casadi {
  /** Forward declaration of internal class */
  class CallbackInternal;

  /** \brief User-defined Function implemented by subclassing

   A Callback is a Function whose numerical evaluation (and optionally its derivatives) is
   written by the user in Python, MATLAB or C++ by overriding virtual methods. It can be
   called like any Function, embedded in MX graphs, mapped, and used inside NLPs and
   integrators.

   A subclass must call the base constructor and then construct(name, opts) from its own
   constructor; construct() queries the virtual methods below (get_n_in, get_n_out,
   get_sparsity_in/out, get_name_in/out) and calls init() and finalize(), so all data
   those methods need must be set before construct() runs. Only eval() is mandatory. Defaults:
   one scalar input "i0" and one scalar output "o0".

   Object lifetime: the Function side holds a raw pointer to the user object and does not
   own it. The user must keep the Callback object alive (in Python: keep a reference) for
   as long as any Function, expression or solver that uses it exists; otherwise evaluation
   fails with "Callback object has been deleted". The same holds for objects returned from
   get_jacobian/get_forward/get_reverse. Callback objects cannot be copied.

   Derivatives: by default a Callback is not differentiable, so jacobian(), forward/reverse
   sweeps and NLP solvers that need gradients fail with "Derivatives cannot be calculated".
   Either override has_jacobian/get_jacobian, has_forward/get_forward or
   has_reverse/get_reverse, or pass the option "enable_fd": True to construct() to use
   finite differences ("fd_method": "central" (default), "forward", "backward" or
   "smoothing"; "fd_options" such as {"h": 1e-6} tune the step). A user-provided Jacobian
   is itself differentiated with finite differences only when it is a Callback with
   "enable_fd"; a Function built from SX/MX gives exact second derivatives.

   \lang{python}
   \doctest
   >>> class MyCallback(Callback):
   ...   def __init__(self, name, d, opts={}):
   ...     Callback.__init__(self)
   ...     self.d = d
   ...     self.construct(name, opts)
   ...   def get_n_in(self): return 1
   ...   def get_n_out(self): return 1
   ...   def eval(self, arg):
   ...     return [sin(self.d*arg[0])]
   >>> f = MyCallback("f", 0.5)
   >>> f
   Callback(f:(i0)->(o0) CallbackInternal)
   >>> f(2)
   DM(0.8415)
   >>> x = MX.sym("x")
   >>> f(x)
   MX(f(x){0})
   >>> try:
   ...   jacobian(f(x), x)
   ... except Exception as e:
   ...   print("Derivatives cannot be calculated for f" in str(e))
   True
   >>> f = MyCallback("f", 0.5, {"enable_fd": True})
   >>> J = Function("J", [x], [jacobian(f(x), x)])
   >>> J(2)
   DM(0.2702)
   \enddoctest
   \endlang

   \lang{matlab}
   \doctest
   >> c = {'classdef MyCallback < casadi.Callback', 'properties', 'd', 'end', 'methods'};
   >> c = [c, {'function self = MyCallback(name, d, varargin)'}];
   >> c = [c, {'self@casadi.Callback(); self.d = d; construct(self, name, varargin{:});'}];
   >> c = [c, {'end'}];
   >> c = [c, {'function r = eval(self, arg)', 'r = {sin(self.d*arg{1})};'}];
   >> c = [c, {'end', 'end', 'end'}];
   >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'MyCallback.m'), 'w');
   >> fprintf(fid, '%s\n', c{:}); fclose(fid);
   >> f = MyCallback('f', 0.5); disp(f)
   f:(i0)->(o0) CallbackInternal
   >> f(2)
   0.8415
   >> x = MX.sym('x'); disp(f(x))
   f(x){0}
   >> try, jacobian(f(x), x); catch e, disp(contains(e.message, 'Derivatives cannot be')); end
   1
   >> f = MyCallback('f', 0.5, struct('enable_fd', true));
   >> J = Function('J', {x}, {jacobian(f(x), x)}); J(2)
   0.2702
   >> rmpath(d); rmdir(d, 's');
   \enddoctest
   \endlang

   \lang{julia}
   \doctest
   julia> struct MyCallback <: ca.Callback
              d::Float64
          end
   julia> ca.get_n_in(::MyCallback) = 1
   julia> ca.get_n_out(::MyCallback) = 1
   julia> ca.eval_(cb::MyCallback, arg) = [sin(cb.d * arg[1])]
   julia> f = ca.callback(MyCallback(0.5), "f");
   julia> ca.Function(f)
   Function(f:(i0)->(o0) CallbackInternal)
   julia> f(2)
   DM(0.8415)
   julia> x = ca.MX.sym("x");
   julia> f(x)
   MX(f(x){0})
   julia> try
              ca.jacobian(f(x), x)
          catch e
              println(occursin("Derivatives cannot be calculated for f", sprint(showerror, e)))
          end
   true
   julia> f = ca.callback(MyCallback(0.5), "f", Dict("enable_fd" => true));
   julia> J = ca.Function("J", [x], [ca.jacobian(f(x), x)]);
   julia> J(2)
   DM(0.2702)
   \enddoctest
   \endlang

   \lang{java}
   \doctest
   jshell> class MyCallback extends Callback {
      ...>   double d;
      ...>   MyCallback(String name, double d, Map<String, ?> opts) {
      ...>     this.d = d;
      ...>     construct(name, opts);
      ...>   }
      ...>   MyCallback(String name, double d) { this(name, d, Map.of()); }
      ...>   public long get_n_in() { return 1; }
      ...>   public long get_n_out() { return 1; }
      ...>   public List<DM> eval(List<DM> arg) {
      ...>     return List.of(ca.sin(arg.get(0).times(d)));
      ...>   }
      ...> }
   jshell> MyCallback f = new MyCallback("f", 0.5);
   jshell> f
   f:(i0)->(o0) CallbackInternal
   jshell> f.invoke(2.0)
   0.841471
   jshell> MX x = MX.sym("x");
   jshell> f.invoke(x)
   f(x){0}
   jshell> try {
      ...>   ca.jacobian((MX) f.invoke(x), x);
      ...> } catch (CasadiException e) {
      ...>   System.out.println(e.getMessage().contains("Derivatives cannot be calculated for f"));
      ...> }
   true
   jshell> f = new MyCallback("f", 0.5, Map.of("enable_fd", true));
   jshell> Function J = ca.Function("J", List.of(x), List.of(ca.jacobian((MX) f.invoke(x), x)));
   jshell> J.invoke(2.0)
   0.270151
   \enddoctest
   \endlang

   \lang{javascript}
   \doctest
   > class MyCallback extends ca.Callback {
   ...   constructor(name, d, opts = {}) {
   ...     super();
   ...     this.d = d;
   ...     this.construct(name, opts);
   ...   }
   ...   get_n_in() { return 1; }
   ...   get_n_out() { return 1; }
   ...   eval(arg) {
   ...     return [ca.sin(ca.times(this.d, arg[0]))];
   ...   }
   ... }
   > let f = new MyCallback("f", 0.5);
   > f
   f:(i0)->(o0) CallbackInternal
   > f.call([2])
   [ 0.841471 ]
   > const x = ca.MX.sym("x");
   > f.call([x])
   [ f(x){0} ]
   > ca.jacobian(f.call([x])[0], x)
   Uncaught Error: ...Derivatives cannot be calculated for f...
   > f = new MyCallback("f", 0.5, {enable_fd: true})
   f:(i0)->(o0) CallbackInternal
   > const J = ca.Function("J", [x], [ca.jacobian(f.call([x])[0], x)]);
   > J(2)
   0.270151
   \enddoctest
   \endlang

   \lang{csharp}
   \doctest
   > class MyCallback : Callback {
   .   double d;
   .   public MyCallback(string name, double d, Dict opts = null) {
   .     this.d = d;
   .     construct(name, opts ?? new Dict());
   .   }
   .   public override long get_n_in() => 1;
   .   public override long get_n_out() => 1;
   .   public override List<DM> eval_dm(IReadOnlyList<DM> arg) {
   .     return new List<DM> { ca.sin(d*arg[0]) };
   .   }
   . }
   > var f = new MyCallback("f", 0.5);
   > f
   f:(i0)->(o0) CallbackInternal
   > f.eval<DM>(2)
   0.841471
   > MX x = MX.sym("x");
   > f.eval<MX>(x)
   f(x){0}
   > ca.jacobian(f.eval<MX>(x), x)
   CasADi.SwigException: ...Derivatives cannot be calculated for f...
   > f = new MyCallback("f", 0.5, new Dict { ["enable_fd"] = true });
   > var J = ca.Function("J", new[] { x }, new[] { ca.jacobian(f.eval<MX>(x), x) });
   > J.eval<DM>(2)
   0.270151
   \enddoctest
   \endlang

   \lang{rust}
   \doctest
   struct MyCallback {
       d: f64,
   }
   impl ca::CallbackImpl for MyCallback {
       fn get_n_in(&self) -> i64 {
           1
       }
       fn get_n_out(&self) -> i64 {
           1
       }
       fn eval(&self, arg: Vec<ca::DM>) -> Vec<ca::DM> {
           vec![ca::sin(self.d * &arg[0])]
       }
   }
   let f = ca::Callback::from_impl(MyCallback { d: 0.5 });
   f.construct("f");
   println!("{f}");
   //> f:(i0)->(o0) CallbackInternal
   let r: ca::DM = f.eval([2]);
   println!("{r}");
   //> 0.8415
   let x = ca::MX::sym("x");
   let fx: ca::MX = f.eval([&x]);
   println!("{fx}");
   //> f(x){0}
   let e = ca::catch(|| ca::jacobian(&fx, &x)).unwrap_err();
   println!("{}", e.message.contains("Derivatives cannot be calculated for f"));
   //> true
   let f = ca::Callback::from_impl(MyCallback { d: 0.5 });
   f.construct_with("f", dict!{"enable_fd" => true});
   let fx: ca::MX = f.eval([&x]);
   let jf = ca::Function::new("J", vec![&x], vec![ca::jacobian(&fx, &x)]);
   let r: ca::DM = jf.eval([2]);
   println!("{r}");
   //> 0.2702
   \enddoctest
   \endlang

   The callback object must outlive every use of the Function:

   \lang{python}
   \doctest
   >>> class Sq(Callback):
   ...   def __init__(self, name, opts={}):
   ...     Callback.__init__(self)
   ...     self.construct(name, opts)
   ...   def eval(self, arg):
   ...     return [arg[0]**2]
   >>> x = MX.sym("x")
   >>> f = Sq("f")
   >>> F = Function("F", [x], [f(x)])
   >>> F(3)
   DM(9)
   >>> del f
   >>> try:
   ...   F(3)
   ... except Exception as e:
   ...   print(str(e).splitlines()[-1])
   Callback object has been deleted
   \enddoctest
   \endlang

   \lang{matlab}
   \doctest
   >> c = {'classdef SqCb < casadi.Callback', 'methods'};
   >> c = [c, {'function self = SqCb(name)', 'self@casadi.Callback(); construct(self, name);'}];
   >> c = [c, {'end'}];
   >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
   >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqCb.m'), 'w');
   >> fprintf(fid, '%s\n', c{:}); fclose(fid);
   >> x = MX.sym('x'); f = SqCb('f'); F = Function('F', {x}, {f(x)}); disp(F(3))
   9
   >> delete(f)
   >> try, F(3); catch e, disp(contains(e.message, 'Callback object has been deleted')); end
   ...
   1
   >> rmpath(d); rmdir(d, 's');
   \enddoctest
   \endlang

   \lang{julia}
   \doctest
   julia> struct Sq <: ca.Callback end
   julia> ca.eval_(::Sq, arg) = [arg[1]^2]
   julia> x = ca.MX.sym("x");
   julia> f = ca.callback(Sq(), "f");
   julia> F = ca.Function("F", [x], [f(x)]);
   julia> F(3)
   DM(9)
   julia> f = nothing; GC.gc()
   julia> try
              F(3)
          catch e
              println(last(split(sprint(showerror, e), "\n")))
          end
   Callback object has been deleted
   \enddoctest
   \endlang

   \lang{java}
   \doctest
   jshell> class Sq extends Callback {
      ...>   Sq(String name, Map<String, ?> opts) { construct(name, opts); }
      ...>   Sq(String name) { this(name, Map.of()); }
      ...>   public List<DM> eval(List<DM> arg) {
      ...>     return List.of(ca.power(arg.get(0), 2));
      ...>   }
      ...> }
   jshell> MX x = MX.sym("x");
   jshell> Sq f = new Sq("f");
   jshell> Function F = ca.Function("F", List.of(x), List.of((MX) f.invoke(x)));
   jshell> F.invoke(3.0)
   9
   jshell> f.delete();
   jshell> try {
      ...>   F.invoke(3.0);
      ...> } catch (CasadiException e) {
      ...>   String[] lines = e.getMessage().split("\n");
      ...>   System.out.println(lines[lines.length - 1]);
      ...> }
   Callback object has been deleted
   \enddoctest
   \endlang

   \lang{javascript}
   \doctest
   > class Sq extends ca.Callback {
   ...   constructor(name, opts = {}) {
   ...     super();
   ...     this.construct(name, opts);
   ...   }
   ...   eval(arg) {
   ...     return [ca.power(arg[0], 2)];
   ...   }
   ... }
   > const x = ca.MX.sym("x");
   > const f = new Sq("f");
   > const F = ca.Function("F", [x], f.call([x]));
   > F(3)
   9
   > f.delete();
   > F(3)
   Uncaught Error: ...Callback object has been deleted...
   \enddoctest
   \endlang

   \lang{csharp}
   \doctest
   > class Sq : Callback {
   .   public Sq(string name, Dict opts = null) { construct(name, opts ?? new Dict()); }
   .   public override List<DM> eval_dm(IReadOnlyList<DM> arg) {
   .     return new List<DM> { ca.power(arg[0], 2) };
   .   }
   . }
   > MX x = MX.sym("x");
   > var f = new Sq("f");
   > var F = ca.Function("F", new[] { x }, new[] { f.eval<MX>(x) });
   > F.eval<DM>(3)
   9
   > f.Dispose();
   > F.eval<DM>(3)
   CasADi.SwigException: ...Callback object has been deleted...
   \enddoctest
   \endlang

   \lang{rust}
   \doctest
   struct Sq;
   impl ca::CallbackImpl for Sq {
       fn eval(&self, arg: Vec<ca::DM>) -> Vec<ca::DM> {
           vec![ca::power(&arg[0], 2.0)]
       }
   }
   let x = ca::MX::sym("x");
   let f = ca::Callback::from_impl(Sq);
   f.construct("f");
   let fx: ca::MX = f.eval([&x]);
   let ff = ca::Function::new("F", vec![&x], vec![&fx]);
   let r: ca::DM = ff.eval([3]);
   println!("{r}");
   //> 9
   drop(f);
   let e = ca::catch(|| ff.eval::<ca::DM>([3])).unwrap_err();
   println!("{}", e.message.lines().last().unwrap());
   //> Callback object has been deleted
   \enddoctest
   \endlang

   Use in an NLP with finite differences:

   \lang{python}
   \doctest
   >>> class Sq(Callback):
   ...   def __init__(self, name, opts={}):
   ...     Callback.__init__(self)
   ...     self.construct(name, opts)
   ...   def eval(self, arg):
   ...     return [arg[0]**2]
   >>> f = Sq("f", {"enable_fd": True})
   >>> opti = Opti()
   >>> v = opti.variable()
   >>> opti.minimize(f(v-1))
   >>> opti.solver("ipopt", {"print_time": False}, {"print_level": 0, "sb": "yes"})
   >>> opti.solve().value(v)
   1.0
   \enddoctest
   \endlang

   \lang{matlab}
   \doctest
   >> c = {'classdef SqFd < casadi.Callback', 'methods'};
   >> c = [c, {'function self = SqFd(name, opts)'}];
   >> c = [c, {'self@casadi.Callback(); construct(self, name, opts);', 'end'}];
   >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
   >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqFd.m'), 'w');
   >> fprintf(fid, '%s\n', c{:}); fclose(fid);
   >> f = SqFd('f', struct('enable_fd', true));
   >> opti = Opti(); v = opti.variable(); opti.minimize(f(v-1));
   >> opti.solver('ipopt', struct('print_time', false), struct('print_level', 0, 'sb', 'yes'));
   >> sol = opti.solve(); disp(sol.value(v))
   1.0000
   >> rmpath(d); rmdir(d, 's');
   \enddoctest
   \endlang

   \lang{julia}
   \doctest
   julia> struct Sq <: ca.Callback end
   julia> ca.eval_(::Sq, arg) = [arg[1]^2]
   julia> f = ca.callback(Sq(), "f", Dict("enable_fd" => true));
   julia> opti = ca.Opti();
   julia> v = ca.variable(opti);
   julia> ca.minimize(opti, f(v - 1))
   julia> ca.solver(opti, "ipopt", Dict("print_time" => false),
                     Dict("print_level" => 0, "sb" => "yes"))
   julia> ca.value(ca.solve(opti), v)
   1.0
   \enddoctest
   \endlang

   \lang{java}
   \doctest
   jshell> class Sq extends Callback {
      ...>   Sq(String name, Map<String, ?> opts) { construct(name, opts); }
      ...>   Sq(String name) { this(name, Map.of()); }
      ...>   public List<DM> eval(List<DM> arg) {
      ...>     return List.of(ca.power(arg.get(0), 2));
      ...>   }
      ...> }
   jshell> Sq f = new Sq("f", Map.of("enable_fd", true));
   jshell> Opti opti = ca.Opti();
   jshell> MX v = opti.variable();
   jshell> opti.minimize((MX) f.invoke(v.minus(1)));
   jshell> opti.solver("ipopt", Map.of("print_time", false), Map.of("print_level", 0, "sb", "yes"));
   jshell> opti.solve().value(v)
   1
   \enddoctest
   \endlang

   \lang{javascript}
   \doctest
   > class Sq extends ca.Callback {
   ...   constructor(name, opts = {}) {
   ...     super();
   ...     this.construct(name, opts);
   ...   }
   ...   eval(arg) {
   ...     return [ca.power(arg[0], 2)];
   ...   }
   ... }
   > const f = new Sq("f", {enable_fd: true});
   > const opti = ca.Opti();
   > const v = opti.variable();
   > opti.minimize(f.call([ca.minus(v, 1)])[0]);
   > opti.solver("ipopt", {print_time: false}, {print_level: 0, sb: "yes"});
   > opti.solve().value(v)
   1
   \enddoctest
   \endlang

   \lang{csharp}
   \doctest
   > class Sq : Callback {
   .   public Sq(string name, Dict opts = null) { construct(name, opts ?? new Dict()); }
   .   public override List<DM> eval_dm(IReadOnlyList<DM> arg) {
   .     return new List<DM> { ca.power(arg[0], 2) };
   .   }
   . }
   > var f = new Sq("f", new Dict { ["enable_fd"] = true });
   > var opti = ca.Opti();
   > MX v = opti.variable();
   > opti.minimize(f.eval<MX>(v - 1));
   > opti.solver("ipopt", new Dict { ["print_time"] = false }, new Dict { ["print_level"] = 0, ["sb"] = "yes" });
   > opti.solve().value(v)
   1
   \enddoctest
   \endlang

   \lang{rust}
   \doctest
   struct Sq;
   impl ca::CallbackImpl for Sq {
       fn eval(&self, arg: Vec<ca::DM>) -> Vec<ca::DM> {
           vec![ca::power(&arg[0], 2.0)]
       }
   }
   let f = ca::Callback::from_impl(Sq);
   f.construct_with("f", dict!{"enable_fd" => true});
   let opti = ca::Opti::default();
   let v = opti.variable();
   let fv: ca::MX = f.eval([&v - 1.0]);
   opti.minimize(&fv);
   opti.solver_with("ipopt", dict!{"print_time" => false}, dict!{"print_level" => 0, "sb" => "yes"});
   println!("{:?}", opti.solve().value(&v));
   //> 1.0
   \enddoctest
   \endlang

   \sa Function, external

   \author Joris Gillis, Joel Andersson
   \date 2015

      \identifier{o0} */
  class CASADI_EXPORT Callback : public Function {
  public:
    /** \brief Get type name

        \identifier{o1} */
    static std::string type_name() {return "Callback";}

    /** \brief Default constructor

        Creates a null Function; construct() must be called before use.

        \identifier{o2} */
    Callback();

    /** \brief Copy constructor (throws an error)

        Callback objects cannot be copied; share the Function instead.

        \snippetdoc callback.dox L_o3

        \identifier{o3} */
    Callback(const Callback& obj);

    /** \brief  Destructor

        Detaches the user object; a Function that still references it fails afterwards.

        \identifier{o4} */
    virtual ~Callback();

    /** \brief Construct the internal Function object

        The class constructor only creates a null pointer; this call creates the Function.
        It must be called once from the subclass constructor, after all data needed by
        get_n_in/get_n_out/get_sparsity_in/get_sparsity_out/get_name_in/get_name_out is set,
        because those methods are evaluated here. init() and finalize() are called at the
        end. Calling it twice raises an error.

        \param name Name of the Function
        \param opts Function options, e.g. "enable_fd", "fd_method", "fd_options",
               "enable_forward", "enable_reverse", "enable_jacobian"

        \lang{python}
        \doctest
        >>> class Sq(Callback):
        ...   def __init__(self, name, opts={}):
        ...     Callback.__init__(self)
        ...     self.construct(name, opts)
        ...   def eval(self, arg):
        ...     return [arg[0]**2]
        >>> f = Sq("f", {"enable_fd": True, "fd_method": "forward"})
        >>> f.name(), f.n_in(), f.n_out()
        ('f', 1, 1)
        >>> try:
        ...   f.construct("g")
        ... except Exception as e:
        ...   print("Internal class already created" in str(e))
        True
        \enddoctest
        \endlang

        \lang{matlab}
        \doctest
        >> c = {'classdef SqOpts < casadi.Callback', 'methods'};
        >> c = [c, {'function self = SqOpts(name, opts)'}];
        >> c = [c, {'self@casadi.Callback(); construct(self, name, opts);', 'end'}];
        >> c = [c, {'function r = eval(self, arg)', 'r = {arg{1}^2};', 'end', 'end', 'end'}];
        >> d = tempname; mkdir(d); addpath(d); fid = fopen(fullfile(d, 'SqOpts.m'), 'w');
        >> fprintf(fid, '%s\n', c{:}); fclose(fid);
        >> f = SqOpts('f', struct('enable_fd', true, 'fd_method', 'forward'));
        >> fprintf('%s %d %d\n', f.name(), f.n_in(), f.n_out())
        f 1 1
        >> try, f.construct('g'); catch e, disp(contains(e.message, 'already created')); end
        1
        >> rmpath(d); rmdir(d, 's');
        \enddoctest
        \endlang

        \lang{julia}
        \doctest
        julia> struct Sq <: ca.Callback end
        julia> ca.eval_(::Sq, arg) = [arg[1]^2]
        julia> f = ca.callback(Sq(), "f", Dict("enable_fd" => true, "fd_method" => "forward"));
        julia> ca.name(f), ca.n_in(f), ca.n_out(f)
        ("f", 1, 1)
        julia> try
                   ca.construct(f, "g")
               catch e
                   println(occursin("Internal class already created", sprint(showerror, e)))
               end
        true
        \enddoctest
        \endlang

        \lang{java}
        \doctest
        jshell> class Sq extends Callback {
           ...>   Sq(String name, Map<String, ?> opts) { construct(name, opts); }
           ...>   Sq(String name) { this(name, Map.of()); }
           ...>   public List<DM> eval(List<DM> arg) {
           ...>     return List.of(ca.power(arg.get(0), 2));
           ...>   }
           ...> }
        jshell> Sq f = new Sq("f", Map.of("enable_fd", true, "fd_method", "forward"));
        jshell> List.of(f.name(), f.n_in(), f.n_out())
        [f, 1, 1]
        jshell> try {
           ...>   f.construct("g");
           ...> } catch (CasadiException e) {
           ...>   System.out.println(e.getMessage().contains("Internal class already created"));
           ...> }
        true
        \enddoctest
        \endlang

        \lang{javascript}
        \doctest
        > class Sq extends ca.Callback {
        ...   constructor(name, opts = {}) {
        ...     super();
        ...     this.construct(name, opts);
        ...   }
        ...   eval(arg) {
        ...     return [ca.power(arg[0], 2)];
        ...   }
        ... }
        > const f = new Sq("f", {enable_fd: true, fd_method: "forward"});
        > [f.name(), f.n_in(), f.n_out()]
        [ 'f', 1, 1 ]
        > f.construct("g")
        Uncaught Error: ...Internal class already created...
        \enddoctest
        \endlang

        \lang{csharp}
        \doctest
        > class Sq : Callback {
        .   public Sq(string name, Dict opts = null) { construct(name, opts ?? new Dict()); }
        .   public override List<DM> eval_dm(IReadOnlyList<DM> arg) {
        .     return new List<DM> { ca.power(arg[0], 2) };
        .   }
        . }
        > var f = new Sq("f", new Dict { ["enable_fd"] = true, ["fd_method"] = "forward" });
        > (f.name(), f.n_in(), f.n_out())
        ("f", 1, 1)
        > f.construct("g")
        CasADi.SwigException: ...Internal class already created...
        \enddoctest
        \endlang

        \lang{rust}
        \doctest
        struct Sq;
        impl ca::CallbackImpl for Sq {
            fn eval(&self, arg: Vec<ca::DM>) -> Vec<ca::DM> {
                vec![ca::power(&arg[0], 2.0)]
            }
        }
        let f = ca::Callback::from_impl(Sq);
        f.construct_with("f", dict!{"enable_fd" => true, "fd_method" => "forward"});
        println!("{:?}", (f.name(), f.n_in(), f.n_out()));
        //> ("f", 1, 1)
        let e = ca::catch(|| f.construct("g")).unwrap_err();
        println!("{}", e.message.contains("Internal class already created"));
        //> true
        \enddoctest
        \endlang

        \identifier{o5} */
    void construct(const std::string& name, const Dict& opts=Dict());

    /** \brief Initialize the object

        Called from construct() after the inputs and outputs are known and the options are
        processed, before finalize(). Override to allocate data; the default does nothing.

        \snippetdoc callback.dox L_o6

        \identifier{o6} */
    virtual void init() {}

    /** \brief Finalize the object

        Called from construct() after init(), as the last step before the Function can be
        evaluated. The default does nothing.

        \identifier{o7} */
    virtual void finalize() {}

    /** \brief Evaluate numerically

        The method a subclass must implement. Receives one DM per input (with the sparsity
        of get_sparsity_in) and must return a list with one entry per output; each entry is
        converted to a DM and must match the shape of get_sparsity_out, otherwise the call
        raises an error. Exceptions raised inside propagate to the caller. The default
        implementation raises an error.

        This signature is not thread-safe. For guaranteed thread-safety, use eval_buffer.

        \param arg Input values
        \return Output values

        \snippetdoc callback.dox L_o8

        \identifier{o8} */
    virtual std::vector<DM> eval(const std::vector<DM>& arg) const;

    /** \brief A copy-free low level interface

        Alternative to eval() that works on the raw nonzero buffers, avoiding DM allocation.
        Override has_eval_buffer() to return true to activate it. In Python the method
        receives two tuples of memoryview objects (inputs and outputs), each holding only
        the structural nonzeros of the corresponding input or output in column-major order;
        write the result into the output buffers and return 0.

        \snippetdoc callback.dox L_o9

        \identifier{o9} */
    virtual int eval_buffer(const double **arg, const std::vector<casadi_int>& sizes_arg,
                              double **res, const std::vector<casadi_int>& sizes_res) const;
    /** \brief Does the Callback class support a copy-free low level interface ?

        Return true to have eval_buffer() called instead of eval(). Default: false.

        \identifier{265} */
    virtual bool has_eval_buffer() const;

    /** \brief Get the number of inputs

        Called during construct(). Default: 1.

        \identifier{oa} */
    virtual casadi_int get_n_in();

    /** \brief Get the number of outputs

        Called during construct(). Default: 1.

        \snippetdoc callback.dox L_ob

        \identifier{ob} */
    virtual casadi_int get_n_out();

    /** \brief Get the sparsity of an input

        Called during construct() for i in 0..n_in-1. Default: scalar (1-by-1 dense).
        Inputs are padded or projected to this pattern when the Function is called.

        \snippetdoc callback.dox L_oc

        \identifier{oc} */
    virtual Sparsity get_sparsity_in(casadi_int i);

    /** \brief Get the sparsity of an output

        Called during construct() for i in 0..n_out-1. Default: scalar (1-by-1 dense).
        The value returned by eval() for output i must have this shape.

        \identifier{od} */
    virtual Sparsity get_sparsity_out(casadi_int i);

    /** \brief Get the name of an input

        Called during construct(). Default: "i0", "i1", ... Names allow calling the Function
        with keyword arguments.

        \snippetdoc callback.dox L_oe

        \identifier{oe} */
    virtual std::string get_name_in(casadi_int i);

    /** \brief Get the name of an output

        Called during construct(). Default: "o0", "o1", ...

        \identifier{of} */
    virtual std::string get_name_out(casadi_int i);

    /** \brief Do the derivative functions need nondifferentiated outputs?

        Derivative functions obtained from get_jacobian/get_forward/get_reverse receive the
        nominal outputs as extra inputs. When this returns false (default) those inputs are
        passed as empty (all-zero sparsity) placeholders; return true to receive the actual
        output values, e.g. to reuse them in the derivative computation.

        \snippetdoc callback.dox L_og

        \identifier{og} */
    virtual bool uses_output() const;

    /** \brief Customize calls to the function factory

        Called when a derived function is requested by name through Function::factory;
        the default delegates to the standard factory.

        \identifier{2de} */
    virtual Function get_factory(const std::string& name,
        const std::vector<std::string>& s_in,
        const std::vector<std::string>& s_out,
        const Function::AuxOut& aux,
        const Dict& opts) const;

    ///@{
    /** \brief Return Jacobian of all input elements with respect to all output elements

        Override has_jacobian() to return true and get_jacobian() to return a Function with
        inputs [all nominal inputs, all nominal outputs] and one output per (output, input)
        pair, each the dense or sparse Jacobian block of that output with respect to that
        input (row-major over the pairs). Use the \p inames, \p onames and \p opts passed
        in: they carry the expected names and the "derivative_of" option. The returned
        Function may be an SX/MX Function (then higher derivatives are exact) or another
        Callback (keep a reference to it).

        \snippetdoc callback.dox L_oh

        \identifier{oh} */
    virtual bool has_jacobian() const;
    virtual Function get_jacobian(const std::string& name,
                                  const std::vector<std::string>& inames,
                                  const std::vector<std::string>& onames,
                                  const Dict& opts) const;
    ///@}

    ///@{
    /** \brief Return function that calculates forward derivatives

        Override has_forward(nfwd) to return true for the numbers of directions you support
        (nfwd==1 is enough; CasADi then loops) and get_forward() to return a Function with
        inputs [nominal inputs, nominal outputs, one forward seed per input] and one forward
        sensitivity per output. For nfwd>1 the seeds and sensitivities are horizontally
        stacked (n-by-nfwd*m). forward(nfwd) on the Function caches the result.

        \snippetdoc callback.dox L_oi

        \identifier{oi} */
    virtual bool has_forward(casadi_int nfwd) const;
    virtual Function get_forward(casadi_int nfwd, const std::string& name,
                                 const std::vector<std::string>& inames,
                                 const std::vector<std::string>& onames,
                                 const Dict& opts) const;
    ///@}

    ///@{
    /** \brief Return function that calculates adjoint derivatives

        Override has_reverse(nadj) to return true for the numbers of directions you support
        and get_reverse() to return a Function with inputs [nominal inputs, nominal outputs,
        one adjoint seed per output] and one adjoint sensitivity per input. For nadj>1 the
        seeds and sensitivities are horizontally stacked. Reverse mode is what gradient-based
        NLP solvers use for the objective gradient. reverse(nadj) caches the result.

        \snippetdoc callback.dox L_oj

        \identifier{oj} */
    virtual bool has_reverse(casadi_int nadj) const;
    virtual Function get_reverse(casadi_int nadj, const std::string& name,
                                 const std::vector<std::string>& inames,
                                 const std::vector<std::string>& onames,
                                 const Dict& opts) const;
    ///@}

    ///@{
    /** \brief Return sparsity of Jacobian of all input elements

        with respect to all output elements. Override has_jac_sparsity(oind, iind) to
        return true and get_jac_sparsity() to return the pattern of the Jacobian block of
        output \p oind with respect to input \p iind. Without it the block is assumed dense.
        Finite differencing exploits the pattern (fewer evaluations) and the result of
        jacobian() carries it.

        \snippetdoc callback.dox L_ok

        \identifier{ok} */
    virtual bool has_jac_sparsity(casadi_int oind, casadi_int iind) const { return false; }
    virtual Sparsity get_jac_sparsity(casadi_int oind, casadi_int iind, bool symmetric) const {
      return Sparsity(); }
    ///@}

    ///@{
    /** \brief Return which input elements may make which output elements jump

        Override has_jump_sparsity(oind, iind) to return true and get_jump_sparsity() to
        return the pattern, laid out as in get_jac_sparsity, of the entries of input \p iind
        in which output \p oind may be discontinuous. An all-zero pattern declares the block
        jump-free. Without it every entry of the output is assumed to jump in every entry of the input.

        \sa which_jump, is_linear

        \identifier{2r7} */
    virtual bool has_jump_sparsity(casadi_int oind, casadi_int iind) const { return false; }
    virtual Sparsity get_jump_sparsity(casadi_int oind, casadi_int iind) const {
      return Sparsity(); }
    ///@}
  };

} // namespace casadi

#endif // CASADI_CALLBACK_HPP
