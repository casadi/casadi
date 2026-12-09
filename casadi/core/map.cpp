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


#include "map.hpp"
#include "serializing_stream.hpp"

#ifdef CASADI_WITH_THREAD
#ifdef CASADI_WITH_THREAD_MINGW
#include <mingw.thread.h>
#else // CASADI_WITH_THREAD_MINGW
#include <thread>
#endif // CASADI_WITH_THREAD_MINGW
#endif // CASADI_WITH_THREAD

#if defined(CASADI_WITH_THREAD) || defined(WITH_OPENMP)
#include <cfenv>
#endif

namespace casadi {

  Function Map::create(const std::string& parallelization, const Function& f, casadi_int n) {
    // Create instance of the right class
    std::string suffix = str(n) + "_" + f.name();
    if (parallelization == "serial") {
      return Function::create(new Map("map" + suffix, f, n), Dict());
    } else if (parallelization== "openmp") {
      return Function::create(new OmpMap("ompmap" + suffix, f, n), Dict());
    } else if (parallelization== "thread") {
      return Function::create(new ThreadMap("threadmap" + suffix, f, n), Dict());
    } else {
      casadi_error("Unknown parallelization: " + parallelization);
    }
  }

  Map::Map(const std::string& name, const Function& f, casadi_int n)
    : FunctionInternal(name), f_(f), n_(n) {
  }

  bool Map::is_a(const std::string& type, bool recursive) const {
    return type=="Map"
      || (recursive && FunctionInternal::is_a(type, recursive));
  }

  bool OmpMap::is_a(const std::string& type, bool recursive) const {
    return type=="OmpMap"
      || (recursive && Map::is_a(type, recursive));
  }

  bool ThreadMap::is_a(const std::string& type, bool recursive) const {
    return type=="ThreadMap"
      || (recursive && Map::is_a(type, recursive));
  }

 std::vector<std::string> Map::get_function() const {
    return {"f"};
  }

  const Function& Map::get_function(const std::string &name) const {
    casadi_assert(has_function(name),
      "No function \"" + name + "\" in " + name_ + ". " +
      "Available functions: " + join(get_function()) + ".");
    return f_;
  }

  void Map::find(std::map<FunctionInternal*, std::pair<Function, size_t>> & all_fun,
      casadi_int max_depth) const {
    // Call to base class
    FunctionInternal::find(all_fun, max_depth);
    add_embedded(all_fun, f_, max_depth);
  }

  bool Map::has_function(const std::string& fname) const {
    return fname=="f";
  }

  void Map::serialize_body(SerializingStream &s) const {
    FunctionInternal::serialize_body(s);
    s.pack("Map::f", f_);
    s.pack("Map::n", n_);
  }

  void Map::serialize_type(SerializingStream &s) const {
    FunctionInternal::serialize_type(s);
    s.pack("Map::class_name", class_name());
  }

  Map::Map(DeserializingStream& s) : FunctionInternal(s) {
    s.unpack("Map::f", f_);
    s.unpack("Map::n", n_);
  }

  ProtoFunction* Map::deserialize(DeserializingStream& s) {
    std::string class_name;
    s.unpack("Map::class_name", class_name);
    if (class_name=="Map") {
      return new Map(s);
    } else if (class_name=="OmpMap") {
      return new OmpMap(s);
    } else if (class_name=="ThreadMap") {
      return new ThreadMap(s);
    } else {
      casadi_error("class name '" + class_name + "' unknown.");
    }
  }

  Map::~Map() {
    clear_mem();
  }

  void Map::init(const Dict& opts) {
    is_diff_in_ = f_.is_diff_in();
    is_diff_out_ = f_.is_diff_out();
    // Call the initialization method of the base class
    FunctionInternal::init(opts);

    // Allocate sufficient memory for serial evaluation
    alloc_arg(f_.sz_arg());
    alloc_res(f_.sz_res());
    alloc_w(f_.sz_w());
    alloc_iw(f_.sz_iw());
  }

  template<typename T>
  int Map::eval_gen(const T** arg, T** res, casadi_int* iw, T* w, int mem) const {
    const T** arg1 = arg+n_in_;
    std::copy_n(arg, n_in_, arg1);
    T** res1 = res+n_out_;
    std::copy_n(res, n_out_, res1);
    for (casadi_int i=0; i<n_; ++i) {
      if (f_(arg1, res1, iw, w, mem)) return 1;
      for (casadi_int j=0; j<n_in_; ++j) {
        if (arg1[j]) arg1[j] += f_.nnz_in(j);
      }
      for (casadi_int j=0; j<n_out_; ++j) {
        if (res1[j]) res1[j] += f_.nnz_out(j);
      }
    }
    return 0;
  }

  int Map::eval_sx(const SXElem** arg, SXElem** res, casadi_int* iw, SXElem* w, void* mem,
      bool always_inline, bool never_inline) const {
    return eval_gen(arg, res, iw, w);
  }

  int Map::sp_forward(const bvec_t** arg, bvec_t** res,
      casadi_int* iw, bvec_t* w, void* mem) const {
    return eval_gen(arg, res, iw, w);
  }

  int Map::sp_reverse(bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w, void* mem) const {
    bvec_t** arg1 = arg+n_in_;
    std::copy_n(arg, n_in_, arg1);
    bvec_t** res1 = res+n_out_;
    std::copy_n(res, n_out_, res1);
    for (casadi_int i=0; i<n_; ++i) {
      if (f_.rev(arg1, res1, iw, w)) return 1;
      for (casadi_int j=0; j<n_in_; ++j) {
        if (arg1[j]) arg1[j] += f_.nnz_in(j);
      }
      for (casadi_int j=0; j<n_out_; ++j) {
        if (res1[j]) res1[j] += f_.nnz_out(j);
      }
    }
    return 0;
  }

  int Map::eval_activity(const bvec_t** arg, bvec_t** res,
      casadi_int* iw, bvec_t* w, void* mem) const {
    const bvec_t** arg1 = arg+n_in_;
    std::copy_n(arg, n_in_, arg1);
    bvec_t** res1 = res+n_out_;
    std::copy_n(res, n_out_, res1);
    for (casadi_int i=0; i<n_; ++i) {
      if (f_.eval_activity(arg1, res1, iw, w)) return 1;
      for (casadi_int j=0; j<n_in_; ++j) {
        if (arg1[j]) arg1[j] += f_.nnz_in(j);
      }
      for (casadi_int j=0; j<n_out_; ++j) {
        if (res1[j]) res1[j] += f_.nnz_out(j);
      }
    }
    return 0;
  }

  Function Map::sparsify_in(const std::vector<Sparsity>& sp_in) const {
    // Patterns per instance
    std::vector<std::vector<Sparsity> > sp(n_, std::vector<Sparsity>(n_in_));
    for (casadi_int i=0; i<n_in_; ++i) {
      std::vector<Sparsity> s = horzsplit(sp_in[i], f_.size2_in(i));
      for (casadi_int k=0; k<n_; ++k) sp[k][i] = s[k];
    }

    // Group the instances that drop the same nonzeros
    std::vector<std::vector<casadi_int> > group;
    for (casadi_int k=0; k<n_; ++k) {
      bool found = false;
      for (auto&& g : group) {
        if (sp[g.front()]==sp[k]) {
          g.push_back(k);
          found = true;
          break;
        }
      }
      if (!found) group.push_back({k});
    }

    // All instances alike
    if (group.size()==1) {
      Function g = f_->sparsify_in(sp[0]);
      if (g.is_null()) return g;
      return g.map(n_, parallelization());
    }

    // A map for every group
    std::vector<MX> arg(n_in_);
    std::vector<std::vector<MX> > arg_split(n_in_);
    for (casadi_int i=0; i<n_in_; ++i) {
      arg[i] = MX::sym(name_in_[i], sp_in[i]);
      arg_split[i] = horzsplit(arg[i], f_.size2_in(i));
    }
    std::vector<std::vector<MX> > res_split(n_out_, std::vector<MX>(n_));
    for (auto&& g : group) {
      Function fg = f_->sparsify_in(sp[g.front()]);
      if (fg.is_null()) return fg;
      if (g.size()>1) fg = fg.map(g.size(), parallelization());
      std::vector<MX> a(n_in_);
      for (casadi_int i=0; i<n_in_; ++i) {
        std::vector<MX> v;
        for (casadi_int k : g) v.push_back(arg_split[i][k]);
        a[i] = horzcat(v);
      }
      std::vector<MX> r = fg(a);
      for (casadi_int j=0; j<n_out_; ++j) {
        std::vector<MX> v = horzsplit(r[j], f_.size2_out(j));
        for (casadi_int t=0; t<g.size(); ++t) res_split[j][g[t]] = v[t];
      }
    }
    std::vector<MX> res(n_out_);
    for (casadi_int j=0; j<n_out_; ++j) res[j] = horzcat(res_split[j]);

    // Unique name
    std::size_t h = 0;
    for (auto&& e : sp_in) hash_combine(h, e.hash());
    return Function(name_ + "_sz" + str(h), arg, res, name_in_, name_out_);
  }

  int Map::sp_forward_jump(const bvec_t** arg, bvec_t** res,
      casadi_int* iw, bvec_t* w, void* mem) const {
    const bvec_t** arg1 = arg+n_in_;
    std::copy_n(arg, n_in_, arg1);
    bvec_t** res1 = res+n_out_;
    std::copy_n(res, n_out_, res1);
    for (casadi_int i=0; i<n_; ++i) {
      if (f_.jump_fwd(arg1, res1, iw, w)) return 1;
      for (casadi_int j=0; j<n_in_; ++j) {
        if (arg1[j]) arg1[j] += f_.nnz_in(j);
      }
      for (casadi_int j=0; j<n_out_; ++j) {
        if (res1[j]) res1[j] += f_.nnz_out(j);
      }
    }
    return 0;
  }

  int Map::sp_reverse_jump(bvec_t** arg, bvec_t** res,
      casadi_int* iw, bvec_t* w, void* mem) const {
    bvec_t** arg1 = arg+n_in_;
    std::copy_n(arg, n_in_, arg1);
    bvec_t** res1 = res+n_out_;
    std::copy_n(res, n_out_, res1);
    for (casadi_int i=0; i<n_; ++i) {
      if (f_.jump_rev(arg1, res1, iw, w)) return 1;
      for (casadi_int j=0; j<n_in_; ++j) {
        if (arg1[j]) arg1[j] += f_.nnz_in(j);
      }
      for (casadi_int j=0; j<n_out_; ++j) {
        if (res1[j]) res1[j] += f_.nnz_out(j);
      }
    }
    return 0;
  }

  void Map::codegen_declarations(CodeGenerator& g) const {
    g.add_dependency(f_);
  }

  void Map::codegen_body(CodeGenerator& g) const {
    g.local("i", "casadi_int");
    g.local("arg1", "const casadi_real*", "*");
    g.local("res1", "casadi_real*", "*");

    // Input buffer
    g << "arg1 = arg+" << n_in_ << ";\n"
      << "for (i=0; i<" << n_in_ << "; ++i) arg1[i]=arg[i];\n";
    // Output buffer
    g << "res1 = res+" << n_out_ << ";\n"
      << "for (i=0; i<" << n_out_ << "; ++i) res1[i]=res[i];\n"
      << "for (i=0; i<" << n_ << "; ++i) {\n";

    std::string flag = g(f_, "arg1", "res1", "iw", "w");
    // Evaluate
    g << "if (" << flag << ") return 1;\n";
    // Update input buffers
    for (casadi_int j=0; j<n_in_; ++j) {
      if (f_.nnz_in(j))
        g << "if (arg1[" << j << "]) arg1[" << j << "]+=" << f_.nnz_in(j) << ";\n";
    }
    // Update output buffers
    for (casadi_int j=0; j<n_out_; ++j) {
      if (f_.nnz_out(j))
        g << "if (res1[" << j << "]) res1[" << j << "]+=" << f_.nnz_out(j) << ";\n";
    }
    g << "}\n";
  }

  Function Map
  ::get_forward(casadi_int nfwd, const std::string& name,
                const std::vector<std::string>& inames,
                const std::vector<std::string>& onames,
                const Dict& opts) const {
    // Generate map of derivative
    Function df = f_.forward(nfwd);
    Function dm = df.map(n_, parallelization());

    // Input expressions
    std::vector<MX> arg = dm.mx_in();

    // Need to reorder sensitivity inputs
    std::vector<MX> res = arg;
    std::vector<MX>::iterator it=res.begin()+n_in_+n_out_;
    std::vector<casadi_int> ind;
    for (casadi_int i=0; i<n_in_; ++i, ++it) {
      casadi_int sz = f_.size2_in(i);
      ind.clear();
      for (casadi_int k=0; k<n_; ++k) {
        for (casadi_int d=0; d<nfwd; ++d) {
          for (casadi_int j=0; j<sz; ++j) {
            ind.push_back((d*n_ + k)*sz + j);
          }
        }
      }
      *it = (*it)(Slice(), ind); // NOLINT
    }

    // Get output expressions
    res = dm(res);

    // Reorder sensitivity outputs
    it = res.begin();
    for (casadi_int i=0; i<n_out_; ++i, ++it) {
      casadi_int sz = f_.size2_out(i);
      ind.clear();
      for (casadi_int d=0; d<nfwd; ++d) {
        for (casadi_int k=0; k<n_; ++k) {
          for (casadi_int j=0; j<sz; ++j) {
            ind.push_back((k*nfwd + d)*sz + j);
          }
        }
      }
      *it = (*it)(Slice(), ind); // NOLINT
    }

    Dict options = opts;
    options["allow_duplicate_io_names"] = true;

    // Construct return function
    return Function(name, arg, res, inames, onames, options);
  }

  Function Map
  ::get_reverse(casadi_int nadj, const std::string& name,
                const std::vector<std::string>& inames,
                const std::vector<std::string>& onames,
                const Dict& opts) const {
    // Generate map of derivative
    Function df = f_.reverse(nadj);
    Function dm = df.map(n_, parallelization());

    // Input expressions
    std::vector<MX> arg = dm.mx_in();

    // Need to reorder sensitivity inputs
    std::vector<MX> res = arg;
    std::vector<MX>::iterator it=res.begin()+n_in_+n_out_;
    std::vector<casadi_int> ind;
    for (casadi_int i=0; i<n_out_; ++i, ++it) {
      casadi_int sz = f_.size2_out(i);
      ind.clear();
      for (casadi_int k=0; k<n_; ++k) {
        for (casadi_int d=0; d<nadj; ++d) {
          for (casadi_int j=0; j<sz; ++j) {
            ind.push_back((d*n_ + k)*sz + j);
          }
        }
      }
      *it = (*it)(Slice(), ind); // NOLINT
    }

    // Get output expressions
    res = dm(res);

    // Reorder sensitivity outputs
    it = res.begin();
    for (casadi_int i=0; i<n_in_; ++i, ++it) {
      casadi_int sz = f_.size2_in(i);
      ind.clear();
      for (casadi_int d=0; d<nadj; ++d) {
        for (casadi_int k=0; k<n_; ++k) {
          for (casadi_int j=0; j<sz; ++j) {
            ind.push_back((k*nadj + d)*sz + j);
          }
        }
      }
      *it = (*it)(Slice(), ind); // NOLINT
    }

    Dict options = opts;
    options["allow_duplicate_io_names"] = true;

    // Construct return function
    return Function(name, arg, res, inames, onames, options);
  }

  int Map::eval(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const {
    // This checkout/release dance is an optimization.
    // Could also use the thread-safe variant f_(arg1, res1, iw, w)
    // in Map::eval_gen
    setup(mem, arg, res, iw, w);
    scoped_checkout<Function> m(f_);
    return eval_gen(arg, res, iw, w, m);
  }

  OmpMap::~OmpMap() {
    clear_mem();
  }

  int OmpMap::eval(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const {
#ifndef WITH_OPENMP
    return Map::eval(arg, res, iw, w, mem);
#else // WITH_OPENMP
    setup(mem, arg, res, iw, w);
    size_t sz_arg, sz_res, sz_iw, sz_w;
    f_.sz_work(sz_arg, sz_res, sz_iw, sz_w);

    // Error flag
    casadi_int flag = 0;

    // Checkout memory objects
    std::vector< scoped_checkout<Function> > ind; ind.reserve(n_);
    for (casadi_int i=0; i<n_; ++i) ind.emplace_back(f_);

    // Workers compute in the caller's floating-point environment
    std::fenv_t fenv;
    std::fegetenv(&fenv);

    // Evaluate in parallel
#pragma omp parallel for reduction(||:flag)
    for (casadi_int i=0; i<n_; ++i) {
      std::fesetenv(&fenv);

      // Input buffers
      const double** arg1 = arg + n_in_ + i*sz_arg;
      for (casadi_int j=0; j<n_in_; ++j) {
        arg1[j] = arg[j] ? arg[j] + i*f_.nnz_in(j) : 0;
      }

      // Output buffers
      double** res1 = res + n_out_ + i*sz_res;
      for (casadi_int j=0; j<n_out_; ++j) {
        res1[j] = res[j] ? res[j] + i*f_.nnz_out(j) : 0;
      }

      // Evaluation
      try {
        flag = f_(arg1, res1, iw + i*sz_iw, w + i*sz_w, ind[i]) || flag;
      } catch (std::exception& e) {
        flag = 1;
        casadi_warning("Exception raised: " + std::string(e.what()));
      } catch (...) {
        flag = 1;
        casadi_warning("Uncaught exception.");
      }

    }

    // Return error flag
    return flag;
#endif  // WITH_OPENMP
  }

  void OmpMap::codegen_body(CodeGenerator& g) const {
    size_t sz_arg, sz_res, sz_iw, sz_w;
    f_.sz_work(sz_arg, sz_res, sz_iw, sz_w);

    std::string priv_vars = "";

    if (f_->codegen_needs_mem()) {
      g.local("flag", "int");
      g.local("mid", "int");
      priv_vars = ",mid,flag";
    }

    g.local("i", "casadi_int");
    g.local("arg1", "const double*", "*");
    g.local("res1", "double*", "*");
    g.local("cflag", "casadi_int");
    g.init_local("cflag", "0");

    g << "#pragma omp parallel for private(i,arg1,res1" << priv_vars << ") reduction(||:cflag)\n"
      << "for (i=0; i<" << n_ << "; ++i) {\n"
      << "arg1 = arg + " << n_in_ << "+i*" << sz_arg << ";\n";
    for (casadi_int j=0; j<n_in_; ++j) {
      g << "arg1[" << j << "] = arg[" << j << "] ? "
        << g.arg(j) << "+i*" << f_.nnz_in(j) << ": 0;\n";
    }
    g << "res1 = res + " <<  n_out_ << "+i*" <<  sz_res << ";\n";
    for (casadi_int j=0; j<n_out_; ++j) {
      g << "res1[" << j << "] = res[" << j << "] ?"
        << g.res(j) << "+i*" << f_.nnz_out(j) << ": 0;\n";
    }

    std::string flag = g(f_, "arg1", "res1", "iw+i*" + str(sz_iw), "w+i*" + str(sz_w), "");

    g << "cflag = "
      << flag << " || cflag;\n"
      << "}\n";
    g  << "if (cflag) return 1;\n";
  }

  void OmpMap::init(const Dict& opts) {
#ifndef WITH_OPENMP
    casadi_warning("CasADi was not compiled with WITH_OPENMP=ON. "
                   "Falling back to serial evaluation.");
#endif // WITH_OPENMP
    // Call the initialization method of the base class
    Map::init(opts);

    // Allocate memory for holding memory object references
    alloc_iw(n_, true);

    // Allocate sufficient memory for parallel evaluation
    alloc_arg(f_.sz_arg() * n_);
    alloc_res(f_.sz_res() * n_);
    alloc_w(f_.sz_w() * n_);
    alloc_iw(f_.sz_iw() * n_);
  }


  ThreadMap::~ThreadMap() {
    clear_mem();
  }

  void ThreadsWork(const Function& f, casadi_int i,
      const double** arg, double** res,
      casadi_int* iw, double* w,
      casadi_int ind, int& ret) {

    // Function dimensions
    casadi_int n_in = f.n_in();
    casadi_int n_out = f.n_out();

    // Function work sizes
    size_t sz_arg, sz_res, sz_iw, sz_w;
    f.sz_work(sz_arg, sz_res, sz_iw, sz_w);

    // Input buffers
    const double** arg1 = arg + n_in + i*sz_arg;
    for (casadi_int j=0; j<n_in; ++j) {
      arg1[j] = arg[j] ? arg[j] + i*f.nnz_in(j) : nullptr;
    }

    // Output buffers
    double** res1 = res + n_out + i*sz_res;
    for (casadi_int j=0; j<n_out; ++j) {
      res1[j] = res[j] ? res[j] + i*f.nnz_out(j) : nullptr;
    }

    try {
      ret = f(arg1, res1, iw + i*sz_iw, w + i*sz_w, ind);
    } catch (std::exception& e) {
      ret = 1;
      casadi_warning("Exception raised: " + std::string(e.what()));
    } catch (...) {
      ret = 1;
      casadi_warning("Uncaught exception.");
    }
  }

  int ThreadMap::eval(const double** arg, double** res, casadi_int* iw, double* w,
      void* mem) const {
#ifndef CASADI_WITH_THREAD
    return Map::eval(arg, res, iw, w, mem);
#else // CASADI_WITH_THREAD
    setup(mem, arg, res, iw, w);
    // Checkout memory objects
    std::vector< scoped_checkout<Function> > ind; ind.reserve(n_);
    for (casadi_int i=0; i<n_; ++i) ind.emplace_back(f_);

    // Allocate space for return values
    std::vector<int> ret_values(n_);

    // Workers compute in the caller's floating-point environment
    std::fenv_t fenv;
    std::fegetenv(&fenv);

    // Spawn threads
    std::vector<std::thread> threads;
    for (casadi_int i=0; i<n_; ++i) {
      // Why the lambda function?
      // Because it was the first iteration to pass tests on MinGW
      // using mingw-std-threads.
      threads.emplace_back(
        [i, fenv](const Function& f, const double** arg, double** res,
            casadi_int* iw, double* w, casadi_int ind, int& ret) {
              std::fesetenv(&fenv);
              ThreadsWork(f, i, arg, res, iw, w, ind, ret);
            },
        std::ref(f_), arg, res, iw, w, casadi_int(ind[i]), std::ref(ret_values[i]));
    }

    // Join threads
    for (auto && th : threads) th.join();

    // Anticipate success
    int ret = 0;

    // Compute aggregate return value
    for (int e : ret_values) ret = ret || e;

    return ret;
#endif // CASADI_WITH_THREAD
  }

  void ThreadMap::codegen_declarations(CodeGenerator& g) const {
    g.add_auxiliary(CodeGenerator::AUX_THREADS);
    // Call base class
    Map::codegen_declarations(g);

    size_t sz_arg, sz_res, sz_iw, sz_w;
    f_.sz_work(sz_arg, sz_res, sz_iw, sz_w);

    // Create wrapper name
    std::string worker_name = g.shorthand(g.wrapper(f_, "thread_worker"));

    // Generate struct definition for thread arguments
    g << "struct " << worker_name << "_args_t {\n";
    g << "  casadi_int i;\n";
    g << "  casadi_int n_in;\n";
    g << "  casadi_int n_out;\n";
    g << "  const casadi_real** arg;\n";
    g << "  casadi_real** res;\n";
    g << "  casadi_int* iw;\n";
    g << "  casadi_real* w;\n";
    g << "  casadi_int sz_arg;\n";
    g << "  casadi_int sz_res;\n";
    g << "  casadi_int sz_iw;\n";
    g << "  casadi_int sz_w;\n";

    for (casadi_int j=0; j<n_in_; ++j) {
      g << "  casadi_int nnz_in_" << j << ";\n";
    }
    for (casadi_int j=0; j<n_out_; ++j) {
      g << "  casadi_int nnz_out_" << j << ";\n";
    }
    g << "  int ret;\n";
    g << "};\n\n";

    // Generate wrapper function using portable thread macros
    g << "CASADI_THREAD_WORKER_RETURN " << worker_name << "(CASADI_THREAD_WORKER_ARG arg) {\n";
    g.flush(g.body);
    g.scope_enter();
    g << "  struct " << worker_name << "_args_t* data = (struct "
      << worker_name << "_args_t*)arg;\n";
    g << "  casadi_int i = data->i;\n";
    g << "  const casadi_real** arg1;\n";
    g << "  casadi_real** res1;\n\n";

    // Setup input buffers
    g << "  arg1 = data->arg + data->n_in + i * data->sz_arg;\n";
    for (casadi_int j=0; j<n_in_; ++j) {
      g << "  arg1[" << j << "] = data->arg[" << j << "] ? "
        << "data->arg[" << j << "] + i * data->nnz_in_" << j << " : 0;\n";
    }

    // Setup output buffers
    g << "  res1 = data->res + data->n_out + i * data->sz_res;\n";
    for (casadi_int j=0; j<n_out_; ++j) {
      g << "  res1[" << j << "] = data->res[" << j << "] ? "
        << "data->res[" << j << "] + i * data->nnz_out_" << j << " : 0;\n";
    }

    // Call the function
    std::string flag = g(f_, "arg1", "res1",
                         "data->iw + i * data->sz_iw",
                         "data->w + i * data->sz_w", "");
    g << "  data->ret = " << flag << ";\n";
    g << "  return CASADI_THREAD_RETURN_VALUE;\n";
    g.scope_exit();
    g << "}\n\n";
  }

  void ThreadMap::codegen_body(CodeGenerator& g) const {
    size_t sz_arg, sz_res, sz_iw, sz_w;
    f_.sz_work(sz_arg, sz_res, sz_iw, sz_w);

    // Create wrapper function for thread worker
    std::string worker_name = g.shorthand(g.wrapper(f_, "thread_worker"));

    g.local("i", "casadi_int");
    g.local("threads[" + str(n_) + "]", "CASADI_THREAD_HANDLE");
    g.local("thread_args[" + str(n_) + "]", "struct " + worker_name + "_args_t");
    g.local("cflag", "casadi_int");
    g.init_local("cflag", "0");

    // Create threads
    g << "for (i=0; i<" << n_ << "; ++i) {\n";
    g << "  thread_args[i].i = i;\n";
    g << "  thread_args[i].n_in = " << n_in_ << ";\n";
    g << "  thread_args[i].n_out = " << n_out_ << ";\n";
    g << "  thread_args[i].arg = arg;\n";
    g << "  thread_args[i].res = res;\n";
    g << "  thread_args[i].iw = iw;\n";
    g << "  thread_args[i].w = w;\n";
    g << "  thread_args[i].sz_arg = " << sz_arg << ";\n";
    g << "  thread_args[i].sz_res = " << sz_res << ";\n";
    g << "  thread_args[i].sz_iw = " << sz_iw << ";\n";
    g << "  thread_args[i].sz_w = " << sz_w << ";\n";

    // Add function-specific nnz info
    for (casadi_int j=0; j<n_in_; ++j) {
      g << "  thread_args[i].nnz_in_" << j << " = " << f_.nnz_in(j) << ";\n";
    }
    for (casadi_int j=0; j<n_out_; ++j) {
      g << "  thread_args[i].nnz_out_" << j << " = " << f_.nnz_out(j) << ";\n";
    }

    g << "  CASADI_THREAD_CREATE(threads[i], " << worker_name << ", &thread_args[i]);\n";
    g << "}\n\n";

    // Join threads
    g << "for (i=0; i<" << n_ << "; ++i) {\n";
    g << "  CASADI_THREAD_JOIN(threads[i]);\n";
    g << "  cflag = cflag || thread_args[i].ret;\n";
    g << "}\n\n";

    g << "if (cflag) return 1;\n";
  }

  void ThreadMap::init(const Dict& opts) {
#ifndef CASADI_WITH_THREAD
    casadi_warning("CasADi was not compiled with WITH_THREAD=ON. "
                   "Falling back to serial evaluation.");
#endif // CASADI_WITH_THREAD
    // Call the initialization method of the base class
    Map::init(opts);

    // Allocate memory for holding memory object references
    alloc_iw(n_, true);

    // Allocate sufficient memory for parallel evaluation
    alloc_arg(f_.sz_arg() * n_);
    alloc_res(f_.sz_res() * n_);
    alloc_w(f_.sz_w() * n_);
    alloc_iw(f_.sz_iw() * n_);
  }

} // namespace casadi
