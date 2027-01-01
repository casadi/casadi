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


#include "fast_newton.hpp"
#include <iomanip>
#include "../core/linsol_internal.hpp"

/// \cond INTERNAL
namespace casadi {

  extern "C"
  int CASADI_ROOTFINDER_FAST_NEWTON_EXPORT
  casadi_register_rootfinder_fast_newton(Rootfinder::Plugin* plugin) {
    plugin->creator = FastNewton::creator;
    plugin->name = "fast_newton";
    plugin->doc = FastNewton::meta_doc.c_str();
    plugin->version = CASADI_VERSION;
    plugin->options = &FastNewton::options_;
    plugin->deserialize = &FastNewton::deserialize;
    return 0;
  }

  extern "C"
  void CASADI_ROOTFINDER_FAST_NEWTON_EXPORT casadi_load_rootfinder_fast_newton() {
    Rootfinder::registerPlugin(casadi_register_rootfinder_fast_newton);
  }

  FastNewton::FastNewton(const std::string& name, const Function& f)
    : Rootfinder(name, f) {
  }

  FastNewton::~FastNewton() {
    clear_mem();
  }

  const Options FastNewton::options_
  = {{&Rootfinder::options_},
     {{"abstol",
       {OT_DOUBLE,
        "Stopping criterion tolerance on ||g||__inf)"}},
      {"abstolStep",
       {OT_DOUBLE,
        "Stopping criterion tolerance on step size"}},
      {"max_iter",
       {OT_INT,
        "Maximum number of Newton iterations to perform before returning."}},
      {"line_search",
       {OT_BOOL,
        "Enable line-search (default: true)"}}
     }
  };

  void FastNewton::init(const Dict& opts) {

    // Call the base class initializer
    Rootfinder::init(opts);

    // Default options
    max_iter_ = 1000;
    abstol_ = 1e-12;
    abstolStep_ = 1e-12;
    line_search_ = true;

    // Read options
    for (auto&& op : opts) {
      if (op.first=="max_iter") {
        max_iter_ = op.second;
      } else if (op.first=="abstol") {
        abstol_ = op.second;
      } else if (op.first=="abstolStep") {
        abstolStep_ = op.second;
      } else if (op.first=="line_search") {
        line_search_ = op.second;
      }
    }

    casadi_assert(oracle_.n_in()>0,
                          "Newton: the supplied f must have at least one input.");
    casadi_assert(!linsol_.is_null(),
                          "Newton::init: linear_solver must be supplied");

    jac_g_x_ = get_function("jac_g_x");
    if (line_search_) {
      set_function(oracle_, "g");
      g_ = get_function("g");
    }

    // Symbolic factorization
    sp_jac_.qr_sparse(sp_v_, sp_r_, prinv_, pc_);

    // Allocate memory
    set_newton_prob();
    casadi_int sz_w;
    casadi_newton_work(&p_, &sz_w);
    alloc_w(sz_w, true);

  }

 void FastNewton::set_work(void* mem, const double**& arg, double**& res,
                       casadi_int*& iw, double*& w) const {
     Rootfinder::set_work(mem, arg, res, iw, w);
     auto m = static_cast<FastNewtonMemory*>(mem);
     m->d.prob = &p_;
     casadi_newton_set_work(&m->d, &w);

  }

  int FastNewton::solve(void* mem) const {
    auto m = static_cast<FastNewtonMemory*>(mem);
    casadi_newton_data<double>* d = &m->d;

    // Get the initial guess
    casadi_copy(m->iarg[iin_], n_, d->x);

    // Reverse communication loop
    while (casadi_newton(d)) {
      switch (d->task) {
      case CASADI_NEWTON_EVAL_G:
        // Use z to evaluate g
        for (casadi_int i=0;i<n_in_;++i) m->arg[i] = m->iarg[i];
        m->arg[iin_] = d->z;
        for (casadi_int i=0;i<n_out_;++i) m->res[i] = m->ires[i];
        m->res[iout_] = d->r;
        d->flag = g_(m->arg, m->res, m->iw, m->w);
        break;
      case CASADI_NEWTON_EVAL_JAC:
        // Use z to evaluate J
        for (casadi_int i=0;i<n_in_;++i) m->arg[i] = m->iarg[i];
        m->arg[iin_] = d->z;
        for (casadi_int i=0;i<n_out_;++i) m->res[i+1] = m->ires[i];
        m->res[0] = d->jac_g_x;
        m->res[1+iout_] = d->r;
        d->flag = jac_g_x_(m->arg, m->res, m->iw, m->w);
        break;
      }
    }
    m->iter = d->iter;
    m->return_status = d->status;
    // Get the solution
    casadi_copy(d->x, n_, m->ires[iout_]);

    m->success = m->return_status>0;
    if (m->success) m->unified_return_status = SOLVER_RET_SUCCESS;
    if (m->return_status==0) m->unified_return_status = SOLVER_RET_LIMITED;
    if (m->return_status==-1) m->unified_return_status = SOLVER_RET_NAN;

    return 0;
  }

  void FastNewton::codegen_body(CodeGenerator& g) const {
    g.add_auxiliary(CodeGenerator::AUX_NEWTON);

    g.local("p", "struct casadi_newton_prob");
    g.local("d", "struct casadi_newton_data");

    g << "p.n = " << n_ << ";\n";
    g << "p.max_iter = " << max_iter_ << ";\n";
    g << "p.abstol = " << abstol_ << ";\n";
    g << "p.abstol_step = " << abstolStep_ << ";\n";
    g << "p.line_search = " << line_search_ << ";\n";
    g << "p.sp_a = " + g.sparsity(sp_jac_)+ ";\n";
    g << "p.sp_v = " + g.sparsity(sp_v_)+ ";\n";
    g << "p.sp_r = " + g.sparsity(sp_r_)+ ";\n";
    g << "p.prinv = " + g.constant(prinv_)+ ";\n";
    g << "p.pc = " + g.constant(pc_)+ ";\n";
    g << "d.prob = &p;\n";
    g << "casadi_newton_set_work(&d, &w);\n";

    g.comment("Get the initial guess");
    g << g.copy(g.arg(iin_), n_, "d.x") << "\n";

    g.comment("Reverse communication loop");
    g << "while (casadi_newton(&d)) {\n";
    g << "switch (d.task) {\n";
    if (line_search_) {
      g << "case CASADI_NEWTON_EVAL_G:\n";
      g.comment("Use z to evaluate g");
      for (casadi_int i=0;i<n_in_;++i) {
        g << g.arg(i+n_in_) << " = " << (i==iin_? "d.z" : g.arg(i)) << ";\n";
      }
      for (casadi_int i=0;i<n_out_;++i) {
        g << g.res(i+n_out_) + " = " << (i==iout_? "d.r" : g.res(i)) << ";\n";
      }
      std::string flag = g(get_function("g"), "arg+" + str(n_in_), "res+" + str(n_out_), "iw", "w");
      g << "d.flag = " << flag << ";\n";
      g << "break;\n";
    }
    g << "case CASADI_NEWTON_EVAL_JAC:\n";
    g.comment("Use z to evaluate J");
    for (casadi_int i=0;i<n_in_;++i) {
      g << g.arg(i+n_in_) << " = " << (i==iin_? "d.z" : g.arg(i)) << ";\n";
    }
    g << g.res(n_out_) + " = d.jac_g_x;\n";
    for (casadi_int i=0;i<n_out_;++i) {
      g << g.res(i+n_out_+1) + " = " << (i==iout_? "d.r" : g.res(i)) << ";\n";
    }
    std::string flag = g(get_function("jac_g_x"),
      "arg+" + str(n_in_), "res+" + str(n_out_), "iw", "w");
    g << "d.flag = " << flag << ";\n";
    g << "break;\n";
    g << "default:\n";
    g << "break;\n";
    g << "}\n";
    g << "}\n";

    // Get the solution
    g.comment("Get the solution");
    g << g.copy("d.x", n_, g.res(iout_)) << "\n";
  }

  void FastNewton::codegen_declarations(CodeGenerator& g) const {
    g.add_dependency(get_function("jac_g_x"));
    if (line_search_) g.add_dependency(get_function("g"));
  }

  int FastNewton::init_mem(void* mem) const {
    if (Rootfinder::init_mem(mem)) return 1;
    auto m = static_cast<FastNewtonMemory*>(mem);
    m->return_status = 0;
    m->iter = 0;
    return 0;
  }

  std::string return_code(casadi_int status) {
    switch (status) {
      case -2:
        return "line_search_failed";
      case -1:
        return "nonfinite";
      case 0:
        return "max_iteration_reached";
      case 1:
         return "converged_abstol";
       case 2:
         return "converged_abstol_step";
      default:
        return "unknown";
    }
  }

  Dict FastNewton::get_stats(void* mem) const {
    Dict stats = Rootfinder::get_stats(mem);
    auto m = static_cast<FastNewtonMemory*>(mem);
    stats["return_status"] = return_code(m->return_status);
    stats["iter_count"] = m->iter;
    return stats;
  }


  FastNewton::FastNewton(DeserializingStream& s) : Rootfinder(s) {
    int version = s.version("Newton", 1, 2);
    s.unpack("Newton::max_iter", max_iter_);
    s.unpack("Newton::abstol", abstol_);
    s.unpack("Newton::abstolStep", abstolStep_);
    s.unpack("Newton::jac_g_x", jac_g_x_);
    s.unpack("Newton::sp_v", sp_v_);
    s.unpack("Newton::sp_r", sp_r_);
    s.unpack("Newton::prinv", prinv_);
    s.unpack("Newton::pc", pc_);
    if (version>=2) {
      s.unpack("Newton::line_search", line_search_);
      if (line_search_) s.unpack("Newton::g", g_);
    } else {
      line_search_ = false;
    }
    set_newton_prob();
  }

  void FastNewton::set_newton_prob() {
    p_.n = n_;
    p_.max_iter = max_iter_;
    p_.abstol = abstol_;
    p_.abstol_step = abstolStep_;
    p_.line_search = line_search_;
    p_.sp_a = sp_jac_;
    p_.sp_v = sp_v_;
    p_.sp_r = sp_r_;
    p_.prinv = get_ptr(prinv_);
    p_.pc = get_ptr(pc_);
  }

  void FastNewton::serialize_body(SerializingStream &s) const {
    Rootfinder::serialize_body(s);
    s.version("Newton", 2);
    s.pack("Newton::max_iter", max_iter_);
    s.pack("Newton::abstol", abstol_);
    s.pack("Newton::abstolStep", abstolStep_);
    s.pack("Newton::jac_g_x", jac_g_x_);
    s.pack("Newton::sp_v", sp_v_);
    s.pack("Newton::sp_r", sp_r_);
    s.pack("Newton::prinv", prinv_);
    s.pack("Newton::pc", pc_);
    s.pack("Newton::line_search", line_search_);
    if (line_search_) s.pack("Newton::g", g_);
  }

} // namespace casadi
/// \endcond
