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


#include "conic_impl.hpp"
#include "nlpsol_impl.hpp"
#include "filesystem_impl.hpp"

namespace casadi {

  bool has_conic(const std::string& name) {
    return Conic::has_plugin(name);
  }

  void load_conic(const std::string& name) {
    Conic::load_plugin(name);
  }

  std::string doc_conic(const std::string& name) {
    return Conic::getPlugin(name).doc;
  }

  Function conic(const std::string& name, const std::string& solver,
                const SpDict& qp, const Dict& opts) {
    return Function::create(Conic::instantiate(name, solver, qp), opts);
  }

  void conic_debug(const Function& f, const std::string &filename) {
    auto file_ptr = Filesystem::ofstream_ptr(filename);
    conic_debug(f, *file_ptr);
  }

  void conic_debug(const Function& f, std::ostream &file) {
    casadi_assert_dev(!f.is_null());
    const Conic* n = f.get<Conic>();
    n->generateNativeCode(file);
  }

  std::vector<std::string> conic_in() {
    std::vector<std::string> ret(conic_n_in());
    for (size_t i=0; i<ret.size(); ++i) ret[i]=conic_in(i);
    return ret;
  }

  std::vector<std::string> conic_out() {
    std::vector<std::string> ret(conic_n_out());
    for (size_t i=0; i<ret.size(); ++i) ret[i]=conic_out(i);
    return ret;
  }

  std::string conic_in(casadi_int ind) {
    switch (static_cast<ConicInput>(ind)) {
    case CONIC_H:      return "h";
    case CONIC_G:      return "g";
    case CONIC_A:      return "a";
    case CONIC_Q:      return "q";
    case CONIC_P:      return "p";
    case CONIC_LBA:    return "lba";
    case CONIC_UBA:    return "uba";
    case CONIC_LBX:    return "lbx";
    case CONIC_UBX:    return "ubx";
    case CONIC_X0:     return "x0";
    case CONIC_LAM_X0: return "lam_x0";
    case CONIC_LAM_A0: return "lam_a0";
    case CONIC_NUM_IN: break;
    }
    return std::string();
  }

  std::string conic_out(casadi_int ind) {
    switch (static_cast<ConicOutput>(ind)) {
    case CONIC_X:     return "x";
    case CONIC_COST:  return "cost";
    case CONIC_LAM_A: return "lam_a";
    case CONIC_LAM_X: return "lam_x";
    case CONIC_NUM_OUT: break;
    }
    return std::string();
  }

  casadi_int conic_n_in() {
    return CONIC_NUM_IN;
  }

  casadi_int conic_n_out() {
    return CONIC_NUM_OUT;
  }

  template<typename M>
  Function qpsol_nlp(const std::string& name, const std::string& solver,
                     const std::map<std::string, M>& qp, const Dict& opts) {
    // We have: minimize    f(x) = 1/2 * x' H x + c'x
    //          subject to  lbx <= x <= ubx
    //                      lbg <= g(x) = A x + b <= ubg
    //                      h(x) >=0 (psd)

    // Extract 'expand' option
    bool expand = false;
    Dict opt = opts;
    extract_from_dict_inplace(opt, "expand", expand);
    bool postpone_expand = false;
    extract_from_dict_inplace(opt, "postpone_expand", postpone_expand);
    bool error_on_fail = get_from_dict(opts, "error_on_fail", true);

    if (expand && !postpone_expand && M::type_name()=="MX") {
      Function f = Function("f", qp, {"x", "p"}, {"f", "g", "h"});
      std::vector<SX> arg = f.sx_in();
      std::vector<SX> res = f(arg);
      SXDict qp_mod;
      for (casadi_int i=0;i<f.n_in();++i) qp_mod[f.name_in(i)] = arg[i];
      for (casadi_int i=0;i<f.n_out();++i) qp_mod[f.name_out(i)] = res[i];
      return qpsol_nlp(name, solver, qp_mod, opt);
    }

    M x, p, f, g, h;
    for (auto&& i : qp) {
      if (i.first=="x") {
        x = i.second;
      } else if (i.first=="p") {
        p = i.second;
      } else if (i.first=="f") {
        f = i.second;
      } else if (i.first=="g") {
        g = i.second;
      } else if (i.first=="h") {
        h = i.second;
      } else {
        casadi_error("No such field: " + i.first);
      }
    }

    if (f.is_empty()) f = 0;
    if (g.is_empty()) g = M(0, 1);

    // Dimension checks
    casadi_assert(g.is_dense() && g.is_vector(),
      "Expected a dense vector 'g', but got " + g.dim() + ".");

    casadi_assert(f.is_dense() && f.is_scalar(),
      "Expected a dense scalar 'f', but got " + f.dim() + ".");

    casadi_assert(x.is_dense() && x.is_vector(),
      "Expected a dense vector 'x', but got " + x.dim() + ".");

    casadi_assert(h.is_square(),
      "Expected a symmetric matrix 'h', but got " + h.dim() + ".");

    if (g.is_empty(true)) g = M(0, 1); // workaround

    // Gradient of the objective: gf == Hx + g
    M gf = M::gradient(f, x);

    // Identify the linear term in the objective
    M c = substitute(gf, x, M::zeros(x.sparsity()));

    // Identify the quadratic term in the objective
    M H = M::jacobian(gf, x, {{"symmetric", true}});

    // Identify constant term in the objective
    Function r("constant_qp", {x, p}, {substitute(f, x, M::zeros(x.sparsity()))});

    // Identify the constant term in the constraints
    M b = substitute(g, x, M::zeros(x.sparsity()));

    // Identify the linear term in the constraints
    M A = M::jacobian(g, x);

    // Identify the constant term in the psd constraints
    M P = substitute(h, x, M::zeros(x.sparsity()));

    // Identify the linear term in the psd constraints
    M Q = M::jacobian(h, x);

    // Create a function for calculating the required matrices vectors
    Function prob(name + "_qp", {x, p}, {H, c, A, b, Q, P},
      {"x", "p"}, {"H", "c", "A", "b", "Q", "P"});
    if (expand && postpone_expand) prob = prob.expand();

    // Make sure that the problem is sound
    casadi_assert(!prob.has_free(), "Cannot create '" + prob.name() + "' "
                          "since " + str(prob.get_free()) + " are free.");

    // Create the QP solver
    Function conic_f = conic(name + "_qpsol", solver,
                             {{"h", H.sparsity()}, {"a", A.sparsity()},
                              {"p", P.sparsity()}, {"q", Q.sparsity()}}, opt);

    // Create an MXFunction with the right signature
    std::vector<MX> ret_in(NLPSOL_NUM_IN);
    ret_in[NLPSOL_X0] = MX::sym("x0", x.sparsity());
    ret_in[NLPSOL_P] = MX::sym("p", p.sparsity());
    ret_in[NLPSOL_LBX] = MX::sym("lbx", x.sparsity());
    ret_in[NLPSOL_UBX] = MX::sym("ubx", x.sparsity());
    ret_in[NLPSOL_LBG] = MX::sym("lbg", g.sparsity());
    ret_in[NLPSOL_UBG] = MX::sym("ubg", g.sparsity());
    ret_in[NLPSOL_LAM_X0] = MX::sym("lam_x0", x.sparsity());
    ret_in[NLPSOL_LAM_G0] = MX::sym("lam_g0", g.sparsity());
    std::vector<MX> ret_out(NLPSOL_NUM_OUT);


    std::vector<MX> v(NL_NUM_IN);
    v[NL_X] = ret_in[NLPSOL_X0];
    v[NL_P] = ret_in[NLPSOL_P];
    // Evaluate constant part of objective
    MX rv = r(v)[0];
    // Get expressions for the QP matrices and vectors
    v = prob(v);

    // Call the QP solver
    std::vector<MX> w(CONIC_NUM_IN);
    w[CONIC_H] = v.at(0);
    w[CONIC_G] = v.at(1);
    w[CONIC_A] = v.at(2);
    w[CONIC_Q] = v.at(4);
    w[CONIC_P] = v.at(5);
    w[CONIC_LBX] = ret_in[NLPSOL_LBX];
    w[CONIC_UBX] = ret_in[NLPSOL_UBX];
    w[CONIC_LBA] = ret_in[NLPSOL_LBG] - v.at(3);
    w[CONIC_UBA] = ret_in[NLPSOL_UBG] - v.at(3);
    w[CONIC_X0] = ret_in[NLPSOL_X0];
    w[CONIC_LAM_X0] = ret_in[NLPSOL_LAM_X0];
    w[CONIC_LAM_A0] = ret_in[NLPSOL_LAM_G0];
    w = conic_f(w);

    // Get expressions for the solution
    ret_out[NLPSOL_X] = reshape(w[CONIC_X], x.size());
    ret_out[NLPSOL_F] = rv + w[CONIC_COST];
    ret_out[NLPSOL_G] = reshape(mtimes(v.at(2), w[CONIC_X]), g.size()) + v.at(3);
    ret_out[NLPSOL_LAM_X] = reshape(w[CONIC_LAM_X], x.size());
    ret_out[NLPSOL_LAM_G] = reshape(w[CONIC_LAM_A], g.size());
    ret_out[NLPSOL_LAM_P] = MX::nan(p.sparsity());

    Dict fun_opts;
    fun_opts["default_in"] = nlpsol_default_in();
    fun_opts["error_on_fail"] = error_on_fail;

    return Function(name, ret_in, ret_out, nlpsol_in(), nlpsol_out(), fun_opts);
  }

  Function qpsol(const std::string& name, const std::string& solver,
                 const SXDict& qp, const Dict& opts) {
    return qpsol_nlp(name, solver, qp, opts);
  }

  Function qpsol(const std::string& name, const std::string& solver,
                 const MXDict& qp, const Dict& opts) {
    return qpsol_nlp(name, solver, qp, opts);
  }

  // Constructor
  /// \cond INTERNAL
  Conic::Conic(const std::string& name, const std::map<std::string, Sparsity> &st)
    : FunctionInternal(name) {

    // Set default options
    error_on_fail_ = true;

    P_ = Sparsity(0, 0);
    for (auto i=st.begin(); i!=st.end(); ++i) {
      if (i->first=="a") {
        A_ = i->second;
      } else if (i->first=="h") {
        H_ = i->second;
      } else if (i->first=="q") {
        Q_ = i->second;
      } else if (i->first=="p") {
        P_ = i->second;
      } else {
        casadi_error("Unrecognized field in QP structure: " + str(i->first));
      }
    }

    // We need either A or H
    casadi_assert(!A_.is_null() || !H_.is_null(),
      "Cannot determine dimension");

    // Generate A or H
    if (A_.is_null()) {
      A_ = Sparsity(0, H_.size2());
    } else if (H_.is_null()) {
      H_ = Sparsity(A_.size2(), A_.size2());
    } else {
      // Consistency check
      casadi_assert(A_.size2()==H_.size2(),
        "Got incompatible dimensions.\n"
        "min x'Hx + G'x s.t. LBA <= Ax <= UBA :\n"
        "H: " + H_.dim() + " - A: " + A_.dim() + "\n"
        "We need: H.size2()==A.size2()");
    }

    casadi_assert(H_.is_symmetric(),
      "Got incompatible dimensions. min x'Hx + G'x\n"
      "H: " + H_.dim() +
      "We need H square & symmetric");

    nx_ = A_.size2();
    na_ = A_.size1();

    // Check psd constraints (linear part)
    if (Q_.is_null()) {
      Q_ = Sparsity(0, 0);
      np_ = 0;
    } else {
      casadi_assert(Q_.size2()==nx_,
        "Got incompatible dimensions.\n"
        "Q: " + Q_.dim() +
        "We need the product Qx to exist.");
      np_ = static_cast<casadi_int>(sqrt(static_cast<double>(Q_.size1())));
      casadi_assert(np_*np_==Q_.size1(),
        "Got incompatible dimensions.\n"
        "Q: " + Q_.dim() +
        "We need Q.size1() to have an integer square root.");

      Sparsity qsum = reshape(sum2(Q_), np_, np_);

      casadi_assert(qsum.is_symmetric(),
        "Got incompatible dimensions.");
    }

    // Check psd constraints (constant part)
    if (P_.is_null()) P_ = Sparsity(np_, np_);

    casadi_assert(P_.is_symmetric(),
      "Got incompatible dimensions.\n"
      "P: " + P_.dim() +
      "We need P square & symmetric.");

    casadi_assert(P_.size1()==np_,
      "Got incompatible dimensions.\n"
      "P: " + P_.dim() +
      "We need P " + str(np_) + "-by-" + str(np_) + ".");

  }

  Sparsity Conic::get_sparsity_in(casadi_int i) {
    switch (static_cast<ConicInput>(i)) {
    case CONIC_X0:
    case CONIC_G:
    case CONIC_LBX:
    case CONIC_UBX:
    case CONIC_LAM_X0:
      return get_sparsity_out(CONIC_X);
    case CONIC_Q:
      return Q_;
    case CONIC_P:
      return P_;
    case CONIC_LBA:
    case CONIC_UBA:
    case CONIC_LAM_A0:
      return get_sparsity_out(CONIC_LAM_A);
    case CONIC_A:
      return A_;
    case CONIC_H:
      return H_;
    case CONIC_NUM_IN: break;
    }
    return Sparsity();
  }

  Sparsity Conic::get_sparsity_out(casadi_int i) {
    switch (static_cast<ConicOutput>(i)) {
    case CONIC_COST:
      return Sparsity::scalar();
    case CONIC_X:
    case CONIC_LAM_X:
      return Sparsity::dense(nx_, 1);
    case CONIC_LAM_A:
      return Sparsity::dense(na_, 1);
    case CONIC_NUM_OUT: break;
    }
    return Sparsity();
  }

  const Options Conic::options_
  = {{&FunctionInternal::options_},
     {{"discrete",
       {OT_BOOLVECTOR,
        "Indicates which of the variables are discrete, i.e. integer-valued"}},
      {"equality",
       {OT_BOOLVECTOR,
        "Indicate an upfront hint which of the constraints are equalities. "
        "Some solvers may be able to exploit this knowledge. "
        "When true, the corresponding lower and upper bounds are assumed equal. "
        "When false, the corresponding bounds may be equal or different."}},
      {"print_problem",
       {OT_BOOL,
        "Print a numeric description of the problem"}},
      {"solver_version_check",
       {OT_BOOL,
        "When the plugin loads an externally supplied solver, "
         "check that its version is compatible with the plugin [Default: true]"}},
      {"sens_min_lam",
       {OT_DOUBLE,
        "Minimum multiplier value for a constraint to be considered active "
        "in parametric sensitivities [0]."}},
      {"sens_force_equality",
       {OT_BOOL,
        "Treat constraints with equal bounds as active in parametric sensitivities, "
        "regardless of the multiplier, see issue #2545 [false]."}},
      {"sens_linsol",
       {OT_STRING,
        "Linear solver used for parametric sensitivities (default 'qr')."}},
      {"sens_linsol_options",
       {OT_DICT,
        "Linear solver options used for parametric sensitivities."}}
     }
  };

  void Conic::init(const Dict& opts) {
    // Call the init method of the base class
    FunctionInternal::init(opts);

    print_problem_ = false;
    solver_version_check_ = true;
    sens_min_lam_ = 0;
    sens_force_equality_ = false;
    sens_linsol_ = "qr";

    // Read options
    for (auto&& op : opts) {
      if (op.first=="discrete") {
        discrete_ = op.second;
      } else if (op.first=="equality") {
        equality_ = op.second;
      } else if (op.first=="print_problem") {
        print_problem_ = op.second;
      } else if (op.first=="solver_version_check") {
        solver_version_check_ = op.second;
      } else if (op.first=="sens_min_lam") {
        sens_min_lam_ = op.second;
      } else if (op.first=="sens_force_equality") {
        sens_force_equality_ = op.second;
      } else if (op.first=="sens_linsol") {
        sens_linsol_ = op.second.to_string();
      } else if (op.first=="sens_linsol_options") {
        sens_linsol_options_ = op.second;
      }
    }

    if (solver_version_check_) deps_version_check("init");

    // Check options
    if (!discrete_.empty()) {
      casadi_assert(discrete_.size()==nx_, "\"discrete\" option has wrong length");
      if (std::find(discrete_.begin(), discrete_.end(), true)!=discrete_.end()) {
        casadi_assert(integer_support(),
                              "Discrete variables require a solver with integer support");
      }
    }

    if (!equality_.empty()) {
      casadi_assert(equality_.size()==na_, "\"equality\" option has wrong length. "
                                           "Expected " + str(na_) + " elements, but got " +
                                            str(equality_.size()) + " instead.");
    }

    casadi_assert(np_==0 || psd_support(),
      "Selected solver does not support psd constraints.");

    set_qp_prob();
  }

  void Conic::finalize() {
    if (solver_version_check_) deps_version_check("finalize");

    // Recursive call
    FunctionInternal::finalize();
  }

  /** \brief Initialize memory block */
  int Conic::init_mem(void* mem) const {
    if (ProtoFunction::init_mem(mem)) return 1;

    return 0;
  }

  /** \brief Set the (persistent) work vectors */
  void Conic::set_work(void* mem, const double**& arg, double**& res,
                          casadi_int*& iw, double*& w) const {

    auto *m = static_cast<ConicMemory*>(mem);

    casadi_qp_data<double>& d_qp = m->d_qp;
    d_qp.h = arg[CONIC_H];
    d_qp.g = arg[CONIC_G];
    d_qp.a = arg[CONIC_A];
    d_qp.lbx = arg[CONIC_LBX];
    d_qp.ubx = arg[CONIC_UBX];
    d_qp.uba = arg[CONIC_UBA];
    d_qp.lba = arg[CONIC_LBA];
    d_qp.x0 = arg[CONIC_X0];
    d_qp.lam_x0 = arg[CONIC_LAM_X0];
    d_qp.lam_a0 = arg[CONIC_LAM_A0];
    d_qp.x = res[CONIC_X];
    d_qp.lam_x = res[CONIC_LAM_X];
    d_qp.lam_a = res[CONIC_LAM_A];
    d_qp.f = res[CONIC_COST];

    // Problem has not been solved at this point
    d_qp.success = false;
    d_qp.unified_return_status = SOLVER_RET_UNKNOWN;
    d_qp.iter_count = -1;
  }

  Conic::~Conic() {
  }

  void Conic::check_inputs(const double* lbx, const double* ubx,
                          const double* lba, const double* uba) const {
    for (casadi_int i=0; i<nx_; ++i) {
      double lb = lbx ? lbx[i] : 0., ub = ubx ? ubx[i] : 0.;
      casadi_assert(lb <= ub && lb!=inf && ub!=-inf,
        "Ill-posed problem detected: "
        "LBX[" + str(i) + "] <= UBX[" + str(i) + "] was violated. "
        "Got LBX[" + str(i) + "]=" + str(lb) + " and UBX[" + str(i) + "] = " + str(ub) + ".");
    }
    for (casadi_int i=0; i<na_; ++i) {
      double lb = lba ? lba[i] : 0., ub = uba ? uba[i] : 0.;
      casadi_assert(lb <= ub && lb!=inf && ub!=-inf,
        "Ill-posed problem detected: "
        "LBA[" + str(i) + "] <= UBA[" + str(i) + "] was violated. "
        "Got LBA[" + str(i) + "] = " + str(lb) + " and UBA[" + str(i) + "] = " + str(ub) + ".");
    }
  }

  void Conic::generateNativeCode(std::ostream& file) const {
    casadi_error("generateNativeCode not defined for class " + class_name());
  }

  std::map<std::string, Conic::Plugin> Conic::solvers_;
  /// \endcond

#ifdef CASADI_WITH_THREADSAFE_SYMBOLICS
  std::mutex Conic::mutex_solvers_;
#endif // CASADI_WITH_THREADSAFE_SYMBOLICS

  /// \cond INTERNAL
  const std::string Conic::infix_ = "conic";

  double Conic::get_default_in(casadi_int ind) const {
    switch (ind) {
    case CONIC_LBX:
    case CONIC_LBA:
      return -std::numeric_limits<double>::infinity();
    case CONIC_UBX:
    case CONIC_UBA:
      return std::numeric_limits<double>::infinity();
    default:
      return 0;
    }
  }

  int Conic::
  eval(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const {
    if (print_problem_) {
      uout() << "H:";
      DM::print_dense(uout(), H_, arg[CONIC_H], false);
      uout() << std::endl;
      uout() << "G:" << std::vector<double>(arg[CONIC_G], arg[CONIC_G]+nx_) << std::endl;
      uout() << "A:";
      DM::print_dense(uout(), A_, arg[CONIC_A], false);
      uout() << std::endl;
      uout() << "lba:" << std::vector<double>(arg[CONIC_LBA], arg[CONIC_LBA]+na_) << std::endl;
      uout() << "uba:" << std::vector<double>(arg[CONIC_UBA], arg[CONIC_UBA]+na_) << std::endl;
      uout() << "lbx:" << std::vector<double>(arg[CONIC_LBX], arg[CONIC_LBX]+nx_) << std::endl;
      uout() << "ubx:" << std::vector<double>(arg[CONIC_UBX], arg[CONIC_UBX]+nx_) << std::endl;
    }
    auto *m = static_cast<ConicMemory*>(mem);

    if (inputs_check_) {
      check_inputs(arg[CONIC_LBX], arg[CONIC_UBX], arg[CONIC_LBA], arg[CONIC_UBA]);
    }

    setup(mem, arg, res, iw, w);

    int ret = solve(arg, res, iw, w, mem);

    if (m->d_qp.success) m->d_qp.unified_return_status = SOLVER_RET_SUCCESS;

    if (error_on_fail_ && !m->d_qp.success)
      casadi_error("conic process failed. "
                   "Set 'error_on_fail' option to false to ignore this error.");
    return ret;
  }
  /// \endcond

  std::vector<std::string> conic_options(const std::string& name) {
    return Conic::plugin_options(name).all();
  }

  std::string conic_option_type(const std::string& name, const std::string& op) {
    return Conic::plugin_options(name).type(op);
  }

  std::string conic_option_info(const std::string& name, const std::string& op) {
    return Conic::plugin_options(name).info(op);
  }

  /// \cond INTERNAL
  bool Conic::is_a(const std::string& type, bool recursive) const {
    return type=="Conic" || (recursive && FunctionInternal::is_a(type, recursive));
  }

  MX Conic::sens_kkt(const MX& H, const MX& A, const MX& lam_x, const MX& lam_a,
                     const MX& lbx, const MX& ubx, const MX& lba, const MX& uba,
                     double min_lam, bool force_equality,
                     MX& lbIx, MX& ubIx, MX& lbIa, MX& ubIa) {
    ubIx = lam_x > min_lam;
    lbIx = lam_x < -min_lam;
    ubIa = lam_a > min_lam;
    lbIa = lam_a < -min_lam;
    if (force_equality) {
      lbIx = if_else(lbx==ubx, 1-ubIx, lbIx);
      lbIa = if_else(lba==uba, 1-ubIa, lbIa);
    }
    MX bIx = ubIx + lbIx, iIx = 1-bIx;
    MX bIa = ubIa + lbIa, iIa = 1-bIa;
    MX H_11 = mtimes(diag(iIx), H) + diag(bIx);
    MX H_12 = mtimes(diag(iIx), A.T());
    MX H_21 = mtimes(diag(bIa), A);
    MX H_22 = diag(-iIa);
    return MX::blockcat({{H_11, H_12}, {H_21, H_22}});
  }
  /// \endcond

  // (x, lam_a, h, g, a) -> (cost, r, ax) with r = -lam_x at a solution
  static Function conic_kkt_res(const Sparsity& sp_h, const Sparsity& sp_a) {
    MX x = MX::sym("x", sp_h.size2()), lam_a = MX::sym("lam_a", sp_a.size1());
    MX h = MX::sym("h", sp_h), g = MX::sym("g", sp_h.size2()), a = MX::sym("a", sp_a);
    MX cost = 0.5*bilin(h, x, x) + dot(g, x);
    MX r = mtimes(0.5*(h + h.T()), x) + g + mtimes(a.T(), lam_a);
    return Function("conic_kkt_res", {x, lam_a, h, g, a}, {cost, r, mtimes(a, x)});
  }

  /// \cond INTERNAL
  Function Conic::
  get_forward(casadi_int nfwd, const std::string& name,
              const std::vector<std::string>& inames,
              const std::vector<std::string>& onames,
              const Dict& opts) const {
    casadi_assert(np_==0, "Derivatives not supported for psd constraints");
    casadi_assert(std::find(discrete_.begin(), discrete_.end(), true)==discrete_.end(),
      "Derivatives not supported for discrete variables");

    // Symbolic expression for the input
    std::vector<MX> arg = mx_in(), res = mx_out();

    // Initial guesses not used for derivative calculations
    for (ConicInput i : {CONIC_X0, CONIC_LAM_X0, CONIC_LAM_A0}) {
      std::string name = arg[i].is_symbolic() ? arg[i].name() : "tmp_get_forward";
      arg[i] = MX::sym(name, Sparsity(arg[i].size()));
    }

    // Problem data and optimal solution
    MX h = arg[CONIC_H], g = arg[CONIC_G], a = arg[CONIC_A];
    MX x = res[CONIC_X], cost = res[CONIC_COST];
    MX lam_a = res[CONIC_LAM_A], lam_x = res[CONIC_LAM_X];

    // KKT matrix, active set given by the multiplier signs
    MX lbIx, ubIx, lbIa, ubIa;
    MX H = sens_kkt(h, a, lam_x, lam_a, arg[CONIC_LBX], arg[CONIC_UBX],
                    arg[CONIC_LBA], arg[CONIC_UBA], sens_min_lam_, sens_force_equality_,
                    lbIx, ubIx, lbIa, ubIa);

    // Sensitivity inputs
    std::vector<MX> fseed(CONIC_NUM_IN);
    for (casadi_int i=0; i<CONIC_NUM_IN; ++i) {
      fseed[i] = MX(repmat(Sparsity(arg[i].size()), 1, nfwd));
    }
    for (ConicInput i : {CONIC_H, CONIC_G, CONIC_A, CONIC_LBA, CONIC_UBA, CONIC_LBX, CONIC_UBX}) {
      fseed[i] = MX::sym("fwd_" + name_in_.at(i), repmat(arg[i].sparsity(), 1, nfwd));
    }

    // fwd_res: (x, lam_a, h, g, a, cost, r, ax, fwd_x, fwd_lam_a, fwd_h, fwd_g, fwd_a)
    // -> (fwd_cost, fwd_r, fwd_ax)
    Function fwd_res = conic_kkt_res(H_, A_).forward(nfwd);
    std::vector<MX> nom = {x, lam_a, h, g, a, cost, -lam_x, mtimes(a, x)};

    // Calculate sensitivities from the problem data
    std::vector<MX> vv = nom;
    vv.insert(vv.end(), {0, 0, fseed[CONIC_H], fseed[CONIC_G], fseed[CONIC_A]});
    vv = fwd_res(vv);

    // Propagate forward seeds
    MX fwd_alpha_x = if_else(lbIx, fseed[CONIC_LBX], 0) + if_else(ubIx, fseed[CONIC_UBX], 0)
                   - if_else(1-lbIx-ubIx, vv.at(1), 0);
    MX fwd_alpha_a = if_else(lbIa, fseed[CONIC_LBA], 0) + if_else(ubIa, fseed[CONIC_UBA], 0)
                   - if_else(lbIa+ubIa, vv.at(2), 0);
    MX v = MX::solve(H, vertcat(fwd_alpha_x, fwd_alpha_a), sens_linsol_, sens_linsol_options_);
    std::vector<MX> v_split = vertsplit(v, {0, nx_, nx_+na_});

    // Calculate sensitivities in cost and lam_x
    vv = nom;
    vv.insert(vv.end(), {v_split.at(0), v_split.at(1),
                         fseed[CONIC_H], fseed[CONIC_G], fseed[CONIC_A]});
    vv = fwd_res(vv);

    // Forward sensitivities
    std::vector<MX> fsens(CONIC_NUM_OUT);
    fsens[CONIC_X] = v_split.at(0);
    fsens[CONIC_COST] = vv.at(0);
    fsens[CONIC_LAM_A] = v_split.at(1);
    fsens[CONIC_LAM_X] = -vv.at(1);

    // Gather return values
    arg.insert(arg.end(), res.begin(), res.end());
    arg.insert(arg.end(), fseed.begin(), fseed.end());

    Dict options = opts;
    options["allow_duplicate_io_names"] = true;

    return Function(name, arg, fsens, inames, onames, options);
  }

  Function Conic::
  get_reverse(casadi_int nadj, const std::string& name,
              const std::vector<std::string>& inames,
              const std::vector<std::string>& onames,
              const Dict& opts) const {
    casadi_assert(np_==0, "Derivatives not supported for psd constraints");
    casadi_assert(std::find(discrete_.begin(), discrete_.end(), true)==discrete_.end(),
      "Derivatives not supported for discrete variables");

    // Symbolic expression for the input
    std::vector<MX> arg = mx_in(), res = mx_out();

    // Initial guesses not used for derivative calculations
    for (ConicInput i : {CONIC_X0, CONIC_LAM_X0, CONIC_LAM_A0}) {
      std::string name = arg[i].is_symbolic() ? arg[i].name() : "tmp_get_reverse";
      arg[i] = MX::sym(name, Sparsity(arg[i].size()));
    }

    // Problem data and optimal solution
    MX h = arg[CONIC_H], g = arg[CONIC_G], a = arg[CONIC_A];
    MX x = res[CONIC_X], cost = res[CONIC_COST];
    MX lam_a = res[CONIC_LAM_A], lam_x = res[CONIC_LAM_X];

    // KKT matrix, active set given by the multiplier signs
    MX lbIx, ubIx, lbIa, ubIa;
    MX H = sens_kkt(h, a, lam_x, lam_a, arg[CONIC_LBX], arg[CONIC_UBX],
                    arg[CONIC_LBA], arg[CONIC_UBA], sens_min_lam_, sens_force_equality_,
                    lbIx, ubIx, lbIa, ubIa);

    // Sensitivity inputs
    std::vector<MX> aseed(CONIC_NUM_OUT);
    for (casadi_int i=0; i<CONIC_NUM_OUT; ++i) {
      aseed[i] = MX::sym("adj_" + name_out_.at(i), repmat(res[i].sparsity(), 1, nadj));
    }

    // rev_res: (x, lam_a, h, g, a, cost, r, ax, adj_cost, adj_r, adj_ax)
    // -> (adj_x, adj_lam_a, adj_h, adj_g, adj_a)
    Function rev_res = conic_kkt_res(H_, A_).reverse(nadj);
    std::vector<MX> nom = {x, lam_a, h, g, a, cost, -lam_x, mtimes(a, x)};

    // Calculate sensitivities from cost and lam_x
    std::vector<MX> vv = nom;
    vv.insert(vv.end(), {aseed[CONIC_COST], -aseed[CONIC_LAM_X], 0});
    vv = rev_res(vv);
    std::vector<MX> adj0 = vv;

    // Solve to get beta_x, beta_a
    MX v = MX::solve(H.T(), vertcat(aseed[CONIC_X] + adj0.at(0), aseed[CONIC_LAM_A] + adj0.at(1)),
                     sens_linsol_, sens_linsol_options_);
    std::vector<MX> v_split = vertsplit(v, {0, nx_, nx_+na_});
    const MX& beta_x = v_split.at(0), &beta_a = v_split.at(1);

    // Calculate sensitivities in the problem data
    vv = nom;
    vv.insert(vv.end(), {0, (1-lbIx-ubIx)*beta_x, (lbIa+ubIa)*beta_a});
    vv = rev_res(vv);

    // Reverse sensitivities
    std::vector<MX> asens(CONIC_NUM_IN);
    for (casadi_int i=0; i<CONIC_NUM_IN; ++i) {
      asens[i] = MX(repmat(Sparsity(arg[i].size()), 1, nadj));
    }
    asens[CONIC_H] = adj0.at(2) - vv.at(2);
    asens[CONIC_G] = adj0.at(3) - vv.at(3);
    asens[CONIC_A] = adj0.at(4) - vv.at(4);
    asens[CONIC_LBX] = if_else(lbIx, beta_x, 0);
    asens[CONIC_UBX] = if_else(ubIx, beta_x, 0);
    asens[CONIC_LBA] = if_else(lbIa, beta_a, 0);
    asens[CONIC_UBA] = if_else(ubIa, beta_a, 0);

    // Gather return values
    arg.insert(arg.end(), res.begin(), res.end());
    arg.insert(arg.end(), aseed.begin(), aseed.end());

    Dict options = opts;
    options["allow_duplicate_io_names"] = true;

    return Function(name, arg, asens, inames, onames, options);
  }

  Sparsity Conic::sdp_blocks(std::vector<casadi_int>& p, std::vector<casadi_int>& r) const {
    Sparsity qsum = reshape(sum2(Q_), np_, np_);

    // Block detection
    Sparsity aggregate = qsum+P_;
    aggregate.scc(p, r);
    return aggregate;
  }

  bool Conic::sdp_is_socp() const {
    std::vector<casadi_int> p, r;
    Sparsity aggregate = sdp_blocks(p, r);
    casadi_int nb = r.size()-1;

    if (p!=range(p.size())) return false;

    const casadi_int* row = aggregate.row();
    const casadi_int* colind = aggregate.colind();

    // Check fishbone-structure
    for (casadi_int i=0;i<nb;++i) {
      casadi_int block_size = r[i+1]-r[i];
      // number of nonzeros in column r[i+1]-1
      casadi_int nz = colind[r[i+1]]-colind[r[i+1]-1];
      // Last column of block should be dense
      if (nz!=block_size) return false;
      for (casadi_int k=0;k<block_size-1;++k) {
        if (colind[r[i]+k+1]==colind[r[i]+k]) return false;
        if (*(row++)!=k+r[i]) return false;
        if (*(row++)!=r[i]+block_size-1) return false;
      }

      for (casadi_int k=0;k<block_size;++k)
        if (*(row++)!=k+r[i]) return false;
    }
    return true;
  }

  void Conic::sdp_to_socp_init(SDPToSOCPMem& mem) const {
    casadi_assert(sdp_is_socp(), "Pattern not recognised");

    std::vector<casadi_int> p;
    sdp_blocks(p, mem.r);
    casadi_int nb = mem.r.size()-1;

    /**
      general soc constraints:
      ||Ax + b ||_2 <= c'x + d

      Need to represent as
      X'X <= Z'Z

      with X and Z helper variables and
      Ax  + b = X
      c'x + d = Z

      [A;c'] x - [X;Z] = [b;d]

      we look for the vertical concatenation of these constraints for all blocks:

      Q(map_Q) [x;X1;Z1;X2;Z2;...] = P.nz(map_P)

    */

    /*

    Aggregate pattern:

    x (x)
     x(x)
    xx(x)
       x (x)
        x(x)
       xx(x)

    We are interested in the parts in parenthesis (target).

    Find out which rows in Q correspond to those targets
    */

    // Lookup vector for target start and end
    std::vector<casadi_int> target_start(nb), target_stop(nb);
    for (casadi_int i=0;i<nb;++i) {
      target_start[i] = (mem.r[i+1]-1)*np_+mem.r[i];
      target_stop[i] = target_start[i]+mem.r[i+1]-mem.r[i];
    }

    // Collect the nonzero indices in Q that that correspond to the target area
    std::vector<casadi_int> q_nz;
    // Triplet form for map_Q sparsity
    std::vector<casadi_int> q_row, q_col;

    // Loop over Q's columns (decision variables)
    for (casadi_int j=0; j<Q_.size2(); ++j) {
      casadi_int block_index = 0;
      // Loop over Q's rows
      for (casadi_int k=Q_.colind(j); k<Q_.colind(j+1); ++k) {
        casadi_int i = Q_.row(k);

        // Increment block_index if i runs ahead
        while (i>target_stop[block_index] && block_index<nb-1) block_index++;

        if (i>=target_start[block_index] && i<target_stop[block_index]) {
          // Got a nonzero in the target region
          q_nz.push_back(k);
          q_row.push_back(mem.r[block_index]+i-target_start[block_index]);
          q_col.push_back(j);
        }
      }
    }

    mem.map_Q = IM::triplet(q_row, q_col, q_nz, mem.r[nb], nx_);

    // Add the [X1;Z1;X2;Z2;...] part
    mem.map_Q = horzcat(mem.map_Q, -IM::eye(mem.r[nb])).T();

    // Get maximum nonzero count of any column
    casadi_int max_nnz = 0;
    for (casadi_int i=0;i<mem.map_Q.size2();++i) {
      max_nnz = std::max(max_nnz, mem.map_Q.colind(i+1)-mem.map_Q.colind(i));
    }

    // ind/val size needs to cover max nonzero count
    mem.indval_size = std::max(nx_, max_nnz);

    // Collect the indices for the P target area
    mem.map_P.resize(mem.r[nb], -1);
    for (casadi_int i=0;i<nb;++i) {
      for (casadi_int k=P_.colind(mem.r[i+1]-1); k<P_.colind(mem.r[i+1]); ++k) {
        casadi_int r = P_.row(k);
        mem.map_P[r] = k;
      }
    }

    // ind/val size needs to cover blocksize
    for (casadi_int i=0;i<nb;++i)
      mem.indval_size = std::max(mem.indval_size, mem.r[i+1]-mem.r[i]);

    // Get the transpose and mapping
    mem.AT = A_.transpose(mem.A_mapping);

    sdp_to_socp_check_init(mem);
  }
  /// \endcond

  // Nonzeros of columns c1 and c2, paired by row (-1: structural zero)
  static void column_pairs(const Sparsity& sp, casadi_int c1, casadi_int c2,
      std::vector<casadi_int>& pairs) {
    const casadi_int *colind = sp.colind(), *row = sp.row();
    casadi_int k1 = colind[c1], k2 = colind[c2];
    while (k1<colind[c1+1] || k2<colind[c2+1]) {
      casadi_int r1 = k1<colind[c1+1] ? row[k1] : sp.size1();
      casadi_int r2 = k2<colind[c2+1] ? row[k2] : sp.size1();
      pairs.push_back(r1<=r2 ? k1++ : -1);
      pairs.push_back(r2<=r1 ? k2++ : -1);
    }
  }

  /// \cond INTERNAL
  void Conic::sdp_to_socp_check_init(SDPToSOCPMem& mem) const {
    // One column per entry of the psd constraint
    std::vector<casadi_int> mapping;
    Sparsity QT = Q_.transpose(mapping);
    Sparsity PT = reshape(P_, 1, np_*np_);

    mem.chk_Q.clear();
    mem.chk_P.clear();
    casadi_int nb = mem.r.size()-1;
    for (casadi_int b=0; b<nb; ++b) {
      // Each block is soc(X, Z) = [Z I, X; X', Z]
      casadi_int e = mem.r[b+1]-1;
      for (casadi_int i=mem.r[b]; i<e; ++i) {
        // Constant diagonal
        column_pairs(QT, i+i*np_, e+e*np_, mem.chk_Q);
        column_pairs(PT, i+i*np_, e+e*np_, mem.chk_P);
        // Last row == last column
        column_pairs(QT, e+i*np_, i+e*np_, mem.chk_Q);
        column_pairs(PT, e+i*np_, i+e*np_, mem.chk_P);
      }
    }

    // Nonzeros of QT -> nonzeros of Q
    for (casadi_int& k : mem.chk_Q) {
      if (k>=0) k = mapping[k];
    }
  }

  void Conic::sdp_to_socp_check(const SDPToSOCPMem& mem, const double* q, const double* p,
      const std::string& remedy) const {
    casadi_assert(!casadi_socp_pairs_differ(q, mem.chk_Q.size()/2, get_ptr(mem.chk_Q))
      && !casadi_socp_pairs_differ(p, mem.chk_P.size()/2, get_ptr(mem.chk_P)),
      "psd constraint has SOCP sparsity but not SOCP values "
      "(each block must be soc(x, y) = [y*I, x; x', y])." + remedy);
  }

  void Conic::set_socp_prob(casadi_socp_prob<double>& p, SDPToSOCPMem& mem) const {
    sdp_to_socp_init(mem);
    p.n_blocks = mem.r.size()-1;
    p.r = get_ptr(mem.r);
    p.n_lifted = mem.r.back();
    p.nx = nx_;
    p.mq_colind = mem.map_Q.colind();
    p.mq_row = mem.map_Q.row();
    p.mq_data = mem.map_Q.ptr();
    p.map_P = get_ptr(mem.map_P);
    p.n_chk_q = mem.chk_Q.size()/2;
    p.n_chk_p = mem.chk_P.size()/2;
    p.chk_q = get_ptr(mem.chk_Q);
    p.chk_p = get_ptr(mem.chk_P);
    casadi_socp_setup(&p);
  }

  void Conic::set_socp_prob(CodeGenerator& g, const SDPToSOCPMem& mem) const {
    g.local("socp_p", "struct casadi_socp_prob");
    g << "socp_p.n_blocks = " << mem.r.size()-1 << ";\n";
    g << "socp_p.n_lifted = " << mem.r.back() << ";\n";
    g << "socp_p.nx = " << nx_ << ";\n";
    g << "socp_p.r = " << g.constant(mem.r) << ";\n";
    g << "socp_p.mq_colind = " << g.constant(mem.map_Q.sparsity().get_colind()) << ";\n";
    g << "socp_p.mq_row = " << g.constant(mem.map_Q.sparsity().get_row()) << ";\n";
    g << "socp_p.mq_data = " << g.constant(mem.map_Q.nonzeros()) << ";\n";
    g << "socp_p.map_P = " << g.constant(mem.map_P) << ";\n";
    g << "socp_p.n_chk_q = " << mem.chk_Q.size()/2 << ";\n";
    g << "socp_p.n_chk_p = " << mem.chk_P.size()/2 << ";\n";
    g << "socp_p.chk_q = " << (mem.chk_Q.empty() ? "0" : g.constant(mem.chk_Q)) << ";\n";
    g << "socp_p.chk_p = " << (mem.chk_P.empty() ? "0" : g.constant(mem.chk_P)) << ";\n";
    g << "casadi_socp_setup(&socp_p);\n";
  }

  void Conic::sdp_svec_init(SDPSvecMem& mem) const {
    // Independent blocks
    std::vector<casadi_int> p, r;
    sdp_blocks(p, r);
    std::vector<casadi_int> pinv = invert_permutation(p);
    casadi_int nb = r.size()-1;

    // Lower triangle of the permuted blocks: the nonzeros are in svec order
    std::vector<Sparsity> blocks;
    mem.r.assign(1, 0);
    for (casadi_int b=0; b<nb; ++b) {
      blocks.push_back(Sparsity::lower(r[b+1]-r[b]));
      mem.r.push_back(mem.r.back() + blocks.back().nnz());
    }
    Sparsity L = diagcat(blocks);

    // Off-diagonals: svec scales by sqrt(2), averaged over both triangles
    mem.scale.resize(L.nnz());
    for (casadi_int j=0; j<np_; ++j) {
      for (casadi_int k=L.colind(j); k<L.colind(j+1); ++k) {
        mem.scale[k] = L.row(k)==j ? 1 : 1/sqrt(2.0);
      }
    }

    // F
    std::vector<casadi_int> row, col;
    for (casadi_int j=0; j<nx_; ++j) {
      for (casadi_int k=Q_.colind(j); k<Q_.colind(j+1); ++k) {
        casadi_int rr = pinv[Q_.row(k) % np_], cc = pinv[Q_.row(k) / np_];
        row.push_back(L.get_nz(std::max(rr, cc), std::min(rr, cc)));
        col.push_back(j);
      }
    }
    mem.F = Sparsity::triplet(L.nnz(), nx_, row, col, mem.map_Q, true);

    // g
    mem.map_P.resize(P_.nnz());
    for (casadi_int j=0; j<np_; ++j) {
      for (casadi_int k=P_.colind(j); k<P_.colind(j+1); ++k) {
        casadi_int rr = pinv[P_.row(k)], cc = pinv[j];
        mem.map_P[k] = L.get_nz(std::max(rr, cc), std::min(rr, cc));
      }
    }
  }

  Dict Conic::get_stats(void* mem) const {
    Dict stats = FunctionInternal::get_stats(mem);
    auto *m = static_cast<ConicMemory*>(mem);

    stats["success"] = m->d_qp.success;
    stats["unified_return_status"] = string_from_UnifiedReturnStatus(m->d_qp.unified_return_status);
    stats["iter_count"] = m->d_qp.iter_count;
    return stats;
  }

  void Conic::serialize(SerializingStream &s, const SDPToSOCPMem& m) const {
    s.pack("Conic::SDPToSOCPMem::r", m.r);
    s.pack("Conic::SDPToSOCPMem::AT", m.AT);
    s.pack("Conic::SDPToSOCPMem::A_mapping", m.A_mapping);
    s.pack("Conic::SDPToSOCPMem::map_Q", m.map_Q);
    s.pack("Conic::SDPToSOCPMem::map_P", m.map_P);
    s.pack("Conic::SDPToSOCPMem::indval_size", m.indval_size);
  }
  void Conic::deserialize(DeserializingStream &s, SDPToSOCPMem& m) {
    s.unpack("Conic::SDPToSOCPMem::r", m.r);
    s.unpack("Conic::SDPToSOCPMem::AT", m.AT);
    s.unpack("Conic::SDPToSOCPMem::A_mapping", m.A_mapping);
    s.unpack("Conic::SDPToSOCPMem::map_Q", m.map_Q);
    s.unpack("Conic::SDPToSOCPMem::map_P", m.map_P);
    s.unpack("Conic::SDPToSOCPMem::indval_size", m.indval_size);
    sdp_to_socp_check_init(m);
  }

  void Conic::serialize_body(SerializingStream &s) const {
    FunctionInternal::serialize_body(s);

    s.version("Conic", 6);
    s.pack("Conic::discrete", discrete_);
    s.pack("Conic::equality", equality_);
    s.pack("Conic::print_problem", print_problem_);
    s.pack("Conic::solver_version_check", solver_version_check_);
    s.pack("Conic::sens_min_lam", sens_min_lam_);
    s.pack("Conic::sens_linsol", sens_linsol_);
    s.pack("Conic::sens_linsol_options", sens_linsol_options_);
    s.pack("Conic::sens_force_equality", sens_force_equality_);

    s.pack("Conic::H", H_);
    s.pack("Conic::A", A_);
    s.pack("Conic::Q", Q_);
    s.pack("Conic::P", P_);
    s.pack("Conic::nx", nx_);
    s.pack("Conic::na", na_);
    s.pack("Conic::np", np_);
  }

  void Conic::serialize_type(SerializingStream &s) const {
    FunctionInternal::serialize_type(s);
    PluginInterface<Conic>::serialize_type(s);
  }

  ProtoFunction* Conic::deserialize(DeserializingStream& s) {
    return PluginInterface<Conic>::deserialize(s);
  }

  Conic::Conic(DeserializingStream & s) : FunctionInternal(s) {
    int version = s.version("Conic", 1, 6);
    s.unpack("Conic::discrete", discrete_);
    if (version>=3) {
      s.unpack("Conic::equality", equality_);
    }
    s.unpack("Conic::print_problem", print_problem_);
    if (version>=4) {
      s.unpack("Conic::solver_version_check", solver_version_check_);
    } else {
      solver_version_check_ = true;
    }
    if (version>=5) {
      s.unpack("Conic::sens_min_lam", sens_min_lam_);
      s.unpack("Conic::sens_linsol", sens_linsol_);
      s.unpack("Conic::sens_linsol_options", sens_linsol_options_);
    } else {
      sens_min_lam_ = 0;
      sens_linsol_ = "qr";
    }
    if (version>=6) {
      s.unpack("Conic::sens_force_equality", sens_force_equality_);
    } else {
      sens_force_equality_ = false;
    }
    if (version==1) {
      s.unpack("Conic::error_on_fail", error_on_fail_);
    }

    s.unpack("Conic::H", H_);
    s.unpack("Conic::A", A_);
    set_qp_prob();
    s.unpack("Conic::Q", Q_);
    s.unpack("Conic::P", P_);
    s.unpack("Conic::nx", nx_);
    s.unpack("Conic::na", na_);
    s.unpack("Conic::np", np_);
  }

  void Conic::set_qp_prob() {
    p_qp_.sp_a = A_;
    p_qp_.sp_h = H_;
    casadi_qp_setup(&p_qp_);
  }

  void Conic::qp_codegen_body(CodeGenerator& g) const {
    g.add_auxiliary(CodeGenerator::AUX_QP);
    g.local("d_qp", "struct casadi_qp_data");
    g.local("p_qp", "struct casadi_qp_prob");

    g << "d_qp.prob = &p_qp;\n";
    g << "p_qp.sp_a = " << g.sparsity(A_) << ";\n";
    g << "p_qp.sp_h = " << g.sparsity(H_) << ";\n";
    g << "casadi_qp_setup(&p_qp);\n";
    g << "casadi_qp_set_work(&d_qp, &arg, &res, &iw, &w);\n";


    g << "d_qp.h = arg[" << CONIC_H << "];\n";
    g << "d_qp.g = arg[" << CONIC_G << "];\n";
    g << "d_qp.a = arg[" << CONIC_A << "];\n";
    g << "d_qp.lbx = arg[" << CONIC_LBX << "];\n";
    g << "d_qp.ubx = arg[" << CONIC_UBX << "];\n";
    g << "d_qp.lba = arg[" << CONIC_LBA << "];\n";
    g << "d_qp.uba = arg[" << CONIC_UBA << "];\n";
    g << "d_qp.x0 = arg[" << CONIC_X0 << "];\n";
    g << "d_qp.lam_x0 = arg[" << CONIC_LAM_X0 << "];\n";
    g << "d_qp.lam_a0 = arg[" << CONIC_LAM_A0 << "];\n";

    g << "d_qp.f = res[" << CONIC_COST << "];\n";
    g << "d_qp.x = res[" << CONIC_X << "];\n";
    g << "d_qp.lam_x = res[" << CONIC_LAM_X << "];\n";
    g << "d_qp.lam_a = res[" << CONIC_LAM_A << "];\n";
  }
  /// \endcond

} // namespace casadi
