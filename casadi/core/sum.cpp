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


#include "sum.hpp"
#include "broadcast.hpp"
#include "casadi_misc.hpp"
#include "serializing_stream.hpp"

/// \cond INTERNAL
namespace casadi {

  Sparsity Sum::block_sum(const Sparsity& sp, casadi_int n, casadi_int m) {
    casadi_int br = sp.size1()/n, bc = sp.size2()/m;
    if (br==1 && bc==1) return sp.nnz() ? Sparsity::dense(1, 1) : Sparsity(1, 1);
    if (br==1 && m==1) return Sparsity::sum1(sp);
    if (n==1 && bc==1) return Sparsity::sum2(sp);
    std::vector<casadi_int> row = sp.get_row(), col = sp.get_col();
    for (auto&& e : row) e %= br;
    for (auto&& e : col) e %= bc;
    return Sparsity::triplet(br, bc, row, col);
  }

  Sparsity Sum::block_pattern(const Sparsity& sp, const Sparsity& sp_b,
      casadi_int n, casadi_int m) {
    // sp lies within kron(r, sp_b): a full count means r is dense
    if (sp.nnz()==n*m*sp_b.nnz()) return Sparsity();
    casadi_int br = sp.size1()/n, bc = sp.size2()/m;
    std::vector<casadi_int> row = sp.get_row(), col = sp.get_col();
    for (auto&& e : row) e /= br;
    for (auto&& e : col) e /= bc;
    Sparsity r = Sparsity::triplet(n, m, row, col);
    // Equal to kron(r, sp_b) when the counts match
    if (r.is_dense() || r.nnz()*sp_b.nnz()!=sp.nnz()) return Sparsity();
    return r;
  }

  void Sum::sp_reduce(const bvec_t* x, const Sparsity& sp, bvec_t* y, const Sparsity& sp_y,
      bvec_t* w) {
    const casadi_int *colind = sp.colind(), *row = sp.row();
    const casadi_int *colind_y = sp_y.colind(), *row_y = sp_y.row();
    casadi_int br = sp_y.size1(), bc = sp_y.size2(), ncol = sp.size2();
    bool tall = sp.size1()>br;
    bvec_t w1;
    if (br==1) w = &w1;
    for (casadi_int jc=0; jc<bc; ++jc) {
      for (casadi_int k=colind_y[jc]; k<colind_y[jc+1]; ++k) w[row_y[k]] = 0;
      for (casadi_int j=jc; j<ncol; j+=bc) {
        for (casadi_int k=colind[j]; k<colind[j+1]; ++k) w[tall ? row[k] % br : row[k]] |= x[k];
      }
      for (casadi_int k=colind_y[jc]; k<colind_y[jc+1]; ++k) y[k] |= w[row_y[k]];
    }
  }

  // OR the block sum y (pattern sp_y) into the nonzeros of x (pattern sp) it covers
  static void sp_spread(const bvec_t* y, const Sparsity& sp_y, bvec_t* x, const Sparsity& sp,
      bvec_t* w) {
    const casadi_int *colind = sp.colind(), *row = sp.row();
    const casadi_int *colind_y = sp_y.colind(), *row_y = sp_y.row();
    casadi_int br = sp_y.size1(), bc = sp_y.size2(), ncol = sp.size2();
    bool tall = sp.size1()>br;
    bvec_t w1;
    if (br==1) w = &w1;
    for (casadi_int jc=0; jc<bc; ++jc) {
      for (casadi_int k=colind_y[jc]; k<colind_y[jc+1]; ++k) w[row_y[k]] = y[k];
      for (casadi_int j=jc; j<ncol; j+=bc) {
        for (casadi_int k=colind[j]; k<colind[j+1]; ++k) x[k] |= w[tall ? row[k] % br : row[k]];
      }
    }
  }

  MX Sum::fold(const MX& e, const DM& x) {
    DM r = DM::zeros(e.sparsity());
    std::vector<double> w(e->sz_w());
    const double* arg = x.ptr();
    double* res = r.ptr();
    e->eval(&arg, &res, nullptr, get_ptr(w));
    return r;
  }

  Sum::Sum(const MX& x, casadi_int n, casadi_int m) : n_(n), m_(m) {
    set_dep(x);
    set_sparsity(block_sum(x.sparsity(), n, m));
    init();
  }

  void Sum::init() {
    if (sparsity().is_scalar()) {
      if (!dep(0).is_vector()) sp_sum2_ = Sparsity::sum2(dep(0).sparsity());
    } else if ((size1()!=1 || m_!=1) && (size2()!=1 || n_!=1)) {
      // sum1 and sum2 have their own sweeps
      sp_blocks_ = block_pattern(dep(0).sparsity(), sparsity(), n_, m_);
    }
  }

  MX Sum::create(const MX& x, casadi_int n, casadi_int m) {
    casadi_assert(n>0 && x.size1() % n==0,
      "repsum: x.size1() (" + str(x.size1()) + ") must be a multiple of n (" + str(n) + ")");
    casadi_assert(m>0 && x.size2() % m==0,
      "repsum: x.size2() (" + str(x.size2()) + ") must be a multiple of m (" + str(m) + ")");
    if (n==1 && m==1) return x;
    if (x.nnz()==0) return MX(x.size1()/n, x.size2()/m);
    MX r = MX::create(new Sum(x, n, m));
    return x.is_constant() ? fold(r, static_cast<DM>(x)) : r;
  }

  std::string Sum::disp(const std::vector<std::string>& arg) const {
    if (sparsity().is_scalar()) return "sum(" + arg.at(0) + ")";
    if (size1()==1 && m_==1) return "sum1(" + arg.at(0) + ")";
    if (size2()==1 && n_==1) return "sum2(" + arg.at(0) + ")";
    return "repsum(" + arg.at(0) + ", " + str(n_) + ", " + str(m_) + ")";
  }

  template<typename T>
  int Sum::eval_gen(const T** arg, T** res, casadi_int* iw, T* w) const {
    if (sparsity().is_scalar() && dep(0).is_vector()) {
      res[0][0] = casadi_sum(arg[0], dep(0).nnz());
    } else if (sparsity().is_scalar()) {
      res[0][0] = casadi_sum12(arg[0], dep(0).sparsity(), sp_sum2_, w);
    } else if (size1()==1 && m_==1) {
      casadi_sum1(arg[0], dep(0).sparsity(), res[0]);
    } else if (!sp_blocks_.is_null()) {
      casadi_repsum_blocks(arg[0], sp_blocks_, res[0], sparsity());
    } else {
      casadi_repsum(arg[0], dep(0).sparsity(), res[0], sparsity(), n_, m_, w);
    }
    return 0;
  }

  int Sum::eval(const double** arg, double** res, casadi_int* iw, double* w) const {
    return eval_gen<double>(arg, res, iw, w);
  }

  int Sum::eval_sx(const SXElem** arg, SXElem** res, casadi_int* iw, SXElem* w) const {
    return eval_gen<SXElem>(arg, res, iw, w);
  }

  void Sum::eval_mx(const std::vector<MX>& arg, std::vector<MX>& res,
      const std::vector<bool>& unique) const {
    res[0] = arg[0]->get_repsum(n_, m_);
  }

  int Sum::sp_forward(const bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const {
    std::fill_n(res[0], nnz(), 0);
    sp_reduce(arg[0], dep(0).sparsity(), res[0], sparsity(), w);
    return 0;
  }

  int Sum::sp_reverse(bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const {
    sp_spread(res[0], sparsity(), arg[0], dep(0).sparsity(), w);
    std::fill_n(res[0], nnz(), 0);
    return 0;
  }

  void Sum::ad_forward(const std::vector<std::vector<MX> >& fseed,
                       std::vector<std::vector<MX> >& fsens) const {
    for (casadi_int d=0; d<fsens.size(); ++d) {
      fsens[d][0] = fseed[d][0]->get_repsum(n_, m_);
    }
  }

  void Sum::ad_reverse(const std::vector<std::vector<MX> >& aseed,
                       std::vector<std::vector<MX> >& asens) const {
    for (casadi_int d=0; d<asens.size(); ++d) {
      asens[d][0] += Broadcast::create(aseed[d][0], dep(0).sparsity(), n_, m_);
    }
  }

  size_t Sum::sz_w() const {
    // casadi_sum12 sums over a dense column, casadi_repsum over a block column
    if (sparsity().is_scalar()) return dep(0).is_vector() ? 0 : dep(0).size1();
    return size1()==1 && m_==1 ? 0 : size1();
  }

  MX Sum::get_repsum(casadi_int n, casadi_int m) const {
    if (n==1 && m==1) return shared_from_this<MX>();
    if (size1() % n || size2() % m) return MXNode::get_repsum(n, m);
    return create(dep(0), n_*n, m_*m);
  }

  void Sum::generate(CodeGenerator& g,
                     const std::vector<casadi_int>& arg,
                     const std::vector<casadi_int>& res,
                     const std::vector<bool>& arg_is_ref,
                     std::vector<bool>& res_is_ref) const {
    std::string x = g.work(arg[0], dep(0).nnz(), arg_is_ref[0]);
    if (sparsity().is_scalar() && dep(0).is_vector()) {
      g.add_auxiliary(CodeGenerator::AUX_SUM);
      g << g.workel(res[0]) << " = casadi_sum(" << x << ", " << dep(0).nnz() << ");\n";
      return;
    }
    if (!sp_blocks_.is_null()) {
      g.add_auxiliary(CodeGenerator::AUX_REPSUM_BLOCKS);
      g << "casadi_repsum_blocks(" << x << ", " << g.sparsity(sp_blocks_) << ", "
        << g.work(res[0], nnz(), false) << ", " << g.sparsity(sparsity(), false) << ");\n";
      return;
    }
    // Compact dense sparsity keeps dense patterns out of the generated code
    std::string sp_x = g.sparsity(dep(0).sparsity(), false);
    if (sparsity().is_scalar()) {
      g.add_auxiliary(CodeGenerator::AUX_SUM12);
      g << g.workel(res[0]) << " = casadi_sum12(" << x << ", " << sp_x << ", "
        << g.sparsity(sp_sum2_, false) << ", w);\n";
    } else if (size1()==1 && m_==1) {
      g.add_auxiliary(CodeGenerator::AUX_SUM1);
      g << "casadi_sum1(" << x << ", " << sp_x << ", " << g.work(res[0], nnz(), false) << ");\n";
    } else {
      g.add_auxiliary(CodeGenerator::AUX_REPSUM);
      g << "casadi_repsum(" << x << ", " << sp_x << ", " << g.work(res[0], nnz(), false) << ", "
        << g.sparsity(sparsity(), false) << ", " << n_ << ", " << m_ << ", w);\n";
    }
  }

  void Sum::serialize_body(SerializingStream& s) const {
    MXNode::serialize_body(s);
    s.pack("Sum::n", n_);
    s.pack("Sum::m", m_);
  }

  Sum::Sum(DeserializingStream& s) : MXNode(s) {
    s.unpack("Sum::n", n_);
    s.unpack("Sum::m", m_);
    init();
  }

  Sum::Sum(DeserializingStream& s, const std::string& n_field) : MXNode(s), n_(1) {
    s.unpack(n_field, m_);
    init();
  }

  void HorzRepsum::serialize_type(SerializingStream& s) const {
    s.pack("MXNode::op", static_cast<int>(OP_HORZREPSUM));
  }

  void HorzRepsum::serialize_body(SerializingStream& s) const {
    MXNode::serialize_body(s);
    s.pack("HorzRepsum::n", m_);
  }

} // namespace casadi
/// \endcond
