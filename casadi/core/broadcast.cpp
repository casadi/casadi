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


#include "broadcast.hpp"
#include "sum.hpp"
#include "casadi_misc.hpp"
#include "serializing_stream.hpp"

/// \cond INTERNAL
namespace casadi {

  Broadcast::Broadcast(const MX& y, const Sparsity& sp, casadi_int n, casadi_int m)
      : n_(n), m_(m) {
    set_dep(y);
    set_sparsity(sp);
    init();
  }

  void Broadcast::init() {
    // Not for the adjoints of sum1 and sum2
    if (dep(0).size1()==1 && m_==1) return;
    if (dep(0).size2()==1 && n_==1) return;
    if (!dep(0).sparsity().is_scalar()) {
      sp_blocks_ = Sum::block_pattern(sparsity(), dep(0).sparsity(), n_, m_);
    }
  }

  MX Broadcast::create(const MX& y, const Sparsity& sp, casadi_int n, casadi_int m) {
    if (y.nnz()==0 || sp.nnz()==0) return MX(sp.size());
    if (n==1 && m==1) return project(y, sp);
    Sparsity sp_y = Sum::block_sum(sp, n, m);
    MX r = MX::create(new Broadcast(project(y, sp_y), sp, n, m));
    return y.is_constant() ? Sum::fold(r, project(static_cast<DM>(y), sp_y)) : r;
  }

  std::string Broadcast::disp(const std::vector<std::string>& arg) const {
    return "repmat(" + arg.at(0) + ", " + str(n_) + ", " + str(m_) + ")";
  }

  template<typename T>
  int Broadcast::eval_gen(const T** arg, T** res, casadi_int* iw, T* w) const {
    if (dep(0).sparsity().is_scalar()) {
      casadi_fill(res[0], nnz(), arg[0][0]);
    } else if (!sp_blocks_.is_null()) {
      casadi_repmat_blocks(arg[0], dep(0).sparsity(), res[0], sp_blocks_);
    } else {
      casadi_repmat(arg[0], dep(0).sparsity(), res[0], sparsity(), n_, m_, w);
    }
    return 0;
  }

  int Broadcast::eval(const double** arg, double** res, casadi_int* iw, double* w) const {
    return eval_gen<double>(arg, res, iw, w);
  }

  int Broadcast::eval_sx(const SXElem** arg, SXElem** res, casadi_int* iw, SXElem* w) const {
    return eval_gen<SXElem>(arg, res, iw, w);
  }

  void Broadcast::eval_mx(const std::vector<MX>& arg, std::vector<MX>& res,
      const std::vector<bool>& unique) const {
    res[0] = create(arg[0], sparsity(), n_, m_);
  }

  int Broadcast::sp_forward(const bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const {
    // Tiling only copies
    return eval_gen<bvec_t>(arg, res, iw, w);
  }

  int Broadcast::sp_reverse(bvec_t** arg, bvec_t** res, casadi_int* iw, bvec_t* w) const {
    Sum::sp_reduce(res[0], sparsity(), arg[0], dep(0).sparsity(), w);
    std::fill_n(res[0], nnz(), 0);
    return 0;
  }

  void Broadcast::ad_forward(const std::vector<std::vector<MX> >& fseed,
                             std::vector<std::vector<MX> >& fsens) const {
    for (casadi_int d=0; d<fsens.size(); ++d) {
      fsens[d][0] = create(fseed[d][0], sparsity(), n_, m_);
    }
  }

  void Broadcast::ad_reverse(const std::vector<std::vector<MX> >& aseed,
                             std::vector<std::vector<MX> >& asens) const {
    for (casadi_int d=0; d<asens.size(); ++d) {
      asens[d][0] += project(aseed[d][0], sparsity())->get_repsum(n_, m_);
    }
  }

  size_t Broadcast::sz_w() const {
    return dep(0).size1();
  }

  void Broadcast::generate(CodeGenerator& g,
                           const std::vector<casadi_int>& arg,
                           const std::vector<casadi_int>& res,
                           const std::vector<bool>& arg_is_ref,
                           std::vector<bool>& res_is_ref) const {
    std::string y = g.work(arg[0], dep(0).nnz(), arg_is_ref[0]);
    std::string x = g.work(res[0], nnz(), false);
    if (dep(0).sparsity().is_scalar()) {
      g << g.fill(x, nnz(), y + "[0]") << "\n";
    } else if (!sp_blocks_.is_null()) {
      g.add_auxiliary(CodeGenerator::AUX_REPMAT_BLOCKS);
      g << "casadi_repmat_blocks(" << y << ", " << g.sparsity(dep(0).sparsity(), false) << ", "
        << x << ", " << g.sparsity(sp_blocks_) << ");\n";
    } else {
      g.add_auxiliary(CodeGenerator::AUX_REPMAT);
      g << "casadi_repmat(" << y << ", " << g.sparsity(dep(0).sparsity(), false) << ", "
        << x << ", " << g.sparsity(sparsity(), false) << ", " << n_ << ", " << m_ << ", w);\n";
    }
  }

  void Broadcast::serialize_body(SerializingStream& s) const {
    MXNode::serialize_body(s);
    s.pack("Broadcast::n", n_);
    s.pack("Broadcast::m", m_);
  }

  Broadcast::Broadcast(DeserializingStream& s) : MXNode(s) {
    s.unpack("Broadcast::n", n_);
    s.unpack("Broadcast::m", m_);
    init();
  }

} // namespace casadi
/// \endcond
