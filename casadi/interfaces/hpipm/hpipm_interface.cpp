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

#include "hpipm_interface.hpp"
#include <numeric>
#include <algorithm>
#include <cstring>

#include <hpipm_runtime_str.h>

namespace casadi {

  extern "C"
  int CASADI_CONIC_HPIPM_EXPORT
  casadi_register_conic_hpipm(Conic::Plugin* plugin) {
    plugin->creator = HpipmInterface::creator;
    plugin->name = "hpipm";
    plugin->doc = HpipmInterface::meta_doc.c_str();
    plugin->version = CASADI_VERSION;
    plugin->options = &HpipmInterface::options_;
    plugin->exposed.handles_slacks = true;
    return 0;
  }

  extern "C"
  void CASADI_CONIC_HPIPM_EXPORT casadi_load_conic_hpipm() {
    Conic::registerPlugin(casadi_register_conic_hpipm);
  }

  HpipmInterface::HpipmInterface(const std::string& name,
                                     const std::map<std::string, Sparsity>& st)
    : Conic(name, st) {
  }

  HpipmInterface::~HpipmInterface() {
    clear_mem();
  }

  const Options HpipmInterface::options_
  = {{&Conic::options_},
     {{"N",
       {OT_INT,
        "OCP horizon"}},
      {"nx",
       {OT_INTVECTOR,
        "Number of states, length N+1"}},
      {"nu",
       {OT_INTVECTOR,
        "Number of controls, length N"}},
      {"ng",
       {OT_INTVECTOR,
        "Number of non-dynamic constraints, length N+1"}},
      {"inf",
       {OT_DOUBLE,
        "Replace infinities by this amount [default: 1e8]"}},
      {"hpipm",
       {OT_DICT,
        "Options to be passed to hpipm"}}}
  };

  void HpipmInterface::init(const Dict& opts) {
    Conic::init(opts);

    hpipm_mode mode = ROBUST;
    casadi_int struct_cnt=0;

    d_ocp_qp_ipm_arg_set_default(mode, &hpipm_options_);

    inf_ = 1e8;

    // Read options
    for (auto&& op : opts) {
      if (op.first=="N") {
        N_ = op.second;
        struct_cnt++;
      } else if (op.first=="nx") {
        nxs_ = op.second;
        struct_cnt++;
      } else if (op.first=="nu") {
        nus_ = op.second;
        struct_cnt++;
      } else if (op.first=="ng") {
        ngs_ = op.second;
        struct_cnt++;
      } else if (op.first=="inf") {
        inf_ = op.second;
      } else if (op.first=="hpipm") {
        Dict hopts = op.second;
        auto it = hopts.find("mode");
        if (it!=hopts.end()) {
          if (it->second=="speed_abs") {
            mode = SPEED_ABS;
          } else if (it->second=="speed") {
            mode = SPEED;
          } else if (it->second=="balance") {
            mode = BALANCE;
          } else if (it->second=="robust") {
            mode = ROBUST;
          } else {
            casadi_error("Unknown mode. Choose from speed_abs, speedm balance, robust.");
          }
        }

        d_ocp_qp_ipm_arg_set_default(mode, &hpipm_options_);

        for (auto&& op : hopts) {
          if (op.first=="mu0") {
            hpipm_options_.mu0 = op.second;
          } else if (op.first=="alpha_min") {
            hpipm_options_.alpha_min = op.second;
          } else if (op.first=="res_g_max") {
            hpipm_options_.res_g_max = op.second;
          } else if (op.first=="res_b_max") {
            hpipm_options_.res_b_max = op.second;
          } else if (op.first=="res_d_max") {
            hpipm_options_.res_d_max = op.second;
          } else if (op.first=="res_m_max") {
            hpipm_options_.res_m_max = op.second;
          } else if (op.first=="iter_max") {
            hpipm_options_.iter_max = op.second;
          } else if (op.first=="stat_max") {
            hpipm_options_.stat_max = op.second;
          } else if (op.first=="pred_corr") {
            hpipm_options_.pred_corr = op.second;
          } else if (op.first=="cond_pred_corr") {
            hpipm_options_.cond_pred_corr = op.second;
          } else if (op.first=="itref_pred_max") {
            hpipm_options_.itref_pred_max = op.second;
          } else if (op.first=="itref_corr_max") {
            hpipm_options_.itref_corr_max = op.second;
          } else if (op.first=="reg_prim") {
            hpipm_options_.reg_prim = op.second;
          } else if (op.first=="lq_fact") {
            hpipm_options_.lq_fact = op.second;
          } else if (op.first=="lam_min") {
            hpipm_options_.lam_min = op.second;
          } else if (op.first=="t_min") {
            hpipm_options_.t_min = op.second;
          } else if (op.first=="warm_start") {
            hpipm_options_.warm_start = op.second;
          } else if (op.first=="abs_form") {
            hpipm_options_.abs_form = op.second;
          } else if (op.first=="comp_dual_sol_eq") {
            hpipm_options_.comp_dual_sol_eq = op.second;
          } else if (op.first=="comp_res_exit") {
            hpipm_options_.comp_res_exit = op.second;
          } else if (op.first=="mode") {
            // already covered
          } else {
            casadi_error("Unknown option.");
          }
        }
      }
    }

    bool detect_structure = struct_cnt==0;
    casadi_assert(struct_cnt==0 || struct_cnt==4,
      "You must either set all of N, nx, nu, ng; "
      "or set none at all (automatic detection).");

    const std::vector<int>& nx = nxs_;
    const std::vector<int>& ng = ngs_;
    const std::vector<int>& nu = nus_;

    Sparsity lamg_csp_, lam_ulsp_, lam_uusp_, lam_xlsp_, lam_xusp_, lam_clsp_;

    if (detect_structure) {
      /* General strategy: look for the xk+1 diagonal part in A
      */

      // Find the right-most column for each row in A -> A_skyline
      // Find the second-to-right-most column -> A_skyline2
      // Find the left-most column -> A_bottomline
      Sparsity AT = A_.T();
      std::vector<casadi_int> A_skyline;
      std::vector<casadi_int> A_skyline2;
      std::vector<casadi_int> A_bottomline;

      std::vector<casadi_int> AT_colind = AT.get_colind();
      std::vector<casadi_int> AT_row = AT.get_row();
      for (casadi_int i=0;i<AT.size2();++i) {
        casadi_int pivot = AT.colind()[i+1];
        if (pivot>AT_colind.at(i)) {
          A_bottomline.push_back(AT_row.at(AT_colind.at(i)));
        } else {
          A_bottomline.push_back(-1);
        }
        if (pivot>AT.colind()[i]) {
          A_skyline.push_back(AT.row()[pivot-1]);
          if (pivot>AT.colind()[i]+1) {
            A_skyline2.push_back(AT.row()[pivot-2]);
          } else {
            A_skyline2.push_back(-1);
          }
        } else {
          A_skyline.push_back(-1);
          A_skyline2.push_back(-1);
        }
      }

      /*
      Loop over the right-most columns of A:
      they form the diagonal part due to xk+1 in gap constraints.
      detect when the diagonal pattern is broken -> new stage
      */
      casadi_int pivot = 0; // Current right-most element
      casadi_int start_pivot = pivot; // First right-most element that started the stage
      casadi_int cg = 0; // Counter for non-gap-closing constraints
      for (casadi_int i=0;i<na_;++i) { // Loop over all rows
        bool commit = false; // Set true to jump to the stage
        if (A_skyline[i]>pivot+1) { // Jump to a diagonal in the future
          nus_.push_back(A_skyline[i]-pivot-1); // Size of jump equals number of states
          commit = true;
        } else if (A_skyline[i]==pivot+1) { // Walking the diagonal
          if (A_skyline2[i]<start_pivot) { // Free of below-diagonal entries?
            pivot++;
          } else {
            nus_.push_back(0); // We cannot but conclude that we arrived at a new stage
            commit = true;
          }
        } else { // non-gap-closing constraint detected
          cg++;
        }

        if (commit) {
          nxs_.push_back(pivot-start_pivot+1);
          ngs_.push_back(cg); cg=0;
          start_pivot = A_skyline[i];
          pivot = A_skyline[i];
        }
      }
      nxs_.push_back(pivot-start_pivot+1);

      // Correction for k==0
      nxs_[0] = A_skyline[0];
      nus_[0] = 0;
      ngs_.erase(ngs_.begin());
      casadi_int cN=0;
      for (casadi_int i=na_-1;i>=0;--i) {
        if (A_bottomline[i]<start_pivot) break;
        cN++;
      }
      ngs_.push_back(cg-cN);
      ngs_.push_back(cN);

      N_ = nus_.size();
      if (N_>1) {
        if (nus_[0]==0 && nxs_[1]+nus_[1]==nxs_[0]) {
          nxs_[0] = nxs_[1];
          nus_[0] = nus_[1];
        }
      }
      nus_.push_back(0);
    }
    if (verbose_) {
      casadi_message("Using structure: N " + str(N_) + ", nx " + str(nx) + ", "
        "nu " + str(nu) + ", ng " + str(ng) + ".");
    }

    casadi_assert_dev(nx.size()==N_+1);
    casadi_assert_dev(nu.size()==N_+1);
    casadi_assert_dev(ng.size()==N_+1);

    casadi_assert(nx_ == std::accumulate(nx.begin(), nx.end(), 0) + // NOLINT
      std::accumulate(nu.begin(), nu.end(), 0),
      "sum(nx)+sum(nu) = must equal total size of variables (" + str(nx_) + "). "
      "Structure is: N " + str(N_) + ", nx " + str(nx) + ", "
      "nu " + str(nu) + ", ng " + str(ng) + ".");
    casadi_assert(na_ == std::accumulate(nx.begin()+1, nx.end(), 0) + // NOLINT
      std::accumulate(ng.begin(), ng.end(), 0),
      "sum(nx+1)+sum(ng) = must equal total size of constraints (" + str(na_) + "). "
      "Structure is: N " + str(N_) + ", nx " + str(nx) + ", "
      "nu " + str(nu) + ", ng " + str(ng) + ".");
    // Load library HPIPM when applicable
    std::string searchpath;

    /* Disassemble A input into:
       A B I
       C D
           A B I
           C D
    */
    casadi_int offset_r = 0, offset_c = 0;
    for (casadi_int k=0;k<N_;++k) { // Loop over blocks
      A_blocks.push_back({offset_r,        offset_c,            nx[k+1], nx[k]});
      B_blocks.push_back({offset_r,        offset_c+nx[k],      nx[k+1], nu[k]});
      C_blocks.push_back({offset_r+nx[k+1], offset_c,           ng[k], nx[k]});
      D_blocks.push_back({offset_r+nx[k+1], offset_c+nx[k],     ng[k], nu[k]});

      offset_c+= nx[k]+nu[k];
      if (k+1<N_)
        I_blocks.push_back({offset_r, offset_c, nx[k+1], nx[k+1]});
      else
        I_blocks.push_back({offset_r, offset_c, nx[k+1], nx[k+1]});
      offset_r+= nx[k+1]+ng[k];
    }

    C_blocks.push_back({offset_r, offset_c,            ng[N_], nx[N_]});
    D_blocks.push_back({offset_r, offset_c+nx[N_],     ng[N_], nu[N_]});

    Asp_ = blocksparsity(na_, nx_, A_blocks);
    Bsp_ = blocksparsity(na_, nx_, B_blocks);
    Csp_ = blocksparsity(na_, nx_, C_blocks);
    Dsp_ = blocksparsity(na_, nx_, D_blocks);
    Isp_ = blocksparsity(na_, nx_, I_blocks, true);

    Sparsity total = Asp_ + Bsp_ + Csp_ + Dsp_ + Isp_;

    casadi_assert((A_ + total).nnz() == total.nnz(),
      "HPIPM: specified structure of A does not correspond to what the interface can handle. "
      "Structure is: N " + str(N_) + ", nx " + str(nx) + ", nu " + str(nu) + ", "
      "ng " + str(ng) + ".");
    casadi_assert_dev(total.nnz() == Asp_.nnz() + Bsp_.nnz() + Csp_.nnz() + Dsp_.nnz()
                      + Isp_.nnz());

    /* Disassemble H input into:
       Q S'
       S R
           Q S'
           S R

       Multiply by 2
    */
    casadi_int offset = 0;
    for (casadi_int k=0;k<N_+1;++k) { // Loop over blocks
      R_blocks.push_back({offset+nx[k], offset+nx[k],       nu[k], nu[k]});
      S_blocks.push_back({offset+nx[k], offset,             nu[k], nx[k]});
      Q_blocks.push_back({offset,       offset,             nx[k], nx[k]});
      offset+= nx[k]+nu[k];
    }

    Rsp_ = blocksparsity(nx_, nx_, R_blocks);
    Ssp_ = blocksparsity(nx_, nx_, S_blocks);
    Qsp_ = blocksparsity(nx_, nx_, Q_blocks);

    total = Rsp_ + Ssp_ + Qsp_ + Ssp_.T();
    casadi_assert((H_ + total).nnz() == total.nnz(),
      "HPIPM: specified structure of H does not correspond to what the interface can handle. "
      "Structure is: N " + str(N_) + ", nx " + str(nx) + ", nu " + str(nu) + ", "
      "ng " + str(ng) + ".");
    casadi_assert_dev(total.nnz() == Rsp_.nnz() + 2*Ssp_.nnz() + Qsp_.nnz());

    /* Disassemble LBA/UBA input into:
       b
       lg/ug

       b
       lg/ug
    */
    offset = 0;

    for (casadi_int k=0;k<N_;++k) {
      b_blocks.push_back({offset,   0, nx[k+1], 1}); offset+= nx[k+1];
      lug_blocks.push_back({offset, 0, ng[k], 1}); offset+= ng[k];
    }
    lug_blocks.push_back({offset, 0, ng[N_], 1});

    bsp_ = blocksparsity(na_, 1, b_blocks);
    lugsp_ = blocksparsity(na_, 1, lug_blocks);
    total = bsp_ + lugsp_;
    casadi_assert_dev(total.nnz() == bsp_.nnz() + lugsp_.nnz());
    casadi_assert_dev(total.nnz() == na_);

    /* Disassemble G/X0 input into:
       r/u
       q/x

       r/u
       q/x
    */
    offset = 0;

    for (casadi_int k=0;k<N_+1;++k) {
      x_blocks.push_back({offset, 0, nx[k], 1}); offset+= nx[k];
      u_blocks.push_back({offset, 0, nu[k], 1}); offset+= nu[k];
    }

    usp_ = blocksparsity(nx_, 1, u_blocks);
    xsp_ = blocksparsity(nx_, 1, x_blocks);
    total = usp_ + xsp_;
    casadi_assert_dev(total.nnz() == usp_.nnz() + xsp_.nnz());
    casadi_assert_dev(total.nnz() == nx_);

    std::vector< casadi_hpipm_block > theirs_u_blocks, theirs_x_blocks;
    offset = 0;

    for (casadi_int k=0;k<N_;++k) {
      theirs_u_blocks.push_back({offset, 0, nu[k], 1}); offset+= nu[k];
      theirs_x_blocks.push_back({offset, 0, nx[k], 1}); offset+= nx[k];
    }
    theirs_x_blocks.push_back({offset, 0, nx[N_], 1});

    theirs_usp_ = blocksparsity(nx_, 1, theirs_u_blocks);
    theirs_xsp_ = blocksparsity(nx_, 1, theirs_x_blocks);
    total = theirs_usp_ + theirs_xsp_;
    casadi_assert_dev(total.nnz() == theirs_usp_.nnz() + theirs_xsp_.nnz());
    casadi_assert_dev(total.nnz() == nx_);

    offset = 0;
    std::vector< casadi_hpipm_block > lamg_gap_blocks;
    for (casadi_int k=0;k<N_;++k) {
      lamg_gap_blocks.push_back({offset,       0, nx[k+1], 1});offset+= nx[k+1] + ng[k];
    }
    lamg_gapsp_ = blocksparsity(na_, 1, lamg_gap_blocks);
    lamg_csp_ = lamg_gapsp_.pattern_inverse();

    offset = 0;

    for (casadi_int k=0;k<N_;++k) {
      lam_ul_blocks.push_back({offset, 0, nu[k], 1}); offset+= nu[k];
      lam_xl_blocks.push_back({offset, 0, nx[k], 1}); offset+= nx[k];
      lam_uu_blocks.push_back({offset, 0, nu[k], 1}); offset+= nu[k];
      lam_xu_blocks.push_back({offset, 0, nx[k], 1}); offset+= nx[k];
      lam_cl_blocks.push_back({offset, 0, ng[k], 1}); offset+= ng[k];
      lam_cu_blocks.push_back({offset, 0, ng[k], 1}); offset+= ng[k];
    }
    lam_xl_blocks.push_back({offset, 0, nx[N_], 1}); offset+= nx[N_];
    lam_xu_blocks.push_back({offset, 0, nx[N_], 1}); offset+= nx[N_];
    lam_cl_blocks.push_back({offset, 0, ng[N_], 1}); offset+= ng[N_];
    lam_cu_blocks.push_back({offset, 0, ng[N_], 1}); offset+= ng[N_];

    lam_ulsp_ = blocksparsity(offset, 1, lam_ul_blocks);
    lam_uusp_ = blocksparsity(offset, 1, lam_uu_blocks);
    lam_xlsp_ = blocksparsity(offset, 1, lam_xl_blocks);
    lam_xusp_ = blocksparsity(offset, 1, lam_xu_blocks);
    lam_clsp_ = blocksparsity(offset, 1, lam_cl_blocks);
    lam_cusp_ = blocksparsity(offset, 1, lam_cu_blocks);

    pisp_ = Sparsity::dense(std::accumulate(nx.begin()+1, nx.end(), 0), 1);  // NOLINT

    total = lam_ulsp_ + lam_uusp_ + lam_xlsp_ + lam_xusp_ + lam_clsp_ + lam_cusp_;
    casadi_assert_dev(total.nnz() == lam_ulsp_.nnz() + lam_uusp_.nnz() + lam_xlsp_.nnz() +
      lam_xusp_.nnz() + lam_clsp_.nnz() + lam_cusp_.nnz());
    casadi_assert_dev(total.nnz() == offset);

    theirs_Xsp_ = Sparsity::dense(std::accumulate(nx.begin(), nx.end(), 0), 1);  // NOLINT
    theirs_Usp_ = Sparsity::dense(std::accumulate(nu.begin(), nu.end(), 0), 1);  // NOLINT

    nus_.push_back(0);

    set_soft();

    set_hpipm_prob();

    // Allocate memory
    casadi_int sz_arg, sz_res, sz_w, sz_iw;
    casadi_hpipm_work(&p_, &sz_arg, &sz_res, &sz_iw, &sz_w);

    alloc_arg(sz_arg, true);
    alloc_res(sz_res, true);
    alloc_iw(sz_iw, true);
    alloc_w(sz_w, true);



  }

  static const std::string hpipm_slack_advice =
    "Use another conic solver: expanding the slacks breaks HPIPM's OCP structure.";

  void HpipmInterface::set_soft() {
    nss_.assign(N_+1, 0);
    idxs_.clear();
    soft_lo_.clear();
    soft_up_.clear();
    soft_row_.clear();
    hs_diag_.assign(ns_, -1);
    if (!slack_native_ || ns_==0) return;

    // HPIPM soft constraints: per stage, a constraint index into [bounds on u;
    // bounds on x; general constraints], whose lower and upper side each get a slack
    casadi_int nr = na_ + nx_;
    std::vector<casadi_int> stage(nr, -1), index(nr, -1);
    for (casadi_int k=0; k<=N_; ++k) {
      casadi_int nb = nxs_[k] + nus_[k];
      for (casadi_int i=0; i<x_blocks[k].rows; ++i) {
        casadi_int r = na_ + x_blocks[k].offset_r + i;
        stage[r] = k;
        index[r] = nus_[k] + i;
      }
      for (casadi_int i=0; i<u_blocks[k].rows; ++i) {
        casadi_int r = na_ + u_blocks[k].offset_r + i;
        stage[r] = k;
        index[r] = i;
      }
      for (casadi_int i=0; i<lug_blocks[k].rows; ++i) {
        casadi_int r = lug_blocks[k].offset_r + i;
        stage[r] = k;
        index[r] = nb + i;
      }
    }

    // Each slack column must relax a single row, on one or both of its sides
    std::vector<casadi_int> lo(nr, -1), up(nr, -1), col_row(ns_, -1);
    const casadi_int *colind = slack_S_.colind(), *row = slack_S_.row();
    for (casadi_int c=0; c<ns_; ++c) {
      for (casadi_int k=colind[c]; k<colind[c+1]; ++k) {
        bool upper = row[k]>=nr;
        casadi_int r = row[k] % nr;
        casadi_assert(stage[r]>=0,
          "HPIPM: slack " + str(c) + " relaxes a dynamics constraint (row " + str(r) +
          " of A), which HPIPM cannot soften. " + hpipm_slack_advice);
        casadi_assert(col_row[c]<0 || col_row[c]==r,
          "HPIPM: slack " + str(c) + " relaxes more than one row; HPIPM's slacks belong to "
          "a single constraint. " + hpipm_slack_advice);
        col_row[c] = r;
        casadi_int& side = upper ? up[r] : lo[r];
        casadi_assert(side<0,
          "HPIPM: the " + std::string(upper ? "upper" : "lower") + " side of row " + str(r) +
          " is relaxed by more than one slack. " + hpipm_slack_advice);
        side = c;
      }
    }

    // HPIPM's slack cost is diagonal
    for (casadi_int c=0; c<ns_; ++c) {
      for (casadi_int k=Hs_.colind(c); k<Hs_.colind(c+1); ++k) {
        casadi_assert(Hs_.row(k)==c,
          "HPIPM: 'hs' must be diagonal; HPIPM prices each slack separately. " +
          hpipm_slack_advice);
        hs_diag_[c] = k;
      }
    }

    // Soft constraints ordered by stage, then by constraint index
    std::vector<std::vector<std::pair<casadi_int, casadi_int> > > soft(N_+1);
    for (casadi_int r=0; r<nr; ++r) {
      if (lo[r]>=0 || up[r]>=0) soft[stage[r]].push_back({index[r], r});
    }
    for (casadi_int k=0; k<=N_; ++k) {
      std::sort(soft[k].begin(), soft[k].end());
      nss_[k] = soft[k].size();
      for (auto&& e : soft[k]) {
        idxs_.push_back(e.first);
        soft_lo_.push_back(lo[e.second]);
        soft_up_.push_back(up[e.second]);
        soft_row_.push_back(e.second);
      }
    }
  }

  std::vector<casadi_int> hpipm_blocks_pack(const std::vector<casadi_hpipm_block>& blocks) {
    size_t N = blocks.size();
    std::vector<casadi_int> ret(4*N);
    casadi_int* r = get_ptr(ret);
    for (casadi_int i=0;i<N;++i) {
      *r++ = blocks[i].offset_r;
      *r++ = blocks[i].offset_c;
      *r++ = blocks[i].rows;
      *r++ = blocks[i].cols;
    }
    return ret;
  }


  void codegen_unpack_block(CodeGenerator& g, const std::string& name,
      const std::vector<casadi_hpipm_block>& blocks) {
    std::string n = "block_" + name + "[" + str(blocks.size()) + "]";
    g.local(n, "static struct casadi_hpipm_block");
    g << "p." << name << " = block_" + name + ";\n";
    g << "casadi_hpipm_unpack_blocks(" << blocks.size()
    << ", p." << name
    << ", " << g.constant(hpipm_blocks_pack(blocks)) << ");\n";
  }

  void codegen_local(CodeGenerator& g, const std::string& name, const std::vector<int>& v) {
    std::string n = name + "[]";
    g.local(n, "static const int");
    std::stringstream init;
    init << "{";
    for (casadi_int i=0;i<v.size();++i) {
      init << v[i];
      if (i<v.size()-1) init << ", ";
    }
    init << "}";
    g.init_local(n, init.str());
  }

  void HpipmInterface::set_hpipm_prob(CodeGenerator& g) const {
    g << "p.qp = &p_qp;\n";
    codegen_local(g, "nx", nxs_);
    codegen_local(g, "nu", nus_);
    codegen_local(g, "ng", ngs_);
    // Slack fields are only read when there are soft constraints
    bool soft = slack_native_ && ns_>0;
    codegen_local(g, soft ? "ns" : "zeros", nss_);
    if (!idxs_.empty()) codegen_local(g, "idxs", idxs_);
    g << "p.nx = nx;\n";
    g << "p.nu = nu;\n";
    g << "p.ng = ng;\n";

    g << "p.nbx = nx;\n";
    g << "p.nbu = nu;\n";
    g << "p.ns = " << (soft ? "ns" : "zeros") << ";\n";
    g << "p.n_slack = " << (soft ? ns_ : 0) << ";\n";
    if (soft) {
      bool any = !idxs_.empty();
      g << "p.idxs = " << (any ? "idxs" : "0") << ";\n";
      g << "p.soft_lo = " << (any ? g.constant(soft_lo_) : "0") << ";\n";
      g << "p.soft_up = " << (any ? g.constant(soft_up_) : "0") << ";\n";
      g << "p.soft_row = " << (any ? g.constant(soft_row_) : "0") << ";\n";
      g << "p.hs_diag = " << g.constant(hs_diag_) << ";\n";
      g << "p.sp_hs = " << g.sparsity(Hs_) << ";\n";
    }

    g << "p.sp_x = " << g.sparsity(Sparsity::dense(nx_, 1)) << ";\n";
    g << "p.sp_ba = " << g.sparsity(Sparsity::dense(na_, 1)) << ";\n";

    g << "p.Asp = " << g.sparsity(Asp_) << ";\n";
    g << "p.Bsp = " << g.sparsity(Bsp_) << ";\n";
    g << "p.Csp = " << g.sparsity(Csp_) << ";\n";
    g << "p.Dsp = " << g.sparsity(Dsp_) << ";\n";

    g << "p.Rsp = " << g.sparsity(Rsp_) << ";\n";
    g << "p.Isp = " << g.sparsity(Isp_) << ";\n";
    g << "p.Ssp = " << g.sparsity(Ssp_) << ";\n";
    g << "p.Qsp = " << g.sparsity(Qsp_) << ";\n";

    g << "p.bsp = " << g.sparsity(bsp_) << ";\n";
    g << "p.xsp = " << g.sparsity(xsp_) << ";\n";
    g << "p.usp = " << g.sparsity(usp_) << ";\n";

    g << "p.pisp = " << g.sparsity(pisp_) << ";\n";

    g << "p.theirs_xsp = " << g.sparsity(theirs_xsp_) << ";\n";
    g << "p.theirs_usp = " << g.sparsity(theirs_usp_) << ";\n";
    g << "p.theirs_Xsp = " << g.sparsity(theirs_Xsp_) << ";\n";
    g << "p.theirs_Usp = " << g.sparsity(theirs_Usp_) << ";\n";

    g << "p.lamg_gapsp = " << g.sparsity(lamg_gapsp_) << ";\n";
    g << "p.lugsp = " << g.sparsity(lugsp_) << ";\n";

    g << "p.N = " << N_ << ";\n";

    g << "p.hpipm_options.mu0 = " << g.constant(hpipm_options_.mu0) << ";\n";
    g << "p.hpipm_options.alpha_min = " << g.constant(hpipm_options_.alpha_min) << ";\n";
    g << "p.hpipm_options.res_g_max = " << g.constant(hpipm_options_.res_g_max) << ";\n";
    g << "p.hpipm_options.res_b_max = " << g.constant(hpipm_options_.res_b_max) << ";\n";
    g << "p.hpipm_options.res_d_max = " << g.constant(hpipm_options_.res_d_max) << ";\n";
    g << "p.hpipm_options.res_m_max = " << g.constant(hpipm_options_.res_m_max) << ";\n";
    g << "p.hpipm_options.reg_prim = " << g.constant(hpipm_options_.reg_prim) << ";\n";
    g << "p.hpipm_options.lam_min = " << g.constant(hpipm_options_.lam_min) << ";\n";
    g << "p.hpipm_options.t_min = " << g.constant(hpipm_options_.t_min) << ";\n";
    g << "p.hpipm_options.tau_min = " << g.constant(hpipm_options_.tau_min) << ";\n";
    g << "p.hpipm_options.iter_max = " << hpipm_options_.iter_max << ";\n";
    g << "p.hpipm_options.stat_max = " << hpipm_options_.stat_max << ";\n";
    g << "p.hpipm_options.pred_corr = " << hpipm_options_.pred_corr << ";\n";
    g << "p.hpipm_options.cond_pred_corr = " << hpipm_options_.cond_pred_corr << ";\n";
    g << "p.hpipm_options.itref_pred_max = " << hpipm_options_.itref_pred_max << ";\n";
    g << "p.hpipm_options.itref_corr_max = " << hpipm_options_.itref_corr_max << ";\n";
    g << "p.hpipm_options.warm_start = " << hpipm_options_.warm_start << ";\n";
    g << "p.hpipm_options.square_root_alg = " << hpipm_options_.square_root_alg << ";\n";
    g << "p.hpipm_options.lq_fact = " << hpipm_options_.lq_fact << ";\n";
    g << "p.hpipm_options.abs_form = " << hpipm_options_.abs_form << ";\n";
    g << "p.hpipm_options.comp_dual_sol_eq = " << hpipm_options_.comp_dual_sol_eq << ";\n";
    g << "p.hpipm_options.comp_res_exit = " << hpipm_options_.comp_res_exit << ";\n";
    g << "p.hpipm_options.comp_res_pred = " << hpipm_options_.comp_res_pred << ";\n";
    g << "p.hpipm_options.split_step = " << hpipm_options_.split_step << ";\n";
    g << "p.hpipm_options.var_init_scheme = " << hpipm_options_.var_init_scheme << ";\n";
    g << "p.hpipm_options.t_lam_min = " << hpipm_options_.t_lam_min << ";\n";
    g << "p.hpipm_options.mode = " << hpipm_options_.mode << ";\n";
    g << "p.hpipm_options.memsize = 0;\n";


    g << "p.inf = " << inf_ << ";\n";

    codegen_unpack_block(g, "A", A_blocks);
    codegen_unpack_block(g, "B", B_blocks);
    codegen_unpack_block(g, "C", C_blocks);
    codegen_unpack_block(g, "D", D_blocks);

    codegen_unpack_block(g, "R", R_blocks);
    codegen_unpack_block(g, "I", I_blocks);
    codegen_unpack_block(g, "S", S_blocks);
    codegen_unpack_block(g, "Q", Q_blocks);

    codegen_unpack_block(g, "b", b_blocks);
    codegen_unpack_block(g, "lug", lug_blocks);
    codegen_unpack_block(g, "u", u_blocks);
    codegen_unpack_block(g, "x", x_blocks);


    codegen_unpack_block(g, "lam_ul", lam_ul_blocks);
    codegen_unpack_block(g, "lam_xl", lam_xl_blocks);
    codegen_unpack_block(g, "lam_uu", lam_uu_blocks);
    codegen_unpack_block(g, "lam_xu", lam_xu_blocks);
    codegen_unpack_block(g, "lam_cl", lam_cl_blocks);
    codegen_unpack_block(g, "lam_cu", lam_cu_blocks);

    g << "casadi_hpipm_setup(&p);\n";

  }

  void HpipmInterface::set_hpipm_prob() {
    p_.qp = &p_qp_;
    p_.nx  = get_ptr(nxs_);
    p_.nu  = get_ptr(nus_);
    p_.ng  = get_ptr(ngs_);

    p_.nbx = get_ptr(nxs_);
    p_.nbu = get_ptr(nus_);
    p_.ns  = get_ptr(nss_);
    p_.idxs = get_ptr(idxs_);
    p_.soft_lo = get_ptr(soft_lo_);
    p_.soft_up = get_ptr(soft_up_);
    p_.soft_row = get_ptr(soft_row_);
    p_.hs_diag = get_ptr(hs_diag_);
    p_.sp_hs = Hs_;
    p_.n_slack = slack_native_ ? ns_ : 0;

    p_.sp_x = Sparsity::dense(nx_, 1);
    p_.sp_ba = Sparsity::dense(na_, 1);

    p_.Asp = Asp_;
    p_.Bsp = Bsp_;
    p_.Csp = Csp_;
    p_.Dsp = Dsp_;

    p_.Rsp = Rsp_;
    p_.Isp = Isp_;
    p_.Ssp = Ssp_;
    p_.Qsp = Qsp_;

    p_.bsp = bsp_;

    p_.xsp = xsp_;
    p_.usp = usp_;

    p_.pisp = pisp_;

    p_.theirs_xsp = theirs_xsp_;
    p_.theirs_usp = theirs_usp_;
    p_.theirs_Xsp = theirs_Xsp_;
    p_.theirs_Usp = theirs_Usp_;

    p_.lamg_gapsp = lamg_gapsp_;
    p_.lugsp = lugsp_;

    p_.N = N_;
    p_.hpipm_options = hpipm_options_;

    p_.inf = inf_;

    p_.A = get_ptr(A_blocks);
    p_.B = get_ptr(B_blocks);
    p_.C = get_ptr(C_blocks);
    p_.D = get_ptr(D_blocks);

    p_.R = get_ptr(R_blocks);
    p_.I = get_ptr(I_blocks);
    p_.S = get_ptr(S_blocks);
    p_.Q = get_ptr(Q_blocks);

    p_.b = get_ptr(b_blocks);
    p_.lug = get_ptr(lug_blocks);
    p_.u = get_ptr(u_blocks);
    p_.x = get_ptr(x_blocks);

    p_.lam_ul = get_ptr(lam_ul_blocks);
    p_.lam_xl = get_ptr(lam_xl_blocks);
    p_.lam_uu = get_ptr(lam_uu_blocks);
    p_.lam_xu = get_ptr(lam_xu_blocks);
    p_.lam_cl = get_ptr(lam_cl_blocks);
    p_.lam_cu = get_ptr(lam_cu_blocks);

    casadi_hpipm_setup(&p_);
  }

  int HpipmInterface::init_mem(void* mem) const {
    if (Conic::init_mem(mem)) return 1;
    auto m = static_cast<HpipmMemory*>(mem);

    m->add_stat("preprocessing");
    m->add_stat("solver");
    m->add_stat("postprocessing");
    return 0;
  }

  /** \brief Set the (persistent) work vectors */
  void HpipmInterface::set_work(void* mem, const double**& arg, double**& res,
                          casadi_int*& iw, double*& w) const {

    auto m = static_cast<HpipmMemory*>(mem);

    Conic::set_work(mem, arg, res, iw, w);

    m->d.prob = &p_;
    m->d.qp = &m->d_qp;
    bool native = slack_native_ && ns_>0;
    m->d.hs = native ? arg[CONIC_HS] : nullptr;
    m->d.gs = native ? arg[CONIC_GS] : nullptr;
    m->d.ubs = native ? arg[CONIC_UBS] : nullptr;
    m->d.s = native ? res[CONIC_S] : nullptr;
    m->d.lam_s = native ? res[CONIC_LAM_S] : nullptr;
    casadi_hpipm_set_work(&m->d, &arg, &res, &iw, &w);
  }

  int HpipmInterface::
  solve(const double** arg, double** res, casadi_int* iw, double* w, void* mem) const {
    auto m = static_cast<HpipmMemory*>(mem);

    casadi_int flag = casadi_hpipm_slack_check(&m->d);
    if (flag) {
      casadi_int c = flag-1;
      casadi_error("HPIPM cannot relax slack " + str(c) + " exactly: " +
        std::string(m->d.ubs && m->d.ubs[c]<inf_ ? "its upper bound 'ubs' is finite"
          : "it relaxes one side of a row whose other side has a finite bound, "
            "while HPIPM's soft constraints relax both sides") +
        ". " + hpipm_slack_advice);
    }

    // Statistics
    m->fstats.at("solver").tic();

    casadi_hpipm_solve(&m->d, arg, res, iw, w);

    m->fstats.at("solver").toc();

    m->d_qp.success = m->d.return_status==0;

    if (verbose_) {
      uout() << "HPIPM finished after " << m->d.iter_count << " iterations." << std::endl;
      uout() << "return status: " << m->d.return_status << std::endl;
      uout() << "HPIPM residuals: " << m->d.res_stat << ", " <<
                m->d.res_eq << ", " << m->d.res_ineq << ", " <<
                m->d.res_comp << std::endl;
    }

    return 0;
  }

  Dict HpipmInterface::get_stats(void* mem) const {
    Dict stats = Conic::get_stats(mem);
    auto m = static_cast<HpipmMemory*>(mem);

    stats["return_status"] = m->d.return_status;
    stats["iter_count"] = m->d.iter_count;
    return stats;
  }

  HpipmMemory::HpipmMemory() {
  }

  HpipmMemory::~HpipmMemory() {
  }

  Sparsity HpipmInterface::blocksparsity(casadi_int rows, casadi_int cols,
      const std::vector<casadi_hpipm_block>& blocks, bool eye) {
    DM r(rows, cols);
    for (auto && b : blocks) {
      if (eye) {
        r(range(b.offset_r, b.offset_r+b.rows),
          range(b.offset_c, b.offset_c+b.cols)) = DM::eye(b.rows);
        casadi_assert_dev(b.rows==b.cols);
      } else {
        r(range(b.offset_r, b.offset_r+b.rows),
        range(b.offset_c, b.offset_c+b.cols)) = DM::zeros(b.rows, b.cols);
      }
    }
    return r.sparsity();
  }
  void HpipmInterface::blockptr(std::vector<double *>& vs, std::vector<double>& v,
      const std::vector<casadi_hpipm_block>& blocks, bool eye) {
    casadi_int N = blocks.size();
    vs.resize(N);
    casadi_int offset=0;
    for (casadi_int k=0;k<N;++k) {
      vs[k] = get_ptr(v)+offset;
      if (eye) {
        casadi_assert_dev(blocks[k].rows==blocks[k].cols);
        offset+=blocks[k].rows;
      } else {
        offset+=blocks[k].rows*blocks[k].cols;
      }
    }
  }


  void HpipmInterface::codegen_body(CodeGenerator& g) const {
    qp_codegen_body(g);
    g.add_auxiliary(CodeGenerator::AUX_PROJECT);
    g.add_auxiliary(CodeGenerator::AUX_SCAL);
    g.add_auxiliary(CodeGenerator::AUX_SPARSIFY);
    g.add_auxiliary(CodeGenerator::AUX_MAX);
    g.add_auxiliary(CodeGenerator::AUX_SPARSITY);
    g.add_auxiliary(CodeGenerator::AUX_SUM);
    g.add_auxiliary(CodeGenerator::AUX_FILL);
    g.add_auxiliary(CodeGenerator::AUX_CLIP_MIN);
    g.add_auxiliary(CodeGenerator::AUX_CLIP_MAX);
    g.add_auxiliary(CodeGenerator::AUX_DOT);
    g.add_auxiliary(CodeGenerator::AUX_BILIN);
    g.add_auxiliary(CodeGenerator::AUX_COPY);
    g.add_include("blasfeo_d_aux_ext_dep.h");
    g.add_include("hpipm_d_ocp_qp_ipm.h");
    g.add_include("hpipm_d_ocp_qp_dim.h");
    g.add_include("hpipm_d_ocp_qp.h");
    g.add_include("hpipm_d_ocp_qp_sol.h");
    g.add_include("hpipm_d_ocp_qp_utils.h");
    g.add_include("stdlib.h");
    g.add_include("string.h");

    g.add_runtime(class_name(), hpipm_runtime_str, {"casadi_real"});


    g.local("d", "struct casadi_hpipm_data");
    g.local("p", "struct casadi_hpipm_prob");

    set_hpipm_prob(g);

    // Setup data structure (corresponds to set_work)
    g << "d.prob = &p;\n";
    g << "d.qp = &d_qp;\n";
    bool native = slack_native_ && ns_>0;
    if (native) {
      g << "d.hs = " << g.arg(CONIC_HS) << ";\n";
      g << "d.gs = " << g.arg(CONIC_GS) << ";\n";
      g << "d.ubs = " << g.arg(CONIC_UBS) << ";\n";
      g << "d.s = " << g.res(CONIC_S) << ";\n";
      g << "d.lam_s = " << g.res(CONIC_LAM_S) << ";\n";
    }
    g << "casadi_hpipm_set_work(&d, &arg, &res, &iw, &w);\n";
    if (native) g << "if (casadi_hpipm_slack_check(&d)) return 1;\n";

    g << "casadi_hpipm_solve(&d, arg, res, iw, w);\n";
    codegen_slack_exit(g);

    g << "if (d.return_status!=0) {\n";
    if (error_on_fail_) {
      g << "return -1000;\n";
    } else {
      g << "return -1;\n";
    }
    g << "}\n";
    g << "return 0;\n";
  }

  HpipmInterface::HpipmInterface(DeserializingStream& s) : Conic(s) {
    s.version("HpipmInterface", 1);
  }

  void HpipmInterface::serialize_body(SerializingStream &s) const {
    Conic::serialize_body(s);

    s.version("HpipmInterface", 1);
  }

} // namespace casadi
