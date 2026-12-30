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


#include "blazing_spline_impl.hpp"
#include "interpolant_impl.hpp"
#include "bspline_impl.hpp"
#include "casadi_misc.hpp"
#include "serializer.hpp"

#include <fstream>
#include <iostream>
#include <sstream>

namespace casadi {

  static void handle_pedantic(const std::string& mode,
                              const std::string& opt_name,
                              const std::string& msg) {
    if (mode == "ignore") return;
    std::string full = msg + "\n(Controlled by option '" + opt_name +
      "'; set to 'ignore' to silence, 'warn' to demote, 'error' to escalate.)";
    if (mode == "warn") {
      casadi_warning(full);
    } else if (mode == "error") {
      casadi_error(full);
    } else {
      casadi_error("Option '" + opt_name + "' must be one of "
                   "'ignore', 'warn', 'error'; got '" + mode + "'.");
    }
  }

  static bool is_pow2_ge8(casadi_int n) {
    return n >= 8 && (n & (n - 1)) == 0;
  }

  // Cumulative prefix products of length >= 2 of an extent vector.
  // Length-1 prefixes are the individual extents themselves and are
  // reported separately at the call site.
  static void scan_prefix_pow2(std::vector<std::string>& offenders,
                               const std::vector<casadi_int>& ext,
                               const std::string& tag) {
    casadi_int p = 1;
    for (size_t i = 0; i < ext.size(); ++i) {
      p *= ext[i];
      if (i >= 1 && is_pow2_ge8(p)) {
        offenders.push_back("prefix product over dims 0.." + str(i)
                            + " = " + str(p) + tag);
      }
    }
  }

  static std::vector<casadi_int> knot_offsets(const std::vector<casadi_int>& knot_dims) {
    std::vector<casadi_int> offsets(knot_dims.size() + 1);
    offsets[0] = 0;
    for (size_t i = 0; i < knot_dims.size(); ++i)
      offsets[i + 1] = offsets[i] + knot_dims[i];
    return offsets;
  }

  // Build the per-dimension knot cache consumed by the blazing runtime.
  // Each dim's slice has layout [intercept, slope, inv1[n_k], inv2[n_k], inv3[n_k]]:
  //   slope     = (ng-1) / (grid[ng-1] - grid[0])   with grid = K[degree:n_k-degree]
  //   intercept = -grid[0] * slope
  //   invS[k]   = 1/(t[k+S] - t[k]) (zeroed where the span collapses)
  // The two scalars feed 'exact' lookup_mode (single FMA, no FP divide); the
  // inv spans feed the de Boor recurrence. The scalars are emitted
  // unconditionally so the runtime layout stays uniform regardless of
  // lookup_mode.
  template<typename M>
  static M compute_knots_cache(const M& K, const std::vector<casadi_int>& offsets) {
    casadi_int nd = offsets.size() - 1;
    casadi_int degree = 3;
    std::vector<M> parts;
    for (casadi_int d = 0; d < nd; ++d) {
      casadi_int off = offsets[d];
      casadi_int n_k = offsets[d + 1] - off;
      M t = K(Slice(off, off + n_k));

      // {intercept, slope} for 'exact' lookup. ng is the length of the
      // searched grid (K[degree : n_k-degree]).
      casadi_int ng = n_k - 2*degree;
      M slope, intercept;
      if (ng >= 2) {
        M g0 = t(degree);
        M dg = t(n_k - degree - 1) - g0;
        // dg=0 would mean a degenerate grid; guard the divide.
        slope     = if_else_zero(dg, static_cast<double>(ng-1) / (dg + 1e-100));
        intercept = -g0 * slope;
      } else {
        slope     = M::zeros(1, 1);
        intercept = M::zeros(1, 1);
      }
      parts.push_back(intercept);
      parts.push_back(slope);

      // Existing inv1/inv2/inv3 spans.
      for (casadi_int span = 1; span <= 3; ++span) {
        M inv_span;
        if (span < n_k) {
          M diff = t(Slice(span, n_k)) - t(Slice(0, n_k - span));
          diff = vertcat(diff, M::zeros(span, 1));
          inv_span = if_else_zero(diff, 1.0 / (diff + 1e-100));
        } else {
          inv_span = M::zeros(n_k, 1);
        }
        parts.push_back(inv_span);
      }
    }
    return vertcat(parts);
  }

  // MX version of BSplineCommon::derivative_coeff for parametric knots.
  // Builds the bidiagonal transformation matrix T from symbolic knots
  // and applies it to the coefficient tensor along axis i.
  static MX derivative_coeff_mx(casadi_int i,
      const std::vector<MX>& knots_per_dim,
      const std::vector<casadi_int>& degree,
      const std::vector<casadi_int>& coeffs_dims,
      const MX& coeffs) {
    casadi_int n_k = knots_per_dim[i].size1();
    casadi_int n = n_k - degree[i] - 1;

    MX K_i = knots_per_dim[i];
    MX delta_knots = K_i(range(1+degree[i], n_k-1))
          - K_i(range(1, n_k-degree[i]-1));
    MX d = static_cast<double>(degree[i]) / delta_knots;    // length n-1

    // T = diag(-d) + upper_band(+d) is a scaled finite-difference operator.
    // Apply via slice-subtract + broadcast-multiply — no T, no kron, no densify.
    std::vector<casadi_int> coeffs_dims_new = coeffs_dims;
    coeffs_dims_new[i+1] = n - 1;

    casadi_int L = 1, R = 1;
    for (casadi_int k=0; k<=i; ++k) L *= coeffs_dims[k];
    for (casadi_int k=i+2; k<(casadi_int)coeffs_dims.size(); ++k) R *= coeffs_dims[k];
    casadi_int K = coeffs_dims[i+1];
    casadi_int Kp = n - 1;

    MX M_coeffs = reshape(coeffs, L*K, R);
    MX top = M_coeffs(Slice(L,   L*K),    Slice());
    MX bot = M_coeffs(Slice(0, L*(K-1)),  Slice());
    MX diffed = top - bot;

    std::vector<casadi_int> dims{L, Kp, R};
    std::vector<casadi_int> a{-1, -2, -3};
    std::vector<casadi_int> b{-2};
    std::vector<casadi_int> c{-1, -2, -3};
    return MX::einstein(vec(diffed), d,
      dims, std::vector<casadi_int>{Kp}, dims,
      a, b, c);
  }

  // Prepend s zero slabs along axis i to a coefficient tensor with dims cd
  // (column-major, cd[0] = 1). Derivative coefficient tensors are shorter
  // along the differentiated axes; padded, they share the layout of the
  // coefficient tensor, which the runtime kernels rely on.
  static MX pad_front(const MX& T, const std::vector<casadi_int>& cd,
      casadi_int i, casadi_int s) {
    casadi_int L = 1, R = 1;
    for (casadi_int k=0; k<=i; ++k) L *= cd[k];
    for (casadi_int k=i+2; k<static_cast<casadi_int>(cd.size()); ++k) R *= cd[k];
    MX M = reshape(T, L*cd[i+1], R);
    return vec(vertcat(MX(DM::zeros(L*s, R)), M));
  }

  // Option "m" sizes the inputs and outputs, so it is needed at construction
  static casadi_int read_m(const Dict& opts) {
    auto it = opts.find("m");
    return it == opts.end() ? 1 : it->second.to_int();
  }

  Function blazing_spline(const std::string& name,
      const std::vector< std::vector<double> >& knots,
      const Dict& opts) {
    return Function::create(new BlazingSplineFunction(name, knots, 0, true, false,
      read_m(opts)), opts);
  }

  Function blazing_spline(const std::string& name,
      const std::vector<casadi_int>& knot_dims,
      const Dict& opts) {
    bool precompute_coeff = false, precompute_grid = false;
    auto it = opts.find("precompute_coeff");
    if (it != opts.end()) precompute_coeff = it->second;
    it = opts.find("precompute_grid");
    if (it != opts.end()) precompute_grid = it->second;
    bool use_inv = precompute_grid;
    Function F_inner = Function::create(
      new BlazingSplineFunction(name, knot_dims, 0,
        precompute_coeff, precompute_grid, use_inv, read_m(opts)), opts);
    if (!use_inv) return F_inner;

    // Wrap: user sees (x, C, knots), wrapper computes inv and calls inner
    std::vector<casadi_int> offsets = knot_offsets(knot_dims);
    casadi_int nd = knot_dims.size();
    casadi_int nk = offsets.back();
    MX x = MX::sym("x", nd);
    MX C = MX::sym("C", F_inner.size_in(1));
    MX knots = MX::sym("knots", nk);
    MX inv = compute_knots_cache(knots, offsets);
    std::vector<MX> ret = F_inner(std::vector<MX>{x, C, knots, inv});
    return Function(name, {x, C, knots}, ret,
                    {"x", "C", "knots"}, F_inner.name_out(),
                    {{"always_inline", true}});
  }

  /// \cond INTERNAL
  size_t BlazingSplineFunction::get_n_in() {
    casadi_int n = 2; // x, C
    if (precompute_coeff_) n += diff_order_; // dC, ddC
    if (has_parametric_knots()) n += 1; // knots
    if (inv_input_) n += 1; // inv
    return n;
  }
  size_t BlazingSplineFunction::get_n_out() {
    return diff_order_+1;
  }

  bool BlazingSplineFunction::get_diff_in(casadi_int i) {
    return i==0;
  }

  Sparsity BlazingSplineFunction::get_sparsity_in(casadi_int i) {
    if (i==0) {
      return Sparsity::dense(ndim());
    } else if (i==1) {
      return Sparsity::dense(m_*nc_);
    } else if (has_parametric_knots() && i==arg_knots()) {
      return Sparsity::dense(knots_offset_.back());
    } else if (inv_input_ && i==arg_inv()) {
      // Per-dim slice = 2 (intercept,slope) + 3*n_k (inv1,inv2,inv3).
      casadi_int nd = knots_offset_.size() - 1;
      return Sparsity::dense(2 * nd + 3 * knots_offset_.back());
    } else if (precompute_coeff_ && i==2+has_parametric_knots()+inv_input_) {
      return Sparsity::dense(m_*ndc_);
    } else if (precompute_coeff_ && i==3+has_parametric_knots()+inv_input_) {
      return Sparsity::dense(m_*nddc_);
    } else {
      casadi_assert_dev(false);
      return Sparsity();
    }
  }
  Sparsity BlazingSplineFunction::get_sparsity_out(casadi_int i) {
    if (i==0) {
      return Sparsity::dense(m_, 1);
    } else if (i==1) {
      return Sparsity::dense(m_, ndim());
    } else if (i==2) {
      return Sparsity::dense(m_*ndim(), ndim());
    } else {
      casadi_assert_dev(false);
      return Sparsity();
    }
  }

  std::string BlazingSplineFunction::get_name_in(casadi_int i) {
    if (i==0) {
      return "x";
    } else if (i==1) {
      return "C";
    } else if (has_parametric_knots() && i==arg_knots()) {
      return "knots";
    } else if (inv_input_ && i==arg_inv()) {
      return "inv";
    } else if (precompute_coeff_ && i==2+has_parametric_knots()+inv_input_) {
      return "dC";
    } else if (precompute_coeff_ && i==3+has_parametric_knots()+inv_input_) {
      return "ddC";
    } else {
      casadi_assert_dev(false);
      return "";
    }
  }
  std::string BlazingSplineFunction::get_name_out(casadi_int i) {
    if (i==0) {
      return "f";
    } else if (i==1) {
      return "g";
    } else if (i==2) {
      return "h";
    } else {
      casadi_assert_dev(false);
      return "";
    }
  }

  BlazingSplineFunction::BlazingSplineFunction(const std::string& name,
    const std::vector< std::vector<double> >& knots,
    casadi_int diff_order,
    bool precompute_coeff,
    bool precompute_grid,
    casadi_int m) : FunctionInternal(name), diff_order_(diff_order),
    precompute_coeff_(precompute_coeff), precompute_grid_(precompute_grid),
    knots_(knots), m_(m) {
    casadi_assert(m >= 1, "blazing_spline: m must be at least 1, got " + str(m));

    init_derived_members();

    casadi_assert(!knots.empty(), "blazing_spline only defined for 1D-5D");
    casadi_assert(knots.size()<=5, "blazing_spline only defined for 1D-5D");
  }

  BlazingSplineFunction::BlazingSplineFunction(const std::string& name,
    const std::vector<casadi_int>& knot_dims,
    casadi_int diff_order,
    bool precompute_coeff,
    bool precompute_grid,
    bool inv_input,
    casadi_int m) : FunctionInternal(name), diff_order_(diff_order),
    precompute_coeff_(precompute_coeff), precompute_grid_(precompute_grid),
    inv_input_(inv_input), m_(m) {
    casadi_assert(m >= 1, "blazing_spline: m must be at least 1, got " + str(m));
    // knots_ left empty → has_parametric_knots() returns true
    // Build knots_offset_ from dimension sizes
    knots_offset_.resize(knot_dims.size()+1);
    knots_offset_[0] = 0;
    for (size_t i=0; i<knot_dims.size(); ++i) {
      knots_offset_[i+1] = knots_offset_[i] + knot_dims[i];
    }

    init_derived_members();

    casadi_assert(!knot_dims.empty(), "blazing_spline only defined for 1D-5D");
    casadi_assert(knot_dims.size()<=5, "blazing_spline only defined for 1D-5D");
  }

  void BlazingSplineFunction::init_derived_members() {
    // For non-parametric knots, stack the grid to compute offsets
    if (!has_parametric_knots()) {
      Interpolant::stack_grid(knots_, knots_offset_, knots_stacked_);
    }

    casadi_int nd = ndim();

    // Compute coefficient tensor size
    nc_ = 1;
    for (casadi_int i=0; i<nd; ++i) {
      nc_ *= (knots_offset_[i+1] - knots_offset_[i]) - 4;
    }

    // Derivative coefficient tensors: one per first derivative, one per
    // second derivative (triangular part), each zero-padded to the size of
    // the coefficient tensor
    ndc_ = nd*nc_;
    nddc_ = nd*(nd+1)/2*nc_;

    // Precompute reciprocal knot spans (only when knot values are known)
    if (!has_parametric_knots()) {
      DM inv_dm = compute_knots_cache(DM(knots_stacked_), knots_offset_);
      knots_inv_ = inv_dm.nonzeros();
    }
  }

  const Options BlazingSplineFunction::options_
  = {{&FunctionInternal::options_},
     {{"precompute_coeff",
       {OT_BOOL,
        "If true, derivative evaluation requires precomputed derivative "
        "coefficient tensors (dC, ddC) as function inputs. Only supported "
        "up to 3D. Default: true for fixed knots, false for parametric knots."}},
      {"precompute_grid",
       {OT_BOOL,
        "If true, precompute reciprocal knot spans to replace runtime "
        "divisions with multiplications. For parametric knots, inv is "
        "computed symbolically from the knots input. Default: false."}},
      {"lookup_mode",
       {OT_STRINGVECTOR,
        "Specifies, for each grid dimension, the lookup algorithm used to find the "
        "correct index. 'linear' uses a forward linear search. 'exact' uses "
        "a comparator function optimized for uniformly distributed data "
        "(requires equally spaced knots). 'binary' uses a binary search. "
        "'auto' (default) uses 'linear' for small grids and 'binary' for large."}},
      {"pedantic_mode_order",
       {OT_STRING,
        "How to react when per-dimension knot counts are increasing "
        "in dimension index. Deviating from this sorting may cost "
        "up to ~30% speedup but may also be harmless of even slightly beneficial. "
        "One of 'ignore', 'warn' (default), 'error'."}},
      {"pedantic_mode_size",
       {OT_STRING,
        "How to react when an internal coefficient-tensor extent or "
        "cumulative product is a power of 2 (8, 16, 32, ...). Such extents "
        "cause cache-set aliasing on power-of-2 strides / cache eviction and "
        "will incur costs. These costs can vary from 30% to 400% runtime. "
        "One of 'ignore', 'warn', 'error' (default)."}},
      {"m",
       {OT_INT,
        "Number of outputs (vector-valued spline), default 1. The coefficients "
        "are stacked per output: C = [C_0; C_1; ...; C_{m-1}], each a full "
        "coefficient tensor (unlike bspline, where the outputs are the innermost "
        "index). f is m-by-1, the Jacobian m-by-N, the Hessian m*N-by-N. All m "
        "outputs share one basis evaluation."}}
     }
  };

  void BlazingSplineFunction::init(const Dict& opts) {
    // Call the initialization method of the base class
    FunctionInternal::init(opts);

    // Read options (pedantic_mode_* defaults set in the header)
    for (auto&& op : opts) {
      if (op.first=="precompute_coeff") {
        precompute_coeff_ = op.second;
      } else if (op.first=="precompute_grid") {
        precompute_grid_ = op.second;
      } else if (op.first=="lookup_mode") {
        lookup_modes_ = op.second;
      } else if (op.first=="pedantic_mode_order") {
        pedantic_mode_order_ = op.second.to_string();
      } else if (op.first=="pedantic_mode_size") {
        pedantic_mode_size_ = op.second.to_string();
      } else if (op.first=="m") {
        casadi_assert(op.second.to_int() == m_,
          "blazing_spline: option 'm' cannot be changed after construction");
      }
    }

    casadi_int n_dims = ndim();

    if (precompute_coeff_) {
      casadi_assert(n_dims<=3,
        "blazing_spline with precompute_coeff=true only supports up to 3D. "
        "Use precompute_coeff=false for 4D/5D.");
    }

    // pedantic_mode_order: per-dim knot counts should be non-decreasing.
    std::vector<casadi_int> dim_sizes(n_dims);
    for (casadi_int i = 0; i < n_dims; ++i) {
      dim_sizes[i] = knots_offset_[i+1] - knots_offset_[i];
    }
    if (!is_nondecreasing(dim_sizes)) {
      handle_pedantic(pedantic_mode_order_, "pedantic_mode_order",
        "blazing_spline '" + name_ + "': per-dimension knot counts " +
        str(dim_sizes) + " are not increasing in dimension index. "
        "Deviating from this sorting may cost up to ~30% speedup but may "
        "also be harmless of even slightly beneficial.");
    }

    // pedantic_mode_size: check individual extents and cumulative-prefix
    // products against power-of-2 cache aliasing. Variants:
    //   nc_ (always)                         extents = (n_i - 4)
    //   nddc_ at (k,kk) (!precompute && >=2) extents k,kk subtract 1 each
    std::vector<std::string> offenders;
    std::vector<casadi_int> ext_nc(n_dims);
    for (casadi_int i = 0; i < n_dims; ++i) {
      casadi_int n_i = knots_offset_[i+1] - knots_offset_[i];
      ext_nc[i] = n_i - 4;
      if (is_pow2_ge8(ext_nc[i])) {
        offenders.push_back("dim " + str(i) + " (zero-based): "
          "(n_knots - 4) = " + str(ext_nc[i]));
      }
    }
    scan_prefix_pow2(offenders, ext_nc, "");

    if (!precompute_coeff_ && diff_order_ >= 2) {
      for (casadi_int k = 0; k < n_dims; ++k) {
        for (casadi_int kk = k; kk < n_dims; ++kk) {
          if (k == kk) {
            casadi_int n_k = knots_offset_[k+1] - knots_offset_[k];
            casadi_int f6 = n_k - 6;
            if (is_pow2_ge8(f6)) {
              offenders.push_back("dim " + str(k) + " (zero-based): "
                "(n_knots - 6) = " + str(f6) + " (diff order 2)");
            }
          }
          std::vector<casadi_int> ext = ext_nc;
          ext[k]  -= 1;
          ext[kk] -= 1;
          scan_prefix_pow2(offenders, ext,
            " (diff order 2, d2/dx_" + str(k) + "dx_" + str(kk) + ")");
        }
      }
    }
    if (!offenders.empty()) {
      std::string msg = "blazing_spline '" + name_ + "': internal "
        "coefficient-tensor extents or cumulative products are powers of 2 "
        "(8, 16, 32, ...). Such extents cause cache-set aliasing on "
        "power-of-2 strides / cache eviction and will incur costs. These "
        "costs can vary from 30% to 400% runtime. Adjust the number of "
        "knots in the affected dimension(s). Offending:";
      for (const auto& s : offenders) msg += "\n  - " + s;
      handle_pedantic(pedantic_mode_size_, "pedantic_mode_size", msg);
    }

    // Arrays for holding inputs and outputs
    alloc_iw(4*n_dims+2);
    alloc_w(n_dims+1);
  }

  BlazingSplineFunction::~BlazingSplineFunction() {
    clear_mem();
  }

  void BlazingSplineFunction::codegen_body(CodeGenerator& g) const {
    casadi_int nd = ndim();
    switch (nd) {
      case 1: g.add_auxiliary(CodeGenerator::AUX_BLAZING_1D_BOOR_EVAL); break;
      case 2: g.add_auxiliary(CodeGenerator::AUX_BLAZING_2D_BOOR_EVAL); break;
      case 3: g.add_auxiliary(CodeGenerator::AUX_BLAZING_3D_BOOR_EVAL); break;
      case 4: g.add_auxiliary(CodeGenerator::AUX_BLAZING_4D_BOOR_EVAL); break;
      case 5: g.add_auxiliary(CodeGenerator::AUX_BLAZING_5D_BOOR_EVAL); break;
      default: casadi_assert_dev(false);
    }
    g.add_include("simde/x86/avx2.h");
    g.add_include("simde/x86/fma.h");

    // Knot offsets per dimension, followed by the number of outputs
    std::vector<casadi_int> offset_m = knots_offset_;
    offset_m.push_back(m_);
    std::string knots_offset = g.constant(offset_m);
    std::string knots_stacked = has_parametric_knots() ?
      g.arg(arg_knots()) : g.constant(knots_stacked_);
    std::string knots_inv;
    if (inv_input_) {
      knots_inv = g.arg(arg_inv());
    } else if (!has_parametric_knots() && precompute_grid_) {
      knots_inv = g.constant(knots_inv_);
    } else {
      knots_inv = "0";
    }

    std::vector<casadi_int> degree(nd, 3);
    std::vector<casadi_int> mode =
      Interpolant::interpret_lookup_mode(
        lookup_modes_, knots_stacked_, knots_offset_, degree, degree);

    std::string fun_name = "casadi_blazing_" + str(nd) + "d_boor_eval";
    std::string f_ptr = "res[0]";
    std::string J_ptr = (diff_order_>=1) ? "res[1]" : "0";
    std::string H_ptr = (diff_order_>=2) ? "res[2]" : "0";

    std::string dc_ptr = "0", ddc_ptr = "0";
    if (precompute_coeff_) {
      casadi_int dc_idx = 2 + has_parametric_knots() + inv_input_;
      if (diff_order_>=1) dc_ptr = g.arg(dc_idx);
      if (diff_order_>=2) ddc_ptr = g.arg(dc_idx+1);
    }

    g << fun_name + "(" + f_ptr + ", " + J_ptr + ", " + H_ptr + ", " +
          knots_stacked + ", " +
          knots_inv + ", " +
          knots_offset + ", " +
          "arg[1], " + dc_ptr + ", " + ddc_ptr + ", " +
          "arg[0], " +
          g.constant(mode) + ", " +
          "iw, w);\n";
  }

  bool BlazingSplineFunction::has_jacobian() const {
    return diff_order_<2;
  }

  Function BlazingSplineFunction::get_jacobian(const std::string& name,
                                   const std::vector<std::string>& inames,
                                   const std::vector<std::string>& onames,
                                   const Dict& opts) const {
    casadi_int N = ndim();
    bool parametric = has_parametric_knots();
    casadi_int nk = parametric ? knots_offset_.back() : 0;
    // Per-dim cache slice = 2 (intercept,slope) + 3*n_k. See compute_knots_cache.
    casadi_int n_inv = 2 * N + 3 * nk;

    MX x = MX::sym("x", N);
    MX C = MX::sym("C", m_*nc_);
    MX knots_sym;
    if (parametric) knots_sym = MX::sym("knots", nk);
    MX inv_sym;
    if (inv_input_) inv_sym = MX::sym("inv", n_inv);

    Dict Jopts = combine(jacobian_options_, der_options_);
    Jopts = combine(opts, Jopts);
    Jopts = combine(Jopts, generate_options("jacobian"));
    Jopts["derivative_of"] = self();

    // Propagate options
    Dict child_defaults;
    child_defaults["lookup_mode"] = lookup_modes_;
    child_defaults["pedantic_mode_order"] = pedantic_mode_order_;
    child_defaults["pedantic_mode_size"]  = pedantic_mode_size_;
    Jopts = combine(Jopts, child_defaults);

    std::string fJname = name_ + "_der";

    // --- Synthesize dC/ddC tensors (coeff mode only) ---
    // C read as a tensor with a trailing output axis: each derivative tensor
    // below then holds all m outputs back to back, padded per output
    std::vector<casadi_int> coeffs_dims(N+2);
    coeffs_dims[0] = 1;
    for (casadi_int i=0; i<N; ++i) {
      coeffs_dims[i+1] = knots_offset_[i+1]-knots_offset_[i]-4;
    }
    coeffs_dims[N+1] = m_;
    std::vector<casadi_int> degree(N, 3);

    std::vector<MX> dCv;
    MX dC, ddC;
    // Per-dim degree after one derivative
    std::vector< std::vector<casadi_int> > degree_d(N);
    // Numeric derivative knots (non-parametric path); filled by derivative_coeff
    std::vector< std::vector< std::vector<double> > > knots_d_num(N);
    // Parametric per-dim knot vectors
    std::vector<MX> K_per_dim;

    if (precompute_coeff_) {
      if (parametric) {
        K_per_dim.resize(N);
        for (casadi_int i=0; i<N; ++i) {
          casadi_int off = knots_offset_[i];
          K_per_dim[i] = knots_sym(Slice(off, off + (knots_offset_[i+1]-off)));
        }
      }
      for (casadi_int i=0; i<N; ++i) {
        if (parametric) {
          dCv.push_back(derivative_coeff_mx(i, K_per_dim, degree, coeffs_dims, C));
        } else {
          dCv.push_back(BSplineCommon::derivative_coeff(
            i, knots_, degree, coeffs_dims, C, knots_d_num[i], degree_d[i]));
        }
        degree_d[i].assign(N, 3);
        degree_d[i][i] = 2;
      }
      std::vector<MX> dCp;
      for (casadi_int i=0; i<N; ++i) {
        std::vector<casadi_int> cd = coeffs_dims;
        cd[i+1] -= 1;
        dCp.push_back(pad_front(dCv[i], cd, i, 1));
      }
      dC = vertcat(dCp);

      if (diff_order_>=1) {
        // ddC ordering (must match runtime layout expected by 2d/3d_boor_eval):
        //   diagonals  (i,i) for i in [0,N),
        //   off-diags  (0,1) for N==2;  (0,1), (1,2), (2,0) for N==3.
        std::vector<std::pair<casadi_int, casadi_int>> dd_pairs;
        dd_pairs.reserve(N);
        for (casadi_int i=0; i<N; ++i) dd_pairs.emplace_back(i, i);
        if (N==2) {
          dd_pairs.emplace_back(0, 1);
        } else if (N==3) {
          dd_pairs.emplace_back(0, 1);
          dd_pairs.emplace_back(1, 2);
          dd_pairs.emplace_back(2, 0);
        }

        std::vector<MX> parts;
        parts.reserve(dd_pairs.size());
        std::vector< std::vector<double> > knots_dummy;
        std::vector<casadi_int> degree_dummy;
        for (auto& p : dd_pairs) {
          casadi_int di = p.first, dj = p.second;
          std::vector<casadi_int> cd = coeffs_dims;
          cd[di+1] -= 1;
          MX part;
          if (parametric) {
            std::vector<MX> Kd(N);
            for (casadi_int k=0; k<N; ++k) {
              casadi_int n_ki = knots_offset_[k+1]-knots_offset_[k];
              Kd[k] = (k==di) ? K_per_dim[k](Slice(1, n_ki-1)) : K_per_dim[k];
            }
            part = derivative_coeff_mx(dj, Kd, degree_d[di], cd, dCv[di]);
          } else {
            part = BSplineCommon::derivative_coeff(
              dj, knots_d_num[di], degree_d[di], cd, dCv[di],
              knots_dummy, degree_dummy);
          }
          // Pad back to the coefficient tensor layout: first along dj, then di
          cd[dj+1] -= 1;
          part = pad_front(part, cd, dj, 1);
          cd[dj+1] += 1;
          parts.push_back(pad_front(part, cd, di, 1));
        }
        ddC = vertcat(parts);
      }
    }

    // --- Create child function fJ (diff_order_+1) ---
    Function fJ;
    if (!incache(fJname, fJ)) {
      if (parametric) {
        std::vector<casadi_int> kdims(N);
        for (casadi_int i=0; i<N; ++i)
          kdims[i] = knots_offset_[i+1]-knots_offset_[i];
        fJ = Function::create(
          new BlazingSplineFunction(fJname, kdims, diff_order_+1,
            precompute_coeff_, precompute_grid_, /*inv_input=*/precompute_grid_, m_), Jopts);
      } else {
        fJ = Function::create(
          new BlazingSplineFunction(fJname, knots_, diff_order_+1,
            precompute_coeff_, precompute_grid_, m_), Jopts);
      }
      tocache(fJ);
    }

    // --- Child inputs: [x, C, [knots], [inv], [dC], [ddC]] ---
    std::vector<MX> in_child = {x, C};
    if (parametric) in_child.push_back(knots_sym);
    if (precompute_grid_ && parametric) {
      MX inv_mx = inv_input_ ? inv_sym : compute_knots_cache(knots_sym, knots_offset_);
      in_child.push_back(inv_mx);
    }
    if (precompute_coeff_) {
      in_child.push_back(dC);
      if (diff_order_ >= 1) in_child.push_back(ddC);
    }

    std::vector<MX> ret = fJ(in_child);

    // --- User-facing jacobian inputs (mirror original function inputs) ---
    std::vector<MX> jac_in = {x, C};
    std::vector<casadi_int> in_sizes = {N, m_*nc_};
    if (parametric)     { jac_in.push_back(knots_sym);        in_sizes.push_back(nk); }
    if (inv_input_)     { jac_in.push_back(inv_sym);          in_sizes.push_back(n_inv); }
    if (precompute_coeff_ && diff_order_>=1) {
      jac_in.push_back(MX(1, m_*ndc_));                       in_sizes.push_back(m_*ndc_);
    }

    // --- Jacobian outputs: for each orig output k, for each in_user, a block ---
    std::vector<MX> jac_out;
    for (casadi_int k=0; k<=diff_order_; ++k) {
      casadi_int nrows = m_;
      for (casadi_int j=0; j<k; ++j) nrows *= N;
      for (size_t j=0; j<jac_in.size(); ++j) {
        jac_out.push_back(j==0 ? ret[k+1] : MX(nrows, in_sizes[j]));
      }
    }

    // --- Append adjoint seeds (one per original output) ---
    for (casadi_int k=0; k<=diff_order_; ++k) {
      if (k==0) jac_in.push_back(MX(m_, 1));
      else if (k==1) jac_in.push_back(MX(m_, N));
      else if (k==2) jac_in.push_back(MX(m_*N, N));
    }

    return Function(name, jac_in, jac_out, inames, onames, {{"always_inline", true}});
  }

  void BlazingSplineFunction::serialize_body(SerializingStream &s) const {
    FunctionInternal::serialize_body(s);

    // Version 3: derivative coefficient inputs are zero-padded to the layout
    // of the coefficients; older streams cannot be read
    s.version("BlazingSplineFunction", 3);
    s.pack("BlazingSplineFunction::diff_order", diff_order_);
    s.pack("BlazingSplineFunction::precompute_coeff", precompute_coeff_);
    s.pack("BlazingSplineFunction::precompute_grid", precompute_grid_);
    s.pack("BlazingSplineFunction::knots", knots_);
    s.pack("BlazingSplineFunction::lookup_modes", lookup_modes_);
    s.pack("BlazingSplineFunction::parametric_knots", has_parametric_knots());
    if (has_parametric_knots()) {
      s.pack("BlazingSplineFunction::knots_offset", knots_offset_);
      s.pack("BlazingSplineFunction::inv_input", inv_input_);
    }
    s.pack("BlazingSplineFunction::pedantic_mode_order", pedantic_mode_order_);
    s.pack("BlazingSplineFunction::pedantic_mode_size", pedantic_mode_size_);
    s.pack("BlazingSplineFunction::m", m_);
  }

  BlazingSplineFunction::BlazingSplineFunction(DeserializingStream & s) : FunctionInternal(s) {
    s.version("BlazingSplineFunction", 3);
    s.unpack("BlazingSplineFunction::diff_order", diff_order_);
    s.unpack("BlazingSplineFunction::precompute_coeff", precompute_coeff_);
    s.unpack("BlazingSplineFunction::precompute_grid", precompute_grid_);
    s.unpack("BlazingSplineFunction::knots", knots_);
    s.unpack("BlazingSplineFunction::lookup_modes", lookup_modes_);
    bool parametric;
    s.unpack("BlazingSplineFunction::parametric_knots", parametric);
    if (parametric) {
      s.unpack("BlazingSplineFunction::knots_offset", knots_offset_);
      s.unpack("BlazingSplineFunction::inv_input", inv_input_);
    }
    s.unpack("BlazingSplineFunction::pedantic_mode_order", pedantic_mode_order_);
    s.unpack("BlazingSplineFunction::pedantic_mode_size", pedantic_mode_size_);
    s.unpack("BlazingSplineFunction::m", m_);
    init_derived_members();
  }

  ProtoFunction* BlazingSplineFunction::deserialize(DeserializingStream& s) {
    return new BlazingSplineFunction(s);
  }
  /// \endcond

  class BlazingSplineIncrementalSerializer {
    public:

    BlazingSplineIncrementalSerializer() : serializer(ss) {
    }

    std::string generate_id(const std::vector<MX>& a) {
      ref.insert(ref.end(), a.begin(), a.end());
      if (a.empty()) return "";

      std::vector<MX> ordered = Function::order(a);
      // First serialize may introduce unknown dependencies (e.g. sparsity)
      // and hence definitions
      // Subsequent serialization will have references instead.
      // In order to still get a match with a later common subexpression,
      // make sure that all dependencies are already defined.
      serializer.pack(ordered);
      ss.str("");
      ss.clear();
      serializer.pack(ordered);
      std::string ret = ss.str();
      ss.str("");
      ss.clear();
      return ret;
    }

    private:
      std::stringstream ss;
      // List of references to keep alive
      std::vector<MX> ref;
      SerializingStream serializer;
  };

  /// \cond INTERNAL
  void BlazingSplineFunction::merge(const std::vector<MX>& arg,
      std::vector<MX>& subs_from,
      std::vector<MX>& subs_to) const {

    Function base = self();
    for (casadi_int i=0;i<diff_order_;++i) {
      base = base->derivative_of_;
    }

    // Sort graph
    Function f("f", {}, arg, {{"allow_free", true}, {"max_io", 0}});


    std::unordered_map<std::string, std::vector<MX> > targets0;
    std::unordered_map<std::string, std::vector<MX> > targets1;
    std::vector<MX> targets2;

    BlazingSplineIncrementalSerializer ss;
    std::string key;

    // Loop over instructions
    for (int k=0; k<f.n_instructions(); ++k) {
      MX e = f.instruction_MX(k);
      if (e.is_call()) {
        Function fun = e.which_function();

        // Check if the function is a BlazingSplineFunction
        if (fun.class_name()=="BlazingSplineFunction") {
          key = ss.generate_id(e->dep_);
          // Which derivative level?
          if (fun==base) {
            targets0[key].push_back(e);
          } else if (!fun->derivative_of_.is_null() &&
                     fun->derivative_of_==base) {
            targets1[key].push_back(e);
          } else if (!fun->derivative_of_.is_null() &&
                    !fun->derivative_of_->derivative_of_.is_null() &&
                    fun->derivative_of_->derivative_of_==base) {
            targets2.push_back(e);
          }
        }
      }
    }

    // Loop over second order targets, targets2
    for (const auto& e : targets2) {

      // Compute key that matches targets1
      // Precompute: strip last arg (ddC) to match targets1's (x, C, dC)
      // NPC: all levels share the same deps (x, C), use directly
      key = precompute_coeff_ ?
        ss.generate_id(vector_init(e->dep_)) :
        ss.generate_id(e->dep_);

      // Loop over all matching target1 entries
      for (const auto& ee : targets1[key]) {
        // Mark all matches for substitution
        subs_from.push_back(ee);
        // Substitute with self
        subs_to.push_back(e);
      }

      // Compute key that matches targets0
      // Precompute coeff: strip two args (ddC, dC) to match targets0's (x, C)
      // Parametric grid: strip inv to match targets0's (x, C, K)
      // NPC: same deps already match
      if (precompute_coeff_) {
        key = ss.generate_id(vector_init(vector_init(e->dep_)));
      }

      // Loop over all matching target0 entries
      for (const auto& ee : targets0[key]) {
        // Mark all matches for substitution
        subs_from.push_back(ee);
        // Substitute with self
        subs_to.push_back(e);
      }
    }

    // Loop over first order targets, targets1
    for (const auto& ee : targets1) {
      for (const auto& e : ee.second) {
        // Compute key that matches targets0
        // Precompute coeff: strip last arg (dC) to match targets0's (x, C)
        // NPC/grid: all levels share the same deps, use directly
        key = precompute_coeff_ ?
          ss.generate_id(vector_init(e->dep_)) :
          ss.generate_id(e->dep_);

        // Loop over all matching target0 entries
        for (const auto& ee : targets0[key]) {
          // Mark all matches for substitution
          subs_from.push_back(ee);
          // Substitute with self
          subs_to.push_back(e);
        }
      }
    }

  }
  /// \endcond


} // namespace casadi
