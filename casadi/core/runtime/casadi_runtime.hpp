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


#ifndef CASADI_CASADI_RUNTIME_HPP
#define CASADI_CASADI_RUNTIME_HPP

#include "../calculus.hpp"
#ifndef SWIG
#include <casadi/core/casadi_export.h>
#endif // SWIG

#define CASADI_PREFIX(ID) casadi_##ID
#define CASADI_CAST(TYPE, ARG) static_cast<TYPE>(ARG)

/// \cond INTERNAL
namespace casadi {
  /// COPY: y <-x
  template<typename T1>
  void casadi_copy(const T1* x, casadi_int n, T1* y);

  /// SWAP: x <-> y
  template<typename T1>
  void casadi_swap(casadi_int n, T1* x, casadi_int inc_x, T1* y, casadi_int inc_y);

  /// Sparse copy: y <- x, w work vector (length >= number of rows)
  template<typename T1>
  void casadi_project(const T1* x, const casadi_int* sp_x, T1* y, const casadi_int* sp_y, T1* w);

  /// Convert sparse to dense
  template<typename T1, typename T2>
  void casadi_densify(const T1* x, const casadi_int* sp_x, T2* y, casadi_int tr);

  /// Convert dense to sparse
  template<typename T1, typename T2>
  void casadi_sparsify(const T1* x, T2* y, const casadi_int* sp_y, casadi_int tr);

  /// SCAL: x <- alpha*x
  template<typename T1>
  void casadi_scal(casadi_int n, T1 alpha, T1* x);

  /// AXPY: y <- a*x + y
  template<typename T1>
  void casadi_axpy(casadi_int n, T1 alpha, const T1* x, T1* y);

  /// Inner product
  template<typename T1>
  T1 casadi_dot(casadi_int n, const T1* x, const T1* y);

  /// Largest bound violation
  template<typename T1>
  T1 casadi_max_viol(casadi_int n, const T1* x, const T1* lb, const T1* ub);

  /// Sum of bound violations
  template<typename T1>
  T1 casadi_sum_viol(casadi_int n, const T1* x, const T1* lb, const T1* ub);

  /// IAMAX: index corresponding to the entry with the largest absolute value
  template<typename T1>
  casadi_int casadi_iamax(casadi_int n, const T1* x, casadi_int inc_x);

  /// CLEAR: x <- 0
  template<typename T1>
  void casadi_clear(T1* x, casadi_int n);

  /// FILL: x <- alpha
  template<typename T1>
  void casadi_fill(T1* x, casadi_int n, T1 alpha);

  /// Sparse matrix-matrix multiplication: z <- z + x*y
  template<typename T1>
  void casadi_mtimes(const T1* x, const casadi_int* sp_x, const T1* y, const casadi_int* sp_y,
                             T1* z, const casadi_int* sp_z, T1* w, casadi_int tr);

  /// Dense matrix-matrix multiplication: z <- z + x*y (column-major)
  template<typename T1>
  void casadi_mtimes_dense(const T1* x, casadi_int nrow_x, casadi_int ncol_x,
                           const T1* y, casadi_int ncol_y, T1* z, casadi_int tr);

  /// Dense * sparse matrix multiplication: z <- z + x*y (z, x dense col-major)
  template<typename T1>
  void casadi_mtimes_dense_sparse(const T1* x, casadi_int nrow_x,
                                  const T1* y, const casadi_int* sp_y, T1* z);

  /// Sparse matrix-vector multiplication: z <- z + x*y
  template<typename T1>
  void casadi_mv(const T1* x, const casadi_int* sp_x, const T1* y, T1* z, casadi_int tr);

  /// Linear solve, upper triangular matrix, optionally transposed or unity diagonal (1 - R)
  template<typename T1>
  void casadi_triusolve(const casadi_int* sp_a, const T1* nz_a, T1* x, int tr, int unity,
      casadi_int nrhs);

  /// Linear solve, lower triangular matrix, optionally transposed or unity diagonal (1 - L)
  template<typename T1>
  void casadi_trilsolve(const casadi_int* sp_a, const T1* nz_a, T1* x, int tr, int unity,
      casadi_int nrhs);

  /// TRANS: y <- trans(x) , w work vector (length >= rows x)
  template<typename T1>
  void casadi_trans(const T1* x, const casadi_int* sp_x, T1* y, const casadi_int* sp_y,
                    casadi_int* tmp);

  /// NORM_1: ||x||_1 -> return
  template<typename T1>
  T1 casadi_norm_1(casadi_int n, const T1* x);

  /// NORM_2: ||x||_2 -> return
  template<typename T1>
  T1 casadi_norm_2(casadi_int n, const T1* x);

#if !defined(SWIG) && defined(CASADI_L1_BLAS)
  typedef void   (*casadi_daxpy_t)(casadi_int, double, const double*, double*);
  typedef double (*casadi_ddot_t )(casadi_int, const double*, const double*);
  typedef void   (*casadi_dscal_t)(casadi_int, double, double*);
  typedef double (*casadi_dnrm2_t)(casadi_int, const double*);
  typedef double (*casadi_dasum_t)(casadi_int, const double*);
  typedef void   (*casadi_dcopy_t)(const double*, casadi_int, double*);
  extern CASADI_EXPORT casadi_daxpy_t casadi_daxpy_hook;
  extern CASADI_EXPORT casadi_ddot_t  casadi_ddot_hook;
  extern CASADI_EXPORT casadi_dscal_t casadi_dscal_hook;
  extern CASADI_EXPORT casadi_dnrm2_t casadi_dnrm2_hook;
  extern CASADI_EXPORT casadi_dasum_t casadi_dasum_hook;
  extern CASADI_EXPORT casadi_dcopy_t casadi_dcopy_hook;
  inline void casadi_axpy(casadi_int n, double alpha, const double* x, double* y) {
    if (casadi_daxpy_hook) { casadi_daxpy_hook(n, alpha, x, y); return; }
    casadi_axpy<double>(n, alpha, x, y);
  }
  inline double casadi_dot(casadi_int n, const double* x, const double* y) {
    if (casadi_ddot_hook) return casadi_ddot_hook(n, x, y);
    return casadi_dot<double>(n, x, y);
  }
  inline void casadi_scal(casadi_int n, double alpha, double* x) {
    if (casadi_dscal_hook) { casadi_dscal_hook(n, alpha, x); return; }
    casadi_scal<double>(n, alpha, x);
  }
  inline double casadi_norm_2(casadi_int n, const double* x) {
    if (casadi_dnrm2_hook) return casadi_dnrm2_hook(n, x);
    return casadi_norm_2<double>(n, x);
  }
  inline double casadi_norm_1(casadi_int n, const double* x) {
    if (casadi_dasum_hook) return casadi_dasum_hook(n, x);
    return casadi_norm_1<double>(n, x);
  }
  inline void casadi_copy(const double* x, casadi_int n, double* y) {
    if (casadi_dcopy_hook) { casadi_dcopy_hook(x, n, y); return; }
    casadi_copy<double>(x, n, y);
  }
#endif // !SWIG && CASADI_L1_BLAS

  /** Inf-norm of a vector *
      Returns the largest element in absolute value
   */
  template<typename T1>
  T1 casadi_norm_inf(casadi_int n, const T1* x);

  /** Inf-norm of a Matrix-matrix product,*
   * \param dwork  A real work vector that you must allocate
   *               Minimum size: y.size1()
   * \param iwork  A integer work vector that you must allocate
   *               Minimum size: y.size1()+x.size2()+1
   */
  template<typename T1>
  T1 casadi_norm_inf_mul(const T1* x, const casadi_int* sp_x, const T1* y, const casadi_int* sp_y,
                             T1* dwork, casadi_int* iwork);

  /** Calculates dot(x, mul(A, y)) */
  template<typename T1>
  T1 casadi_bilin(const T1* A, const casadi_int* sp_A, const T1* x, const T1* y);

  /** Calculates Calculates nonzeros of kronecker product */
  template<typename T1>
  void casadi_kron(const T1* a, const casadi_int* sp_a, const T1* b, const casadi_int* sp_b, T1* r);

  /** Kron, both operands dense */
  template<typename T1>
  void casadi_kron_dense(const T1* a, casadi_int mA, casadi_int nA,
                         const T1* b, casadi_int mB, casadi_int nB, T1* r);

  /** Kron, dense a + sparse b */
  template<typename T1>
  void casadi_kron_dense_sparse(const T1* a, casadi_int mA, casadi_int nA,
                                const T1* b, const casadi_int* sp_b, T1* r);

  /** Kron, sparse a + dense b */
  template<typename T1>
  void casadi_kron_sparse_dense(const T1* a, const casadi_int* sp_a,
                                const T1* b, casadi_int mB, casadi_int nB, T1* r);

  /** Kron contraction (inner): contract M's inner block axes against b */
  template<typename T1>
  void casadi_kron_contract_inner(const T1* m, const casadi_int* sp_m,
                                  const T1* b, const casadi_int* sp_b,
                                  T1* y, const casadi_int* sp_y, T1* w);

  /** Kron contraction (inner), all dense */
  template<typename T1>
  void casadi_kron_contract_inner_dense(const T1* m, casadi_int mA, casadi_int nA,
                                        const T1* b, casadi_int mB, casadi_int nB,
                                        T1* y);

  /** Kron contraction (inner), m dense + b sparse */
  template<typename T1>
  void casadi_kron_contract_inner_dense_sparse(const T1* m, casadi_int mA, casadi_int nA,
                                               const T1* b, const casadi_int* sp_b,
                                               T1* y);

  /** Kron contraction (inner), m sparse + b dense */
  template<typename T1>
  void casadi_kron_contract_inner_sparse_dense(const T1* m, const casadi_int* sp_m,
                                               const T1* b, casadi_int mB, casadi_int nB,
                                               T1* y, const casadi_int* sp_y);

  /** Kron contraction (outer): contract M's outer block axes against a */
  template<typename T1>
  void casadi_kron_contract_outer(const T1* m, const casadi_int* sp_m,
                                  const T1* a, const casadi_int* sp_a,
                                  T1* y, const casadi_int* sp_y, T1* w);

  /** Kron contraction (outer), all dense */
  template<typename T1>
  void casadi_kron_contract_outer_dense(const T1* m, casadi_int mB, casadi_int nB,
                                        const T1* a, casadi_int mA, casadi_int nA,
                                        T1* y);

  /** Kron contraction (outer), m dense + a sparse */
  template<typename T1>
  void casadi_kron_contract_outer_dense_sparse(const T1* m, casadi_int mB, casadi_int nB,
                                               const T1* a, const casadi_int* sp_a,
                                               T1* y);

  /** Kron contraction (outer), m sparse + a dense */
  template<typename T1>
  void casadi_kron_contract_outer_sparse_dense(const T1* m, const casadi_int* sp_m,
                                               const T1* a, casadi_int mA, casadi_int nA,
                                               T1* y, const casadi_int* sp_y);

  /// Adds a multiple alpha/2 of the outer product mul(x, trans(x)) to A
  template<typename T1>
  void casadi_rank1(T1* A, const casadi_int* sp_A, T1 alpha, const T1* x);

  /// Get the nonzeros for the upper triangular half
  template<typename T1>
  void casadi_getu(const T1* x, const casadi_int* sp_x, T1* v);

  /// Evaluate a polynomial
  template<typename T1>
  T1 casadi_polyval(const T1* p, casadi_int n, T1 x);

  // Loop over corners of a hypercube
  casadi_int casadi_flip(casadi_int* corner, casadi_int ndim);

  // Find the interval to which a value belongs
  template<typename T1>
  casadi_int casadi_low(T1 x, const T1* grid, casadi_int ng, casadi_int lookup_mode);

  // Get weights for the multilinear interpolant
  template<typename T1>
  void casadi_interpn_weights(casadi_int ndim, const T1* grid, const casadi_int* offset,
                                      const T1* x, T1* alpha, casadi_int* index);

  // Get coefficients for the multilinear interpolant
  template<typename T1>
  T1 casadi_interpn_interpolate(casadi_int ndim, const casadi_int* offset, const T1* values,
                                        const T1* alpha, const casadi_int* index,
                                        const casadi_int* corner, T1* coeff);

  // Multilinear interpolant
  template<typename T1>
  T1 casadi_interpn(casadi_int ndim, const T1* grid, const casadi_int* offset, const T1* values,
                            const T1* x, casadi_int* iw, T1* w);

  // Multilinear interpolant - calculate gradient
  template<typename T1>
  void casadi_interpn_grad(T1* grad, casadi_int ndim, const T1* grid, const casadi_int* offset,
                                   const T1* values, const T1* x, casadi_int* iw, T1* w);

  // De boor single basis evaluation
  template<typename T1>
  void casadi_de_boor(T1 x, const T1* knots, casadi_int n_knots, casadi_int degree, T1* boor);

  // Tensor times vector (ttv) in all modes — recursive multi-mode contraction
  template<typename T1>
  void casadi_tensor_ttv(T1* ret, casadi_int dim, casadi_int n_dims,
      const T1* all_w, const casadi_int* w_offset,
      const casadi_int* starts, const casadi_int* strides,
      const T1* c, casadi_int m,
      T1 weight, casadi_int offset);

  // De boor nd evaluation
  template<typename T1>
  void casadi_nd_boor_eval(T1* ret, casadi_int n_dims, const T1* knots, const casadi_int* offset,
                            const casadi_int* degree, const casadi_int* strides, const T1* c,
                            casadi_int m,
                            const T1* x, const casadi_int* lookup_mode, casadi_int* iw, T1* w);

  // Smooth hat function (SHF) spline
  template<typename T1>
  T1 casadi_shf_bernstein(casadi_int k, casadi_int p, T1 t, const T1* ctrl, T1* beta);

  template<typename T1>
  void casadi_shf_axis(casadi_int k, const T1* g, casadi_int ng, const T1* inv_h,
      T1 x, T1 epsilon, casadi_int p, casadi_int width, casadi_int lookup_mode,
      casadi_int* start, T1* w, const T1* ctrl, T1* beta);

  template<typename T1>
  void casadi_shf_ttv_multi(T1* ret, casadi_int dim, casadi_int ndim, const T1* all_w,
      const casadi_int* width, const casadi_int* starts, const casadi_int* strides,
      const casadi_int* wofs, casadi_int nb,
      const T1* c, casadi_int m, casadi_int offset, T1* W);

  template<typename T1>
  void casadi_shf_eval_multi(T1* ret, casadi_int ndim, const T1* grid,
      const casadi_int* offset, const T1* inv_h, const casadi_int* width,
      const casadi_int* strides, const T1* c, casadi_int m, const T1* x,
      const T1* epsilon, casadi_int eps_stride,
      casadi_int k, const T1* ctrl, const casadi_int* multi, casadi_int nb, casadi_int P,
      const casadi_int* lookup_mode, casadi_int* iw, T1* w);

  template<typename T1>
  T1 casadi_mmax(const T1* x, casadi_int n, T1 is_dense);

  template<typename T1>
  T1 casadi_mmin(const T1* x, casadi_int n, casadi_int is_dense);

  template<typename T1>
  T1 casadi_vfmax(const T1* x, casadi_int n, T1 r);

  template<typename T1>
  T1 casadi_vfmin(const T1* x, casadi_int n, T1 r);

  // Alias names
  inline void casadi_fill_casadi_int(casadi_int* x, casadi_int n, casadi_int alpha) {
    casadi_fill(x, n, alpha);
  }

  // Alias names
  inline void casadi_clear_casadi_int(casadi_int* x, casadi_int n) {
    casadi_clear(x, n);
  }

  template<typename T1>
  void casadi_bound_consistency(casadi_int n, T1* x, T1* lam,
                                 const T1* lbx, const T1* ubx);

  // Numerically accurate logsumexp
  template<typename T1>
  T1 casadi_logsumexp(const T1* x, casadi_int n);

  template <class T1>
  struct casadi_newton_data;

  // Newton step
  template<typename T1>
  int casadi_newton(casadi_newton_data<T1>* d);

  // Dense matrix multiplication
  #define CASADI_GEMM_NT(M, N, K, A, LDA, B, LDB, C, LDC) \
    for (i=0, rr=C; i<M; ++i) \
      for (j=0; j<N; ++j, ++rr) \
        for (k=0, ss=A+i*LDA, tt=B+j*LDB; k<K; ++k) \
          *rr += *ss++**tt++;

 // Template function implementations
  #include "casadi_copy.hpp"
  #include "casadi_cvx.hpp"
  #include "casadi_swap.hpp"
  #include "casadi_project.hpp"
  #include "casadi_tri_project.hpp"
  #include "casadi_densify.hpp"
  #include "casadi_sparsify.hpp"
  #include "casadi_scal.hpp"
  #include "casadi_iamax.hpp"
  #include "casadi_axpy.hpp"
  #include "casadi_dot.hpp"
  #include "casadi_kron.hpp"
  #include "casadi_kron_dense.hpp"
  #include "casadi_kron_dense_sparse.hpp"
  #include "casadi_kron_sparse_dense.hpp"
  #include "casadi_kron_contract_inner.hpp"
  #include "casadi_kron_contract_inner_dense.hpp"
  #include "casadi_kron_contract_inner_dense_sparse.hpp"
  #include "casadi_kron_contract_inner_sparse_dense.hpp"
  #include "casadi_kron_contract_outer.hpp"
  #include "casadi_kron_contract_outer_dense.hpp"
  #include "casadi_kron_contract_outer_dense_sparse.hpp"
  #include "casadi_kron_contract_outer_sparse_dense.hpp"
  #include "casadi_clear.hpp"
  #include "casadi_clip_max.hpp"
  #include "casadi_clip_min.hpp"
  #include "casadi_fill.hpp"
  #include "casadi_max_viol.hpp"
  #include "casadi_mmin.hpp"
  #include "casadi_mmax.hpp"
  #include "casadi_vfmin.hpp"
  #include "casadi_vfmax.hpp"
  #include "casadi_vector_fmin.hpp"
  #include "casadi_vector_fmax.hpp"
  #include "casadi_sum_viol.hpp"
  #include "casadi_mtimes.hpp"
  #include "casadi_mtimes_dense.hpp"
  #include "casadi_mtimes_dense_sparse.hpp"
  #include "casadi_mv.hpp"
  #include "casadi_trilsolve.hpp"
  #include "casadi_triusolve.hpp"
  #include "casadi_trans.hpp"
  #include "casadi_norm_1.hpp"
  #include "casadi_norm_2.hpp"
  #include "casadi_norm_inf.hpp"
  #include "casadi_masked_norm_inf.hpp"
  #include "casadi_norm_inf_mul.hpp"
  #include "casadi_bilin.hpp"
  #include "casadi_rank1.hpp"
  #include "casadi_low.hpp"
  #include "casadi_flip.hpp"
  #include "casadi_polyval.hpp"
  #include "casadi_de_boor.hpp"
  #include "casadi_tensor_ttv.hpp"
  #include "casadi_nd_boor_eval.hpp"
  #include "casadi_nd_boor_dual_eval.hpp"
  #include "casadi_shf_eval.hpp"
  #include "casadi_interpn_weights.hpp"
  #include "casadi_interpn_interpolate.hpp"
  #include "casadi_interpn.hpp"
  #include "casadi_interpn_grad.hpp"
  #include "casadi_mv_dense.hpp"
  #include "casadi_finite_diff.hpp"
  #include "casadi_file_slurp.hpp"
  #include "casadi_ldl.hpp"
  #include "casadi_qr.hpp"
  #include "casadi_det.hpp"
  #include "casadi_qp.hpp"
  #include "casadi_qrqp.hpp"
  #include "casadi_kkt.hpp"
  #include "casadi_ipqp.hpp"
  #include "casadi_ivp.hpp"
  #include "casadi_ivp_adapt.hpp"
  #include "casadi_ivp_event.hpp"
  #include "casadi_rosenbrock.hpp"
  #include "casadi_erk.hpp"
  #include "casadi_oracle.hpp"
  #include "casadi_nlp.hpp"
  #include "casadi_sqpmethod.hpp"
  #include "casadi_feasiblesqpmethod.hpp"
  #include "casadi_bfgs.hpp"
  #include "casadi_regularize.hpp"
  #include "casadi_newton.hpp"
  #include "casadi_bound_consistency.hpp"
  #include "casadi_lsqr.hpp"
  #include "casadi_dense_lsqr.hpp"
  #include "casadi_cache.hpp"
  #include "casadi_convexify.hpp"
  #include "casadi_socp.hpp"
  #include "casadi_logsumexp.hpp"
  #include "casadi_sum.hpp"
  #include "casadi_sum1.hpp"
  #include "casadi_repsum.hpp"
  #include "casadi_repmat.hpp"
  #include "casadi_repsum_blocks.hpp"
  #include "casadi_repmat_blocks.hpp"
  #include "casadi_sum12.hpp"
  #include "casadi_sparsity.hpp"
  #include "casadi_jac.hpp"
  #include "casadi_oracle_callback.hpp"
  #include "casadi_ocp_block.hpp"
  #include "casadi_scaled_copy.hpp"
} // namespace casadi

/// \endcond

#endif // CASADI_CASADI_RUNTIME_HPP
