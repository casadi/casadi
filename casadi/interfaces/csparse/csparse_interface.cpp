/*
 *    This file is part of CasADi.
 *
 *    CasADi -- A symbolic framework for dynamic optimization.
 *    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl,
 *                            KU Leuven. All rights reserved.
 *    Copyright (C) 2011-2014 Greg Horn
 *    Copyright (C) 2018 Robert Bosch GmbH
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


#include "csparse_interface.hpp"
#include "casadi/core/global_options.hpp"

/// \cond INTERNAL
namespace casadi {

namespace {
  // Determinant of a permutation matrix: +1 or -1 (identity if p is null)
  template<typename I>
  double perm_det(const I* p, casadi_int n) {
    if (p==nullptr) return 1;
    double ret = 1;
    std::vector<bool> visited(n, false);
    for (casadi_int i=0; i<n; ++i) {
      if (visited[i]) continue;
      // An even cycle length flips the sign
      casadi_int len = 0;
      for (casadi_int j=i; !visited[j]; j=p[j]) {
        visited[j] = true;
        len++;
      }
      if (len % 2 == 0) ret = -ret;
    }
    return ret;
  }
} // namespace

  extern "C"
  int CASADI_LINSOL_CSPARSE_EXPORT
  casadi_register_linsol_csparse(LinsolInternal::Plugin* plugin) {
    plugin->creator = CsparseInterface::creator;
    plugin->name = "csparse";
    plugin->doc = CsparseInterface::meta_doc.c_str();
    plugin->version = CASADI_VERSION;
    plugin->options = &CsparseInterface::options_;
    plugin->deserialize = &CsparseInterface::deserialize;
    return 0;
  }

  extern "C"
  void CASADI_LINSOL_CSPARSE_EXPORT casadi_load_linsol_csparse() {
    LinsolInternal::registerPlugin(casadi_register_linsol_csparse);
  }

  CsparseInterface::CsparseInterface(const std::string& name, const Sparsity& sp)
    : LinsolInternal(name, sp) {
  }

  CsparseInterface::~CsparseInterface() {
    clear_mem();
  }

  CsparseMemory::~CsparseMemory() {
    if (this->S) cs_sfree(this->S);
    if (this->N) cs_nfree(this->N);
  }

  void CsparseInterface::init(const Dict& opts) {
    // Call the init method of the base class
    LinsolInternal::init(opts);
  }

  int CsparseInterface::init_mem(void* mem) const {
    if (LinsolInternal::init_mem(mem)) return 1;
    auto m = static_cast<CsparseMemory*>(mem);

    m->N = nullptr;
    m->S = nullptr;
    m->A.nzmax = this->nnz();  // maximum number of entries
    m->A.m = this->nrow(); // number of rows
    m->A.n = this->ncol(); // number of columns
    m->colind.resize(this->ncol()+1);
    m->row.resize(this->nnz());
    copy_vector(this->colind(), m->colind);
    copy_vector(this->row(), m->row);
    m->A.p = get_ptr(m->colind); // row pointers (size n+1)
    m->A.i = get_ptr(m->row); // row pointers (size n+1)
    m->A.x = nullptr; // numerical values, size nzmax
    m->A.nz = -1; // of entries in triplet matrix, -1 for compressed-column

    // Temporary
    m->temp_.resize(m->A.n);
    return 0;
  }

  int CsparseInterface::sfact(void* mem, const double* A) const {
    auto m = static_cast<CsparseMemory*>(mem);

    // Set the nonzeros of the matrix
    m->A.x = const_cast<double*>(A);

    // ordering and symbolic analysis
    casadi_int order = 0; // ordering?
    if (m->S) cs_sfree(m->S);
    m->S = cs_sqr(order, &m->A, 0);
    return 0;
  }

  int CsparseInterface::nfact(void* mem, const double* A) const {
    auto m = static_cast<CsparseMemory*>(mem);

    // Set the nonzeros of the matrix
    m->A.x = const_cast<double*>(A);

    // Make sure that all entries of the linear system are valid
    for (casadi_int k=0; k<this->nnz(); ++k) {
      casadi_assert(!isnan(A[k]),
        "Nonzero " + str(k) + " is not-a-number");
      casadi_assert(!isinf(A[k]),
        "Nonzero " + str(k) + " is infinite");
    }

    if (verbose_) {
      uout() << "CsparseInterface::prepare: numeric factorization" << std::endl;
      uout() << "linear system to be factorized = " << std::endl;
      DM(sp_, std::vector<double>(A, A+nnz())).print_sparse(uout());
    }

    double tol = 1e-8;

    if (m->N) cs_nfree(m->N);
    m->N = cs_lu(&m->A, m->S, tol) ;                 // numeric LU factorization
    if (m->N==nullptr) {
      DM temp(sp_, std::vector<double>(A, A+nnz()));
      temp = sparsify(temp);
      if (temp.sparsity().is_singular()) {
        std::stringstream ss;
        ss << "CsparseInterface::prepare: factorization failed due to matrix"
          " being singular. Matrix contains numerical zeros which are "
            "structurally non-zero. Promoting these zeros to be structural "
            "zeros, the matrix was found to be structurally rank deficient."
            " sprank: " << sprank(temp.sparsity()) << " <-> " << temp.size2() << std::endl;
        if (verbose_) {
          ss << "Sparsity of the linear system: " << std::endl;
          sp_.disp(ss, true); // print detailed
        }
        throw CasadiException(ss.str());
      } else {
        std::stringstream ss;
        ss << "CsparseInterface::prepare: factorization failed, check if Jacobian is singular"
           << std::endl;
        if (verbose_) {
          ss << "Sparsity of the linear system: " << std::endl;
          sp_.disp(ss, true); // print detailed
        }
        throw CasadiException(ss.str());
      }
    }
    casadi_assert_dev(m->N!=nullptr);
    return 0;
  }

  int CsparseInterface::solve(void* mem, const double* A, double* x,
      casadi_int nrhs, bool tr) const {
    auto m = static_cast<CsparseMemory*>(mem);
    casadi_assert_dev(m->N!=nullptr);

    double *t = &m->temp_.front();

    for (casadi_int k=0; k<nrhs; ++k) {
      if (tr) {
        cs_pvec(m->S->q, x, t, m->A.n) ;       // t = P2*b
        casadi_assert_dev(m->N->U!=nullptr);
        cs_utsolve(m->N->U, t) ;              // t = U'\t
        cs_ltsolve(m->N->L, t) ;              // t = L'\t
        cs_pvec(m->N->pinv, t, x, m->A.n) ;    // x = P1*t
      } else {
        cs_ipvec(m->N->pinv, x, t, m->A.n) ;   // t = P1\b
        cs_lsolve(m->N->L, t) ;               // t = L\t
        cs_usolve(m->N->U, t) ;               // t = U\t
        cs_ipvec(m->S->q, t, x, m->A.n) ;      // x = P2\t
      }
      x += ncol();
    }
    return 0;
  }

  double CsparseInterface::det(void* mem, const double* A) const {
    /**
     * The code below uses an LU factorization routine from CSparse.
     * Suppose the input matrix is called A, the LU factorization will return L, U, P such
     * that: L*U = A, with L a lower-triangular matrix, U an upper-triangular matrix.
     * 
     * The determinant of A is equal to the product of the diagonal elements of L times 
     * the product of the diagonal elements of U.
     * 
     * Note: CSparse permutes A as follows:
     *   A = P^-1*L*U*Q with det(P^-1)*det(Q)=+-1.
     * 
     */

    auto m = static_cast<CsparseMemory*>(mem);

    // Determinant of L
    double detL = 1;
    for (int i=0; i<m->N->L->n; ++i) {
      for (int ii=m->N->L->p[i]; ii < m->N->L->p[i+1]; ++ii) {
        if (i == m->N->L->i[ii]) detL *= m->N->L->x[ii];
      }
    }

    // Determinant of U
    double detU = 1;
    for (int i=0; i<m->N->U->n; ++i) {
      for (int ii=m->N->U->p[i]; ii < m->N->U->p[i+1]; ++ii) {
        if (i == m->N->U->i[ii]) detU *= m->N->U->x[ii];
      }
    }

    return detL*detU*perm_det(m->N->pinv, m->A.n)*perm_det(m->S->q, m->A.n);
  }

} // namespace casadi
/// \endcond
