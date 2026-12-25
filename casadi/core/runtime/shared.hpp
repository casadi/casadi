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

#include "casadi_runtime.hpp"
#include "../casadi_misc.hpp"
#include <vector>
#include <map>

#ifndef CASADI_CASADI_SHARED_HPP
#define CASADI_CASADI_SHARED_HPP

namespace casadi {
// Nonnegative dimensions whose product is n, without overflow
inline bool einstein_dim_ok(const std::vector<casadi_int>& dim, casadi_int n) {
  casadi_int p = 1;
  for (casadi_int d : dim) {
    if (d<0 || (d>0 && p>std::numeric_limits<casadi_int>::max()/d)) return false;
    p *= d;
  }
  return p==n;
}

template<typename T>
casadi_int einstein_process(const T& A, const T& B, const T& C,
  const std::vector<casadi_int>& dim_a, const std::vector<casadi_int>& dim_b, const std::vector<casadi_int>& dim_c,
  const std::vector<casadi_int>& a, const std::vector<casadi_int>& b, const std::vector<casadi_int>& c,
  std::vector<casadi_int>& iter_dims,
  std::vector<casadi_int>& strides_a, std::vector<casadi_int>& strides_b, std::vector<casadi_int>& strides_c
) {

    casadi_assert(A.is_vector() && A.is_dense(), "A must be a dense vector, got " + A.dim());
    casadi_assert(B.is_vector() && B.is_dense(), "B must be a dense vector, got " + B.dim());
    casadi_assert(C.is_vector() && C.is_dense(), "C must be a dense vector, got " + C.dim());

    // Dimension check
    casadi_assert(einstein_dim_ok(dim_a, A.numel()), "Length of A must match dim_a " + str(dim_a));
    casadi_assert(einstein_dim_ok(dim_b, B.numel()), "Length of B must match dim_b " + str(dim_b));
    casadi_assert(einstein_dim_ok(dim_c, C.numel()), "Length of C must match dim_c " + str(dim_c));

    casadi_assert(dim_a.size()==a.size(), "dim_a and a must have the same length");
    casadi_assert(dim_b.size()==b.size(), "dim_b and b must have the same length");
    casadi_assert(dim_c.size()==c.size(), "dim_c and c must have the same length");
    for (casadi_int i=0;i<a.size();++i) {
      casadi_assert(a[i]<dim_a[i], "Fixed index " + str(a[i]) + " of a out of range");
    }
    for (casadi_int i=0;i<b.size();++i) {
      casadi_assert(b[i]<dim_b[i], "Fixed index " + str(b[i]) + " of b out of range");
    }
    for (casadi_int i=0;i<c.size();++i) {
      casadi_assert(c[i]<dim_c[i], "Fixed index " + str(c[i]) + " of c out of range");
    }

    casadi_assert(c.size()<=a.size()+b.size(), "c has more indices than a and b together");

    std::map<casadi_int, casadi_int> dim_map;

    // Check if shared nodes dimensions match up
    for (casadi_int i=0;i<a.size();++i) {
      casadi_int ai = a[i];
      if (ai>=0) continue;
      auto al = dim_map.find(ai);
      if (al==dim_map.end()) {
        dim_map[ai] = dim_a[i];
      } else {
        casadi_assert(al->second==dim_a[i], "Inconsistent dimensions for index " + str(ai));
      }
    }

    for (casadi_int i=0;i<b.size();++i) {
      casadi_int bi = b[i];
      if (bi>=0) continue;
      auto bl = dim_map.find(bi);
      if (bl==dim_map.end()) {
        dim_map[bi] = dim_b[i];
      } else {
        casadi_assert(bl->second==dim_b[i], "Inconsistent dimensions for index " + str(bi));
      }
    }

    for (casadi_int i=0;i<c.size();++i) {
      casadi_int ci = c[i];
      if (ci>=0) continue;
      auto cl = dim_map.find(ci);
      if (cl==dim_map.end()) {
        dim_map[ci] = dim_c[i];
      } else {
        casadi_assert(cl->second==dim_c[i], "Inconsistent dimensions for index " + str(ci));
      }
    }

    std::vector< std::pair<casadi_int, casadi_int> > dim_map_pair;
    dim_map_pair.reserve(dim_map.size());
    for (const auto & i : dim_map) dim_map_pair.push_back(i);

    std::sort(dim_map_pair.begin(), dim_map_pair.end(),
      [](const std::pair<casadi_int, casadi_int>& a, const std::pair<casadi_int, casadi_int>& b) { return a.second < b.second;});

    std::vector<casadi_int> dim_map_keys;
    // Compute the total number of iterations needed
    casadi_int n_iter = 1;
    for (const auto& e : dim_map_pair) {
      n_iter*= e.second;
      dim_map_keys.push_back(-e.first);
      iter_dims.push_back(e.second);
    }

    strides_a.clear();
    strides_a.resize(iter_dims.size()+1);
    strides_b.clear();
    strides_b.resize(iter_dims.size()+1);
    strides_c.clear();
    strides_c.resize(iter_dims.size()+1);

    std::vector<casadi_int> lu;

    if (!dim_map_keys.empty()) lu = lookupvector(dim_map_keys);

    // Update data pointers to match indices
    casadi_int cumprod = 1;
    for (casadi_int j=0;j<a.size();++j) {
      if (a[j]<0) {
        strides_a[1+lu[-a[j]]] += cumprod;
      } else {
        strides_a[0]+=a[j]*cumprod;
      }
      cumprod*= dim_a[j];
    }
    cumprod = 1;
    for (casadi_int j=0;j<b.size();++j) {
      if (b[j]<0) {
        strides_b[1+lu[-b[j]]] += cumprod;
      } else {
        strides_b[0]+=b[j]*cumprod;
      }
      cumprod*= dim_b[j];
    }
    cumprod = 1;
    for (casadi_int j=0;j<c.size();++j) {
      if (c[j]<0) {
        strides_c[1+lu[-c[j]]] += cumprod;
      } else {
        strides_c[0]+=c[j]*cumprod;
      }
      cumprod*= dim_c[j];
    }

    return n_iter;
  }

  template<typename T>
  void Contraction(const T&a, const T& b, T& r) {
    r+= a*b;
  }

  template<> inline
  void Contraction(const bvec_t&a, const bvec_t& b, bvec_t& r) {
    r|= a | b;
  }

  template<typename T>
  void einstein_eval(casadi_int n_iter,
      const std::vector<casadi_int>& iter_dims,
      const std::vector<casadi_int>& strides_a, const std::vector<casadi_int>& strides_b, const std::vector<casadi_int>& strides_c,
      const T* a_in, const T* b_in, T* c_in) {

    if (!n_iter) return;

    casadi_int iter_dim1 = 1, iter_dim2 = 1, iter_dim3 = 1;

    casadi_int n = iter_dims.size();

    casadi_int stridea1=0, strideb1=0, stridec1=0;
    casadi_int stridea2=0, strideb2=0, stridec2=0;
    casadi_int stridea3=0, strideb3=0, stridec3=0;
    if (n>0) {
      iter_dim3 = iter_dims[n-1];
      stridea3 = strides_a[n];
      strideb3 = strides_b[n];
      stridec3 = strides_c[n];
    }
    if (n>1) {
      iter_dim2 = iter_dims[n-2];
      stridea2 = strides_a[n-1];
      strideb2 = strides_b[n-1];
      stridec2 = strides_c[n-1];
    }
    if (n>2) {
      iter_dim1 = iter_dims[n-3];
      stridea1 = strides_a[n-2];
      strideb1 = strides_b[n-2];
      stridec1 = strides_c[n-2];
    }


    const casadi_int* ptr_iter_dims = get_ptr(iter_dims);

    const casadi_int *ptr_strides_a = get_ptr(strides_a)+1;
    const casadi_int *ptr_strides_b = get_ptr(strides_b)+1;
    const casadi_int *ptr_strides_c = get_ptr(strides_c)+1;

    // Data pointers
    const T* a_perm = a_in+strides_a[0];
    const T* b_perm = b_in+strides_b[0];
    T* c_perm = c_in+strides_c[0];

    n_iter/= iter_dim1*iter_dim2*iter_dim3;

    // Main loop
    for (casadi_int i=0;i<n_iter;++i) {

      // Data pointers
      const T* a = a_perm;
      const T* b = b_perm;
      T* c = c_perm;

      // Construct indices
      casadi_int sub = i;
      for (casadi_int j=0;j<n-3;++j) {
        casadi_int ind = sub % ptr_iter_dims[j];
        a+= ptr_strides_a[j]*ind;
        b+= ptr_strides_b[j]*ind;
        c+= ptr_strides_c[j]*ind;
        sub/= ptr_iter_dims[j];
      }

      const T* a1 = a;
      const T* b1 = b;
      T* c1 = c;
      for (casadi_int i1=0;i1<iter_dim1;++i1) {
        const T* a2 = a1;
        const T* b2 = b1;
        T* c2 = c1;
        for (casadi_int i2=0;i2<iter_dim2;++i2) {
          const T* a3 = a2;
          const T* b3 = b2;
          T* c3 = c2;
          for (casadi_int i3=0;i3<iter_dim3;++i3) {
            // Perform the actual multiplication
            Contraction<T>(*a3, *b3, *c3);

            a3+= stridea3;
            b3+= strideb3;
            c3+= stridec3;
          }
          a2+= stridea2;
          b2+= strideb2;
          c2+= stridec2;
        }
        a1+= stridea1;
        b1+= strideb1;
        c1+= stridec1;
      }


    }

  }

}// namespace casadi

#endif // CASADI_CASADI_SHARED_HPP
