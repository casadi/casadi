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


#include "vector_math.hpp"
#include "casadi_misc.hpp"
#include "calculus.hpp"

#if defined(WITH_DL) && defined(__linux__) && defined(__x86_64__) && defined(__GNUC__)
#define CASADI_WITH_LIBMVEC
#include <cfenv>
#include <dlfcn.h>
#include <immintrin.h>
#endif

namespace casadi {

#ifdef CASADI_WITH_LIBMVEC

  namespace {

    typedef __m256d (*vector_unary_t)(__m256d);
    typedef __m256d (*vector_binary_t)(__m256d, __m256d);

    // The functions of glibc's libmvec that take four doubles, null if not found.
    // Loaded at run time: libmvec is absent from older systems, and grew over time.
    struct VectorLibrary {
      vector_unary_t unary[NUM_BUILT_IN_OPS] = {};
      vector_binary_t binary[NUM_BUILT_IN_OPS] = {};

      VectorLibrary() {
        if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("fma")) return;
        void* lib = dlopen("libmvec.so.1", RTLD_LAZY | RTLD_LOCAL);
        if (!lib) return;
        load(lib, unary[OP_EXP], "_ZGVdN4v_exp");
        load(lib, unary[OP_LOG], "_ZGVdN4v_log");
        load(lib, unary[OP_SIN], "_ZGVdN4v_sin");
        load(lib, unary[OP_COS], "_ZGVdN4v_cos");
        load(lib, unary[OP_TAN], "_ZGVdN4v_tan");
        load(lib, unary[OP_ASIN], "_ZGVdN4v_asin");
        load(lib, unary[OP_ACOS], "_ZGVdN4v_acos");
        load(lib, unary[OP_ATAN], "_ZGVdN4v_atan");
        load(lib, unary[OP_SINH], "_ZGVdN4v_sinh");
        load(lib, unary[OP_COSH], "_ZGVdN4v_cosh");
        load(lib, unary[OP_TANH], "_ZGVdN4v_tanh");
        load(lib, unary[OP_ASINH], "_ZGVdN4v_asinh");
        load(lib, unary[OP_ACOSH], "_ZGVdN4v_acosh");
        load(lib, unary[OP_ATANH], "_ZGVdN4v_atanh");
        load(lib, unary[OP_ERF], "_ZGVdN4v_erf");
        load(lib, unary[OP_EXPM1], "_ZGVdN4v_expm1");
        load(lib, unary[OP_LOG1P], "_ZGVdN4v_log1p");
        load(lib, binary[OP_POW], "_ZGVdN4vv_pow");
        load(lib, binary[OP_CONSTPOW], "_ZGVdN4vv_pow");
        load(lib, binary[OP_ATAN2], "_ZGVdN4vv_atan2");
        load(lib, binary[OP_HYPOT], "_ZGVdN4vv_hypot");
      }

      template<typename F>
      static void load(void* lib, F& f, const char* name) {
        f = reinterpret_cast<F>(dlsym(lib, name));
      }
    };

    // Fewer than four numbers are completed with copies of the first one, so that
    // the value of an element does not depend on its position
    __attribute__((target("avx2,fma")))
    inline __m256d load4(const double* x, casadi_int inc, casadi_int n) {
      if (inc == 0) return _mm256_set1_pd(*x);
      if (n >= 4) return _mm256_loadu_pd(x);
      return _mm256_setr_pd(x[0], x[n > 1 ? 1 : 0], x[n > 2 ? 2 : 0], x[0]);
    }

    __attribute__((target("avx2,fma")))
    inline void store4(double* f, __m256d v, casadi_int n) {
      if (n >= 4) {
        _mm256_storeu_pd(f, v);
      } else {
        double t[4];
        _mm256_storeu_pd(t, v);
        for (casadi_int i = 0; i < n; ++i) f[i] = t[i];
      }
    }

    __attribute__((target("avx2,fma")))
    void eval_unary(vector_unary_t fun, const double* x, double* f, casadi_int n) {
      for (casadi_int i = 0; i < n; i += 4) {
        store4(f + i, fun(load4(x + i, 1, n - i)), n - i);
      }
    }

    __attribute__((target("avx2,fma")))
    void eval_binary(vector_binary_t fun, const double* x, casadi_int incx,
        const double* y, casadi_int incy, double* f, casadi_int n) {
      for (casadi_int i = 0; i < n; i += 4) {
        store4(f + i, fun(load4(x + incx*i, incx, n - i), load4(y + incy*i, incy, n - i)), n - i);
      }
    }

  } // namespace

  bool vector_math(casadi_int op, const double* x, casadi_int incx,
      const double* y, casadi_int incy, double* f, casadi_int n) {
    if (n < 4) return false;
    if (op < 0 || op >= NUM_BUILT_IN_OPS) return false;
    static const VectorLibrary lib;
    if (!lib.unary[op] && !lib.binary[op]) return false;
    // libmvec is only accurate when rounding to nearest
    if (std::fegetround() != FE_TONEAREST) return false;
    if (lib.unary[op]) {
      eval_unary(lib.unary[op], x, f, n);
    } else {
      eval_binary(lib.binary[op], x, incx, y, incy, f, n);
    }
    return true;
  }

#else // CASADI_WITH_LIBMVEC

  bool vector_math(casadi_int, const double*, casadi_int,
      const double*, casadi_int, double*, casadi_int) {
    return false;
  }

#endif // CASADI_WITH_LIBMVEC

} // namespace casadi
