//
//    MIT No Attribution
//
//    Copyright (C) 2010-2023 Joel Andersson, Joris Gillis, Moritz Diehl, KU Leuven.
//
//    Permission is hereby granted, free of charge, to any person obtaining a copy of this
//    software and associated documentation files (the "Software"), to deal in the Software
//    without restriction, including without limitation the rights to use, copy, modify,
//    merge, publish, distribute, sublicense, and/or sell copies of the Software, and to
//    permit persons to whom the Software is furnished to do so.
//
//    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED,
//    INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A
//    PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
//    HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
//    OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE
//    SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
//


// C-REPLACE "casadi_triusolve_use_multirhs<T1>(x, nrhs)" "nrhs >= 4"

// SYMBOL "triusolve_single"
template<typename T1>
void casadi_triusolve_single(const casadi_int* sp_a, const T1* nz_a, T1* x,
    int tr, int unity) {
  casadi_int ncol, c, k;
  const casadi_int *colind, *row;
  ncol = sp_a[1];
  colind = sp_a + 2;
  row = colind + ncol + 1;
  if (unity) {
    if (tr) {
      for (c = 0; c < ncol; ++c) {
        casadi_int k_start = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k_start && row[k_end - 1] == c) --k_end;
        T1 s = x[c];
        for (k = k_start; k < k_end; ++k) s += nz_a[k] * x[row[k]];
        x[c] = s;
      }
    } else {
      for (c = ncol; c-- > 0; ) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) --k_end;
        T1 xc = x[c];
        for (; k < k_end; ++k) x[row[k]] += nz_a[k] * xc;
      }
    }
  } else {
    if (tr) {
      for (c = 0; c < ncol; ++c) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        int has_diag = (k_end > k && row[k_end - 1] == c);
        T1 d = has_diag ? nz_a[--k_end] : 0;
        T1 s = x[c];
        for (; k < k_end; ++k) s -= nz_a[k] * x[row[k]];
        if (has_diag) s /= d;
        x[c] = s;
      }
    } else {
      for (c = ncol; c-- > 0; ) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) x[c] /= nz_a[--k_end];
        T1 xc = x[c];
        for (; k < k_end; ++k) x[row[k]] -= nz_a[k] * xc;
      }
    }
  }
}

// SYMBOL "triusolve_block8"
template<typename T1>
void casadi_triusolve_block8(const casadi_int* sp_a, const T1* nz_in,
    T1* x_in, int tr, int unity, casadi_int rhs) {
  casadi_int nrow, ncol, c, k;
  const casadi_int *colind, *row;
  nrow = sp_a[0];
  ncol = sp_a[1];
  colind = sp_a + 2;
  row = colind + ncol + 1;
#if defined(__cplusplus) && (defined(__GNUC__) || defined(__clang__))
  const T1* __restrict__ nz_a = nz_in;
  T1* __restrict__ x0 = x_in + (rhs + 0) * nrow;
  T1* __restrict__ x1 = x_in + (rhs + 1) * nrow;
  T1* __restrict__ x2 = x_in + (rhs + 2) * nrow;
  T1* __restrict__ x3 = x_in + (rhs + 3) * nrow;
  T1* __restrict__ x4 = x_in + (rhs + 4) * nrow;
  T1* __restrict__ x5 = x_in + (rhs + 5) * nrow;
  T1* __restrict__ x6 = x_in + (rhs + 6) * nrow;
  T1* __restrict__ x7 = x_in + (rhs + 7) * nrow;
#else
  const T1* nz_a = nz_in;
  T1* x0 = x_in + (rhs + 0) * nrow;
  T1* x1 = x_in + (rhs + 1) * nrow;
  T1* x2 = x_in + (rhs + 2) * nrow;
  T1* x3 = x_in + (rhs + 3) * nrow;
  T1* x4 = x_in + (rhs + 4) * nrow;
  T1* x5 = x_in + (rhs + 5) * nrow;
  T1* x6 = x_in + (rhs + 6) * nrow;
  T1* x7 = x_in + (rhs + 7) * nrow;
#endif
  if (unity) {
    if (tr) {
      for (c = 0; c < ncol; ++c) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) --k_end;
        T1 s0 = x0[c], s1 = x1[c], s2 = x2[c], s3 = x3[c];
        T1 s4 = x4[c], s5 = x5[c], s6 = x6[c], s7 = x7[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          s0 += a * x0[r]; s1 += a * x1[r]; s2 += a * x2[r]; s3 += a * x3[r];
          s4 += a * x4[r]; s5 += a * x5[r]; s6 += a * x6[r]; s7 += a * x7[r];
        }
        x0[c] = s0; x1[c] = s1; x2[c] = s2; x3[c] = s3;
        x4[c] = s4; x5[c] = s5; x6[c] = s6; x7[c] = s7;
      }
    } else {
      for (c = ncol; c-- > 0; ) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) --k_end;
        T1 v0 = x0[c], v1 = x1[c], v2 = x2[c], v3 = x3[c];
        T1 v4 = x4[c], v5 = x5[c], v6 = x6[c], v7 = x7[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          x0[r] += a * v0; x1[r] += a * v1; x2[r] += a * v2; x3[r] += a * v3;
          x4[r] += a * v4; x5[r] += a * v5; x6[r] += a * v6; x7[r] += a * v7;
        }
      }
    }
  } else {
    if (tr) {
      for (c = 0; c < ncol; ++c) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        int has_diag = (k_end > k && row[k_end - 1] == c);
        T1 d = has_diag ? nz_a[--k_end] : 0;
        T1 s0 = x0[c], s1 = x1[c], s2 = x2[c], s3 = x3[c];
        T1 s4 = x4[c], s5 = x5[c], s6 = x6[c], s7 = x7[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          s0 -= a * x0[r]; s1 -= a * x1[r]; s2 -= a * x2[r]; s3 -= a * x3[r];
          s4 -= a * x4[r]; s5 -= a * x5[r]; s6 -= a * x6[r]; s7 -= a * x7[r];
        }
        if (has_diag) {
          s0 /= d; s1 /= d; s2 /= d; s3 /= d;
          s4 /= d; s5 /= d; s6 /= d; s7 /= d;
        }
        x0[c] = s0; x1[c] = s1; x2[c] = s2; x3[c] = s3;
        x4[c] = s4; x5[c] = s5; x6[c] = s6; x7[c] = s7;
      }
    } else {
      for (c = ncol; c-- > 0; ) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) {
          T1 d = nz_a[--k_end];
          x0[c] /= d; x1[c] /= d; x2[c] /= d; x3[c] /= d;
          x4[c] /= d; x5[c] /= d; x6[c] /= d; x7[c] /= d;
        }
        T1 v0 = x0[c], v1 = x1[c], v2 = x2[c], v3 = x3[c];
        T1 v4 = x4[c], v5 = x5[c], v6 = x6[c], v7 = x7[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          x0[r] -= a * v0; x1[r] -= a * v1; x2[r] -= a * v2; x3[r] -= a * v3;
          x4[r] -= a * v4; x5[r] -= a * v5; x6[r] -= a * v6; x7[r] -= a * v7;
        }
      }
    }
  }
}

// SYMBOL "triusolve_block4"
template<typename T1>
void casadi_triusolve_block4(const casadi_int* sp_a, const T1* nz_in,
    T1* x_in, int tr, int unity, casadi_int rhs) {
  casadi_int nrow, ncol, c, k;
  const casadi_int *colind, *row;
  nrow = sp_a[0];
  ncol = sp_a[1];
  colind = sp_a + 2;
  row = colind + ncol + 1;
#if defined(__cplusplus) && (defined(__GNUC__) || defined(__clang__))
  const T1* __restrict__ nz_a = nz_in;
  T1* __restrict__ x0 = x_in + (rhs + 0) * nrow;
  T1* __restrict__ x1 = x_in + (rhs + 1) * nrow;
  T1* __restrict__ x2 = x_in + (rhs + 2) * nrow;
  T1* __restrict__ x3 = x_in + (rhs + 3) * nrow;
#else
  const T1* nz_a = nz_in;
  T1* x0 = x_in + (rhs + 0) * nrow;
  T1* x1 = x_in + (rhs + 1) * nrow;
  T1* x2 = x_in + (rhs + 2) * nrow;
  T1* x3 = x_in + (rhs + 3) * nrow;
#endif
  if (unity) {
    if (tr) {
      for (c = 0; c < ncol; ++c) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) --k_end;
        T1 s0 = x0[c], s1 = x1[c], s2 = x2[c], s3 = x3[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          s0 += a * x0[r]; s1 += a * x1[r]; s2 += a * x2[r]; s3 += a * x3[r];
        }
        x0[c] = s0; x1[c] = s1; x2[c] = s2; x3[c] = s3;
      }
    } else {
      for (c = ncol; c-- > 0; ) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) --k_end;
        T1 v0 = x0[c], v1 = x1[c], v2 = x2[c], v3 = x3[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          x0[r] += a * v0; x1[r] += a * v1; x2[r] += a * v2; x3[r] += a * v3;
        }
      }
    }
  } else {
    if (tr) {
      for (c = 0; c < ncol; ++c) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        int has_diag = (k_end > k && row[k_end - 1] == c);
        T1 d = has_diag ? nz_a[--k_end] : 0;
        T1 s0 = x0[c], s1 = x1[c], s2 = x2[c], s3 = x3[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          s0 -= a * x0[r]; s1 -= a * x1[r]; s2 -= a * x2[r]; s3 -= a * x3[r];
        }
        if (has_diag) {
          s0 /= d; s1 /= d; s2 /= d; s3 /= d;
        }
        x0[c] = s0; x1[c] = s1; x2[c] = s2; x3[c] = s3;
      }
    } else {
      for (c = ncol; c-- > 0; ) {
        k = colind[c];
        casadi_int k_end = colind[c + 1];
        if (k_end > k && row[k_end - 1] == c) {
          T1 d = nz_a[--k_end];
          x0[c] /= d; x1[c] /= d; x2[c] /= d; x3[c] /= d;
        }
        T1 v0 = x0[c], v1 = x1[c], v2 = x2[c], v3 = x3[c];
        for (; k < k_end; ++k) {
          casadi_int r = row[k];
          T1 a = nz_a[k];
          x0[r] -= a * v0; x1[r] -= a * v1; x2[r] -= a * v2; x3[r] -= a * v3;
        }
      }
    }
  }
}

#if defined(__cplusplus)
template<typename T1>
inline int casadi_triusolve_use_multirhs(const T1*, casadi_int) {
  return 0;
}

template<>
inline int casadi_triusolve_use_multirhs<double>(const double*,
    casadi_int nrhs) {
  return nrhs >= 4;
}
#endif

// SYMBOL "triusolve"
template<typename T1>
void casadi_triusolve(const casadi_int* sp_a, const T1* nz_a, T1* x, int tr,
    int unity, casadi_int nrhs) {
  casadi_int nrow = sp_a[0];
  casadi_int rhs = 0;
  if (casadi_triusolve_use_multirhs<T1>(x, nrhs)) {
    for (; rhs + 8 <= nrhs; rhs += 8) {
      casadi_triusolve_block8(sp_a, nz_a, x, tr, unity, rhs);
    }
    for (; rhs + 4 <= nrhs; rhs += 4) {
      casadi_triusolve_block4(sp_a, nz_a, x, tr, unity, rhs);
    }
  }
  for (; rhs < nrhs; ++rhs) {
    casadi_triusolve_single(sp_a, nz_a, x + rhs * nrow, tr, unity);
  }
}
