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

// C-REPLACE "casadi_mtimes_dense_use_packed<T1>(x, y, z)" "1"
// C-REPLACE "static_cast<unsigned long long>" "(unsigned long long) "
// C-REPLACE "reinterpret_cast<unsigned long long>" "(unsigned long long) "

// SYMBOL "mtimes_dense_generic"
template<typename T1>
void casadi_mtimes_dense_generic(const T1* x, casadi_int nrow_x,
    casadi_int ncol_x, const T1* y, casadi_int ncol_y, T1* z,
    casadi_int tr) {
  casadi_int i, j, k;
  if (tr) {
    /* z(ncol_x, ncol_y) += x(nrow_x, ncol_x)^T * y(nrow_x, ncol_y) */
    for (i=0; i<ncol_y; ++i) {
      const T1* yi = y + i*nrow_x;
      T1* zi = z + i*ncol_x;
      for (j=0; j<ncol_x; ++j) {
        const T1* xj = x + j*nrow_x;
        T1 acc = zi[j];
        for (k=0; k<nrow_x; ++k) {
          acc += xj[k] * yi[k];
        }
        zi[j] = acc;
      }
    }
  } else {
    /* z(nrow_x, ncol_y) += x(nrow_x, ncol_x) * y(ncol_x, ncol_y) */
    for (i=0; i<ncol_y; ++i) {
      const T1* yi = y + i*ncol_x;
      T1* zi = z + i*nrow_x;
      for (k=0; k<ncol_x; ++k) {
        T1 yk = yi[k];
        const T1* xk = x + k*nrow_x;
        for (j=0; j<nrow_x; ++j) {
          zi[j] += xk[j] * yk;
        }
      }
    }
  }
}

// SYMBOL "mtimes_dense_packed"
template<typename T1>
void casadi_mtimes_dense_packed(const T1* x, casadi_int nrow_x,
    casadi_int ncol_x, const T1* y, casadi_int ncol_y, T1* z,
    casadi_int tr) {
  const casadi_int KC = 128;
  const casadi_int MC = 16;
  const casadi_int NC = 64;
  if (nrow_x <= 0 || ncol_x <= 0 || ncol_y <= 0) return;
  if (!tr) {
    /* z(nrow_x, ncol_y) += x(nrow_x, ncol_x) * y(ncol_x, ncol_y) */
    T1 px[128 * 16];
    casadi_int kc, ic, jc, k, j, t;
    if (nrow_x < MC || ncol_x < 16 || ncol_y < 4) {
      casadi_mtimes_dense_generic(x, nrow_x, ncol_x, y, ncol_y, z, 0);
      return;
    }
    for (kc=0; kc<ncol_x; kc+=KC) {
      casadi_int klen = (kc + KC <= ncol_x) ? KC : (ncol_x - kc);
      for (ic=0; ic<nrow_x; ic+=MC) {
        casadi_int mlen = (ic + MC <= nrow_x) ? MC : (nrow_x - ic);
        if (mlen == MC) {
          for (k=0; k<klen; ++k) {
            const T1* xk = x + (kc + k)*nrow_x + ic;
            T1* pxk = px + k*MC;
            for (t=0; t<MC; ++t) pxk[t] = xk[t];
          }
        }
        for (jc=0; jc<ncol_y; jc+=NC) {
          casadi_int j_end = (jc + NC <= ncol_y) ? (jc + NC) : ncol_y;
          if (mlen == MC) {
            j = jc;
            for (; j + 4 <= j_end; j += 4) {
              const T1* yj = y + j*ncol_x + kc;
              T1* zj = z + j*nrow_x + ic;
              T1 c0[16], c1[16], c2[16], c3[16];
              for (t=0; t<MC; ++t) {
                c0[t] = zj[0*nrow_x + t];
                c1[t] = zj[1*nrow_x + t];
                c2[t] = zj[2*nrow_x + t];
                c3[t] = zj[3*nrow_x + t];
              }
              for (k=0; k<klen; ++k) {
                const T1* pxk = px + k*MC;
                const T1* yk = yj + k;
                T1 b0 = yk[0*ncol_x];
                T1 b1 = yk[1*ncol_x];
                T1 b2 = yk[2*ncol_x];
                T1 b3 = yk[3*ncol_x];
                for (t=0; t<MC; ++t) {
                  T1 a = pxk[t];
                  c0[t] += a * b0;
                  c1[t] += a * b1;
                  c2[t] += a * b2;
                  c3[t] += a * b3;
                }
              }
              for (t=0; t<MC; ++t) {
                zj[0*nrow_x + t] = c0[t];
                zj[1*nrow_x + t] = c1[t];
                zj[2*nrow_x + t] = c2[t];
                zj[3*nrow_x + t] = c3[t];
              }
            }
            for (; j<j_end; ++j) {
              const T1* yj = y + j*ncol_x + kc;
              T1* zj = z + j*nrow_x + ic;
              T1 c[16];
              for (t=0; t<MC; ++t) c[t] = zj[t];
              for (k=0; k<klen; ++k) {
                const T1* pxk = px + k*MC;
                T1 bk = yj[k];
                for (t=0; t<MC; ++t) c[t] += pxk[t] * bk;
              }
              for (t=0; t<MC; ++t) zj[t] = c[t];
            }
          } else {
            for (j=jc; j<j_end; ++j) {
              const T1* yj = y + j*ncol_x + kc;
              T1* zj = z + j*nrow_x + ic;
              for (k=0; k<klen; ++k) {
                T1 bk = yj[k];
                const T1* xk = x + (kc + k)*nrow_x + ic;
                for (t=0; t<mlen; ++t) zj[t] += xk[t] * bk;
              }
            }
          }
        }
      }
    }
  } else {
    /* z(ncol_x, ncol_y) += x(nrow_x, ncol_x)^T * y(nrow_x, ncol_y) */
    T1 px[128 * 16];
    T1 py[128 * 64];
    casadi_int kc, jc, ic, k, u, t;
    if (ncol_x < MC || nrow_x < 16 || ncol_y < 4) {
      casadi_mtimes_dense_generic(x, nrow_x, ncol_x, y, ncol_y, z, 1);
      return;
    }
    for (kc=0; kc<nrow_x; kc+=KC) {
      casadi_int klen = (kc + KC <= nrow_x) ? KC : (nrow_x - kc);
      for (jc=0; jc<ncol_y; jc+=NC) {
        casadi_int nlen = (jc + NC <= ncol_y) ? NC : (ncol_y - jc);
        for (k=0; k<klen; ++k) {
          T1* pyk = py + k*NC;
          for (t=0; t<nlen; ++t) pyk[t] = y[(jc + t)*nrow_x + (kc + k)];
        }
        for (ic=0; ic<ncol_x; ic+=MC) {
          casadi_int mlen = (ic + MC <= ncol_x) ? MC : (ncol_x - ic);
          if (mlen == MC) {
            for (k=0; k<klen; ++k) {
              T1* pxk = px + k*MC;
              for (t=0; t<MC; ++t) pxk[t] = x[(ic + t)*nrow_x + (kc + k)];
            }
            u = 0;
            for (; u + 4 <= nlen; u += 4) {
              T1* zj = z + (jc + u)*ncol_x + ic;
              T1 c0[16], c1[16], c2[16], c3[16];
              for (t=0; t<MC; ++t) {
                c0[t] = zj[0*ncol_x + t];
                c1[t] = zj[1*ncol_x + t];
                c2[t] = zj[2*ncol_x + t];
                c3[t] = zj[3*ncol_x + t];
              }
              for (k=0; k<klen; ++k) {
                const T1* pxk = px + k*MC;
                const T1* pyk = py + k*NC + u;
                T1 b0 = pyk[0];
                T1 b1 = pyk[1];
                T1 b2 = pyk[2];
                T1 b3 = pyk[3];
                for (t=0; t<MC; ++t) {
                  T1 a = pxk[t];
                  c0[t] += a * b0;
                  c1[t] += a * b1;
                  c2[t] += a * b2;
                  c3[t] += a * b3;
                }
              }
              for (t=0; t<MC; ++t) {
                zj[0*ncol_x + t] = c0[t];
                zj[1*ncol_x + t] = c1[t];
                zj[2*ncol_x + t] = c2[t];
                zj[3*ncol_x + t] = c3[t];
              }
            }
            for (; u<nlen; ++u) {
              T1* zu = z + (jc + u)*ncol_x + ic;
              T1 c[16];
              for (t=0; t<MC; ++t) c[t] = zu[t];
              for (k=0; k<klen; ++k) {
                const T1* pxk = px + k*MC;
                T1 bk = py[k*NC + u];
                for (t=0; t<MC; ++t) c[t] += pxk[t] * bk;
              }
              for (t=0; t<MC; ++t) zu[t] = c[t];
            }
          } else {
            for (u=0; u<nlen; ++u) {
              T1* zu = z + (jc + u)*ncol_x + ic;
              for (t=0; t<mlen; ++t) {
                const T1* xt = x + (ic + t)*nrow_x + kc;
                T1 s = 0;
                for (k=0; k<klen; ++k) s += xt[k] * py[k*NC + u];
                zu[t] += s;
              }
            }
          }
        }
      }
    }
  }
}

// SYMBOL "mtimes_dense_no_alias"
template<typename T1>
int casadi_mtimes_dense_no_alias(const T1* x, casadi_int nrow_x,
    casadi_int ncol_x, const T1* y, casadi_int ncol_y, const T1* z,
    casadi_int tr) {
  unsigned long long x_bytes, y_bytes, z_bytes;
  if (!x || !y || !z || nrow_x <= 0 || ncol_x <= 0 || ncol_y <= 0) return 0;
  x_bytes = static_cast<unsigned long long>(nrow_x) *
            static_cast<unsigned long long>(ncol_x);
  y_bytes = static_cast<unsigned long long>(tr ? nrow_x : ncol_x) *
            static_cast<unsigned long long>(ncol_y);
  z_bytes = static_cast<unsigned long long>(tr ? ncol_x : nrow_x) *
            static_cast<unsigned long long>(ncol_y);
  return (reinterpret_cast<unsigned long long>(x) + x_bytes * sizeof(T1) <=
              reinterpret_cast<unsigned long long>(z) ||
          reinterpret_cast<unsigned long long>(z) + z_bytes * sizeof(T1) <=
              reinterpret_cast<unsigned long long>(x)) &&
         (reinterpret_cast<unsigned long long>(y) + y_bytes * sizeof(T1) <=
              reinterpret_cast<unsigned long long>(z) ||
          reinterpret_cast<unsigned long long>(z) + z_bytes * sizeof(T1) <=
              reinterpret_cast<unsigned long long>(y));
}

#if defined(__cplusplus)
template<typename T1>
inline int casadi_mtimes_dense_use_packed(const T1*, const T1*, const T1*) {
  return 0;
}

template<>
inline int casadi_mtimes_dense_use_packed<double>(const double* x,
    const double* y, const double* z) {
  return x && y && z;
}
#endif

// SYMBOL "mtimes_dense"
template<typename T1>
void casadi_mtimes_dense(const T1* x, casadi_int nrow_x, casadi_int ncol_x,
    const T1* y, casadi_int ncol_y, T1* z, casadi_int tr) {
  if (nrow_x <= 0 || ncol_x <= 0 || ncol_y <= 0) return;
  if (casadi_mtimes_dense_use_packed<T1>(x, y, z) &&
      casadi_mtimes_dense_no_alias(x, nrow_x, ncol_x, y, ncol_y, z, tr)) {
    casadi_mtimes_dense_packed(x, nrow_x, ncol_x, y, ncol_y, z, tr);
  } else {
    casadi_mtimes_dense_generic(x, nrow_x, ncol_x, y, ncol_y, z, tr);
  }
}
