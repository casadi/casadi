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


// SYMBOL "triusolve"
template<typename T1>
void casadi_triusolve(const casadi_int* sp_a, const T1* nz_a, T1* x, int tr, int unity,
    casadi_int nrhs) {
  // Local variables
  casadi_int nrow, ncol, r, c, k, rhs;
  const casadi_int *colind, *row;
  T1 a, xc;
  // Extract sparsity
  nrow = sp_a[0];
  ncol = sp_a[1];
  colind = sp_a + 2;
  row = colind + ncol + 1;
  if (nrhs == 1) {
    if (unity) {
      if (tr) {
        // Forward substitution
        for (c = 0; c < ncol; ++c) {
          for (k = colind[c]; k < colind[c+1]; ++k) {
            x[c] += nz_a[k] * x[row[k]];
          }
        }
      } else {
        // Backward substitution
        for (c = ncol; c-- > 0; ) {
          for (k = colind[c + 1]; k-- > colind[c]; ) {
            x[row[k]] += nz_a[k] * x[c];
          }
        }
      }
    } else {
      if (tr) {
        // Forward substitution
        for (c = 0; c < ncol; ++c) {
          xc = x[c];
          for (k = colind[c]; k < colind[c+1]; ++k) {
            r = row[k];
            if (r == c) {
              xc /= nz_a[k];
            } else {
              xc -= nz_a[k] * x[r];
            }
          }
          x[c] = xc;
        }
      } else {
        // Backward substitution
        for (c = ncol; c-- > 0; ) {
          xc = x[c];
          for (k = colind[c + 1]; k-- > colind[c]; ) {
            r = row[k];
            if (r == c) {
              xc /= nz_a[k];
              x[r] = xc;
            } else {
              x[r] -= nz_a[k] * xc;
            }
          }
        }
      }
    }
  } else {
    // Multiple right-hand sides: traverse A once across all columns of x
    if (unity) {
      if (tr) {
        // Forward substitution
        for (c = 0; c < ncol; ++c) {
          for (k = colind[c]; k < colind[c+1]; ++k) {
            r = row[k];
            a = nz_a[k];
            for (rhs = 0, x += c; rhs < nrhs; ++rhs, x += nrow) {
              *x += a * x[r - c];
            }
            x -= c + nrhs * nrow;
          }
        }
      } else {
        // Backward substitution
        for (c = ncol; c-- > 0; ) {
          for (k = colind[c + 1]; k-- > colind[c]; ) {
            r = row[k];
            a = nz_a[k];
            for (rhs = 0, x += r; rhs < nrhs; ++rhs, x += nrow) {
              *x += a * x[c - r];
            }
            x -= r + nrhs * nrow;
          }
        }
      }
    } else {
      if (tr) {
        // Forward substitution
        for (c = 0; c < ncol; ++c) {
          for (k = colind[c]; k < colind[c+1]; ++k) {
            r = row[k];
            a = nz_a[k];
            if (r == c) {
              for (rhs = 0, x += c; rhs < nrhs; ++rhs, x += nrow) {
                *x /= a;
              }
              x -= c + nrhs * nrow;
            } else {
              for (rhs = 0, x += c; rhs < nrhs; ++rhs, x += nrow) {
                *x -= a * x[r - c];
              }
              x -= c + nrhs * nrow;
            }
          }
        }
      } else {
        // Backward substitution
        for (c = ncol; c-- > 0; ) {
          for (k = colind[c + 1]; k-- > colind[c]; ) {
            r = row[k];
            a = nz_a[k];
            if (r == c) {
              for (rhs = 0, x += r; rhs < nrhs; ++rhs, x += nrow) {
                *x /= a;
              }
              x -= r + nrhs * nrow;
            } else {
              for (rhs = 0, x += r; rhs < nrhs; ++rhs, x += nrow) {
                *x -= a * x[c - r];
              }
              x -= r + nrhs * nrow;
            }
          }
        }
      }
    }
  }
}
