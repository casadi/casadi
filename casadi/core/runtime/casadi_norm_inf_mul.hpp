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

// C-REPLACE "fmax" "casadi_fmax"
// C-REPLACE "fabs" "casadi_fabs"
// C-REPLACE "casadi_nim_is_nan<T1>(a)" "(a!=a)"
// C-REPLACE "casadi_nim_is_nan<T1>(res)" "(res!=res)"

#if defined(__cplusplus)
template<typename T1>
inline bool casadi_nim_is_nan(const T1& x) {
  return casadi_limits<T1>::is_nan(x);
}
#endif

// SYMBOL "norm_inf_mul"
template<typename T1>
T1 casadi_norm_inf_mul(const T1* x, const casadi_int* sp_x, const T1* y, const casadi_int* sp_y, T1* dwork, casadi_int* iwork) { // NOLINT(whitespace/line_length)
  casadi_int nrow_x, ncol_x, ncol_y, i, jj, kk, nnz;
  const casadi_int *colind_x, *row_x, *colind_y, *row_y;
  casadi_int *mask, *next;

  T1 res = 0;
  // Get sparsities
  nrow_x = sp_x[0]; ncol_x = sp_x[1];
  colind_x = sp_x+2; row_x = sp_x + 2 + ncol_x+1;
  ncol_y = sp_y[1];
  colind_y = sp_y+2; row_y = sp_y + 2 + ncol_y+1;

  // Implementation inspired on Scipy's sparsetools/csr.h
  // method that uses O(n) temp storage
  mask = iwork + ncol_y+1;

  // Pass 1
  for (i=0; i<nrow_x; ++i) mask[i] = -1;
  iwork[0] = 0;
  nnz = 0;
  for (i=0; i<ncol_y; ++i) {
    casadi_int next_nnz;
    casadi_int row_nnz = 0;
    for (jj=colind_y[i]; jj < colind_y[i+1]; jj++) {
      casadi_int j = row_y[jj];
      for (kk=colind_x[j]; kk < colind_x[j+1]; kk++) {
        casadi_int k = row_x[kk];
        if (mask[k] != i) {
          mask[k] = i;
          row_nnz++;
        }
      }
    }
    next_nnz = nnz + row_nnz;
    nnz = next_nnz;
    iwork[i+1] = nnz;
  }

  // Pass 2
  next = iwork + ncol_y+1;
  for (i=0; i<nrow_x; ++i) next[i] = -1;
  T1* sums = dwork;
  for (i=0; i<nrow_x; ++i) sums[i] = 0;
  nnz = 0;
  iwork[0] = 0;
  for (i=0; i<ncol_y; ++i) {
    casadi_int head, length, jj_start, jj_end;
    head   = -2;
    length =  0;
    jj_start = colind_y[i];
    jj_end   = colind_y[i+1];
    for (jj=jj_start; jj<jj_end; ++jj) {
      casadi_int j, kk_start, kk_end;
      T1 v;
      j = row_y[jj];
      v = y[jj];
      kk_start = colind_x[j];
      kk_end   = colind_x[j+1];
      for (kk = kk_start; kk<kk_end; ++kk) {
        casadi_int k = row_x[kk];
        sums[k] += v*x[kk];
        if (next[k] == -1) {
          next[k] = head;
          head  = k;
          length++;
        }
      }
    }
    for (jj=0; jj<length; ++jj) {
      casadi_int temp;
      if (!is_zero(sums[head])) {
        T1 a = fabs(sums[head]);
        if (casadi_nim_is_nan<T1>(a)) {
          res = a;
        } else if (!casadi_nim_is_nan<T1>(res)) {
          res = fmax(res, a);
        }
        nnz++;
      }
      temp = head;
      head = next[head];
      next[temp] = -1; //clear arrays
      sums[temp] =  0;
    }
    iwork[i+1] = nnz;
  }
  return res;
}
