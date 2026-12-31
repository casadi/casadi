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

// SYMBOL "sum12"
template<typename T1>
T1 casadi_sum12(const T1* x, const casadi_int* sp_x, const casadi_int* sp_r, T1* w) {
  // Sum of all entries as sum1(sum2(x)); sp_r is sum2(sp_x), w has length nrow
  casadi_int nrow, ncol, nnz, nnz_r, k, i;
  const casadi_int *row, *row_r;
  T1 r, *null;
  nrow = sp_x[0]; ncol = sp_x[1]; null = 0;
  // Dense sum2(x): sum it into w
  if (sp_r[2]==1 || sp_r[3]==nrow) {
    casadi_repsum(x, sp_x, w, sp_r, 1, ncol, null);
    return casadi_sum(w, nrow);
  }
  row = sp_x+ncol+3; nnz = sp_x[2+ncol];
  nnz_r = sp_r[3]; row_r = sp_r+4;
  for (i=0; i<nnz_r; ++i) w[row_r[i]] = 0;
  for (k=0; k<nnz; ++k) w[row[k]] += x[k];
  r = 0;
  for (i=0; i<nnz_r; ++i) r += w[row_r[i]];
  return r;
}
