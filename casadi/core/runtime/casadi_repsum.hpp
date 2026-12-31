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

// SYMBOL "repsum"
template<typename T1>
void casadi_repsum(const T1* x, const casadi_int* sp_x, T1* r, const casadi_int* sp_r,
    casadi_int n, casadi_int m, T1* w) {
  // Sum of the n-by-m grid of blocks of x; sp_x and sp_r may be compact dense,
  // w has the length of a block column
  casadi_int nrow, ncol, br, bc, nnz_r, j, jc, t, tv, i, k, b, e;
  const casadi_int *colind, *row, *colind_r, *row_r;
  T1* rb;
  nrow = sp_x[0]; ncol = sp_x[1]; br = nrow/n; bc = ncol/m;
  nnz_r = sp_r[2]==1 ? br*bc : sp_r[2+bc];
  if ((sp_x[2]==1 ? nrow*ncol : sp_x[2+ncol])==n*m*nnz_r) {
    // x tiles the pattern of r: add up contiguous runs
    for (k=0; k<nnz_r; ++k) r[k] = 0;
    for (t=0; t<m; ++t) {
      if (n==1) {
        for (k=0; k<nnz_r; ++k) r[k] += *x++;
        continue;
      }
      if (sp_r[2]==1) {
        for (jc=0; jc<bc; ++jc) {
          // Indexed from a fixed base: faster than a pointer walk
          rb = r+jc*br;
          for (tv=0; tv<n; ++tv) {
            for (k=0; k<br; ++k) rb[k] += x[tv*br+k];
          }
          x += n*br;
        }
        continue;
      }
      colind_r = sp_r+2;
      for (jc=0; jc<bc; ++jc) {
        b = colind_r[jc]; e = colind_r[jc+1]-b;
        if (e==0) continue;
        rb = r+b;
        for (tv=0; tv<n; ++tv) {
          for (k=0; k<e; ++k) rb[k] += x[tv*e+k];
        }
        x += n*e;
      }
    }
    return;
  }
  colind = sp_x+2; row = sp_x+ncol+3;
  if (n==1 && bc==1) {
    // Sum over the columns: no block column bookkeeping
    if (nnz_r==br) {
      for (k=0; k<nnz_r; ++k) r[k] = 0;
      for (k=0; k<colind[ncol]; ++k) r[row[k]] += x[k];
    } else {
      row_r = sp_r+4;
      for (k=0; k<nnz_r; ++k) w[row_r[k]] = 0;
      for (k=0; k<colind[ncol]; ++k) w[row[k]] += x[k];
      for (k=0; k<nnz_r; ++k) r[k] = w[row_r[k]];
    }
    return;
  }
  if (nnz_r==br*bc) {
    for (k=0; k<nnz_r; ++k) r[k] = 0;
    for (j=0; j<ncol; ++j) {
      jc = j % bc;
      for (k=colind[j]; k<colind[j+1]; ++k) {
        i = row[k];
        if (n>1) i %= br;
        r[i+jc*br] += x[k];
      }
    }
    return;
  }
  // Accumulate a block column at a time in w
  colind_r = sp_r+2; row_r = sp_r+bc+3;
  for (jc=0; jc<bc; ++jc) {
    for (k=colind_r[jc]; k<colind_r[jc+1]; ++k) w[row_r[k]] = 0;
    for (j=jc; j<ncol; j+=bc) {
      for (k=colind[j]; k<colind[j+1]; ++k) {
        i = row[k];
        if (n>1) i %= br;
        w[i] += x[k];
      }
    }
    for (k=colind_r[jc]; k<colind_r[jc+1]; ++k) *r++ = w[row_r[k]];
  }
}
