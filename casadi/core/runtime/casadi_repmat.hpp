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

// SYMBOL "repmat"
template<typename T1>
void casadi_repmat(const T1* y, const casadi_int* sp_y, T1* x, const casadi_int* sp_x,
    casadi_int n, casadi_int m, T1* w) {
  // Tile y n-by-m times over the nonzeros of x; sp_x and sp_y may be compact dense,
  // w has the length of a block column
  casadi_int nrow, ncol, br, bc, nnz_y, j, jc, t, i, k, b, e;
  const casadi_int *colind, *row, *colind_y, *row_y;
  const T1* x0;
  nrow = sp_x[0]; ncol = sp_x[1]; br = nrow/n; bc = ncol/m;
  nnz_y = sp_y[2]==1 ? br*bc : sp_y[2+bc];
  if ((sp_x[2]==1 ? nrow*ncol : sp_x[2+ncol])==n*m*nnz_y) {
    // x is the full tiling: build the first block column, then copy it
    x0 = x;
    if (n==1) {
      for (k=0; k<nnz_y; ++k) *x++ = y[k];
    } else if (sp_y[2]==1) {
      for (jc=0; jc<bc; ++jc) {
        for (t=0; t<n; ++t) {
          for (k=jc*br; k<(jc+1)*br; ++k) *x++ = y[k];
        }
      }
    } else {
      colind_y = sp_y+2;
      for (jc=0; jc<bc; ++jc) {
        b = colind_y[jc]; e = colind_y[jc+1];
        if (b==e) continue;
        for (t=0; t<n; ++t) {
          for (k=b; k<e; ++k) *x++ = y[k];
        }
      }
    }
    for (t=1; t<m; ++t) {
      for (k=0; k<n*nnz_y; ++k) *x++ = x0[k];
    }
    return;
  }
  colind = sp_x+2; row = sp_x+ncol+3;
  if (nnz_y==br*bc) {
    for (j=0; j<ncol; ++j) {
      jc = j % bc;
      for (k=colind[j]; k<colind[j+1]; ++k) {
        i = row[k];
        if (n>1) i %= br;
        x[k] = y[i+jc*br];
      }
    }
    return;
  }
  // Scatter a block column of y at a time in w
  colind_y = sp_y+2; row_y = sp_y+bc+3;
  for (jc=0; jc<bc; ++jc) {
    for (k=colind_y[jc]; k<colind_y[jc+1]; ++k) w[row_y[k]] = y[k];
    for (j=jc; j<ncol; j+=bc) {
      for (k=colind[j]; k<colind[j+1]; ++k) {
        i = row[k];
        if (n>1) i %= br;
        x[k] = w[i];
      }
    }
  }
}
