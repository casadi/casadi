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

// SYMBOL "kron_contract_inner"
// Y[i,j] = sum over (r,s) of M[i*mB+r, j*nB+s] * B[r,s]
// where M has CSC sparsity sp_m of size (mA*mB)x(nA*nB),
//       B has CSC sparsity sp_b of size mB x nB,
//       Y has CSC sparsity sp_y of size mA x nA.
// w is scratch of length mA holding one column of y.
template<typename T1>
void casadi_kron_contract_inner(const T1* m, const casadi_int* sp_m,
                     const T1* b, const casadi_int* sp_b,
                     T1* y, const casadi_int* sp_y,
                     T1* w) {
    casadi_int nA = sp_y[1];
    const casadi_int* y_colind = sp_y+2;
    const casadi_int* y_row    = sp_y+2+nA+1;
    casadi_int mB = sp_b[0];
    casadi_int nB = sp_b[1];
    const casadi_int* b_colind = sp_b+2;
    const casadi_int* b_row    = sp_b+2+nB+1;
    casadi_int m_ncol = sp_m[1];
    const casadi_int* m_colind = sp_m+2;
    const casadi_int* m_row    = sp_m+2+m_ncol+1;

    casadi_int k, el, j, s, i, r, i_prev, b_el;

    // One column of y at a time, accumulated in w
    for (j=0; j<nA; ++j) {
      if (y_colind[j] == y_colind[j+1]) continue;
      for (k=y_colind[j]; k<y_colind[j+1]; ++k) w[y_row[k]] = 0;
      for (s=0; s<nB; ++s) {
        // Rows r ascend within a block of a column of M: merge with column s of b
        i_prev = -1;
        b_el = 0;
        for (el=m_colind[j*nB+s]; el<m_colind[j*nB+s+1]; ++el) {
          i = m_row[el] / mB;
          r = m_row[el] - i*mB;
          if (i!=i_prev) {
            i_prev = i;
            b_el = b_colind[s];
          }
          while (b_el<b_colind[s+1] && b_row[b_el]<r) ++b_el;
          if (b_el<b_colind[s+1] && b_row[b_el]==r) w[i] += m[el] * b[b_el];
        }
      }
      for (k=y_colind[j]; k<y_colind[j+1]; ++k) y[k] = w[y_row[k]];
    }
}
