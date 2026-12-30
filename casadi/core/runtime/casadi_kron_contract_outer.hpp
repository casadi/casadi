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

// SYMBOL "kron_contract_outer"
// Y[r,s] = sum over (i,j) of A[i,j] * M[i*mB+r, j*nB+s]
// where M has CSC sparsity sp_m of size (mA*mB)x(nA*nB),
//       A has CSC sparsity sp_a of size mA x nA,
//       Y has CSC sparsity sp_y of size mB x nB.
// w is scratch of length mB holding one column of y.
template<typename T1>
void casadi_kron_contract_outer(const T1* m, const casadi_int* sp_m,
                     const T1* a, const casadi_int* sp_a,
                     T1* y, const casadi_int* sp_y,
                     T1* w) {
    casadi_int nB = sp_y[1];
    const casadi_int* y_colind = sp_y+2;
    const casadi_int* y_row    = sp_y+2+nB+1;
    casadi_int nA = sp_a[1];
    const casadi_int* a_colind = sp_a+2;
    const casadi_int* a_row    = sp_a+2+nA+1;
    casadi_int m_ncol = sp_m[1];
    casadi_int mB = sp_y[0];
    const casadi_int* m_colind = sp_m+2;
    const casadi_int* m_row    = sp_m+2+m_ncol+1;

    casadi_int k, el, j, s, i, r, a_el;

    // One column of y at a time, accumulated in w
    for (s=0; s<nB; ++s) {
      if (y_colind[s] == y_colind[s+1]) continue;
      for (k=y_colind[s]; k<y_colind[s+1]; ++k) w[y_row[k]] = 0;
      for (j=0; j<nA; ++j) {
        // Block rows i ascend down a column of M: merge with column j of a
        a_el = a_colind[j];
        for (el=m_colind[j*nB+s]; el<m_colind[j*nB+s+1]; ++el) {
          i = m_row[el] / mB;
          r = m_row[el] - i*mB;
          while (a_el<a_colind[j+1] && a_row[a_el]<i) ++a_el;
          if (a_el==a_colind[j+1]) break;
          if (a_row[a_el]==i) w[r] += a[a_el] * m[el];
        }
      }
      for (k=y_colind[s]; k<y_colind[s+1]; ++k) y[k] = w[y_row[k]];
    }
}
