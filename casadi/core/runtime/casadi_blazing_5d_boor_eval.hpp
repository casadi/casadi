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

// C-REPLACE "casadi_blazing_boor_init<T1>" "casadi_blazing_boor_init"
// C-REPLACE "casadi_blazing_dbasis<T1>" "casadi_blazing_dbasis"
// C-REPLACE "casadi_blazing_d2basis<T1>" "casadi_blazing_d2basis"
// C-REPLACE "casadi_blazing_tensor_ttv5<T1>" "casadi_blazing_tensor_ttv5"

// SYMBOL "blazing_5d_boor_eval"
template<typename T1>
void casadi_blazing_5d_boor_eval(T1* f, T1* J, T1* H, const T1* all_knots, const T1* all_knots_cache, const casadi_int* offset, const T1* c, const T1* dc, const T1* ddc, const T1* all_x, const casadi_int* lookup_mode, casadi_int* iw, T1* w) { // NOLINT(whitespace/line_length)
  // Number of outputs, stored after the knot offsets
  casadi_int m = offset[6];
  casadi_int *starts;
  iw+=5+1;
  starts = iw;

  casadi_int n_b[5];

  simde__m256d d0[5], d1[5], d2[5];
  const T1* inv2[5] = {0, 0, 0, 0, 0}; const T1* inv3[5] = {0, 0, 0, 0, 0};

  // Per-dimension de Boor evaluation. Per-dim cache slice is
  // [intercept, slope, inv1[n_k], inv2[n_k], inv3[n_k]] -- size 2 + 3*n_k.
  const T1* dim_cache = all_knots_cache;
  for (int i = 0; i < 5; ++i) {
    starts[i] = casadi_blazing_boor_init<T1>(all_x[i], all_knots, dim_cache,
        offset[i], offset[i+1], lookup_mode[i], &d0[i], &d1[i], &d2[i], &inv2[i], &inv3[i]);
    n_b[i] = offset[i+1] - offset[i] - 3 - 1;
    if (dim_cache) dim_cache += 2 + 3 * (offset[i+1] - offset[i]);
  }

  // Compute strides and base pointer for 5D coefficient tensor
  casadi_int s1 = n_b[0];
  casadi_int s2 = n_b[0]*n_b[1];
  casadi_int s3 = n_b[0]*n_b[1]*n_b[2];
  casadi_int s4 = n_b[0]*n_b[1]*n_b[2]*n_b[3];
  const T1* base = c + starts[0] + starts[1]*s1 + starts[2]*s2 + starts[3]*s3 + starts[4]*s4;
  // Outputs are stacked per output (nc apart)
  casadi_int nc = s4*n_b[4];

  if (f) {
    for (casadi_int s = 0; s < m; ++s) {
      const T1* cs = base + s*nc;
      f[s] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &d0[2], &d0[3], &d0[4]);
    }
  }

  // Jacobian and Hessian share knot pointers and J bases
  if (J || H) {
    const T1* t[5];
    simde__m256d dJ[5];
    for (int i = 0; i < 5; ++i) {
      t[i] = all_knots + offset[i] + starts[i];
      casadi_blazing_dbasis<T1>(&dJ[i], &d1[i], t[i], inv3[i]);
    }

    if (J) {
      for (casadi_int s = 0; s < m; ++s) {
        const T1* cs = base + s*nc;
        J[s + m*0] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &dJ[0], &d0[1], &d0[2], &d0[3], &d0[4]);
        J[s + m*1] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &dJ[1], &d0[2], &d0[3], &d0[4]);
        J[s + m*2] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &dJ[2], &d0[3], &d0[4]);
        J[s + m*3] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &d0[2], &dJ[3], &d0[4]);
        J[s + m*4] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &d0[2], &d0[3], &dJ[4]);
      }
    }

    if (H) {
      simde__m256d dH[5];
      for (int i = 0; i < 5; ++i)
        casadi_blazing_d2basis<T1>(&dH[i], &d2[i], t[i], inv2[i], inv3[i]);

      for (casadi_int s = 0; s < m; ++s) {
        const T1* cs = base + s*nc;
        // Diagonal
        H[s + m*0]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &dH[0], &d0[1], &d0[2], &d0[3], &d0[4]);
        H[s + m*6]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &dH[1], &d0[2], &d0[3], &d0[4]);
        H[s + m*12] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &dH[2], &d0[3], &d0[4]);
        H[s + m*18] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &d0[2], &dH[3], &d0[4]);
        H[s + m*24] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &d0[2], &d0[3], &dH[4]);

        // Off-diagonal
        H[s + m*1] = H[s + m*5]   = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &dJ[0], &dJ[1], &d0[2], &d0[3], &d0[4]);
        H[s + m*2] = H[s + m*10]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &dJ[0], &d0[1], &dJ[2], &d0[3], &d0[4]);
        H[s + m*3] = H[s + m*15]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &dJ[0], &d0[1], &d0[2], &dJ[3], &d0[4]);
        H[s + m*4] = H[s + m*20]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &dJ[0], &d0[1], &d0[2], &d0[3], &dJ[4]);
        H[s + m*7] = H[s + m*11]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &dJ[1], &dJ[2], &d0[3], &d0[4]);
        H[s + m*8] = H[s + m*16]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &dJ[1], &d0[2], &dJ[3], &d0[4]);
        H[s + m*9] = H[s + m*21]  = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &dJ[1], &d0[2], &d0[3], &dJ[4]);
        H[s + m*13] = H[s + m*17] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &dJ[2], &dJ[3], &d0[4]);
        H[s + m*14] = H[s + m*22] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &dJ[2], &d0[3], &dJ[4]);
        H[s + m*19] = H[s + m*23] = casadi_blazing_tensor_ttv5<T1>(cs, s1, s2, s3, s4,
          &d0[0], &d0[1], &d0[2], &dJ[3], &dJ[4]);
      }
    }
  }
}
