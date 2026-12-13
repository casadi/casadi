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
// C-REPLACE "casadi_blazing_tensor_ttv2_strided<T1>" "casadi_blazing_tensor_ttv2_strided"

// SYMBOL "blazing_2d_boor_eval"
template<typename T1>
void casadi_blazing_2d_boor_eval(T1* f, T1* J, T1* H, const T1* all_knots, const T1* all_knots_cache, const casadi_int* offset, const T1* c, const T1* dc, const T1* ddc, const T1* all_x, const casadi_int* lookup_mode, casadi_int* iw, T1* w) { // NOLINT(whitespace/line_length)
  // Number of outputs, stored after the knot offsets
  casadi_int m = offset[3];
  casadi_int *starts;
  iw+=2+1;
  starts = iw;

  casadi_int stride1 = offset[1]-offset[0]-4;

  // Per-dimension de Boor evaluation
  simde__m256d d0[2], d1[2], d2[2];
  const T1* inv2[2] = {0, 0}; const T1* inv3[2] = {0, 0};

  // Per-dim cache slice: [intercept, slope, inv1[n_k], inv2[n_k], inv3[n_k]],
  // size 2 + 3*n_k per dim. Accumulate as we advance through dims.
  const T1* dim_cache0 = all_knots_cache;
  const T1* dim_cache1 = all_knots_cache
      ? all_knots_cache + 2 + 3*(offset[1] - offset[0]) : 0;
  starts[0] = casadi_blazing_boor_init<T1>(all_x[0], all_knots, dim_cache0,
      offset[0], offset[1], lookup_mode[0], &d0[0], &d1[0], &d2[0], &inv2[0], &inv3[0]);
  starts[1] = casadi_blazing_boor_init<T1>(all_x[1], all_knots, dim_cache1,
      offset[1], offset[2], lookup_mode[1], &d0[1], &d1[1], &d2[1], &inv2[1], &inv3[1]);

  // Corner of the 4x4 coefficient block. Precomputed derivative
  // coefficient tensors are zero-padded to the layout of c: same offset.
  // Outputs are stacked per output (nc apart).
  casadi_int nc = stride1*(offset[2]-offset[1]-4);
  casadi_int off = starts[1]*stride1 + starts[0];
  const T1* c0 = c + off;
  if (f) {
    casadi_blazing_tensor_ttv2_strided<T1>(f, m, c0, nc, stride1, &d0[0], &d0[1]);
  }

  if (J || H) {
    const T1* t0 = all_knots + offset[0] + starts[0];
    const T1* t1 = all_knots + offset[1] + starts[1];

    // Effective first-derivative basis: raw for precomputed, summation-by-parts for NPC
    simde__m256d J0, J1;
    if (dc) {
      J0 = d1[0];
      J1 = d1[1];
    } else {
      casadi_blazing_dbasis<T1>(&J0, &d1[0], t0, inv3[0]);
      casadi_blazing_dbasis<T1>(&J1, &d1[1], t1, inv3[1]);
    }

    // First derivatives: J(s, i) at J[s + m*i]. dC/dx0, dC/dx1 back to back
    // (m outputs each), or C itself (NPC)
    if (J) {
      const T1* j0 = dc ? dc + off : c0;
      casadi_int step = dc ? m*nc : 0;
      casadi_blazing_tensor_ttv2_strided<T1>(J, m, j0, nc, stride1, &J0, &d0[1]);
      casadi_blazing_tensor_ttv2_strided<T1>(J + m, m, j0 + step, nc, stride1, &d0[0], &J1);
    }

    // Second derivatives
    if (H) {
      // Effective second-derivative basis
      simde__m256d H0, H1;
      if (ddc) {
        H0 = d2[0];
        H1 = d2[1];
      } else {
        casadi_blazing_d2basis<T1>(&H0, &d2[0], t0, inv2[0], inv3[0]);
        casadi_blazing_d2basis<T1>(&H1, &d2[1], t1, inv2[1], inv3[1]);
      }

      // H(s + m*i, j) at H[s + m*i + 2*m*j]. d2C/dx0dx0, dx1dx1, dx0dx1 back to
      // back (m outputs each), or C itself (NPC)
      const T1* h0 = ddc ? ddc + off : c0;
      casadi_int step = ddc ? m*nc : 0;
      casadi_blazing_tensor_ttv2_strided<T1>(H, m, h0, nc, stride1, &H0, &d0[1]);
      casadi_blazing_tensor_ttv2_strided<T1>(H + 3*m, m, h0 + step, nc, stride1, &d0[0], &H1);
      casadi_blazing_tensor_ttv2_strided<T1>(H + m, m, h0 + 2*step, nc, stride1, &J0, &J1);
      for (casadi_int s = 0; s < m; ++s) H[2*m + s] = H[m + s];
    }
  }
}
