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
// C-REPLACE "casadi_blazing_tensor_ttv3_strided<T1>" "casadi_blazing_tensor_ttv3_strided"

// SYMBOL "blazing_3d_boor_eval"
template<typename T1>
void casadi_blazing_3d_boor_eval(T1* f, T1* J, T1* H, const T1* all_knots, const T1* all_knots_cache, const casadi_int* offset, const T1* c, const T1* dc, const T1* ddc, const T1* all_x, const casadi_int* lookup_mode, casadi_int* iw, T1* w) { // NOLINT(whitespace/line_length)
  // Number of outputs, stored after the knot offsets
  casadi_int m = offset[4];
  casadi_int *starts;
  iw+=3+1;
  starts = iw;

  casadi_int stride1 = offset[1]-offset[0]-4;
  casadi_int stride2 = (offset[2]-offset[1]-4)*stride1;

  // Per-dimension de Boor evaluation. Per-dim cache slice is
  // [intercept, slope, inv1[n_k], inv2[n_k], inv3[n_k]] -- size 2 + 3*n_k.
  simde__m256d d0[3], d1[3], d2[3];
  const T1* inv2[3] = {0, 0, 0}; const T1* inv3[3] = {0, 0, 0};
  const T1* dim_cache = all_knots_cache;
  for (int i = 0; i < 3; ++i) {
    starts[i] = casadi_blazing_boor_init<T1>(all_x[i], all_knots, dim_cache,
        offset[i], offset[i+1], lookup_mode[i], &d0[i], &d1[i], &d2[i], &inv2[i], &inv3[i]);
    if (dim_cache) dim_cache += 2 + 3 * (offset[i+1] - offset[i]);
  }

  // Corner of the 4x4x4 coefficient block. Precomputed derivative
  // coefficient tensors are zero-padded to the layout of c: same offset.
  // Outputs are stacked per output (nc apart).
  casadi_int nc = stride2*(offset[3]-offset[2]-4);
  casadi_int off = starts[1]*stride1 + starts[2]*stride2 + starts[0];
  const T1* c0 = c + off;
  if (f) {
    casadi_blazing_tensor_ttv3_strided<T1>(f, m, c0, nc, stride1, stride2,
      &d0[0], &d0[1], &d0[2]);
  }

  // Jacobian and Hessian share knot pointers and J bases
  if (J || H) {
    const T1* t[3];
    for (int i = 0; i < 3; ++i) {
      t[i] = all_knots + offset[i] + starts[i];
    }

    // Effective first-derivative basis: raw for precomputed, summation-by-parts for NPC
    simde__m256d Ji[3];
    for (int i = 0; i < 3; ++i) {
      if (dc) {
        Ji[i] = d1[i];
      } else {
        casadi_blazing_dbasis<T1>(&Ji[i], &d1[i], t[i], inv3[i]);
      }
    }

    // First derivatives: J(s, i) at J[s + m*i]. dC/dx0, dC/dx1, dC/dx2 back to
    // back (m outputs each), or C itself (NPC)
    if (J) {
      const T1* j0 = dc ? dc + off : c0;
      casadi_int step = dc ? m*nc : 0;
      casadi_blazing_tensor_ttv3_strided<T1>(J, m, j0, nc, stride1, stride2,
        &Ji[0], &d0[1], &d0[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(J + m, m, j0 + step, nc, stride1, stride2,
        &d0[0], &Ji[1], &d0[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(J + 2*m, m, j0 + 2*step, nc, stride1, stride2,
        &d0[0], &d0[1], &Ji[2]);
    }

    // Second derivatives
    if (H) {
      // Effective second-derivative basis
      simde__m256d Hi[3];
      for (int i = 0; i < 3; ++i) {
        if (ddc) {
          Hi[i] = d2[i];
        } else {
          casadi_blazing_d2basis<T1>(&Hi[i], &d2[i], t[i], inv2[i], inv3[i]);
        }
      }
      // H(s + m*i, j) at H[s + m*i + 3*m*j]. d2C/dx0dx0, dx1dx1, dx2dx2, dx0dx1,
      // dx1dx2, dx2dx0 back to back (m outputs each), or C itself (NPC)
      const T1* h0 = ddc ? ddc + off : c0;
      casadi_int step = ddc ? m*nc : 0;
      casadi_blazing_tensor_ttv3_strided<T1>(H, m, h0, nc, stride1, stride2,
        &Hi[0], &d0[1], &d0[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(H + 4*m, m, h0 + step, nc, stride1, stride2,
        &d0[0], &Hi[1], &d0[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(H + 8*m, m, h0 + 2*step, nc, stride1, stride2,
        &d0[0], &d0[1], &Hi[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(H + m, m, h0 + 3*step, nc, stride1, stride2,
        &Ji[0], &Ji[1], &d0[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(H + 5*m, m, h0 + 4*step, nc, stride1, stride2,
        &d0[0], &Ji[1], &Ji[2]);
      casadi_blazing_tensor_ttv3_strided<T1>(H + 2*m, m, h0 + 5*step, nc, stride1, stride2,
        &Ji[0], &d0[1], &Ji[2]);
      // Symmetric entries: H(1,0)=H(0,1), H(2,1)=H(1,2), H(2,0)=H(0,2)
      for (casadi_int s = 0; s < m; ++s) {
        H[3*m + s] = H[m + s];
        H[7*m + s] = H[5*m + s];
        H[6*m + s] = H[2*m + s];
      }
    }
  }
}
