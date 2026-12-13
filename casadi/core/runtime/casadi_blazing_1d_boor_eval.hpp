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
// C-REPLACE "casadi_blazing_tensor_ttv1_strided<T1>" "casadi_blazing_tensor_ttv1_strided"

// SYMBOL "blazing_1d_boor_eval"
template<typename T1>
void casadi_blazing_1d_boor_eval(T1* f, T1* J, T1* H, const T1* all_knots, const T1* all_knots_cache, const casadi_int* offset, const T1* c, const T1* dc, const T1* ddc, const T1* all_x, const casadi_int* lookup_mode, casadi_int* iw, T1* w) { // NOLINT(whitespace/line_length)
  // Number of outputs, stored after the knot offsets
  casadi_int m = offset[2];
  casadi_int *starts;
  iw+=1+1;
  starts = iw;

  simde__m256d boor0_d2, boor0_d1, boor0_d0;
  const T1* inv2_0 = 0; const T1* inv3_0 = 0;
  // For 1D the cache slice is just the global cache.
  starts[0] = casadi_blazing_boor_init<T1>(all_x[0], all_knots, all_knots_cache,
      offset[0], offset[1], lookup_mode[0], &boor0_d0, &boor0_d1, &boor0_d2, &inv2_0, &inv3_0);

  // First of the 4 coefficients. Outputs are stacked per output (nc apart).
  casadi_int nc = offset[1]-offset[0]-4;
  const T1* c0 = c + starts[0];
  if (f) {
    casadi_blazing_tensor_ttv1_strided<T1>(f, m, c0, nc, &boor0_d0);
  }

  if (J || H) {
    const T1* t0 = all_knots + offset[0] + starts[0];

    // First derivative
    if (J) {
      if (dc) {
        // Precomputed derivative coefficients (zero-padded to the layout of c)
        casadi_blazing_tensor_ttv1_strided<T1>(J, m, dc + starts[0], nc, &boor0_d1);
      } else {
        // NPC: summation by parts
        simde__m256d boor0_J;
        casadi_blazing_dbasis<T1>(&boor0_J, &boor0_d1, t0, inv3_0);
        casadi_blazing_tensor_ttv1_strided<T1>(J, m, c0, nc, &boor0_J);
      }
    }

    // Second derivative
    if (H) {
      if (ddc) {
        // Precomputed derivative coefficients (zero-padded to the layout of c)
        casadi_blazing_tensor_ttv1_strided<T1>(H, m, ddc + starts[0], nc, &boor0_d2);
      } else {
        // NPC: summation by parts (applied twice)
        simde__m256d boor0_H;
        casadi_blazing_d2basis<T1>(&boor0_H, &boor0_d2, t0, inv2_0, inv3_0);
        casadi_blazing_tensor_ttv1_strided<T1>(H, m, c0, nc, &boor0_H);
      }
    }
  }
}
