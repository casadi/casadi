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

// C-REPLACE "fabs" "casadi_fabs"
// C-REPLACE "fmax" "casadi_fmax"
// C-REPLACE "casadi_mni_is_nan<T1>(v)" "(v!=v)"
// C-REPLACE "casadi_mni_is_nan<T1>(ret)" "(ret!=ret)"

#if defined(__cplusplus)
template<typename T1>
inline bool casadi_mni_is_nan(const T1& x) {
  return casadi_limits<T1>::is_nan(x);
}
#endif

// SYMBOL "masked_norm_inf"
template<typename T1>
T1 casadi_masked_norm_inf(casadi_int n, const T1* x, const casadi_int* mask) {
  casadi_int i;
  T1 ret = 0;
  for (i=0; i<n; ++i) {
    if (mask[i]) {
      T1 v = fabs(x[i]);
      if (casadi_mni_is_nan<T1>(v)) {
        ret = v;
      } else if (!casadi_mni_is_nan<T1>(ret)) {
        ret = fmax(ret, v);
      }
    }
  }

  return ret;
}
