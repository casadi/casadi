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

// C-REPLACE "fmax" "casadi_fmax"
// C-REPLACE "fabs" "casadi_fabs"
// C-REPLACE "if_else" "casadi_if_else"
// C-REPLACE "std::numeric_limits<double>::infinity()" "casadi_inf"
// C-REPLACE "std::numeric_limits<T1>::quiet_NaN()" "casadi_nan"

// SYMBOL "norm_inf"
template<typename T1>
T1 casadi_norm_inf(casadi_int n, const T1* x) {
  casadi_int i;
  T1 ret = 0;
  T1 all_ordered = 1;
  for (i=0; i<n; ++i) {
    T1 magnitude = fabs(*x++);
    // fmax ignores NaNs. Only NaN fails this comparison, even in SX.
    all_ordered = all_ordered && magnitude <= std::numeric_limits<double>::infinity();
    ret = fmax(ret, magnitude);
  }
  return if_else(all_ordered, ret, std::numeric_limits<T1>::quiet_NaN());
}
