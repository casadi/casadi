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

// SYMBOL "sum1"
template<typename T1>
void casadi_sum1(const T1* x, const casadi_int* sp_x, T1* r) {
  // Sum over the rows; sp_x may be in compact dense form
  casadi_int nrow, ncol, cc;
  const casadi_int* colind;
  nrow = sp_x[0]; ncol = sp_x[1]; colind = sp_x+2;
  if (sp_x[2]==1 || colind[ncol]==nrow*ncol) {
    for (cc=0; cc<ncol; ++cc) *r++ = casadi_sum(x+cc*nrow, nrow);
  } else {
    for (cc=0; cc<ncol; ++cc) {
      if (colind[cc]==colind[cc+1]) continue;
      *r++ = casadi_sum(x+colind[cc], colind[cc+1]-colind[cc]);
    }
  }
}
