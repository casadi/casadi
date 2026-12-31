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

// SYMBOL "repsum_blocks"
template<typename T1>
void casadi_repsum_blocks(const T1* x, const casadi_int* sp_b, T1* r, const casadi_int* sp_r) {
  // Sum of the nonzero blocks of sp_b, each with the pattern of r; sp_r may be compact dense
  casadi_int br, bc, j, jc, kb, k, b, e;
  T1* rb;
  br = sp_r[0]; bc = sp_r[1];
  e = sp_r[2]==1 ? br*bc : sp_r[2+bc];
  for (k=0; k<e; ++k) r[k] = 0;
  for (j=0; j<sp_b[1]; ++j) {
    for (jc=0; jc<bc; ++jc) {
      b = sp_r[2]==1 ? jc*br : sp_r[2+jc];
      e = (sp_r[2]==1 ? b+br : sp_r[3+jc]) - b;
      rb = r+b;
      for (kb=sp_b[2+j]; kb<sp_b[3+j]; ++kb) {
        for (k=0; k<e; ++k) rb[k] += x[k];
        x += e;
      }
    }
  }
}
