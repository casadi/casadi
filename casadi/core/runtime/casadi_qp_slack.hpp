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


// C-REPLACE "fmin" "casadi_fmin"
// C-REPLACE "fmax" "casadi_fmax"
// C-REPLACE "std::numeric_limits<T1>::infinity()" "casadi_inf"

// SYMBOL "qp_slack_prob"
template<typename T1>
struct casadi_qp_slack_prob {
  // User-facing dimensions and nonzero counts
  casadi_int nx, na, ns, nnz_h, nnz_hs;
  // Hard and softened constraint rows, softened simple bounds
  casadi_int nah, nas, nxs;
  const casadi_int *hard_a, *target_a, *target_x;
  // Source of each nonzero of the augmented A: k>=0 is nonzero k of A, -1 is +1, -2 is -1
  const casadi_int *amap;
  // Augmented dimensions and nonzero counts
  casadi_int nz, nc, nnz_a;
};
// C-REPLACE "casadi_qp_slack_prob<T1>" "struct casadi_qp_slack_prob"

// SYMBOL "qp_slack_setup"
template<typename T1>
void casadi_qp_slack_setup(casadi_qp_slack_prob<T1>* p) {
  p->nz = p->nx + p->ns;
  p->nc = p->nah + 2*p->nas + 2*p->nxs;
}

// SYMBOL "qp_slack_data"
template<typename T1>
struct casadi_qp_slack_data {
  // Problem structure
  const casadi_qp_slack_prob<T1>* prob;
  // User-facing QP, pointers into arg/res
  const T1 *h, *g, *a, *lba, *uba, *lbx, *ubx, *x0, *lam_x0, *lam_a0;
  const T1 *hs, *gs, *ubs, *s0, *lam_s0;
  T1 *f, *x, *lam_a, *lam_x, *s, *lam_s;
  // Augmented QP, z = [x; s]
  T1 *aug_h, *aug_g, *aug_a, *aug_lba, *aug_uba, *aug_lbz, *aug_ubz;
  T1 *aug_z0, *aug_lam_z0, *aug_lam_a0, *aug_z, *aug_lam_z, *aug_lam_a, *aug_f;
};
// C-REPLACE "casadi_qp_slack_data<T1>" "struct casadi_qp_slack_data"

// SYMBOL "qp_slack_work"
template<typename T1>
void casadi_qp_slack_work(const casadi_qp_slack_prob<T1>* p, casadi_int* sz_arg,
    casadi_int* sz_res, casadi_int* sz_iw, casadi_int* sz_w) {
  (void)sz_arg; (void)sz_res; (void)sz_iw;
  *sz_w += p->nnz_h + p->nnz_hs + p->nnz_a + 7*p->nz + 4*p->nc + 1;
}

// SYMBOL "qp_slack_set_work"
template<typename T1>
void casadi_qp_slack_set_work(casadi_qp_slack_data<T1>* d, const T1*** arg, T1*** res,
    casadi_int** iw, T1** w) {
  const casadi_qp_slack_prob<T1>* p = d->prob;
  (void)arg; (void)res; (void)iw;
  d->aug_h = *w; *w += p->nnz_h + p->nnz_hs;
  d->aug_g = *w; *w += p->nz;
  d->aug_a = *w; *w += p->nnz_a;
  d->aug_lba = *w; *w += p->nc;
  d->aug_uba = *w; *w += p->nc;
  d->aug_lbz = *w; *w += p->nz;
  d->aug_ubz = *w; *w += p->nz;
  d->aug_z0 = *w; *w += p->nz;
  d->aug_lam_z0 = *w; *w += p->nz;
  d->aug_lam_a0 = *w; *w += p->nc;
  d->aug_z = *w; *w += p->nz;
  d->aug_lam_z = *w; *w += p->nz;
  d->aug_lam_a = *w; *w += p->nc;
  d->aug_f = *w; *w += 1;
}

// SYMBOL "qp_slack_copy"
template<typename T1>
void casadi_qp_slack_copy(const T1* x, casadi_int n, T1* y, T1 def) {
  casadi_int i;
  for (i=0; i<n; ++i) y[i] = x ? x[i] : def;
}

// SYMBOL "qp_slack_expand"
template<typename T1>
void casadi_qp_slack_expand(casadi_qp_slack_data<T1>* d) {
  casadi_int i, k, m, off;
  T1 lam0, inf;
  T1 *lba, *uba, *lam;
  const casadi_qp_slack_prob<T1>* p = d->prob;
  inf = std::numeric_limits<T1>::infinity();
  // H = blkdiag(H, Hs), g = [g; gs]
  casadi_qp_slack_copy(d->h, p->nnz_h, d->aug_h, 0.);
  casadi_qp_slack_copy(d->hs, p->nnz_hs, d->aug_h + p->nnz_h, 0.);
  casadi_qp_slack_copy(d->g, p->nx, d->aug_g, 0.);
  casadi_qp_slack_copy(d->gs, p->ns, d->aug_g + p->nx, 0.);
  // Augmented A, picking the nonzeros of A and the structural +-1 of S
  for (k=0; k<p->nnz_a; ++k) {
    m = p->amap[k];
    if (m>=0) {
      d->aug_a[k] = d->a ? d->a[m] : 0;
    } else {
      d->aug_a[k] = m==-1 ? 1 : -1;
    }
  }
  // Simple bounds; softened ones move to constraint rows, the variable goes free
  casadi_qp_slack_copy(d->lbx, p->nx, d->aug_lbz, -inf);
  casadi_qp_slack_copy(d->ubx, p->nx, d->aug_ubz, inf);
  casadi_qp_slack_copy(d->x0, p->nx, d->aug_z0, 0.);
  casadi_qp_slack_copy(d->lam_x0, p->nx, d->aug_lam_z0, 0.);
  for (k=0; k<p->nxs; ++k) {
    i = p->target_x[k];
    d->aug_lbz[i] = -inf;
    d->aug_ubz[i] = inf;
    d->aug_lam_z0[i] = 0;
  }
  // Slacks: 0 <= s <= ubs
  casadi_fill(d->aug_lbz + p->nx, p->ns, 0.);
  casadi_qp_slack_copy(d->ubs, p->ns, d->aug_ubz + p->nx, inf);
  casadi_qp_slack_copy(d->s0, p->ns, d->aug_z0 + p->nx, 0.);
  casadi_qp_slack_copy(d->lam_s0, p->ns, d->aug_lam_z0 + p->nx, 0.);
  lba = d->aug_lba;
  uba = d->aug_uba;
  lam = d->aug_lam_a0;
  // Hard constraints
  for (k=0; k<p->nah; ++k) {
    i = p->hard_a[k];
    lba[k] = d->lba ? d->lba[i] : -inf;
    uba[k] = d->uba ? d->uba[i] : inf;
    lam[k] = d->lam_a0 ? d->lam_a0[i] : 0;
  }
  // Relaxed constraints; the multiplier guess is split by sign over the one-sided rows
  for (k=0; k<p->nas; ++k) {
    i = p->target_a[k];
    lam0 = d->lam_a0 ? d->lam_a0[i] : 0;
    lba[p->nah+k] = d->lba ? d->lba[i] : -inf;
    uba[p->nah+k] = inf;
    lam[p->nah+k] = fmin(lam0, 0.);
    lba[p->nah+p->nas+k] = -inf;
    uba[p->nah+p->nas+k] = d->uba ? d->uba[i] : inf;
    lam[p->nah+p->nas+k] = fmax(lam0, 0.);
  }
  // Relaxed simple bounds
  off = p->nah + 2*p->nas;
  for (k=0; k<p->nxs; ++k) {
    i = p->target_x[k];
    lam0 = d->lam_x0 ? d->lam_x0[i] : 0;
    lba[off+k] = d->lbx ? d->lbx[i] : -inf;
    uba[off+k] = inf;
    lam[off+k] = fmin(lam0, 0.);
    lba[off+p->nxs+k] = -inf;
    uba[off+p->nxs+k] = d->ubx ? d->ubx[i] : inf;
    lam[off+p->nxs+k] = fmax(lam0, 0.);
  }
}

// SYMBOL "qp_slack_collect"
template<typename T1>
void casadi_qp_slack_collect(casadi_qp_slack_data<T1>* d) {
  casadi_int k, off;
  const casadi_qp_slack_prob<T1>* p = d->prob;
  const T1* lam = d->aug_lam_a;
  casadi_copy(d->aug_f, 1, d->f);
  casadi_copy(d->aug_z, p->nx, d->x);
  casadi_copy(d->aug_z + p->nx, p->ns, d->s);
  casadi_copy(d->aug_lam_z, p->nx, d->lam_x);
  casadi_copy(d->aug_lam_z + p->nx, p->ns, d->lam_s);
  if (d->lam_a) {
    // Hard constraints map one-to-one; at most one of two one-sided rows is active
    for (k=0; k<p->nah; ++k) d->lam_a[p->hard_a[k]] = lam[k];
    for (k=0; k<p->nas; ++k) {
      d->lam_a[p->target_a[k]] = lam[p->nah+k] + lam[p->nah+p->nas+k];
    }
  }
  if (d->lam_x) {
    off = p->nah + 2*p->nas;
    for (k=0; k<p->nxs; ++k) {
      d->lam_x[p->target_x[k]] = lam[off+k] + lam[off+p->nxs+k];
    }
  }
}
