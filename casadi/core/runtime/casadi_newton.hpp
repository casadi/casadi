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

// SYMBOL "newton_prob"
template<typename T1>
struct casadi_newton_prob {
  // Dimension
  casadi_int n;
  // Stopping criteria
  casadi_int max_iter;
  T1 abstol;
  T1 abstol_step;
  // Sparsity of the Jacobian and of its QR factorization
  const casadi_int* sp_a;
  const casadi_int* sp_v;
  const casadi_int* sp_r;
  const casadi_int* prinv;
  const casadi_int* pc;
};
// C-REPLACE "casadi_newton_prob<T1>" "struct casadi_newton_prob"

// SYMBOL "newton_work"
template<typename T1>
void casadi_newton_work(const casadi_newton_prob<T1>* p, casadi_int* sz_w) {
  *sz_w = 0;
  *sz_w += p->n; // x
  *sz_w += p->n; // g
  *sz_w += p->sp_a[2+p->sp_a[1]]; // jac_g_x
  *sz_w += p->sp_a[0] + p->sp_a[1]; // lin_w
  *sz_w += p->sp_v[2+p->sp_v[1]]; // lin_v
  *sz_w += p->sp_r[2+p->sp_r[1]]; // lin_r
  *sz_w += p->sp_a[1]; // lin_beta
}

// SYMBOL "newton_flag_t"
typedef enum {
  CASADI_NEWTON_MAX_ITER,
  CASADI_NEWTON_ABSTOL,
  CASADI_NEWTON_ABSTOL_STEP
} casadi_newton_flag_t;

// SYMBOL "newton_task_t"
typedef enum {
  CASADI_NEWTON_EVAL_JAC
} casadi_newton_task_t;

// SYMBOL "newton_next_t"
typedef enum {
  CASADI_NEWTON_RESET,
  CASADI_NEWTON_STEP
} casadi_newton_next_t;

// SYMBOL "newton_data"
template<typename T1>
struct casadi_newton_data {
  // Problem structure
  const casadi_newton_prob<T1>* prob;
  // Iterate, residual (overwritten by the step) and Jacobian
  T1* x;
  T1* g;
  T1* jac_g_x;
  // QR factorization
  T1* lin_w;
  T1* lin_v;
  T1* lin_r;
  T1* lin_beta;
  // User task point and residual output
  T1* z;
  T1* r;
  // Iteration counter
  casadi_int iter;
  // Solver status
  casadi_newton_flag_t status;
  // User task: evaluate jac_g_x and g at z into r
  casadi_newton_task_t task;
  // Next step
  casadi_newton_next_t next;
};
// C-REPLACE "casadi_newton_data<T1>" "struct casadi_newton_data"

// SYMBOL "newton_set_work"
template<typename T1>
void casadi_newton_set_work(casadi_newton_data<T1>* d, T1** w) {
  const casadi_newton_prob<T1>* p = d->prob;
  d->x = *w; *w += p->n;
  d->g = *w; *w += p->n;
  d->jac_g_x = *w; *w += p->sp_a[2+p->sp_a[1]];
  d->lin_w = *w; *w += p->sp_a[0] + p->sp_a[1];
  d->lin_v = *w; *w += p->sp_v[2+p->sp_v[1]];
  d->lin_r = *w; *w += p->sp_r[2+p->sp_r[1]];
  d->lin_beta = *w; *w += p->sp_a[1];
  // New solve
  d->iter = 0;
  d->next = CASADI_NEWTON_RESET;
}

// SYMBOL "newton"
template<typename T1>
int casadi_newton(casadi_newton_data<T1>* d) {
    const casadi_newton_prob<T1>* p = d->prob;
    if (d->next == CASADI_NEWTON_STEP) {
      // Check tolerance on residual
      if (p->abstol>0 && casadi_norm_inf(p->n, d->g) <= p->abstol) {
        d->status = CASADI_NEWTON_ABSTOL;
        return 0;
      }

      // Factorize J
      casadi_qr(p->sp_a, d->jac_g_x, d->lin_w,
                p->sp_v, d->lin_v, p->sp_r, d->lin_r, d->lin_beta,
                p->prinv, p->pc);
      // Solve J^(-1) g
      casadi_qr_solve(d->g, 1, 0, p->sp_v, d->lin_v, p->sp_r, d->lin_r, d->lin_beta,
                      p->prinv, p->pc, d->lin_w);

      // Update Xk+1 = Xk - J^(-1) g
      casadi_axpy(p->n, -1., d->g, d->x);

      // Check tolerance on step
      if (p->abstol_step>0 && casadi_norm_inf(p->n, d->g) <= p->abstol_step) {
        d->status = CASADI_NEWTON_ABSTOL_STEP;
        return 0;
      }

      // We will need another newton step
      d->iter++;
    }

    // Maximum number of iterations
    if (d->iter >= p->max_iter) {
      d->status = CASADI_NEWTON_MAX_ITER;
      return 0;
    }

    // Evaluate jac_g_x at x
    d->z = d->x;
    d->r = d->g;
    d->task = CASADI_NEWTON_EVAL_JAC;
    d->next = CASADI_NEWTON_STEP;
    return 1;
}
