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

// C-REPLACE "isfinite" "casadi_isfinite"

// SYMBOL "newton_prob"
template<typename T1>
struct casadi_newton_prob {
  // Dimension
  casadi_int n;
  // Stopping criteria
  casadi_int max_iter;
  T1 abstol;
  T1 abstol_step;
  // Backtracking line search
  int line_search;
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
  if (p->line_search) {
    *sz_w += p->n; // x_trial
    *sz_w += p->n; // g_trial
  }
}

// SYMBOL "newton_flag_t"
typedef enum {
  CASADI_NEWTON_LINE_SEARCH_FAILED = -2,
  CASADI_NEWTON_NONFINITE = -1,
  CASADI_NEWTON_MAX_ITER = 0,
  CASADI_NEWTON_ABSTOL = 1,
  CASADI_NEWTON_ABSTOL_STEP = 2
} casadi_newton_flag_t;

// SYMBOL "newton_task_t"
typedef enum {
  CASADI_NEWTON_EVAL_G,
  CASADI_NEWTON_EVAL_JAC
} casadi_newton_task_t;

// SYMBOL "newton_next_t"
typedef enum {
  CASADI_NEWTON_RESET,
  CASADI_NEWTON_STEP,
  CASADI_NEWTON_DECREASE,
  CASADI_NEWTON_ACCEPT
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
  // Line search trial point and its residual
  T1* x_trial;
  T1* g_trial;
  // User task point and residual output
  T1* z;
  T1* r;
  // Line search step length, residual norm and step norm
  T1 alpha, g_norm, dx_norm;
  // Iteration counter
  casadi_int iter;
  // Solver status
  casadi_newton_flag_t status;
  // User task: evaluate g, or jac_g_x and g, at z into r
  casadi_newton_task_t task;
  // Result of the user task: nonzero if the evaluation failed
  int flag;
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
  if (p->line_search) {
    d->x_trial = *w; *w += p->n;
    d->g_trial = *w; *w += p->n;
  }
  // New solve
  d->iter = 0;
  d->next = CASADI_NEWTON_RESET;
}

// SYMBOL "newton_regular"
template<typename T1>
int casadi_newton_regular(casadi_int n, const T1* x) {
  casadi_int i;
  for (i=0; i<n; ++i) {
    if (!isfinite(x[i])) return 0;
  }
  return 1;
}

// SYMBOL "newton_trial"
template<typename T1>
int casadi_newton_trial(casadi_newton_data<T1>* d) {
  const casadi_newton_prob<T1>* p = d->prob;
  // Xtrial = Xk - alpha*J^(-1) g
  casadi_copy(d->x, p->n, d->x_trial);
  casadi_axpy(p->n, -d->alpha, d->g, d->x_trial);
  // Evaluate g at x_trial
  d->z = d->x_trial;
  d->r = d->g_trial;
  d->task = CASADI_NEWTON_EVAL_G;
  d->next = CASADI_NEWTON_DECREASE;
  return 1;
}

// SYMBOL "newton_backtrack"
template<typename T1>
int casadi_newton_backtrack(casadi_newton_data<T1>* d) {
  const casadi_newton_prob<T1>* p = d->prob;
  // Fail when the step has become too small
  if (d->alpha*d->dx_norm <= p->abstol_step) {
    d->status = CASADI_NEWTON_LINE_SEARCH_FAILED;
    return 0;
  }
  // Halve the step
  d->alpha *= 0.5;
  return casadi_newton_trial(d);
}

// SYMBOL "newton"
template<typename T1>
int casadi_newton(casadi_newton_data<T1>* d) {
    const casadi_newton_prob<T1>* p = d->prob;
    T1* t;
    while (1) {
      switch (d->next) {
      case CASADI_NEWTON_RESET:
        break;
      case CASADI_NEWTON_STEP:
        // Fail on a failed evaluation or a non-finite residual
        if (d->flag || !casadi_newton_regular(p->n, d->g)) {
          d->status = CASADI_NEWTON_NONFINITE;
          return 0;
        }

        // Check tolerance on residual
        d->g_norm = casadi_norm_inf(p->n, d->g);
        if (p->abstol>0 && d->g_norm <= p->abstol) {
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

        // Fail on a non-finite step, e.g. from a singular Jacobian
        if (!casadi_newton_regular(p->n, d->g)) {
          d->status = CASADI_NEWTON_NONFINITE;
          return 0;
        }

        // Check tolerance on step
        d->dx_norm = casadi_norm_inf(p->n, d->g);
        if (p->abstol_step>0 && d->dx_norm <= p->abstol_step) {
          casadi_axpy(p->n, -1., d->g, d->x);
          d->status = CASADI_NEWTON_ABSTOL_STEP;
          return 0;
        }

        // Line search, starting from the full step
        if (p->line_search) {
          d->alpha = 1;
          return casadi_newton_trial(d);
        }

        // Update Xk+1 = Xk - J^(-1) g
        casadi_axpy(p->n, -1., d->g, d->x);
        d->iter++;
        break;
      case CASADI_NEWTON_DECREASE:
        // Sufficient decrease of the residual: evaluate jac_g_x at x_trial
        if (!d->flag && casadi_newton_regular(p->n, d->g_trial)
            && casadi_norm_inf(p->n, d->g_trial) <= (1-d->alpha/2)*d->g_norm) {
          d->task = CASADI_NEWTON_EVAL_JAC;
          d->next = CASADI_NEWTON_ACCEPT;
          return 1;
        }
        return casadi_newton_backtrack(d);
      case CASADI_NEWTON_ACCEPT:
        // Accept x_trial if jac_g_x is regular there too
        if (d->flag || !casadi_newton_regular(p->sp_a[2+p->sp_a[1]], d->jac_g_x)
            || !casadi_newton_regular(p->n, d->g_trial)) {
          return casadi_newton_backtrack(d);
        }
        t = d->x; d->x = d->x_trial; d->x_trial = t;
        t = d->g; d->g = d->g_trial; d->g_trial = t;
        d->iter++;
        // Maximum number of iterations
        if (d->iter >= p->max_iter) {
          d->status = CASADI_NEWTON_MAX_ITER;
          return 0;
        }
        // jac_g_x is already available at x
        d->next = CASADI_NEWTON_STEP;
        continue;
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
}
