#ifndef GAMLSS2_REML_H
#define GAMLSS2_REML_H

typedef struct {
  int ready, n, p, m, rows, lwork;
  int *rank, *pivot;
  double *X, *z, **root, *A, *y, *tau, *inverse, *product, *work;
} local_reml_qr;

void local_reml_qr_setup(
  local_reml_qr *qr, SEXP X, SEXP z, SEXP w, SEXP index,
  const double **penalties, SEXP rank, int m
);

double local_reml_qr_fit(
  local_reml_qr *qr, const double *lambda, double *b, double *P,
  double *quadratic, double *trace, double *condition_work, int *condition_iwork
);

int local_reml_chol(double *A, int p, double *work, int *iwork);

#define LOCAL_REML_MAXIT 500
#define LOCAL_REML_TOL 1e-7

#endif
