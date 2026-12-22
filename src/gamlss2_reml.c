#define USE_FC_LEN_T

#include <math.h>
#include <float.h>
#include <limits.h>

#include <R.h>
#include <Rinternals.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>

#ifndef FCONE
# define FCONE
#endif

#include "gamlss2_reml.h"

int local_reml_chol(double *A, int p, double *work, int *iwork)
{
  const char upper = 'U', one_norm = '1', non_unit = 'N';
  int info;
  double reciprocal_condition;
  F77_CALL(dpotrf)(&upper, &p, A, &p, &info FCONE);
  if(info < 0)
    error("local REML Cholesky factorization failed (info = %d)", info);
  if(info > 0) return 0;
  F77_CALL(dtrcon)(
    &one_norm, &upper, &non_unit, &p, A, &p, &reciprocal_condition,
    work, iwork, &info FCONE FCONE FCONE
  );
  return info == 0 && R_FINITE(reciprocal_condition) &&
    reciprocal_condition >= sqrt(sqrt(DBL_EPSILON));
}

void local_reml_qr_setup(
  local_reml_qr *qr, SEXP X, SEXP z, SEXP w, SEXP index,
  const double **penalties, SEXP rank, int m
)
{
  int n = length(z), p = ncols(X), nr = nrows(X);
  qr->n = n;
  qr->p = p;
  qr->m = m;
  qr->rank = (int *) R_alloc((size_t) m, sizeof(int));
  qr->pivot = (int *) R_alloc((size_t) p, sizeof(int));
  qr->root = (double **) R_alloc((size_t) m, sizeof(double *));
  qr->X = (double *) R_alloc((size_t) n * p, sizeof(double));
  qr->z = (double *) R_alloc((size_t) n, sizeof(double));
  for(int i = 0; i < n; i++) {
    double wi = REAL(w)[i], zi = REAL(z)[i];
    if(!R_FINITE(wi) || wi < 0.0 || !R_FINITE(zi))
      error("local REML requires finite responses and non-negative weights");
    double sw = sqrt(wi);
    int row = isNull(index) ? i : INTEGER(index)[i] - 1;
    qr->z[i] = sw * zi;
    for(int j = 0; j < p; j++)
      qr->X[i + (R_xlen_t) j * n] = sw * REAL(X)[row + (R_xlen_t) j * nr];
  }

  double *A = (double *) R_alloc((size_t) p * p, sizeof(double));
  double *vectors = (double *) R_alloc((size_t) p * p, sizeof(double));
  double *values = (double *) R_alloc((size_t) p, sizeof(double));
  int *support = (int *) R_alloc(2 * (size_t) p, sizeof(int));
  const char vectors_job = 'V', all = 'A', lower = 'L';
  const double zero = 0.0;
  const int unused = 0, query = -1;
  int found, info, liwork;
  double lwork;
  F77_CALL(dsyevr)(
    &vectors_job, &all, &lower, &p, A, &p, &zero, &zero, &unused, &unused,
    &zero, &found, values, vectors, &p, support, &lwork, &query,
    &liwork, &query, &info FCONE FCONE FCONE
  );
  if(info != 0)
    error("local REML penalty workspace query failed (info = %d)", info);
  int eigen_lwork = (int) lwork;
  double *eigen_work = (double *) R_alloc((size_t) eigen_lwork, sizeof(double));
  int *eigen_iwork = (int *) R_alloc((size_t) liwork, sizeof(int));
  size_t rows = (size_t) n;
  for(int k = 0; k < m; k++) {
    for(R_xlen_t i = 0; i < (R_xlen_t) p * p; i++)
      A[i] = penalties[k][i];
    F77_CALL(dsyevr)(
      &vectors_job, &all, &lower, &p, A, &p, &zero, &zero, &unused, &unused,
      &zero, &found, values, vectors, &p, support, eigen_work, &eigen_lwork,
      eigen_iwork, &liwork, &info FCONE FCONE FCONE
    );
    if(info != 0 || found != p)
      error("local REML penalty eigendecomposition failed (info = %d)", info);
    double scale = 1.0;
    for(int i = 0; i < p; i++)
      if(fabs(values[i]) > scale) scale = fabs(values[i]);
    double tolerance = sqrt(DBL_EPSILON) * scale;
    if(values[0] < -tolerance)
      error("penalty matrix is not positive semi-definite");
    int rk = 0;
    if(k < length(rank)) {
      double requested = REAL(rank)[k];
      if(!R_FINITE(requested) || requested < 0.0 || requested > p ||
          requested != floor(requested))
        error("invalid local REML penalty rank");
      rk = (int) requested;
      if(rk < p && values[p - rk - 1] > tolerance)
        error("penalty rank does not match its null space");
    } else {
      for(int i = 0; i < p; i++)
        if(values[i] > tolerance) rk++;
    }
    qr->rank[k] = rk;
    rows += rk;
    qr->root[k] = (double *) R_alloc((size_t) rk * p, sizeof(double));
    for(int j = 0; j < p; j++) {
      for(int i = 0; i < rk; i++) {
        int column = p - i - 1;
        qr->root[k][i + (R_xlen_t) j * rk] =
          sqrt(fmax(0.0, values[column])) * vectors[j + (R_xlen_t) column * p];
      }
    }
  }
  if(rows > INT_MAX || rows < (size_t) p)
    error("invalid local REML augmented design size");
  qr->rows = (int) rows;
  qr->A = (double *) R_alloc(rows * p, sizeof(double));
  qr->y = (double *) R_alloc(rows, sizeof(double));
  qr->tau = (double *) R_alloc((size_t) p, sizeof(double));
  qr->inverse = (double *) R_alloc((size_t) p * p, sizeof(double));
  qr->product = (double *) R_alloc((size_t) (n > p ? n : p) * p, sizeof(double));
  F77_CALL(dgeqp3)(
    &qr->rows, &p, qr->A, &qr->rows, qr->pivot, qr->tau, &lwork, &query, &info
  );
  if(info != 0)
    error("local REML QR workspace query failed (info = %d)", info);
  qr->lwork = (int) lwork;
  const char left = 'L', transpose = 'T';
  const int one = 1;
  F77_CALL(dormqr)(
    &left, &transpose, &qr->rows, &one, &p, qr->A, &qr->rows,
    qr->tau, qr->y, &qr->rows, &lwork, &query, &info FCONE FCONE
  );
  if(info != 0)
    error("local REML QR response workspace query failed (info = %d)", info);
  if((int) lwork > qr->lwork) qr->lwork = (int) lwork;
  qr->work = (double *) R_alloc((size_t) qr->lwork, sizeof(double));
  qr->ready = 1;
}

double local_reml_qr_fit(
  local_reml_qr *qr, const double *lambda, double *b, double *P,
  double *quadratic, double *trace, double *condition_work, int *condition_iwork
)
{
  int n = qr->n, p = qr->p, rows = qr->rows, info;
  const char upper = 'U', non_unit = 'N', no_transpose = 'N';
  const char left = 'L', right = 'R', transpose = 'T', one_norm = '1';
  const int one_rhs = 1;
  const double one = 1.0, zero = 0.0;
  for(int j = 0; j < p; j++) {
    qr->pivot[j] = 0;
    for(int i = 0; i < n; i++)
      qr->A[i + (R_xlen_t) j * rows] = qr->X[i + (R_xlen_t) j * n];
    int offset = n;
    for(int k = 0; k < qr->m; k++) {
      int rk = qr->rank[k];
      double scale = sqrt(lambda[k]);
      for(int i = 0; i < rk; i++)
        qr->A[offset + i + (R_xlen_t) j * rows] =
          scale * qr->root[k][i + (R_xlen_t) j * rk];
      offset += rk;
    }
  }
  for(int i = 0; i < rows; i++) qr->y[i] = i < n ? qr->z[i] : 0.0;
  F77_CALL(dgeqp3)(
    &rows, &p, qr->A, &rows, qr->pivot, qr->tau, qr->work, &qr->lwork, &info
  );
  if(info != 0)
    error("local REML QR factorization failed (info = %d)", info);
  double reciprocal_condition;
  F77_CALL(dtrcon)(
    &one_norm, &upper, &non_unit, &p, qr->A, &rows, &reciprocal_condition,
    condition_work, condition_iwork, &info FCONE FCONE FCONE
  );
  if(info != 0 || !R_FINITE(reciprocal_condition) ||
      reciprocal_condition < DBL_EPSILON)
    error("singular local REML augmented design");
  F77_CALL(dormqr)(
    &left, &transpose, &rows, &one_rhs, &p, qr->A, &rows,
    qr->tau, qr->y, &rows, qr->work, &qr->lwork, &info FCONE FCONE
  );
  if(info != 0)
    error("local REML QR response transformation failed (info = %d)", info);
  F77_CALL(dtrtrs)(
    &upper, &no_transpose, &non_unit, &p, &one_rhs, qr->A, &rows,
    qr->y, &rows, &info FCONE FCONE FCONE
  );
  if(info != 0)
    error("local REML QR coefficient solve failed (info = %d)", info);
  for(int j = 0; j < p; j++) {
    b[qr->pivot[j] - 1] = qr->y[j];
    for(int i = 0; i < p; i++)
      qr->inverse[i + (R_xlen_t) j * p] =
        i <= j ? qr->A[i + (R_xlen_t) j * rows] : 0.0;
  }
  F77_CALL(dtrtri)(&upper, &non_unit, &p, qr->inverse, &p, &info FCONE FCONE);
  if(info != 0)
    error("local REML QR inverse failed (info = %d)", info);
  for(int j = 0; j < p; j++)
    for(int i = 0; i < n; i++)
      qr->product[i + (R_xlen_t) j * n] =
        qr->X[i + (R_xlen_t) (qr->pivot[j] - 1) * n];
  F77_CALL(dtrsm)(
    &right, &upper, &no_transpose, &non_unit, &n, &p, &one,
    qr->A, &rows, qr->product, &n FCONE FCONE FCONE FCONE
  );
  long double edf = 0.0L;
  for(R_xlen_t i = 0; i < (R_xlen_t) n * p; i++)
    edf += (long double) qr->product[i] * qr->product[i];
  F77_CALL(dsyrk)(
    &upper, &no_transpose, &p, &p, &one, qr->inverse, &p,
    &zero, qr->product, &p FCONE FCONE
  );
  for(int j = 0; j < p; j++) {
    for(int i = 0; i <= j; i++) {
      int pi = qr->pivot[i] - 1, pj = qr->pivot[j] - 1;
      P[pi + (R_xlen_t) pj * p] = P[pj + (R_xlen_t) pi * p] =
        qr->product[i + (R_xlen_t) j * p];
    }
  }
  for(int k = 0; k < qr->m; k++) {
    int rk = qr->rank[k];
    long double q = 0.0L, tr = 0.0L;
    for(int i = 0; i < rk; i++) {
      long double value = 0.0L;
      for(int j = 0; j < p; j++)
        value += (long double) qr->root[k][i + (R_xlen_t) j * rk] * b[j];
      q += value * value;
    }
    if(rk > 0) {
      for(int j = 0; j < p; j++)
        for(int i = 0; i < rk; i++)
          qr->product[i + (R_xlen_t) j * rk] =
            qr->root[k][i + (R_xlen_t) (qr->pivot[j] - 1) * rk];
      F77_CALL(dtrsm)(
        &right, &upper, &no_transpose, &non_unit, &rk, &p, &one,
        qr->A, &rows, qr->product, &rk FCONE FCONE FCONE FCONE
      );
      for(R_xlen_t i = 0; i < (R_xlen_t) rk * p; i++)
        tr += (long double) qr->product[i] * qr->product[i];
    }
    quadratic[k] = (double) q;
    trace[k] = (double) tr;
  }
  return (double) edf;
}

/* Coupled local REML updates for multiple penalty matrices. */
SEXP calc_smooth_reml(
  SEXP X, SEXP z, SEXP w, SEXP XWX, SEXP XWz, SEXP penalties,
  SEXP lambda, SEXP index, SEXP penalty_basis, SEXP rank
)
{
  int fixed = isNull(penalty_basis);
  if(!isReal(X) || !isMatrix(X) || !isReal(XWX) || !isMatrix(XWX) ||
      !isNewList(penalties) || (!fixed && !isNewList(penalty_basis)))
    error("invalid local REML inputs");
  int nr = nrows(X), p = ncols(X), n = length(z), m = length(penalties);
  if(nr < 1 || n < 1 || p < 1 || m < 1 || nrows(XWX) != p || ncols(XWX) != p ||
      !isReal(z) || !isReal(w) || XLENGTH(w) != n ||
      !isReal(XWz) || XLENGTH(XWz) != p || !isReal(lambda) ||
      XLENGTH(lambda) != m || (!fixed && length(penalty_basis) != m) ||
      (!isNull(rank) && !isReal(rank)))
    error("incompatible local REML inputs");

  int binned = !isNull(index);
  if(binned) {
    if(!isInteger(index) || XLENGTH(index) != n)
      error("invalid local REML bin index");
    for(int i = 0; i < n; i++)
      if(INTEGER(index)[i] < 1 || INTEGER(index)[i] > nr)
        error("invalid local REML bin index");
  } else if(nr != n) {
    error("incompatible local REML response");
  }

  const double **Sptr = (const double **) R_alloc((size_t) m, sizeof(double *));
  const double **Tptr = (const double **) R_alloc((size_t) m, sizeof(double *));
  int r = fixed ? 0 : -1;
  for(int k = 0; k < m; k++) {
    SEXP S = VECTOR_ELT(penalties, k);
    if(!isReal(S) || !isMatrix(S) || nrows(S) != p || ncols(S) != p)
      error("incompatible local REML penalties");
    Sptr[k] = REAL(S);
    if(fixed) continue;
    SEXP T = VECTOR_ELT(penalty_basis, k);
    if(!isReal(T) || !isMatrix(T) || nrows(T) < 1 || nrows(T) != ncols(T) ||
        (r >= 0 && nrows(T) != r))
      error("incompatible local REML penalties");
    if(r < 0) r = nrows(T);
    Tptr[k] = REAL(T);
  }

  SEXP coefficients, fitted, P, lambdas;
  PROTECT(coefficients = allocVector(REALSXP, p));
  PROTECT(fitted = allocVector(REALSXP, n));
  PROTECT(P = allocMatrix(REALSXP, p, p));
  PROTECT(lambdas = duplicate(lambda));
  double *b = REAL(coefficients), *fit = REAL(fitted), *Pptr = REAL(P);
  double *lptr = REAL(lambdas);
  double *work = (double *) R_alloc(
    (size_t) nr + (size_t) r * r + 3 * (size_t) m, sizeof(double)
  );
  double *xb = work, *G = xb + nr, *quadratic = G + (size_t) r * r;
  double *trace_penalty = quadratic + m, *next = trace_penalty + m;
  const double *B = REAL(XWX), *c = REAL(XWz);
  for(int k = 0; k < m; k++)
    if(!R_FINITE(lptr[k]) || lptr[k] < 0.0 || (!fixed && lptr[k] == 0.0))
      error("invalid local REML smoothing parameter");

  const char upper = 'U', no_transpose = 'N';
  const int increment = 1, nrhs = 1;
  const double one = 1.0, zero = 0.0;
  int info = 0;
  double edf = 0.0;
  int final = 0;
  double *condition_work = (double *) R_alloc(3 * (size_t) p, sizeof(double));
  int *condition_iwork = (int *) R_alloc((size_t) p, sizeof(int));
  local_reml_qr qr = {0};
  int qr_active = 0;

  int iterations = 0, converged = fixed;
  for(;;) {
    final = converged || iterations == LOCAL_REML_MAXIT;

    if(!qr_active) {
      for(int j = 0; j < p; j++) {
        for(int i = 0; i <= j; i++) {
          R_xlen_t ij = i + (R_xlen_t) j * p;
          long double value = B[ij];
          for(int k = 0; k < m; k++)
            value += (long double) lptr[k] * Sptr[k][ij];
          Pptr[ij] = (double) value;
        }
        b[j] = c[j];
      }
      qr_active = !local_reml_chol(Pptr, p, condition_work, condition_iwork);
    }
    if(qr_active) {
      if(!qr.ready) local_reml_qr_setup(&qr, X, z, w, index, Sptr, rank, m);
      edf = local_reml_qr_fit(&qr, lptr, b, Pptr, quadratic, trace_penalty,
        condition_work, condition_iwork);
    } else {
      F77_CALL(dpotrs)(&upper, &p, &nrhs, Pptr, &p, b, &p, &info FCONE);
      if(info != 0)
        error("local REML triangular solve failed (info = %d)", info);
      F77_CALL(dpotri)(&upper, &p, Pptr, &p, &info FCONE);
      if(info != 0)
        error("local REML inverse failed (info = %d)", info);

      long double edf_value = 0.0L;
      for(int j = 0; j < p; j++) {
        for(int i = 0; i < p; i++) {
          R_xlen_t ij = i + (R_xlen_t) j * p;
          R_xlen_t ji = j + (R_xlen_t) i * p;
          edf_value += (long double) B[ij] * Pptr[i <= j ? ij : ji];
        }
      }
      edf = (double) edf_value;
    }

    if(final) {
      F77_CALL(dgemv)(
        &no_transpose, &nr, &p, &one, REAL(X), &nr, b, &increment,
        &zero, xb, &increment FCONE
      );
      for(int i = 0; i < n; i++)
        fit[i] = xb[binned ? INTEGER(index)[i] - 1 : i];
      break;
    }

    for(int j = 0; j < r; j++) {
      for(int i = 0; i <= j; i++) {
        R_xlen_t ij = i + (R_xlen_t) j * r;
        long double value = 0.0L;
        for(int k = 0; k < m; k++)
          value += (long double) lptr[k] * Tptr[k][ij];
        G[ij] = (double) value;
      }
    }
    F77_CALL(dpotrf)(&upper, &r, G, &r, &info FCONE);
    if(info != 0)
      error("local REML penalty factorization failed (info = %d)", info);
    F77_CALL(dpotri)(&upper, &r, G, &r, &info FCONE);
    if(info != 0)
      error("local REML penalty inverse failed (info = %d)", info);

    for(int k = 0; k < m; k++) {
      long double q = 0.0L, trP = 0.0L, trG = 0.0L;
      if(qr_active) {
        q = quadratic[k];
        trP = trace_penalty[k];
      } else {
        for(int j = 0; j < p; j++) {
          long double Sbj = 0.0L;
          for(int i = 0; i < p; i++) {
            R_xlen_t ij = i + (R_xlen_t) j * p;
            R_xlen_t ji = j + (R_xlen_t) i * p;
            Sbj += (long double) Sptr[k][ij] * b[i];
            trP += (long double) Sptr[k][ij] * Pptr[i <= j ? ij : ji];
          }
          q += (long double) b[j] * Sbj;
        }
      }
      for(int j = 0; j < r; j++) {
        for(int i = 0; i < r; i++) {
          R_xlen_t ij = i + (R_xlen_t) j * r;
          R_xlen_t ji = j + (R_xlen_t) i * r;
          trG += (long double) Tptr[k][ij] * G[i <= j ? ij : ji];
        }
      }
      quadratic[k] = (double) q;
      trace_penalty[k] = (double) (trG - trP);
    }

    double change = 0.0;
    for(int k = 0; k < m; k++) {
      double q = quadratic[k], a = trace_penalty[k];
      if(q < 0.0 && q > -sqrt(DBL_EPSILON)) q = 0.0;
      if(a < 0.0 && a > -sqrt(DBL_EPSILON)) a = 0.0;
      if(q <= 0.0) {
        next[k] = a <= 0.0 ? lptr[k] : 1e7;
      } else if(a <= 0.0) {
        next[k] = 1e-7;
      } else {
        next[k] = lptr[k] * a / q;
      }
      if(!R_FINITE(next[k])) next[k] = 1e7;
      if(next[k] < 1e-7) next[k] = 1e-7;
      if(next[k] > 1e7) next[k] = 1e7;
      double step = fabs(log(next[k]) - log(lptr[k]));
      if(step > change) change = step;
    }
    for(int k = 0; k < m; k++) lptr[k] = next[k];
    iterations++;
    converged = change < LOCAL_REML_TOL;
  }

  for(int j = 0; j < p; j++)
    for(int i = j + 1; i < p; i++)
      Pptr[i + (R_xlen_t) j * p] = Pptr[j + (R_xlen_t) i * p];

  SEXP rval, names;
  PROTECT(rval = allocVector(VECSXP, 8));
  PROTECT(names = allocVector(STRSXP, 8));
  SET_VECTOR_ELT(rval, 0, coefficients);
  SET_VECTOR_ELT(rval, 1, fitted);
  SET_VECTOR_ELT(rval, 2, ScalarReal(edf));
  SET_VECTOR_ELT(rval, 3, lambdas);
  SET_VECTOR_ELT(rval, 4, P);
  SET_VECTOR_ELT(rval, 5, ScalarReal(n - edf));
  SET_VECTOR_ELT(rval, 6, ScalarInteger(iterations));
  SET_VECTOR_ELT(rval, 7, ScalarLogical(converged));
  const char *labels[] = {"coefficients", "fitted.values", "edf", "lambdas", "vcov", "df",
    "reml.iterations", "reml.converged"};
  for(int i = 0; i < 8; i++) SET_STRING_ELT(names, i, mkChar(labels[i]));
  setAttrib(rval, R_NamesSymbol, names);
  UNPROTECT(6);
  return rval;
}
