#include "admix.h"

/*
  .Call entry point for Radmixture().
  The inputs Q, P are copied, so R objects are never modified in place.
  Returns list(Q, P, LLK, nIter+1, nfail = c(Q failures, P failures)).
*/
SEXP Radmixture(SEXP Q, SEXP P, SEXP G, SEXP K, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads){
  int n, m, pK, pKem, itMax, verb, nf[2];
  double eps;
  SEXP Qc, Pc, Gd, LLK, it, fail, ret;

  pK = asInteger(K);  pKem = asInteger(Kem);  itMax = asInteger(maxit);
  eps = asReal(rtol);  verb = asInteger(trace);
  radmix_nthreads = asInteger(nthreads);
  if(radmix_nthreads<1) radmix_nthreads = 1;
  if(!isMatrix(G)) error("G must be a matrix");
  n = nrows(G);  m = ncols(G);

  Gd = PROTECT(coerceVector(G, REALSXP));
  Qc = PROTECT(duplicate(coerceVector(Q, REALSXP)));
  Pc = PROTECT(duplicate(coerceVector(P, REALSXP)));
  if(XLENGTH(Qc)!=(R_xlen_t)pK*n || XLENGTH(Pc)!=(R_xlen_t)pK*m) error("dimensions of starting values do not match G and K");
  LLK = PROTECT(allocVector(REALSXP, itMax+1));
  for(int i=0; i<=itMax; i++) REAL(LLK)[i] = NA_REAL;

  radmixture_qp(REAL(Qc), REAL(Pc), REAL(LLK), &n, &m, REAL(Gd), &pK, &pKem, &itMax, &eps, &verb, nf);

  it = PROTECT(ScalarInteger(itMax));
  fail = PROTECT(allocVector(INTSXP, 2));
  INTEGER(fail)[0] = nf[0];  INTEGER(fail)[1] = nf[1];
  ret = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(ret,0,Qc);
  SET_VECTOR_ELT(ret,1,Pc);
  SET_VECTOR_ELT(ret,2,LLK);
  SET_VECTOR_ELT(ret,3,it);
  SET_VECTOR_ELT(ret,4,fail);
  UNPROTECT(7);
  return ret;
}

/*
  .Call entry point for Qadmixture().
  Q: K x n starting values (copied); P: K x m allele frequencies (read only); G: n x m (read only).
  Returns list(Q, LLK, nIter+1, nfail).
*/
SEXP Qadmixture(SEXP Q, SEXP P, SEXP G, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads){
  int n, m, pK, pKem, itMax, verb, nth, nf=0;
  double eps;
  SEXP Qc, Pd, Gd, LLK, ret;
  if(!isMatrix(G) || !isMatrix(P)) error("G and P must be matrices");
  n = nrows(G);  m = ncols(G);  pK = nrows(P);
  if(ncols(P)!=m) error("ncol(P) must equal ncol(G)");
  pKem = asInteger(Kem);  itMax = asInteger(maxit);  eps = asReal(rtol);
  verb = asInteger(trace);  nth = asInteger(nthreads);
  Gd = PROTECT(coerceVector(G, REALSXP));
  Pd = PROTECT(coerceVector(P, REALSXP));
  Qc = PROTECT(duplicate(coerceVector(Q, REALSXP)));
  if(XLENGTH(Qc)!=(R_xlen_t)pK*n) error("dimension of starting values does not match");
  LLK = PROTECT(allocVector(REALSXP, itMax+1));
  for(int i=0; i<=itMax; i++) REAL(LLK)[i] = NA_REAL;

  Qadmixture_qp(REAL(Qc), REAL(Pd), REAL(LLK), &n, &m, REAL(Gd), &pK, &pKem, &itMax, &eps, &verb, &nth, &nf);

  ret = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(ret, 0, Qc);
  SET_VECTOR_ELT(ret, 1, LLK);
  SET_VECTOR_ELT(ret, 2, ScalarInteger(itMax));
  SET_VECTOR_ELT(ret, 3, ScalarInteger(nf));
  UNPROTECT(5);
  return ret;
}
