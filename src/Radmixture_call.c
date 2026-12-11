#include "admix.h"

/*
  .Call entry points. G is either a dense n x m double matrix or a 'packedG' object.
  The starting values are copied, so R objects are never modified in place.
*/

/* Radmixture(): returns list(Q, P, LLK, nIter+1, nfail = c(Q failures, P failures)) */
SEXP Radmixture(SEXP Q, SEXP P, SEXP G, SEXP K, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads){
  int pK = asInteger(K), pKem = asInteger(Kem), itMax = asInteger(maxit), verb = asInteger(trace), nf[2];
  double eps = asReal(rtol);
  radmix_nthreads = asInteger(nthreads);
  if(radmix_nthreads<1) radmix_nthreads = 1;
  gsrc g;
  gsrc_from_sexp(G, &g, radmix_nthreads, 1);

  SEXP Qc = PROTECT(duplicate(coerceVector(Q, REALSXP)));
  SEXP Pc = PROTECT(duplicate(coerceVector(P, REALSXP)));
  if(XLENGTH(Qc)!=(R_xlen_t)pK*g.n || XLENGTH(Pc)!=(R_xlen_t)pK*g.m) error("dimensions of starting values do not match G and K");
  SEXP LLK = PROTECT(allocVector(REALSXP, itMax+1));
  for(int i=0; i<=itMax; i++) REAL(LLK)[i] = NA_REAL;

  radmixture_qp(REAL(Qc), REAL(Pc), REAL(LLK), &g, &pK, &pKem, &itMax, &eps, &verb, nf);

  SEXP fail = PROTECT(allocVector(INTSXP, 2));
  INTEGER(fail)[0] = nf[0];  INTEGER(fail)[1] = nf[1];
  SEXP ret = PROTECT(allocVector(VECSXP, 5));
  SET_VECTOR_ELT(ret,0,Qc);
  SET_VECTOR_ELT(ret,1,Pc);
  SET_VECTOR_ELT(ret,2,LLK);
  SET_VECTOR_ELT(ret,3,ScalarInteger(itMax));
  SET_VECTOR_ELT(ret,4,fail);
  UNPROTECT(5);
  return ret;
}

/* Qadmixture(): Q is K x n (starting values), P is K x m (fixed). Returns list(Q, LLK, nIter+1, nfail) */
SEXP Qadmixture(SEXP Q, SEXP P, SEXP G, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads){
  int pKem = asInteger(Kem), itMax = asInteger(maxit), verb = asInteger(trace), nf = 0;
  double eps = asReal(rtol);
  if(!isMatrix(P)) error("P must be a matrix");
  int pK = nrows(P);
  radmix_nthreads = asInteger(nthreads);
  if(radmix_nthreads<1) radmix_nthreads = 1;
  gsrc g;
  gsrc_from_sexp(G, &g, radmix_nthreads, 1);
  if(ncols(P)!=g.m) error("ncol(P) must equal the number of SNPs");

  SEXP Pd = PROTECT(coerceVector(P, REALSXP));
  SEXP Qc = PROTECT(duplicate(coerceVector(Q, REALSXP)));
  if(XLENGTH(Qc)!=(R_xlen_t)pK*g.n) error("dimension of starting values does not match");
  SEXP LLK = PROTECT(allocVector(REALSXP, itMax+1));
  for(int i=0; i<=itMax; i++) REAL(LLK)[i] = NA_REAL;

  Qadmixture_qp(REAL(Qc), REAL(Pd), REAL(LLK), &g, &pK, &pKem, &itMax, &eps, &verb, &nf);

  SEXP ret = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(ret, 0, Qc);
  SET_VECTOR_ELT(ret, 1, LLK);
  SET_VECTOR_ELT(ret, 2, ScalarInteger(itMax));
  SET_VECTOR_ELT(ret, 3, ScalarInteger(nf));
  UNPROTECT(4);
  return ret;
}
