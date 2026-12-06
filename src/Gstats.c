#include "admix.h"

/*
  Memory-light helpers for the R code: read the genotype matrix in place
  (no copies), skipping missing values (NA/NaN).
*/

/* Gsummary(G): list(range = c(min, max) of observed values, nobs = number of observed values,
                     mean = column means, sd = column standard deviations (divisor = number observed)) */
SEXP Gsummary(SEXP G){
  if(!isReal(G) || !isMatrix(G)) error("G must be a double matrix");
  int n = nrows(G), m = ncols(G), i, j;
  double *g = REAL(G), gmin = R_PosInf, gmax = R_NegInf, nobs = 0;
  SEXP rng = PROTECT(allocVector(REALSXP, 2));
  SEXP mu = PROTECT(allocVector(REALSXP, m));
  SEXP sd = PROTECT(allocVector(REALSXP, m));
  for(j=0; j<m; j++){
    double *gj = g + (size_t)n*j;
    long double s = 0, s2 = 0; int c = 0;
    for(i=0; i<n; i++){
      double x = gj[i];
      if(ISNAN(x)) continue;
      s += x; s2 += x*x; c++;
      if(x<gmin) gmin = x;
      if(x>gmax) gmax = x;
    }
    nobs += c;
    if(c>0){
      double a = (double)(s/c), b = (double)(s2/c);
      REAL(mu)[j] = a;
      REAL(sd)[j] = sqrt(fmax(b - a*a, 0));
    } else {
      REAL(mu)[j] = NA_REAL; REAL(sd)[j] = NA_REAL;
    }
  }
  REAL(rng)[0] = gmin; REAL(rng)[1] = gmax;
  SEXP ret = PROTECT(allocVector(VECSXP, 4));
  SET_VECTOR_ELT(ret, 0, rng);
  SET_VECTOR_ELT(ret, 1, ScalarReal(nobs));
  SET_VECTOR_ELT(ret, 2, mu);
  SET_VECTOR_ELT(ret, 3, sd);
  SEXP nms = PROTECT(allocVector(STRSXP, 4));
  SET_STRING_ELT(nms, 0, mkChar("range")); SET_STRING_ELT(nms, 1, mkChar("nobs"));
  SET_STRING_ELT(nms, 2, mkChar("mean"));  SET_STRING_ELT(nms, 3, mkChar("sd"));
  setAttrib(ret, R_NamesSymbol, nms);
  UNPROTECT(5);
  return ret;
}

/* Gclustfreq(G, cl, K): K x m matrix of allele frequencies (column means / 2) within clusters cl (1..K);
   NaN when a cluster has no observed genotype at a SNP */
SEXP Gclustfreq(SEXP G, SEXP cl, SEXP K){
  if(!isReal(G) || !isMatrix(G)) error("G must be a double matrix");
  int n = nrows(G), m = ncols(G), k = asInteger(K), i, j, c;
  if(XLENGTH(cl)!=n) error("length of cl must equal nrow(G)");
  int *pc = INTEGER(cl);
  double *g = REAL(G);
  SEXP P = PROTECT(allocMatrix(REALSXP, k, m));
  long double *s = (long double *) R_alloc(k, sizeof(long double));
  int *cnt = (int *) R_alloc(k, sizeof(int));
  for(j=0; j<m; j++){
    double *gj = g + (size_t)n*j;
    for(c=0; c<k; c++){ s[c] = 0; cnt[c] = 0; }
    for(i=0; i<n; i++){
      double x = gj[i];
      c = pc[i]-1;
      if(ISNAN(x) || c<0 || c>=k) continue;
      s[c] += x; cnt[c]++;
    }
    for(c=0; c<k; c++){
      REAL(P)[(size_t)k*j+c] = cnt[c]>0 ? (double)(s[c]/cnt[c])/2 : R_NaN;
    }
  }
  UNPROTECT(1);
  return P;
}

/* Gstd(G, idx, mu, sd): n x length(idx) matrix of standardized genotypes (G[,j]-mu[j])/sd[j] for the
   1-based columns idx, with missing genotypes set to 0 (the column mean); one allocation, no copy of G */
SEXP Gstd(SEXP G, SEXP idx, SEXP mu, SEXP sd){
  if(!isReal(G) || !isMatrix(G)) error("G must be a double matrix");
  int n = nrows(G), m = ncols(G), q = LENGTH(idx), i, l;
  int *pj = INTEGER(idx);
  double *g = REAL(G), *pm = REAL(mu), *ps = REAL(sd);
  SEXP X = PROTECT(allocMatrix(REALSXP, n, q));
  double *x = REAL(X);
  for(l=0; l<q; l++){
    int j = pj[l]-1;
    if(j<0 || j>=m) error("column index out of range");
    double *gj = g + (size_t)n*j, *xl = x + (size_t)n*l, a = pm[j], b = ps[j];
    for(i=0; i<n; i++){
      double v = gj[i];
      xl[i] = ISNAN(v) ? 0 : (v-a)/b;
    }
  }
  UNPROTECT(1);
  return X;
}
