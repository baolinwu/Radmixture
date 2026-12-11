#include "admix.h"

/*
  Memory-light helpers for the R code: read the genotype matrix in place (a dense double matrix)
  or decode it one column at a time (a packedG object), skipping missing values (NA/NaN).
*/

/* Gsummary(G): list(range = c(min, max) of observed values, nobs = number of observed values,
                     mean = column means, sd = column standard deviations (divisor = number observed)) */
SEXP Gsummary(SEXP G){
  gsrc g;
  gsrc_from_sexp(G, &g, 1, 0);
  int n = g.n, m = g.m, i, j;
  double gmin = R_PosInf, gmax = R_NegInf, nobs = 0;
  SEXP rng = PROTECT(allocVector(REALSXP, 2));
  SEXP mu = PROTECT(allocVector(REALSXP, m));
  SEXP sd = PROTECT(allocVector(REALSXP, m));
  for(j=0; j<m; j++){
    const double *gj = g_col(&g, j, 0);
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
   individuals with cl outside 1..K are ignored; NaN when a cluster has no observed genotype at a SNP */
SEXP Gclustfreq(SEXP G, SEXP cl, SEXP K){
  gsrc g;
  gsrc_from_sexp(G, &g, 1, 0);
  int n = g.n, m = g.m, k = asInteger(K), i, j, c;
  if(XLENGTH(cl)!=n) error("length of cl must equal the number of individuals");
  int *pc = INTEGER(cl);
  SEXP P = PROTECT(allocMatrix(REALSXP, k, m));
  long double *s = (long double *) R_alloc(k, sizeof(long double));
  int *cnt = (int *) R_alloc(k, sizeof(int));
  for(j=0; j<m; j++){
    const double *gj = g_col(&g, j, 0);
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

/* Gstd(G, idx, mu, sd, rows): length(rows) x length(idx) matrix of standardized genotypes
   (G[rows,j]-mu[j])/sd[j] for the 1-based columns idx, missing genotypes set to 0 (the column mean) */
SEXP Gstd(SEXP G, SEXP idx, SEXP mu, SEXP sd, SEXP rows){
  gsrc g;
  gsrc_from_sexp(G, &g, 1, 0);
  int q = LENGTH(idx), nr = LENGTH(rows), l, k;
  int *pj = INTEGER(idx), *pr = INTEGER(rows);
  double *pm = REAL(mu), *ps = REAL(sd);
  SEXP X = PROTECT(allocMatrix(REALSXP, nr, q));
  double *x = REAL(X);
  for(k=0; k<nr; k++) if(pr[k]<1 || pr[k]>g.n) error("row index out of range");
  for(l=0; l<q; l++){
    int j = pj[l]-1;
    if(j<0 || j>=g.m) error("column index out of range");
    const double *gj = g_col(&g, j, 0);
    double *xl = x + (size_t)nr*l, a = pm[j], b = ps[j];
    for(k=0; k<nr; k++){
      double v = gj[pr[k]-1];
      xl[k] = ISNAN(v) ? 0 : (v-a)/b;
    }
  }
  UNPROTECT(1);
  return X;
}

/* cv_block_dev(G, rows, cols, Q, P): binomial deviance of the held-out block G[rows, cols] predicted
   by theta = Q %*% P, where Q is length(rows) x K and P is K x length(cols); missing genotypes are
   skipped. Returns c(deviance, number of observed genotypes, sum of squared errors of 2*theta). */
SEXP cv_block_dev(SEXP G, SEXP rows, SEXP cols, SEXP Q, SEXP P){
  gsrc g;
  gsrc_from_sexp(G, &g, 1, 0);
  int nr = LENGTH(rows), nc = LENGTH(cols), K = ncols(Q);
  int *pr = INTEGER(rows), *pc = INTEGER(cols);
  if(nrows(Q)!=nr || nrows(P)!=K || ncols(P)!=nc) error("dimensions of Q and P do not match the block");
  double *q = REAL(Q), *p = REAL(P);
  for(int k=0; k<nr; k++) if(pr[k]<1 || pr[k]>g.n) error("row index out of range");
  long double dev = 0, sse = 0, nobs = 0;
  for(int l=0; l<nc; l++){
    int j = pc[l]-1;
    if(j<0 || j>=g.m) error("column index out of range");
    const double *gj = g_col(&g, j, 0), *pl = p + (size_t)K*l;
    for(int k=0; k<nr; k++){
      double x = gj[pr[k]-1];
      if(ISNAN(x)) continue;
      double th = 0;
      for(int a=0; a<K; a++) th += q[k + (size_t)nr*a]*pl[a];
      th = fmin(fmax(th, 1e-10), 1-1e-10);
      double d = 0;
      if(x>0) d += x*log(x/(2*th));
      if(x<2) d += (2-x)*log((2-x)/(2-2*th));
      dev += 2*d;  sse += (x-2*th)*(x-2*th);  nobs += 1;
    }
  }
  SEXP out = PROTECT(allocVector(REALSXP, 3));
  REAL(out)[0] = (double)dev;  REAL(out)[1] = (double)nobs;  REAL(out)[2] = (double)sse;
  UNPROTECT(1);
  return out;
}

/* ---------------- entry-wise cross-validation ----------------
   Each genotype (i, j) is assigned to fold cv_fold(i, j) in 1..nfold by a hash of its position and a
   seed, so no fold labels need to be stored. The hash is the splitmix64 mixing function (Steele, Lea and
   Flood, 2014, Fast splittable pseudorandom number generators, OOPSLA); the seed is drawn in R with
   sample.int(), so set.seed() makes the folds reproducible. */
static inline int cv_fold(int i, int j, uint64_t seed, int nfold){
  uint64_t z = seed ^ (((uint64_t)(uint32_t)j << 32) | (uint32_t)i);
  z += 0x9E3779B97F4A7C15ULL;                       /* splitmix64 */
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  z ^= z >> 31;
  return (int)(z % (uint64_t)nfold) + 1;
}

static uint64_t seed_from(SEXP S){ return (uint64_t)(uint32_t)asInteger(S) * 0x9E3779B97F4A7C15ULL; }

/* copy of a dense matrix with the genotypes of fold 'fold' set to NA */
SEXP cv_mask_dense(SEXP G, SEXP NFOLD, SEXP FOLD, SEXP SEED){
  if(!isReal(G) || !isMatrix(G)) error("G must be a double matrix");
  int n = nrows(G), m = ncols(G), nf = asInteger(NFOLD), f = asInteger(FOLD);
  uint64_t seed = seed_from(SEED);
  SEXP out = PROTECT(allocMatrix(REALSXP, n, m));
  double *g = REAL(G), *o = REAL(out);
  for(int j=0; j<m; j++){
    size_t off = (size_t)n*j;
    for(int i=0; i<n; i++) o[off+i] = (cv_fold(i, j, seed, nf)==f) ? NA_REAL : g[off+i];
  }
  UNPROTECT(1);
  return out;
}

/* copy of one SNP-major chunk (SNPs j0..j0+cnt-1, 1-based j0) with the genotypes of fold 'fold' coded missing */
SEXP cv_mask_chunk(SEXP RAWC, SEXP BITS, SEXP N, SEXP J0, SEXP CNT, SEXP NFOLD, SEXP FOLD, SEXP SEED){
  int bits = asInteger(BITS), n = asInteger(N), j0 = asInteger(J0)-1, cnt = asInteger(CNT);
  int nf = asInteger(NFOLD), f = asInteger(FOLD);
  uint64_t seed = seed_from(SEED);
  size_t nbs = bits==2 ? ((size_t)n+3)/4 : (size_t)n;
  if(TYPEOF(RAWC)!=RAWSXP || (size_t)XLENGTH(RAWC)!=nbs*(size_t)cnt) error("invalid chunk");
  SEXP out = PROTECT(duplicate(RAWC));
  unsigned char *o = RAW(out);
  for(int l=0; l<cnt; l++){
    unsigned char *ol = o + nbs*(size_t)l;
    for(int i=0; i<n; i++){
      if(cv_fold(i, j0+l, seed, nf)!=f) continue;
      if(bits==2) ol[i/4] = (unsigned char)((ol[i/4] & ~(3 << (2*(i%4)))) | (1 << (2*(i%4))));
      else ol[i] = 255;
    }
  }
  UNPROTECT(1);
  return out;
}

/* copy of one SNP-major chunk with the genotypes of the rows flagged in ROWS (logical, length n) coded missing,
   in the columns of the chunk flagged in COLS (logical, length cnt) */
SEXP cv_mask_rect(SEXP RAWC, SEXP BITS, SEXP N, SEXP ROWS, SEXP COLS){
  int bits = asInteger(BITS), n = asInteger(N), cnt = length(COLS);
  size_t nbs = bits==2 ? ((size_t)n+3)/4 : (size_t)n;
  if(TYPEOF(RAWC)!=RAWSXP || (size_t)XLENGTH(RAWC)!=nbs*(size_t)cnt) error("invalid chunk");
  if(!isLogical(ROWS) || length(ROWS)!=n || !isLogical(COLS)) error("invalid row or column flags");
  const int *r = LOGICAL(ROWS), *c = LOGICAL(COLS);
  SEXP out = PROTECT(duplicate(RAWC));
  unsigned char *o = RAW(out);
  for(int l=0; l<cnt; l++){
    if(c[l]!=1) continue;
    unsigned char *ol = o + nbs*(size_t)l;
    for(int i=0; i<n; i++){
      if(r[i]!=1) continue;
      if(bits==2) ol[i/4] = (unsigned char)((ol[i/4] & ~(3 << (2*(i%4)))) | (1 << (2*(i%4))));
      else ol[i] = 255;
    }
  }
  UNPROTECT(1);
  return out;
}

/* deviance of the genotypes of fold 'fold' predicted by theta = Q %*% P (Q: n x K, P: K x m);
   returns c(deviance, number of observed genotypes, sum of squared errors of 2*theta) */
SEXP cv_entry_dev(SEXP G, SEXP Q, SEXP P, SEXP NFOLD, SEXP FOLD, SEXP SEED){
  gsrc g;
  gsrc_from_sexp(G, &g, 1, 0);
  int K = ncols(Q), nf = asInteger(NFOLD), f = asInteger(FOLD);
  if(nrows(Q)!=g.n || nrows(P)!=K || ncols(P)!=g.m) error("dimensions of Q and P do not match G");
  uint64_t seed = seed_from(SEED);
  double *q = REAL(Q), *p = REAL(P);
  long double dev = 0, sse = 0, nobs = 0;
  for(int j=0; j<g.m; j++){
    const double *gj = g_col(&g, j, 0), *pj = p + (size_t)K*j;
    for(int i=0; i<g.n; i++){
      double x = gj[i];
      if(ISNAN(x) || cv_fold(i, j, seed, nf)!=f) continue;
      double th = 0;
      for(int a=0; a<K; a++) th += q[i + (size_t)g.n*a]*pj[a];
      th = fmin(fmax(th, 1e-10), 1-1e-10);
      double d = 0;
      if(x>0) d += x*log(x/(2*th));
      if(x<2) d += (2-x)*log((2-x)/(2-2*th));
      dev += 2*d;  sse += (x-2*th)*(x-2*th);  nobs += 1;
    }
  }
  SEXP out = PROTECT(allocVector(REALSXP, 3));
  REAL(out)[0] = (double)dev;  REAL(out)[1] = (double)nobs;  REAL(out)[2] = (double)sse;
  UNPROTECT(1);
  return out;
}
