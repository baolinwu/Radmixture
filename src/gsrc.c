#include "admix.h"

/* ---------------- packed genotype coding ----------------
   2-bit (hard calls, PLINK .bed coding), genotype k of a block in bits 2k, 2k+1 of byte k/4:
     00 -> 0 copies of A2, 01 -> missing, 10 -> 1, 11 -> 2
   1-byte (dosages): code = round(127 * dosage) in 0..254 (0, 1, 2 exact), 255 = missing */

static double LUT2[256][4];
static double LUT8[256];

void init_lut(void){
  double val[4] = {0.0, NA_REAL, 1.0, 2.0};
  for(int b=0; b<256; b++){
    for(int k=0; k<4; k++) LUT2[b][k] = val[(b >> (2*k)) & 3];
    LUT8[b] = (b==255) ? NA_REAL : b/127.0;
  }
}

static void decode2(const unsigned char *b, int len, double *out){
  int q, nfull = len/4, r = len%4;
  for(q=0; q<nfull; q++) memcpy(out+4*(size_t)q, LUT2[b[q]], 4*sizeof(double));
  for(int k=0; k<r; k++) out[4*(size_t)nfull+k] = LUT2[b[nfull]][k];
}

static void decode8(const unsigned char *b, int len, double *out){
  for(int k=0; k<len; k++) out[k] = LUT8[b[k]];
}

static inline void decode(int bits, const unsigned char *b, int len, double *out){
  if(bits==2) decode2(b, len, out); else decode8(b, len, out);
}

int tid(void){
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

/* column j (genotypes of SNP j for all n individuals) */
const double *g_col(const gsrc *g, int j, int t){
  if(!g->bits) return g->G + (size_t)g->n*j;
  double *buf = g->bufn + (size_t)g->n*t;
  decode(g->bits, g_snp_bytes(g, j), g->n, buf);
  return buf;
}

/* row i (genotypes of individual i at all m SNPs) */
const double *g_row(const gsrc *g, int i, int t){
  if(!g->bits) return g->Gt + (size_t)g->m*i;
  double *buf = g->bufm + (size_t)g->m*t;
  decode(g->bits, g->indc[i / g->ipc] + g->nbi*(size_t)(i % g->ipc), g->m, buf);
  return buf;
}

static SEXP list_elt(SEXP list, const char *name){
  SEXP nms = getAttrib(list, R_NamesSymbol);
  if(isNull(nms)) return R_NilValue;
  for(R_xlen_t k=0; k<XLENGTH(list); k++)
    if(strcmp(CHAR(STRING_ELT(nms, k)), name)==0) return VECTOR_ELT(list, k);
  return R_NilValue;
}

/* set up a genotype source from an R object: a double matrix, or a 'packedG' list with elements
   bits, n, m, snp (list of SNP-major chunks), snp.count (SNPs per chunk), ind (list of
   individual-major chunks) and ipc (individuals per ind chunk) */
void gsrc_from_sexp(SEXP G, gsrc *g, int nthreads, int need_rows){
  if(nthreads<1) nthreads = 1;
  memset(g, 0, sizeof(gsrc));
  if(isReal(G) && isMatrix(G)){
    g->bits = 0;  g->n = nrows(G);  g->m = ncols(G);  g->G = REAL(G);
    g->Gt = need_rows ? transpose_G(g->G, g->n, g->m) : NULL;
    return;
  }
  if(TYPEOF(G)!=VECSXP) error("genotypes must be a double matrix or a 'packedG' object");
  g->bits = asInteger(list_elt(G, "bits"));
  g->n = asInteger(list_elt(G, "n"));  g->m = asInteger(list_elt(G, "m"));
  if(g->bits!=2 && g->bits!=8) error("invalid 'packedG' object (bits)");
  if(g->n==NA_INTEGER || g->m==NA_INTEGER || g->n<1 || g->m<1) error("invalid 'packedG' object (dimensions)");
  g->nbs = g->bits==2 ? ((size_t)g->n + 3)/4 : (size_t)g->n;
  g->nbi = g->bits==2 ? ((size_t)g->m + 3)/4 : (size_t)g->m;

  /* SNP-major chunks, each holding cnt[c] whole SNPs */
  SEXP snp = list_elt(G, "snp"), cntv = list_elt(G, "snp.count");
  if(TYPEOF(snp)!=VECSXP || TYPEOF(cntv)!=INTSXP || LENGTH(cntv)!=LENGTH(snp)) error("invalid 'packedG' object (snp chunks)");
  int nsc = LENGTH(snp), *cnt = INTEGER(cntv);
  g->snpc = (const unsigned char **) R_alloc(nsc>0 ? nsc : 1, sizeof(unsigned char *));
  g->jchunk = (int *) R_alloc(g->m, sizeof(int));
  g->joff = (int *) R_alloc(g->m, sizeof(int));
  int j = 0;
  for(int c=0; c<nsc; c++){
    SEXP ch = VECTOR_ELT(snp, c);
    if(TYPEOF(ch)!=RAWSXP || cnt[c]<1 || (size_t)XLENGTH(ch) != g->nbs*(size_t)cnt[c] || j + cnt[c] > g->m)
      error("invalid 'packedG' object (SNP chunk %d)", c+1);
    g->snpc[c] = RAW(ch);
    for(int l=0; l<cnt[c]; l++, j++){ g->jchunk[j] = c; g->joff[j] = l; }
  }
  if(j != g->m) error("invalid 'packedG' object (SNP chunks hold %d SNPs, expected %d)", j, g->m);
  g->bufn = (double *) R_alloc((size_t)nthreads*g->n, sizeof(double));

  /* individual-major chunks of ipc individuals (the last may hold fewer) */
  if(need_rows){
    SEXP ind = list_elt(G, "ind");
    g->ipc = asInteger(list_elt(G, "ipc"));
    if(TYPEOF(ind)!=VECSXP || g->ipc<1) error("invalid 'packedG' object (individual chunks)");
    g->nic = LENGTH(ind);
    if(g->nic != (g->n + g->ipc - 1)/g->ipc) error("invalid 'packedG' object (number of individual chunks)");
    g->indc = (const unsigned char **) R_alloc(g->nic, sizeof(unsigned char *));
    for(int c=0; c<g->nic; c++){
      SEXP ch = VECTOR_ELT(ind, c);
      int ci = (c < g->nic-1) ? g->ipc : g->n - g->ipc*(g->nic-1);
      if(TYPEOF(ch)!=RAWSXP || (size_t)XLENGTH(ch) != g->nbi*(size_t)ci) error("invalid 'packedG' object (individual chunk %d)", c+1);
      g->indc[c] = RAW(ch);
    }
    g->bufm = (double *) R_alloc((size_t)nthreads*g->m, sizeof(double));
  }
}

/* ---------------- .Call helpers for the R functions ---------------- */

/* pack columns j0..j0+cnt-1 (1-based j0) of a dense n x m double matrix into one SNP-major chunk,
   as 2-bit hard calls (values 0, 1, 2, NA) or 1-byte dosages (values in [0, 2], NA) */
SEXP pack_cols(SEXP G, SEXP BITS, SEXP J0, SEXP CNT){
  if(!isReal(G) || !isMatrix(G)) error("G must be a double matrix");
  int n = nrows(G), m = ncols(G), bits = asInteger(BITS), j0 = asInteger(J0)-1, cnt = asInteger(CNT);
  if(bits!=2 && bits!=8) error("bits must be 2 or 8");
  if(j0<0 || cnt<1 || j0+cnt>m) error("column range out of bounds");
  size_t nbs = bits==2 ? ((size_t)n+3)/4 : (size_t)n;
  SEXP out = PROTECT(allocVector(RAWSXP, nbs*cnt));
  unsigned char *o = RAW(out);
  memset(o, 0, nbs*cnt);
  for(int l=0; l<cnt; l++){
    int j = j0 + l;
    const double *gj = REAL(G) + (size_t)n*j;
    unsigned char *ol = o + nbs*l;
    for(int i=0; i<n; i++){
      double v = gj[i];
      if(bits==2){
        int code;
        if(ISNAN(v)) code = 1;
        else if(v==0) code = 0;
        else if(v==1) code = 2;
        else if(v==2) code = 3;
        else error("G[%d,%d] = %g is not 0, 1, 2 or NA; use pack_dosages() for imputed dosages", i+1, j+1, v);
        ol[i/4] |= (unsigned char)(code << (2*(i%4)));
      } else {
        if(ISNAN(v)) { ol[i] = 255; continue; }
        if(v < -1e-8 || v > 2+1e-8) error("dosage G[%d,%d] = %g is outside [0, 2]", i+1, j+1, v);
        long c = lround(v*127.0);
        if(c<0) c = 0;
        if(c>254) c = 254;
        ol[i] = (unsigned char) c;
      }
    }
  }
  UNPROTECT(1);
  return out;
}

/* individual-major codes for individuals i0..i0+cnt-1 (1-based i0), built from the SNP-major chunks */
SEXP make_ind_block(SEXP obj, SEXP I0, SEXP CNT){
  gsrc g;
  gsrc_from_sexp(obj, &g, 1, 0);
  int i0 = asInteger(I0)-1, cnt = asInteger(CNT);
  if(i0<0 || cnt<1 || i0+cnt>g.n) error("row range out of bounds");
  SEXP out = PROTECT(allocVector(RAWSXP, g.nbi*cnt));
  unsigned char *o = RAW(out);
  memset(o, 0, g.nbi*cnt);
  if(g.bits==2){
    for(int j0=0; j0<g.m; j0+=4){          /* 4 SNPs fill one output byte per individual */
      int jn = (g.m-j0<4) ? g.m-j0 : 4;
      const unsigned char *col[4];
      for(int r=0; r<jn; r++) col[r] = g_snp_bytes(&g, j0+r);
      for(int k=0; k<cnt; k++){
        int i = i0 + k;
        unsigned char byte = 0;
        for(int r=0; r<jn; r++) byte |= (unsigned char)(((col[r][i/4] >> (2*(i%4))) & 3) << (2*r));
        o[g.nbi*(size_t)k + j0/4] = byte;
      }
    }
  } else {
    const unsigned char *col[64];          /* blocks of 64 SNPs for cache efficiency */
    for(int j0=0; j0<g.m; j0+=64){
      int jn = (g.m-j0<64) ? g.m-j0 : 64;
      for(int r=0; r<jn; r++) col[r] = g_snp_bytes(&g, j0+r);
      for(int k=0; k<cnt; k++){
        unsigned char *ok = o + g.nbi*(size_t)k + j0;
        int i = i0 + k;
        for(int r=0; r<jn; r++) ok[r] = col[r][i];
      }
    }
  }
  UNPROTECT(1);
  return out;
}

/* decode a packedG object into a dense n x m double matrix */
SEXP unpack_packed(SEXP obj){
  gsrc g;
  gsrc_from_sexp(obj, &g, 1, 0);
  SEXP out = PROTECT(allocMatrix(REALSXP, g.n, g.m));
  for(int j=0; j<g.m; j++) memcpy(REAL(out) + (size_t)g.n*j, g_col(&g, j, 0), g.n*sizeof(double));
  UNPROTECT(1);
  return out;
}

/* one SNP-major chunk holding the 1-based 'rows' at the 1-based SNPs 'cols' of a packedG object */
SEXP subset_codes(SEXP obj, SEXP rows, SEXP cols){
  gsrc g;
  gsrc_from_sexp(obj, &g, 1, 0);
  int nr = LENGTH(rows), nc = LENGTH(cols);
  int *pr = INTEGER(rows), *pc = INTEGER(cols);
  size_t nbo = g.bits==2 ? ((size_t)nr+3)/4 : (size_t)nr;
  for(int k=0; k<nr; k++) if(pr[k]<1 || pr[k]>g.n) error("row index out of range");
  for(int l=0; l<nc; l++) if(pc[l]<1 || pc[l]>g.m) error("column index out of range");
  SEXP out = PROTECT(allocVector(RAWSXP, nbo*nc));
  unsigned char *o = RAW(out);
  memset(o, 0, nbo*nc);
  for(int l=0; l<nc; l++){
    unsigned char *ol = o + nbo*l;
    const unsigned char *b = g_snp_bytes(&g, pc[l]-1);
    if(g.bits==2){
      for(int k=0; k<nr; k++){
        int i = pr[k]-1;
        ol[k/4] |= (unsigned char)(((b[i/4] >> (2*(i%4))) & 3) << (2*(k%4)));
      }
    } else {
      for(int k=0; k<nr; k++) ol[k] = b[pr[k]-1];
    }
  }
  UNPROTECT(1);
  return out;
}
