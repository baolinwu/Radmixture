#include "admix.h"
#include <R_ext/Rdynload.h>

SEXP Radmixture(SEXP Q, SEXP P, SEXP G, SEXP K, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads);
SEXP Qadmixture(SEXP Q, SEXP P, SEXP G, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads);
SEXP Gsummary(SEXP G);
SEXP Gclustfreq(SEXP G, SEXP cl, SEXP K);
SEXP Gstd(SEXP G, SEXP idx, SEXP mu, SEXP sd, SEXP rows);
SEXP pack_cols(SEXP G, SEXP BITS, SEXP J0, SEXP CNT);
SEXP make_ind_block(SEXP obj, SEXP I0, SEXP CNT);
SEXP unpack_packed(SEXP obj);
SEXP subset_codes(SEXP obj, SEXP rows, SEXP cols);
SEXP cv_block_dev(SEXP G, SEXP rows, SEXP cols, SEXP Q, SEXP P);
SEXP cv_mask_dense(SEXP G, SEXP NFOLD, SEXP FOLD, SEXP SEED);
SEXP cv_mask_chunk(SEXP RAWC, SEXP BITS, SEXP N, SEXP J0, SEXP CNT, SEXP NFOLD, SEXP FOLD, SEXP SEED);
SEXP cv_entry_dev(SEXP G, SEXP Q, SEXP P, SEXP NFOLD, SEXP FOLD, SEXP SEED);
SEXP cv_mask_rect(SEXP RAWC, SEXP BITS, SEXP N, SEXP ROWS, SEXP COLS);

static const R_CallMethodDef CallEntries[] = {
  {"Radmixture",     (DL_FUNC) &Radmixture, 9},
  {"Qadmixture",     (DL_FUNC) &Qadmixture, 8},
  {"Gsummary",       (DL_FUNC) &Gsummary, 1},
  {"Gclustfreq",     (DL_FUNC) &Gclustfreq, 3},
  {"Gstd",           (DL_FUNC) &Gstd, 5},
  {"pack_cols",      (DL_FUNC) &pack_cols, 4},
  {"make_ind_block", (DL_FUNC) &make_ind_block, 3},
  {"unpack_packed",  (DL_FUNC) &unpack_packed, 1},
  {"subset_codes",   (DL_FUNC) &subset_codes, 3},
  {"cv_block_dev",   (DL_FUNC) &cv_block_dev, 5},
  {"cv_mask_dense",  (DL_FUNC) &cv_mask_dense, 4},
  {"cv_mask_chunk",  (DL_FUNC) &cv_mask_chunk, 8},
  {"cv_entry_dev",   (DL_FUNC) &cv_entry_dev, 6},
  {"cv_mask_rect",   (DL_FUNC) &cv_mask_rect, 5},
  {NULL, NULL, 0}
};

void R_init_Radmixture(DllInfo *dll){
  init_lut();
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
