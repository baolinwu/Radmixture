#include "admix.h"
#include <R_ext/Rdynload.h>

SEXP Radmixture(SEXP Q, SEXP P, SEXP G, SEXP K, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads);
SEXP Qadmixture(SEXP Q, SEXP P, SEXP G, SEXP Kem, SEXP maxit, SEXP rtol, SEXP trace, SEXP nthreads);
SEXP Gsummary(SEXP G);
SEXP Gclustfreq(SEXP G, SEXP cl, SEXP K);
SEXP Gstd(SEXP G, SEXP idx, SEXP mu, SEXP sd);

static const R_CallMethodDef CallEntries[] = {
  {"Radmixture", (DL_FUNC) &Radmixture, 9},
  {"Qadmixture", (DL_FUNC) &Qadmixture, 8},
  {"Gsummary",   (DL_FUNC) &Gsummary, 1},
  {"Gclustfreq", (DL_FUNC) &Gclustfreq, 3},
  {"Gstd",       (DL_FUNC) &Gstd, 4},
  {NULL, NULL, 0}
};

void R_init_Radmixture(DllInfo *dll){
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}
