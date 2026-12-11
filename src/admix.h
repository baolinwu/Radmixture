#ifndef RADMIX_H
#define RADMIX_H

#define USE_FC_LEN_T
#include <R.h>
#include <Rinternals.h>
#include <R_ext/RS.h>
#include <string.h>
#include <math.h>
#include <Rmath.h>
#include <stdlib.h>
#include <stdio.h>
#include <stdint.h>
#include <limits.h>
#ifdef _OPENMP
extern int omp_get_thread_num(void);
#endif

/* number of OpenMP threads used by the parallel loops (set by the entry points) */
extern int radmix_nthreads;
int tid(void);

/* a genotype/dosage is treated as missing (and skipped) unless g >= 0; NA/NaN fail this test */
#define GMISS(g) (!((g) >= 0))

/*
  Genotype source, in one of three storage modes:
  - dense:  an n x m double matrix, with a transposed copy for row access;
  - 2-bit:  hard calls in PLINK .bed coding (00 -> 0, 01 -> missing, 10 -> 1, 11 -> 2 copies of A2);
  - 1-byte: dosages, code = round(127 * dosage) in 0..254, 255 = missing (0, 1, 2 are exact).
  Packed genotypes are stored SNP-major (snp chunks, each holding whole SNPs, of variable size)
  and individual-major (ind chunks of ipc individuals each). Columns/rows are decoded on the fly
  into per-thread buffers, so the model computations are the same in every mode.
*/
typedef struct {
  int n, m, bits;                        /* bits = 0 (dense), 2 or 8 */
  double *G, *Gt;                        /* dense mode */
  const unsigned char **snpc, **indc;    /* packed modes: chunk pointers */
  int *jchunk, *joff;                    /* chunk and position within it of each SNP */
  int nic, ipc;                          /* individual-major chunks: number, individuals per chunk */
  size_t nbs, nbi;                       /* bytes per SNP column / per individual row */
  double *bufn, *bufm;                   /* per-thread decode buffers (nthreads*n, nthreads*m) */
} gsrc;

void init_lut(void);
void gsrc_from_sexp(SEXP G, gsrc *g, int nthreads, int need_rows);
const double *g_col(const gsrc *g, int j, int t);
const double *g_row(const gsrc *g, int i, int t);
/* bytes of SNP j (packed modes) */
static inline const unsigned char *g_snp_bytes(const gsrc *g, int j){
  return g->snpc[g->jchunk[j]] + g->nbs*(size_t)g->joff[j];
}

/* marginal log likelihood */
double Lbinom(double p, double g);
double Pllk(double *P_j, double *Q_ki, const double *G_j, int *N, int *K);
double LogLikelihood(double *P_kj, double *Q_ki, const gsrc *g, int *K);
int Lsolve(double *V, double *Q, int K, int *ipiv);

/* EM updates. Qem uses the genotypes of one individual stored contiguously (length M). */
void Qem(double *Q_i, double *P_kj, const double *g_i, int *K, int *M, int itMax, double *qi);
void Pem(double *P_j, double *Q_ki, const double *G_j, int *N, int *K, int itMax, double *pks);

void F77_NAME(qpgen2)
  (double *dmat, double *dvec, int *fddmat, int *n,
   double *sol, double *lagr, double *crval,
   double *amat, double *bvec, int *fdamat, int *q,
   int *meq, int *iact, int *nact, int *iter,
   double *work, int *ierr);

/* quasi-Newton acceleration */
int Pa_qn(double *P1, double *P2, double *P3, double *P4, double *P5, double *Pa,
	   int *K, int *N, int *M);
int Qa_qn(double *Q1, double *Q2, double *Q3, double *Q4, double *Q5, double *Qa,
	   int *K, int *N, int *M, double *Q6);
int QP_qn(double *Q1, double *Q2, double *Q3, double *Q4, double *Q5,
	   double *P1, double *P2, double *P3, double *P4, double *P5,
	   double *Qa, double *Pa,  int *K, int *N, int *M, double *Q6);

/* per-thread workspace for the K-dimensional quadratic programs and EM steps */
typedef struct {
  double *sol, *Dm, *A, *b, *d1, *work, *tmp, *pks;
  int *ivec;
} qp_ws;
void qp_ws_alloc(qp_ws *w, int K);

/* quadratic programming; return the solver error code (0 = success, update applied) */
void proj_q(double *Q, double *Qa, int *K);
int Q_qp(const double *g_i, double *Q_i, double *P, int *m, int *K, qp_ws *w);
int P_qp(const double *G_j, double *Q, double *P_j, int *n, int *K, qp_ws *w);

/* sweeps over individuals (Q) and SNPs (P); the *_qp sweeps return the number of QP failures */
void sweep_Q_em(double *Q_ki, double *P_kj, const gsrc *g, int *K, int Kem, qp_ws *ws);
void sweep_P_em(double *Q_ki, double *P_kj, const gsrc *g, int *K, int Kem, qp_ws *ws);
int sweep_Q_qp(double *Q_ki, double *P_kj, const gsrc *g, int *K, int Kem, qp_ws *ws);
int sweep_P_qp(double *Q_ki, double *P_kj, const gsrc *g, int *K, int Kem, qp_ws *ws);
qp_ws *alloc_all_ws(int K);

void radmixture_qp(double *Q_ki, double *P_kj, double *LLK, const gsrc *g, int *K, int *Kem,
		   int *itMax, double *eps, int *verb, int *nfail);
void Qadmixture_qp(double *Q_ki, double *P_kj, double *LLK, const gsrc *g, int *K, int *Kem,
		   int *itMax, double *eps, int *verb, int *nfail);

/* transpose an N x M column-major matrix into M x N (rows of G become contiguous) */
double *transpose_G(double *G, int N, int M);

#endif
