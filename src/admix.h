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

/* a genotype/dosage is treated as missing (and skipped) unless g >= 0; NA/NaN fail this test */
#define GMISS(g) (!((g) >= 0))

/* marginal log likelihood */
double Lbinom(double p, double g);
double Pllk(double *P_j, double *Q_ki, double *G_j, int *N, int *K);
double LogLikelihood(double *P_kj, double *Q_ki, double *G, int *N, int *M, int *K);
int Lsolve(double *V, double *Q, int K, int *ipiv);

/* EM updates. Qem uses the genotypes of one individual stored contiguously (row of G, length M). */
void Qem(double *Q_i, double *P_kj, double *g_i, int *K, int *M, int itMax, double *qi);
void Pem(double *P_j, double *Q_ki, double *G_j, int *N, int *K, int itMax, double *pks);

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
int Q_qp(double *g_i, double *Q_i, double *P, int *m, int *K, qp_ws *w);
int P_qp(double *G_j, double *Q, double *P_j, int *n, int *K, qp_ws *w);

void radmixture_qp(double *Q_ki, double *P_kj, double *LLK, int *N, int *M, double *G_ij, int *K, int *Kem,
		   int *itMax, double *eps, int *verb, int *nfail);
void Qadmixture_qp(double *Q_ki, double *P_kj, double *LLK, int *N, int *M, double *G_ij, int *K, int *Kem,
		   int *itMax, double *eps, int *verb, int *nthreads, int *nfail);

/* sweeps over individuals (Q) and SNPs (P); the *_qp sweeps return the number of QP failures */
void sweep_Q_em(double *Q_ki, double *P_kj, double *Gt, int *K, int *N, int *M, int Kem, qp_ws *ws);
void sweep_P_em(double *Q_ki, double *P_kj, double *G, int *K, int *N, int *M, int Kem, qp_ws *ws);
int sweep_Q_qp(double *Q_ki, double *P_kj, double *Gt, int *K, int *N, int *M, int Kem, qp_ws *ws);
int sweep_P_qp(double *Q_ki, double *P_kj, double *G, int *K, int *N, int *M, int Kem, qp_ws *ws);
qp_ws *alloc_all_ws(int K);

/* transpose an N x M column-major matrix into M x N (rows of G become contiguous) */
double *transpose_G(double *G, int N, int M);

#endif
