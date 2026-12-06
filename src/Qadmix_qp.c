#include "admix.h"

/*
  Estimate Q with the ancestral allele frequencies P held fixed.
  LLK must have length itMax+1 (initial value plus one entry per iteration).
  nfail[0]: number of individual QP updates that failed and were replaced by EM updates.
*/
void Qadmixture_qp(double *Q_ki, double *P_kj, double *LLK, int *N, int *M, double *G_ij, int *K, int *Kem,
		   int *itMax, double *eps, int *verb, int *nthreads, int *nfail){
  int k, it;
  size_t KN=(size_t)(*K)*(*N);
  double *Qs, delta;
  radmix_nthreads = (*nthreads>0) ? *nthreads : 1;
  double *Gt = transpose_G(G_ij, *N, *M);
  qp_ws *ws = alloc_all_ws(*K);
  double *Q6 = (double *) R_alloc(*K, sizeof(double));
  Qs = (double *) R_alloc(KN*6, sizeof(double));
  nfail[0] = 0;

  // starting values: EM iterations
  for(it=0; it<6; it++){
    sweep_Q_em(Q_ki, P_kj, Gt, K, N, M, *Kem, ws);
    if(it<5){
      memcpy(Qs+KN*it, Q_ki, KN*sizeof(double));
    }
  }
  double llk0, llkq, llk1;
  llk1 = LogLikelihood(P_kj, Q_ki, G_ij, N, M, K);
  LLK[0] = llk1;
  if(*verb>0) Rprintf("Initial LLK = %10.9f \n", llk1);

  it = 0; delta=1;
  while( (it<*itMax) && (delta>*eps) ){
    R_CheckUserInterrupt();
    it++;
    llk0 = llk1;
    // QP (with per-individual EM fallback)
    memcpy(Qs+5*KN, Q_ki, KN*sizeof(double));
    nfail[0] += sweep_Q_qp(Q_ki, P_kj, Gt, K, N, M, *Kem, ws);
    llkq = LogLikelihood(P_kj, Q_ki, G_ij, N, M, K);
    if(!(llkq>=llk0)){
      memcpy(Q_ki, Qs+5*KN, KN*sizeof(double));
      sweep_Q_em(Q_ki, P_kj, Gt, K, N, M, *Kem, ws);
      llkq = LogLikelihood(P_kj, Q_ki, G_ij, N, M, K);
    }

    // quasi-Newton acceleration of Q; accepted only if it increases the likelihood
    llk1 = llkq;
    if(Qa_qn(Qs+KN*2, Qs+KN*3, Qs+KN*4, Qs+KN*5, Q_ki, Qs,  K, N, M, Q6)==0){
      double llka = LogLikelihood(P_kj, Qs, G_ij, N, M, K);
      if(llka>llkq){
        llk1 = llka;
        memcpy(Q_ki, Qs, KN*sizeof(double));
      }
    }
    for(k=0; k<5; k++){
      memcpy(Qs+KN*k, Qs+KN*(k+1), KN*sizeof(double));
    }
    delta = fabs(llk1-llk0)/(1+fabs(llk0));
    if(*verb>0){
      Rprintf("%d: LLK= %10.9f, Rel Diff= %10.9f \n", it, llk1, delta);
    }
    LLK[it] = llk1;
  }
  itMax[0] = it+1;
  if(*verb>0) Rprintf(" maxIter= %d; maxLLK= %10.9f; convDiff= %10.9f \n", it, llk1, delta);
}
