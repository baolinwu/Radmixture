#include "admix.h"

/* thread index inside an OpenMP region (0 when compiled without OpenMP) */
static int tid(void){
#ifdef _OPENMP
  return omp_get_thread_num();
#else
  return 0;
#endif
}

/* project a K-dim vector Qa onto the simplex  s.t.: q_k >= 1e-7; \sum_k q_k = 1  (Qa is overwritten) */
void proj_q(double *Q, double *Qa, int *K){
  double minp = 1e-7;
  double tau = 1-(*K)*minp;
  int k;
  for(k=0; k<*K; k++){
    Qa[k] = Qa[k]-minp;
  }
  memcpy(Q, Qa, (*K)*sizeof(double));
  R_rsort(Qa, *K);
  int bget=0;
  double tsum=0, tmax=0;

  k = 0;
  while( (k<(*K-1))&&(bget<=0) ){
    tsum += Qa[(*K)-1-k];
    tmax = (tsum-tau)/(k+1);
    if(tmax>=Qa[(*K)-2-k]){
      bget = 1;
    }  else{
      k++;
    }
  }
  if( (bget<=0)&&(k>=(*K-1)) ){
    tmax = (tsum+Qa[0]-tau)/(*K);
  }
  for(k=0; k<*K; k++){
    Q[k] = fmax(Q[k]-tmax, 0) + minp;
  }
}

/* workspace for one thread; sizes cover both the Q problem (q=K+1) and the P problem (q=2K) */
void qp_ws_alloc(qp_ws *w, int K){
  int q = 2*K;
  w->sol  = (double *) R_alloc(K, sizeof(double));
  w->Dm   = (double *) R_alloc(K*K, sizeof(double));
  w->A    = (double *) R_alloc(K*q, sizeof(double));
  w->b    = (double *) R_alloc(q, sizeof(double));
  w->d1   = (double *) R_alloc(K, sizeof(double));
  w->tmp  = (double *) R_alloc(K, sizeof(double));
  w->pks  = (double *) R_alloc(2*K, sizeof(double));
  /* crval (1) + lagr (q) + solver work (2K + K(K+5)/2 + 2q + 1) */
  w->work = (double *) R_alloc(1 + q + 2*K + K*(K+5)/2 + 2*q + 1 + 8, sizeof(double));
  w->ivec = (int *) R_alloc(q + 4 + 4, sizeof(int));
}

/*
  \min_{\beta} \beta^TD\beta/2 - \beta^Td   s.t.  A^T\beta \geq b ; first meq constraints are equalities.
  Returns the Goldfarb-Idnani error code (0 = success).
*/
static int solve_QP(qp_ws *w, int meq, int K, int q){
  int *ierr = w->ivec, *iact = w->ivec+1, *nact = w->ivec+1+q, *iter = w->ivec+2+q;
  double *crval = w->work, *lagr = w->work+1;
  int KK = K, qq = q, mm = meq;
  *ierr = 0;  /* D is not yet factorized */
  F77_CALL(qpgen2)(w->Dm, w->d1, &KK, &KK, w->sol, lagr, crval,
		   w->A, w->b, &KK, &qq, &mm, iact, nact, iter, w->work+1+q, ierr);
  return *ierr;
}

/* Newton/QP update of the ancestry proportions of one individual.
   g_i: genotypes of this individual (contiguous, length m). Returns 0 if the update was applied. */
int Q_qp(double *g_i, double *Qi, double *P, int *m, int *K, qp_ws *w){
  int j, k, k1, Kq = *K, q = Kq+1, ierr;
  double pj, gj, pg, *Pj, *Dm = w->Dm, *d1 = w->d1;

  memset(d1, 0, Kq*sizeof(double));   memset(Dm, 0, Kq*Kq*sizeof(double));
  for(j=0; j<*m; j++){
    gj = g_i[j];
    if(GMISS(gj)) continue;
    Pj = P + Kq*j;
    pj = 0;
    for(k=0; k<Kq; k++){
      pj += Qi[k]*Pj[k];
    }
    pg = (gj-2*pj)/pj/(1-pj);
    for(k=0; k<Kq; k++){
      d1[k] += pg*Pj[k];
    }
    pg = gj/pj/pj + (2-gj)/(1-pj)/(1-pj);
    for(k=0; k<Kq; k++){
      Dm[Kq*k+k] += pg*Pj[k]*Pj[k];
      for(k1=(k+1); k1<Kq; k1++){
        pj = pg*Pj[k]*Pj[k1];
        Dm[Kq*k+k1] += pj;
        Dm[Kq*k1+k] += pj;
      }
    }
  }
  /* constraints: sum(delta)=0 (equality, column 0); delta_k >= -q_k.
     A is reset on every call because qpgen2 may flip the sign of equality columns. */
  memset(w->A, 0, Kq*q*sizeof(double));
  w->b[0] = 0;
  for(k=0; k<Kq; k++){
    w->A[k] = 1;
    w->A[Kq*(k+1)+k] = 1;
    w->b[k+1] = - Qi[k];
  }
  ierr = solve_QP(w, 1, Kq, q);
  if(ierr!=0) return ierr;
  for(k=0; k<Kq; k++){
    if(!R_FINITE(w->sol[k])) return 3;
  }
  for(k=0; k<Kq; k++){
    w->tmp[k] = Qi[k]+w->sol[k];
  }
  proj_q(Qi, w->tmp, K);
  return 0;
}

/* Newton/QP update of the allele frequencies of one SNP (G_j contiguous, length n). Returns 0 on success. */
int P_qp(double *G_j, double *Q, double *Pj, int *n, int *K, qp_ws *w){
  int i, k, k1, Kq = *K, q = 2*Kq, ierr;
  double pi, gi, pg, *Qi, *Dm = w->Dm, *d1 = w->d1;

  memset(d1, 0, Kq*sizeof(double));   memset(Dm, 0, Kq*Kq*sizeof(double));
  for(i=0; i<*n; i++){
    gi = G_j[i];
    if(GMISS(gi)) continue;
    Qi = Q + Kq*i;
    pi = 0;
    for(k=0; k<Kq; k++){
      pi += Qi[k]*Pj[k];
    }
    pg = (gi-2*pi)/pi/(1-pi);
    for(k=0; k<Kq; k++){
      d1[k] += pg*Qi[k];
    }
    pg = gi/pi/pi + (2-gi)/(1-pi)/(1-pi);
    for(k=0; k<Kq; k++){
      Dm[Kq*k+k] += pg*Qi[k]*Qi[k];
      for(k1=(k+1); k1<Kq; k1++){
        pi = pg*Qi[k]*Qi[k1];
        Dm[Kq*k+k1] += pi;
        Dm[Kq*k1+k] += pi;
      }
    }
  }
  /* constraints: delta_k >= -p_k ; -delta_k >= p_k - 1 */
  memset(w->A, 0, Kq*q*sizeof(double));
  for(k=0; k<Kq; k++){
    w->A[Kq*k+k] = 1;
    w->A[Kq*(Kq+k)+k] = -1;
    w->b[k] = - Pj[k];
    w->b[k+Kq] = Pj[k] - 1;
  }
  ierr = solve_QP(w, 0, Kq, q);
  if(ierr!=0) return ierr;
  for(k=0; k<Kq; k++){
    if(!R_FINITE(w->sol[k])) return 3;
  }
  for(k=0; k<Kq; k++){
    Pj[k] = fmin(fmax(Pj[k]+w->sol[k], 1e-7), 1-1e-7);
  }
  return 0;
}

double *transpose_G(double *G, int N, int M){
  double *Gt = (double *) R_alloc((size_t)N*M, sizeof(double));
  int i, j;
  for(j=0; j<M; j++){
    double *Gj = G + (size_t)N*j;
    for(i=0; i<N; i++){
      Gt[(size_t)M*i+j] = Gj[i];
    }
  }
  return Gt;
}

/* ---- sweeps over individuals / SNPs (parallel over the independent sub-problems) ---- */
void sweep_Q_em(double *Q_ki, double *P_kj, double *Gt, int *K, int *N, int *M, int Kem, qp_ws *ws){
  int i;
#ifdef _OPENMP
#pragma omp parallel for num_threads(radmix_nthreads) schedule(static)
#endif
  for(i=0; i<*N; i++){
    Qem(Q_ki+(*K)*i, P_kj, Gt+(size_t)(*M)*i, K, M, Kem, ws[tid()].pks);
  }
}

void sweep_P_em(double *Q_ki, double *P_kj, double *G, int *K, int *N, int *M, int Kem, qp_ws *ws){
  int j;
#ifdef _OPENMP
#pragma omp parallel for num_threads(radmix_nthreads) schedule(static)
#endif
  for(j=0; j<*M; j++){
    Pem(P_kj+(*K)*j, Q_ki, G+(size_t)(*N)*j, N, K, Kem, ws[tid()].pks);
  }
}

/* QP sweep for Q; an individual whose QP fails falls back to EM. Returns the number of failures. */
int sweep_Q_qp(double *Q_ki, double *P_kj, double *Gt, int *K, int *N, int *M, int Kem, qp_ws *ws){
  int i, nf=0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(radmix_nthreads) schedule(dynamic,16) reduction(+:nf)
#endif
  for(i=0; i<*N; i++){
    qp_ws *w = ws+tid();
    double *gi = Gt+(size_t)(*M)*i;
    if(Q_qp(gi, Q_ki+(*K)*i, P_kj, M, K, w)!=0){
      nf++;
      Qem(Q_ki+(*K)*i, P_kj, gi, K, M, Kem, w->pks);
    }
  }
  return nf;
}

int sweep_P_qp(double *Q_ki, double *P_kj, double *G, int *K, int *N, int *M, int Kem, qp_ws *ws){
  int j, nf=0;
#ifdef _OPENMP
#pragma omp parallel for num_threads(radmix_nthreads) schedule(dynamic,64) reduction(+:nf)
#endif
  for(j=0; j<*M; j++){
    qp_ws *w = ws+tid();
    double *Gj = G+(size_t)(*N)*j;
    if(P_qp(Gj, Q_ki, P_kj+(*K)*j, N, K, w)!=0){
      nf++;
      Pem(P_kj+(*K)*j, Q_ki, Gj, N, K, Kem, w->pks);
    }
  }
  return nf;
}

qp_ws *alloc_all_ws(int K){
  int t, nth = radmix_nthreads>0 ? radmix_nthreads : 1;
  qp_ws *ws = (qp_ws *) R_alloc(nth, sizeof(qp_ws));
  for(t=0; t<nth; t++) qp_ws_alloc(ws+t, K);
  return ws;
}

/*
  Joint estimation of Q and P.
  nfail[0], nfail[1]: number of individual/SNP QP updates that failed and were replaced by EM updates.
*/
void radmixture_qp(double *Q_ki, double *P_kj, double *LLK, int *N, int *M, double *G_ij, int *K, int *Kem,
		   int *itMax, double *eps, int *verb, int *nfail){
  int k, it;
  size_t KN=(size_t)(*K)*(*N), KM=(size_t)(*K)*(*M);
  double *Ps, *Qs, delta;
  double *Gt = transpose_G(G_ij, *N, *M);
  qp_ws *ws = alloc_all_ws(*K);
  double *Q6 = (double *) R_alloc(*K, sizeof(double));
  Ps = (double *) R_alloc(KM*6, sizeof(double));
  Qs = (double *) R_alloc(KN*6, sizeof(double));
  nfail[0] = nfail[1] = 0;

  // starting values: block relaxation with embedded EM steps
  for(it=0; it<6; it++){
    sweep_Q_em(Q_ki, P_kj, Gt, K, N, M, *Kem, ws);
    sweep_P_em(Q_ki, P_kj, G_ij, K, N, M, *Kem, ws);
    if(it<5){
      memcpy(Qs+KN*it, Q_ki, KN*sizeof(double));  memcpy(Ps+KM*it, P_kj, KM*sizeof(double));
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
    // QP (with per-individual / per-SNP EM fallback)
    memcpy(Qs+5*KN, Q_ki, KN*sizeof(double));  memcpy(Ps+5*KM, P_kj, KM*sizeof(double));
    nfail[0] += sweep_Q_qp(Q_ki, P_kj, Gt, K, N, M, *Kem, ws);
    nfail[1] += sweep_P_qp(Q_ki, P_kj, G_ij, K, N, M, *Kem, ws);
    llkq = LogLikelihood(P_kj, Q_ki, G_ij, N, M, K);
    if(!(llkq>=llk0)){
      // QP sweep decreased the likelihood: replace it by an EM sweep
      memcpy(Q_ki, Qs+5*KN, KN*sizeof(double)); memcpy(P_kj, Ps+5*KM, KM*sizeof(double));
      sweep_Q_em(Q_ki, P_kj, Gt, K, N, M, *Kem, ws);
      sweep_P_em(Q_ki, P_kj, G_ij, K, N, M, *Kem, ws);
      llkq = LogLikelihood(P_kj, Q_ki, G_ij, N, M, K);
    }

    // quasi-Newton acceleration (3 secant conditions); accepted only if it increases the likelihood
    llk1 = llkq;
    if(QP_qn(Qs+KN*2, Qs+KN*3, Qs+KN*4, Qs+KN*5, Q_ki,  Ps+KM*2, Ps+KM*3, Ps+KM*4, Ps+KM*5, P_kj,  Qs, Ps, K, N, M, Q6)==0){
      double llka = LogLikelihood(Ps, Qs, G_ij, N, M, K);
      if(llka>llkq){
        llk1 = llka;
        memcpy(P_kj, Ps, KM*sizeof(double));  memcpy(Q_ki, Qs, KN*sizeof(double));
      }
    }
    for(k=0; k<5; k++){
      memcpy(Qs+KN*k, Qs+KN*(k+1), KN*sizeof(double));  memcpy(Ps+KM*k, Ps+KM*(k+1), KM*sizeof(double));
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
