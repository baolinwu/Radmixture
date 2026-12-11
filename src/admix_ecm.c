#include "admix.h"
/*
  Admixture model
    Binomial model for genotype of sample i SNP j: G_{ij} ~ Binom(2,p_{ij}) with p_{ij}=\sum_k Q_{ik}P_{kj}
    assume working linkage equilibrium assumption; some LD pruning is recommended (see Admixture manual for more details)
  Missing genotypes (NA) are skipped.
*/


/************************************/
/*   EM nested within ECME          */
/* individual sample mixing proportion estimation: Q.
   g_i: genotypes of individual i, contiguous (length M). */
void Qem(double *Q_i, double *P_kj, const double *g_i, int *K, int *M, int itMax, double *qi){
  int j, k, it=0;
  double gj, a1, *pj, delta, q0;

  while(it<itMax){
    it++;
    memset(qi, 0, (*K)*sizeof(double));
    for(j=0; j<*M; j++){
      gj = g_i[j];
      if(GMISS(gj)) continue;
      a1 = 0;   pj = P_kj+(*K)*j;
      for(k=0; k<*K; k++){
        a1 += Q_i[k]*pj[k];
      }
      for(k=0; k<*K; k++){
        if(a1>0) qi[k] += gj*Q_i[k]*pj[k]/a1;
        if(a1<1) qi[k] += (2-gj)*Q_i[k]*(1-pj[k])/(1-a1);
      }
    }
    // re-normalize so that \sum_k Q_k = 1 (this also handles missing genotypes)
    a1 = 0;
    for(k=0; k<*K; k++){
      a1 += qi[k];
    }
    if(!(a1>0)) return;   // no observed genotypes: leave Q_i unchanged
    gj=0; delta = 0;
    for(k=0; k<*K; k++){
      q0 = Q_i[k];
      Q_i[k] = fmax(qi[k]/a1, 1e-7); // thresholding; improves global convergence
      gj += Q_i[k];
      delta += fabs(Q_i[k]-q0);
    }
    for(k=0; k<*K; k++){
      Q_i[k] /= gj;
    }
    if(delta<1e-5){
      it = itMax;
    }
  }
}

/* allele freq estimation; G_j: genotypes of SNP j (contiguous, length N) */
void Pem(double *P_j, double *Q_ki, const double *G_j, int *N, int *K, int itMax, double *pks){
  int i, k, it=0;
  double gi, a1, *qi, *pk1, *pk2, den;
  pk1 = pks; pk2 = pks+(*K);

  while(it<itMax){
    it++;
    memset(pks, 0, 2*(*K)*sizeof(double));
    for(i=0; i<*N; i++){
      gi = G_j[i];
      if(GMISS(gi)) continue;
      a1 = 0;  qi = Q_ki+(*K)*i;
      for(k=0; k<*K; k++){
        a1 += qi[k]*P_j[k];
      }
      for(k=0; k<*K; k++){
        if(a1>0) pk1[k] += gi*qi[k]/a1;
        if(a1<1) pk2[k] += (2-gi)*qi[k]/(1-a1);
      }
    }
    a1 = 0;
    for(k=0; k<*K; k++){
      gi = P_j[k];
      den = P_j[k]*pk1[k]+(1-P_j[k])*pk2[k];
      if(den>0) P_j[k] = P_j[k]*pk1[k]/den;
      P_j[k] = fmin(fmax(P_j[k],1e-7), 1-1e-7);  // thresholding; improves global convergence
      a1 += fabs(P_j[k]-gi);
    }
    if(a1<1e-5){
      it = itMax;
    }
  }
}
