#' Estimate the ancestry proportions in an admixture model with known ancestry allele freqs
#'
#' Given n unrelated individuals with m SNP markers, coming from K ancestry populations,
#' the admixture model has parameters
#' (1) Q, an nxK matrix of ancestry proportions for n individuals; (2) P, a Kxm matrix of ancestry population allele freq for m SNPs.
#' The individual sample allele freq is modeled as \eqn{\theta=QP} and the genotypes are modeled with a Binomial distribution with probability \eqn{\theta}.
#' Here we assume P is given (e.g. estimated from a reference panel) and estimate Q for each individual, using EM starting values
#' followed by quadratic programming with quasi-Newton acceleration. Missing genotypes (\code{NA}) are ignored.
#'
#' @param G genotype matrix of n by m, with values in \eqn{[0,2]} or \code{NA}; or a \code{packedG} object (see \code{\link{pack_genotypes}}, \code{\link{pack_dosages}} and \code{\link{read_bed}})
#' @param P Kxm matrix of allele freqs for K ancestry populations
#' @param pinit list with starting values Q (nxK ancestry proportions). If not provided, all individuals start from equal proportions 1/K.
#' @param Kem  number of EM iterations within each ECME step
#' @param maxit maximum number of iterations
#' @param rtol convergence threshold for the relative change of the log likelihood
#' @param trace whether to print the log likelihood at each iteration
#' @param ncores number of threads used by the compiled code (OpenMP)
#' @return
#' \describe{
#'   \item{Q}{  nxK matrix of ancestry proportions }
#'   \item{Cs}{ estimated ancestry indicators }
#'   \item{llk}{ sequence of computed log likelihoods (initial value and one per iteration) }
#'   \item{iter}{ number of iterations }
#'   \item{converged}{ whether the convergence criterion was met before \code{maxit} iterations }
#'   \item{nfail}{ number of individual quadratic programming updates that failed numerically and were replaced by EM updates }
#' }
#'
#' @references
#' B. Wu (2026) Radmixture: an R package for fast, memory-efficient admixture estimation and bi-cross-validation to select the number of ancestral populations. tech rep.
#'
#' D.H. Alexander, J. Novembre, and K. Lange (2009) Fast model-based estimation of ancestry in unrelated individuals. Genome Research, 19:1655-1664.
#'
#' H. Zhou, D.H. Alexander, and K. Lange (2011). A quasi-Newton method for accelerating the convergence of iterative optimization algorithms. Statistics and Computing, 21:261-273.
#' @export
#' @examples
#' set.seed(1)
#' n=100; m = 1000; K=3; P = t(sapply(1:K, function(j) runif(m)))
#' Q = matrix(runif(n*K), n,K); Q = Q/rowSums(Q)
#' tha = Q%*%P; G = matrix(rbinom(n*m, 2, tha), n,m)
#' a1 = Qadmixture(G,P, trace=TRUE)
#' apply(Q, 2, range); apply(a1$Q, 2, range); cor(Q, a1$Q)
#' table(a1$Cs, apply(Q, 1, which.max))
#' par(mfrow=c(1,2))
#' barplot(t(a1$Q), col=rainbow(K), xlab="Individual #", ylab="Ancestry", border=NA)
#' matplot(a1$Q, Q); abline(0,1, col=K+1, lwd=2, lty=2)
Qadmixture  <-  function(G, P, pinit=NULL, Kem=5, maxit=1e2, rtol=1e-7, trace=FALSE, ncores=1){
    chk = check_G(G); G = chk$G
    n = chk$n; m = chk$m
    if(!is.matrix(P) || ncol(P)!=m) stop("P must be a K x m matrix, with m = ncol(G)")
    K = nrow(P)
    if(K<2) stop("P must have at least 2 rows (ancestral populations)")
    if(anyNA(P) || any(P<0 | P>1)) stop("P must contain allele frequencies in [0,1]")
    Kem = check_count(Kem, "Kem"); maxit = check_count(maxit, "maxit"); ncores = check_count(ncores, "ncores")
    rtol = as.double(rtol)
    if(length(rtol)!=1 || is.na(rtol)) stop("rtol must be a number")
    P = pmin(pmax(P, 1e-7), 1-1e-7); storage.mode(P) = "double"
    if(is.null(pinit)){
        Q.ki = matrix(1/K, K, n)
    } else{
        if(!all(dim(pinit$Q)==c(n,K))) stop("pinit$Q must be an n x K matrix")
        Q.ki = t(pmax(pinit$Q, 1e-7)); Q.ki = sweep(Q.ki, 2, colSums(Q.ki), "/")
    }

    obj = .Call(C_Qadmixture, Q.ki, P, G, Kem, maxit, rtol, as.integer(trace), ncores)
    Q.ki = matrix(obj[[1]], K,n);  Cs = apply(Q.ki, 2, which.max)
    nit = obj[[3]]
    llk = obj[[2]][seq_len(nit)]
    res = list(Q=t(Q.ki), Cs=Cs, llk=llk, iter=nit-1L, converged=is_converged(llk, rtol), nfail=obj[[4]])
    if(!res$converged) warning("Qadmixture() did not converge in ", maxit, " iterations; consider increasing 'maxit'")
    res
}
