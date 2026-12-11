#' An efficient and robust admixture model fitting to large-scale SNP data
#'
#' Given n unrelated individuals with m SNP markers, coming from K ancestry populations,
#' we implement a quasi-Newton (with 3 secant conditions) accelerated quadratic program/ECME algorithm to compute the maximum likelihood estimates of an admixture model, with parameters
#' (1) Q: an nxK matrix of ancestry proportions for n individuals; (2) P: a Kxm matrix of ancestry population allele frequencies across m SNPs.
#' The individual allele frequencies are modeled as \eqn{\theta=QP} and the genotypes are modeled with Binomial distributions with probability \eqn{\theta}.
#'
#' Genotypes may be hard calls (0, 1, 2) or imputed dosages in \eqn{[0,2]}. Missing genotypes (\code{NA}) are
#' allowed and are ignored in the likelihood. Monomorphic SNPs are allowed. Starting values are obtained by k-means clustering of the
#' standardized genotypes of (at most \code{kmeans.snps} randomly chosen) polymorphic SNPs, followed by block-relaxation EM sweeps;
#' the k-means step uses the random number generator, so call \code{set.seed()} for reproducible results.
#'
#' @param G genotype matrix of n by m (individuals by SNPs), with values in \eqn{[0,2]} or \code{NA}; or a \code{packedG} object made by \code{\link{pack_genotypes}} or \code{\link{read_bed}} (2-bit hard calls; same results, 32 times less memory) or by \code{\link{pack_dosages}} (1-byte imputed dosages; 8 times less memory)
#' @param K number of ancestry populations (at least 2)
#' @param pinit list of starting values of parameters: Q (nxK ancestry proportions); P (Kxm ancestry population allele freq). If not provided, a k-means clustering will be used to provide an initial estimate as starting values.
#' @param Kem  number of EM iterations within each ECME step
#' @param maxit maximum number of iterations
#' @param rtol convergence threshold for the relative change of the log likelihood, \eqn{|\ell_{new}-\ell_{old}|/(1+|\ell_{old}|)}
#' @param trace whether to print the log likelihood at each iteration
#' @param ncores number of threads used by the compiled code (OpenMP; ignored if the package was built without OpenMP support)
#' @param kmeans.snps maximum number of SNPs used by the k-means clustering that computes the starting values (smaller values reduce memory use and run time of the initialisation for large n)
#' @param kmeans.n maximum number of individuals used by the k-means clustering; when there are more, a random subset is clustered and the starting allele frequencies are computed from it. The k-means step needs about 32 x min(n, kmeans.n) x kmeans.snps bytes of working memory, which for large packed data sets can exceed the memory used by the genotypes; smaller values of kmeans.snps (e.g. 1000) are then recommended
#' @param ... additional inputs passed to kmeans() to compute the initial parameter values (e.g. \code{nstart})
#' @return
#' \describe{
#'   \item{Q}{  nxK matrix of ancestry proportions }
#'   \item{P}{ Kxm matrix of ancestry population allele frequencies }
#'   \item{Cs}{ estimated ancestry indicators (component with the largest ancestry proportion) }
#'   \item{llk}{ sequence of computed log likelihoods (initial value and one per iteration) }
#'   \item{iter}{ number of iterations }
#'   \item{converged}{ whether the convergence criterion was met before \code{maxit} iterations }
#'   \item{nfail}{ number of individual (Q) and SNP (P) quadratic programming updates that failed numerically and were replaced by EM updates }
#' }
#'
#' @export
#'
#' @references
#' B. Wu (2026) Radmixture: an R package for fast, memory-efficient admixture estimation and bi-cross-validation to select the number of ancestral populations. tech rep.
#'
#' Ko S, Chu BB, Peterson D, Okenwa C, Papp JC, Alexander DH, et al. (2023) Unsupervised discovery of ancestry-informative markers and genetic admixture proportions in biobank-scale datasets. Am J Hum Genet. 2023 Feb 2;110(2):314–25.
#'
#' D.H. Alexander, J. Novembre, and K. Lange (2009) Fast model-based estimation of ancestry in unrelated individuals. Genome Research, 19:1655-1664.
#'
#' H. Zhou, D.H. Alexander, and K. Lange (2011). A quasi-Newton method for accelerating the convergence of iterative optimization algorithms. Statistics and Computing, 21:261-273.
#'
#' D. Goldfarb and A. Idnani (1983). A numerically stable dual method for solving strictly convex quadratic programs. Mathematical Programming, 27:1-33.
#' @examples
#' set.seed(123)
#' n=200; K=3; m1 = 600; m0 = 1000; m=m0+m1
#' P1 = t(sapply(1:K, function(j) runif(m1)))
#' P0 = matrix(runif(m0), K,m0, byrow=TRUE)
#' P = cbind(P1,P0)
#' Q = matrix(runif(n*K), n,K); Q = Q/rowSums(Q)
#' tha = Q%*%P; G = matrix(rbinom(n*m, 2, tha), n,m)
#' a1 = Radmixture(G, K=K, Kem=5, maxit=1e3, rtol=1e-7)
#' a1$iter; a1$converged
#' ik = apply(abs(cor(Q, a1$Q)), 1, which.max)
#' diag(cor(Q, a1$Q[,ik]))
#' \donttest{
#' ## larger example
#' n=1000; K=4; m1 = 3000; m0 = 5000; m=m0+m1
#' P1 = t(sapply(1:K, function(j) runif(m1)))
#' P0 = matrix(runif(m0), K,m0, byrow=TRUE)
#' P = cbind(P1,P0)
#' Q = matrix(runif(n*K), n,K); Q = Q/rowSums(Q)
#' tha = Q%*%P; G = matrix(rbinom(n*m, 2, tha), n,m)
#' a1 = Radmixture(G,K=K, Kem=5,maxit=1e3,rtol=1e-7,trace=TRUE)
#' apply(Q, 2, range); apply(a1$Q, 2, range); cor(Q, a1$Q)
#' table(a1$Cs, apply(Q, 1, which.max))
#' par(mfrow=c(1,2))
#' barplot(t(a1$Q), col=rainbow(K), xlab="Individual #", ylab="Ancestry", border=NA)
#' ik = apply(abs(cor(Q, a1$Q)), 1, which.max); ik
#' cor(t(a1$P[ik,]), t(P))
#' matplot(a1$Q[,ik], Q); abline(0,1, col=K+1, lwd=2, lty=2)
#' Y = apply(Q, 1, which.max)
#' ml = nnet::multinom(Y~a1$Q[,-1], maxit=1e3)
#' Yc = apply(ml$fitted, 1, which.max)
#' table(Y, Yc); mean(Yc!=Y)
#' }
#' @export
Radmixture <- function(G, K=2, pinit=NULL, Kem=5, maxit=1e2, rtol=1e-7, trace=FALSE,
                       ncores=1, kmeans.snps=5000, kmeans.n=20000, ...) {
    chk = check_G(G); G = chk$G
    n = chk$n; m = chk$m
    K = as.integer(K)
    if(length(K)!=1 || is.na(K) || K<2) stop("K must be an integer >= 2")
    if(K>=n) stop("K must be smaller than the number of individuals")
    Kem = check_count(Kem, "Kem"); maxit = check_count(maxit, "maxit")
    ncores = check_count(ncores, "ncores")
    rtol = as.double(rtol)
    if(length(rtol)!=1 || is.na(rtol)) stop("rtol must be a number")

    if(is.null(pinit)) {
        init = init_kmeans(G, K, kmeans.snps, chk$stats, kmeans.n=kmeans.n, ...)
        Q.ki = init$Q.ki; P.kj = init$P.kj
    } else {
        if(!is.list(pinit) || is.null(pinit$Q) || is.null(pinit$P)) stop("pinit must be a list with components Q and P")
        if(!all(dim(pinit$Q)==c(n,K))) stop("pinit$Q must be an n x K matrix")
        if(!all(dim(pinit$P)==c(K,m))) stop("pinit$P must be a K x m matrix")
        Q.ki = t(pinit$Q); P.kj = pinit$P
        Q.ki = pmax(Q.ki, 1e-7); Q.ki = sweep(Q.ki, 2, colSums(Q.ki), "/")
        P.kj = pmin(pmax(P.kj, 1e-7), 1-1e-7)
    }
    storage.mode(Q.ki) = "double"; storage.mode(P.kj) = "double"

    obj = .Call(C_Radmixture, Q.ki, P.kj, G, K, Kem, maxit, rtol, as.integer(trace), ncores)
    Q.ki = matrix(obj[[1]], K,n); Cs = apply(Q.ki, 2, which.max)
    P.kj = matrix(obj[[2]], K,m)
    nit = obj[[4]]
    llk = obj[[3]][seq_len(nit)]
    res = list(Q=t(Q.ki), P=P.kj, Cs=Cs, llk=llk, iter=nit-1L,
               converged=is_converged(llk, rtol), nfail=c(Q=obj[[5]][1], P=obj[[5]][2]))
    if(!res$converged) warning("Radmixture() did not converge in ", maxit, " iterations; consider increasing 'maxit'")
    res
}


## ---- internal utility functions ----

## validate G without copying it when it is already a double matrix (integer/logical input is converted once)
check_G <- function(G){
    if(inherits(G, "packedG")){                 # packed genotypes are used as they are
        st = .Call(C_Gsummary, G)
        if(st$nobs<1) stop("G has no observed genotypes")
        return(list(G=G, stats=st, n=G$n, m=G$m))
    }
    if(is.data.frame(G)) G = as.matrix(G)
    if(!is.matrix(G) || !(is.numeric(G) || is.logical(G))) stop("G must be a numeric matrix (individuals x SNPs)")
    if(!is.double(G)) storage.mode(G) = "double"
    st = .Call(C_Gsummary, G)
    if(st$nobs<1) stop("G has no observed genotypes")
    if(st$range[1]<0 || st$range[2]>2) stop("genotypes/dosages in G must lie in [0,2] (use NA for missing values)")
    list(G=G, stats=st, n=nrow(G), m=ncol(G))
}

check_count <- function(x, name){
    x = as.integer(x)
    if(length(x)!=1 || is.na(x) || x<1) stop(name, " must be a positive integer")
    x
}

is_converged <- function(llk, rtol){
    nl = length(llk)
    if(nl<2) return(FALSE)
    abs(llk[nl]-llk[nl-1])/(1+abs(llk[nl-1])) <= rtol
}

## k-means starting values computed from (a random subset of) the polymorphic SNPs
init_kmeans <- function(G, K, kmeans.snps=5000, stats=.Call(C_Gsummary, G), kmeans.n=20000, ...){
    n = dim(G)[1]; m = dim(G)[2]
    mu = stats$mean; s = stats$sd                 # column means/SDs computed in C (no copy of G)
    poly = which(is.finite(s) & s>0)
    if(length(poly)<1) stop("all SNPs are monomorphic")
    if(length(poly)>kmeans.snps) poly = sort(sample(poly, kmeans.snps))
    rows = if(n>kmeans.n) sort(sample.int(n, kmeans.n)) else seq_len(n)
    X = .Call(C_Gstd, G, as.integer(poly), mu, s, as.integer(rows))   # standardized genotypes; missing set to the SNP mean
    cl = integer(n)                                    # 0 = not clustered (ignored by C_Gclustfreq)
    cl[rows] = kmeans_starts(X, K, ...)$cluster
    Q.ki = matrix(tabulate(cl, nbins=K)/length(rows), K, n)
    P.kj = .Call(C_Gclustfreq, G, as.integer(cl), K)   # cluster allele frequencies (no subsetting of G)
    bad = !is.finite(P.kj)
    if(any(bad)) P.kj[bad] = (matrix(mu, K, m, byrow=TRUE)/2)[bad]
    P.kj[!is.finite(P.kj)] = 0.5
    list(Q.ki=Q.ki, P.kj=pmin(pmax(P.kj, 1e-7), 1-1e-7))
}

## kmeans() with several random starts. stats::kmeans(nstart >= 2) calls unique(x), which converts every row
## to a character string and needs several times the memory of x. When x has no duplicated rows, unique(x)
## equals x, so drawing the starting centres with the same sample.int() calls and keeping the first fit with
## the smallest total within-cluster sum of squares reproduces stats::kmeans() exactly, without unique(x).
kmeans_starts <- function(x, k, nstart=1L, ...){
    nstart = as.integer(nstart)
    h = drop(x %*% sin(seq_len(ncol(x))))          # cheap, RNG-free check for duplicated rows
    if(nstart<2L || anyDuplicated(h)) return(kmeans(x, centers=k, nstart=nstart, ...))
    n = nrow(x); best = NULL
    for(i in seq_len(nstart)){
        z = kmeans(x, centers=x[sample.int(n, k), , drop=FALSE], ...)
        if(is.null(best) || z$tot.withinss < best$tot.withinss) best = z
    }
    best
}
