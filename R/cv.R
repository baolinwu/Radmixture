#' Choose the number of ancestral populations K by cross-validation
#'
#' Three kinds of cross-validation are available. Both measure prediction error as the binomial deviance of
#' held-out genotypes (or dosages), averaged over all held-out genotypes; missing genotypes are skipped,
#' and smaller is better.
#'
#' \code{method = "entry"} (as in ADMIXTURE; Alexander and Lange, 2011) randomly splits all genotypes
#' \eqn{g_{ij}} into \code{nfold} folds. For each fold, its genotypes are masked (treated as missing), the model
#' is fitted with \code{\link{Radmixture}} to all remaining genotypes, and the masked genotypes are predicted
#' from the fitted ancestry proportions and allele frequencies. Each K therefore needs \code{nfold} full fits.
#' Genotypes are assigned to folds by the splitmix64 hash (Steele, Lea and Flood, 2014) of the individual index,
#' SNP index and a seed drawn from R's random number generator, so the folds are reproducible with
#' \code{set.seed()}, need not be stored, and masking works directly on \code{packedG} objects.
#'
#' \code{method = "block"} (bi-cross-validation; Owen and Perry, 2009) splits the individuals into
#' \code{nfold[1]} folds and the SNPs into \code{nfold[2]} folds, giving a grid of held-out blocks of the
#' genotype matrix, and measures how well the model predicts genotypes of new individuals. For each fold of
#' individuals I and each K, the ancestral allele frequencies P are estimated with \code{\link{Radmixture}}
#' from all other individuals. Then, for each fold of SNPs J, the ancestry proportions of the individuals in
#' I are estimated with \code{\link{Qadmixture}} from the SNPs outside J, and the held-out block G\[I, J\] is
#' predicted from them. Because P depends only on the fold of individuals, each K needs \code{nfold[1]} fits
#' of \code{Radmixture()} (on the training individuals) and \code{prod(nfold)} much cheaper fits of
#' \code{Qadmixture()}.
#'
#' \code{method = "blockfit"} (masked-block cross-validation) uses the same grid of blocks as \code{"block"}, but
#' for each held-out block G\[I, J\] it masks that block (treats it as missing), fits the model with
#' \code{\link{Radmixture}} to all remaining genotypes, and predicts the block from the fitted ancestry
#' proportions of the individuals in I and allele frequencies of the SNPs in J. Unlike \code{"block"}, the
#' held-out individuals' genotypes at the other SNPs contribute to the allele frequencies. Each K needs
#' \code{prod(nfold)} full fits, so fewer folds are used by default (2 x 2).
#'
#' Cross-validation assumes that held-out genotypes are independent of those used to predict them. SNPs in
#' linkage disequilibrium and related individuals violate this, and can make superfluous components look predictive.
#' For \code{"block"} and \code{"blockfit"}, SNPs are therefore held out in whole genomic segments (see
#' \code{snp.block}), and \code{groups} holds out whole families; entrywise cross-validation cannot do either.
#' Bi-cross-validation in particular penalizes superfluous components very little, so with single SNPs assigned to
#' folds at random (\code{snp.block = 1}) even moderate linkage disequilibrium can make it choose too large a K.
#'
#' In all methods the folds are the same for every K, so the errors are directly comparable, and held-out
#' genotypes are scored in C without copying them, so \code{G} can be a numeric matrix or a \code{packedG}
#' object (2-bit hard calls or 1-byte dosages).
#'
#' Because the likelihood can have several local maxima, especially when K is larger than the data
#' support, each \code{Radmixture()} fit can be repeated from \code{nrep} random starts, keeping the fit with
#' the largest log likelihood.
#'
#' @param G genotype matrix (individuals x SNPs) with values in \eqn{[0,2]} or \code{NA}, or a
#'   \code{packedG} object (see \code{\link{pack_genotypes}})
#' @param K vector of numbers of ancestral populations to compare (each at least 2)
#' @param method \code{"block"} (bi-cross-validation over blocks of individuals x SNPs), \code{"entry"}
#'   (random folds of individual genotypes) or \code{"blockfit"} (masked blocks of individuals x SNPs)
#' @param nfold number of folds: for \code{"entry"}, a single number; for \code{"block"} and
#'   \code{"blockfit"}, the numbers of folds of individuals and of SNPs (a single number is used for both).
#'   Default 5 for \code{"entry"}, 5 x 5 for \code{"block"} and 2 x 2 for \code{"blockfit"}
#' @param snp.block,map,seg.bp how SNPs are assigned to folds in \code{"block"} and \code{"blockfit"}. SNPs are
#'   held out in whole genomic segments, so that SNPs in linkage disequilibrium are held out together: by default,
#'   segments of \code{seg.bp} base pairs (default 5 Mb) within each chromosome, using \code{map} (a data frame
#'   with the chromosome and base-pair position of each SNP, in that order) or, for data read with
#'   \code{\link{read_bed}}, the \code{.bim} file; without positions, segments of \code{snp.block} (default 100)
#'   consecutive SNPs, in the order of the columns of \code{G}, which should be the genomic order. Setting
#'   \code{snp.block} uses consecutive SNPs even when positions are available; \code{snp.block = 1} assigns single
#'   SNPs at random, which is appropriate only for nearly independent SNPs.
#'   Segments are assigned to folds so that the folds have similar numbers of SNPs.
#' @param groups for \code{"block"} and \code{"blockfit"}: an optional vector with one value per individual (e.g.
#'   family IDs, such as the first column of a PLINK \code{.fam} file); individuals with the same value are kept in
#'   the same fold, so that relatives are held out together
#' @param nrep number of random starts of each \code{Radmixture()} fit
#' @param rtol,maxit convergence tolerance and maximum number of iterations for \code{Radmixture()} and
#'   \code{Qadmixture()}
#' @param ncores number of threads (OpenMP)
#' @param trace whether to report progress
#' @param ... further arguments passed to \code{Radmixture()} (e.g. \code{nstart}, \code{kmeans.snps})
#' @return an object of class \code{cvRadmixture}: a list with
#' \describe{
#'   \item{cv}{data frame with, for each K, the mean deviance per held-out genotype (\code{deviance}), its
#'     standard error across the held-out blocks (\code{se}), and the mean squared prediction error
#'     (\code{mse})}
#'   \item{K.best}{the K with the smallest mean deviance}
#'   \item{K.1se}{the smallest K whose mean deviance is within one standard error of the smallest}
#'   \item{blocks}{mean deviance in each held-out part: an array (K x row fold x SNP fold) for
#'     \code{"block"} and \code{"blockfit"}, a matrix (K x fold) for \code{"entry"}}
#'   \item{folds}{for \code{"block"} and \code{"blockfit"}, the fold of each individual (\code{row}) and of each SNP (\code{col});
#'     for \code{"entry"}, the seed of the hash that assigns genotypes to folds (drawn with \code{sample.int()},
#'     so it is set by \code{set.seed()})}
#' }
#' @references
#' D.H. Alexander and K. Lange (2011). Enhancements to the ADMIXTURE algorithm for individual ancestry estimation. BMC Bioinformatics, 12:246.
#'
#' A.B. Owen and P.O. Perry (2009). Bi-cross-validation of the SVD and the nonnegative matrix factorization. Annals of Applied Statistics, 3:564-594.
#'
#' G.L. Steele, D. Lea and C.H. Flood (2014). Fast splittable pseudorandom number generators. ACM SIGPLAN Notices, 49(10):453-472. \doi{10.1145/2714064.2660195}
#' 
#' B. Wu (2026). Radmixture: an R package for fast, memory-efficient admixture estimation and bi-cross-validation to select the number of ancestral populations. tech rep.
#' 
#' @examples
#' set.seed(1)
#' n = 150; m = 600; K = 2
#' P = matrix(rbeta(K*m, 0.5, 0.5), K); Q = matrix(rexp(n*K), n); Q = Q/rowSums(Q)
#' G = matrix(rbinom(n*m, 2, Q %*% P), n)
#' cv = cvRadmixture(G, K=2:3, nfold=3, maxit=50, trace=FALSE)
#' cv
#' \donttest{
#' cvRadmixture(G, K=2:4, method="entry", nfold=5, trace=FALSE)
#' cvRadmixture(G, K=2:4, method="blockfit", nfold=c(2,2), trace=FALSE)
#' ## hold out 5-Mb segments (positions from the .bim file) and whole families (PLINK family IDs)
#' Gb = read_bed(system.file("extdata", "hapmap3.bed", package="Radmixture"))
#' set.seed(1); cvRadmixture(Gb, K=2:4, method="block", groups=Gb$fam$FID, trace=FALSE)
#' plot(cv)
#' }
#' @export
cvRadmixture <- function(G, K=2:6, method=c("block","entry","blockfit"), nfold=NULL, nrep=1, rtol=1e-7, maxit=500,
                         ncores=1, trace=TRUE, snp.block=NULL, groups=NULL, map=NULL, seg.bp=5e6, ...){
    method = match.arg(method)
    if(!inherits(G, "packedG")){ G = check_G(G)$G }
    n = dim(G)[1]; m = dim(G)[2]
    K = sort(unique(as.integer(K)))
    if(!length(K) || anyNA(K) || any(K<2)) stop("K must contain integers >= 2")
    nrep = check_count(nrep, "nrep")
    fitbest = function(Gx, k){
        fits = lapply(seq_len(nrep), function(s)
            suppressWarnings(Radmixture(Gx, K=k, rtol=rtol, maxit=maxit, ncores=ncores, ...)))
        fits[[which.max(sapply(fits, function(f) tail(f$llk, 1)))]]
    }
    if(is.null(nfold)) nfold = if(method=="blockfit") 2L else 5L
    if(method=="entry"){
        if(!is.null(snp.block) || !is.null(groups) || !is.null(map)) warning("'snp.block', 'map' and 'groups' are ignored for method = \"entry\"")
        return(cv_entry(G, K, nfold, fitbest, trace))
    }
    nfold = rep_len(as.integer(nfold), 2)
    if(any(is.na(nfold)) || any(nfold<2)) stop("nfold must be at least 2")
    if(nfold[1]>n || nfold[2]>m) stop("more folds than individuals or SNPs")
    if(max(K) >= n*(1-1/nfold[1])) stop("K is too large for the number of individuals in the training folds")
    rowf = cv_rowfolds(n, nfold[1], groups)
    if(is.null(map) && inherits(G, "packedG") && !is.null(G$bim)) map = G$bim[, c("CHR", "BP")]
    colf = cv_colfolds(m, nfold[2], snp.block, map, seg.bp)
    if(method=="blockfit") return(cv_blockfit(G, K, nfold, rowf, colf, fitbest, trace))
    sub = function(rows, cols) if(inherits(G, "packedG")) G[rows, cols] else G[rows, cols, drop=FALSE]

    blocks = array(NA_real_, c(length(K), nfold), dimnames=list(K=K, row=seq_len(nfold[1]), col=seq_len(nfold[2])))
    dev = sse = nobs = matrix(0, length(K), 1)
    for(r in seq_len(nfold[1])){
        I = which(rowf==r)
        Gtr = sub(-I, seq_len(m))                   # training individuals, all SNPs
        for(a in seq_along(K)){
            fit = fitbest(Gtr, K[a])
            for(cc in seq_len(nfold[2])){
                J = which(colf==cc)
                q = suppressWarnings(Qadmixture(sub(I, -J), fit$P[, -J, drop=FALSE], rtol=rtol, maxit=maxit, ncores=ncores))
                d = .Call(C_cv_block_dev, G, as.integer(I), as.integer(J), q$Q, fit$P[, J, drop=FALSE])
                blocks[a, r, cc] = d[1]/d[2]
                dev[a] = dev[a] + d[1]; nobs[a] = nobs[a] + d[2]; sse[a] = sse[a] + d[3]
            }
            if(trace) message(sprintf("fold %d/%d of individuals, K=%d: mean deviance %.5f", r, nfold[1], K[a],
                                      mean(blocks[a, r, ])))
        }
        rm(Gtr)
    }
    bm = apply(blocks, 1, function(x) c(mean=mean(x), se=stats::sd(as.vector(x))/sqrt(length(x))))
    cvtab = data.frame(K=K, deviance=as.vector(dev/nobs), se=bm["se",], mse=as.vector(sse/nobs))
    best = which.min(cvtab$deviance)
    k1se = min(cvtab$K[cvtab$deviance <= cvtab$deviance[best] + cvtab$se[best]])
    structure(list(cv=cvtab, K.best=cvtab$K[best], K.1se=k1se, blocks=blocks,
                   folds=list(row=rowf, col=colf), nfold=nfold, method="block"), class="cvRadmixture")
}

## assign units of the given sizes to nf folds, largest first, each to the fold with the fewest items so far
## (ties at random), so that the folds are balanced
balanced_folds <- function(sz, nf){
    ord = order(-sz, stats::runif(length(sz))); uf = integer(length(sz)); cnt = numeric(nf)
    for(h in ord){ f = which(cnt == min(cnt)); f = if(length(f) > 1) sample(f, 1) else f; uf[h] = f; cnt[f] = cnt[f] + sz[h] }
    uf
}

## folds of individuals: at random, or whole groups (e.g. families)
cv_rowfolds <- function(n, nf, groups=NULL){
    if(is.null(groups)) return(sample(rep_len(seq_len(nf), n)))
    if(length(groups) != n) stop("'groups' must have one value per individual")
    if(anyNA(groups)) stop("'groups' must not contain NA")
    g = match(groups, unique(groups)); ng = max(g)
    if(ng < nf) stop("fewer groups than folds of individuals")
    balanced_folds(tabulate(g, ng), nf)[g]
}

## folds of SNPs: whole genomic segments (default), segments of snp.block consecutive SNPs, or single SNPs at random
cv_colfolds <- function(m, nf, snp.block=NULL, map=NULL, seg.bp=5e6){
    if(is.null(snp.block) && !is.null(map)){
        if(NROW(map) != m) stop("'map' must have one row per SNP")
        chr = as.character(map[[1]]); bp = as.numeric(map[[2]])
        if(anyNA(bp) || !is.finite(seg.bp) || seg.bp <= 0) stop("invalid 'map' positions or 'seg.bp'")
        seg = match(paste(chr, floor(bp/seg.bp)), unique(paste(chr, floor(bp/seg.bp))))
    } else {
        if(is.null(snp.block)) snp.block = 100L
        snp.block = check_count(snp.block, "snp.block")
        if(snp.block == 1L) return(sample(rep_len(seq_len(nf), m)))
        seg = ceiling(seq_len(m)/snp.block)
    }
    ns = max(seg)
    if(ns < nf) stop("fewer SNP segments than folds of SNPs; use shorter segments")
    balanced_folds(tabulate(seg, ns), nf)[seg]
}

## masked-block cross-validation: for each block G[I, J], mask it, fit to all other genotypes, predict the block
cv_blockfit <- function(G, K, nfold, rowf, colf, fitbest, trace){
    blocks = array(NA_real_, c(length(K), nfold), dimnames=list(K=K, row=seq_len(nfold[1]), col=seq_len(nfold[2])))
    dev = sse = nobs = numeric(length(K))
    for(r in seq_len(nfold[1])) for(cc in seq_len(nfold[2])){
        I = which(rowf==r); J = which(colf==cc)
        Gm = cv_mask_block(G, I, J)
        for(a in seq_along(K)){
            fit = fitbest(Gm, K[a])
            d = .Call(C_cv_block_dev, G, as.integer(I), as.integer(J), fit$Q[I, , drop=FALSE], fit$P[, J, drop=FALSE])
            blocks[a, r, cc] = d[1]/d[2]
            dev[a] = dev[a] + d[1]; nobs[a] = nobs[a] + d[2]; sse[a] = sse[a] + d[3]
            if(trace) message(sprintf("block (%d, %d), K=%d: mean deviance %.5f", r, cc, K[a], blocks[a, r, cc]))
        }
        rm(Gm)
    }
    nb = prod(nfold)
    cvtab = data.frame(K=K, deviance=dev/nobs, se=apply(blocks, 1, stats::sd)/sqrt(nb), mse=sse/nobs)
    best = which.min(cvtab$deviance)
    k1se = min(cvtab$K[cvtab$deviance <= cvtab$deviance[best] + cvtab$se[best]])
    structure(list(cv=cvtab, K.best=cvtab$K[best], K.1se=k1se, blocks=blocks,
                   folds=list(row=rowf, col=colf), nfold=nfold, method="blockfit"), class="cvRadmixture")
}

## copy of G with the block G[I, J] set to missing
cv_mask_block <- function(G, I, J){
    if(!inherits(G, "packedG")){ G[I, J] = NA_real_; return(G) }
    rows = logical(G$n); rows[I] = TRUE
    cols = logical(G$m); cols[J] = TRUE
    j0 = cumsum(c(0L, G$snp.count))
    snp = lapply(seq_along(G$snp), function(c){
        cl = cols[j0[c] + seq_len(G$snp.count[c])]
        if(any(cl)) .Call(C_cv_mask_rect, G$snp[[c]], G$bits, G$n, rows, cl) else G$snp[[c]] })
    new_packedG(snp, G$snp.count, G$bits, G$n, G$m, G$chunk.bytes, ids=G$ids, snps=G$snps)
}

## entry-wise cross-validation: mask one fold of genotypes at a time, fit to the rest, predict the masked ones
cv_entry <- function(G, K, nfold, fitbest, trace){
    nf = as.integer(nfold[1])
    if(length(nfold)>1) warning("method = 'entry' uses a single number of folds; using nfold = ", nf)
    if(is.na(nf) || nf<2) stop("nfold must be at least 2")
    seed = sample.int(.Machine$integer.max, 1)
    blocks = matrix(NA_real_, length(K), nf, dimnames=list(K=K, fold=seq_len(nf)))
    dev = sse = nobs = numeric(length(K))
    for(f in seq_len(nf)){
        Gm = cv_mask(G, nf, f, seed)
        for(a in seq_along(K)){
            fit = fitbest(Gm, K[a])
            d = .Call(C_cv_entry_dev, G, fit$Q, fit$P, nf, f, seed)
            blocks[a, f] = d[1]/d[2]
            dev[a] = dev[a] + d[1]; nobs[a] = nobs[a] + d[2]; sse[a] = sse[a] + d[3]
            if(trace) message(sprintf("fold %d/%d, K=%d: mean deviance %.5f", f, nf, K[a], blocks[a, f]))
        }
        rm(Gm)
    }
    cvtab = data.frame(K=K, deviance=dev/nobs, se=apply(blocks, 1, stats::sd)/sqrt(nf), mse=sse/nobs)
    best = which.min(cvtab$deviance)
    k1se = min(cvtab$K[cvtab$deviance <= cvtab$deviance[best] + cvtab$se[best]])
    structure(list(cv=cvtab, K.best=cvtab$K[best], K.1se=k1se, blocks=blocks,
                   folds=list(seed=seed), nfold=nf, method="entry"), class="cvRadmixture")
}

## copy of G with the genotypes of fold f (out of nf, assigned by a hash with the given seed) set to missing
cv_mask <- function(G, nf, f, seed){
    if(!inherits(G, "packedG")) return(.Call(C_cv_mask_dense, G, as.integer(nf), as.integer(f), as.integer(seed)))
    j0 = cumsum(c(1L, G$snp.count))[seq_along(G$snp)]
    snp = lapply(seq_along(G$snp), function(c) .Call(C_cv_mask_chunk, G$snp[[c]], G$bits, G$n, as.integer(j0[c]),
                                                    G$snp.count[c], as.integer(nf), as.integer(f), as.integer(seed)))
    new_packedG(snp, G$snp.count, G$bits, G$n, G$m, G$chunk.bytes, ids=G$ids, snps=G$snps)
}

#' @export
print.cvRadmixture <- function(x, ...){
    if(identical(x$method, "entry"))
        cat(sprintf("Cross-validation of K: %d random folds of genotypes\n", x$nfold))
    else if(identical(x$method, "blockfit"))
        cat(sprintf("Masked-block cross-validation of K: %d folds of individuals x %d folds of SNPs\n", x$nfold[1], x$nfold[2]))
    else
        cat(sprintf("Bi-cross-validation of K: %d folds of individuals x %d folds of SNPs\n", x$nfold[1], x$nfold[2]))
    print(x$cv, digits=5, row.names=FALSE)
    cat(sprintf("Smallest deviance at K = %d; smallest K within one SE: K = %d\n", x$K.best, x$K.1se))
    invisible(x)
}

#' @export
plot.cvRadmixture <- function(x, ...){
    d = x$cv
    graphics::plot(d$K, d$deviance, type="b", pch=19, xlab="K (number of ancestral populations)",
                   ylab="Mean held-out deviance per genotype", ylim=range(c(d$deviance-d$se, d$deviance+d$se)), ...)
    graphics::arrows(d$K, d$deviance-d$se, d$K, d$deviance+d$se, angle=90, code=3, length=0.04)
    invisible(x)
}
