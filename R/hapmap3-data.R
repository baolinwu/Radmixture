#' Hapmap3 data used for illustration of ancestry inference based on the Admixture model
#'
#' Data are constructed from the Phase 3 of the HapMap Project. Selected individuals include:
#' (1) MEX: Mexican ancestry sampled in Los Angeles (n=50),
#' (2) ASW: African ancestry  sampled in the American Southwest (n=49),
#' (3) CEU: Utah residents with ancestry from Northern and Western Europe (n=112); and
#' (4) YRI: Yoruba in Ibadan, Nigeria (n=113).
#' A subset of the 1,440,616 available markers were chosen according to two criteria: (1) to minimize background linkage disequilibrium, adjacent markers must be no closer than 200 kb apart,
#' and (2) no more than 5% of the genotypes must be missing.
#' Based on the genotypes for these markers for the unrelated individuals from the CEU, YRI, MEX, and ASW samples, a data set of 13,928 markers typed on 324 individuals was selected. Genotypes 
#' are coded as the number of copies of allele A2 in the original PLINK files; the 11,894 missing genotypes (0.26%) are coded as \code{NA}. 
#' Rows and columns are named by individual and SNP identifiers.
#'
#' @format A data list hapmap3 with two components
#' \describe{
#'   \item{Y}{ population indicators: 1,2,3,4 for (CEU, ASW, MEX, YRI)  }
#'   \item{G}{ 324x13928 matrix of genotypes (0/1/2, \code{NA} = missing) }
#' }
#'
#' @references
#' B. Wu (2026) Radmixture: an R package for fast, memory-efficient admixture estimation and bi-cross-validation to select the number of ancestral populations. tech rep.
#' 
#' Ko S, Chu BB, Peterson D, Okenwa C, Papp JC, Alexander DH, et al. (2023) Unsupervised discovery of ancestry-informative markers and genetic admixture proportions in biobank-scale datasets. Am J Hum Genet. 2023 Feb 2;110(2):314–25. 
#' 
#' D.H. Alexander, J. Novembre, and K. Lange (2009) Fast model-based estimation of ancestry in unrelated individuals. Genome Research, 19:1655-1664.
#'
#' H. Zhou, D.H. Alexander, and K. Lange (2011) A quasi-Newton method for accelerating the convergence of iterative optimization algorithms. Statistics and Computing, 21:261-273.
#'
#' @source \url{https://dalexander.github.io/admixture/download.html}. The original PLINK files are included in the package
#' (\code{system.file("extdata", "hapmap3.bed", package="Radmixture")}) and can be read with \code{\link{read_bed}}.
#' 
#' @examples
#' data(hapmap3); G = hapmap3$G; Y = hapmap3$Y
#' \donttest{
#' ## several random starts; keep the fit with the largest log likelihood
#' fits = lapply(1:5, function(s){ set.seed(s); Radmixture(G, K=4, maxit=500, rtol=1e-8, nstart=5) })
#' sapply(fits, function(f) tail(f$llk, 1))
#' h1 = fits[[which.max(sapply(fits, function(f) tail(f$llk, 1)))]]
#' apply(h1$Q, 2, range)
#' table(h1$Cs, Y)
#' barplot(t(h1$Q), col=rainbow(4), xlab="Individuals", ylab="Ancestry proportions (Q)",
#'         border=NA, ylim=c(-0.08,1))
#' yn = c(0, cumsum(table(Y)[c(2,1,3,4)]))
#' for(i in 1:4) lines(c(yn[i]+1,yn[i+1])*1.2, c(-0.02,-0.02)+i*0.002, lwd=2, col=1)
#' text(1.2*(yn[-5]/2+yn[-1]/2),-0.04+1:4*0.002, c('ASW', 'CEU', 'MEX', 'YRI'), col=1)
#' pairs(h1$Q, col=Y, pch=Y)
#' }
"hapmap3"


