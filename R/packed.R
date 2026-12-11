#' Compact storage of genotypes: 2-bit hard calls and 1-byte dosages
#'
#' \code{pack_genotypes()} stores hard-called genotypes (0, 1, 2 or \code{NA}) in 2 bits each (PLINK .bed
#' coding); \code{pack_dosages()} stores imputed dosages (values in \eqn{[0,2]} or \code{NA}) in 1 byte each,
#' as \code{round(127*dosage)}, so that 0, 1 and 2 are exact and any other dosage is rounded by at most
#' 1/254 (about 0.004). Both return a \code{packedG} object, which \code{\link{Radmixture}} and
#' \code{\link{Qadmixture}} accept in place of a numeric genotype matrix.
#'
#' A numeric matrix needs 8 bytes per genotype, plus a transposed copy made during fitting. A
#' \code{packedG} object stores the genotypes twice, once SNP by SNP and once individual by individual, so
#' that both kinds of update read contiguous memory: 0.5 bytes per genotype in total for 2-bit storage
#' (32 times less than a numeric matrix and its transposed copy) and 2 bytes for 1-byte storage (8 times
#' less). Genotypes are decoded one SNP or one individual at a time, so 2-bit storage gives exactly the same
#' estimates as the numeric matrix, and 1-byte storage gives exactly the same estimates as the numeric
#' matrix of the rounded dosages.
#'
#' Each copy is split into chunks of at most \code{chunk.mb} megabytes holding whole SNPs (or whole
#' individuals), so large data never need a single huge memory allocation. \code{G} can also be a list of
#' matrices with the same individuals (rows), each holding a block of SNPs, or a function that returns the
#' next block each time it is called and \code{NULL} when there are no more. Blocks are packed one at a
#' time, so with a function (e.g. one that reads the next 10,000 SNPs from an imputation file) only one
#' block is ever held as a numeric matrix.
#'
#' @param G numeric matrix (individuals x SNPs); a list of such matrices holding consecutive blocks of
#'   SNPs for the same individuals; or a function with no arguments returning the next block, or \code{NULL}
#'   after the last one
#' @param chunk.mb maximum size of one chunk in megabytes (at most 2047); defaults to
#'   \code{getOption("Radmixture.chunk.mb", 1024)}
#' @return an object of class \code{packedG}, with \code{dim()}, \code{print()}, \code{as.matrix()} and
#'   \code{[} (subsetting of individuals and SNPs) methods
#' @seealso \code{\link{read_bed}}
#' @references
#' B. Wu (2026) Radmixture: an R package for fast, memory-efficient admixture estimation and bi-cross-validation to select the number of ancestral populations. tech rep.
#' 
#' @examples
#' data(hapmap3)
#' pg = pack_genotypes(hapmap3$G)      # 2-bit hard calls
#' pg
#' identical(as.matrix(pg), hapmap3$G)
#' ## imputed dosages in 1 byte each
#' set.seed(1); D = matrix(round(runif(200*500, 0, 2), 3), 200, 500)
#' pd = pack_dosages(D)
#' pd
#' max(abs(as.matrix(pd) - D))         # rounding error, at most 1/254
#' ## packing block by block, e.g. while reading from a file
#' pb = pack_dosages(list(D[, 1:200], D[, 201:500]))
#' identical(as.matrix(pb), as.matrix(pd))
#' ## ... or from a function returning one block per call (NULL when done)
#' starts = seq(1, 500, by=100)
#' nextblock = local({ b = 0; function(){ b <<- b + 1
#'   if(b > length(starts)) return(NULL); D[, starts[b] + 0:99] } })
#' identical(as.matrix(pack_dosages(nextblock)), as.matrix(pd))
#' @name packedG
NULL

#' @rdname packedG
#' @export
pack_genotypes <- function(G, chunk.mb=getOption("Radmixture.chunk.mb", 1024)){
    if(inherits(G, "packedG")) { if(G$bits==2) return(G); stop("G is already packed as 1-byte dosages") }
    pack_blocks(G, 2L, chunk.mb)
}

#' @rdname packedG
#' @export
pack_dosages <- function(G, chunk.mb=getOption("Radmixture.chunk.mb", 1024)){
    if(inherits(G, "packedG")) { if(G$bits==8) return(G); stop("G is already packed as 2-bit hard calls") }
    pack_blocks(G, 8L, chunk.mb)
}

#' Read PLINK binary genotype files into 2-bit storage
#'
#' Reads a PLINK binary fileset (\code{.bed}, \code{.bim}, \code{.fam}) directly into a \code{packedG}
#' object, without creating a numeric genotype matrix. The \code{.bed} file is read chunk by chunk and its
#' genotype codes are used as they are, so the memory needed is about 0.5 bytes per genotype.
#'
#' Genotypes are coded as the number of copies of allele A2 (the sixth column of the \code{.bim} file);
#' missing genotypes are \code{NA}. Only SNP-major \code{.bed} files (the PLINK default) are supported.
#'
#' @param file name of the \code{.bed} file, or the common prefix of the three files
#' @param chunk.mb maximum size of one chunk in megabytes (at most 2047); defaults to
#'   \code{getOption("Radmixture.chunk.mb", 1024)}
#' @return a \code{packedG} object (see \code{\link{pack_genotypes}}) with additional components
#'   \code{fam} and \code{bim} (data frames with the contents of the \code{.fam} and \code{.bim} files)
#' @examples
#' bed = system.file("extdata", "hapmap3.bed", package="Radmixture")
#' pg = read_bed(bed)
#' pg
#' head(pg$bim)
#' \donttest{
#' fits = lapply(1:3, function(s){ set.seed(s); Radmixture(pg, K=3, rtol=1e-8, nstart=5) })
#' fit = fits[[which.max(sapply(fits, function(f) tail(f$llk, 1)))]]
#' data(hapmap3)   # same individuals, in the same order; Y = population labels
#' table(pop=c("CEU","ASW","MEX","YRI")[hapmap3$Y], comp=fit$Cs)
#' }
#' @export
read_bed <- function(file, chunk.mb=getOption("Radmixture.chunk.mb", 1024)){
    prefix = sub("\\.(bed|bim|fam)$", "", file)
    files = paste0(prefix, c(".bed", ".bim", ".fam"))
    ok = file.exists(files)
    if(!all(ok)) stop("file(s) not found: ", paste(files[!ok], collapse=", "))
    fam = utils::read.table(files[3], header=FALSE, colClasses="character",
                            col.names=c("FID","IID","PID","MID","SEX","PHENO"))
    bim = utils::read.table(files[2], header=FALSE, colClasses=c("character","character","numeric","numeric","character","character"),
                            col.names=c("CHR","SNP","CM","BP","A1","A2"))
    n = nrow(fam); m = nrow(bim); nbs = (n + 3) %/% 4; cb = chunk_bytes(chunk.mb)
    expected = 3 + as.double(nbs)*m
    if(file.size(files[1]) < expected) stop(files[1], " is truncated: expected ", format(expected, scientific=FALSE), " bytes, found ", file.size(files[1]))
    if(file.size(files[1]) > expected) warning(files[1], " is longer than expected from the .bim/.fam files")
    con = file(files[1], "rb"); on.exit(close(con))
    magic = readBin(con, "raw", 3)
    if(length(magic)<3 || !identical(magic[1:2], as.raw(c(0x6c, 0x1b)))) stop(files[1], " is not a PLINK .bed file")
    if(magic[3]!=as.raw(0x01)) stop("only SNP-major .bed files are supported")
    spc = chunk_units(cb, nbs, m)
    j0 = seq(1L, m, by=spc); cnt = as.integer(pmin(spc, m - j0 + 1L))
    snp = lapply(cnt, function(k){
        r = readBin(con, "raw", n=nbs*k)
        if(length(r)!=nbs*k) stop(files[1], " is truncated")
        r })
    new_packedG(snp, cnt, 2L, n, m, cb, ids=fam$IID, snps=bim$SNP, fam=fam, bim=bim)
}

## ---- internal utility functions ----

chunk_bytes <- function(chunk.mb){
    chunk.mb = as.numeric(chunk.mb)
    if(length(chunk.mb)!=1 || is.na(chunk.mb) || chunk.mb<=0 || chunk.mb>2047) stop("chunk.mb must be a number in (0, 2047]")
    floor(chunk.mb*2^20)
}

## number of units (SNPs or individuals) of 'unit' bytes per chunk of at most 'cb' bytes (at least 1)
chunk_units <- function(cb, unit, total){
    if(unit > 2^31-1) stop("a single SNP or individual needs more than 2^31 bytes; too many individuals or SNPs")
    as.integer(max(1, min(total, floor(cb/unit))))
}

bytes_per <- function(bits, k) if(bits==2L) (k + 3) %/% 4 else k

## pack a matrix, or a list of SNP blocks (matrices with the same rows), into chunks of whole SNPs
pack_blocks <- function(G, bits, chunk.mb){
    if(is.matrix(G) || is.data.frame(G)) G = list(G)
    if(is.function(G)) nextblock = G
    else if(is.list(G) && length(G)) nextblock = local({ b = 0L; function(){ b <<- b + 1L
        if(b > length(G)) return(NULL); Gb = G[[b]]; G[b] <<- list(NULL); Gb } })
    else stop("G must be a numeric matrix, a list of numeric matrices or a function returning blocks")
    n = NULL; ids = NULL; snps = character(0); snp = list(); cnt = integer(0); cb = chunk_bytes(chunk.mb)
    while(!is.null(Gb <- nextblock())){
        if(is.data.frame(Gb)) Gb = as.matrix(Gb)
        if(!is.matrix(Gb) || !(is.numeric(Gb) || is.logical(Gb))) stop("each block of G must be a numeric matrix")
        if(!is.double(Gb)) storage.mode(Gb) = "double"
        if(is.null(n)) { n = nrow(Gb); ids = rownames(Gb) }
        if(nrow(Gb)!=n) stop("all blocks of G must have the same number of rows (individuals)")
        mb = ncol(Gb); if(mb<1) next
        spc = chunk_units(cb, bytes_per(bits, n), mb)
        for(j in seq(1L, mb, by=spc)){
            k = as.integer(min(spc, mb - j + 1L))
            snp[[length(snp)+1L]] = .Call(C_pack_cols, Gb, bits, as.integer(j), k)
            cnt = c(cnt, k)
        }
        snps = c(snps, if(is.null(colnames(Gb))) rep(NA_character_, mb) else colnames(Gb))
        rm(Gb)
    }
    m = sum(cnt)
    if(is.null(n) || m<1) stop("G has no SNPs")
    if(all(is.na(snps))) snps = NULL
    new_packedG(snp, cnt, bits, n, m, cb, ids=ids, snps=snps)
}

## build a packedG object from SNP-major chunks; the individual-major chunks are derived from them
new_packedG <- function(snp, cnt, bits, n, m, cb, ids=NULL, snps=NULL, fam=NULL, bim=NULL){
    n = as.integer(n); m = as.integer(m); bits = as.integer(bits)
    obj = list(bits=bits, n=n, m=m, snp=snp, snp.count=as.integer(cnt))
    ipc = chunk_units(cb, bytes_per(bits, m), n)
    ind = lapply(seq(1L, n, by=ipc), function(i) .Call(C_make_ind_block, obj, as.integer(i), as.integer(min(ipc, n - i + 1L))))
    structure(list(bits=bits, n=n, m=m, snp=snp, snp.count=as.integer(cnt), ind=ind, ipc=ipc, chunk.bytes=cb,
                   ids=ids, snps=snps, fam=fam, bim=bim), class="packedG")
}

#' @export
dim.packedG <- function(x) c(x$n, x$m)

#' @export
print.packedG <- function(x, ...){
    mb = (sum(lengths(x$snp)) + sum(lengths(x$ind)))/2^20
    what = if(x$bits==2) "2-bit hard calls" else "1-byte dosages"
    cat(sprintf("packedG: %d individuals x %d SNPs, %s in %d + %d chunks (%.1f MB; a numeric matrix would need %.1f MB)\n",
                x$n, x$m, what, length(x$snp), length(x$ind), mb, 8*as.double(x$n)*x$m/2^20))
    invisible(x)
}

#' @export
as.matrix.packedG <- function(x, ...){
    G = .Call(C_unpack_packed, x)
    if(!is.null(x$ids) || !is.null(x$snps)) dimnames(G) = list(x$ids, x$snps)
    G
}

#' @export
`[.packedG` <- function(x, i, j, ...){
    idx = function(k, len, nms){
        if(is.null(k)) return(seq_len(len))
        if(is.logical(k)) return(which(rep_len(k, len)))
        if(is.character(k)) { r = match(k, nms); if(anyNA(r)) stop("unknown names in subscript"); return(r) }
        k = as.integer(k)
        if(any(k<0)) return(seq_len(len)[k])
        if(any(k<1 | k>len)) stop("subscript out of bounds")
        k
    }
    rows = if(missing(i)) seq_len(x$n) else idx(i, x$n, x$ids)
    cols = if(missing(j)) seq_len(x$m) else idx(j, x$m, x$snps)
    if(!length(rows) || !length(cols)) stop("a packedG object must have at least one individual and one SNP")
    cb = x$chunk.bytes
    spc = chunk_units(cb, bytes_per(x$bits, length(rows)), length(cols))
    blocks = split(cols, ceiling(seq_along(cols)/spc))
    snp = lapply(blocks, function(cl) .Call(C_subset_codes, x, as.integer(rows), as.integer(cl)))
    new_packedG(unname(snp), unname(lengths(blocks)), x$bits, length(rows), length(cols), cb,
                ids=x$ids[rows], snps=x$snps[cols],
                fam=if(is.null(x$fam)) NULL else x$fam[rows,,drop=FALSE],
                bim=if(is.null(x$bim)) NULL else x$bim[cols,,drop=FALSE])
}
