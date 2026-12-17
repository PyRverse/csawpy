# Random BED windows with nesting, duplicates, unsorted input and negative tolerance.
suppressPackageStartupMessages({library(csaw); library(GenomicRanges); library(jsonlite)})
stopifnot(getRversion()=="4.6.1", packageVersion("csaw")=="1.46.0")
set.seed(20261216)
cases <- lapply(seq_len(150), function(k) {
    n <- sample(1:14, 1)
    w <- data.frame(chrom=sample(c("c2", "c1", "c10", "X"), n, replace=TRUE),
                    start=sample(0:59, n, replace=TRUE))
    w$end <- w$start + sample(1:29, n, replace=TRUE)
    tol <- sample(-8:7, 1)
    merged <- mergeWindows(GRanges(w$chrom, IRanges(w$start+1, w$end)), tol=tol)
    r <- merged$regions
    list(tol=tol, windows=w, ids=I(merged$ids),
         regions=data.frame(chrom=as.character(seqnames(r)), start=start(r)-1L, end=end(r)))
})
write_json(list(R=as.character(getRversion()), csaw=as.character(packageVersion("csaw")),
                cases=cases), "reference/boundary/random.json", auto_unbox=TRUE)
