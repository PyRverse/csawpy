# csaw results for the synthetic BAM files. R is not needed to run the tests.
# Usage: Rscript --vanilla reference/bam/generate.R [OTHER.json]
# The fixtures come from csaw 1.46.0. A second version can write to another file, which
# compare_versions.py compares with expected.json.
suppressPackageStartupMessages({
    library(csaw); library(GenomicRanges); library(Rsamtools); library(jsonlite)
})
other <- commandArgs(trailingOnly=TRUE)
fixtures <- length(other) == 0
version <- if (fixtures) c("1.46.0", "2.28.0") else c("1.48.0", "2.30.1")
stopifnot(packageVersion("csaw")==version[1], packageVersion("Rsamtools")==version[2])
output <- if (fixtures) "expected.json" else file.path(normalizePath(dirname(other)), basename(other))
setwd("reference/bam")
if (fixtures) {
    invisible(sortBam("paired-a.bam", "paired-htslib"))
    for (f in list.files(pattern="[.]bam$")) indexBam(f)
}

d <- read.csv("discard.csv")
discard <- GRanges(d$chrom, IRanges(d$start + 1, d$end))
params <- list(
    default=list(), quality=list(minq=10), dedup=list(dedup=TRUE),
    discard=list(discard=discard), restrict=list(restrict=c("chr1", "chr10")),
    all=list(minq=10, dedup=TRUE, discard=discard),
    forward=list(forward=TRUE), reverse=list(forward=FALSE),
    first=list(pe="first"), second=list(pe="second", minq=10, discard=discard),
    pairs=list(pe="both"), short=list(pe="both", max.frag=200),
    long=list(pe="both", max.frag=1e8),
    pairs_restrict=list(pe="both", restrict="chr10"),
    chr2=list(restrict="chr2"), chr10=list(restrict="chr10"),
    chr1_discard=list(restrict="chr1", discard=discard),
    pairs_all=list(pe="both", minq=10, dedup=TRUE, discard=discard, max.frag=400))
make <- function(name) do.call(readParam, params[[name]])
windows <- list(
    default=list(), wide=list(width=150, ext=110), all=list(width=10, filter=0),
    shift=list(width=100, shift=22, filter=0),
    # The first window is shifted off the chromosome.
    gap=list(width=20, spacing=60, shift=59, filter=0),
    unextended=list(width=100, spacing=33, ext=NA, filter=4),
    final=list(width=100, ext=list(c(80, 151), 100), filter=4),
    final_mixed=list(width=100, ext=list(c(NA, 151), 33), filter=4),
    bin=list(width=100, bin=TRUE), small_bin=list(width=7, bin=TRUE), large_bin=list(width=2000, bin=TRUE))
single <- c("single-a.bam", "single-b.bam")
paired <- c("paired-a.bam", "paired-b.bam")
r <- read.csv(text="chrom,start,end
chr10,0,1200
chr2,99,100
chr2,99,400
chr1,149,200
chr2,4989,5100
chr2,99,400")
regions <- GRanges(r$chrom, IRanges(r$start + 1, r$end))

columns <- function(x) list(library_sizes=I(x$totals), ext=I(x$ext), read_length=I(x$rlen))
cases <- list()
run <- function(files, p, w) {
    out <- do.call(windowCounts, c(list(bam.files=files, param=make(p)), windows[[w]]))
    ranges <- rowRanges(out)
    cases[[length(cases) + 1]] <<- c(
        list(files=I(files), param=p, windows=w,
             chrom=as.character(seqnames(ranges)), start=start(ranges) - 1L,
             end=end(ranges), counts=unname(assay(out))), columns(out))
}
run_regions <- function(files, p, w) {
    ext <- windows[[w]]$ext
    if (is.null(ext)) ext <- 100
    out <- regionCounts(files, regions, ext=ext, param=make(p))
    cases[[length(cases) + 1]] <<- c(
        list(files=I(files), param=p, regions=w, counts=unname(assay(out))), columns(out))
}
for (p in c("default", "quality", "dedup", "discard", "restrict", "all", "forward", "reverse"))
    run(single, p, "default")
for (w in setdiff(names(windows), c("default", "small_bin"))) { run(single, "all", w); run(paired, "pairs_all", w) }
for (p in c("default", "first", "second", "pairs", "short", "long", "pairs_restrict", "pairs_all"))
    run(paired, p, "default")
for (w in c("default", "unextended", "final", "final_mixed")) {
    run_regions(single, "all", w); run_regions(paired, "first", w)
    run_regions(paired, "pairs", w); run_regions(paired, "pairs_all", w)
}
for (p in c("default", "pairs", "pairs_all")) run("paired-htslib.bam", p, "default")
run(paired, "pairs_all", "small_bin")
for (p in c("chr2", "chr10", "chr1_discard")) run("edges.bam", p, "all")
sizes <- list()
for (f in c(paired, "paired-htslib.bam")) for (p in names(params)[startsWith(names(params), "pairs")]) {
    out <- getPESizes(f, make(p))
    sizes[[length(sizes) + 1]] <- list(file=f, param=p, sizes=sort(as.integer(out$sizes)),
        diagnostics=as.list(out$diagnostics))
}
packages <- c("csaw", "Rsamtools", "Rhtslib", "GenomicRanges")
write_json(list(
    R=as.character(getRversion()),
    packages=lapply(setNames(packages, packages), function(p) as.character(packageVersion(p))),
    regions=r, cases=cases, sizes=sizes), output,
    auto_unbox=TRUE, digits=NA, na="null", null="null")
cat(length(cases), "count calls,", length(sizes), "fragment length calls\n")
