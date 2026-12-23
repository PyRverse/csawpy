# filterWindowsGlobal of csaw for counts from the synthetic BAM files.
# Usage: Rscript --vanilla reference/filter/generate.R
suppressPackageStartupMessages({
    library(csaw); library(GenomicRanges); library(jsonlite); library(edgeR)
})
stopifnot(packageVersion("csaw") == "1.46.0", packageVersion("edgeR") == "4.10.7")
single <- file.path("reference/bam", c("single-a.bam", "single-b.bam"))
paired <- file.path("reference/bam", c("paired-a.bam", "paired-b.bam"))
regions <- GRanges(c("chr10", "chr2", "chr1"), IRanges(c(1, 100, 150), c(1200, 400, 200)))
windows <- list(
    wide=list(width=150, ext=110),
    unextended=list(width=100, spacing=33, ext=NA, filter=4),
    final=list(width=100, ext=list(c(80, 151), 100), filter=4),
    mixed=list(width=100, ext=list(c(NA, 151), NA), filter=4),
    shift=list(width=100, shift=22, filter=0),
    # 60 windows at each chromosome end are cut short, each to another width.
    fine=list(width=300, spacing=5, filter=0))
bins <- list(
    bin=list(width=700, bin=TRUE), all=list(width=700, bin=TRUE, filter=0),
    small=list(width=20, bin=TRUE))
cases <- list()
add <- function(x, y, pe, w, b) {
    stat <- if (is.null(y)) filterWindowsGlobal(x) else filterWindowsGlobal(x, y)
    r <- rowRanges(x)
    back <- if (is.null(y)) stat$abundances - stat$filter else stat$back.abundances
    cases[[length(cases) + 1]] <<- list(
        pe=pe, windows=w, bins=b, chrom=as.character(seqnames(r)), start=start(r) - 1L,
        end=end(r), abundance=stat$abundances, background=back, filter=stat$filter)
}
for (pe in c("none", "both")) {
    files <- if (pe == "none") single else paired
    param <- readParam(pe=pe)
    count <- function(options) do.call(windowCounts, c(list(files, param=param), options))
    background <- lapply(bins, count)
    for (w in names(windows)) {
        data <- count(windows[[w]])
        for (b in names(bins)) add(data, background[[b]], pe, w, b)
        add(data, NULL, pe, w, NA)
    }
    add(regionCounts(files, regions, param=param), background$bin, pe, "regions", "bin")
}
output <- gzfile("reference/filter/expected.json.gz", "wb")
writeLines(toJSON(
    list(R=R.version$version.string, csaw="1.46.0", edgeR="4.10.7", cases=cases),
    auto_unbox=TRUE, digits=NA), output)
close(output)
cat(length(cases), "cases\n")
