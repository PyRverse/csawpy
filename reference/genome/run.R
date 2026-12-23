# The csaw workflow from BAM files to regions on a whole genome.
# Usage: Rscript --vanilla reference/genome/run.R NAME BAM_DIR OUT_DIR
# Run it from the repository root. See README.md. compare.py reads the results.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3)
suppressPackageStartupMessages({
    library(csaw); library(GenomicRanges); library(edgeR); library(jsonlite)
})
versions <- vapply(c("csaw", "edgeR", "limma", "metapod", "GenomicRanges", "Rsamtools"),
    function(x) as.character(packageVersion(x)), "")
stopifnot(getRversion() == "4.6.1", versions[["csaw"]] %in% c("1.46.0", "1.48.0"))
set <- fromJSON("reference/genome/datasets.json", simplifyVector=FALSE)[[args[1]]]
dir <- args[2]; out <- args[3]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
for (f in names(set$sha256))
    stopifnot(as.character(openssl::sha256(file(file.path(dir, f), raw=TRUE))) == set$sha256[[f]])

save <- function(x, name) {
    con <- file(file.path(out, name), "wb"); on.exit(close(con))
    writeBin(if (is.double(x)) as.double(x) else as.integer(x), con, endian="little")
}
save_ranges <- function(r, name) {
    save(as.integer(seqnames(r)), paste0(name, ".chrom"))
    save(start(r) - 1L, paste0(name, ".start")); save(end(r), paste0(name, ".end"))
    writeLines(seqlevels(r), file.path(out, paste0(name, ".levels")))
}
peak <- function() {
    line <- grep("VmHWM", readLines("/proc/self/status"), value=TRUE)
    round(as.numeric(gsub("[^0-9]", "", line)) / 1024)
}
seconds <- list(); base <- peak()
timed <- function(name, value) {
    time <- system.time(value <- force(value))
    seconds[[name]] <<- list(cpu=round(sum(time[1:2]), 1), elapsed=round(time[[3]], 1))
    value
}

p <- set$param
options <- list(minq=p$minq, dedup=isTRUE(p$dedup), restrict=unlist(p$restrict))
if (!is.null(p$pe)) options <- c(options, pe=p$pe, max.frag=p$max_frag)
if (!is.null(p$discard)) {
    x <- read.table(file.path(dir, p$discard), sep="\t")
    options$discard <- GRanges(x[[1]], IRanges(x[[2]] + 1L, x[[3]]))
}
param <- do.call(readParam, options)
bams <- file.path(dir, unlist(set$files))
design <- do.call(cbind, lapply(set$design, unlist))
contrast <- unlist(set$contrast)

data <- timed("windows", do.call(windowCounts, c(list(bams, param=param), set$windows)))
bins <- timed("bins", windowCounts(bams, bin=TRUE, width=set$bins, param=param))
stat <- timed("filter", filterWindowsGlobal(data, bins))
keep <- stat$filter > log2(3)
normalize <- function(kept, bins)
    if (set$normalize == "tmm") normFactors(bins, se.out=kept) else normOffsets(kept)
kept <- timed("normalize", normalize(data[keep, ], bins))
test <- function(kept, design) {
    y <- estimateDisp(asDGEList(kept), design)
    fit <- glmQLFit(y, design, robust=TRUE)
    table <- glmQLFTest(fit, contrast=contrast)$table
    attr(table, "common") <- y$common.dispersion
    table
}
table <- timed("test", test(kept, design))
merged <- timed("regions", mergeResults(kept, table, tol=set$merge$gap,
    merge.args=list(max.width=set$merge$max_width)))
workflow_peak <- peak()

save_ranges(rowRanges(data), "windows"); save(assay(data), "windows.counts")
save_ranges(rowRanges(bins), "bins"); save(assay(bins), "bins.counts")
save(data$totals, "totals"); save(stat$filter, "filter"); save(which(keep) - 1L, "kept")
save(if (set$normalize == "tmm") kept$norm.factors else as.vector(assay(kept, "offset")), "scaling")
for (x in c("logFC", "logCPM", "F", "PValue")) save(table[[x]], paste0("tests.", x))
save_ranges(merged$regions, "regions")
save(metadata(merged)$ids, "regions.ids")
for (kind in c("combined", "best")) for (x in names(merged[[kind]])) {
    value <- merged[[kind]][[x]]
    if (is.character(value)) value <- match(value, c("none", "down", "up", "mixed"))
    save(value, paste(kind, x, sep="."))
}

# How far R's own results move when the samples are listed in another order.
n <- length(bams)
orders <- list(reversed=n:1, rotated=c(2:n, 1), odd_even=c(seq(1, n, 2), seq(2, n, 2)))
calls <- function(p) p.adjust(p, "BH") <= 0.05
apart <- function(a, b) max(abs(a / b - 1)[pmin(a, b) > 1e-10])
reordered <- lapply(orders, function(i) {
    x <- normalize(data[keep, i], bins[, i])
    t <- test(x, design[i, , drop=FALSE])
    m <- mergeResults(x, t, tol=set$merge$gap, merge.args=list(max.width=set$merge$max_width))
    q <- m$combined$PValue; q0 <- merged$combined$PValue
    list(window_p_relative=apart(t$PValue, table$PValue), region_p_relative=apart(q, q0),
        window_calls_changed=sum(calls(t$PValue) != calls(table$PValue)),
        region_calls_changed=sum(calls(q) != calls(q0)))
})
write_json(list(R=R.version$version.string, packages=as.list(versions),
    common_dispersion=attr(table, "common"), seconds=seconds, start_mb=base,
    peak_mb=workflow_peak, reordered=reordered),
    file.path(out, "run.json"), auto_unbox=TRUE, digits=NA, pretty=TRUE)
cat(nrow(data), sum(keep), length(merged$regions), sum(calls(table$PValue)),
    sum(calls(merged$combined$PValue)), "\n")
