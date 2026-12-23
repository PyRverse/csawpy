# csaw results for large BAM files that are not in the repository.
# Usage: Rscript --vanilla large.R CONFIG.json OUT_DIR
# See README.md. compare_large.py reads the results.
suppressPackageStartupMessages({library(csaw); library(GenomicRanges); library(jsonlite)})
stopifnot(as.character(packageVersion("csaw")) %in% c("1.46.0", "1.48.0"))
args <- commandArgs(trailingOnly=TRUE)
config <- fromJSON(args[1], simplifyVector=FALSE)
out <- args[2]
dir.create(out, showWarnings=FALSE, recursive=TRUE)
intervals <- function(path) {
    x <- read.table(path, sep="\t")
    GRanges(x[[1]], IRanges(x[[2]] + 1L, x[[3]]))
}
peak <- function() as.numeric(gsub("[^0-9]", "", grep("VmHWM", readLines("/proc/self/status"), value=TRUE)))/1024
save <- function(x, name, field) {
    con <- file(file.path(out, paste0(name, ".", field)), "wb")
    writeBin(as.integer(x), con); close(con)
}
only <- if (length(args) > 2) args[3] else names(config$cases)
for (name in only) {
    case <- config$cases[[name]]
    p <- list(pe=case$pe, minq=if (is.null(case$minq)) NA else case$minq, dedup=isTRUE(case$dedup))
    if (!is.null(case$max_frag)) p$max.frag <- case$max_frag
    if (!is.null(case$restrict)) p$restrict <- unlist(case$restrict)
    if (!is.null(case$discard)) p$discard <- intervals(case$discard)
    param <- do.call(readParam, p)
    files <- unlist(config$files[unlist(case$files)])
    if (case$call == "sizes") {
        time <- system.time(x <- getPESizes(files, param))
        save(sort(as.integer(x$sizes)), name, "sizes"); save(x$diagnostics, name, "diagnostics")
        rows <- length(x$sizes)
    } else {
        w <- list(files, param=param)
        for (key in c("width", "spacing", "shift", "ext", "filter", "bin"))
            if (!is.null(case[[key]])) w[[key]] <- case[[key]]
        if (!is.null(case$final_ext)) w$ext <- list(rep(w$ext, length(files)), case$final_ext)
        time <- system.time(x <- if (case$call == "windows") do.call(windowCounts, w) else
            regionCounts(files, intervals(case$regions), ext=w$ext, param=param))
        r <- rowRanges(x)
        save(assay(x), name, "counts"); save(start(r) - 1L, name, "start"); save(end(r), name, "end")
        save(as.integer(seqnames(r)), name, "chrom"); writeLines(seqlevels(r), file.path(out, paste0(name, ".levels")))
        save(c(x$totals, x$ext, x$rlen), name, "columns")
        rows <- nrow(x)
    }
    record <- list(csaw=as.character(packageVersion("csaw")), rows=rows, cpu_seconds=round(sum(time[1:2]), 1), elapsed_seconds=round(time[[3]], 1), peak_mb=round(peak()))
    write_json(record, file.path(out, paste0(name, ".run.json")), auto_unbox=TRUE)
    cat(name, unlist(record), "\n")
}
