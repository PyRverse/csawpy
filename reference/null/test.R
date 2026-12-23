# Test the data sets saved by simulate.py. See README.md.
# Usage: Rscript --vanilla reference/null/test.R SAVE_DIR
suppressPackageStartupMessages({library(csaw); library(edgeR); library(jsonlite)})
stopifnot(getRversion() == "4.6.1", packageVersion("csaw") == "1.46.0",
          packageVersion("edgeR") == "4.10.7", packageVersion("limma") == "3.68.4")
dir <- commandArgs(trailingOnly=TRUE)[1]
save <- function(p, path) {
    con <- file(path, "wb"); writeBin(p, con, endian="little"); close(con)
}
for (path in list.files(dir, "[.]windows[.]csv$", full.names=TRUE)) {
    stem <- sub("[.]windows[.]csv$", "", path)
    d <- read.csv(path)
    y <- as.matrix(d[, -(1:3)])
    totals <- fromJSON(paste0(stem, ".json"))
    bins <- paste0(stem, ".bins.csv")
    # csaw's normFactors calls calcNormFactors like this.
    factors <- if (!file.exists(bins)) rep(1, ncol(y)) else
        calcNormFactors(as.matrix(read.csv(bins)), lib.size=totals, doWeighting=FALSE)
    design <- cbind(1, rep(0:1, each=ncol(y) / 2))
    ids <- mergeWindows(GRanges(d$chrom, IRanges(d$start + 1, d$end)), tol=100, max.width=5000)$ids
    finish <- function(fit, method, ...) {
        table <- glmQLFTest(fit, coef=2, ...)$table
        save(c(table$PValue, combineTests(ids, table)$PValue), paste0(stem, ".", method, ".R"))
    }
    x <- estimateDisp(DGEList(y, lib.size=totals, norm.factors=factors), design)
    finish(glmQLFit(x, design, robust=TRUE), "ql")
    if (!file.exists(paste0(stem, ".legacy.python"))) next
    offset <- log(totals * factors)
    phi <- dispCoxReid(y, design=design, offset=offset, subset=NULL)
    finish(glmQLFit(y, design=design, dispersion=phi, offset=offset, legacy=TRUE, robust=FALSE,
                    abundance.trend=FALSE, prior.count=0), "legacy", poisson.bound=TRUE)
}
