# Test the windows kept by run.R with the edgeR and limma of this library path.
# Usage: Rscript --vanilla reference/genome/versions.R NAME R_DIR OUT.json
# R_DIR holds results of run.R with the reference versions. Loading another edgeR or
# limma is up to R_LIBS. See README.md.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3)
suppressPackageStartupMessages({library(limma); library(edgeR); library(jsonlite)})
set <- fromJSON("reference/genome/datasets.json", simplifyVector=FALSE)[[args[1]]]
read <- function(name, what="integer") {
    path <- file.path(args[2], name)
    readBin(path, what, file.size(path) / if (what == "integer") 4 else 8, endian="little")
}
n <- length(set$files)
kept <- read("kept") + 1L
counts <- matrix(read("windows.counts"), ncol=n)[kept, ]
design <- do.call(cbind, lapply(set$design, unlist))
scaling <- read("scaling", "double")
y <- DGEList(counts, lib.size=read("totals"))
if (set$normalize == "tmm") y$samples$norm.factors <- scaling else y$offset <- matrix(scaling, ncol=n)
reference <- read("tests.PValue", "double")
ids <- read("regions.ids")
suppressPackageStartupMessages(library(csaw))
y <- estimateDisp(y, design)
out <- list(edgeR=as.character(packageVersion("edgeR")), limma=as.character(packageVersion("limma")),
    common_dispersion=y$common.dispersion)
for (robust in c(TRUE, FALSE)) {
    fit <- glmQLFit(y, design, robust=robust)
    t <- glmQLFTest(fit, contrast=unlist(set$contrast))$table
    regions <- combineTests(ids, t)
    p <- t$PValue
    con <- file(sub("json$", if (robust) "robust" else "plain", args[3]), "wb")
    writeBin(c(p, regions$PValue), con, endian="little"); close(con)
    out[[if (robust) "robust" else "plain"]] <- list(
        average_ql_dispersion=fit$average.ql.dispersion,
        prior_df=as.numeric(quantile(fit$df.prior, c(0, .5, 1))),
        window_calls=sum(p.adjust(p, "BH") <= 0.05), region_calls=sum(regions$FDR <= 0.05))
}
write_json(out, args[3], auto_unbox=TRUE, digits=NA, pretty=TRUE)
