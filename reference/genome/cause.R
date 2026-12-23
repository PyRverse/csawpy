# Check that two changes explain all differences between Bioconductor 3.23 and 3.24.
# Usage: Rscript --vanilla reference/genome/cause.R NAME R_DIR VERSIONS_DIR LIMMA4_FIT.R OUT.json
# Runs with the reference versions. R_DIR and VERSIONS_DIR are as in versions.py.
# LIMMA4_FIT.R is limma 4's function, written by a session that has limma 4:
#   dput(limma:::fitFDistUnequalDF1, "LIMMA4_FIT.R", control=NULL)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 5)
suppressPackageStartupMessages({library(limma); library(edgeR); library(jsonlite)})
stopifnot(packageVersion("edgeR") == "4.10.7", packageVersion("limma") == "3.68.4")
set <- fromJSON("reference/genome/datasets.json", simplifyVector=FALSE)[[args[1]]]
read <- function(name, what="integer") {
    path <- file.path(args[2], name)
    readBin(path, what, file.size(path) / if (what == "integer") 4 else 8, endian="little")
}
n <- length(set$files)
counts <- matrix(read("windows.counts"), ncol=n)[read("kept") + 1L, ]
design <- do.call(cbind, lapply(set$design, unlist))
scaling <- read("scaling", "double")
y <- DGEList(counts, lib.size=read("totals"))
if (set$normalize == "tmm") y$samples$norm.factors <- scaling else y$offset <- matrix(scaling, ncol=n)
y <- estimateDisp(y, design)
test <- function(...)
    glmQLFTest(glmQLFit(y, design, robust=TRUE, ...), contrast=unlist(set$contrast))$table$PValue

# edgeR 5 estimates the dispersion of the QL fit from all of the most abundant windows.
# edgeR 4 takes 10,000 to 14,999 of them if there are 20,000 or more.
before <- glmQLFit(y, design)
share <- chooseLowessSpan(nrow(y) * sqrt(before$df.residual[1]), small.n=20, min.span=0.02)
top <- order(before$AveLogCPM, decreasing=TRUE)[seq_len(ceiling(share * nrow(y)))]
offset <- getOffset(y)
if (is.matrix(offset)) offset <- offset[top, ]
all_top <- estimateGLMCommonDisp(counts[top, ], design, offset=offset, subset=NULL)

results <- list(old=test(), edgeR5=test(dispersion=all_top))
changed <- dget(args[4])
environment(changed) <- asNamespace("limma")
assignInNamespace("fitFDistUnequalDF1", changed, "limma")
results$limma4 <- test()
results$both <- test(dispersion=all_top)

checks <- lapply(names(results), function(version) {
    path <- file.path(args[3], paste0(args[1], "-", version, ".robust"))
    real <- readBin(path, "double", nrow(counts), endian="little")
    called <- function(p) p.adjust(p, "BH") <= 0.05
    list(largest_relative_difference=max(abs(results[[version]] / real - 1)),
        calls_that_differ=sum(called(results[[version]]) != called(real)))
})
names(checks) <- names(results)
out <- list(data=args[1], most_abundant_windows=length(top), dispersion_edgeR4=before$dispersion,
    dispersion_from_all_of_them=all_top, reproduced=checks)
write_json(out, args[5], auto_unbox=TRUE, digits=NA, pretty=TRUE)
