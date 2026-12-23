# How much edgeR's own p-values move when the samples or windows are listed in another
# order, which should not matter.
# Usage: Rscript --vanilla reference/quasi/reorder.R DIR
# DIR holds the output of generate.R. Adds reorder.json to it.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1)
suppressPackageStartupMessages({
  library(edgeR); library(jsonlite)
})
stopifnot(getRversion() == "4.6.1", packageVersion("edgeR") == "4.10.7",
          packageVersion("limma") == "3.68.4")
cases <- read_json(file.path(args[1], "cases.json"), simplifyVector=TRUE)
set.seed(20261226)
test <- function(y, design, lib, case, offset) {
  d <- DGEList(y, lib.size=lib)
  if (!is.null(offset)) d$offset <- offset
  fit <- glmQLFit(estimateDisp(d, design), design, robust=TRUE)
  res <- if (length(case$contrast) == 0) glmQLFTest(fit, coef=case$coef) else
    glmQLFTest(fit, contrast=case$contrast)
  list(p=res$table$PValue, ql=fit$dispersion)
}
# Largest relative change over 5 orders, among p-values above 1e-10, and the largest
# number of changed calls at FDR 0.05.
largest <- function(first, others) {
  p <- first$p; large <- p > 1e-10
  call <- function(p) p.adjust(p, "BH") <= 0.05
  list(p=max(vapply(others, function(o) max(abs(o$p / p - 1)[large], 0), 0)),
       ql_dispersion=max(vapply(others, function(o) abs(o$ql / first$ql - 1), 0)),
       calls=max(vapply(others, function(o) sum(call(o$p) != call(p)), 0L)))
}
found <- lapply(names(cases), function(name) {
  case <- cases[[name]]
  d <- read.csv(file.path(args[1], paste0(name, ".csv.gz")))
  pick <- function(prefix) {
    m <- as.matrix(d[, grep(paste0("^", prefix, "[0-9]+$"), names(d))])
    dimnames(m) <- NULL; m
  }
  y <- pick("y"); offset <- if (case$offsets) pick("o")
  design <- case$design; lib <- case$library_sizes
  first <- test(y, design, lib, case, offset)
  samples <- lapply(1:5, function(k) {
    i <- sample(ncol(y))
    test(y[, i], design[i, , drop=FALSE], lib[i], case, offset[, i])
  })
  windows <- lapply(1:5, function(k) {
    i <- sample(nrow(y))
    o <- test(y[i, ], design, lib, case, offset[i, ])
    o$p[i] <- o$p
    o
  })
  list(samples=largest(first, samples), windows=largest(first, windows))
})
names(found) <- names(cases)
write_json(found, file.path(args[1], "reorder.json"), auto_unbox=TRUE, digits=I(3),
           pretty=TRUE)
