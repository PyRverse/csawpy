# R results for parts of edgeR that the other files do not reach. See README.md.
# Usage: Rscript --vanilla reference/quasi/branches.R OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1)
out <- args[1]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({
  library(edgeR); library(jsonlite)
})
stopifnot(getRversion() == "4.6.1", packageVersion("edgeR") == "4.10.7",
          packageVersion("limma") == "3.68.4")
two <- cbind(1, rep(0:1, each=3))
res <- list()

# From 20,000 rows, dispCoxReid uses a subset. The counts come from a formula, so that
# they need not be stored. See subset_counts in tests/test_quasi.py.
i <- 0:20999
y <- sapply(0:5, function(j) {
  (i * 7919 + j * 104729 + i * j * 31) %% (97 + i %% 101)
})
lib <- c(1, 1.2, 0.8, 1.1, 0.9, 1.3) * 1e6
res$subset <- list(library_sizes=lib, first=y[1:3, ], sum=sum(y),
                   dispersion=dispCoxReid(y, two, offset=log(lib)),
                   all_rows=dispCoxReid(y, two, offset=log(lib), subset=NULL))

# Large means, for the last piece of the deviance weights and the gamma deviance.
set.seed(20261227)
lib <- rep(1e8, 6)
for (mean in c(3e4, 3e6)) {
  y <- matrix(rnbinom(40 * 6, mu=mean * rexp(40) + 1, size=1), 40)
  d <- DGEList(y, lib.size=lib)
  fit <- glmQLFit(d, two, dispersion=1, robust=TRUE)
  tab <- glmQLFTest(fit, coef=2)$table
  res[[if (mean < 1e5) "high" else "gamma"]] <- list(
    counts=y, library_sizes=lib, dispersion=1, average_ql=fit$average.ql.dispersion,
    deviance=fit$deviance.adj, df=fit$df.residual.adj, logFC=tab$logFC, p=tab$PValue)
}

# A covariate and a high dispersion. edgeR stops some fits after 250 steps. Its C code
# then leaves the deviance unset, and R shows a value from another row. Such rows are
# found by computing the deviance again from the fitted means.
set.seed(20261227)
design <- cbind(two, c(0.1, 0.5, -0.3, 0.7, 0.2, -0.9))
y <- matrix(rnbinom(300 * 6, mu=500 * rexp(300) + 1, size=0.5), 300)
d <- DGEList(y, lib.size=lib)
ql <- glmQLFit(d, design, dispersion=2, robust=TRUE)
phi <- ql$dispersion / ql$average.ql.dispersion
fits <- lapply(list(design, design[, -2]), function(x) {
  fit <- glmFit(d, x, dispersion=phi)
  mean <- fit$fitted.values
  valid <- nbinomDeviance(y, mean, phi)
  stopped <- unname(which(abs(fit$deviance / valid - 1) > 1e-6))
  list(deviance=fit$deviance, stopped=I(stopped - 1L), at_mean=I(valid[stopped]))
})
res$capped <- list(counts=y, library_sizes=lib, design=design, dispersion=2,
                   average_ql=ql$average.ql.dispersion, full=fits[[1]], null=fits[[2]],
                   p=glmQLFTest(ql, coef=2)$table$PValue)
con <- gzfile(file.path(out, "branches.json.gz"), "w", compression=9)
write_json(res, con, digits=I(15), auto_unbox=TRUE)
close(con)
