# edgeR's results for counts with a dispersion below 1e-4. See README.md.
# Usage: Rscript --vanilla reference/deviance/generate.R OUTPUT_DIR
# Run it once with edgeR 4.10.7 and once with edgeR 5.0.1, chosen by R_LIBS.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1, getRversion() == "4.6.1")
suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
version <- as.character(packageVersion("edgeR"))
stopifnot(version %in% c("4.10.7", "5.0.1"))
covariate <- c(0.1, 0.9, -0.4, 1.3, 0.2, -1.1, 0.6, 0.5)
dispersion <- 5e-5

run <- function(n, mean, design) {
  scale <- round(runif(2 * n, 0.5, 2), 4)
  mu <- outer(rexp(300, 1 / mean), scale)
  mu[1:30, design[, 2] == 1] <- 5 * mu[1:30, design[, 2] == 1]
  y <- matrix(rnbinom(length(mu), mu=mu, size=1 / dispersion), 300)
  d <- DGEList(y, lib.size=1e6 * scale)
  test <- function(...) glmQLFTest(glmQLFit(..., robust=FALSE), coef=2)$table
  given <- test(d, design, dispersion=dispersion)
  d <- estimateDisp(d, design)
  estimated <- test(d, design)
  list(counts=y, design=unname(design), library_sizes=1e6 * scale,
       p_given=given$PValue, logFC_given=given$logFC, p_estimated=estimated$PValue,
       trend=d$trended.dispersion)
}
set.seed(20261223)
groups <- cbind(1, rep(0:1, each=3))
blocked <- cbind(1, rep(0:1, each=4), covariate)
out <- list(edgeR=version, limma=as.character(packageVersion("limma")),
            dispersion=dispersion, groups=run(3, 3000, groups),
            covariate=run(4, 3000, blocked), high=run(4, 20000, blocked))
con <- gzfile(file.path(args[1], paste0("edgeR-", version, ".json.gz")), "w")
write_json(out, con, auto_unbox=TRUE, digits=I(17))
close(con)
