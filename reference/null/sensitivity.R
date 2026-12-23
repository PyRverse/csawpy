# How much do edgeR's own p-values move without a real change of the input? See README.md.
# Usage: Rscript --vanilla reference/null/sensitivity.R SAVE_DIR COMPARISON.json OUT.json
# Runs the current method again for each data set of COMPARISON.json that missed a limit.
suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
stopifnot(getRversion() == "4.6.1", packageVersion("edgeR") == "4.10.7",
          packageVersion("limma") == "3.68.4")
args <- commandArgs(trailingOnly=TRUE)
missed <- fromJSON(args[2])$missed
out <- list()
for (name in unique(missed$data[missed$method == "ql"])) {
    stem <- file.path(args[1], name)
    y <- as.matrix(read.csv(paste0(stem, ".windows.csv"))[, -(1:3)])
    totals <- fromJSON(paste0(stem, ".json"))
    bins <- paste0(stem, ".bins.csv")
    factors <- if (!file.exists(bins)) rep(1, ncol(y)) else
        calcNormFactors(as.matrix(read.csv(bins)), lib.size=totals, doWeighting=FALSE)
    design <- cbind(1, rep(0:1, each=ncol(y) / 2))
    run <- function(samples=seq_len(ncol(y)), change=0) {
        X <- design[samples, ]
        x <- DGEList(y[, samples], lib.size=totals[samples], norm.factors=factors[samples])
        fit <- glmQLFit(estimateDisp(x, X), X, robust=TRUE)
        if (change != 0)
            fit <- glmQLFit(estimateDisp(x, X), X, robust=TRUE,
                            dispersion=fit$dispersion * (1 + change))
        list(fit=fit, p=glmQLFTest(fit, coef=2)$table$PValue)
    }
    first <- run()
    moved <- function(...) {
        p <- run(...)$p
        list(p_relative=max(abs(p / first$p - 1)),
             calls_changed=sum((p.adjust(p, "BH") <= 0.05) != (p.adjust(first$p, "BH") <= 0.05)))
    }
    n <- ncol(y)
    ours <- readBin(paste0(stem, ".ql.python"), "double", nrow(y), endian="little")
    changes <- c(-1e-10, -1e-11, -1e-12, 1e-12, 1e-11, 1e-10)
    variance <- first$fit$deviance.adj / first$fit$df.residual.adj
    out[[name]] <- list(
        python=max(abs(ours / first$p - 1)),
        samples_reordered=list(reversed=moved(n:1), rotated=moved(c(2:n, 1)),
                               odd_even=moved(c(seq(1, n, 2), seq(2, n, 2)))),
        dispersion_changed=setNames(lapply(changes, function(e) moved(change=e)),
                                    format(changes, scientific=TRUE, trim=TRUE)),
        smallest_quasi_dispersions=head(sort(variance), 3))
}
write(toJSON(out, digits=NA, auto_unbox=TRUE, pretty=2), args[3])
print(sapply(out, function(x) c(python=x$python,
    reordered=max(sapply(x$samples_reordered, `[[`, "p_relative")),
    dispersion=max(sapply(x$dispersion_changed, `[[`, "p_relative")))))
