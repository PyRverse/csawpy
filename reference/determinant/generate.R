# Estimated dispersions with empty groups, for several designs (#17).
# Usage: Rscript --vanilla reference/determinant/generate.R NEW_DIR
# Writes NEW_DIR/<case>.json with window tests and NEW_DIR/expected.json, the
# committed fixture without them.
suppressPackageStartupMessages({library(edgeR); library(jsonlite)})
stopifnot(getRversion() == "4.6.1", packageVersion("edgeR") == "4.10.7",
          packageVersion("limma") == "3.68.4")
out <- commandArgs(TRUE)[1]
stopifnot(!is.na(out), !file.exists(out), dir.create(out))
group <- rep(0:1, each=4)
three <- rep(1:3, c(3, 3, 2))
designs <- list(
    two_groups=cbind(1, group), group_means=cbind(1 - group, group),
    three_groups=cbind(1, three == 2, three == 3),
    covariate=cbind(1, group, c(-1, 1, -2, 2, 1, -2, 2, -1)),
    batch=cbind(1, group, rep(0:1, 4)))
lib <- 1e6 * seq(.7, 1.4, by=.1)
fixture <- list()
for (name in names(designs)) for (seed in 98001:98004) {
    set.seed(seed)
    x <- matrix(as.double(designs[[name]]), 8)
    y <- matrix(rnbinom(2400, mu=outer(exp(rnorm(300, log(12), .7)), lib / 1e6), size=20), 300)
    # Empty the first group in six windows and the last group in four.
    y[1:6, if (name == "three_groups") 1:3 else 1:4] <- 0L
    y[7:10, if (name == "three_groups") 7:8 else 5:8] <- 0L
    offset <- log(lib)
    dispersion <- dispCoxReid(y, design=x, offset=offset, subset=NULL)
    grid <- dispersion^0.25 + seq(-3e-5, 3e-5, by=2e-6)
    empty <- sapply(grid, function(p) adjustedProfileLik(p^4, y[1:10, ], x, offset))
    scaled <- (grid - mean(grid)) / 1e-5
    jitter <- max(apply(empty, 1, function(v) max(abs(resid(lm(v ~ scaled + I(scaled^2)))))))
    contrast <- if (name == "group_means") c(-1, 1) else as.numeric(seq_len(ncol(x)) == 2)
    fit <- glmQLFit(y, design=x, dispersion=dispersion, offset=offset, legacy=TRUE,
                    abundance.trend=FALSE, robust=FALSE, prior.count=0)
    test <- glmQLFTest(fit, contrast=contrast, poisson.bound=TRUE)
    base <- list(case=name, seed=seed, design=x, library_sizes=lib, contrast=contrast,
                 counts=y, dispersion=dispersion, r_jitter=jitter)
    tests <- list(F=test$table$F, PValue=test$table$PValue,
                  FDR=p.adjust(test$table$PValue, "BH"), deviance=fit$deviance,
                  ql_posterior=fit$s2.post)
    write <- function(value, file) write_json(value, file.path(out, file), digits=I(17),
                                              auto_unbox=TRUE, matrix="rowmajor")
    write(c(base, list(tests=tests)), paste0(name, "-", seed, ".json"))
    fixture[[length(fixture) + 1]] <- base
}
write(fixture, "expected.json")
