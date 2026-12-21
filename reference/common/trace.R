# Trace the edgeR 4.10.7 common-dispersion search and its effect on window tests.
# Usage: Rscript --vanilla reference/common/trace.R NFYA_R_DIR NEW_OUTPUT_DIR
# NFYA_R_DIR is the output of reference/nfya/generate.R. Keep the output outside
# the repository because it holds derived NF-YA counts.
suppressPackageStartupMessages({library(edgeR); library(csaw); library(jsonlite)})
stopifnot(getRversion() == "4.6.1", packageVersion("csaw") == "1.46.0",
          packageVersion("edgeR") == "4.10.7", packageVersion("limma") == "3.68.4")
args <- commandArgs(TRUE)
stopifnot(length(args) == 2, !file.exists(args[2]), dir.create(args[2]))

# The search of dispCoxReid(subset=NULL, min.row.sum=5) with every evaluation kept.
search <- function(y, design, offset, tol) {
    used <- y[rowSums(y) >= 5, , drop=FALSE]
    path <- list()
    objective <- function(par) {
        value <- sum(adjustedProfileLik(par^4, used, design, offset))
        path[[length(path) + 1]] <<- c(par, value)
        value
    }
    out <- optimize(objective, interval=c(0, 4)^0.25, maximum=TRUE, tol=tol)
    list(dispersion=out$maximum^4, path=do.call(rbind, path))
}
# Same calls as reference/nfya/generate.R at a given dispersion.
tests <- function(y, design, offset, contrast, dispersion) {
    fit <- glmQLFit(y, design=design, dispersion=dispersion, offset=offset, legacy=TRUE,
                    abundance.trend=FALSE, robust=FALSE, prior.count=0)
    test <- glmQLFTest(fit, contrast=contrast, poisson.bound=TRUE)
    data.frame(F=test$table$F, PValue=test$table$PValue,
               FDR=p.adjust(test$table$PValue, "BH"), deviance=fit$deviance,
               ql_posterior=fit$s2.post, prior_variance=fit$s2.prior,
               prior_df=fit$df.prior, df_residual=fit$df.residual.zeros,
               df_total=test$df.total)
}
trace <- function(name, y, design, lib, factors, contrast) {
    notes <- character()
    result <- withCallingHandlers({
        offset <- log(lib * factors)
        ordinary <- dispCoxReid(y, design=design, offset=offset, subset=NULL)
        default <- search(y, design, offset, 1e-5)
        # The observer must follow the ordinary search exactly.
        stopifnot(identical(default$dispersion, ordinary))
        tight <- search(y, design, offset, 1e-9)
        # Windows with no counts in one of the two groups have an infinite effect.
        boundary <- rowSums(y[, design[, 2] == 0]) == 0 | rowSums(y[, design[, 2] == 1]) == 0
        interior <- search(y[!boundary, , drop=FALSE], design, offset, 1e-5)
        part <- function(rows, pars) sapply(pars, function(p) {
            if (!any(rows)) return(0)
            sum(adjustedProfileLik(p^4, y[rows, , drop=FALSE], design, offset))
        })
        grid <- ordinary^0.25 + seq(-3e-5, 3e-5, by=2e-6)
        list(name=name, counts=y, design=design, library_sizes=lib, norm_factors=factors,
             contrast=contrast, offset=offset, used=sum(rowSums(y) >= 5),
             default=default, tight=tight, interior=interior, boundary=I(which(boundary)),
             grid=grid, boundary_on_grid=part(boundary, grid),
             interior_on_path=part(!boundary, default$path[, 1]),
             boundary_on_path=part(boundary, default$path[, 1]),
             at_default=tests(y, design, offset, contrast, ordinary),
             at_tight=tests(y, design, offset, contrast, tight$dispersion))
    }, warning=function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    result$warnings <- as.list(unique(notes))
    write_json(result, file.path(args[2], paste0(name, ".json")), digits=I(17),
               auto_unbox=TRUE, dataframe="columns", matrix="rowmajor")
}

windows <- read.csv(file.path(args[1], "windows.csv"), check.names=FALSE)
record <- read_json(file.path(args[1], "provenance.json"), simplifyVector=TRUE)
group <- c(0, 0, 1, 1)
trace("nfya", as.matrix(windows[record$samples]), cbind(1, group),
      record$library_sizes, record$norm_factors, c(0, 1))


# The committed estimated-dispersion fixture.
fixture <- read_json("reference/estimated-input.json", simplifyVector=TRUE)
trace("fixture", fixture$counts, fixture$design, fixture$library_sizes,
      rep(1, length(fixture$library_sizes)), fixture$contrast)

# Synthetic controls, fixed before any fit: 500 windows, four libraries, true
# dispersion 0.05, and a fourfold change in every tenth window.
for (seed in 97301:97320) {
    set.seed(seed)
    lib <- c(3, 3.2, 4, 4.8) * 1e5
    mean <- outer(exp(rnorm(500, log(15), .6)), lib / mean(lib))
    mean[seq(10, 500, 10), 3:4] <- 4 * mean[seq(10, 500, 10), 3:4]
    y <- matrix(rnbinom(2000, mu=mean, size=20), 500)
    trace(seed, y, cbind(1, group), lib, rep(1, 4), c(0, 1))
}
