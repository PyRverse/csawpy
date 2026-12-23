# R results for the current quasi-likelihood workflow. See README.md.
# Usage: Rscript --vanilla reference/quasi/generate.R OUTPUT_DIR
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1)
out <- args[1]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({
  library(csaw); library(edgeR); library(jsonlite)
})
stopifnot(getRversion() == "4.6.1", packageVersion("csaw") == "1.46.0",
          packageVersion("edgeR") == "4.10.7", packageVersion("limma") == "3.68.4",
          packageVersion("metapod") == "1.20.0")

# Ten digits keep the files small. Columns with a tighter limit are written with
# fifteen, named by "exact".
write_table <- function(d, name, exact=names(d)) {
  for (j in names(d)[vapply(d, is.double, TRUE)])
    d[[j]] <- sprintf(if (j %in% exact) "%.15g" else "%.10g", d[[j]])
  con <- gzfile(file.path(out, paste0(name, ".csv.gz")), "w", compression=9)
  write.csv(d, con, row.names=FALSE, quote=FALSE)
  close(con)
}
write_record <- function(x, name) {
  write_json(x, file.path(out, paste0(name, ".json")), auto_unbox=TRUE, digits=I(17),
             pretty=TRUE)
}

## Quasi-likelihood tests ----------------------------------------------------

cases <- list()
counts <- function(y) {
  y <- as.data.frame(y); names(y) <- paste0("y", seq_along(y)); y
}
# Fits one data set in R's default and robust modes and records what is compared.
run <- function(name, y, design, lib, coef=NULL, contrast=NULL, offset=NULL,
                more=FALSE) {
  colnames(design) <- paste0("b", seq_len(ncol(design)))
  d <- DGEList(y, lib.size=lib)
  if (!is.null(offset)) d$offset <- offset
  fitted <- estimateDisp(d, design)
  test <- function(d, ...) {
    fit <- glmQLFit(d, design, ...)
    res <- if (is.null(contrast)) glmQLFTest(fit, coef=coef) else
      glmQLFTest(fit, contrast=contrast)
    list(fit=fit, table=res$table)
  }
  robust <- test(fitted, robust=TRUE)
  tab <- robust$table
  logfc <- tab[, grep("^logFC", names(tab)), drop=FALSE]
  names(logfc) <- paste0("logFC", seq_along(logfc))
  res <- data.frame(counts(y))
  if (!is.null(offset)) {
    colnames(offset) <- paste0("o", seq_len(ncol(offset)))
    res <- data.frame(res, offset)
  }
  res <- data.frame(res, logCPM=fitted$AveLogCPM, trend=fitted$trended.dispersion,
                    logfc, p_robust=tab$PValue,
                    p_default=test(fitted, robust=FALSE)$table$PValue)
  if (more) {
    # Other settings: no abundance trend, and dispersions given by the user. The last
    # value is above edgeR's cap of 4.
    given <- rep_len(c(0.02, 0.1, 0.5, 1.5, 5), nrow(y))
    res$p_flat <- test(fitted, robust=TRUE, abundance.trend=FALSE)$table$PValue
    res$p_scalar <- test(d, robust=TRUE, dispersion=0.05)$table$PValue
    res$p_vector <- test(d, robust=TRUE, dispersion=given)$table$PValue
  }
  write_table(res, name, exact="logCPM")
  cases[[name]] <<- list(
    design=unname(design), library_sizes=lib, coef=coef, contrast=contrast,
    offsets=!is.null(offset), more=more, common=fitted$common.dispersion,
    ql=robust$fit$dispersion, average_ql=robust$fit$average.ql.dispersion)
  cat(sprintf("%-10s %5d x %2d calls %d robust, %d default\n", name, nrow(y), ncol(y),
              sum(p.adjust(res$p_robust, "BH") <= 0.05),
              sum(p.adjust(res$p_default, "BH") <= 0.05)))
}
# Counts with a fivefold change in the first tenth of the rows.
simulate <- function(n, group, mean, dispersion, scale) {
  mu <- outer(rexp(n, 1 / mean) + 0.05, scale)
  changed <- seq_len(n %/% 10)
  mu[changed, group > 0] <- 5 * mu[changed, group > 0]
  matrix(rnbinom(length(mu), mu=mu, size=1 / dispersion), n)
}
scales <- function(n) round(runif(n, 0.5, 2), 4)
seen <- function(y) y[rowSums(y) > 0, , drop=FALSE]
two <- function(k) cbind(1, rep(0:1, each=k))
covariate <- c(0.1, 0.9, -0.4, 1.3, 0.2, -1.1, 0.6, 0.5)

# Nine ordinary designs.
set.seed(20261223)
s <- scales(4)
run("low", seen(simulate(1500, two(2)[, 2], 3, 0.1, s)), two(2), 1e6 * s, coef=2)
s <- scales(6)
y <- simulate(1000, two(3)[, 2], 20, 0.1, s); y[1:100, 4:6] <- 0L
run("empty", seen(y), two(3), 1e6 * s, coef=2)
s <- scales(8)
y <- simulate(1000, two(4)[, 2], 20, 0.1, s); y[1:30, 5:8] <- 0L
run("batch", seen(y), cbind(two(4), rep(0:1, 4)), 1e6 * s, coef=2, more=TRUE)
s <- scales(8)
run("covariate", seen(simulate(1000, two(4)[, 2], 15, 0.2, s)),
    cbind(two(4), covariate), 1e6 * s, coef=2)
s <- scales(6)
y <- seen(simulate(800, two(3)[, 2], 30, 0.05, s))
o <- sweep(matrix(round(rnorm(length(y), 0, 0.3), 3), nrow(y)), 2, log(1e6 * s), "+")
run("offset", y, two(3), 1e6 * s, coef=2,
    offset=round(o - rowMeans(o) + mean(log(1e6 * s)), 6))
s <- scales(6)
y <- simulate(1000, two(3)[, 2], 20, 0.05, s)
y[cbind(500 + 1:20, sample(6, 20, TRUE))] <- 5000L
run("outlier", seen(y), two(3), 1e6 * s, coef=2)
s <- scales(6)
run("poisson", seen(simulate(1000, two(3)[, 2], 30, 1e-6, s)), two(3), 1e6 * s, coef=2)
s <- scales(4)
run("small", seen(simulate(60, two(2)[, 2], 40, 0.1, s)), two(2), 1e6 * s, coef=2)
s <- scales(6)
run("contrast", seen(simulate(1000, two(3)[, 2], 20, 0.1, s)),
    cbind(1 - two(3)[, 2], two(3)[, 2]), 1e6 * s, contrast=c(-1, 1))

# Five edge cases.
rows <- function(n, columns, dispersion) {
  mu <- rexp(n, 1 / 2)
  matrix(rnbinom(n * columns, mu=mu, size=1 / dispersion), n)
}
run("zerorows", rows(1000, 4, 0.1), two(2), rep(1e6, 4), coef=2)
run("overcap", rows(1000, 6, 6), two(3), rep(1e6, 6), coef=2)
y <- rows(1000, 8, 0.3); y[1:200, 5:8] <- 0L
run("covempty", y, cbind(two(4), covariate), rep(1e6, 8), coef=2)
run("paired", rows(1000, 4, 0.1) + matrix(rpois(4000, 20), 1000),
    cbind(two(2), c(0, 1, 0, 1)), c(1e6, 2e6, 1.5e6, 8e5), coef=2)
run("wide", matrix(rnbinom(300 * 60, mu=30, size=5), 300),
    cbind(1, rep(0:1, 30), rep(0:1, each=30), round(rnorm(60), 3)), rep(1e6, 60), coef=2)

# Several coefficients, a contrast matrix with batch, covariate and offsets, and too
# few windows for local smoothing.
g <- rep(0:2, each=4)
s <- scales(12)
y <- seen(simulate(1000, as.integer(g == 1), 12, 0.15, s)); y[1:80, g == 2] <- 0L
y <- seen(y)
o <- sweep(matrix(round(rnorm(length(y), 0, 0.3), 3), nrow(y)), 2, log(1e6 * s), "+")
run("anova", y, cbind(g == 0, g == 1, g == 2, rep(0:1, 6), round(rnorm(12), 3)) + 0,
    1e6 * s, contrast=cbind(c(-1, 1, 0, 0, 0), c(-1, 0, 1, 0, 0)),
    offset=round(o - rowMeans(o) + mean(log(1e6 * s)), 6))
run("coefs", y, cbind(1, g == 1, g == 2) + 0, 1e6 * s, coef=2:3)
run("four", simulate(4, two(3)[, 2], 60, 0.1, rep(1, 6)), two(3), rep(1e6, 6), coef=2)
write_record(cases, "cases")

## Normalisation and filtering -------------------------------------------------

set.seed(20261224)
se <- function(y, lib, start, width, spacing, length, ext=1L) {
  SummarizedExperiment(
    list(counts=y), colData=DataFrame(totals=lib),
    rowRanges=GRanges("chr1", IRanges(start, width=width), seqlengths=c(chr1=length)),
    metadata=list(spacing=spacing, final.ext=ext))
}
s <- c(0.8, 1.3, 1)
lib <- 1e6 * s
bin_y <- simulate(400, c(0, 0, 1), 40, 0.05, s)
bins <- function(length) se(bin_y, lib, (0:399) * 1000 + 1, 1000, 1000, length, 90L)
# Low counts give many tied abundances.
low <- rbind(simulate(700, c(0, 0, 1), 4, 0.1, s), simulate(300, c(0, 0, 1), 60, 0.1, s))
narrow <- se(low, lib, seq_len(1000), 50, 50, 4e5, 90L)
widths <- rep_len(c(20L, 35L, 60L, 100L, 180L), 1000)
few <- se(low, lib, seq_len(1000), widths, 50, 4e5, 90L)
widths <- rep_len(10L * 1:40, 1000)
many <- se(low, lib, seq_len(1000), widths, 50, 4e5, 90L)
window <- data.frame(counts(low))
for (case in list(list("narrow", narrow, 4e5), list("few", few, 4e5),
                  list("many", many, 4e5), list("most", narrow, 6e5),
                  list("half", narrow, 1e6))) {
  found <- filterWindowsGlobal(case[[2]], bins(case[[3]]))
  window[[paste0("filter_", case[[1]])]] <- found$filter
}
window$abundance <- found$abundances
window$filter_alone <- filterWindowsGlobal(narrow)$filter
tmm <- function(y, ...) unname(suppressMessages(normFactors(y, ..., se.out=FALSE)))
offsets <- function(name, ...) {
  o <- as.matrix(normOffsets(..., se.out=FALSE))
  for (j in 1:3) window[[paste0(name, j)]] <<- o[, j]
}
offsets("o", narrow)
offsets("span", narrow, span=0.6, iterations=2)
offsets("weighted", narrow, weights=rep_len(c(1, 2, 0.25), 1000))
# Trends from the last 600 windows, applied to all of them.
moved <- normOffsets(narrow[401:1000, ], se.out=narrow)
moved <- as.matrix(assay(moved, "offset"))
for (j in 1:3) window[[paste0("moved", j)]] <- moved[, j]
write_table(window, "windows")
write_table(counts(bin_y), "bins")
write_record(list(library_sizes=lib, tmm=tmm(bins(4e5)),
                  tmm_weighted=tmm(bins(4e5), weighted=TRUE),
                  tmm_low=tmm(narrow)), "normalization")

## Region tables -----------------------------------------------------------------

set.seed(20261225)
n <- 1500
chrom <- sample(c("chrA", "chrB", "chrC"), n, TRUE)
start <- sample(20000, n, TRUE)
width <- sample(c(1, 10, 50, 200), n, TRUE)
ranges <- GRanges(chrom, IRanges(start, width=width))
# Rounding makes ties among p-values and zeros among fold changes.
tab <- data.frame(logFC=round(rnorm(n), 1), logCPM=round(runif(n, 0, 5), 1),
                  PValue=pmin(1, round(runif(n)^3, 3) + 1e-5))
window <- data.frame(chrom=chrom, start=start - 1L, end=start + width - 1L, tab)
flat <- function(d) {
  d <- as.data.frame(d); names(d) <- gsub(".", "_", names(d), fixed=TRUE); d
}
for (limit in c(0, 150, 400)) {
  merged <- mergeResults(ranges, tab, tol=3L,
                         merge.args=if (limit) list(max.width=limit) else list())
  window[[paste0("id_", limit)]] <- metadata(merged)$ids
  r <- merged$regions
  high <- getBestTest(metadata(merged)$ids, tab, by.pval=FALSE)
  best <- flat(merged$best); names(best) <- paste0("best_", names(best))
  high <- flat(high); names(high) <- paste0("high_", names(high))
  write_table(data.frame(chrom=as.character(seqnames(r)), start=start(r) - 1L,
                         end=end(r), flat(merged$combined), best, high),
              paste0("regions_", limit))
}
tab2 <- data.frame(logFC.a=tab$logFC, logFC.b=rev(tab$logFC), PValue=tab$PValue)
window$logFC_b <- tab2$logFC.b
write_table(flat(combineTests(window$id_400, tab2)), "regions_two")
write_table(window, "region_windows")
