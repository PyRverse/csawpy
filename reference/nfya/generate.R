# NF-YA chr19 R reference for docs/nfya-protocol.md. Fits the frozen model.
# Usage: Rscript --vanilla reference/nfya/generate.R BAM_DIR OUTPUT_DIR
# BAM_DIR holds the four BAMs and indexes listed in reference/nfya/sha256.txt.
# Outputs are derived data. Write them outside the repository.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2)
bamdir <- args[1]; outdir <- args[2]
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)
suppressPackageStartupMessages({
  library(csaw); library(edgeR); library(GenomicRanges); library(jsonlite)
})
pkgs <- c("csaw", "edgeR", "limma", "metapod", "Rsamtools", "GenomicRanges",
          "SummarizedExperiment", "openssl", "jsonlite")
versions <- vapply(pkgs, function(p) as.character(packageVersion(p)), "")
stopifnot(getRversion() == "4.6.1", versions[["csaw"]] == "1.46.0",
          versions[["edgeR"]] == "4.10.7", versions[["limma"]] == "3.68.4")

samples <- c("SRR074398", "SRR074399", "SRR074417", "SRR074418")
expected_totals <- c(318901L, 302174L, 406345L, 481115L)
length19 <- 61431566L
manifest <- read.table("reference/nfya/sha256.txt", col.names=c("sha256", "file"))
# raw=TRUE stops R from decompressing BGZF while hashing.
digest <- function(path) as.character(openssl::sha256(file(path, raw=TRUE)))
inputs <- vapply(manifest$file, function(f) digest(file.path(bamdir, f)), "")
stopifnot(identical(unname(inputs), manifest$sha256))
bams <- file.path(bamdir, paste0(samples, ".bam"))

captured <- character(); messages <- character()
note <- function(w) {
  captured <<- c(captured, conditionMessage(w))
  invokeRestart("muffleWarning")
}
say <- function(m) {
  messages <<- c(messages, trimws(conditionMessage(m)))
  invokeRestart("muffleMessage")
}
run <- function(expr) withCallingHandlers(expr, warning=note, message=say)

# Every nondefault and relevant default setting is written out.
param <- readParam(pe="none", minq=20, dedup=TRUE, restrict="chr19",
                   discard=GRanges(), forward=NA, max.frag=500)
count <- function(width, spacing) {
  data <- run(windowCounts(bams, spacing=spacing, width=width, ext=110, shift=0,
                           filter=0, bin=FALSE, param=param))
  colnames(data) <- samples
  stopifnot(identical(as.integer(data$totals), expected_totals),
            all(seqnames(rowRanges(data)) == "chr19"),
            seqlengths(rowRanges(data))[["chr19"]] == length19)
  # csaw keeps truncated windows at the chromosome end. Drop them.
  short <- width(rowRanges(data)) < width
  stopifnot(all(end(rowRanges(data))[short] == length19))
  list(data=data[!short], dropped=sum(short))
}
win <- count(150L, 50L)
bin <- count(10000L, 10000L)
stopifnot(win$dropped == 3L, bin$dropped == 1L, nrow(win$data) == 1228629L,
          nrow(bin$data) == 6143L)
lib <- win$data$totals
ranges <- function(data) {
  r <- rowRanges(data)
  data.frame(id=sprintf("chr19:%d-%d", start(r) - 1L, end(r)),
             chrom=as.character(seqnames(r)), start=start(r) - 1L, end=end(r))
}
y_all <- assay(win$data)
y_bin <- assay(bin$data)

# Protocol filter: >= 20 CPM in at least two libraries, not csaw's filter=10.
keep <- rowSums(t(t(y_all) / lib) * 1e6 >= 20) >= 2
stopifnot(sum(keep) == 2111L)
y <- y_all[keep, , drop=FALSE]
features <- ranges(win$data)[keep, ]

factors <- run(calcNormFactors(y_bin, lib.size=lib, method="TMM", refColumn=NULL,
                               logratioTrim=0.3, sumTrim=0.05, doWeighting=TRUE,
                               Acutoff=-1e10))
# csaw's wrapper must agree once weighting is enabled (its default is FALSE).
csaw_factors <- run(normFactors(bin$data, weighted=TRUE, se.out=FALSE))
csaw_difference <- max(abs(unname(factors) / unname(csaw_factors) - 1))
stopifnot(csaw_difference < 1e-14)
offset <- log(lib * factors)
neuron <- c(0, 0, 1, 1)
design <- cbind(intercept=1, neuron=neuron)
dispersion <- run(dispCoxReid(y, design=design, offset=offset, weights=NULL,
                              AveLogCPM=NULL, interval=c(0, 4), tol=1e-5,
                              min.row.sum=5, subset=NULL))
fit <- run(glmQLFit(y, design=design, dispersion=dispersion, offset=offset,
                    lib.size=NULL, weights=NULL, legacy=TRUE,
                    abundance.trend=FALSE, robust=FALSE, prior.count=0))
test <- run(glmQLFTest(fit, coef=NULL, contrast=c(0, 1), poisson.bound=TRUE))
tab <- test$table
windows <- data.frame(features, y, logFC=tab$logFC, logCPM=tab$logCPM, F=tab$F,
                      PValue=tab$PValue, FDR=p.adjust(tab$PValue, method="BH"),
                      deviance=fit$deviance, ql_posterior=fit$s2.post,
                      prior_df=fit$df.prior, prior_variance=fit$s2.prior,
                      df_residual=fit$df.residual.zeros, df_total=test$df.total,
                      check.names=FALSE)

merged <- run(mergeWindows(rowRanges(win$data)[keep], tol=100, ignore.strand=TRUE,
                           max.width=NULL))
windows$region <- merged$ids
combined <- run(combineTests(merged$ids, tab, weights=NULL, pval.col="PValue",
                             fc.col="logFC"))
r <- merged$regions
regions <- data.frame(id=seq_along(r), chrom=as.character(seqnames(r)),
                      start=start(r) - 1L, end=end(r),
                      num_tests=combined$num.tests, PValue=combined$PValue,
                      FDR=combined$FDR)
stopifnot(identical(as.integer(rownames(combined)), regions$id))

write_csv <- function(d, name) {
  path <- file.path(outdir, name)
  doubles <- vapply(d, is.double, TRUE)
  d[doubles] <- lapply(d[doubles], function(x) sprintf("%.17g", x))
  write.csv(d, path, row.names=FALSE, quote=FALSE)
  digest(path)
}
all_counts <- data.frame(ranges(win$data), y_all, check.names=FALSE)
bin_counts <- data.frame(ranges(bin$data), y_bin, check.names=FALSE)
outputs <- c(all_windows.csv=write_csv(all_counts, "all_windows.csv"),
             bins.csv=write_csv(bin_counts, "bins.csv"),
             windows.csv=write_csv(windows, "windows.csv"),
             regions.csv=write_csv(regions, "regions.csv"))
record <- list(
  R=R.version.string, packages=as.list(versions),
  inputs=as.list(inputs), outputs=as.list(outputs),
  rerun="Rscript --vanilla reference/nfya/generate.R BAM_DIR OUTPUT_DIR",
  samples=samples, group=c("ESC", "ESC", "TN", "TN"), library_sizes=lib,
  calls=list(
    readParam="readParam(pe='none', minq=20, dedup=TRUE, restrict='chr19', discard=GRanges(), forward=NA, max.frag=500)",
    windows="windowCounts(bams, spacing=50, width=150, ext=110, shift=0, filter=0, bin=FALSE, param=param)",
    bins="windowCounts(bams, spacing=10000, width=10000, ext=110, shift=0, filter=0, bin=FALSE, param=param)",
    filter="rowSums(CPM >= 20) >= 2 using windowCounts totals",
    tmm="calcNormFactors(bins, lib.size=totals, method='TMM', refColumn=NULL, logratioTrim=0.3, sumTrim=0.05, doWeighting=TRUE, Acutoff=-1e10)",
    dispersion="dispCoxReid(y, design, offset=log(totals*factors), weights=NULL, interval=c(0,4), tol=1e-5, min.row.sum=5, subset=NULL)",
    fit="glmQLFit(y, design, dispersion=common, offset=log(totals*factors), legacy=TRUE, abundance.trend=FALSE, robust=FALSE, prior.count=0)",
    test="glmQLFTest(fit, contrast=c(0,1), poisson.bound=TRUE); BH over retained windows",
    merge="mergeWindows(retained, tol=100, ignore.strand=TRUE, max.width=NULL)",
    combine="combineTests(ids, table, weights=NULL, pval.col='PValue', fc.col='logFC')"),
  dropped_truncated=list(windows=win$dropped, bins=bin$dropped),
  windows_total=nrow(win$data), bins_total=nrow(bin$data), retained=sum(keep),
  norm_factors=unname(factors), csaw_normFactors=unname(csaw_factors),
  csaw_normFactors_max_relative_difference=csaw_difference,
  common_dispersion=dispersion,
  prior_df=unique(fit$df.prior), prior_variance=unique(fit$s2.prior),
  failed_fits=if (is.null(fit$failed)) 0L else sum(fit$failed),
  regions=nrow(regions), window_fdr_0_05=sum(windows$FDR < 0.05),
  region_fdr_0_05=sum(regions$FDR < 0.05), warnings=as.list(unique(captured)),
  messages=as.list(unique(messages)))
write_json(record, file.path(outdir, "provenance.json"), pretty=TRUE,
           auto_unbox=TRUE, digits=I(17))
cat(sprintf("factors %s dispersion %.10g windows %d regions %d calls %d/%d\n",
            paste(signif(factors, 8), collapse=" "), dispersion, nrow(windows),
            nrow(regions), record$window_fdr_0_05, record$region_fdr_0_05))
cat("warnings:", length(captured), "\n")
