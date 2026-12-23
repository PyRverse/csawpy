# R results for NF-YA chromosome 19 with the settings of the csaw guide's first example.
# Usage: Rscript --vanilla reference/quasi/nfya.R BAM_DIR OUTPUT_DIR
# BAM_DIR holds the files listed in reference/nfya/sha256.txt. Run it from the
# repository root after generate.R, whose OUTPUT_DIR it adds to.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2)
bamdir <- args[1]; out <- args[2]
suppressPackageStartupMessages({
  library(csaw); library(edgeR); library(jsonlite)
})
stopifnot(getRversion() == "4.6.1", packageVersion("csaw") == "1.46.0",
          packageVersion("edgeR") == "4.10.7", packageVersion("limma") == "3.68.4",
          packageVersion("metapod") == "1.20.0")
manifest <- read.table("reference/nfya/sha256.txt", col.names=c("sha256", "file"))
digest <- function(path) as.character(openssl::sha256(file(path, raw=TRUE)))
found <- vapply(file.path(bamdir, manifest$file), digest, "")
stopifnot(identical(unname(found), manifest$sha256))

# Digits as in generate.R.
write_table <- function(d, name, exact=names(d)) {
  for (j in names(d)[vapply(d, is.double, TRUE)])
    d[[j]] <- sprintf(if (j %in% exact) "%.15g" else "%.10g", d[[j]])
  con <- gzfile(file.path(out, paste0(name, ".csv.gz")), "w", compression=9)
  write.csv(d, con, row.names=FALSE, quote=FALSE)
  close(con)
}
named <- function(x, prefix) {
  x <- as.data.frame(x); names(x) <- paste0(prefix, seq_along(x)); x
}
flat <- function(d, prefix="") {
  d <- as.data.frame(d)
  names(d) <- paste0(prefix, gsub(".", "_", names(d), fixed=TRUE)); d
}

samples <- c("SRR074398", "SRR074399", "SRR074417", "SRR074418")
bams <- file.path(bamdir, paste0(samples, ".bam"))
param <- readParam(minq=20, restrict="chr19")
data <- windowCounts(bams, ext=110, width=10, param=param)
binned <- windowCounts(bams, bin=TRUE, width=10000, param=param)
stat <- filterWindowsGlobal(data, binned)
near <- stat$filter > log2(2.5)
keep <- stat$filter > log2(3)
write_table(data.frame(width=width(rowRanges(binned)), named(assay(binned), "y")),
            "nfya_bins")
write_table(data.frame(start=start(rowRanges(data)) - 1L, end=end(rowRanges(data)),
                       named(assay(data), "y"), abundance=stat$abundances,
                       filter=stat$filter)[near, ], "nfya_windows")

design <- cbind(1, c(0, 0, 1, 1))
kept <- data[keep, ]
offset <- normOffsets(kept, se.out=FALSE)
kept <- normFactors(binned, se.out=kept)
fit <- function(d, robust) {
  y <- estimateDisp(asDGEList(d), design)
  glmQLFTest(glmQLFit(y, design, robust=robust), coef=2)$table
}
robust <- fit(kept, TRUE)
plain <- fit(kept, FALSE)
trended <- kept; trended$norm.factors <- NULL; assay(trended, "offset") <- offset
trended <- fit(trended, TRUE)
merged <- mergeResults(kept, robust, tol=1000L)
narrow <- mergeWindows(kept, tol=1000L, max.width=5000L)
write_table(data.frame(robust[, c("logFC", "logCPM")], p_robust=robust$PValue,
                       p_default=plain$PValue, named(as.matrix(offset), "o"),
                       p_offset=trended$PValue, id=metadata(merged)$ids,
                       id_5000=narrow$ids), "nfya_tests",
            exact=c("logCPM", paste0("o", 1:4)))
r <- merged$regions
write_table(data.frame(start=start(r) - 1L, end=end(r), flat(merged$combined),
                       flat(merged$best, "best_")), "nfya_regions")
calls <- function(p) sum(p.adjust(p, "BH") <= 0.05)
write_json(list(
  library_sizes=data$totals, norm_factors=kept$norm.factors,
  bins_in_genome=ceiling(seqlengths(rowRanges(binned))[["chr19"]] / 10000),
  windows=nrow(data), kept=sum(keep), calls_robust=calls(robust$PValue),
  calls_default=calls(plain$PValue), calls_offset=calls(trended$PValue),
  regions=length(r), region_calls=sum(merged$combined$FDR <= 0.05),
  regions_5000=length(narrow$regions)), file.path(out, "nfya.json"),
  auto_unbox=TRUE, digits=I(17), pretty=TRUE)
cat(readLines(file.path(out, "nfya.json")), sep="\n")
