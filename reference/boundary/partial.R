# Trailing partial windows from csaw::windowCounts on short chromosomes.
# Single-end reads are written to a temporary BAM. R uses closed, one-based
# ranges; the JSON stores BED half-open coordinates.
suppressPackageStartupMessages({
  library(csaw); library(Rsamtools); library(GenomicRanges); library(jsonlite)
})
stopifnot(getRversion()=="4.6.1", packageVersion("csaw")=="1.46.0")
lengths <- c(chrA=1000L, chrB=260L, chrC=100L)
width <- 150L; spacing <- 50L; ext <- 110L
reads <- data.frame(
  sample=c(rep("s1", 6), rep("s2", 6)),
  chrom=c("chrA","chrA","chrA","chrB","chrB","chrC",
          "chrA","chrA","chrB","chrB","chrB","chrC"),
  pos=c(1L, 420L, 971L, 200L, 231L, 10L, 61L, 900L, 101L, 180L, 240L, 71L),
  reverse=c(FALSE, TRUE, FALSE, FALSE, TRUE, TRUE,
            TRUE, TRUE, FALSE, TRUE, FALSE, FALSE),
  cigar=c("30M", "12M3D18M", "30M", "2S28M", "30M", "30M",
          "30M", "30M", "30M", "20M5N10M", "30M", "30M"))
header <- c("@HD\tVN:1.6\tSO:coordinate",
            sprintf("@SQ\tSN:%s\tLN:%d", names(lengths), lengths))
dir <- tempfile(); dir.create(dir)
bams <- vapply(c("s1", "s2"), function(s) {
  r <- reads[reads$sample==s, ]
  body <- sprintf("%s_%d\t%d\t%s\t%d\t60\t%s\t*\t0\t0\t*\t*", s, seq_len(nrow(r)),
                  ifelse(r$reverse, 16L, 0L), r$chrom, r$pos, r$cigar)
  sam <- file.path(dir, paste0(s, ".sam"))
  writeLines(c(header, body), sam)
  asBam(sam, file.path(dir, s), overwrite=TRUE, indexDestination=TRUE)
}, "")
param <- readParam(pe="none", minq=NA, dedup=FALSE, restrict=NULL, discard=GRanges())
data <- windowCounts(bams, width=width, spacing=spacing, ext=ext, shift=0,
                     filter=0, bin=FALSE, param=param)
ranges <- rowRanges(data)

# Extended fragments: forward reads from the 5' base, reverse reads from the
# alignment end, clipped at both chromosome ends.
span <- regmatches(reads$cigar, gregexpr("[0-9]+[MDN=X]", reads$cigar))
aligned <- vapply(span, function(x) sum(as.integer(sub("[MDN=X]", "", x))), 0L)
left <- ifelse(reads$reverse, reads$pos + aligned - 1L - ext, reads$pos - 1L)
fragments <- data.frame(sample=reads$sample, chrom=reads$chrom,
                        start=pmax(left, 0L),
                        end=pmin(left + ext, lengths[reads$chrom]))
gr <- function(d) GRanges(d$chrom, IRanges(d$start + 1L, d$end),
                          seqlengths=lengths)
windows <- data.frame(chrom=as.character(seqnames(ranges)),
                      start=start(ranges) - 1L, end=end(ranges))
windows$id <- sprintf("%s:%d-%d", windows$chrom, windows$start, windows$end)
windows$width <- width(ranges)
for (s in c("s1", "s2")) {
  windows[[paste0("csaw_", s)]] <- assay(data)[, s == c("s1", "s2")]
  windows[[paste0("granges_", s)]] <- countOverlaps(
    gr(windows), gr(fragments[fragments$sample == s, ]))
}
stopifnot(windows$csaw_s1 == windows$granges_s1, windows$csaw_s2 == windows$granges_s2,
          data$totals == c(6L, 6L), nrow(windows) == 28L,
          sum(windows$width < width) == 7L)
write_json(list(R=as.character(getRversion()),
                csaw=as.character(packageVersion("csaw")),
                GenomicRanges=as.character(packageVersion("GenomicRanges")),
                Rsamtools=as.character(packageVersion("Rsamtools")),
                call=paste("windowCounts(width=150, spacing=50, ext=110, shift=0,",
                           "filter=0, bin=FALSE, param=readParam(pe='none',",
                           "minq=NA, dedup=FALSE))"),
                width=width, spacing=spacing, ext=ext, lengths=as.list(lengths),
                totals=data$totals, reads=reads, fragments=fragments,
                windows=windows[, c("id", "chrom", "start", "end", "width",
                                    "csaw_s1", "csaw_s2", "granges_s1", "granges_s2")]),
           "reference/boundary/partial.json", pretty=TRUE, digits=NA, auto_unbox=TRUE)
print(windows)
