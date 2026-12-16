# Synthetic BED intervals. R uses closed, one-based ranges.
suppressPackageStartupMessages({library(csaw); library(GenomicRanges); library(jsonlite)})
stopifnot(getRversion()=="4.6.1", packageVersion("csaw")=="1.46.0")
bed <- function(id, chrom, start, end) data.frame(id, chrom, start, end)
w <- bed(c("far", "left", "right", "inside", "copy", "tie", "other", "edge"),
         c(rep("chrA",6), "chrB","chrB"), c(30,0,10,3,0,22,0,9), c(40,10,20,5,10,27,10,17))
f <- bed(paste0("f",1:7),c(rep("chrA",5),"chrB","chrB"),
         c(9,10,20,26,30,9,17), c(10,11,22,31,31,10,18))
gr <- function(d) GRanges(d$chrom, IRanges(d$start+1, d$end))
w$count <- countOverlaps(gr(w), gr(f))
w$PValue <- c(.8,.001,.01,.75,.5,.02,.04,.09)
merged <- mergeWindows(gr(w), tol=2)
w$region <- merged$ids
results <- combineTests(merged$ids, data.frame(logFC=rep(1,nrow(w)), PValue=w$PValue))
r <- merged$regions
regions <- data.frame(id=seq_along(r), chrom=as.character(seqnames(r)),
                      start=start(r)-1L, end=end(r), PValue=results$PValue, FDR=results$FDR)
stopifnot(w$count[2]==1L, w$count[3]==1L, nrow(regions)==4L)
write_json(list(R=as.character(getRversion()), csaw=as.character(packageVersion("csaw")),
                GenomicRanges=as.character(packageVersion("GenomicRanges")),
                windows=w, fragments=f, regions=regions),
           "reference/boundary/expected.json", pretty=TRUE, digits=17, auto_unbox=TRUE)
print(w)
print(regions)
