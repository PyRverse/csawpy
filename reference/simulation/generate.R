suppressPackageStartupMessages({library(csaw);library(edgeR)})
stopifnot(getRversion()=="4.6.1", packageVersion("csaw")=="1.46.0",
          packageVersion("edgeR")=="4.10.7", packageVersion("limma")=="3.68.4")
out <- commandArgs(TRUE)[1]
group <- rep(0:1,each=4)
lib <- 1e6*seq(.7,1.4,by=.1)
z <- c(-1,1,-2,2,1,-2,2,-1)
x <- cbind(1,group,z)
blocks <- rep(0:39,each=4)
start <- (blocks%/%2)*800+(blocks%%2)*300+rep(0:3,40)*50
gr <- GRanges("chr1",IRanges(start+1,start+100))
simulate <- function(seed) {
    set.seed(seed)
    signal <- (1:40)%%5==0 & seed>97200
    y <- do.call(rbind,lapply(1:40,function(i) {
        rate <- runif(1,8,120)*lib/1e6*exp(.15*z)*3^(group*signal[i])
        a <- matrix(rnbinom(40,mu=rep(rate,each=5),size=5),5)
        a[1:4,]+a[2:5,]
    }))
    colnames(y) <- paste0("s",1:8)
    fit <- glmQLFit(y,design=x,dispersion=.1,offset=log(lib),legacy=TRUE,
                    robust=FALSE,abundance.trend=FALSE,prior.count=0)
    tab <- glmQLFTest(fit,contrast=c(0,1,0),poisson.bound=TRUE)$table
    d <- data.frame(start,y,truth=signal[blocks+1],p=tab$PValue,bh=p.adjust(tab$PValue,"BH"))
    for(gap in c(0,100)) {
        ids <- mergeWindows(gr,tol=gap)$ids
        regions <- combineTests(ids,tab)
        d[[paste0("region",gap)]] <- ids
        d[[paste0("p",gap)]] <- regions$PValue[ids]
        d[[paste0("bh",gap)]] <- regions$FDR[ids]
    }
    d
}
for(seed in c(97101:97120,97201:97220)) {
    d <- tryCatch(simulate(seed),error=function(e) data.frame(error=conditionMessage(e)))
    write.csv(d,file.path(out,paste0(seed,".csv")),row.names=FALSE)
}
