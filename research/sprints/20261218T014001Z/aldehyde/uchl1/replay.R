# P59g. Hold the published t statistics and P values out of the reconstruction.
suppressPackageStartupMessages(library(limma))
suppressPackageStartupMessages(library(readxl))
args <- commandArgs(trailingOnly=TRUE)
cache <- args[1]
dest <- args[2]
d <- read.csv(file.path(dest,"inferred_counts.csv"),row.names=1)
stopifnot(identical(names(d), c("W1","W2","W3","Q1","Q2","Q3")))
a <- read_excel(file.path(cache,"kt1.xlsx"))
b <- read_excel(file.path(cache,"kt2.xlsx"))
x <- as.matrix(d)
n <- colSums(x)
stopifnot(identical(rownames(x),b$BaselineProp.clusters), all(n==a[[3]]))
denom <- matrix(n,nrow=nrow(x),ncol=ncol(x),byrow=TRUE)
proportions <- x/denom
w <- rowMeans(proportions[,1:3])
q <- rowMeans(proportions[,4:6])
stopifnot(max(abs(w-b$PropMean.WT))<=5.0001e-10,
          max(abs(q-b$PropMean.AR113Q))<=5.0001e-10,
          max(abs(rowSums(x)/sum(x)-b$BaselineProp.Freq))<=5.0001e-10)
design <- model.matrix(~0+factor(rep(1:2,each=3)))
y <- list(logit=qlogis((x+.5)/(denom+nrow(x)*.5)),
          asin=asin(sqrt(proportions)))
fitOne <- function(name, robust, trend) {
    a <- lmFit(y[[name]],design)
    b <- contrasts.fit(a, matrix(c(1,-1),2,1))
    eBayes(b,robust=robust,trend=trend)
}
errs <- function(f) c(t=max(abs(f$t[,1]-b$Tstatistic)),
                      p=max(abs(f$p.value[,1]-b$P.Value)),
                      bh=max(abs(p.adjust(f$p.value[,1],"BH")-b$FDR)))
allfits <- expand.grid(name=names(y),robust=c(TRUE,FALSE),trend=c(FALSE,TRUE),stringsAsFactors=FALSE)
errors <- t(vapply(1:nrow(allfits),function(k)errs(do.call(fitOne,as.list(allfits[k,]))),numeric(3)))
print(cbind(allfits,errors))
write.csv(cbind(allfits,errors),file.path(dest,"validation.csv"),row.names=FALSE)
m <- fitOne("logit",TRUE,FALSE)
p <- m$p.value[,1]
adj <- p.adjust(p,"BH")
print(c(min(m$df.total),max(m$df.total)))
# Some very small probabilities appear to three significant digits.
stopifnot(errors[1,1]<5.01e-9, all(errors[-1,1]>.1),
          all(abs(p-b$P.Value)<=ifelse(b$P.Value<1e-4,5.01e-8,5.01e-10)),
          all(abs(adj-b$FDR)<=ifelse(b$FDR<1e-4,5.01e-8,5.01e-10)))
sessionInfo()
