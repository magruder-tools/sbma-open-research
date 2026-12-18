# P57k.1. Read the NIH-hosted workbook directly and refit using two other models.
suppressPackageStartupMessages(library(readxl))
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly=TRUE)
out <- args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
a <- as.data.frame(read_excel(file.path(args[1],"NIHMS1536139-supplement-3.xlsx"),sheet=2,
       col_types=c("text",rep("numeric",13),"logical","logical"),.name_repair="minimal"))
stopifnot(nrow(a)==16318,ncol(a)==16,a[1,1]=="Aldh3a1")
x <- as.matrix(a[,2:10])
stopifnot(all(x>0),all(is.finite(x)))
arithmetic <- function(pos) {
  y <- x[,1:3]
  z <- x[,pos]
  # Pooled Student. Check a spaced subset with t.test directly.
  se <- sqrt((rowSums((z-rowMeans(z))^2)+rowSums((y-rowMeans(y))^2))/6)
  p <- 2*pt(-abs((rowMeans(z)-rowMeans(y))/se),df=4)
  rows <- seq(1,nrow(x),by=101)
  direct <- vapply(rows,function(i)t.test(z[i,],y[i,],var.equal=TRUE)$p.value,numeric(1))
  stopifnot(max(abs(direct-p[rows]))<1e-9)
  fc <- log2(rowMeans(z)/rowMeans(y))
  list(fc=fc,p=p,flag=abs(fc)>.57 & p<.05)
}
one <- arithmetic(4:6)
shift <- arithmetic(6:8)
two <- arithmetic(7:9)
for (i in 1:2) {
  b <- list(one,shift)[[i]]
  stopifnot(max(abs(b$fc-a[,9+2*i]))<1e-9,max(abs(b$p-a[,10+2*i]))<1e-9,
            all(b$flag==a[,14+i]))
}
stopifnot(!any(abs(two$fc-a[,13])<1e-9),!any(abs(two$p-a[,14])<1e-9))
cat('Workbook intersection, aligned intersection, retained, lost, added, sign changes\n')
print(c(sum(one$flag & shift$flag),sum(one$flag & two$flag),sum(one$flag & shift$flag & two$flag),
        sum(one$flag & shift$flag & !two$flag),sum(one$flag & !shift$flag & two$flag),
        sum(sign(shift$fc)!=sign(two$fc))))
print(rbind(shift=c(cor(one$fc,shift$fc),cor(one$fc,shift$fc,method='spearman')),
            aligned=c(cor(one$fc,two$fc),cor(one$fc,two$fc,method='spearman'))))
# The exact original model and pairing are unknown. Use the stated log transform,
# changed groups per labels, one joint three-group design, and BH within contrast.
u <- log2(x+1)
model <- lmFit(u,model.matrix(~factor(rep(1:3,each=3))))
fit <- eBayes(model)
fitT <- eBayes(model,trend=TRUE)
g <- c('Aldh3a1','Ubr4','Sln','Uchl1','Ankrd1','Eda2r','Cd101','Fyb','Rrad','Mt2','Plekhh1','Sqstm1')
idx <- match(g,a[,1])
stopifnot(all(!is.na(idx)))
r <- data.frame(gene=g)
for(i in 1:2) {
  b <- list(one,two)[[i]]
  pv <- fit$p.value[,i+1]
  ptv <- fitT$p.value[,i+1]
  vals <- cbind(raw=b$p,raw_BH=p.adjust(b$p,'BH'),estimate=fit$coefficients[,i+1],
                limma=pv,limma_BH=p.adjust(pv,'BH'),trend=ptv,trend_BH=p.adjust(ptv,'BH'))
  colnames(vals) <- paste0(colnames(vals),i)
  r <- data.frame(r,vals[idx,,drop=FALSE])
  cat('Group',i,'raw, limma, limma-trend count below .05 BH\n')
  print(colSums(vals[,c(2,5,7)]<.05))
}
write.csv(r,file.path(out,'r_recheck.csv'),row.names=FALSE)
print(r[1:3,],digits=5)
print(sessionInfo())
