# P60d independent audit of counts, orientation, baseline and correlations.
# R 4.5.0, readxl, and GNU tar. Only aggregate comparisons are printed.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
suppressMessages(library(readxl))
path=args[1]; cache=args[2]; out=args[3]
h=function(dir,n)file.path(dir,n)
read_archive=function(n){
  f=h(path,paste0("GSE",n,"_RAW.tar"))
  nm=untar(f,list=TRUE)
  stopifnot(all(grepl("^GSM[0-9]+_[A-Z0-9]+_[12]_HTSeq.txt.gz$",nm)))
  z=lapply(nm,function(file) {
    con=pipe(paste("tar xOf",shQuote(f),shQuote(file),"| gzip -cd"),"r")
    x=read.delim(con,header=FALSE,col.names=c("id","n"),colClasses=c("character","integer"))
    close(con)
    stopifnot(nrow(x)==53652, !anyDuplicated(x$id))
    setNames(x$n,x$id)
  })
  stopifnot(all(vapply(z,function(u)identical(names(u),names(z[[1]])),logical(1))))
  x=do.call(cbind,z)
  colnames(x)=sub("^GSM[0-9]+_(.*)_HTSeq.*$","\\1",nm)
  x[grep("^ENSMUSG",rownames(x)),,drop=FALSE]
}
a=read_archive(222208); b=read_archive(245799)
stopifnot(identical(a[,1:2],b[,1:2]))
x=cbind(a,b[,3:4])
stopifnot(ncol(unique(t(x)))==53647,nrow(unique(t(x)))==10)
txt=readLines(gzfile(h(cache,"mouse.gene_sums.M023.gtf.gz")))
id=sub('.*gene_id "([^."]+).*','\\1',txt)
nm=sub('.*gene_name "([^"]+)".*','\\1',txt)
names(nm)=id
symbols=unname(nm[rownames(x)])
valid=!is.na(symbols)&!duplicated(symbols)&!duplicated(symbols,fromLast=TRUE)
val=1e6*sweep(x,2,colSums(x),"/")
expr=log2(val+.5)
stopifnot(sum(valid)==52134)
df=read.csv(h(out,"cpm_all.csv"))
err=0
for(i in 1:nrow(df)){
  d=df[i,]
  y=expr[valid & rowMeans(val)>=d$threshold,,drop=FALSE]
  con=cbind(y[,1:2],rowMeans(y[,1:2]))
  ab=switch(d$contrast,shared=c(3,3),both1=c(1,1),both2=c(2,2),split12=c(1,2),split21=c(2,1))
  left=rowMeans(y[,startsWith(colnames(y),paste0(d$A,"_"))])-con[,ab[1]]
  right=rowMeans(y[,startsWith(colnames(y),paste0(d$B,"_"))])-con[,ab[2]]
  stopifnot(length(left)==d$n)
  err=max(err,abs(c(cor(left,right)-d$pearson,cor(left,right,method="spearman")-d$spearman,cov(left,right)-d$covariance)))
}
print(c(checks=3*nrow(df),max_error=err))
stopifnot(err<1e-6)
# Additional sensitivity. Select genes on treatment-arm counts alone.
for(use in list(valid,rep(TRUE,length(valid))))for(minimum in c(1,5,20)){
  y=expr[use&rowMeans(val[,3:10])>=minimum,,drop=FALSE]
  r=function(j,k) cor(rowMeans(y[,3:4])-y[,j],rowMeans(y[,9:10])-y[,k])
  print(round(c(IL6_EDA=nrow(y),both1=r(1,1),both2=r(2,2),split12=r(1,2),split21=r(2,1)),4))
}
# Compare against the corresponding deposited normalized worksheet.
f=h(path,"GSE222208_Normalized_gene_counts.xlsx")
if(file.exists(f)){
  tab=read_excel(f,sheet="Worksheet",.name_repair="minimal")
  names(tab)[1]="id"
  ix=match(tab$id,rownames(a))
  stopifnot(!anyNA(ix),!anyDuplicated(ix))
  z=as.matrix(tab[,-1])
  v=a[ix,colnames(z)]
  ratio=z/v
  sf=apply(ratio,2,function(x)median(x[is.finite(x)]))
  error=max(abs(sweep(v,2,sf,"*")-z))
  print(c(study_rows=nrow(z),error=error))
  stopifnot(error<1e-6)
}
