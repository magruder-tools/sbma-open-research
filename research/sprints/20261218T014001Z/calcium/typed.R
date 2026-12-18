# P61t,u: independent samples-by-header parser, no manual reordering.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
at=function(k)file.path(args[1],k)
markers=c(SLN="ENSG00000170290",ATP2A1="ENSG00000196296",ATP2A2="ENSG00000174437",CANX="ENSG00000127022")
loadcounts=function(path,start=7L){
    f=gzfile(at(path))
    open(f)
    head=strsplit(readLines(f,n=1), if(start==2L)"," else "[[:space:]]+")[[1]]
    close(f)
    k=c(1,start:length(head))
    x=as.data.frame(data.table::fread(cmd=paste('gzip -dc',shQuote(at(path))),select=k,
        sep=if(start==2L)',' else if(grepl('130977',path))' ' else '\t',header=TRUE,showProgress=FALSE))
    x=x[grepl('^ENSG',x[[1]]),]
    v=match(markers,sub('\\..*$','',x[[1]]))
    stopifnot(!anyNA(v))
    m=as.matrix(x[,-1])
    u=t(1e6*t(m[v,])/colSums(m))
    rownames(u)=names(markers)
    u=log2(u+.5)
    rbind(u,'SLN/ATP2A1'=u['SLN',]-u['ATP2A1',],'ATP2A1/CANX'=u['ATP2A1',]-u['CANX',])
}
x=cbind(loadcounts("GSE130977_OHM_pre_featureCounts.txt.gz"),
        loadcounts("GSE235781_counts_geo.txt.gz"))
keys=sub("^Sample_(.*)_sequence.*$","\\1",colnames(x))
p=read.csv(file.path(args[2],"paired.csv"))
p=subset(p,method=="CPM" & pc==.5)
n=0
for(time in c("PRE","POST")){
    v=if(time=="PRE")c("A","C") else c("B","D")
    for(group in c("all","trained","LLE","YE","OH")){
        i=grep(paste0(v[1],"$"),keys)
        if(group=="trained")i=i[!grepl("^OH",keys[i])]
        else if(group!="all")i=i[startsWith(keys[i],group)]
        j=match(sub(paste0(v[1],"$"),v[2],keys[i]),keys)
        stopifnot(!anyNA(j))
        d=x[,j]-x[,i]
        for(g in rownames(x)){
            r=p[p$time==time & p$group==group & p$marker==g,]
            stopifnot(nrow(r)==1,r$n==length(j),abs(r$delta-mean(d[g,]))<1e-7,
                r$positive==sum(d[g,]>0))
            n=n+1
        }
    }
}
message(n," contrast checks passed")
s=loadcounts("GSE200398_Kallisto_raw_counts.csv.gz",2L)
a=readLines(at("GSE200398.txt"))
name=sub("^!Sample_description = ","",grep("^!Sample_description = VL",a,value=TRUE))
z=as.numeric(sub("^.*: ","",grep("percent of fast fibers:",a,value=TRUE)))
pct=z[match(colnames(s),name)]
b=read.csv(file.path(args[2],"bulk.csv"))
b=subset(b,method=="CPM" & pc==.5)
stopifnot(length(z)==24,!anyNA(pct))
for(g in rownames(s)){
    r=b[b$marker==g,]
    stopifnot(nrow(r)==1,abs(cor(s[g,],pct,method='spearman')-r$rho)<1e-7)
}
message("Six independent bulk rank checks passed")
