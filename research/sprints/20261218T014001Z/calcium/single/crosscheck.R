# Independent check on the authors' GitHub CSVs, without reading identifiers
# from an XLSX file or reading any Python-generated intermediate matrix.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
from=function(k)data.table::fread(file.path(args[1],k),data.table=FALSE,check.names=FALSE,
                                  na.strings=c("NA",""))
results=function(k)read.csv(file.path(args[2],k))
genes=c('SLN','ATP2A1','ATP2A2','CANX','PLN','MYH7','MYH2','MYH1')
r=from("filtered_counts_transcriptomics.csv")
m=from("counts_ft.csv")
col=match(m$Sample,names(r))
stopifnot(nrow(m)==925,length(unique(m$subject))==14,!anyNA(col))
lib=colSums(r[,col])
a=as.matrix(r[match(genes,r[[1]]),col])
rownames(a)=genes
frac=a[c("MYH7","MYH2","MYH1"),]
frac=t(t(frac)/colSums(frac))
d=results("RNA_directions.csv")
u=subset(d,threshold==.80 & method=="RNA_pool" & minFibers==1 & block=="all")
for(pair in list(c('MYH7','MYH2'),c('MYH2','MYH1'),c('MYH7','MYH1'))){
    fast=frac[pair[2],]>=.80
    slow=frac[pair[1],]>=.80
    calc=function(key){
        idx=m$subject==key
        if(!sum(idx&slow)||!sum(idx&fast))return(rep(NA_real_,5))
        agg=function(cells)log2(rowSums(a[1:5,cells])*1.e6/sum(lib[cells])+.5)
        agg(idx&fast)-agg(idx&slow)
    }
    del=sapply(unique(m$subject),calc)
    for(j in 1:5){
        g=genes[j]
        v=u[u$arm==pair[2] & u$ref==pair[1] & u$gene==g,]
        z=na.omit(del[j,])
        stopifnot(nrow(v)==1,v$positive==sum(z>0),v$people==length(z),
                  abs(mean(z)-v$mean)<1e-7)
    }
}
message("15 myosin-stratified contrasts agree")
fast=frac['MYH1',]+frac['MYH2',]>=.8
share=a["MYH1",]/(a["MYH1",]+a["MYH2",])
q=results("RNA_gradient.csv")
for(g in genes[1:5]){
    y=1e6*a[g,]/lib
    byperson=sapply(unique(m$subject),function(s){
        k=fast & m$subject==s
        cor(share[k],y[k],method="spearman")
    })
    v=q[q$marker==g & q$fastCut==.8 & q$summary=="rho",]
    stopifnot(abs(mean(byperson)-v$mean)<1e-7,v$positive==sum(byperson>0))
}
message("Five RNA rank comparisons agree")
p=from("raw_proteomics.csv")
b=from("metadata_proteomics.csv")
idx=match(b$fiberID,names(p))
b=b[!is.na(idx),]
idx=na.omit(idx)
stopifnot(length(idx)==969)
w=p[[1]]
keep=!is.na(w) & !duplicated(w) & !duplicated(w,fromLast=TRUE)
p=p[keep,c(1,idx)]
vals=as.matrix(p[,-1])
rownames(vals)=p[[1]]
message(nrow(vals), ' uniquely named protein rows')
med=apply(vals[rowMeans(is.finite(vals))>=.7,],2,median,na.rm=TRUE)
fast=(vals["MYH1",]+vals["MYH2",])/colSums(vals[c("MYH7","MYH1","MYH2"),])>=.8
share=vals["MYH1",]/(vals["MYH1",]+vals["MYH2",])
q=results("raw_gradient.csv")
for(g in genes[2:5]){
    y=vals[g,]/med
    byperson=sapply(unique(b$subject),function(s){
        k=which(fast & b$subject==s & is.finite(y))
        cor(share[k],y[k],method="spearman")
    })
    v=q[q$marker==g & q$cut==.8 & q$measure=="median" & q$adjust=="simple",]
    stopifnot(abs(mean(byperson)-v$mean)<1e-7,v$positive==sum(byperson>0))
}
message("Four available protein rank comparisons agree")
