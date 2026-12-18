# P61a,b independent re-read of three series
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
a=function(f)file.path(args[1],f)
d=read.csv(file.path(args[2],"new_ratios.csv"))
genes=c("Sln","Atp2a1","Atp2a2")
verify=function(mat,what,how,case,paired=TRUE){
    x=mat[genes,]
    for(q in c(0,.05,.5,1)){
        r=log2(x[1,]+q)-log2(x[2,]+x[3,]+q)
        z=d[d$contrast==what & d$method==how & d$offset==q & d$marker=="both",]
        stopifnot(nrow(z)==1)
        diff=if(paired)r[case]-r[!case] else c(outer(r[case],r[!case],"-"))
        stopifnot(abs(mean(diff)-z$delta)<1e-7,sum(diff>0)==z$positive)
    }
    message(paste(what,how,"passed"))
}
x=read.csv(a("GSE121590_whisker_processed_tpm.csv.gz"),row.names=1,check.names=FALSE)
hdr=readLines(gzfile(a("Mus_musculus.GRCm38.cdna.all.fa.gz")))
hdr=hdr[startsWith(hdr,">")]
vals=t(sapply(genes,function(g){
    h=hdr[grepl(paste0(" gene_symbol:",g,"( |$)"),hdr)]
    stopifnot(length(h)>0)
    use=sub("\\..*$","",rownames(x)) %in% sub("^>([^.]+).*$","\\1",h)
    stopifnot(any(use))
    colSums(x[use,,drop=FALSE])
}))
for(i in c(1,3,7)){
    m=vals[,startsWith(colnames(vals),paste0(i,"-"))]
    verify(m,paste0("whisker_",i),"TPM",grepl("R_S",colnames(m)))
}
tmp=tempfile()
dir.create(tmp)
tar=a("GSE58669_RAW.tar")
fl=untar(tar, list=TRUE)
untar(tar,exdir=tmp)
f=lapply(file.path(tmp,fl),function(f){
    y=read.delim(gzfile(f),stringsAsFactors=FALSE)
    v=unique(y[y$gene_short_name %in% genes,])
    stopifnot(nrow(v)==3)
    c(setNames(as.character(v[match(genes,v$gene_short_name),3]),genes),sample=names(v)[3])
})
k=sapply(f,function(z)z[['sample']])
take=startsWith(k,'FPKM_WT')
s=sapply(f,function(z)as.numeric(z[genes]))[,take]
rownames(s)=genes
verify(s,'soleus_WT','FPKM',grepl('Den',k[take]),FALSE)
x=readxl::read_excel(a("GSE111573_RNA-Muscle.xlsx"),sheet="RNA-Muscle",
         range="A1:AL12382",.name_repair="minimal")
stopifnot(identical(x[[38]][c(12381,7954,7292)],genes))
for(j in 0:1){
    idx=26:31+6*j
    mat=as.matrix(x[c(12381,7954,7292),idx])
    rownames(mat)=genes
    verify(mat,c("TA48_WT","TA48_dKO")[j+1],"perkb",grepl("^Denerv",colnames(mat)))
}
