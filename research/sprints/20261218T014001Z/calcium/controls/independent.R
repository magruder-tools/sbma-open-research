# Read the original matrices again, checking different naming conventions.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3)
readtab=function(d,f,skip=0){
    con=gzfile(file.path(d,f),"rt")
    on.exit(close(con))
    read.delim(con,skip=skip,quote="",comment.char="",check.names=FALSE,stringsAsFactors=FALSE)
}
assess=function(z,case,q,logoffset=.5){
    n=0
    for (target in c("Pln","Sln")){
        for (ref in c("unchanged","Gapdh","Hprt","Ppia","Acta1","Ttn","Ckm")){
            vals=log2(z[target,]+logoffset)
            if(ref!="unchanged")vals=vals-log2(z[ref,]+logoffset)
            r=q[q$gene==target & q$denominator==ref,]
            stopifnot(nrow(r)==1,abs(r$delta-(mean(vals[case])-mean(vals[!case])))<1e-7)
            n=n+1
        }
    }
    n
}
if(file.exists(file.path(args[3],"past.csv"))){
    q=read.csv(file.path(args[3],"past.csv"))
    f=readtab(args[2],"sra.gene_sums.SRP196460.M023.gz",2)
    m=readtab(args[2],"sra.sra.SRP196460.MD.gz")
    con=gzfile(file.path(args[2],"mouse.gene_sums.M023.gtf.gz"),"rt")
    g=readLines(con)
    close(con)
    gene=sub('^.*gene_name "([^"]+)";.*$','\\1',g)
    key=sub('^.*gene_id "([^"]+)";.*$','\\1',g)
    gene=gene[match(f[[1]],key)]
    uniqueKey=!is.na(gene) & !duplicated(gene) & !duplicated(gene,fromLast=TRUE)
    y=as.matrix(f[uniqueKey,-1])
    rownames(y)=gene[uniqueKey]
    colnames(y)=m$library_name[match(colnames(y),m$external_id)]
    stopifnot(!anyNA(colnames(y)))
    y=t(t(y)/colSums(y))*1e6
    n=0
    for (k in c(0,1,3,7,14,30,90)){
        tnames=as.vector(outer(c('CTL','DN'),1:4,function(a,b)paste(a,k,b,sep="-")))
        z=y[,tnames]
        case=grepl("^DN-",tnames)
        subq=q[q$study==paste0("day",k) & q$offset=="native",]
        n=n+assess(z,case,subq)
    }
    message(n," SRP196460 comparisons agree")
}
if(file.exists(file.path(args[3],"day14.csv"))){
    q=read.csv(file.path(args[3],"day14.csv"))
    n=0
    for(strain in c("C57","Balbc")){
        f=readtab(args[1],list.files(args[1],pattern=paste0("^GSE253469_mice_muscle_",strain,".*gz$")))
        y=as.matrix(f[9:14])
        rownames(y)=sub("[|].*$","",f[[8]])
        case=grepl("GR[1-4]A",colnames(y))
        stopifnot(sum(case)==3)
        for (s in c(.05,.5,1)){
            subq=q[q$study==strain & q$offset==s & q$method=="deposited",]
            n=n+assess(y,case,subq,s)
        }
    }
    message(n," GSE253469 comparisons agree")
}
