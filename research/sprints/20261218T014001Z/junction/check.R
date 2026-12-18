# P61c,d. Independent PDF text extraction with Poppler and R 4.5.
# Construct abstract triples at the given moments, solely for arithmetic.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
pdf=file.path(args[1],"motor.pdf")
raw=system2("pdftotext",c("-layout","-f","15","-l","18",shQuote(pdf),"-"),stdout=TRUE)
numbers=function(z){
    m=gregexpr("[0-9]+[.]?[0-9]*",z)
    lapply(regmatches(z,m),as.numeric)
}
a=do.call(rbind,numbers(grep("Fragmentation",raw,value=TRUE)))
stopifnot(nrow(a)==3,ncol(a)==10)
ref=read.csv(file.path(args[2],"bounds.csv"))
ptab=read.csv(file.path(args[2],"tests.csv"))
tstudent=function(a,b)t.test(a,b,paired=FALSE,var.equal=TRUE)$p.value
ms=c("GA","TA","SOL")
for(k in 1:2){
    sub=a[,5*(k-1)+1:5]
    model=c("Tg","KI")[k]
    original=ptab[ptab$model==model,]
    v=ref[ref$model==model,]
    make=function(i,j,flip=1) sub[i,j]+flip*sub[i,j+1]*(-1:1)
    stopifnot(all(ms==original$muscle))
    for(i in 1:3){
        p=tstudent(make(i,2),make(i,4))
        stopifnot(abs(p-original$estimate[i])<1e-10,abs(p-sub[i,1])<.00026)
    }
    for(h in 1:3){
        i=match(v$first[h],ms)
        j=match(v$second[h],ms)
        p=sapply(c(1,-1),function(r)tstudent(make(i,2)-make(j,2,r),make(i,4)-make(j,4,r)))
        stopifnot(abs(p[1]-v$best[h])<1e-10,abs(p[2]-v$worst[h])<1e-10)
    }
}
n=do.call(rbind,numbers(grep("NADH Staining|Cross-sectional Area",raw,value=TRUE)))
stopifnot(nrow(n)==12,ncol(n)==7)
# Use direct column order of p, med0, med1, mean0, sd0, mean1, sd1.
z=cbind((n[,4]-n[,2])/n[,5], (n[,6]-n[,3])/n[,7])
stopifnot(identical(which(abs(z)>1),c(3L,15L,17L)))
print(round(z[c(3,5),],5))
message("Six comparisons, twelve interaction endpoints and all 24 Table 2 screens agree.")
