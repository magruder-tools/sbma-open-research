# P61r. Verify overlap bounds by feasibility of ordered intervals, using raw scales.
# For each group ordering keep all possible subsets with the required counts.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
root=tempfile(pattern="calcium")
dir.create(root)
file="Raw data - Marchioretti et al.xlsx"
unzip(file.path(args[1],"march.zip"),files=file,exdir=root)
v=readxl::read_excel(file.path(root,file),sheet="Figure 8a",range="A1:C27",
                     col_types=rep("text",3),col_names=FALSE,.name_repair="minimal")
test=read.csv(file.path(args[2],"ordering.csv"))
over=read.csv(file.path(args[2],"shared.csv"))
over=over[over$source=="sheet",]
group=function(k,q){
 out=suppressWarnings(as.numeric(v[[k]][q]))
 sort(out[!is.na(out)])
}
s=list(group(2,2:6),group(3,2:6))
a=list(group(2,7:11),group(3,7:11))
ranges=function(h,n,m){
 x=combn(h[[1]],n,mean)
 y=combn(h[[2]],m,mean)
 range(outer(y,x,"/"))
}
for(i in seq_len(nrow(test))){
 n=test$controls[i]
 m=test$cases[i]
 r=over[over$controls==n & over$cases==m,]
 chk=ranges(s,n,m)/rev(ranges(a,n,m))
 stopifnot(abs(r$lower-chk[1])<1.e-6,abs(r$upper-chk[2])<1.e-6)
 cand=combn(seq_len(m+n),n)
 # Greedily place the next observation of the indicated group at the lowest
 # possible value, using its first feasible unused order statistic.
 accept=function(h,w,mult){
    last=0
    for(j in seq_len(n+m)){
        k=if(j %in% w)1L else 2L
        vec=h[[k]]
        pass=which(vec*mult>=last-1e-11)
        if(!length(pass))return(FALSE)
        first=pass[1]
        last=max(last,vec[first]/mult)
        h[[k]]=vec[-seq_len(first)]
    }
    TRUE
 }
 fits=function(mult){
   any(apply(cand,2,function(w)accept(s,w,mult) && accept(a,w,mult)))
 }
 est=test$factor[i]
 stopifnot(fits(est+1.e-7))
 if(est>1)stopifnot(!fits(est-1.e-7))
}
message("All 16 overlap thresholds and 32 common-subset bounds agree.")
