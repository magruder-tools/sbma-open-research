# P61k,l. Independent readxl import, t tests, exact unrestricted allocations.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
root=tempfile(pattern="blot")
dir.create(root)
file="Raw data - Marchioretti et al.xlsx"
unzip(file.path(args[1],"march.zip"),files=file,exdir=root)
v=readxl::read_excel(file.path(root,file),sheet="Figure 8a",range="A1:C27",
                     col_types=rep("text",3),col_names=FALSE,.name_repair="minimal")
g=read.csv(file.path(args[2],"group.csv"))
g=subset(g,source=="sheet")
st=c(2L,7L,12L,18L,23L)
en=c(6L,11L,17L,22L,27L)
exact=function(x,y,ord=FALSE){
    h=c(x,y)
    if(ord)h=rank(h)
    contrast=function(i)abs(mean(h[i])-mean(h[-i]))
    d=contrast(seq_along(x))
    mean(combn(seq_along(h),length(x),contrast)>=d-1e-10)
}
for(j in seq_along(st)){
    rows=st[j]:en[j]
    take=function(k)na.omit(suppressWarnings(as.numeric(v[[k]][rows])))
    x=take(2)
    y=take(3)
    t=g[g$marker==tolower(v[[1]][st[j]]),]
    stopifnot(nrow(t)==1,length(x)==t$n_control,length(y)==t$n_case)
    a=c(mean(x),mean(y),t.test(x,y,var.equal=TRUE)$p.value,t.test(x,y)$p.value,
        exact(x,y),exact(x,y,TRUE))
    b=unlist(t[c("mean_control","mean_case","student","welch","exact_difference","exact_rank")])
    stopifnot(max(abs(a-b))<1e-8)
}
print(data.frame(marker=g$marker,p=g$student,holm=p.adjust(g$student,"holm")))
message("All 30 workbook checks passed.")
