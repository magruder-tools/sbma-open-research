# P60h. A second aggregation from FASTA and the day- and side-coded columns.
args=commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
x=read.csv(file.path(args[1],"GSE121590_whisker_processed_tpm.csv.gz"),
           row.names=1, check.names=FALSE)
stopifnot(identical(dim(x),c(113194L,18L)))
z=matrix(0,7L,18L)
rownames(z)=c("Eda2r","Nfkb2","Map3k14","Relb","Sln","Uchl1","Chrng")
colnames(z)=names(x)
# All transcripts for a target must point to the same gene.
header=readLines(gzfile(file.path(args[1],"Mus_musculus.GRCm38.cdna.all.fa.gz")))
header=header[grepl("^>",header)]
sym=sub("^.* gene_symbol:([^ ]+).*$","\\1",header)
selected=header[sym %in% rownames(z)]
for(g in rownames(z)){
    h=selected[grepl(paste0(" gene_symbol:",g,"( |$)"),selected)]
    genes=unique(sub("^.* gene:([^.]+).*$","\\1",h))
    stopifnot(length(genes)==1)
    trans=sub("^>([^.]+).*$","\\1",h)
    rows=sub("\\..*$","",rownames(x)) %in% trans
    stopifnot(any(rows))
    z[g,]=log2(colSums(x[rows,,drop=FALSE])+.5)
}
d=read.csv(file.path(args[2],"other_markers.csv"),row.names=1)
for(day in c(1,3,7)){
    a=grep(paste0("^",day,"-[1-3]R_S"),colnames(z))
    b=grep(paste0("^",day,"-[1-3]L_S"),colnames(z))
    stopifnot(length(a)==3,length(b)==3)
    change=z[,a]-z[,b]
    calc=rowMeans(change)
    calc=c(calc,four=mean(calc[1:4]))
    target=unlist(d[paste0("whisker_",day),names(calc)])
    print(c(day=day,max_abs=max(abs(calc-target)),Sln_min=min(change["Sln",]),Sln_max=max(change["Sln",])))
    stopifnot(max(abs(calc-target))<1e-7)
}
