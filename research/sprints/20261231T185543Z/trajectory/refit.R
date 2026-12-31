# GSE248085 secondary analysis in DESeq2 1.46.0. No original supplementary
# statistics are available to this stage. Local scratch tables only.
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(1L,2L))
root <- args[1]
options(digits=16)
methods <- c("original","nonzero","total10","ncbi")
if (length(args)==2L) {
    stopifnot(args[2] %in% methods)
    methods <- args[2]
}
d <- read.delim(file.path(root,"authors.tsv"), check.names=FALSE, row.names=1)
cc <- read.delim(file.path(root,"ncbi.tsv"), check.names=FALSE, row.names=1)
stopifnot(ncol(d)==8, ncol(cc)==8, nrow(d)==63241)
for (arm in c("SBMA","SCA1")) {
    j <- if (arm=="SBMA") 1:4 else 5:8
    for (strategy in methods) {
        values <- if (strategy=="ncbi") cc[,j] else d[,j]
        if (strategy=="nonzero") values <- values[rowSums(values)>0,,drop=FALSE]
        if (strategy=="total10") values <- values[rowSums(values)>=10,,drop=FALSE]
        label <- factor(c("parental","parental","corrected","corrected"),
                        levels=c("parental","corrected"))
        meta <- data.frame(label=label, row.names=colnames(values))
        counts <- as.matrix(values)
        stopifnot(all(counts==round(counts)), all(counts>=0))
        storage.mode(counts) <- "integer"
        dds <- DESeqDataSetFromMatrix(counts, meta, design=~label)
        fit <- DESeq(dds, quiet=TRUE, parallel=FALSE)
        stopifnot(resultsNames(fit)[2]=="label_corrected_vs_parental")
        w <- results(fit, name=resultsNames(fit)[2])
        a <- results(fit, name=resultsNames(fit)[2], alpha=.05)
        b <- results(fit, name=resultsNames(fit)[2], independentFiltering=FALSE)
        stopifnot(isTRUE(all.equal(w$pvalue,b$pvalue)), isTRUE(all.equal(w$pvalue,a$pvalue)))
        table <- as.data.frame(w)
        table$padj05 <- a$padj
        table$padj_unfiltered <- b$padj
        table$id <- rownames(table)
        cat(arm,strategy,packageVersion("DESeq2") |> as.character(),nrow(table),attr(dispersionFunction(fit),"fitType"),"\n")
        for (k in c("padj","padj05","padj_unfiltered")) {
            ok <- table[[k]] < .05 & abs(table$log2FoldChange)>.6
            cat(k,sum(ok,na.rm=TRUE),sum(ok & table$log2FoldChange>0,na.rm=TRUE),
                sum(ok & table$log2FoldChange<0,na.rm=TRUE),"\n")
        }
        path <- file.path(root,paste0(arm,"_",strategy,".tsv"))
        write.table(table,path,sep="\t",row.names=FALSE,quote=FALSE)
    }
}
writeLines(capture.output(sessionInfo()),file.path(root,"session.txt"))
