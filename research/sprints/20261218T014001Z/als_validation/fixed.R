# P56c. Test fixed protein lists on the two available ALS evaluation sets.
# Only aggregate placement results are written. No fitted objects or rows.
suppressPackageStartupMessages(library(caret))
suppressPackageStartupMessages(library(randomForest))
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
argv <- commandArgs(trailingOnly=TRUE)
f <- argv[1]
out <- argv[2]
stopifnot(file.exists(f),dir.exists(out), packageVersion("caret") == "6.0.94")
p <- strsplit("ACTN2 ART3 CA3 CSRP3 DUSP29 EDA2R FGF21 GZMH HS6ST2 HSPB6 KLK4 LIF MEGF10 MYOM3 NEB NEFL SSC4D"," ")[[1]]
cli <- c("Sex","Age_Collection","Cohort_group")
decomp <- paste(if(grepl("[.]gz$", f)) "gzip -dc" else "cat",shQuote(f))
stopifnot(strsplit(system(paste(decomp,"| md5sum"),intern=TRUE)," ")[[1]][1]=="6753626d76411ab53fd7c7aa2c314390")
filter <- paste0("NR==1 || $13 ~ /^(",paste(p,collapse="|"),")$/")
x <- fread(cmd=paste(decomp,"| awk -F '\\t'",shQuote(filter)),
           sep="\t",na.strings=c("NA",""),
           select=c("SampleID_deidentified","Assay","NPX","Sex","Age_Collection",
             "Diagnosis","ML_cohort","Plasma_collection_tube_type"))
x <- x[ML_cohort %chin% c("Training","Testing","External_Set_1")]
x[,id:=match(SampleID_deidentified, unique(SampleID_deidentified))]
stopifnot(nrow(x)==660*17,uniqueN(x$id)==660,uniqueN(x,by=c("id","Assay"))==660*17)
a <- unique(x[,.(id,Sex,Age_Collection,Diagnosis,ML_cohort,Plasma_collection_tube_type)])
a[,Sex:=as.integer(Sex=="Female")]
a[,Cohort_group:=as.integer(Plasma_collection_tube_type=="EDTA")]
a[,Diagnosis_final:=factor(ifelse(Diagnosis=="ALS","ALS","Control"),levels=c("ALS","Control"))]
b <- dcast(x,id~Assay,value.var="NPX")
d <- as.data.frame(merge(a,b,by="id",sort=TRUE))
stopifnot(nrow(d)==660, !anyNA(d), all(d$id==1:660))
tr <- d[d$ML_cohort=="Training",]
tests <- d[d$ML_cohort!="Training",]
stopifnot(nrow(tr)==492,sum(tr$Diagnosis_final=="ALS")==183)
counts <- table(tests$ML_cohort,tests$Diagnosis_final)
stopifnot(all(c(counts)==c(14,48,32,74)))
print(counts)
fits <- list()
aucs <- list()
placements <- function(v,z) {
  s <- v$Diagnosis_final=="ALS"
  r <- outer(z[s],z[!s],"-")
  (r>0)+.5*(r==0)
}
summ <- function(v,tag) {
  s <- v$Diagnosis_final=="ALS"
  t <- outer(v$Cohort_group[s],v$Cohort_group[!s],"==")
  q <- outer(v$Sex[s],v$Sex[!s],"==")
  w <- lapply(v[,c("full","nefl","NEFL")],function(z)placements(v,z))
  ms <- list(all=matrix(TRUE,nrow(t),ncol(t)),tube=t,sex_tube=t&q)
  do.call(rbind,lapply(names(ms),function(k) {
    m <- ms[[k]]
    a <- vapply(w,function(z)mean(z[m]),numeric(1))
    # First-order stratified case/control placement variance treating fitted rule as fixed.
    h <- (w$full-w$nefl-(a[1]-a[2]))*m
    se <- sqrt(var(rowSums(h))*nrow(h)+var(colSums(h))*ncol(h))/sum(m)
    data.frame(set=tag,match=k,cases=sum(s),controls=sum(!s),pairs=sum(m),
           full=a[1],nefl_clinical=a[2],raw_nefl=a[3],
           difference=a[1]-a[2],se=se,delta_raw=a[1]-a[3])
  }))
}
resample <- function(ordering,method,seed=522985270) {
  vars <- list(full=c(p,cli),nefl=c("NEFL",cli))
  u <- tr
  if(ordering=="reverse_rows") u <- tr[nrow(tr):1,]
  if(ordering=="clinical_first") vars <- list(full=c(cli,p),nefl=c(cli,"NEFL"))
  set.seed(seed)
  idx <- if(method=="supplied") createFolds(u$Diagnosis_final,k=5) else NULL
  ctl <- trainControl(method="repeatedcv", number=5, repeats=10,
      adaptive=list(min=10,alpha=.05,method="gls",complete=TRUE),
      summaryFunction=twoClassSummary,classProbs=TRUE,verboseIter=FALSE,
      savePredictions=TRUE,index=idx)
  v <- tests
  a <- list()
  for (z in names(vars)) {
    sub <- u[,c(vars[[z]],"Diagnosis_final")]
    set.seed(seed)
    model <- train(Diagnosis_final~.,data=sub,method="rf",metric="ROC",importance=TRUE,
                   preProc=c("center","scale"),trControl=ctl)
    stopifnot(nrow(model$resample)==if(is.null(idx)) 50 else 5,
              length(model$finalModel$y)==492)
    v[[z]] <- predict(model,v,type="prob")$ALS
    b <- model$results
    a[[z]] <- data.frame(method,ordering,seed,model=z,splits=length(model$control$index),
       mean_train=mean(lengths(model$control$index)),final_n=length(model$finalModel$y),
       mtry=b$mtry,ROC=b$ROC,ROCSD=b$ROCSD,best=b$mtry==model$bestTune$mtry)
  }
  rates <- list(Testing=v[v$ML_cohort=="Testing",],
             Extra=v[v$ML_cohort=="External_Set_1",],Both=v,EDTA=v[v$Cohort_group==1,],
             Neurological=v[v$Cohort_group==1 & v$Diagnosis!="Healthy_control",],
             Heparin=v[v$Cohort_group==0,])
  b <- do.call(rbind,lapply(names(rates),function(k)summ(rates[[k]],k)))
  print(cbind(method,ordering,seed,b[b$match=="all",]))
  list(tuning=do.call(rbind,a),evaluations=data.frame(method,ordering,seed,b))
}
for (method in c("supplied","automatic")) {
  for (i in seq_len(if(method=="supplied") 4 else 2)) {
    k <- paste0(method,i)
    g <- resample(c("released","reverse_rows","clinical_first","released")[i],method,
                   if(i==4) 22517 else 522985270)
    fits[[k]] <- g$tuning
    aucs[[k]] <- g$evaluations
    write.csv(do.call(rbind,fits),file.path(out,"rf_tuning.csv"),row.names=FALSE)
    write.csv(do.call(rbind,aucs),file.path(out,"rf_fixed.csv"),row.names=FALSE)
  }
}
