# P56. Behavior of GA::ga with tied and meaningful objectives. Synthetic only.
# This isolates the optimizer. Repeated forest fits would consume random numbers
# and change the returned masks. The seed is not a way to identify real masks.
suppressPackageStartupMessages(library(GA))
out <- commandArgs(trailingOnly=TRUE)[1]
stopifnot(dir.exists(out))
simulate <- function(mode,seed,fast=TRUE) {
  gaControl(useRcpp=fast)
  counter <- 0
  empty <- 0
  notes <- character()
  f <- function(x) {
    counter <<- counter + 1
    if (sum(x)==0) {
      empty <<- empty + 1
      return(0)
    }
    switch(mode, missing=-Inf, constant=0.7, informative=(sum(x[1:8]) + sum(1-x[9:36]))/36)
  }
  set.seed(seed)
  z <- tryCatch(withCallingHandlers(
     GA::ga(type="binary", fitness=f, nBits=36, popSize=500, maxiter=25,
            pmutation=0.1, pcrossover=0.8, elitism=3, monitor=FALSE),
     warning=function(e) {
        notes <<- c(notes, conditionMessage(e))
        invokeRestart("muffleWarning")
     }), error=function(e)e)
  info <- data.frame(version=as.character(packageVersion("GA")),fast,mode,seed,calls=counter,empty,
                   error=inherits(z,"error"),warnings=length(notes),generations=NA,
                   best=NA_character_,solutions=NA_integer_,distinct_fitness=NA_integer_,
                   median_matches=NA_real_,max_matches=NA_real_)
  if (!inherits(z,"error")) {
     nr <- nrow(z@solution)
     match_targets <- rowSums(z@solution[,1:8,drop=FALSE])+rowSums(1-z@solution[,9:36,drop=FALSE])
     info$generations <- z@iter
     info$best <- as.character(z@fitnessValue)
     info$solutions <- nr
     info$distinct_fitness <- length(unique(z@fitness))
     info$median_matches <- median(match_targets)
     info$max_matches <- max(match_targets)
  } else cat(conditionMessage(z),"\n")
  if(length(notes)>0)cat(paste(unique(notes),collapse=" | "),"\n")
  info
}
df <- expand.grid(mode=c("missing","constant","informative"),seed=c(522985270,5,37),fast=c(TRUE,FALSE),stringsAsFactors=FALSE)
t <- do.call(rbind,lapply(seq_len(nrow(df)),function(i)do.call(simulate,as.list(df[i,]))))
print(t)
write.csv(t,file.path(out,paste0("ties-",packageVersion("GA"),".csv")),row.names=FALSE)
