# P56. Reproduce software behavior only, with unrelated synthetic numbers.
# No participant data or predictions are used. Run a vanilla separate R session.
suppressPackageStartupMessages(library(caret))
suppressPackageStartupMessages(library(randomForest))
out <- commandArgs(trailingOnly = TRUE)[1]
stopifnot(dir.exists(out), packageVersion("caret") == "6.0.94")
set.seed(8051)
n <- 492
grp <- factor(sample(rep(c("A","B"), c(183,309))))
d <- data.frame(matrix(rnorm(36*n), ncol = 36))
d[,1] <- d[,1] + 2.9 * (grp == "A")
d[,2] <- d[,2] - 1.6 * (grp == "A")
d$g <- grp
set.seed(522985270)
ix <- caret::createFolds(d$g, k = 5)
stopifnot(length(ix) == 5, identical(sort(unlist(ix, use.names = FALSE)), seq_len(n)))
cat("Input fold lengths", lengths(ix), "\n")
cat("Package versions\n")
print(sessionInfo())
model_test <- function(which_set, predictors, setting, folds = ix) {
  dat <- d[, c(names(d)[predictors], "g")]
  requested <- if (setting == "explicit_ROC") "ROC" else "Accuracy"
  summary_fn <- if (setting == "explicit_accuracy") defaultSummary else twoClassSummary
  ctrl <- trainControl(method = "repeatedcv", number = 5, repeats = 10,
                       summaryFunction = summary_fn, classProbs = TRUE,
                       verboseIter = FALSE, savePredictions = TRUE, index = folds)
  notes <- character()
  w <- function(cnd) {
    notes <<- c(notes, conditionMessage(cnd))
    invokeRestart("muffleWarning")
  }
  set.seed(11377)
  fit <- withCallingHandlers(
    caret::train(g ~ ., data = dat, method = "rf", metric = requested,
                 importance = TRUE, preProc = c("center","scale"), trControl = ctrl),
    warning = w)
  target <- withCallingHandlers(max(fit$results$Accuracy), warning = w)
  cat(which_set, setting, "columns", names(fit$results), "\n")
  cat("Messages", paste(unique(notes), collapse = " | "), "\n")
  idx <- fit$control$index
  stopifnot(nrow(fit$trainingData) == n, length(fit$finalModel$y) == n)
  if (setting == "literal") {
    stopifnot(identical(fit$metric, "ROC"), is.null(fit$results$Accuracy),
              identical(target, -Inf), length(idx) == 5,
              all(lengths(ix) == lengths(idx)), nrow(fit$resample) == 5,
              all(sort(unlist(idx, use.names = FALSE)) == seq_len(n)))
  } else {
    stopifnot(length(idx) == 50, nrow(fit$resample) == 50,
              all(tabulate(unlist(idx, use.names = FALSE), nbins = n) == 40))
  }
  data.frame(feature_set = which_set, setting, variables = length(predictors), requested,
             selected = fit$metric, metric_max = max(fit$results[[fit$metric]]),
             has_accuracy = "Accuracy" %in% names(fit$results),
             max_accuracy = as.character(target), train_folds = length(idx),
             smallest_train = min(lengths(idx)), largest_train = max(lengths(idx)),
             smallest_test = min(lengths(fit$control$indexOut)), largest_test = max(lengths(fit$control$indexOut)),
             appearances_per_training_row = mean(tabulate(unlist(idx, use.names = FALSE), nbins = n)),
             final_rows = length(fit$finalModel$y), ntree = fit$finalModel$ntree,
             mtry = fit$bestTune$mtry)
}
a <- model_test("signal",1:8,"literal")
b <- model_test("noise",9:16,"literal")
stopifnot(a$metric_max > b$metric_max + .25)
print(rbind(a,b))
c1 <- model_test("signal",1:8,"explicit_ROC",NULL)
d1 <- model_test("signal",1:8,"explicit_accuracy",NULL)
stopifnot(c1$metric_max > .8, d1$metric_max > .8, d1$has_accuracy, !c1$has_accuracy)
tab <- rbind(a,b,c1,d1)
print(tab)
write.csv(tab, file.path(out,"synthetic.csv"), row.names=FALSE)
