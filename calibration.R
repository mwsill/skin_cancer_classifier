#-----------------------------------------------------------------------------------
# calibration
#
# Fits for each outer fold a multinomial L2-penalized glmnet model on the scores of the inner
# folds, and calibrates the scores of the outer fold with this model. Fits the final calibration
# model on the scores of the outer folds, and calculates the cross-validation results.
# The final calibration model and the cross-validation results are stored in ./results
#------------------------------------------------------------------------------------
rm(list = ls())

library(glmnet)
library(doParallel)

cores <- 4
registerDoParallel(cores)

message("loading data ...", Sys.time())
load(file.path("results", "betas.RData"))
load(file.path("CV", "nfolds.RData"))

anno <- anno[anno$set == "reference", ]
folds <- length(nfolds)

calibrate <- function(scores, y) {
  suppressWarnings(cv.glmnet(y = y, x = scores, family = "multinomial", type.measure = "deviance",
                             alpha = 0, nlambda = 100, lambda.min.ratio = 10^-6, parallel = TRUE))
}

load_scores <- function(K, k) {
  load(file.path("CV", paste("CVfold", K, k, "RData", sep = ".")))
  rf.scores
}

scores <- probs <- idx <- list()
for (i in 1:folds) {
  inner.scores <- do.call(rbind, lapply(1:folds, function(j) load_scores(i, j)))
  inner.idx <- unlist(lapply(1:folds, function(j) nfolds[[i]][[2]][[j]]$test))

  message("fitting calibration model fold ", i, " ...", Sys.time())
  cv.calfit <- calibrate(inner.scores, anno$methylation_class[inner.idx])

  message("calibrating raw scores fold ", i, " ...", Sys.time())
  scores[[i]] <- load_scores(i, 0)
  idx[[i]] <- nfolds[[i]][[1]][[1]]$test
  probs[[i]] <- predict(cv.calfit$glmnet.fit, newx = scores[[i]], type = "response",
                        s = cv.calfit$lambda.min)[, , 1]

  err <- mean(colnames(probs[[i]])[max.col(probs[[i]], ties.method = "first")] !=
                anno$methylation_class[idx[[i]]])
  message("misclassification error: ", round(err, 4))
}
scores <- do.call(rbind, scores)
probs <- do.call(rbind, probs)
idx <- unlist(idx)

y <- anno$methylation_class[idx]
ys <- colnames(scores)[max.col(scores, ties.method = "first")]   # prediction of the raw scores
yp <- colnames(probs)[max.col(probs, ties.method = "first")]     # prediction of the calibrated scores
maxscore <- apply(probs, 1, max)

message("fitting final calibration model ...", Sys.time())
calfit <- calibrate(scores, y)
save(calfit, file = file.path("results", "calfit.RData"))

# cross-validation results
brier <- function(p, y) mean(rowSums((p - outer(y, colnames(p), "==") * 1)^2))
cvresults <- data.frame(
  n = length(y),
  error.raw = mean(y != ys),
  error.calibrated = mean(y != yp),
  brier.raw = brier(scores, y),
  brier.calibrated = brier(probs, y),
  rate.score.0.9 = mean(maxscore >= 0.9),               # fraction of arrays with a score >= 0.9
  error.score.0.9 = mean((y != yp)[maxscore >= 0.9]))   # error of these arrays
print(round(t(cvresults), 4))

predictions <- data.frame(uuid = anno$uuid[idx], methylation_class = y, predicted = yp,
                          score = round(maxscore, 3))
write.csv(predictions, file.path("results", "CVpredictions.csv"), row.names = FALSE)
save(scores, probs, y, ys, yp, cvresults, file = file.path("results", "CVresults.RData"))
message("finished ...", Sys.time())
