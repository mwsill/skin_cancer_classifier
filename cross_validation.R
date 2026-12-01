#-----------------------------------------------------------------------------------
# nested cross-validation
#
# Each outer fold selects its probes on its training part only. The Random Forests of the
# inner folds give the scores to fit the calibration model of the outer fold.
# The scores are stored in ./CV
#------------------------------------------------------------------------------------
rm(list = ls())

source(file.path("R", "train.R"))
source(file.path("R", "makefolds.R"))

ntrees <- 10000
nsd <- 20000
p <- 10000
folds <- 5
cores <- 8
seed <- 20251027

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)

message("loading preprocessed data ...", Sys.time())
load(file.path("results", "betas.RData"))

reference <- anno$set == "reference"
betas <- betas[, reference]
y <- as.factor(anno$methylation_class[reference])

dir.create("CV", showWarnings = FALSE)
if (!file.exists(file.path("CV", "nfolds.RData"))) {
  nfolds <- makenestedfolds(y, folds)
  save(nfolds, file = file.path("CV", "nfolds.RData"))
}
load(file.path("CV", "nfolds.RData"))

# check minimal class sizes for the inner training loops
minclasssize <- matrix(0, ncol = folds, nrow = folds,
                       dimnames = list(paste0("fold", 1:folds), paste0("innerfold", 1:folds)))
for (i in 1:folds) {
  for (j in 1:folds) minclasssize[i, j] <- min(table(y[nfolds[[i]][[2]][[j]]$train]))
}
print(minclasssize)

for (K in 1:folds) {

  # feature selection on the training part of the outer fold
  message("fold ", K, ": performing variable selection ...", Sys.time())
  outer <- nfolds[[K]][[1]][[1]]
  probes <- select_probes(betas[, outer$train], y[outer$train], nsd, p, ntrees, cores)

  for (k in 0:folds) {

    if (k > 0) {
      message("calculating inner fold ", K, ".", k, " ...", Sys.time())
      fold <- nfolds[[K]][[2]][[k]]
    } else {
      message("calculating outer fold ", K, " ...", Sys.time())
      fold <- outer
    }

    rf <- rfp(t(betas[probes, fold$train]), y[fold$train], ntree = ntrees, cores = cores)
    rf.scores <- predict(rf, t(betas[probes, fold$test]), type = "prob")

    err <- mean(colnames(rf.scores)[max.col(rf.scores, ties.method = "first")] != y[fold$test])
    message("misclassification error: ", round(err, 4))

    save(rf.scores, probes, file = file.path("CV", paste("CVfold", K, k, "RData", sep = ".")))
    rm(rf, rf.scores)
    invisible(gc())
  }
}
message("finished ...", Sys.time())
