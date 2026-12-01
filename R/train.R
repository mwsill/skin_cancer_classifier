#-----------------------------------------------------------------------------------
# parallelized version of the Random Forest
#------------------------------------------------------------------------------------
library(randomForest)
library(parallel)

# Trains `ntree` trees in 2 x `cores` parts and combines the parts to one forest.
# Each class contributes the same number of samples to each tree (the size of the smallest class).
rfp <- function(x, y, ntree, cores, ...) {
  n <- 2 * cores
  trees <- rep(ntree %/% n, n) + rep(c(1, 0), c(ntree %% n, n - ntree %% n))
  trees <- trees[trees > 0]
  rfpar <- mclapply(trees, function(nt)
    randomForest(x, y, ntree = nt, sampsize = rep(min(table(y)), nlevels(y)), ...),
    mc.cores = cores, mc.set.seed = TRUE)
  do.call(randomForest::combine, rfpar)
}

# Feature selection: the `nsd` probes with the highest standard deviation, then the `p` probes
# with the highest permutation importance (mean decrease in accuracy) of a Random Forest.
#   betas  matrix of beta values, probes x arrays
select_probes <- function(betas, y, nsd, p, ntree, cores) {
  sds <- apply(betas, 1, sd)
  betas <- betas[order(sds, decreasing = TRUE)[1:nsd], ]
  rf.varsel <- rfp(t(betas), y, ntree = ntree, cores = cores, importance = TRUE)
  imp <- importance(rf.varsel, type = 1)[, 1]
  names(sort(imp, decreasing = TRUE))[1:p]
}
