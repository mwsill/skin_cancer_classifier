#-----------------------------------------------------------------------------------
# batch adjustment for the array type and for the material (FFPE or frozen)
#------------------------------------------------------------------------------------

# Removes the batch effects from the log2 signal with a linear model (limma::removeBatchEffect).
# The model is fitted for each probe, thus the adjustment in blocks of probes gives the same
# result as the adjustment of the full matrix and uses less memory.
#   x         matrix of methylated or unmethylated signal, probes x arrays
#   array     array type of each array
#   material  material of each array
batchadjust <- function(x, array, material, blocksize = 50000) {
  batch <- list(as.factor(array), as.factor(material))
  batch <- batch[sapply(batch, nlevels) > 1]   # a factor with one level has no batch effect
  if (length(batch) == 0) return(x)
  if (length(batch) == 1) batch[2] <- list(NULL)
  design <- matrix(1, ncol(x), 1)             # intercept only, no term for the class
  blocks <- split(seq_len(nrow(x)), ceiling(seq_len(nrow(x)) / blocksize))
  for (i in blocks) {
    x[i, ] <- 2^removeBatchEffect(log2(x[i, , drop = FALSE] + 1),
                                  batch = batch[[1]], batch2 = batch[[2]],
                                  design = design) - 1
  }
  x
}
