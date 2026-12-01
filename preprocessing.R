#-----------------------------------------------------------------------------------
# preprocessing
#
# Reads the IDAT files of the reference set and of the validation set, normalizes each array
# and adjusts for the batch effects of the array type and of the material.
# The beta values are stored in ./results
#------------------------------------------------------------------------------------
rm(list = ls())

library(minfi)
library(limma)
library(parallel)

source(file.path("R", "preprocess.R"))
source(file.path("R", "batchadjust.R"))

idat_dir <- "idats"   # folder with <uuid>_Grn.idat and <uuid>_Red.idat, downloaded from GHGA
cores <- 8

dir.create("results", showWarnings = FALSE)

anno <- read.csv(file.path("annotation", "samples.csv"))
basenames <- file.path(idat_dir, anno$uuid)
stopifnot(file.exists(paste0(basenames, "_Grn.idat")), file.exists(paste0(basenames, "_Red.idat")))

# normalization
message("running normalization of ", nrow(anno), " arrays ...", Sys.time())
probes <- common_probes()
message("probes in the manifests of all array types: ", length(probes))
# a small number shows that the EPICv2 manifest is not the manifest of the README
stopifnot(length(probes) > 300000)
arrays <- mclapply(basenames, preprocess_array, probes = probes, mc.cores = cores)
failed <- sapply(arrays, inherits, "try-error")
if (any(failed)) stop("preprocessing failed for: ", paste(anno$uuid[failed], collapse = ", "))

methy <- sapply(arrays, `[[`, "methy")
unmethy <- sapply(arrays, `[[`, "unmethy")
dimnames(methy) <- dimnames(unmethy) <- list(probes, anno$uuid)
anno$array <- sapply(arrays, `[[`, "array")
anno$material <- sapply(arrays, `[[`, "material")
rm(arrays)
invisible(gc())

# keep the probes that all arrays have
complete <- rowSums(is.na(methy) | is.na(unmethy)) == 0
message("probes on all arrays: ", sum(complete))
methy <- methy[complete, ]
unmethy <- unmethy[complete, ]

print(table(anno$array, anno$material, anno$set))

# batch adjustment
# The linear model uses the reference set and the validation set together. The model has no
# term for the class.
message("performing batch adjustment ...", Sys.time())
methy <- batchadjust(methy, anno$array, anno$material)
unmethy <- batchadjust(unmethy, anno$array, anno$material)

# recalculate betas, illumina like
methy <- pmax(methy, 0)
unmethy <- pmax(unmethy, 0)
betas <- methy / (methy + unmethy + 100)

save(betas, anno, file = file.path("results", "betas.RData"))
message("preprocessing finished ...", Sys.time())
