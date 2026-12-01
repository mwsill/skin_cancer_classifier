#-----------------------------------------------------------------------------------
# training of the Random Forest classifier on the complete reference set
#
# The final classifier is stored in ./results
#------------------------------------------------------------------------------------
rm(list = ls())

source(file.path("R", "train.R"))

ntrees <- 10000   # trees of each Random Forest
nsd <- 20000      # probes after the standard deviation filter
p <- 10000        # probes of the classifier
cores <- 8
seed <- 20251027

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)

message("loading preprocessed data ...", Sys.time())
load(file.path("results", "betas.RData"))

reference <- anno$set == "reference"
betas <- betas[, reference]
y <- as.factor(anno$methylation_class[reference])
message("n: ", ncol(betas), "  classes: ", nlevels(y))

message("performing variable selection ...", Sys.time())
probes <- select_probes(betas, y, nsd, p, ntrees, cores)

message("training classifier ...", Sys.time())
rf <- rfp(t(betas[probes, ]), y, ntree = ntrees, cores = cores, importance = TRUE)

message("out-of-bag error: ", round(mean(rf$predicted != rf$y), 4))
save(rf, file = file.path("results", "rf.RData"))
message("finished ...", Sys.time())
