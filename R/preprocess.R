#-----------------------------------------------------------------------------------
# functions for the preprocessing of the IDAT files with minfi
#------------------------------------------------------------------------------------

# CpG probes that are on the 450k, the EPIC and the EPICv2 array
common_probes <- function() {
  arrays <- c("IlluminaHumanMethylation450k", "IlluminaHumanMethylationEPIC",
              "IlluminaHumanMethylationEPICv2")
  probes <- lapply(arrays, function(array) {
    manifest <- getManifest(array)
    c(getProbeInfo(manifest, type = "I")$Name, getProbeInfo(manifest, type = "II")$Name)
  })
  probes <- Reduce(intersect, probes)
  sort(grep("^cg", probes, value = TRUE))
}

# Single sample NOOB normalization: background correction with the out-of-band probes and dye
# bias correction with the normalization control probes.
# minfi::preprocessNoob() takes the probe types from an annotation package. This function takes
# them from the manifest and then calls the same internal minfi function. Thus it needs only
# the manifest packages, and it also works with the EPICv2 manifest.
preprocessNoobManifest <- function(RGset, offset = 15) {
  Mset <- preprocessRaw(RGset)
  typeI <- getProbeInfo(RGset, type = "I")
  typeII <- getProbeInfo(RGset, type = "II")
  controls <- getProbeInfo(RGset, type = "Control")
  controls <- controls[controls$Address %in% rownames(RGset), ]
  oob <- getOOB(RGset)
  minfi:::.preprocessNoob(
    Meth = getMeth(Mset), Unmeth = getUnmeth(Mset),
    GreenOOB = oob[["Grn"]], RedOOB = oob[["Red"]],
    Green_probes = intersect(rownames(Mset), typeI$Name[typeI$Color == "Grn"]),
    Red_probes = intersect(rownames(Mset), typeI$Name[typeI$Color == "Red"]),
    d2.probes = intersect(rownames(Mset), typeII$Name),
    offset = offset, dyeCorr = TRUE, Red = getRed(RGset), Green = getGreen(RGset),
    control_probes = controls, array_type = annotation(RGset)[["array"]],
    dyeMethod = "single", verbose = FALSE)
}

# Reads one array and returns the methylated and unmethylated signal of `probes`, the array type
# and the material. Each array is processed alone, thus the result of an array does not depend
# on the other arrays.
#   material: an array is "FFPE" if the green signal of the restoration control probe is
#             larger than `thr_ffpe`, else "Frozen"
preprocess_array <- function(basename, probes, thr_ffpe = 2000) {
  RGset <- read.metharray(basename)
  restoration <- getGreen(RGset)[getControlAddress(RGset, controlType = "RESTORATION"), 1]
  noob <- preprocessNoobManifest(RGset)
  # Some arrays do not have all probes of their manifest. These probes get NA.
  idx <- match(probes, rownames(noob[["Meth"]]))
  list(methy = noob[["Meth"]][idx, 1],
       unmethy = noob[["Unmeth"]][idx, 1],
       array = sub("IlluminaHumanMethylation", "", annotation(RGset)[["array"]]),
       material = ifelse(restoration > thr_ffpe, "FFPE", "Frozen"))
}
