#-----------------------------------------------------------------------------------
# sample annotation
#
# Reads the public metadata of the GHGA study GHGA.26.5HP.1 and writes
# annotation/samples.csv with one row for each array:
#   uuid               sample identifier; the IDAT files are <uuid>_Grn.idat and <uuid>_Red.idat
#   set                "reference" (1,588 arrays) or "validation" (274 arrays)
#   methylation_class  class label of the reference array (NA for the validation set)
#   diagnosis          diagnosis of the submitting centre (NA for the reference set)
#
# The metadata are public. The IDAT files are under controlled access.
#------------------------------------------------------------------------------------
library(jsonlite)

api <- "https://data.ghga.de/api/metldata/artifacts/embedded_public/classes"
datasets <- c(reference = "GHGA.26.5HP.1.DS.I2F", validation = "GHGA.26.5HP.1.DS.QMF")

# The API sometimes does not answer in time, thus a request is repeated up to 5 times.
get_json <- function(url, tries = 5) {
  for (i in 1:tries) {
    res <- try(fromJSON(url), silent = TRUE)
    if (!inherits(res, "try-error")) return(res)
    Sys.sleep(5)
  }
  stop("no answer from ", url)
}

get_attribute <- function(sample, key) {
  a <- sample$attributes
  v <- a$value[a$key == key]
  if (length(v) == 1) v else NA_character_
}

anno <- list()
for (set in names(datasets)) {
  dataset <- get_json(paste0(api, "/Dataset/resources/", datasets[set]))
  message(set, ": ", length(dataset$samples), " samples ...", Sys.time())
  anno[[set]] <- do.call(rbind, lapply(dataset$samples, function(accession) {
    sample <- get_json(paste0(api, "/Sample/resources/", accession))
    data.frame(uuid = sub("^sample_", "", sample$alias),
               set = set,
               methylation_class = get_attribute(sample, "methylation_class"),
               diagnosis = get_attribute(sample, "diagnosis"))
  }))
}
anno <- do.call(rbind, anno)
anno <- anno[order(anno$set, anno$uuid), ]

print(table(anno$set))
write.csv(anno, file.path("annotation", "samples.csv"), row.names = FALSE)
