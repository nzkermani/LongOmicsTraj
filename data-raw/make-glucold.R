# Rebuild packaged example objects from the distributed processed CSV inputs.
# Run from the package root after installing LongOmicsTraj.
# The source study is GEO GSE36221. These inputs already contain the selected
# 71 genes and 221 samples. This script starts at that processed-data boundary.
# GEO probe processing and metadata mappings are recorded separately in
# data-raw/prepare-glucold-inputs.R, adapted from the maintainer's source script.
# The 71 distributed gene IDs define the fixed demonstration subset.

library(LongOmicsTraj)

lot_glucold_expression <- as.matrix(utils::read.csv(
  "inst/extdata/lot_glucold_expression.csv", row.names = 1L, check.names = FALSE))
storage.mode(lot_glucold_expression) <- "double"
lot_glucold_clinical <- utils::read.csv(
  "inst/extdata/lot_glucold_clinical.csv", colClasses = "character",
  stringsAsFactors = FALSE)
stopifnot(identical(colnames(lot_glucold_expression), lot_glucold_clinical$sample_id))

lot_glucold <- lot_create(lot_glucold_expression, lot_glucold_clinical)
visits <- c("Baseline", "6 Months", "30 Months")
lot_glucold_ots <- lot_create(lot_glucold_expression, lot_glucold_clinical,
  visit_levels = visits,
  time_values = c("Baseline" = 0, "6 Months" = 6, "30 Months" = 30))
lot_glucold_ots <- lot_from_masigpro(lot_glucold_ots, "transcriptomics",
                                     visits = visits, degree = 2L)
lot_glucold_ots <- lot_compute_deltas(lot_glucold_ots, "transcriptomics",
                                      visits = visits)
lot_glucold_ots <- lot_compute_thresholds(lot_glucold_ots, "transcriptomics",
  method = "hybrid", delta_min = 0.15, k = 0.5, prob = 0.75, visits = visits)
lot_glucold_ots <- lot_map_to_ots(lot_glucold_ots, visits = visits)

# Write only when this script is explicitly run. Derived objects record the
# current package implementation and execution time in their processing history.
for (name in c("lot_glucold_expression", "lot_glucold_clinical",
               "lot_glucold", "lot_glucold_ots")) {
  save(list = name, file = file.path("data", paste0(name, ".rda")), compress = "xz")
}
