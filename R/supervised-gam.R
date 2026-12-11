#' @rdname lot_trajectory_estimators
#' @examples
#' # These multi-feature model examples are excluded from routine checks
#' # because fitting all GLUCOLD features can be slow on build machines.
#' # Run them explicitly with example(..., run.donttest = TRUE).
#' \donttest{
#' if (requireNamespace("mgcv", quietly = TRUE)) {
#'   data("lot_glucold")
#'
#'   visits <- c(
#'     "Baseline",
#'     "6 Months",
#'     "30 Months"
#'   )
#'
#'   ## Work on a copy of the example object
#'   lot_gam <- lot_glucold
#'
#'   ## Extract the transcriptomics experiment
#'   experiments <- MultiAssayExperiment::experiments(
#'     lot_mae(lot_gam)
#'   )
#'
#'   se <- experiments[["transcriptomics"]]
#'
#'   metadata <- as.data.frame(
#'     SummarizedExperiment::colData(se)
#'   )
#'
#'   ## Define chronological visit order
#'   metadata$visit <- factor(
#'     metadata$visit,
#'     levels = visits,
#'     ordered = TRUE
#'   )
#'
#'   ## Create numeric time values used by the smooth
#'   metadata$time <- c(
#'     "Baseline" = 0,
#'     "6 Months" = 6,
#'     "30 Months" = 30
#'   )[as.character(metadata$visit)]
#'
#'   ## Ensure grouping variables are factors
#'   metadata$group <- factor(
#'     metadata$group
#'   )
#'
#'   metadata$subject_id <- factor(
#'     metadata$subject_id
#'   )
#'
#'   stopifnot(
#'     !anyNA(metadata$visit),
#'     !anyNA(metadata$time)
#'   )
#'
#'   ## Return the updated metadata to the experiment
#'   SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(
#'     metadata,
#'     row.names = rownames(metadata)
#'   )
#'
#'   experiments[["transcriptomics"]] <- se
#'
#'   lot_mae(lot_gam) <- MultiAssayExperiment::MultiAssayExperiment(
#'     experiments = experiments
#'   )
#'
#'   ## Estimate group-specific smooth trajectories
#'   lot_gam <- lot_from_gam(
#'     object = lot_gam,
#'     assay = "transcriptomics",
#'     formula_fixed =
#'       y ~
#'         group +
#'         mgcv::s(
#'           time,
#'           by = group,
#'           k = 3
#'         ) +
#'         mgcv::s(
#'           subject_id,
#'           bs = "re"
#'         ),
#'     group_col = "group",
#'     visit_col = "visit",
#'     subject_col = "subject_id",
#'     visits = visits,
#'     overwrite = TRUE,
#'     verbose = FALSE
#'   )
#'
#'   ## Inspect the Visit Mean Matrix
#'   utils::head(
#'     as.data.frame(lot_vmm(lot_gam))
#'   )
#'
#'   stopifnot(
#'     nrow(lot_vmm(lot_gam)) == 852L,
#'     all(
#'       unique(
#'         as.character(lot_vmm(lot_gam)$estimator)
#'       ) == "gam"
#'     )
#'   )
#' }
#' }
#' @export
setMethod(
  "lot_from_gam",
  "LongOmicsTraj",
  function(
    object,
    assay,
    formula_fixed,
    group_col = "group",
    visit_col = "visit",
    subject_col = "subject_id",
    visits,
    estimator = "gam",
    overwrite = FALSE,
    verbose = TRUE
  ) {
    # Normalise options
    .gam_normalise_options(object, assay, overwrite)
    # Extract assay and sample metadata
    stage <- .gam_extract_assay_and_sample_metadata(object, assay, visit_col, visits)
    mat <- stage$mat
    meta <- stage$meta
    feature_ids <- stage$feature_ids
    # Build the prediction grid
    stage <- .gam_build_the_prediction_grid(group_col, visit_col, subject_col, visits, meta)
    grid <- stage$grid
    random_smooth_name <- stage$random_smooth_name
    # Fit gene models
    stage <- .gam_fit_gene_models(assay, formula_fixed, group_col, visit_col, subject_col, estimator, mat, meta, feature_ids, grid, random_smooth_name)
    res <- stage$res
    vmm_new <- S4Vectors::DataFrame(do.call(rbind, res))
    if (overwrite || nrow(lot_vmm(object)) == 0) {
      lot_vmm(object) <- vmm_new
    } else {
      lot_vmm(object) <- S4Vectors::DataFrame(rbind(lot_vmm(object), vmm_new))
    }
    lot_history(object) <- c(lot_history(object), list(list(
      step = "lot_from_gam", assay = assay,
      n_features = length(feature_ids), n_success = length(res), time = Sys.time()
    )))
    if (verbose) message("Created GAM VMM for assay '", assay, "' with ", nrow(vmm_new), " rows.")
    validObject(object)
    object
  }
)
