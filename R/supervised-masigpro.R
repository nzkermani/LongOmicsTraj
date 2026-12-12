#' Estimate trajectories using a maSigPro-style polynomial model
#'
#' Fits polynomial regression models to longitudinal molecular features and
#' stores predicted group-by-visit trajectories in the visit mean matrix.
#'
#' @param object A `LongOmicsTraj` object.
#' @param assay Name of the assay to analyse.
#' @param group_col Metadata column defining clinical or treatment groups.
#' @param visit_col Metadata column defining study visits.
#' @param time_col Metadata column containing numeric visit times.
#' @param subject_col Metadata column containing subject identifiers.
#'   Currently retained for interface consistency.
#' @param visits Character vector giving visits in chronological order.
#' @param degree Optional polynomial degree. When `NULL`, the degree is set to
#'   the number of unique time points minus one, with a minimum of one.
#' @param estimator Name stored for the trajectory estimator.
#' @param overwrite Logical; overwrite an existing visit mean matrix.
#' @param verbose Logical; print progress messages.
#'
#' @return A `LongOmicsTraj` object with updated visit mean trajectories.
#'
#' @rdname lot_trajectory_estimators
#' @examples
#' # These multi-feature model examples are excluded from routine checks
#' # because fitting all GLUCOLD features can be slow on build machines.
#' # Run them explicitly with example(..., run.donttest = TRUE).
#' \donttest{
#' data("lot_glucold")
#'
#' visits <- c(
#'   "Baseline",
#'   "6 Months",
#'   "30 Months"
#' )
#'
#' ## Work on a copy of the example object
#' lot_masigpro <- lot_glucold
#'
#' ## Extract the transcriptomics experiment
#' experiments <- MultiAssayExperiment::experiments(
#'   lot_mae(lot_masigpro)
#' )
#'
#' se <- experiments[["transcriptomics"]]
#'
#' metadata <- as.data.frame(
#'   SummarizedExperiment::colData(se)
#' )
#'
#' ## Define chronological visit order
#' metadata$visit <- factor(
#'   metadata$visit,
#'   levels = visits,
#'   ordered = TRUE
#' )
#'
#' ## Create numeric visit times required by the polynomial model
#' metadata$time <- c(
#'   "Baseline" = 0,
#'   "6 Months" = 6,
#'   "30 Months" = 30
#' )[as.character(metadata$visit)]
#'
#' stopifnot(
#'   !anyNA(metadata$visit),
#'   !anyNA(metadata$time)
#' )
#'
#' ## Return the updated metadata to the experiment
#' SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(
#'   metadata,
#'   row.names = rownames(metadata)
#' )
#'
#' experiments[["transcriptomics"]] <- se
#'
#' lot_mae(lot_masigpro) <- MultiAssayExperiment::MultiAssayExperiment(
#'   experiments = experiments
#' )
#'
#' ## Estimate group-specific polynomial trajectories
#' lot_masigpro <- lot_from_masigpro(
#'   object = lot_masigpro,
#'   assay = "transcriptomics",
#'   group_col = "group",
#'   visit_col = "visit",
#'   time_col = "time",
#'   subject_col = "subject_id",
#'   visits = visits,
#'   degree = 2,
#'   overwrite = TRUE,
#'   verbose = FALSE
#' )
#'
#' ## Inspect the Visit Mean Matrix
#' utils::head(
#'   as.data.frame(lot_vmm(lot_masigpro))
#' )
#' }
#' @export
methods::setMethod(
  "lot_from_masigpro",
  "LongOmicsTraj",
  function(
    object,
    assay,
    group_col = "group",
    visit_col = "visit",
    time_col = "time",
    subject_col = "subject_id",
    visits,
    degree = NULL,
    estimator = "masigpro",
    overwrite = FALSE,
    verbose = TRUE
  ) {
    # Normalise options
    stage <- .polynomial_normalise_options(object, assay, overwrite)
    experiments <- stage$experiments
    # Extract expression and metadata
    stage <- .polynomial_extract_expression_and_metadata(assay, experiments)
    mat <- stage$mat
    meta <- stage$meta
    # Validate sample metadata
    stage <- .polynomial_validate_sample_metadata(group_col, visit_col, time_col, subject_col, mat, meta)
    mat <- stage$mat
    # Validate times and polynomial degree
    stage <- .polynomial_validate_times_and_polynomial_degree(group_col, time_col, visits, degree, verbose, meta)
    time_values <- stage$time_values
    group_values <- stage$group_values
    degree <- stage$degree
    n_groups <- stage$n_groups
    # Fit multivariate polynomial model
    stage <- .polynomial_fit_multivariate_polynomial_model(degree, mat, time_values, group_values, n_groups)
    coefficients <- stage$coefficients
    feature_ids <- stage$feature_ids
    # Build visit prediction grid
    stage <- .polynomial_build_visit_prediction_grid(group_col, visit_col, time_col, visits, meta)
    prediction_grid <- stage$prediction_grid
    # Predict visit estimates
    stage <- .polynomial_predict_visit_estimates(degree, group_values, n_groups, coefficients, prediction_grid)
    predicted_values <- stage$predicted_values
    # Construct the VMM
    stage <- .polynomial_construct_the_vmm(assay, estimator, feature_ids, prediction_grid, predicted_values)
    vmm_new <- stage$vmm_new
    lot_vmm(object) <- vmm_new
    lot_history(object) <- c(lot_history(object), list(list(
      step = "lot_from_masigpro", assay = assay,
      estimator = estimator, degree = degree, n_features = nrow(mat), time = Sys.time()
    )))
    if (isTRUE(verbose)) {
      message(
        "Created maSigPro-equivalent VMM for assay '", assay, "' with ", nrow(vmm_new),
        " rows."
      )
    }
    methods::validObject(object)
    object
  }
)
