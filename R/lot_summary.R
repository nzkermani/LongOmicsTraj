#' Summarise a LongOmicsTraj object
#'
#' Summarises assays, study design, available estimators and Ordinal
#' Trajectory State distributions stored in a `LongOmicsTraj` object.
#'
#' @param object A `LongOmicsTraj` object.
#' @param estimator Optional estimator used to filter OTS results.
#' @param top_n Number of most common OTS classes to retain per group.
#'
#' @return An object of class `lot_summary`. The object is a list containing
#'   dataset dimensions, study design information, result availability and
#'   OTS summaries.
#'
#' @export
#'
#' @examples
#' data("lot_glucold_ots")
#'
#' result <- lot_summary(
#'   lot_glucold_ots,
#'   estimator = "masigpro"
#' )
#'
#' result$assay_summary
#' result$top_ots
lot_summary <- function(
    object,
    estimator = NULL,
    top_n = 5L
) {
    # ------------------------------------------------------------------------
    # Validate inputs
    # ------------------------------------------------------------------------

    # Normalise options
    stage <- .summary_normalise_options(object, top_n)
    top_n <- stage$top_n
    # Extract assays
    stage <- .summary_extract_assays(object)
    experiments <- stage$experiments
    assay_summary <- stage$assay_summary
    unique_samples <- stage$unique_samples
    # Extract study metadata
    stage <- .summary_extract_study_metadata(experiments)
    subjects <- stage$subjects
    visits <- stage$visits
    groups <- stage$groups
    # Summarise OTS results
    stage <- .summary_summarise_ots_results(object, estimator, top_n)
    estimators <- stage$estimators
    ots_distribution <- stage$ots_distribution
    top_ots <- stage$top_ots
    # Check which analysis results are available
    stage <- .summary_check_which_analysis_results_are_available(object)
    result_status <- stage$result_status
    out <- list(
        assay_summary = assay_summary, n_assays = length(experiments),
        n_features = sum(assay_summary$features,
            na.rm = TRUE
        ), n_samples = length(unique_samples), n_subjects = length(subjects),
        subjects = subjects, visits = visits, groups = groups,
        estimators = estimators, selected_estimator = estimator,
        result_status = result_status,
        n_ots_classes = if (nrow(ots_distribution) > 0L) {
            dplyr::n_distinct(ots_distribution$topology_label)
        } else {
            0L
        }, ots_distribution = ots_distribution, top_ots = top_ots
    )
    class(out) <- "lot_summary"
    out
}
