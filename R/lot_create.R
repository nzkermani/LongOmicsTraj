#' Create a LongOmicsTraj object
#'
#' Creates a `LongOmicsTraj` object from a numeric molecular-data matrix
#' and sample-level clinical metadata.
#'
#' The input matrix should contain molecular features in rows and samples
#' in columns. The metadata should contain one row per sample. Sample IDs
#' are checked, aligned and stored in a `SummarizedExperiment`, which is
#' then placed inside a `MultiAssayExperiment`.
#'
#' @param expression A numeric matrix or matrix-like object. Rows represent
#'   molecular features and columns represent samples.
#' @param metadata A data frame containing one row per sample.
#' @param assay Character string giving the assay name. The default is
#'   `"transcriptomics"`.
#' @param sample_col Character string naming the sample identifier column
#'   in `metadata`. The default is `"sample_id"`.
#' @param subject_col Character string naming the participant identifier
#'   column in `metadata`. The default is `"subject_id"`.
#' @param visit_col Character string naming the visit column in `metadata`.
#'   The default is `"visit"`.
#' @param group_col Character string naming the clinical or treatment-group
#'   column in `metadata`. The default is `"group"`.
#' @param visit_levels Optional character vector giving the chronological
#'   order of visits. When supplied, the visit column is converted to an
#'   ordered factor.
#' @param time_values Optional named numeric vector mapping visit labels to
#'   numerical time. For example,
#'   `c("Baseline" = 0, "6 Months" = 6, "30 Months" = 30)`.
#' @param time_col Character string used for the numerical time column created
#'   from `time_values`. The default is `"time"`.
#' @param feature_type Character string describing the molecular features.
#'   The default is `"feature"`.
#'
#' @return A valid `LongOmicsTraj` object.
#'
#' @details
#' `lot_create()` performs the following steps:
#'
#' \enumerate{
#'   \item Checks that the expression data are numeric.
#'   \item Checks that feature and sample identifiers are available.
#'   \item Checks the required metadata columns.
#'   \item Aligns metadata rows to expression-matrix columns.
#'   \item Optionally defines visit order and numerical time.
#'   \item Creates a `SummarizedExperiment`.
#'   \item Creates a `MultiAssayExperiment`.
#'   \item Returns a valid `LongOmicsTraj` object.
#' }
#'
#' @examples
#' data("lot_glucold_expression")
#' data("lot_glucold_clinical")
#'
#' visits <- c(
#'   "Baseline",
#'   "6 Months",
#'   "30 Months"
#' )
#'
#' time_values <- c(
#'   "Baseline" = 0,
#'   "6 Months" = 6,
#'   "30 Months" = 30
#' )
#'
#' lot <- lot_create(
#'   expression = lot_glucold_expression,
#'   metadata = lot_glucold_clinical,
#'   assay = "transcriptomics",
#'   visit_levels = visits,
#'   time_values = time_values
#' )
#'
#' methods::is(
#'   lot,
#'   "LongOmicsTraj"
#' )
#'
#' names(
#'   MultiAssayExperiment::experiments(
#'     lot_mae(lot)
#'   )
#' )
#'
#' @export
lot_create <- function(
    expression,
    metadata,
    assay = "transcriptomics",
    sample_col = "sample_id",
    subject_col = "subject_id",
    visit_col = "visit",
    group_col = "group",
    visit_levels = NULL,
    time_values = NULL,
    time_col = "time",
    feature_type = "feature"
) {
    # ------------------------------------------------------------------------
    # Validate basic arguments
    # ------------------------------------------------------------------------

    # Normalise options
    .create_normalise_options(expression, metadata, assay, feature_type)
    # Prepare the expression matrix
    stage <- .create_prepare_the_expression_matrix(expression)
    expression <- stage$expression
    # Prepare and validate metadata
    stage <- .create_prepare_and_validate_metadata(
        metadata, sample_col,
        subject_col, visit_col, group_col
    )
    metadata <- stage$metadata
    # Compare expression and metadata sample IDs
    stage <- .create_compare_expression_and_metadata_sample_ids(
        expression,
        metadata, sample_col
    )
    metadata <- stage$metadata
    # Define visit order
    stage <- .create_define_visit_order(metadata, visit_col, visit_levels)
    metadata <- stage$metadata
    # Create numerical time
    stage <- .create_create_numerical_time(
        metadata, visit_col, time_values,
        time_col
    )
    metadata <- stage$metadata
    # Create feature metadata
    stage <- .create_create_feature_metadata(expression, feature_type)
    feature_data <- stage$feature_data
    # Create the SummarizedExperiment
    stage <- .create_create_the_summarizedexperiment(
        expression, metadata, assay,
        sample_col, feature_data
    )
    se <- stage$se
    # Create the MultiAssayExperiment
    stage <- .create_create_the_multiassayexperiment(assay, se)
    mae <- stage$mae
    object <- LongOmicsTraj(mae = mae)
    methods::validObject(object)
    object
}
