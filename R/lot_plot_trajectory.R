#' Plot longitudinal trajectories for selected molecular features
#'
#' Plots observed longitudinal measurements for one or more molecular
#' features across clinical groups. Individual-subject profiles, group
#' means, uncertainty intervals and assigned Ordinal Trajectory States
#' can be displayed.
#'
#' @param object A `LongOmicsTraj` object.
#' @param features Character vector of feature identifiers, such as gene
#'   symbols.
#' @param assay Name of the experiment in the `MultiAssayExperiment`.
#' @param assay_data Optional name of the matrix within the
#'   `SummarizedExperiment`. By default, the first available matrix is used.
#' @param groups Optional character vector of groups to display. By default,
#'   all available groups are included.
#' @param estimator Optional estimator used to retrieve OTS labels.
#' @param show_subjects Logical; if `TRUE`, individual-subject trajectories
#'   are displayed as faint lines.
#' @param summary One of `"mean_se"`, `"mean_ci"` or `"mean"`.
#' @param facet_scales Either `"free_y"` or `"fixed"`.
#' @param ncol Number of facet columns.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' data("lot_glucold_ots")
#'
#' lot_plot_trajectory(
#'   lot_glucold_ots,
#'   features = c("ATP2A3", "CAT"),
#'   groups = c(
#'     "ICS 30 months",
#'     "ICS 6 months then withdrawal",
#'     "Placebo"
#'   ),
#'   estimator = "masigpro",
#'   show_subjects = TRUE
#' )
lot_plot_trajectory <- function(
    object,
    features,
    assay = "transcriptomics",
    assay_data = NULL,
    groups = NULL,
    estimator = NULL,
    show_subjects = FALSE,
    summary = c("mean_se", "mean_ci", "mean"),
    facet_scales = c("free_y", "fixed"),
    ncol = NULL
) {
    # Normalise options
    stage <- .trajectory_normalise_options(summary, facet_scales)
    summary <- stage$summary
    facet_scales <- stage$facet_scales
    # Validate the input object
    stage <- .trajectory_validate_the_input_object(object, features)
    features <- stage$features
    # Extract the requested experiment
    stage <- .trajectory_extract_the_requested_experiment(
        object, assay,
        assay_data
    )
    expression_matrix <- stage$expression_matrix
    metadata <- stage$metadata
    # Validate metadata
    stage <- .trajectory_validate_metadata(expression_matrix, metadata)
    metadata <- stage$metadata
    # Validate requested features
    stage <- .trajectory_validate_requested_features(features,
        expression_matrix)
    features <- stage$features
    # Convert expression data to long format
    stage <- .trajectory_convert_expression_data_to_long_format(
        features,
        expression_matrix, metadata
    )
    expression_long <- stage$expression_long
    # Filter clinical groups
    stage <- .trajectory_filter_clinical_groups(groups, expression_long)
    groups <- stage$groups
    expression_long <- stage$expression_long
    # Calculate group summaries
    stage <- .trajectory_calculate_group_summaries(summary, expression_long)
    summary_data <- stage$summary_data
    # Add OTS labels to facets when one group is selected
    stage <-
        .trajectory_add_ots_labels_to_facets_when_one_group_is_selected(
        object, features, groups, estimator)
    feature_labels <- stage$feature_labels
    .trajectory_render_plot(expression_long, summary_data, features,
        show_subjects, summary, facet_scales, ncol, feature_labels)

}
