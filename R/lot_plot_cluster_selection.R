#' Plot topology-aware cluster selection
#'
#' Displays likelihood-based and topology-aware statistics across candidate
#' numbers of FlexMix clusters.
#'
#' @param object A `LongOmicsTraj` object containing FlexMix model-comparison
#'   results.
#' @param metrics Metrics to display. Supported values are `"BIC"`,
#'   `"weighted_purity"`, `"passing_fraction"`,
#'   `"minimum_cluster_size"`, `"minimum_purity"` and `"mean_purity"`.
#' @param purity_threshold Reference purity threshold.
#' @param required_passing_fraction Required fraction of clusters passing the
#'   purity rule.
#' @param min_cluster_size Minimum acceptable cluster size.
#' @param show_selected Logical; mark the selected cluster resolution.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' data("lot_glucold_ots")
#'
#' example_object <- lot_glucold_ots
#'
#' example_results <- lot_results(
#'   example_object
#' )
#'
#' example_results$flexmix_model_comparison <- S4Vectors::DataFrame(
#'   k = 2:4,
#'   BIC = c(540, 505, 512),
#'   weighted_purity = c(0.76, 0.91, 0.88),
#'   passing_fraction = c(0.50, 1.00, 0.75),
#'   minimum_cluster_size = c(18, 12, 6),
#'   minimum_purity = c(0.68, 0.87, 0.72),
#'   mean_purity = c(0.78, 0.92, 0.86)
#' )
#'
#' example_results$flexmix_selected_k <- 3L
#'
#' lot_results(example_object) <- example_results
#'
#' plot <- lot_plot_cluster_selection(
#'   object = example_object
#' )
#'
#' plot
lot_plot_cluster_selection <- function(
    object,
    metrics = c(
        "BIC",
        "weighted_purity",
        "passing_fraction",
        "minimum_cluster_size"
    ),
    purity_threshold = 0.90,
    required_passing_fraction = 0.80,
    min_cluster_size = 5L,
    show_selected = TRUE
) {
    # Normalise options
    .selection_normalise_options(object)
    # Prepare comparison data and metrics
    stage <- .selection_prepare_comparison_data_and_metrics(object, metrics)
    comparison <- stage$comparison
    metrics <- stage$metrics
    # Validate selection thresholds
    stage <- .selection_validate_selection_thresholds(
        purity_threshold,
        required_passing_fraction, min_cluster_size, show_selected
    )
    min_cluster_size <- stage$min_cluster_size
    # Build plotting data
    stage <- .selection_build_plotting_data(metrics, comparison)
    metric_labels <- stage$metric_labels
    plot_data <- stage$plot_data
    # Build threshold annotations
    stage <- .selection_build_threshold_annotations(
        metrics, purity_threshold,
        required_passing_fraction, min_cluster_size, metric_labels, plot_data
    )
    threshold_data <- stage$threshold_data
    # Find selected resolution
    stage <- .selection_find_selected_resolution(object)
    selected_k <- stage$selected_k
    # Draw comparison panels
    stage <- .selection_draw_comparison_panels(comparison, plot_data)
    p <- stage$p
    if (nrow(threshold_data) > 0L) {
        p <- p + ggplot2::geom_hline(
            data = threshold_data, ggplot2::aes(yintercept = .data$threshold),
            inherit.aes = FALSE, linetype = "dashed", linewidth = 0.5
        )
    }
    if (isTRUE(show_selected) && !is.null(selected_k)) {
        p <- p + ggplot2::geom_vline(
            xintercept = selected_k, linetype = "dotted",
            linewidth = 0.8
        ) +
            ggplot2::annotate(geom = "text", x = selected_k, y = Inf,
                label = paste0(
                "Selected k = ",
                selected_k
            ), vjust = 1.4, hjust = -0.08, size = 3.2)
    }
    p
}
