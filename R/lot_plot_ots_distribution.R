#' Plot the distribution of Ordinal Trajectory States
#'
#' Summarises the proportion or number of molecular features assigned
#' to each Ordinal Trajectory State within each group.
#'
#' @param object A `LongOmicsTraj` object containing computed OTS results.
#' @param estimator Optional estimator name used to filter the OTS results.
#' @param type Either `"proportion"` or `"count"`.
#' @param palette Name of an RColorBrewer qualitative palette.
#'
#' @return A `ggplot` object.
#'
#' @export
#'
#' @examples
#' data("lot_glucold_ots")
#'
#' plot <- lot_plot_ots_distribution(
#'   object = lot_glucold_ots,
#'   estimator = "masigpro",
#'   type = "proportion"
#' )
#'
#' plot
lot_plot_ots_distribution <- function(
    object,
    estimator = NULL,
    type = c(
        "proportion",
        "count"
    ),
    palette = "Set3"
) {
    # Normalise options
    stage <- .distribution_normalise_options(object, type, palette)
    type <- stage$type
    # Validate OTS schema
    stage <- .distribution_validate_ots_schema(object)
    ots_data <- stage$ots_data
    # Filter estimator assignments
    stage <- .distribution_filter_estimator_assignments(estimator, ots_data)
    ots_data <- stage$ots_data
    # Select complete assignments
    stage <- .distribution_select_complete_assignments(ots_data)
    ots_data <- stage$ots_data
    # Summarise state frequencies
    stage <- .distribution_summarise_state_frequencies(type, ots_data)
    plot_data <- stage$plot_data
    y_scale <- stage$y_scale
    y_label <- stage$y_label
    ggplot2::ggplot(plot_data, ggplot2::aes(
        x = .data$group, y = .data$value,
        fill = .data$topology_label
    )) +
        ggplot2::geom_col(width = 0.72, colour = "white", linewidth = 0.25) +
        y_scale +
        ggplot2::scale_fill_brewer(
            palette = palette,
            name = "OTS"
        ) +
        ggplot2::labs(
            title = "Distribution of Ordinal Trajectory States",
            subtitle = if (is.null(estimator)) {
                NULL
            } else {
                paste("Estimator:", estimator)
            }, x = "Group", y = y_label
        ) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            axis.text.x = ggplot2::element_text(angle = 35, hjust = 1),
            panel.grid.minor = ggplot2::element_blank(),
            legend.position = "bottom"
        )
}
