#' Plot trajectory arms within molecular-feature clusters
#'
#' Visualises the distribution of feature-level Ordinal Trajectory
#' States within each molecular-feature cluster. Each panel represents
#' one cluster and clinical group. Arrows emerge from a shared cluster node
#' and represent the distinct trajectory classes found inside that cluster.
#'
#' Arrow width is proportional to the fraction of clustered features
#' assigned to each trajectory class.
#'
#' @param object A `LongOmicsTraj` object containing
#'   `cluster_ots_distribution` results.
#' @param clusters Optional character vector of cluster identifiers to show.
#'   By default, all clusters are included.
#' @param groups Optional character vector of clinical or treatment groups
#'   to show. By default, all groups are included.
#' @param top_n Optional maximum number of trajectory arms displayed within
#'   each cluster-group panel. By default, all trajectory classes are shown.
#' @param min_proportion Minimum within-cluster trajectory proportion required
#'   for display. The default is `0`.
#' @param show_counts Logical; include feature counts in trajectory labels.
#' @param show_percent Logical; include percentages in trajectory labels.
#' @param scale_width Logical; scale arrow width by trajectory proportion.
#' @param ncol Number of facet columns.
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
#' example_results$cluster_ots_distribution <-
#'   S4Vectors::DataFrame(
#'     cluster_id = c(
#'       "cluster_1",
#'       "cluster_1",
#'       "cluster_2",
#'       "cluster_2"
#'     ),
#'     group = "treated",
#'     topology_label = c(
#'       "up_down",
#'       "flat_flat",
#'       "down_up",
#'       "flat_down"
#'     ),
#'     count = c(
#'       8L,
#'       2L,
#'       7L,
#'       3L
#'     ),
#'     proportion = c(
#'       0.8,
#'       0.2,
#'       0.7,
#'       0.3
#'     )
#'   )
#'
#' lot_results(example_object) <- example_results
#'
#' plot <- lot_plot_cluster_trajectory_arms(
#'   object = example_object,
#'   groups = "treated"
#' )
#'
#' plot
lot_plot_cluster_trajectory_arms <- function(
    object,
    clusters = NULL,
    groups = NULL,
    top_n = NULL,
    min_proportion = 0,
    show_counts = TRUE,
    show_percent = TRUE,
    scale_width = TRUE,
    ncol = NULL
) {
    # ------------------------------------------------------------------------
    # Validate input
    # ------------------------------------------------------------------------

    # Normalise options
    stage <- .arms_normalise_options(object, top_n, min_proportion)
    top_n <- stage$top_n
    plot_data <- stage$plot_data
    # Filter clusters
    stage <- .arms_filter_clusters(clusters, plot_data)
    plot_data <- stage$plot_data
    # Filter groups
    stage <- .arms_filter_groups(groups, plot_data)
    plot_data <- stage$plot_data
    # Apply minimum proportion and top-N filters
    stage <- .arms_apply_minimum_proportion_and_top_n_filters(
        top_n,
        min_proportion, plot_data
    )
    plot_data <- stage$plot_data
    # Create panel identifiers and arm positions
    stage <- .arms_create_panel_identifiers_and_arm_positions(plot_data)
    plot_data <- stage$plot_data
    # Build labels
    stage <- .arms_build_labels(show_counts, show_percent, plot_data)
    plot_data <- stage$plot_data
    # Calculate arrow width
    stage <- .arms_calculate_arrow_width(scale_width, plot_data)
    plot_data <- stage$plot_data
    node_data <- stage$node_data
    ggplot2::ggplot() +
        ggplot2::geom_segment(
            data = plot_data, ggplot2::aes(
                x = 0.08, y = 0,
                xend = 0.78, yend = .data$end_y, colour = .data$topology_label,
                linewidth = .data$arm_width
            ),
            lineend = "round", arrow = grid::arrow(length = grid::unit(
                0.16,
                "inches"
            ), type = "closed")
        ) +
        ggplot2::geom_point(
            data = node_data, ggplot2::aes(x = .data$node_x, y = .data$node_y),
            size = 8, shape = 21, fill = "grey20", colour = "grey20"
        ) +
        ggplot2::geom_text(
            data = node_data,
            ggplot2::aes(
                x = .data$node_x, y = .data$node_y - 0.28,
                label = .data$cluster_id
            ),
            fontface = "bold", size = 3.3
        ) +
        ggplot2::geom_label(
            data = plot_data, ggplot2::aes(
                x = 0.92,
                y = .data$end_y, label = .data$arm_label,
                    fill = .data$topology_label
            ), hjust = 0,
            colour = "white", fontface = "bold", size = 3.1, linewidth = 0,
            label.padding = grid::unit(
                0.16,
                "lines"
            ), show.legend = FALSE
        ) +
        ggplot2::facet_wrap(
            facets = ggplot2::vars(.data$panel_id),
            ncol = ncol
        ) +
        ggplot2::scale_x_continuous(limits = c(-0.18, 1.65), expand = c(
            0,
            0
        )) +
        ggplot2::scale_y_continuous(limits = c(-1.3, 1.3), expand = c(0, 0)) +
        ggplot2::scale_linewidth_identity() +
        ggplot2::labs(
            title = "Trajectory arms within molecular-feature clusters",
            subtitle = paste0(
                "One cluster may contain multiple longitudinal OTS patterns; ",
                "arrow width represents the within-cluster proportion."
            ), colour = "Trajectory class"
        ) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme_void(base_size = 11) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold",
                size = 13
            ), plot.subtitle = ggplot2::element_text(
                size = 10,
                margin = ggplot2::margin(b = 12)
            ),
            strip.text = ggplot2::element_text(face = "bold", size = 10),
            panel.spacing = grid::unit(
                1.3,
                "lines"
            ), legend.position = "bottom", plot.margin = ggplot2::margin(
                10, 75, 10,
                10
            )
        )
}
