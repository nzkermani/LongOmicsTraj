#' Plot topology deviations within clusters
#'
#' Creates a PAMR-inspired nail plot showing how strongly each Ordinal
#' Trajectory State is enriched or depleted within each cluster compared
#' with its overall frequency.
#'
#' For topology `t` in cluster `c`, deviation is calculated as:
#'
#' \deqn{
#' D_{ct} = p_{ct} - p_t
#' }
#'
#' where `p_ct` is the within-cluster topology proportion and `p_t` is the
#' overall topology proportion.
#'
#' @param object A `LongOmicsTraj` object containing selected FlexMix
#'   clustering results.
#' @param clusters Optional vector of clusters to show.
#' @param group Optional clinical group.
#' @param min_abs_deviation Minimum absolute deviation required for display.
#' @param top_n Optional maximum number of topologies displayed per cluster.
#' @param sort_topologies Logical; order topologies by deviation within each
#'   cluster.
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
#' example_results$flexmix_ots_distribution <-
#'   S4Vectors::DataFrame(
#'     cluster = c(
#'       "1",
#'       "1",
#'       "2",
#'       "2"
#'     ),
#'     group = "treated",
#'     topology_label = c(
#'       "up_down",
#'       "flat_flat",
#'       "up_down",
#'       "flat_flat"
#'     ),
#'     n_genes = c(
#'       8L,
#'       2L,
#'       3L,
#'       7L
#'     ),
#'     proportion = c(
#'       0.8,
#'       0.2,
#'       0.3,
#'       0.7
#'     )
#'   )
#'
#' lot_results(example_object) <- example_results
#'
#' plot <- lot_plot_topology_deviation(
#'   object = example_object,
#'   group = "treated"
#' )
#'
#' plot
lot_plot_topology_deviation <- function(
    object,
    clusters = NULL,
    group = NULL,
    min_abs_deviation = 0,
    top_n = NULL,
    sort_topologies = TRUE
) {
    # Normalise options
    stage <- .deviation_normalise_options(object, min_abs_deviation, top_n)
    top_n <- stage$top_n
    # Extract OTS distributions
    stage <- .deviation_extract_ots_distributions(object)
    ots_distribution <- stage$ots_distribution
    # Select groups and clusters
    stage <- .deviation_select_groups_and_clusters(
        clusters, group,
        ots_distribution
    )
    group <- stage$group
    plot_data <- stage$plot_data
    # Calculate background frequencies
    stage <- .deviation_calculate_background_frequencies(plot_data)
    overall_distribution <- stage$overall_distribution
    # Complete cluster state combinations
    stage <- .deviation_complete_cluster_state_combinations(
        min_abs_deviation,
        plot_data, overall_distribution
    )
    plot_data <- stage$plot_data
    # Select displayed deviations
    stage <- .deviation_select_displayed_deviations(top_n, plot_data)
    plot_data <- stage$plot_data
    # Annotate cluster sizes
    stage <- .deviation_annotate_cluster_sizes(group, ots_distribution,
        plot_data)
    plot_data <- stage$plot_data
    # Order topology labels
    stage <- .deviation_order_topology_labels(sort_topologies, plot_data)
    plot_data <- stage$plot_data
    ggplot2::ggplot(plot_data, ggplot2::aes(y = topology_plot_label)) +
        ggplot2::geom_vline(
            xintercept = 0,
            linewidth = 0.5
        ) +
        ggplot2::geom_segment(ggplot2::aes(
            x = 0, xend = deviation, yend = topology_plot_label,
            linetype = direction
        ), linewidth = 0.8) +
        ggplot2::geom_point(ggplot2::aes(
            x = deviation,
            shape = direction
        ), size = 2.4) +
        ggplot2::geom_text(
            ggplot2::aes(
                x = deviation,
                label = scales::percent(deviation,
                    accuracy = 0.1
                )
            ),
            hjust = dplyr::if_else(plot_data$deviation >= 0, -0.15, 1.15),
            size = 3
        ) +
        ggplot2::facet_wrap(~cluster_label, scales = "free_y") +
        ggplot2::scale_x_continuous(
            labels = scales::percent_format(),
            expand = ggplot2::expansion(mult = c(0.15, 0.15))
        ) +
        ggplot2::labs(
            title = "Topology-deviation nail plot",
            subtitle = paste0(
                "Positive deviations indicate OTS enrichment within a ",
                "cluster; ",
                "negative deviations indicate depletion relative to the full ",
                "clustered feature set."
            ),
            x = "Cluster proportion u2212 overall proportion",
            y = "Ordinal Trajectory State",
            linetype = NULL, shape = NULL
        ) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            strip.text = ggplot2::element_text(face = "bold"),
            panel.grid.minor = ggplot2::element_blank(),
            panel.grid.major.y = ggplot2::element_blank(),
                legend.position = "bottom"
        )
}
