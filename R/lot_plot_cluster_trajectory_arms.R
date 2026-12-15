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
    .arms_render_plot(plot_data, node_data, ncol)

}
