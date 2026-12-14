#' Plot trajectory topology profiles for fitted clusters
#'
#' Displays the representative longitudinal trajectory and the
#' within-cluster Ordinal Trajectory State composition for each selected
#' FlexMix cluster.
#'
#' The left-hand panel shows the representative cluster trajectory and,
#' optionally, the individual molecular-feature trajectories. The right-hand
#' panel shows the proportion of features assigned to each OTS class.
#'
#' @param object A `LongOmicsTraj` object containing FlexMix clustering
#'   results.
#' @param clusters Optional vector of cluster identifiers. By default, all
#'   clusters in the selected FlexMix solution are shown.
#' @param group Optional clinical group. When omitted, the group stored in the
#'   selected FlexMix results is used.
#' @param value_type Trajectory values to display: `"scaled"` uses the
#'   clustering values, while `"raw"` uses the original estimated trajectory
#'   values.
#' @param show_features Logical; display individual feature trajectories.
#' @param max_feature_lines Maximum number of individual feature trajectories
#'   drawn per cluster.
#' @param purity_threshold Reference purity threshold shown in the OTS panel.
#' @param sort_by Ordering of clusters: `"cluster"`, `"purity"`, `"size"` or
#'   `"dominant_topology"`.
#' @param seed Random seed used when subsampling feature trajectories.
#'
#' @return A `patchwork` plot object.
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
#' example_results$flexmix_gene_assignments <-
#'   S4Vectors::DataFrame(
#'     gene_id = c(
#'       "gene_1",
#'       "gene_2",
#'       "gene_3",
#'       "gene_4"
#'     ),
#'     cluster = c(
#'       "1",
#'       "1",
#'       "2",
#'       "2"
#'     ),
#'     group = "treated"
#'   )
#'
#' example_results$flexmix_cluster_trajectories <-
#'   S4Vectors::DataFrame(
#'     cluster = rep(
#'       c("1", "2"),
#'       each = 3
#'     ),
#'     group = "treated",
#'     visit = rep(
#'       c(
#'         "Baseline",
#'         "Month 6",
#'         "Month 12"
#'       ),
#'       times = 2
#'     ),
#'     mean_clustering_value = c(
#'       0, 1, 0,
#'       0, -1, 0.5
#'     ),
#'     mean_trajectory_value = c(
#'       5, 6, 5,
#'       5, 4, 5.5
#'     )
#'   )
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
#'       "down_up",
#'       "flat_flat"
#'     ),
#'     n_genes = c(
#'       3L,
#'       1L,
#'       3L,
#'       1L
#'     ),
#'     proportion = c(
#'       0.75,
#'       0.25,
#'       0.75,
#'       0.25
#'     )
#'   )
#'
#' example_results$flexmix_cluster_purity <-
#'   S4Vectors::DataFrame(
#'     cluster = c(
#'       "1",
#'       "2"
#'     ),
#'     group = "treated",
#'     n_genes = c(
#'       2L,
#'       2L
#'     ),
#'     dominant_topology = c(
#'       "up_down",
#'       "down_up"
#'     ),
#'     purity = c(
#'       0.75,
#'       0.75
#'     )
#'   )
#'
#' example_results$flexmix_trajectory_data <-
#'   S4Vectors::DataFrame(
#'     gene_id = rep(
#'       c(
#'         "gene_1",
#'         "gene_2",
#'         "gene_3",
#'         "gene_4"
#'       ),
#'       each = 3
#'     ),
#'     visit = rep(
#'       c(
#'         "Baseline",
#'         "Month 6",
#'         "Month 12"
#'       ),
#'       times = 4
#'     ),
#'     clustering_value = c(
#'       0, 1.1, 0.1,
#'       0, 0.9, -0.1,
#'       0, -1.1, 0.6,
#'       0, -0.9, 0.4
#'     ),
#'     mean_expression = c(
#'       5, 6.1, 5.1,
#'       5, 5.9, 4.9,
#'       5, 3.9, 5.6,
#'       5, 4.1, 5.4
#'     )
#'   )
#'
#' lot_results(example_object) <- example_results
#'
#' plot <- lot_plot_cluster_topology(
#'   object = example_object,
#'   group = "treated",
#'   show_features = FALSE
#' )
#'
#' plot
lot_plot_cluster_topology <- function(
    object,
    clusters = NULL,
    group = NULL,
    value_type = c("scaled", "raw"),
    show_features = TRUE,
    max_feature_lines = 50L,
    purity_threshold = 0.90,
    sort_by = c(
        "cluster",
        "purity",
        "size",
        "dominant_topology"
    ),
    seed = 1L
) {
    # Normalise options
    stage <- .topology_plot_normalise_options(
        object, value_type,
        max_feature_lines, purity_threshold, sort_by
    )
    value_type <- stage$value_type
    sort_by <- stage$sort_by
    # Check required clustering results
    .topology_plot_check_required_clustering_results(object)
    # Extract plotting tables
    stage <- .topology_plot_extract_plotting_tables(object)
    assignments <- stage$assignments
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    purity_data <- stage$purity_data
    feature_trajectories <- stage$feature_trajectories
    # Select the study group
    stage <- .topology_plot_select_the_study_group(
        group, assignments,
        cluster_trajectories, ots_distribution, purity_data
    )
    group <- stage$group
    purity_data <- stage$purity_data
    assignments <- stage$assignments
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    # Select clusters
    stage <- .topology_plot_select_clusters(clusters, purity_data)
    available_clusters <- stage$available_clusters
    # Subset cluster tables
    stage <- .topology_plot_subset_cluster_tables(
        assignments,
        cluster_trajectories, ots_distribution, purity_data, available_clusters
    )
    purity_data <- stage$purity_data
    assignments <- stage$assignments
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    # Order clusters
    stage <- .topology_plot_order_clusters(sort_by, purity_data)
    purity_data <- stage$purity_data
    # Create cluster labels
    stage <- .topology_plot_create_cluster_labels(purity_data)
    purity_lookup <- stage$purity_lookup
    cluster_label_levels <- stage$cluster_label_levels
    # Join trajectory annotations
    stage <- .topology_plot_join_trajectory_annotations(
        assignments,
        cluster_trajectories, ots_distribution, feature_trajectories,
        purity_lookup
    )
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    feature_trajectories <- stage$feature_trajectories
    # Prepare plotting scales
    stage <- .topology_plot_prepare_plotting_scales(
        value_type,
        cluster_trajectories, ots_distribution, feature_trajectories,
        cluster_label_levels
    )
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    feature_trajectories <- stage$feature_trajectories
    trajectory_y <- stage$trajectory_y
    feature_y <- stage$feature_y
    # Draw feature trajectories
    stage <- .topology_plot_draw_feature_trajectories(
        show_features,
        max_feature_lines, seed, feature_trajectories, feature_y
    )
    trajectory_plot <- stage$trajectory_plot
    # Draw cluster centres
    stage <- .topology_plot_draw_cluster_centres(
        value_type,
        cluster_trajectories, trajectory_y, trajectory_plot
    )
    trajectory_plot <- stage$trajectory_plot
    # Draw OTS composition
    stage <- .topology_plot_draw_ots_composition(
        purity_threshold,
        ots_distribution
    )
    composition_plot <- stage$composition_plot
    combined_plot <-
        trajectory_plot + composition_plot + patchwork::plot_layout(widths = c(
        1,
        1.25
    )) + patchwork::plot_annotation(title = paste0(
        "LongOmicsTraj cluster topology profile: ",
        group
    ), subtitle = paste0(
        "Representative trajectories are shown beside their member ",
        "OTS composition; the dashed line marks ", sprintf(
            "%.0f%%",
            100 * purity_threshold
        ),
        " purity."
    ))
    combined_plot
}
