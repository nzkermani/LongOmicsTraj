#' Plot one clustered molecular-feature trajectory profile
#'
#' Creates a spaghetti plot for a single molecular-feature cluster.
#' Individual feature trajectories are coloured by their Ordinal Trajectory
#' State, while the representative cluster trajectory is displayed in
#' black.
#'
#' @param object A `LongOmicsTraj` object containing cluster relationships,
#'   gene-level OTS results, cluster trajectories and OTS metrics.
#' @param cluster_id Identifier of the cluster to display.
#' @param assay_name Name of the assay to display.
#' @param visits_vector Character vector giving visits in chronological order.
#'
#' @return A `ggplot` object.
#'
#' @examples
#' data(lot_glucold_ots)
#' visits <- c("Baseline", "6 Months", "30 Months")
#' clustered <- lot_from_clusters(lot_glucold_ots, "transcriptomics",
#'   visits = visits, k = 3L, overwrite = TRUE, verbose = FALSE
#' )
#' plot_cluster_spaghetti_single(clustered, "cluster_1",
#'     "transcriptomics", visits)
#' @export
plot_cluster_spaghetti_single <- function(
    object,
    cluster_id,
    assay_name,
    visits_vector
) {
    # ------------------------------------------------------------------------
    # Validate inputs
    # ------------------------------------------------------------------------

    # Normalise options
    stage <- .single_normalise_options(
        object, cluster_id, assay_name,
        visits_vector
    )
    cluster_id <- stage$cluster_id
    experiments <- stage$experiments
    # Relationships
    stage <- .single_relationships(object, cluster_id, assay_name)
    genes_in_cluster <- stage$genes_in_cluster
    # Expression matrix and metadata
    stage <- .single_expression_matrix_and_metadata(
        assay_name, visits_vector,
        experiments
    )
    raw_matrix <- stage$raw_matrix
    metadata <- stage$metadata
    groups <- stage$groups
    # Build the trajectory matrix
    stage <- .single_build_the_trajectory_matrix(
        cluster_id, visits_vector,
        genes_in_cluster, raw_matrix, metadata, groups
    )
    trajectory_scaled <- stage$trajectory_scaled
    # Convert trajectories to long format
    stage <- .single_convert_trajectories_to_long_format(
        cluster_id,
        visits_vector, trajectory_scaled
    )
    gene_long <- stage$gene_long
    # Add topology labels
    stage <- .join_feature_ots(object, gene_long)
    gene_long <- stage$gene_long
    # Cluster-centre trajectory
    stage <- .single_cluster_centre_trajectory(
        object, cluster_id, assay_name,
        visits_vector
    )
    vmm_data <- stage$vmm_data
    # Build topology labels
    stage <- .single_build_topology_labels(gene_long)
    gene_long <- stage$gene_long
    # Cluster metrics
    stage <- .single_cluster_metrics(object, cluster_id)
    purity_value <- stage$purity_value
    entropy_value <- stage$entropy_value
    plot_object <- ggplot2::ggplot() +
        ggplot2::geom_line(data = gene_long, mapping = ggplot2::aes(
            x = .data$visit,
            y = .data$expression, group = .data$gene_id, colour = .data$label
        ), alpha = 0.4, linewidth = 0.5) +
        ggplot2::geom_line(data = vmm_data, mapping = ggplot2::aes(
            x = .data$visit, y = .data$expression,
            group = .data$cluster
        ), colour = "black", linewidth = 1.5) +
        ggplot2::geom_point(
            data = vmm_data,
            mapping = ggplot2::aes(x = .data$visit, y = .data$expression),
            colour = "black", size = 3
        ) +
        ggplot2::scale_colour_brewer(palette = "Set2", na.value = "grey70") +
        ggplot2::labs(
            title = paste(
                "Cluster:",
                cluster_id
            ), subtitle = paste0(
                "n = ", dplyr::n_distinct(gene_long$gene_id), " | Purity = ",
                purity_value, " | Entropy = ", entropy_value
            ), x = "Visit", y = "Scaled expression",
            colour = "Topology (%)"
        ) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            axis.title = ggplot2::element_text(face = "bold"),
            legend.position = "right"
        )
    plot_object
}
