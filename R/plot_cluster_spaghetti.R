#' Plot clustered molecular-feature trajectories
#'
#' Creates one spaghetti plot per molecular-feature cluster. Individual
#' feature trajectories are coloured by their Ordinal Trajectory State,
#' while the cluster-level representative trajectory is shown in black.
#'
#' @param object A `LongOmicsTraj` object containing cluster relationships,
#'   gene-level OTS results, cluster trajectories and OTS metrics.
#' @param assay_name Name of the assay to display.
#' @param visits_vector Character vector giving visits in chronological order.
#' @param max_clusters Maximum number of clusters to plot.
#'
#' @return Invisibly returns a named list of `ggplot` objects.
#'
#' @examples
#' data(lot_glucold_ots)
#' visits <- c("Baseline", "6 Months", "30 Months")
#' clustered <- lot_from_clusters(lot_glucold_ots, "transcriptomics",
#'   visits = visits, k = 3L, overwrite = TRUE, verbose = FALSE
#' )
#' plots <- plot_cluster_spaghetti(clustered, "transcriptomics", visits, max_clusters = 1L)
#' @export
plot_cluster_spaghetti <- function(
  object,
  assay_name,
  visits_vector,
  max_clusters = 3L
) {
  # ---------------------------------------------------------------------------
  # Validate inputs
  # ---------------------------------------------------------------------------

  # Normalise options
  stage <- .spaghetti_normalise_options(object, assay_name, visits_vector, max_clusters)
  max_clusters <- stage$max_clusters
  experiments <- stage$experiments
  # Relationships
  stage <- .spaghetti_relationships(object, assay_name)
  rel_df <- stage$rel_df
  # Expression matrix and metadata
  stage <- .spaghetti_expression_matrix_and_metadata(assay_name, visits_vector, experiments)
  raw_mat <- stage$raw_mat
  meta_df <- stage$meta_df
  groups <- stage$groups
  # Build feature-level trajectory matrix
  stage <- .spaghetti_build_feature_level_trajectory_matrix(visits_vector, rel_df, raw_mat, meta_df, groups)
  traj_scaled <- stage$traj_scaled
  # Convert trajectories to long format
  stage <- .spaghetti_convert_trajectories_to_long_format(visits_vector, rel_df, traj_scaled)
  gene_long <- stage$gene_long
  # Add feature-level topology labels
  stage <- .join_feature_ots(object, gene_long)
  gene_long <- stage$gene_long
  # Cluster-centre trajectories
  stage <- .spaghetti_cluster_centre_trajectories(object, assay_name, visits_vector)
  vmm_df <- stage$vmm_df
  # Cluster metrics
  stage <- .spaghetti_cluster_metrics(object)
  metrics <- stage$metrics
  unique_clusters <- sort(unique(as.character(gene_long$cluster)))
  unique_clusters <- utils::head(unique_clusters, max_clusters)
  plot_list <- vector(mode = "list", length = length(unique_clusters))
  names(plot_list) <- unique_clusters
  for (cluster_value in unique_clusters) {
    cluster_genes <- dplyr::filter(gene_long, .data$cluster == .env$cluster_value)
    cluster_vmm <- dplyr::filter(vmm_df, .data$cluster == .env$cluster_value)
    topology_distribution <- dplyr::mutate(
      dplyr::count(dplyr::filter(cluster_genes, !is.na(.data$topology_label)),
        .data$topology_label,
        name = "n"
      ),
      pct = round(100 * .data$n / sum(.data$n), 1),
      label = paste0(.data$topology_label, " (", .data$pct, "%)")
    )
    cluster_genes <- dplyr::left_join(cluster_genes, topology_distribution[, c(
      "topology_label",
      "label"
    ), drop = FALSE], by = "topology_label")
    cluster_metrics <- dplyr::filter(metrics, as.character(.data$cluster_id) == .env$cluster_value)
    purity_value <- if (nrow(cluster_metrics) > 0L) {
      round(cluster_metrics$purity[[1L]], 2)
    } else {
      NA_real_
    }
    entropy_value <- if (nrow(cluster_metrics) > 0L) {
      round(cluster_metrics$entropy[[1L]], 2)
    } else {
      NA_real_
    }
    plot_object <- ggplot2::ggplot() +
      ggplot2::geom_line(
        data = cluster_genes, mapping = ggplot2::aes(
          x = .data$visit,
          y = .data$expression, group = .data$gene_id, colour = .data$label
        ), alpha = 0.4,
        linewidth = 0.5
      ) +
      ggplot2::geom_line(data = cluster_vmm, mapping = ggplot2::aes(
        x = .data$visit,
        y = .data$expression, group = .data$cluster
      ), colour = "black", linewidth = 1.5) +
      ggplot2::geom_point(data = cluster_vmm, mapping = ggplot2::aes(
        x = .data$visit,
        y = .data$expression
      ), colour = "black", size = 3) +
      ggplot2::scale_colour_brewer(
        palette = "Set2",
        na.value = "grey70"
      ) +
      ggplot2::labs(
        title = paste("Cluster:", cluster_value),
        subtitle = paste0(
          "n = ", dplyr::n_distinct(cluster_genes$gene_id), " | Purity = ",
          purity_value, " | Entropy = ", entropy_value
        ), x = "Visit", y = "Scaled expression",
        colour = "Topology (%)"
      ) +
      ggplot2::theme_minimal(base_size = 13) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(face = "bold"),
        axis.title = ggplot2::element_text(face = "bold"), legend.position = "right"
      )
    plot_list[[cluster_value]] <- plot_object
  }
  invisible(plot_list)
}
