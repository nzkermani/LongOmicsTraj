#' Calculate topology purity within clusters
#'
#' Calculates the dominant Ordinal Trajectory State, topology purity
#' and entropy within each cluster and clinical group.
#'
#' Topology purity is defined as the proportion of features belonging to
#' the most frequent OTS class within a cluster-group combination.
#'
#' @param assignments A data frame containing feature-to-cluster assignments
#'   and feature-level OTS labels. Required columns are `gene_id`, `cluster`,
#'   `group` and `topology_label`.
#' @param purity_threshold Numeric value between 0 and 1 used to classify a
#'   cluster-group combination as sufficiently topology-homogeneous.
#'
#' @return An object of class `lot_cluster_purity` containing:
#' \describe{
#'   \item{cluster_group_purity}{
#'     Purity and entropy statistics for each cluster-group combination.
#'   }
#'   \item{overall}{
#'     Overall minimum, mean and weighted purity, passing fraction and
#'     maximum normalised entropy.
#'   }
#' }
#'
#' @export
#'
#' @examples
#' assignments <- data.frame(
#'   gene_id = paste0("G", 1:10),
#'   cluster = c(rep(1, 5), rep(2, 5)),
#'   group = "Withdrawal",
#'   topology_label = c(
#'     rep("up_down", 4),
#'     "flat_flat",
#'     rep("down_up", 5)
#'   )
#' )
#'
#' result <- lot_cluster_purity(
#'   assignments,
#'   purity_threshold = 0.90
#' )
#'
#' result$cluster_group_purity
#' result$overall
lot_cluster_purity <- function(
    assignments,
    purity_threshold = 0.90
) {
    # ------------------------------------------------------------------------
    # Validate inputs
    # ------------------------------------------------------------------------

    # Normalise options
    stage <- .purity_normalise_options(assignments, purity_threshold)
    assignments <- stage$assignments
    # Remove incomplete assignments
    stage <- .purity_remove_incomplete_assignments(assignments)
    assignments_complete <- stage$assignments_complete
    # Ensure one topology label per feature, cluster and group
    .purity_ensure_one_topology_label_per_feature_cluster_and_group(
        assignments_complete)
    # Count topology classes
    stage <- .purity_count_topology_classes(assignments_complete)
    topology_counts <- stage$topology_counts
    # Calculate purity and entropy for each cluster-group combination
    stage <-
        .purity_summarise_groups(purity_threshold, topology_counts)
    cluster_group_purity <- stage$cluster_group_purity
    # Calculate overall summary statistics
    stage <- .purity_calculate_overall_summary_statistics(cluster_group_purity)
    overall <- stage$overall
    out <- list(
        cluster_group_purity = cluster_group_purity, overall = overall,
        purity_threshold = purity_threshold
    )
    class(out) <- "lot_cluster_purity"
    out
}
