#' Calculate a topology-aware cluster score
#'
#' Summarises topology purity, dominant-topology diversity and duplication
#' for a fitted clustering solution.
#'
#' This function complements likelihood-based criteria such as BIC by asking
#' whether the fitted clusters represent distinct longitudinal trajectory
#' behaviours. A solution with many clusters but few unique dominant
#' topologies has low topology coverage and may reflect over-partitioning.
#'
#' @param purity A `lot_cluster_purity` object returned by
#'   [lot_cluster_purity()], or a data frame containing cluster-level purity
#'   results.
#' @param k Optional requested number of clusters.
#' @param bic Optional BIC value for the fitted clustering solution.
#' @param aic Optional AIC value for the fitted clustering solution.
#' @param minimum_cluster_size Optional size of the smallest fitted cluster.
#'
#' @return An object of class `lot_cluster_topology_score` containing:
#' \describe{
#'   \item{group_summary}{
#'     Topology diversity and duplication statistics for each clinical group.
#'   }
#'   \item{overall}{
#'     Overall topology-aware summary of the clustering solution.
#'   }
#' }
#'
#' @details
#' For each clinical group, topology coverage is defined as:
#'
#' \deqn{
#'   \text{topology coverage}
#'   =
#'   \frac{\text{number of unique dominant topologies}}
#'        {\text{number of observed clusters}}
#' }
#'
#' A value of 1 indicates that every cluster has a different dominant
#' topology. Lower values indicate that multiple clusters share the same
#' dominant trajectory behaviour.
#'
#' The duplicate topology count is:
#'
#' \deqn{
#'   \text{number of clusters}
#'   -
#'   \text{number of unique dominant topologies}
#' }
#'
#' The function reports purity and coverage separately. It does not yet
#' combine BIC and topology metrics into a single weighted score.
#'
#' @export
#'
#' @examples
#' assignments <- data.frame(
#'   gene_id = paste0("G", 1:12),
#'   cluster = c(
#'     rep(1, 4),
#'     rep(2, 4),
#'     rep(3, 4)
#'   ),
#'   group = "Withdrawal",
#'   topology_label = c(
#'     rep("flat_flat", 4),
#'     rep("flat_flat", 3),
#'     "flat_up",
#'     rep("down_up", 4)
#'   )
#' )
#'
#' purity <- lot_cluster_purity(
#'   assignments,
#'   purity_threshold = 0.90
#' )
#'
#' score <- lot_cluster_topology_score(
#'   purity,
#'   k = 3,
#'   bic = 125.4,
#'   minimum_cluster_size = 4
#' )
#'
#' score$group_summary
#' score$overall
lot_cluster_topology_score <- function(
    purity,
    k = NULL,
    bic = NA_real_,
    aic = NA_real_,
    minimum_cluster_size = NA_integer_
) {
    # ------------------------------------------------------------------------
    # Validate and extract purity results
    # ------------------------------------------------------------------------

    # Normalise options
    stage <- .score_normalise_options(purity)
    purity_data <- stage$purity_data
    # Validate optional model information
    stage <- .score_validate_optional_model_information(
        k, bic, aic,
        minimum_cluster_size
    )
    k <- stage$k
    minimum_cluster_size <- stage$minimum_cluster_size
    # Calculate topology diversity within each group
    stage <- .score_calculate_topology_diversity_within_each_group(
        purity,
        purity_data
    )
    group_summary <- stage$group_summary
    # Identify repeated dominant topology labels
    stage <- .score_identify_repeated_dominant_topology_labels(purity_data)
    topology_repetition <- stage$topology_repetition
    # Calculate overall metrics
    stage <- .score_calculate_overall_metrics(
        purity, k, bic, aic,
        minimum_cluster_size, purity_data
    )
    overall <- stage$overall
    out <- list(
        group_summary = group_summary,
            topology_repetition = topology_repetition,
        overall = overall
    )
    class(out) <- "lot_cluster_topology_score"
    out
}
