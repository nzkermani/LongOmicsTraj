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
#' plots <- plot_cluster_spaghetti(clustered, "transcriptomics", visits,
#'     max_clusters = 1L)
#' @export
plot_cluster_spaghetti <- function(
    object, assay_name, visits_vector,
    max_clusters = 3L
) {
    prepared <- .spaghetti_prepare_plot_data(
        object, assay_name, visits_vector, max_clusters
    )
    ids <- utils::head(
        sort(unique(as.character(prepared$genes$cluster))),
        prepared$max_clusters
    )
    plots <- lapply(ids, function(id) {
        .spaghetti_plot_cluster(
            id, prepared$genes, prepared$centres,
            prepared$metrics
        )
    })
    names(plots) <- ids
    invisible(plots)
}
