# Validation of feature-to-cluster evaluation inputs.

# Internal metrics validate columns stage.
.metrics_validate_columns <- function(cluster_map, gene_ots) {
    required_relationship_columns <- c(
        "child_id",
        "parent_id"
    )

    missing_relationship_columns <- setdiff(
        required_relationship_columns,
        colnames(cluster_map)
    )

    if (length(missing_relationship_columns) > 0L) {
        stop(
            "Cluster relationships are missing: ",
            paste(
                missing_relationship_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    required_ots_columns <- c(
        "object_id",
        "topology_label"
    )

    missing_ots_columns <- setdiff(
        required_ots_columns,
        colnames(gene_ots)
    )

    if (length(missing_ots_columns) > 0L) {
        stop(
            "Gene-level OTS results are missing: ",
            paste(
                missing_ots_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    invisible(NULL)
}
