# Internal steps for this workflow.
# Normalise options
.purity_normalise_options <- function(assignments, purity_threshold = 0.9) {
    if (
        !is.data.frame(assignments) &&
            !methods::is(assignments, "DataFrame")
    ) {
        stop(
            "`assignments` must be a data frame or S4Vectors DataFrame.",
            call. = FALSE
        )
    }

    assignments <- as.data.frame(
        assignments
    )

    required_columns <- c(
        "gene_id",
        "cluster",
        "group",
        "topology_label"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(assignments)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "Assignments are missing: ",
            paste(
                missing_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    if (
        length(purity_threshold) != 1L ||
            !is.numeric(purity_threshold) ||
            is.na(purity_threshold) ||
            !is.finite(purity_threshold) ||
            purity_threshold < 0 ||
            purity_threshold > 1
    ) {
        stop(
            "`purity_threshold` must be one finite number between 0 and 1.",
            call. = FALSE
        )
    }
    list(assignments = assignments)
}

# Remove incomplete assignments
.purity_remove_incomplete_assignments <- function(assignments) {
    assignments_complete <- assignments |>
        dplyr::filter(
            !is.na(gene_id),
            !is.na(cluster),
            !is.na(group),
            !is.na(topology_label)
        ) |>
        dplyr::mutate(
            gene_id = as.character(gene_id),
            group = as.character(group),
            topology_label = as.character(topology_label)
        )

    if (nrow(assignments_complete) == 0L) {
        stop(
            "No complete cluster and topology assignments were available.",
            call. = FALSE
        )
    }
    list(assignments_complete = assignments_complete)
}

# Ensure one topology label per feature, cluster and group
.purity_ensure_one_topology_label_per_feature_cluster_and_group <- function(
    assignments_complete
) {
    conflicting_assignments <- assignments_complete |>
        dplyr::distinct(
            gene_id,
            cluster,
            group,
            topology_label
        ) |>
        dplyr::count(
            gene_id,
            cluster,
            group,
            name = "n_topology_labels"
        ) |>
        dplyr::filter(
            n_topology_labels > 1L
        )

    if (nrow(conflicting_assignments) > 0L) {
        stop(
            "Some features have more than one topology label within the same ",
            "cluster and group.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Count topology classes
.purity_count_topology_classes <- function(assignments_complete) {
    topology_counts <- assignments_complete |>
        dplyr::distinct(
            gene_id,
            cluster,
            group,
            topology_label
        ) |>
        dplyr::count(
            cluster,
            group,
            topology_label,
            name = "topology_count"
        )
    list(topology_counts = topology_counts)
}

# Calculate purity and entropy for each cluster-group combination
.purity_summarise_groups <-
    function(purity_threshold = 0.9, topology_counts) {
        cluster_group_purity <- topology_counts |>
            dplyr::group_by(
                cluster,
                group
            ) |>
            dplyr::mutate(
                total_genes = sum(
                    topology_count
                ),
                proportion = topology_count /
                    total_genes
            ) |>
            dplyr::arrange(
                dplyr::desc(proportion),
                topology_label,
                .by_group = TRUE
            ) |>
            dplyr::summarise(
                n_genes = dplyr::first(
                    total_genes
                ),
                dominant_topology = dplyr::first(
                    topology_label
                ),
                dominant_count = dplyr::first(
                    topology_count
                ),
                purity = dplyr::first(
                    proportion
                ),
                entropy = -sum(
                    proportion * log(proportion)
                ),
                n_topologies = dplyr::n(),
                .groups = "drop"
            ) |>
            dplyr::mutate(
                normalised_entropy = dplyr::if_else(
                    n_topologies > 1L,
                    entropy / log(n_topologies),
                    0
                ),
                passes_purity =
                    purity >= purity_threshold
            )
        list(cluster_group_purity = cluster_group_purity)
    }

# Calculate overall summary statistics
.purity_calculate_overall_summary_statistics <- function(cluster_group_purity) {
    overall <- cluster_group_purity |>
        dplyr::summarise(
            minimum_purity = min(
                purity
            ),
            mean_purity = mean(
                purity
            ),
            weighted_purity = stats::weighted.mean(
                purity,
                w = n_genes
            ),
            passing_fraction = mean(
                passes_purity
            ),
            maximum_normalised_entropy = max(
                normalised_entropy
            ),
            n_cluster_group_combinations =
                dplyr::n(),
            .groups = "drop"
        )
    list(overall = overall)
}
