# Internal steps for this workflow.
# Normalise options
.score_normalise_options <- function(purity) {
    if (inherits(purity, "lot_cluster_purity")) {
        purity_data <- purity$cluster_group_purity
    } else if (
        is.data.frame(purity) ||
            methods::is(purity, "DataFrame")
    ) {
        purity_data <- as.data.frame(
            purity
        )
    } else {
        stop(
            "`purity` must be a `lot_cluster_purity` object, a data frame, ",
            "or an S4Vectors DataFrame.",
            call. = FALSE
        )
    }

    purity_data <- as.data.frame(
        purity_data
    )

    required_columns <- c(
        "cluster",
        "group",
        "n_genes",
        "dominant_topology",
        "purity",
        "normalised_entropy",
        "passes_purity"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(purity_data)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "Purity results are missing: ",
            paste(
                missing_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    purity_data <- purity_data |>
        dplyr::filter(
            !is.na(cluster),
            !is.na(group),
            !is.na(dominant_topology),
            !is.na(purity),
            !is.na(n_genes)
        ) |>
        dplyr::mutate(
            group = as.character(group),
            dominant_topology = as.character(
                dominant_topology
            )
        )

    if (nrow(purity_data) == 0L) {
        stop(
            "No complete cluster-purity results were available.",
            call. = FALSE
        )
    }
    list(purity_data = purity_data)
}

# Validate optional model information
.score_validate_optional_model_information <- function(
    k = NULL,
    bic = NA_real_, aic = NA_real_, minimum_cluster_size = NA_integer_
) {
    if (!is.null(k)) {
        if (
            length(k) != 1L ||
                !is.numeric(k) ||
                is.na(k) ||
                !is.finite(k) ||
                k < 1L ||
                k != as.integer(k)
        ) {
            stop(
                "`k` must be one positive integer or `NULL`.",
                call. = FALSE
            )
        }

        k <- as.integer(k)
    }

    validate_optional_numeric <- function(value,
                                            argument_name) {
        if (
            length(value) != 1L ||
                !is.numeric(value) ||
                is.na(value)
        ) {
            if (
                length(value) == 1L &&
                    is.numeric(value) &&
                    is.na(value)
            ) {
                return(invisible(TRUE))
            }

            stop(
                "`",
                argument_name,
                "` must be one numeric value or `NA`.",
                call. = FALSE
            )
        }

        if (!is.finite(value)) {
            stop(
                "`",
                argument_name,
                "` must be finite or `NA`.",
                call. = FALSE
            )
        }

        invisible(TRUE)
    }

    validate_optional_numeric(
        bic,
        "bic"
    )

    validate_optional_numeric(
        aic,
        "aic"
    )

    if (
        length(minimum_cluster_size) != 1L ||
            !is.numeric(minimum_cluster_size) ||
            (
                !is.na(minimum_cluster_size) &&
                    (
                        !is.finite(minimum_cluster_size) ||
                            minimum_cluster_size < 1L ||
                            minimum_cluster_size !=
                                as.integer(minimum_cluster_size)
                    )
            )
    ) {
        stop(
            "`minimum_cluster_size` must be one positive integer or `NA`.",
            call. = FALSE
        )
    }

    if (!is.na(minimum_cluster_size)) {
        minimum_cluster_size <- as.integer(
            minimum_cluster_size
        )
    }
    list(k = k, minimum_cluster_size = minimum_cluster_size)
}

# Calculate topology diversity within each group
.score_calculate_topology_diversity_within_each_group <- function(
    purity,
    purity_data
) {
    group_summary <- purity_data |>
        dplyr::group_by(
            group
        ) |>
        dplyr::summarise(
            observed_clusters = dplyr::n_distinct(
                cluster
            ),
            unique_dominant_topologies =
                dplyr::n_distinct(
                    dominant_topology
                ),
            topology_coverage =
                unique_dominant_topologies /
                    observed_clusters,
            duplicate_topology_count =
                observed_clusters -
                    unique_dominant_topologies,
            duplicate_topology_fraction =
                duplicate_topology_count /
                    observed_clusters,
            minimum_purity = min(
                purity
            ),
            mean_purity = mean(
                purity
            ),
            weighted_purity =
                stats::weighted.mean(
                    purity,
                    w = n_genes
                ),
            passing_fraction = mean(
                passes_purity
            ),
            maximum_normalised_entropy = max(
                normalised_entropy
            ),
            mean_normalised_entropy = mean(
                normalised_entropy
            ),
            total_features = sum(
                n_genes
            ),
            .groups = "drop"
        )
    list(group_summary = group_summary)
}

# Identify repeated dominant topology labels
.score_identify_repeated_dominant_topology_labels <- function(purity_data) {
    topology_repetition <- purity_data |>
        dplyr::count(
            group,
            dominant_topology,
            name = "n_clusters"
        ) |>
        dplyr::arrange(
            group,
            dplyr::desc(n_clusters),
            dominant_topology
        ) |>
        dplyr::mutate(
            is_duplicated_topology =
                n_clusters > 1L
        )
    list(topology_repetition = topology_repetition)
}

# Calculate overall metrics
.score_calculate_overall_metrics <- function(
    purity, k = NULL, bic = NA_real_, aic = NA_real_,
    minimum_cluster_size = NA_integer_,
    purity_data
) {
    observed_cluster_group_panels <- nrow(
        purity_data
    )

    unique_group_topology_pairs <- purity_data |>
        dplyr::distinct(
            group,
            dominant_topology
        ) |>
        nrow()

    overall_topology_coverage <-
        unique_group_topology_pairs /
            observed_cluster_group_panels

    overall_duplicate_count <-
        observed_cluster_group_panels -
        unique_group_topology_pairs

    overall <- data.frame(
        requested_k = if (is.null(k)) {
            NA_integer_
        } else {
            k
        },
        observed_clusters = dplyr::n_distinct(
            purity_data$cluster
        ),
        n_groups = dplyr::n_distinct(
            purity_data$group
        ),
        n_cluster_group_panels =
            observed_cluster_group_panels,
        unique_dominant_topologies =
            dplyr::n_distinct(
                purity_data$dominant_topology
            ),
        unique_group_topology_pairs =
            unique_group_topology_pairs,
        topology_coverage =
            overall_topology_coverage,
        duplicate_topology_count =
            overall_duplicate_count,
        duplicate_topology_fraction =
            overall_duplicate_count /
                observed_cluster_group_panels,
        minimum_purity = min(
            purity_data$purity
        ),
        mean_purity = mean(
            purity_data$purity
        ),
        weighted_purity =
            stats::weighted.mean(
                purity_data$purity,
                w = purity_data$n_genes
            ),
        passing_fraction = mean(
            purity_data$passes_purity
        ),
        maximum_normalised_entropy = max(
            purity_data$normalised_entropy
        ),
        mean_normalised_entropy = mean(
            purity_data$normalised_entropy
        ),
        minimum_cluster_size =
            minimum_cluster_size,
        BIC = bic,
        AIC = aic,
        stringsAsFactors = FALSE
    )
    list(overall = overall)
}
