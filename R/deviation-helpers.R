# Internal steps for this workflow.
# Normalise options
.deviation_normalise_options <- function(
    object, min_abs_deviation = 0,
    top_n = NULL
) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        !"flexmix_ots_distribution" %in%
            names(lot_results(object))
    ) {
        stop(
            "No FlexMix OTS distribution was found. ",
            "Run `lot_from_flexmix_clusters()` first.",
            call. = FALSE
        )
    }

    if (
        length(min_abs_deviation) != 1L ||
            !is.numeric(min_abs_deviation) ||
            is.na(min_abs_deviation) ||
            !is.finite(min_abs_deviation) ||
            min_abs_deviation < 0 ||
            min_abs_deviation > 1
    ) {
        stop(
            "`min_abs_deviation` must be between 0 and 1.",
            call. = FALSE
        )
    }

    if (!is.null(top_n)) {
        if (
            length(top_n) != 1L ||
                !is.numeric(top_n) ||
                is.na(top_n) ||
                top_n < 1L ||
                top_n != as.integer(top_n)
        ) {
            stop(
                "`top_n` must be one positive integer or `NULL`.",
                call. = FALSE
            )
        }

        top_n <- as.integer(
            top_n
        )
    }
    list(top_n = top_n)
}

# Extract OTS distributions
.deviation_extract_ots_distributions <- function(object) {
    ots_distribution <- as.data.frame(
        lot_results(object)$flexmix_ots_distribution
    )

    required_columns <- c(
        "cluster",
        "group",
        "topology_label",
        "n_genes",
        "proportion"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(ots_distribution)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "FlexMix OTS results are missing: ",
            paste(
                missing_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    list(ots_distribution = ots_distribution)
}

# Select groups and clusters
.deviation_select_groups_and_clusters <- function(
    clusters = NULL,
    group = NULL, ots_distribution
) {
    available_groups <- unique(
        as.character(
            ots_distribution$group
        )
    )

    if (is.null(group)) {
        if (length(available_groups) != 1L) {
            stop(
                "Multiple groups are available. Select one using `group`.",
                call. = FALSE
            )
        }

        group <- available_groups[[1L]]
    }

    plot_data <- ots_distribution |>
        dplyr::filter(
            as.character(group) == .env$group
        ) |>
        dplyr::mutate(
            cluster = as.character(cluster),
            topology_label = as.character(
                topology_label
            )
        )

    if (!is.null(clusters)) {
        requested_clusters <- as.character(
            clusters
        )

        plot_data <- plot_data |>
            dplyr::filter(
                cluster %in%
                    requested_clusters
            )
    }

    if (nrow(plot_data) == 0L) {
        stop(
            "No OTS observations remained after filtering.",
            call. = FALSE
        )
    }
    list(group = group, plot_data = plot_data)
}

# Calculate background frequencies
.deviation_calculate_background_frequencies <- function(plot_data) {
    overall_distribution <- plot_data |>
        dplyr::group_by(
            topology_label
        ) |>
        dplyr::summarise(
            overall_count = sum(
                n_genes
            ),
            .groups = "drop"
        ) |>
        dplyr::mutate(
            overall_proportion =
                overall_count /
                    sum(overall_count)
        )
    list(overall_distribution = overall_distribution)
}

# Complete cluster state combinations
.deviation_complete_cluster_state_combinations <- function(
    min_abs_deviation = 0, plot_data, overall_distribution) {
    all_clusters <- unique(
        plot_data$cluster
    )

    all_topologies <- unique(
        plot_data$topology_label
    )

    complete_grid <- expand.grid(
        cluster = all_clusters,
        topology_label = all_topologies,
        stringsAsFactors = FALSE
    )

    plot_data <- complete_grid |>
        dplyr::left_join(
            plot_data |>
                dplyr::select(
                    cluster,
                    topology_label,
                    n_genes,
                    proportion
                ),
            by = c(
                "cluster",
                "topology_label"
            )
        ) |>
        dplyr::mutate(
            n_genes = dplyr::coalesce(
                n_genes,
                0L
            ),
            proportion = dplyr::coalesce(
                proportion,
                0
            )
        ) |>
        dplyr::left_join(
            overall_distribution,
            by = "topology_label"
        ) |>
        dplyr::mutate(
            deviation =
                proportion -
                    overall_proportion,
            direction = dplyr::if_else(
                deviation >= 0,
                "Enriched",
                "Depleted"
            )
        ) |>
        dplyr::filter(
            abs(deviation) >=
                min_abs_deviation
        )
    list(plot_data = plot_data)
}

# Select displayed deviations
.deviation_select_displayed_deviations <- function(top_n = NULL, plot_data) {
    if (!is.null(top_n)) {
        plot_data <- plot_data |>
            dplyr::group_by(
                cluster
            ) |>
            dplyr::slice_max(
                order_by = abs(deviation),
                n = top_n,
                with_ties = FALSE
            ) |>
            dplyr::ungroup()
    }

    if (nrow(plot_data) == 0L) {
        stop(
            "No topology deviations passed the requested filter.",
            call. = FALSE
        )
    }
    list(plot_data = plot_data)
}

# Annotate cluster sizes
.deviation_annotate_cluster_sizes <- function(
    group = NULL, ots_distribution,
    plot_data
) {
    cluster_sizes <- ots_distribution |>
        dplyr::filter(
            as.character(group) == .env$group
        ) |>
        dplyr::group_by(
            cluster
        ) |>
        dplyr::summarise(
            n_features = sum(
                n_genes
            ),
            .groups = "drop"
        ) |>
        dplyr::mutate(
            cluster = as.character(
                cluster
            ),
            cluster_label = paste0(
                "Cluster ",
                cluster,
                " u00b7 n = ",
                n_features
            )
        )

    plot_data <- plot_data |>
        dplyr::left_join(
            cluster_sizes,
            by = "cluster"
        )
    list(plot_data = plot_data)
}

# Order topology labels
.deviation_order_topology_labels <- function(
    sort_topologies = TRUE,
    plot_data
) {
    if (isTRUE(sort_topologies)) {
        plot_data <- plot_data |>
            dplyr::group_by(
                cluster
            ) |>
            dplyr::arrange(
                deviation,
                .by_group = TRUE
            ) |>
            dplyr::mutate(
                topology_plot_label = factor(
                    topology_label,
                    levels = unique(
                        topology_label
                    )
                )
            ) |>
            dplyr::ungroup()
    } else {
        plot_data$topology_plot_label <- factor(
            plot_data$topology_label,
            levels = sort(
                unique(
                    plot_data$topology_label
                )
            )
        )
    }
    list(plot_data = plot_data)
}
