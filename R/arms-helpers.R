# Internal steps for this workflow.
# Normalise options
.arms_normalise_options <- function(object, top_n = NULL, min_proportion = 0) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        length(min_proportion) != 1L ||
            is.na(min_proportion) ||
            !is.numeric(min_proportion) ||
            min_proportion < 0 ||
            min_proportion > 1
    ) {
        stop(
            "`min_proportion` must be a number between 0 and 1.",
            call. = FALSE
        )
    }

    if (!is.null(top_n)) {
        if (
            length(top_n) != 1L ||
                is.na(top_n) ||
                !is.numeric(top_n) ||
                top_n < 1L ||
                top_n != as.integer(top_n)
        ) {
            stop(
                "`top_n` must be one positive integer or `NULL`.",
                call. = FALSE
            )
        }

        top_n <- as.integer(top_n)
    }

    if (
        is.null(lot_results(object)$cluster_ots_distribution)
    ) {
        stop(
            "No within-cluster OTS distribution was found. ",
            "Run `lot_from_clusters()` on an object containing feature-level ",
            "OTS results first.",
            call. = FALSE
        )
    }

    plot_data <- as.data.frame(
        lot_results(object)$cluster_ots_distribution
    )

    if (nrow(plot_data) == 0L) {
        stop(
            "The within-cluster OTS distribution is empty.",
            call. = FALSE
        )
    }

    required_columns <- c(
        "cluster_id",
        "group",
        "topology_label",
        "count",
        "proportion"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(plot_data)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "Cluster OTS results are missing: ",
            paste(
                missing_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    list(top_n = top_n, plot_data = plot_data)
}

# Filter clusters
.arms_filter_clusters <- function(clusters = NULL, plot_data) {
    available_clusters <- unique(
        as.character(plot_data$cluster_id)
    )

    if (!is.null(clusters)) {
        clusters <- unique(
            as.character(clusters)
        )

        missing_clusters <- setdiff(
            clusters,
            available_clusters
        )

        if (length(missing_clusters) > 0L) {
            warning(
                "These clusters were not found and will be omitted: ",
                paste(
                    missing_clusters,
                    collapse = ", "
                ),
                call. = FALSE
            )
        }

        clusters <- intersect(
            clusters,
            available_clusters
        )

        if (length(clusters) == 0L) {
            stop(
                "None of the requested clusters were found.",
                call. = FALSE
            )
        }

        plot_data <- plot_data |>
            dplyr::filter(
                .data$cluster_id %in% .env$clusters
            )

        plot_data$cluster_id <- factor(
            plot_data$cluster_id,
            levels = clusters
        )
    }
    list(plot_data = plot_data)
}

# Filter groups
.arms_filter_groups <- function(groups = NULL, plot_data) {
    available_groups <- unique(
        as.character(plot_data$group)
    )

    if (!is.null(groups)) {
        groups <- unique(
            as.character(groups)
        )

        missing_groups <- setdiff(
            groups,
            available_groups
        )

        if (length(missing_groups) > 0L) {
            warning(
                "These groups were not found and will be omitted: ",
                paste(
                    missing_groups,
                    collapse = ", "
                ),
                call. = FALSE
            )
        }

        groups <- intersect(
            groups,
            available_groups
        )

        if (length(groups) == 0L) {
            stop(
                "None of the requested groups were found.",
                call. = FALSE
            )
        }

        plot_data <- plot_data |>
            dplyr::filter(
                .data$group %in% .env$groups
            )

        plot_data$group <- factor(
            plot_data$group,
            levels = groups
        )
    }
    list(plot_data = plot_data)
}

# Apply minimum proportion and top-N filters
.arms_apply_minimum_proportion_and_top_n_filters <- function(
    top_n = NULL,
    min_proportion = 0, plot_data
) {
    plot_data <- plot_data |>
        dplyr::filter(
            !is.na(.data$cluster_id),
            !is.na(.data$group),
            !is.na(.data$topology_label),
            !is.na(.data$proportion),
            .data$proportion >= .env$min_proportion
        ) |>
        dplyr::group_by(
            .data$cluster_id,
            .data$group
        ) |>
        dplyr::arrange(
            dplyr::desc(.data$proportion),
            .data$topology_label,
            .by_group = TRUE
        )

    if (!is.null(top_n)) {
        plot_data <- plot_data |>
            dplyr::slice_head(
                n = top_n
            )
    }

    plot_data <- plot_data |>
        dplyr::ungroup()

    if (nrow(plot_data) == 0L) {
        stop(
            "No trajectory arms remained after filtering.",
            call. = FALSE
        )
    }
    list(plot_data = plot_data)
}

# Create panel identifiers and arm positions
.arms_create_panel_identifiers_and_arm_positions <- function(plot_data) {
    plot_data <- plot_data |>
        dplyr::mutate(
            panel_id = paste(
                .data$cluster_id,
                .data$group,
                sep = " | "
            )
        ) |>
        dplyr::group_by(
            .data$panel_id
        ) |>
        dplyr::arrange(
            dplyr::desc(.data$proportion),
            .data$topology_label,
            .by_group = TRUE
        ) |>
        dplyr::mutate(
            n_arms = dplyr::n(),
            arm_index = dplyr::row_number(),
            end_y = if (dplyr::n() == 1L) {
                0
            } else {
                seq(
                    from = 1,
                    to = -1,
                    length.out = dplyr::n()
                )
            }
        ) |>
        dplyr::ungroup()
    list(plot_data = plot_data)
}

# Build labels
.arms_build_labels <- function(
    show_counts = TRUE, show_percent = TRUE,
    plot_data
) {
    plot_data$arm_label <- as.character(
        plot_data$topology_label
    )

    if (isTRUE(show_counts)) {
        plot_data$arm_label <- paste0(
            plot_data$arm_label,
            "\n",
            "n = ",
            plot_data$count
        )
    }

    if (isTRUE(show_percent)) {
        percentage_label <- paste0(
            round(
                100 * plot_data$proportion,
                1
            ),
            "%"
        )

        if (isTRUE(show_counts)) {
            plot_data$arm_label <- paste0(
                plot_data$arm_label,
                " (",
                percentage_label,
                ")"
            )
        } else {
            plot_data$arm_label <- paste0(
                plot_data$arm_label,
                "\n",
                percentage_label
            )
        }
    }
    list(plot_data = plot_data)
}

# Calculate arrow width
.arms_calculate_arrow_width <- function(scale_width = TRUE, plot_data) {
    if (isTRUE(scale_width)) {
        plot_data$arm_width <- 0.7 +
            5 * plot_data$proportion
    } else {
        plot_data$arm_width <- 1.4
    }

    node_data <- plot_data |>
        dplyr::distinct(
            .data$panel_id,
            .data$cluster_id,
            .data$group
        ) |>
        dplyr::mutate(
            node_x = 0,
            node_y = 0
        )
    list(plot_data = plot_data, node_data = node_data)
}
