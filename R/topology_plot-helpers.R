# Internal steps for this workflow.
# Normalise options
.topology_plot_normalise_options <- function(
    object, value_type = c("scaled", "raw"), max_feature_lines = 50L,
    purity_threshold = 0.9,
    sort_by = c("cluster", "purity", "size", "dominant_topology")
) {
    value_type <- match.arg(
        value_type
    )

    sort_by <- match.arg(
        sort_by
    )

    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (!requireNamespace("patchwork", quietly = TRUE)) {
        stop(
            "Package `patchwork` is required for this plot.",
            call. = FALSE
        )
    }

    if (
        length(max_feature_lines) != 1L ||
            !is.numeric(max_feature_lines) ||
            is.na(max_feature_lines) ||
            max_feature_lines < 0L ||
            max_feature_lines != as.integer(max_feature_lines)
    ) {
        stop(
            "`max_feature_lines` must be one non-negative integer.",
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
            "`purity_threshold` must be between 0 and 1.",
            call. = FALSE
        )
    }
    list(value_type = value_type, sort_by = sort_by)
}

# Check required clustering results
.topology_plot_check_required_clustering_results <- function(object) {
    required_results <- c(
        "flexmix_gene_assignments",
        "flexmix_cluster_trajectories",
        "flexmix_ots_distribution",
        "flexmix_cluster_purity",
        "flexmix_trajectory_data"
    )

    missing_results <- setdiff(
        required_results,
        names(lot_results(object))
    )

    if (length(missing_results) > 0L) {
        stop(
            "FlexMix results are missing: ",
            paste(
                missing_results,
                collapse = ", "
            ),
            ". Run `lot_from_flexmix_clusters()` first.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Extract plotting tables
.topology_plot_extract_plotting_tables <- function(object) {
    assignments <- as.data.frame(
        lot_results(object)$flexmix_gene_assignments
    )

    cluster_trajectories <- as.data.frame(
        lot_results(object)$flexmix_cluster_trajectories
    )

    ots_distribution <- as.data.frame(
        lot_results(object)$flexmix_ots_distribution
    )

    purity_data <- as.data.frame(
        lot_results(object)$flexmix_cluster_purity
    )

    feature_trajectories <- as.data.frame(
        lot_results(object)$flexmix_trajectory_data
    )
    list(
        assignments = assignments, cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution,
        purity_data = purity_data, feature_trajectories = feature_trajectories
    )
}

# Select the study group
.topology_plot_select_the_study_group <- function(
    group = NULL, assignments,
    cluster_trajectories, ots_distribution, purity_data
) {
    available_groups <- unique(
        as.character(purity_data$group)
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

    purity_data <- purity_data |>
        dplyr::filter(
            as.character(.data$group) == .env$group
        )

    assignments <- assignments |>
        dplyr::filter(
            as.character(.data$group) == .env$group
        )

    cluster_trajectories <- cluster_trajectories |>
        dplyr::filter(
            as.character(.data$group) == .env$group
        )

    ots_distribution <- ots_distribution |>
        dplyr::filter(
            as.character(.data$group) == .env$group
        )

    if (nrow(purity_data) == 0L) {
        stop(
            "No FlexMix cluster results were found for group `",
            group,
            "`.",
            call. = FALSE
        )
    }
    list(
        group = group, purity_data = purity_data, assignments = assignments,
        cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution
    )
}

# Select clusters
.topology_plot_select_clusters <- function(clusters = NULL, purity_data) {
    available_clusters <- unique(
        as.character(purity_data$cluster)
    )

    if (!is.null(clusters)) {
        requested_clusters <- as.character(
            clusters
        )

        missing_clusters <- setdiff(
            requested_clusters,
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

        available_clusters <- intersect(
            requested_clusters,
            available_clusters
        )
    }

    if (length(available_clusters) == 0L) {
        stop(
            "No clusters remained for plotting.",
            call. = FALSE
        )
    }
    list(available_clusters = available_clusters)
}

# Subset cluster tables
.topology_plot_subset_cluster_tables <- function(
    assignments,
    cluster_trajectories, ots_distribution, purity_data, available_clusters
) {
    purity_data <- purity_data |>
        dplyr::filter(
            as.character(.data$cluster) %in%
                .env$available_clusters
        )

    assignments <- assignments |>
        dplyr::filter(
            as.character(.data$cluster) %in%
                .env$available_clusters
        )

    cluster_trajectories <- cluster_trajectories |>
        dplyr::filter(
            as.character(.data$cluster) %in%
                .env$available_clusters
        )

    ots_distribution <- ots_distribution |>
        dplyr::filter(
            as.character(.data$cluster) %in%
                .env$available_clusters
        )
    list(
        purity_data = purity_data, assignments = assignments,
        cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution
    )
}

# Order clusters
.topology_plot_order_clusters <- function(sort_by = c(
                                                "cluster", "purity",
                                                "size", "dominant_topology"
                                            ), purity_data) {
    if (sort_by == "purity") {
        purity_data <- purity_data |>
            dplyr::arrange(
                dplyr::desc(.data$purity)
            )
    } else if (sort_by == "size") {
        purity_data <- purity_data |>
            dplyr::arrange(
                dplyr::desc(.data$n_genes)
            )
    } else if (sort_by == "dominant_topology") {
        purity_data <- purity_data |>
            dplyr::arrange(
                .data$dominant_topology,
                dplyr::desc(.data$purity)
            )
    } else {
        cluster_labels <- as.character(purity_data$cluster)
        numeric_labels <- grepl(
            "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)$",
            cluster_labels
        )
        cluster_number <- rep(NA_real_, length(cluster_labels))
        cluster_number[numeric_labels] <- as.numeric(
            cluster_labels[numeric_labels]
        )

        if (all(is.finite(cluster_number))) {
            purity_data$cluster_number <-
                cluster_number

            purity_data <- purity_data |>
                dplyr::arrange(
                    .data$cluster_number
                )
        } else {
            purity_data <- purity_data |>
                dplyr::arrange(
                    as.character(.data$cluster)
                )
        }
    }
    list(purity_data = purity_data)
}

# Create cluster labels
.topology_plot_create_cluster_labels <- function(purity_data) {
    cluster_order <- as.character(
        purity_data$cluster
    )

    purity_lookup <- purity_data |>
        dplyr::transmute(
            cluster = as.character(.data$cluster),
            cluster_label = paste0(
                "Cluster ",
                .data$cluster,
                "  \u00b7  n = ",
                .data$n_genes,
                "  \u00b7  ",
                .data$dominant_topology,
                "  \u00b7  purity ",
                sprintf(
                    "%.1f%%",
                    100 * .data$purity
                )
            )
        )

    cluster_label_levels <- purity_lookup$cluster_label
    list(
        purity_lookup = purity_lookup,
        cluster_label_levels = cluster_label_levels
    )
}

# Join trajectory annotations
.topology_plot_join_trajectory_annotations <- function(
    assignments, cluster_trajectories, ots_distribution, feature_trajectories,
    purity_lookup
) {
    cluster_trajectories <- cluster_trajectories |>
        dplyr::mutate(
            cluster = as.character(.data$cluster)
        ) |>
        dplyr::left_join(
            purity_lookup,
            by = "cluster"
        )

    ots_distribution <- ots_distribution |>
        dplyr::mutate(
            cluster = as.character(.data$cluster)
        ) |>
        dplyr::left_join(
            purity_lookup,
            by = "cluster"
        )

    assignments <- assignments |>
        dplyr::mutate(
            gene_id = as.character(.data$gene_id),
            cluster = as.character(.data$cluster)
        )

    feature_trajectories <- feature_trajectories |>
        dplyr::mutate(
            gene_id = as.character(.data$gene_id)
        ) |>
        dplyr::inner_join(
            assignments |>
                dplyr::select(
                    dplyr::all_of(
                        c(
                            "gene_id",
                            "cluster"
                        )
                    )
                ) |>
                dplyr::distinct(),
            by = "gene_id"
        ) |>
        dplyr::left_join(
            purity_lookup,
            by = "cluster"
        )
    list(
        cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution,
        feature_trajectories = feature_trajectories
    )
}

# Prepare plotting scales
.topology_plot_prepare_plotting_scales <- function(
    value_type = c("scaled", "raw"), cluster_trajectories, ots_distribution,
    feature_trajectories, cluster_label_levels
) {
    cluster_trajectories$cluster_label <- factor(
        cluster_trajectories$cluster_label,
        levels = cluster_label_levels
    )

    ots_distribution$cluster_label <- factor(
        ots_distribution$cluster_label,
        levels = cluster_label_levels
    )

    feature_trajectories$cluster_label <- factor(
        feature_trajectories$cluster_label,
        levels = cluster_label_levels
    )

    trajectory_y <- if (value_type == "scaled") {
        "mean_clustering_value"
    } else {
        "mean_trajectory_value"
    }

    feature_y <- if (value_type == "scaled") {
        "clustering_value"
    } else {
        "mean_expression"
    }

    if (
        !trajectory_y %in%
            colnames(cluster_trajectories)
    ) {
        stop(
            "Cluster trajectory results do not contain `",
            trajectory_y,
            "`.",
            call. = FALSE
        )
    }
    list(
        cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution,
        feature_trajectories = feature_trajectories,
        trajectory_y = trajectory_y, feature_y = feature_y
    )
}

# Draw feature trajectories
.topology_plot_draw_feature_trajectories <- function(
    show_features = TRUE, max_feature_lines = 50L, seed = 1L,
    feature_trajectories,
    feature_y
) {
    trajectory_plot <- ggplot2::ggplot()

    if (
        isTRUE(show_features) &&
            max_feature_lines > 0L
    ) {
        selected_features <- withr::with_seed(
            as.integer(seed),
            feature_trajectories |>
                dplyr::distinct(
                    .data$cluster,
                    .data$gene_id
                ) |>
                dplyr::group_by(
                    .data$cluster
                ) |>
                dplyr::group_modify(
                    function(.x, .y) {
                        n_to_sample <- min(
                            max_feature_lines,
                            nrow(.x)
                        )

                        dplyr::slice_sample(
                            .x,
                            n = n_to_sample
                        )
                    }
                ) |>
                dplyr::ungroup()
        )


        feature_plot_data <- feature_trajectories |>
            dplyr::semi_join(
                selected_features,
                by = c(
                    "cluster",
                    "gene_id"
                )
            )

        trajectory_plot <- trajectory_plot +
            ggplot2::geom_line(
                data = feature_plot_data,
                ggplot2::aes(
                    x = .data$visit,
                    y = .data[[feature_y]],
                    group = .data$gene_id
                ),
                linewidth = 0.3,
                alpha = 0.12
            )
    }
    list(trajectory_plot = trajectory_plot)
}

# Draw cluster centres
.topology_plot_draw_cluster_centres <- function(value_type = c(
                                                    "scaled",
                                                    "raw"
                                                ), cluster_trajectories,
                                                    trajectory_y,
                                                    trajectory_plot) {
    trajectory_plot <- trajectory_plot +
        ggplot2::geom_line(
            data = cluster_trajectories,
            ggplot2::aes(
                x = .data$visit,
                y = .data[[trajectory_y]],
                group = .data$cluster
            ),
            linewidth = 1.15
        ) +
        ggplot2::geom_point(
            data = cluster_trajectories,
            ggplot2::aes(
                x = .data$visit,
                y = .data[[trajectory_y]]
            ),
            size = 2
        ) +
        ggplot2::facet_grid(
            rows = ggplot2::vars(
                .data[["cluster_label"]]
            ),
            scales = "free_y"
        ) +
        ggplot2::labs(
            title = "Representative cluster trajectories",
            x = "Visit",
            y = if (value_type == "scaled") {
                "Scaled trajectory"
            } else {
                "Estimated trajectory"
            }
        ) +
        ggplot2::theme_bw(
            base_size = 10
        ) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold"
            ),
            strip.text.y = ggplot2::element_text(
                angle = 0,
                hjust = 0
            ),
            axis.text.x = ggplot2::element_text(
                angle = 30,
                hjust = 1
            ),
            panel.grid.minor =
                ggplot2::element_blank()
        )
    list(trajectory_plot = trajectory_plot)
}

# Draw OTS composition
.topology_plot_draw_ots_composition <- function(
    purity_threshold = 0.9,
    ots_distribution
) {
    composition_plot <- ggplot2::ggplot(
        ots_distribution,
        ggplot2::aes(
            x = .data$proportion,
            y = stats::reorder(
                .data$topology_label,
                .data$proportion
            )
        )
    ) +
        ggplot2::geom_col(
            width = 0.7
        ) +
        ggplot2::geom_vline(
            xintercept = purity_threshold,
            linetype = "dashed",
            linewidth = 0.5
        ) +
        ggplot2::geom_text(
            ggplot2::aes(
                label = paste0(
                    .data$n_genes,
                    " (",
                    sprintf(
                        "%.1f%%",
                        100 * .data$proportion
                    ),
                    ")"
                )
            ),
            hjust = -0.08,
            size = 3
        ) +
        ggplot2::facet_grid(
            rows = ggplot2::vars(
                .data[["cluster_label"]]
            ),
            scales = "free_y"
        ) +
        ggplot2::scale_x_continuous(
            labels = scales::percent_format(),
            limits = c(
                0,
                1.12
            ),
            breaks = c(
                0,
                0.25,
                0.50,
                0.75,
                1
            )
        ) +
        ggplot2::labs(
            title = "Member trajectory topologies",
            x = "Within-cluster proportion",
            y = "OTS"
        ) +
        ggplot2::theme_bw(
            base_size = 10
        ) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold"
            ),
            strip.text.y =
                ggplot2::element_blank(),
            panel.grid.minor =
                ggplot2::element_blank()
        )
    list(composition_plot = composition_plot)
}
