# Internal steps for this workflow.
# Normalise options
.selection_normalise_options <- function(object) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        !"flexmix_model_comparison" %in%
            names(lot_results(object))
    ) {
        stop(
            "No FlexMix model-comparison results were found. ",
            "Run `lot_from_flexmix_clusters()` first.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Prepare comparison data and metrics
.selection_prepare_comparison_data_and_metrics <- function(
    object,
    metrics = c(
        "BIC", "weighted_purity", "passing_fraction",
        "minimum_cluster_size"
    )
) {
    comparison <- as.data.frame(
        lot_results(object)$flexmix_model_comparison
    )

    supported_metrics <- c(
        "BIC",
        "weighted_purity",
        "passing_fraction",
        "minimum_cluster_size",
        "minimum_purity",
        "mean_purity"
    )

    if (
        !is.character(metrics) ||
            length(metrics) == 0L ||
            anyNA(metrics) ||
            any(!nzchar(metrics))
    ) {
        stop(
            "`metrics` must contain one or more non-empty metric names.",
            call. = FALSE
        )
    }

    metrics <- unique(
        metrics
    )

    unsupported_metrics <- setdiff(
        metrics,
        supported_metrics
    )

    if (length(unsupported_metrics) > 0L) {
        stop(
            "Unsupported metrics: ",
            paste(
                unsupported_metrics,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    missing_metrics <- setdiff(
        metrics,
        colnames(comparison)
    )

    if (length(missing_metrics) > 0L) {
        stop(
            "Model-comparison results are missing: ",
            paste(
                missing_metrics,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    if (
        !"k" %in% colnames(comparison) ||
            !is.numeric(comparison$k)
    ) {
        stop(
            "Model-comparison results must contain a numeric `k` column.",
            call. = FALSE
        )
    }
    list(comparison = comparison, metrics = metrics)
}

# Validate selection thresholds
.selection_validate_selection_thresholds <- function(
    purity_threshold = 0.9, required_passing_fraction = 0.8,
    min_cluster_size = 5L,
    show_selected = TRUE
) {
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

    if (
        length(required_passing_fraction) != 1L ||
            !is.numeric(required_passing_fraction) ||
            is.na(required_passing_fraction) ||
            !is.finite(required_passing_fraction) ||
            required_passing_fraction < 0 ||
            required_passing_fraction > 1
    ) {
        stop(
            "`required_passing_fraction` must be between 0 and 1.",
            call. = FALSE
        )
    }

    if (
        length(min_cluster_size) != 1L ||
            !is.numeric(min_cluster_size) ||
            is.na(min_cluster_size) ||
            !is.finite(min_cluster_size) ||
            min_cluster_size < 1L ||
            min_cluster_size != as.integer(min_cluster_size)
    ) {
        stop(
            "`min_cluster_size` must be one positive integer.",
            call. = FALSE
        )
    }

    if (
        !is.logical(show_selected) ||
            length(show_selected) != 1L ||
            is.na(show_selected)
    ) {
        stop(
            "`show_selected` must be `TRUE` or `FALSE`.",
            call. = FALSE
        )
    }

    min_cluster_size <- as.integer(
        min_cluster_size
    )
    list(min_cluster_size = min_cluster_size)
}

# Build plotting data
.selection_build_plotting_data <- function(
    metrics = c(
        "BIC", "weighted_purity", "passing_fraction",
        "minimum_cluster_size"
    ),
    comparison
) {
    metric_labels <- c(
        BIC = "BIC \u00b7 lower is better",
        weighted_purity =
            "Weighted topology purity \u00b7 higher is better",
        passing_fraction =
            "Clusters passing purity rule \u00b7 higher is better",
        minimum_cluster_size =
            "Smallest cluster \u00b7 must remain adequate",
        minimum_purity =
            "Minimum cluster purity \u00b7 higher is better",
        mean_purity =
            "Mean cluster purity \u00b7 higher is better"
    )

    plot_data <- dplyr::bind_rows(
        lapply(
            metrics,
            function(metric_name) {
                data.frame(
                    k = comparison$k,
                    metric = metric_labels[[metric_name]],
                    metric_name = metric_name,
                    value = comparison[[metric_name]],
                    stringsAsFactors = FALSE
                )
            }
        )
    )

    plot_data$metric <- factor(
        plot_data$metric,
        levels = unname(
            metric_labels[
                metrics
            ]
        )
    )
    list(metric_labels = metric_labels, plot_data = plot_data)
}

# Build threshold annotations
.selection_build_threshold_annotations <- function(
    metrics = c(
        "BIC", "weighted_purity", "passing_fraction",
        "minimum_cluster_size"
    ),
    purity_threshold = 0.9, required_passing_fraction = 0.8,
    min_cluster_size = 5L,
    metric_labels, plot_data
) {
    threshold_data <- data.frame(
        metric = factor(
            character(0),
            levels = levels(
                plot_data$metric
            )
        ),
        threshold = numeric(0),
        stringsAsFactors = FALSE
    )

    if ("passing_fraction" %in% metrics) {
        threshold_data <- rbind(
            threshold_data,
            data.frame(
                metric = factor(
                    metric_labels[[
                        "passing_fraction"
                    ]],
                    levels = levels(
                        plot_data$metric
                    )
                ),
                threshold = required_passing_fraction,
                stringsAsFactors = FALSE
            )
        )
    }

    if ("minimum_cluster_size" %in% metrics) {
        threshold_data <- rbind(
            threshold_data,
            data.frame(
                metric = factor(
                    metric_labels[[
                        "minimum_cluster_size"
                    ]],
                    levels = levels(
                        plot_data$metric
                    )
                ),
                threshold = min_cluster_size,
                stringsAsFactors = FALSE
            )
        )
    }

    if ("minimum_purity" %in% metrics) {
        threshold_data <- rbind(
            threshold_data,
            data.frame(
                metric = factor(
                    metric_labels[[
                        "minimum_purity"
                    ]],
                    levels = levels(
                        plot_data$metric
                    )
                ),
                threshold = purity_threshold,
                stringsAsFactors = FALSE
            )
        )
    }
    list(threshold_data = threshold_data)
}

# Find selected resolution
.selection_find_selected_resolution <- function(object) {
    selected_k <- NULL

    if (
        "flexmix_selected_k" %in%
            names(lot_results(object))
    ) {
        selected_k <- as.integer(
            lot_results(object)$flexmix_selected_k
        )

        if (
            length(selected_k) != 1L ||
                is.na(selected_k)
        ) {
            selected_k <- NULL
        }
    }
    list(selected_k = selected_k)
}

# Draw comparison panels
.selection_draw_comparison_panels <- function(comparison, plot_data) {
    p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(
            x = .data$k,
            y = .data$value
        )
    ) +
        ggplot2::geom_line(
            linewidth = 0.8
        ) +
        ggplot2::geom_point(
            size = 2
        ) +
        ggplot2::facet_grid(
            rows = ggplot2::vars(
                .data$metric
            ),
            scales = "free_y"
        ) +
        ggplot2::scale_x_continuous(
            breaks = sort(
                unique(
                    comparison$k
                )
            )
        ) +
        ggplot2::labs(
            title = "Topology-aware cluster-resolution path",
            subtitle = paste0(
                "Likelihood fit, trajectory homogeneity and cluster size ",
                "are evaluated together."
            ),
            x = "Candidate number of clusters",
            y = NULL
        ) +
        ggplot2::theme_bw(
            base_size = 11
        ) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold"
            ),
            strip.text.y = ggplot2::element_text(
                angle = 0,
                hjust = 0
            ),
            panel.grid.minor =
                ggplot2::element_blank()
        )
    list(p = p)
}
