# Internal steps for this workflow.
# Normalise options
.distribution_normalise_options <- function(object, type = c(
                                                "proportion",
                                                "count"
                                            ), palette = "Set3") {
    type <- match.arg(
        type
    )

    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        !is.character(palette) ||
            length(palette) != 1L ||
            is.na(palette) ||
            !nzchar(palette)
    ) {
        stop(
            "`palette` must be one non-empty character string.",
            call. = FALSE
        )
    }
    list(type = type)
}

# Validate OTS schema
.distribution_validate_ots_schema <- function(object) {
    ots_data <- as.data.frame(
        lot_ots(object)
    )

    if (nrow(ots_data) == 0L) {
        stop(
            "No OTS results are stored in `object`. ",
            "Run `lot_map_to_ots()` first.",
            call. = FALSE
        )
    }

    required_columns <- c(
        "object_id",
        "group",
        "topology_label"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(ots_data)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "The OTS results are missing: ",
            paste(
                missing_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    list(ots_data = ots_data)
}

# Filter estimator assignments
.distribution_filter_estimator_assignments <- function(
    estimator = NULL,
    ots_data
) {
    if (!is.null(estimator)) {
        if (!"estimator" %in% colnames(ots_data)) {
            stop(
                "The OTS results do not contain an `estimator` column.",
                call. = FALSE
            )
        }

        available_estimators <- sort(
            unique(
                as.character(
                    ots_data$estimator[
                        !is.na(ots_data$estimator)
                    ]
                )
            )
        )

        available_estimators <- available_estimators[
            nzchar(available_estimators)
        ]

        if (!estimator %in% available_estimators) {
            stop(
                "Estimator `",
                estimator,
                "` was not found. Available estimators: ",
                paste(
                    available_estimators,
                    collapse = ", "
                ),
                call. = FALSE
            )
        }

        ots_data <- ots_data[
            as.character(ots_data$estimator) == estimator, ,
            drop = FALSE
        ]
    }
    list(ots_data = ots_data)
}

# Select complete assignments
.distribution_select_complete_assignments <- function(ots_data) {
    ots_data <- ots_data[
        !is.na(ots_data$group) &
            !is.na(ots_data$topology_label), ,
        drop = FALSE
    ]

    if (nrow(ots_data) == 0L) {
        stop(
            "No complete OTS results were available for plotting.",
            call. = FALSE
        )
    }
    list(ots_data = ots_data)
}

# Summarise state frequencies
.distribution_summarise_state_frequencies <- function(type = c(
                                                            "proportion",
                                                            "count"
                                                        ), ots_data) {
    plot_data <- ots_data |>
        dplyr::count(
            .data$group,
            .data$topology_label,
            name = "count"
        )

    if (type == "proportion") {
        plot_data <- plot_data |>
            dplyr::group_by(
                .data$group
            ) |>
            dplyr::mutate(
                value = .data$count /
                    sum(.data$count)
            ) |>
            dplyr::ungroup()

        y_scale <- ggplot2::scale_y_continuous(
            labels = scales::percent_format(),
            expand = ggplot2::expansion(
                mult = c(
                    0,
                    0.02
                )
            )
        )

        y_label <- "Proportion of molecular features"
    } else {
        plot_data$value <- plot_data$count

        y_scale <- ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(
                mult = c(
                    0,
                    0.05
                )
            )
        )

        y_label <- "Number of molecular features"
    }
    list(plot_data = plot_data, y_scale = y_scale, y_label = y_label)
}
