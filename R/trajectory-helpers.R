# Internal steps for this workflow.
# Normalise options
.trajectory_normalise_options <- function(summary = c(
                                                "mean_se", "mean_ci",
                                                "mean"
                                            ), facet_scales = c("free_y",
                                                "fixed")) {
    summary <- match.arg(summary)
    facet_scales <- match.arg(facet_scales)
    list(summary = summary, facet_scales = facet_scales)
}

# Validate the input object
.trajectory_validate_the_input_object <- function(object, features) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        missing(features) ||
            length(features) == 0L ||
            anyNA(features)
    ) {
        stop(
            "Provide at least one valid feature in `features`.",
            call. = FALSE
        )
    }

    features <- unique(
        as.character(features)
    )
    list(features = features)
}

# Extract the requested experiment
.trajectory_extract_the_requested_experiment <- function(
    object,
    assay = "transcriptomics", assay_data = NULL
) {
    mae <- lot_mae(object)

    experiment_names <- names(
        MultiAssayExperiment::experiments(mae)
    )

    if (!assay %in% experiment_names) {
        stop(
            "Assay `", assay, "` was not found. Available assays: ",
            paste(experiment_names, collapse = ", "),
            call. = FALSE
        )
    }

    se <- MultiAssayExperiment::experiments(
        mae
    )[[assay]]

    available_matrices <- SummarizedExperiment::assayNames(
        se
    )

    if (length(available_matrices) == 0L) {
        stop(
            "The selected assay contains no data matrices.",
            call. = FALSE
        )
    }

    if (is.null(assay_data)) {
        assay_data <- available_matrices[[1L]]
    }

    if (!assay_data %in% available_matrices) {
        stop(
            "Data matrix `", assay_data,
            "` was not found. Available matrices: ",
            paste(available_matrices, collapse = ", "),
            call. = FALSE
        )
    }

    expression_matrix <- SummarizedExperiment::assay(
        se,
        assay_data
    )

    metadata <- as.data.frame(
        SummarizedExperiment::colData(se)
    )
    list(expression_matrix = expression_matrix, metadata = metadata)
}

# Validate metadata
.trajectory_validate_metadata <- function(expression_matrix, metadata) {
    required_metadata <- c(
        "sample_id",
        "subject_id",
        "visit",
        "group"
    )

    missing_metadata <- setdiff(
        required_metadata,
        colnames(metadata)
    )

    if (length(missing_metadata) > 0L) {
        stop(
            "Metadata are missing: ",
            paste(missing_metadata, collapse = ", "),
            call. = FALSE
        )
    }

    metadata$sample_id <- as.character(
        metadata$sample_id
    )

    if (!identical(
        colnames(expression_matrix),
        metadata$sample_id
    )) {
        metadata <- metadata[
            match(
                colnames(expression_matrix),
                metadata$sample_id
            ), ,
            drop = FALSE
        ]
    }

    if (
        anyNA(metadata$sample_id) ||
            !identical(
                colnames(expression_matrix),
                metadata$sample_id
            )
    ) {
        stop(
            "Expression samples could not be matched to the metadata.",
            call. = FALSE
        )
    }
    list(metadata = metadata)
}

# Validate requested features
.trajectory_validate_requested_features <- function(
    features,
    expression_matrix
) {
    missing_features <- setdiff(
        features,
        rownames(expression_matrix)
    )

    if (length(missing_features) > 0L) {
        warning(
            "These features were not found and will be omitted: ",
            paste(missing_features, collapse = ", "),
            call. = FALSE
        )
    }

    features <- intersect(
        features,
        rownames(expression_matrix)
    )

    if (length(features) == 0L) {
        stop(
            "None of the requested features were found.",
            call. = FALSE
        )
    }
    list(features = features)
}

# Convert expression data to long format
.trajectory_convert_expression_data_to_long_format <- function(
    features,
    expression_matrix, metadata
) {
    expression_long <- as.data.frame(
        expression_matrix[
            features, ,
            drop = FALSE
        ]
    ) |>
        tibble::rownames_to_column(
            "feature"
        ) |>
        tidyr::pivot_longer(
            cols = -dplyr::all_of("feature"),
            names_to = "sample_id",
            values_to = "value"
        ) |>
        dplyr::left_join(
            metadata |>
                dplyr::select(
                    dplyr::all_of(
                        c(
                            "sample_id",
                            "subject_id",
                            "visit",
                            "group"
                        )
                    )
                ),
            by = "sample_id"
        )

    # Preserve the visit order stored in the metadata.
    if (is.factor(metadata$visit)) {
        expression_long$visit <- factor(
            expression_long$visit,
            levels = levels(metadata$visit),
            ordered = is.ordered(metadata$visit)
        )
    }
    list(expression_long = expression_long)
}

# Filter clinical groups
.trajectory_filter_clinical_groups <- function(groups = NULL, expression_long) {
    available_groups <- unique(
        as.character(expression_long$group)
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
                paste(missing_groups, collapse = ", "),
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

        expression_long <- expression_long |>
            dplyr::filter(
                .data$group %in% .env$groups
            )

        expression_long$group <- factor(
            expression_long$group,
            levels = groups
        )
    }

    if (nrow(expression_long) == 0L) {
        stop(
            "No observations remained after filtering.",
            call. = FALSE
        )
    }
    list(groups = groups, expression_long = expression_long)
}

# Calculate group summaries
.trajectory_calculate_group_summaries <- function(summary = c(
                                                        "mean_se",
                                                        "mean_ci", "mean"
                                                    ), expression_long) {
    summary_data <- expression_long |>
        dplyr::group_by(
            .data$feature,
            .data$group,
            .data$visit
        ) |>
        dplyr::summarise(
            n = sum(!is.na(.data$value)),
            mean_value = mean(
                .data$value,
                na.rm = TRUE
            ),
            sd_value = stats::sd(
                .data$value,
                na.rm = TRUE
            ),
            se_value = dplyr::if_else(
                .data$n > 1L,
                .data$sd_value / sqrt(.data$n),
                0
            ),
            .groups = "drop"
        )

    if (summary == "mean_se") {
        summary_data <- summary_data |>
            dplyr::mutate(
                lower = .data$mean_value - .data$se_value,
                upper = .data$mean_value + .data$se_value
            )
    } else if (summary == "mean_ci") {
        summary_data <- summary_data |>
            dplyr::mutate(
                lower = .data$mean_value - 1.96 * .data$se_value,
                upper = .data$mean_value + 1.96 * .data$se_value
            )
    } else {
        summary_data <- summary_data |>
            dplyr::mutate(
                lower = .data$mean_value,
                upper = .data$mean_value
            )
    }
    list(summary_data = summary_data)
}

# Add OTS labels to facets when one group is selected
.trajectory_add_ots_labels_to_facets_when_one_group_is_selected <- function(
    object, features, groups = NULL, estimator = NULL
) {
    feature_labels <- stats::setNames(
        features,
        features
    )

    if (
        !is.null(groups) &&
            length(groups) == 1L &&
            nrow(as.data.frame(lot_ots(object))) > 0L
    ) {
        ots_data <- as.data.frame(
            lot_ots(object)
        )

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

            if (!estimator %in% available_estimators) {
                stop(
                    "Estimator `", estimator,
                    "` was not found. Available estimators: ",
                    paste(available_estimators, collapse = ", "),
                    call. = FALSE
                )
            }

            ots_data <- ots_data[
                ots_data$estimator == estimator, ,
                drop = FALSE
            ]
        }

        ots_labels <- ots_data |>
            dplyr::filter(
                .data$object_id %in% .env$features,
                .data$group == .env$groups[[1L]]
            ) |>
            dplyr::distinct(
                .data$object_id,
                .data$topology_label
            )

        if (nrow(ots_labels) > 0L) {
            feature_labels[
                ots_labels$object_id
            ] <- paste0(
                ots_labels$object_id,
                "\nOTS: ",
                ots_labels$topology_label
            )
        }
    }
    list(feature_labels = feature_labels)
}
