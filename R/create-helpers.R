# Internal steps for this workflow.
# Normalise options
.create_normalise_options <- function(
    expression, metadata,
    assay = "transcriptomics", feature_type = "feature"
) {
    if (missing(expression)) {
        stop(
            "`expression` must be supplied.",
            call. = FALSE
        )
    }

    if (missing(metadata)) {
        stop(
            "`metadata` must be supplied.",
            call. = FALSE
        )
    }

    if (
        !is.character(assay) ||
            length(assay) != 1L ||
            is.na(assay) ||
            !nzchar(assay)
    ) {
        stop(
            "`assay` must be one non-empty character string.",
            call. = FALSE
        )
    }

    if (
        !is.character(feature_type) ||
            length(feature_type) != 1L ||
            is.na(feature_type) ||
            !nzchar(feature_type)
    ) {
        stop(
            "`feature_type` must be one non-empty character string.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Prepare the expression matrix
.create_prepare_the_expression_matrix <- function(expression) {
    expression <- as.matrix(expression)

    if (!is.numeric(expression)) {
        stop(
            "`expression` must be numeric.",
            call. = FALSE
        )
    }

    storage.mode(expression) <- "numeric"

    if (nrow(expression) == 0L) {
        stop(
            "`expression` contains no molecular features.",
            call. = FALSE
        )
    }

    if (ncol(expression) == 0L) {
        stop(
            "`expression` contains no samples.",
            call. = FALSE
        )
    }

    if (
        is.null(rownames(expression)) ||
            anyNA(rownames(expression)) ||
            any(!nzchar(rownames(expression)))
    ) {
        stop(
            "`expression` must have non-missing feature names as row names.",
            call. = FALSE
        )
    }

    if (anyDuplicated(rownames(expression))) {
        duplicated_features <- unique(
            rownames(expression)[duplicated(rownames(expression))]
        )

        stop(
            "Duplicated feature names were found in `expression`: ",
            paste(utils::head(duplicated_features, 10L), collapse = ", "),
            if (length(duplicated_features) > 10L) " ..." else "",
            call. = FALSE
        )
    }

    if (
        is.null(colnames(expression)) ||
            anyNA(colnames(expression)) ||
            any(!nzchar(colnames(expression)))
    ) {
        stop(
            "`expression` must have non-missing sample IDs as column names.",
            call. = FALSE
        )
    }

    if (anyDuplicated(colnames(expression))) {
        duplicated_samples <- unique(
            colnames(expression)[duplicated(colnames(expression))]
        )

        stop(
            "Duplicated sample IDs were found in `expression`: ",
            paste(utils::head(duplicated_samples, 10L), collapse = ", "),
            if (length(duplicated_samples) > 10L) " ..." else "",
            call. = FALSE
        )
    }

    if (any(!is.finite(expression), na.rm = TRUE)) {
        stop(
            "`expression` contains non-finite values such as Inf or -Inf.",
            call. = FALSE
        )
    }

    # Missing values can be valid in some omics datasets, so report but do not
    # stop.
    if (anyNA(expression)) {
        warning(
            "`expression` contains missing values. ",
            "Confirm that the selected estimator can handle them.",
            call. = FALSE
        )
    }
    list(expression = expression)
}

# Prepare and validate metadata
.create_prepare_and_validate_metadata <- function(
    metadata, sample_col = "sample_id", subject_col = "subject_id",
    visit_col = "visit",
    group_col = "group"
) {
    metadata <- S4Vectors::DataFrame(metadata)

    if (nrow(metadata) == 0L) {
        stop(
            "`metadata` contains no samples.",
            call. = FALSE
        )
    }

    required_columns <- c(
        sample_col,
        subject_col,
        visit_col,
        group_col
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(metadata)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "`metadata` is missing the following required columns: ",
            paste(missing_columns, collapse = ", "),
            call. = FALSE
        )
    }

    metadata[[sample_col]] <- as.character(
        metadata[[sample_col]]
    )

    metadata[[subject_col]] <- as.character(
        metadata[[subject_col]]
    )

    metadata[[visit_col]] <- as.character(
        metadata[[visit_col]]
    )

    metadata[[group_col]] <- as.character(
        metadata[[group_col]]
    )

    if (
        anyNA(metadata[[sample_col]]) ||
            any(!nzchar(metadata[[sample_col]]))
    ) {
        stop(
            "`metadata$", sample_col,
            "` contains missing or empty sample IDs.",
            call. = FALSE
        )
    }

    if (anyDuplicated(metadata[[sample_col]])) {
        duplicated_metadata_samples <- unique(
            metadata[[sample_col]][duplicated(metadata[[sample_col]])]
        )

        stop(
            "Duplicated sample IDs were found in `metadata$", sample_col, "`: ",
            paste(
                utils::head(duplicated_metadata_samples, 10L),
                collapse = ", "
            ),
            if (length(duplicated_metadata_samples) > 10L) " ..." else "",
            call. = FALSE
        )
    }
    list(metadata = metadata)
}

# Compare expression and metadata sample IDs
.create_compare_expression_and_metadata_sample_ids <- function(
    expression,
    metadata, sample_col = "sample_id"
) {
    expression_samples <- colnames(expression)
    metadata_samples <- metadata[[sample_col]]

    missing_from_metadata <- setdiff(
        expression_samples,
        metadata_samples
    )

    missing_from_expression <- setdiff(
        metadata_samples,
        expression_samples
    )

    if (
        length(missing_from_metadata) > 0L ||
            length(missing_from_expression) > 0L
    ) {
        error_lines <- c(
            "Expression and metadata sample IDs do not match.",
            paste0(
                "Expression matrix: ",
                length(expression_samples),
                " samples."
            ),
            paste0(
                "Metadata: ",
                length(metadata_samples),
                " rows."
            )
        )

        if (length(missing_from_metadata) > 0L) {
            error_lines <- c(
                error_lines,
                paste0(
                    "Missing from metadata: ",
                    paste(
                        utils::head(missing_from_metadata, 10L),
                        collapse = ", "
                    ),
                    if (length(missing_from_metadata) > 10L) " ..." else ""
                )
            )
        }

        if (length(missing_from_expression) > 0L) {
            error_lines <- c(
                error_lines,
                paste0(
                    "Missing from expression matrix: ",
                    paste(
                        utils::head(missing_from_expression, 10L),
                        collapse = ", "
                    ),
                    if (length(missing_from_expression) > 10L) " ..." else ""
                )
            )
        }

        stop(
            paste(error_lines, collapse = "\n"),
            call. = FALSE
        )
    }

    # Reorder metadata to match the expression matrix exactly.
    metadata <- metadata[
        match(
            expression_samples,
            metadata[[sample_col]]
        ), ,
        drop = FALSE
    ]

    rownames(metadata) <- metadata[[sample_col]]

    stopifnot(
        identical(
            colnames(expression),
            metadata[[sample_col]]
        )
    )
    list(metadata = metadata)
}

# Define visit order
.create_define_visit_order <- function(
    metadata, visit_col = "visit",
    visit_levels = NULL
) {
    if (!is.null(visit_levels)) {
        if (
            !is.character(visit_levels) ||
                length(visit_levels) == 0L ||
                anyNA(visit_levels) ||
                any(!nzchar(visit_levels))
        ) {
            stop(
                "`visit_levels` must be a non-empty character vector.",
                call. = FALSE
            )
        }

        observed_visits <- unique(
            metadata[[visit_col]]
        )

        unknown_visits <- setdiff(
            observed_visits,
            visit_levels
        )

        if (length(unknown_visits) > 0L) {
            stop(
                "The following observed visits are absent from ",
                "`visit_levels`: ",
                paste(unknown_visits, collapse = ", "),
                call. = FALSE
            )
        }

        metadata[[visit_col]] <- factor(
            metadata[[visit_col]],
            levels = visit_levels,
            ordered = TRUE
        )
    }
    list(metadata = metadata)
}

# Create numerical time
.create_create_numerical_time <- function(
    metadata, visit_col = "visit",
    time_values = NULL, time_col = "time"
) {
    if (!is.null(time_values)) {
        if (
            !is.numeric(time_values) ||
                is.null(names(time_values)) ||
                anyNA(names(time_values)) ||
                any(!nzchar(names(time_values)))
        ) {
            stop(
                "`time_values` must be a named numeric vector.",
                call. = FALSE
            )
        }

        visit_labels <- as.character(
            metadata[[visit_col]]
        )

        missing_time_values <- setdiff(
            unique(visit_labels),
            names(time_values)
        )

        if (length(missing_time_values) > 0L) {
            stop(
                "`time_values` does not define numerical time for: ",
                paste(missing_time_values, collapse = ", "),
                call. = FALSE
            )
        }

        metadata[[time_col]] <- unname(
            time_values[visit_labels]
        )

        if (anyNA(metadata[[time_col]])) {
            stop(
                "Numerical time could not be assigned to every sample.",
                call. = FALSE
            )
        }
    }
    list(metadata = metadata)
}

# Create feature metadata
.create_create_feature_metadata <- function(
    expression,
    feature_type = "feature"
) {
    feature_data <- S4Vectors::DataFrame(
        object_id = rownames(expression),
        object_type = rep(
            feature_type,
            nrow(expression)
        ),
        row.names = rownames(expression)
    )
    list(feature_data = feature_data)
}

# Create the SummarizedExperiment
.create_create_the_summarizedexperiment <- function(
    expression, metadata, assay = "transcriptomics", sample_col = "sample_id",
    feature_data
) {
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = stats::setNames(
            list(expression),
            assay
        ),
        rowData = feature_data,
        colData = S4Vectors::DataFrame(
            metadata,
            row.names = metadata[[sample_col]]
        )
    )
    list(se = se)
}

# Create the MultiAssayExperiment
.create_create_the_multiassayexperiment <- function(
    assay = "transcriptomics",
    se
) {
    mae <- MultiAssayExperiment::MultiAssayExperiment(
        experiments =
            MultiAssayExperiment::ExperimentList(
                stats::setNames(
                    list(se),
                    assay
                )
            )
    )
    list(mae = mae)
}
