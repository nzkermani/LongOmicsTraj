# Internal steps for this workflow.
# Normalise options
.show_normalise_options <- function(object) {
    mae <- lot_mae(object)

    experiments <- MultiAssayExperiment::experiments(
        mae
    )

    assay_names <- names(experiments)

    if (is.null(assay_names)) {
        assay_names <- character(0)
    }
    list(experiments = experiments, assay_names = assay_names)
}

# Summarise dimensions across assays
.show_summarise_dimensions_across_assays <- function(experiments) {
    feature_counts <- vapply(
        experiments,
        nrow,
        integer(1)
    )

    sample_counts <- vapply(
        experiments,
        ncol,
        integer(1)
    )

    total_features <- sum(
        feature_counts,
        na.rm = TRUE
    )

    unique_samples <- unique(
        unlist(
            lapply(
                experiments,
                colnames
            ),
            use.names = FALSE
        )
    )

    total_samples <- length(
        unique_samples
    )
    list(
        feature_counts = feature_counts, sample_counts = sample_counts,
        total_features = total_features,
        total_samples = total_samples
    )
}

# Extract metadata from the first assay
.show_extract_metadata_from_the_first_assay <- function(experiments) {
    metadata <- NULL

    if (length(experiments) > 0L) {
        metadata <- as.data.frame(
            SummarizedExperiment::colData(
                experiments[[1L]]
            )
        )
    }

    subject_values <- character(0)
    visit_values <- character(0)
    group_values <- character(0)

    if (!is.null(metadata)) {
        if ("subject_id" %in% colnames(metadata)) {
            subject_values <- unique(
                as.character(
                    metadata$subject_id[
                        !is.na(metadata$subject_id)
                    ]
                )
            )
        }

        if ("visit" %in% colnames(metadata)) {
            if (is.factor(metadata$visit)) {
                observed_visits <- unique(
                    as.character(metadata$visit)
                )

                visit_values <- levels(
                    droplevels(metadata$visit)
                )

                visit_values <- visit_values[
                    visit_values %in% observed_visits
                ]
            } else {
                visit_values <- unique(
                    as.character(
                        metadata$visit[
                            !is.na(metadata$visit)
                        ]
                    )
                )
            }
        }

        if ("group" %in% colnames(metadata)) {
            group_values <- unique(
                as.character(
                    metadata$group[
                        !is.na(metadata$group)
                    ]
                )
            )
        }
    }
    list(
        subject_values = subject_values, visit_values = visit_values,
        group_values = group_values
    )
}

# Identify available estimators
.show_identify_available_estimators <- function(object) {
    estimator_values <- character(0)

    if (
        "ots" %in% methods::slotNames(object) &&
            nrow(as.data.frame(lot_ots(object))) > 0L
    ) {
        ots_data <- as.data.frame(
            lot_ots(object)
        )

        if ("estimator" %in% colnames(ots_data)) {
            estimator_values <- sort(
                unique(
                    as.character(
                        ots_data$estimator[
                            !is.na(ots_data$estimator)
                        ]
                    )
                )
            )
        }
    }
    list(estimator_values = estimator_values)
}

# Check which result slots contain data
.show_check_which_result_slots_contain_data <- function(object) {
    result_slots <- c(
        trajectories = "vmm",
        deltas = "deltas",
        thresholds = "thresholds",
        OTS = "ots"
    )

    has_content <- function(slot_name) {
        if (!slot_name %in% methods::slotNames(object)) {
            return(FALSE)
        }

        value <- switch(slot_name,
            vmm = lot_vmm(object),
            deltas = lot_deltas(object),
            thresholds = lot_thresholds(object),
            ots = lot_ots(object)
        )

        if (is.null(value)) {
            return(FALSE)
        }

        if (
            methods::is(value, "DataFrame") ||
                is.data.frame(value) ||
                is.matrix(value)
        ) {
            return(nrow(value) > 0L)
        }

        if (is.list(value)) {
            return(length(value) > 0L)
        }

        length(value) > 0L
    }

    result_status <- vapply(
        result_slots,
        has_content,
        logical(1)
    )

    status_symbol <- ifelse(
        result_status,
        "\u2713",
        "\u2013"
    )
    list(result_slots = result_slots, status_symbol = status_symbol)
}
