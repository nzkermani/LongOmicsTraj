# Internal steps for this workflow.
# Normalise options
.summary_normalise_options <- function(object, top_n = 5L) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        length(top_n) != 1L ||
            is.na(top_n) ||
            !is.numeric(top_n) ||
            top_n < 1L ||
            top_n != as.integer(top_n)
    ) {
        stop(
            "`top_n` must be one positive integer.",
            call. = FALSE
        )
    }

    top_n <- as.integer(top_n)
    list(top_n = top_n)
}

# Extract assays
.summary_extract_assays <- function(object) {
    experiments <- MultiAssayExperiment::experiments(
        lot_mae(object)
    )

    assay_names <- names(experiments)

    if (is.null(assay_names)) {
        assay_names <- character(0)
    }

    assay_summary <- data.frame(
        assay = assay_names,
        features = vapply(
            experiments,
            nrow,
            integer(1)
        ),
        samples = vapply(
            experiments,
            ncol,
            integer(1)
        ),
        stringsAsFactors = FALSE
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
    list(
        experiments = experiments, assay_summary = assay_summary,
        unique_samples = unique_samples
    )
}

# Extract study metadata
.summary_extract_study_metadata <- function(experiments) {
    metadata <- NULL

    if (length(experiments) > 0L) {
        metadata <- as.data.frame(
            SummarizedExperiment::colData(
                experiments[[1L]]
            )
        )
    }

    subjects <- character(0)
    visits <- character(0)
    groups <- character(0)

    if (!is.null(metadata)) {
        if ("subject_id" %in% colnames(metadata)) {
            subjects <- unique(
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

                visits <- levels(
                    droplevels(metadata$visit)
                )

                visits <- visits[
                    visits %in% observed_visits
                ]
            } else {
                visits <- unique(
                    as.character(
                        metadata$visit[
                            !is.na(metadata$visit)
                        ]
                    )
                )
            }
        }

        if ("group" %in% colnames(metadata)) {
            groups <- unique(
                as.character(
                    metadata$group[
                        !is.na(metadata$group)
                    ]
                )
            )
        }
    }
    list(subjects = subjects, visits = visits, groups = groups)
}

# Summarise OTS results
.summary_summarise_ots_results <- function(
    object, estimator = NULL,
    top_n = 5L
) {
    ots_data <- as.data.frame(
        lot_ots(object)
    )

    estimators <- character(0)
    ots_distribution <- data.frame()
    top_ots <- data.frame()

    if (nrow(ots_data) > 0L) {
        required_columns <- c(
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

        if ("estimator" %in% colnames(ots_data)) {
            estimators <- sort(
                unique(
                    as.character(
                        ots_data$estimator[
                            !is.na(ots_data$estimator)
                        ]
                    )
                )
            )

            if (!is.null(estimator)) {
                if (
                    !is.character(estimator) ||
                        length(estimator) != 1L ||
                        is.na(estimator) ||
                        !nzchar(estimator)
                ) {
                    stop(
                        "`estimator` must be one non-empty character string.",
                        call. = FALSE
                    )
                }

                if (!estimator %in% estimators) {
                    stop(
                        "Estimator `",
                        estimator,
                        "` was not found. Available estimators: ",
                        paste(
                            estimators,
                            collapse = ", "
                        ),
                        call. = FALSE
                    )
                }

                ots_data <- ots_data[
                    ots_data$estimator == estimator, ,
                    drop = FALSE
                ]
            }
        } else if (!is.null(estimator)) {
            stop(
                "The OTS results do not contain an `estimator` column.",
                call. = FALSE
            )
        }

        ots_data <- ots_data[
            !is.na(ots_data$group) &
                !is.na(ots_data$topology_label), ,
            drop = FALSE
        ]

        if (nrow(ots_data) > 0L) {
            ots_distribution <- ots_data |>
                dplyr::count(
                    .data$group,
                    .data$topology_label,
                    name = "count"
                ) |>
                dplyr::group_by(
                    .data$group
                ) |>
                dplyr::mutate(
                    proportion = .data$count /
                        sum(.data$count)
                ) |>
                dplyr::ungroup() |>
                dplyr::arrange(
                    .data$group,
                    dplyr::desc(.data$count),
                    .data$topology_label
                )


            top_ots <- ots_distribution |>
                dplyr::group_by(
                    .data$group
                ) |>
                dplyr::slice_head(
                    n = top_n
                ) |>
                dplyr::ungroup()
        }
    }
    list(
        estimators = estimators, ots_distribution = ots_distribution,
        top_ots = top_ots
    )
}

# Check which analysis results are available
.summary_check_which_analysis_results_are_available <- function(object) {
    result_slots <- c(
        trajectories = "vmm",
        deltas = "deltas",
        thresholds = "thresholds",
        ots = "ots"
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
    list(result_status = result_status)
}
