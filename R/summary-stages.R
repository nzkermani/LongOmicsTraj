# Validate and select OTS results before summarisation.

# Internal summary select ots stage.
.summary_select_ots <- function(ots_data, estimator) {
    estimators <- character(0)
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
    list(estimators = estimators, ots_data = ots_data)
}
