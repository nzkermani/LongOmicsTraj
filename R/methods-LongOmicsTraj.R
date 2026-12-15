#' Display a LongOmicsTraj object
#'
#' Prints a concise summary of the assays, study design and analysis
#' results stored in a `LongOmicsTraj` object.
#'
#' @param object A `LongOmicsTraj` object.
#'
#' @return The object is returned invisibly.
#'
#' @examples
#' data("lot_glucold")
#'
#' ## Printing the object invokes the show() method.
#' lot_glucold
#'
#' ## The object is returned invisibly.
#' invisible(lot_glucold)
#'
#' @export
methods::setMethod(
    "show",
    signature = "LongOmicsTraj",
    function(object) {
        # ----------------------------------------------------------------------
        # Extract experiments
        # ----------------------------------------------------------------------

        # Normalise options
        stage <- .show_normalise_options(object)
        experiments <- stage$experiments
        assay_names <- stage$assay_names
        # Summarise dimensions across assays
        stage <- .show_summarise_dimensions_across_assays(experiments)
        feature_counts <- stage$feature_counts
        sample_counts <- stage$sample_counts
        total_features <- stage$total_features
        total_samples <- stage$total_samples
        # Extract metadata from the first assay
        stage <- .show_extract_metadata_from_the_first_assay(experiments)
        subject_values <- stage$subject_values
        visit_values <- stage$visit_values
        group_values <- stage$group_values
        # Identify available estimators
        stage <- .show_identify_available_estimators(object)
        estimator_values <- stage$estimator_values
        # Check which result slots contain data
        stage <- .show_check_which_result_slots_contain_data(object)
        result_slots <- stage$result_slots
        status_symbol <- stage$status_symbol
        cat("\nLongOmicsTraj object\n")
        cat(paste0(strrep("\u2500", 44), "\n"))
        cat("\nAssays\n")
        if (length(assay_names) == 0L) {
            cat("  None\n")
        } else {
            for (i in seq_along(assay_names)) {
                cat("  ", assay_names[[i]], ": ", feature_counts[[i]],
                    " features \u00d7 ", sample_counts[[i]],
                    " samples\n",
                    sep = ""
                )
            }
        }
        cat("\nDimensions\n")
        cat("  Features : ", total_features, "\n", sep = "")
        cat("  Samples  : ", total_samples, "\n", sep = "")
        if (length(subject_values) > 0L) {
            cat("  Subjects : ", length(subject_values), "\n", sep = "")
        }
        cat("\nStudy design\n")
        if (length(visit_values) > 0L) {
            cat("  Visits : ", paste(visit_values, collapse = " \u2192 "), "\n",
                sep = ""
            )
        } else {
            cat("  Visits : not available\n")
        }
        if (length(group_values) > 0L) {
            cat("  Groups : ", length(group_values), "\n", sep = "")
            cat("           ", paste(group_values, collapse = ", "), "\n",
                sep = "")
        } else {
            cat("  Groups : not available\n")
        }
        cat("\nComputed results\n")
        for (i in seq_along(result_slots)) {
            cat("  ", sprintf("%-12s", names(result_slots)[[i]]), ": ",
                status_symbol[[i]], "\n",
                sep = ""
            )
        }
        cat("\nEstimators\n")
        if (length(estimator_values) > 0L) {
            cat("  ", paste(estimator_values, collapse = ", "), "\n", sep = "")
        } else {
            cat("  None recorded\n")
        }
        cat("\n")
        invisible(object)
    }
)
