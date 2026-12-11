#' Summarise a LongOmicsTraj object
#'
#' Summarises assays, study design, available estimators and Ordinal
#' Trajectory State distributions stored in a `LongOmicsTraj` object.
#'
#' @param object A `LongOmicsTraj` object.
#' @param estimator Optional estimator used to filter OTS results.
#' @param top_n Number of most common OTS classes to retain per group.
#'
#' @return An object of class `lot_summary`. The object is a list containing
#'   dataset dimensions, study design information, result availability and
#'   OTS summaries.
#'
#' @export
#'
#' @examples
#' data("lot_glucold_ots")
#'
#' result <- lot_summary(
#'   lot_glucold_ots,
#'   estimator = "masigpro"
#' )
#'
#' result$assay_summary
#' result$top_ots
lot_summary <- function(
  object,
  estimator = NULL,
  top_n = 5L
) {
  # ---------------------------------------------------------------------------
  # Validate inputs
  # ---------------------------------------------------------------------------

  # Normalise options
  stage <- .summary_normalise_options(object, top_n)
  top_n <- stage$top_n
  # Extract assays
  stage <- .summary_extract_assays(object)
  experiments <- stage$experiments
  assay_summary <- stage$assay_summary
  unique_samples <- stage$unique_samples
  # Extract study metadata
  stage <- .summary_extract_study_metadata(experiments)
  subjects <- stage$subjects
  visits <- stage$visits
  groups <- stage$groups
  # Summarise OTS results
  stage <- .summary_summarise_ots_results(object, estimator, top_n)
  estimators <- stage$estimators
  ots_distribution <- stage$ots_distribution
  top_ots <- stage$top_ots
  # Check which analysis results are available
  stage <- .summary_check_which_analysis_results_are_available(object)
  result_status <- stage$result_status
  out <- list(
    assay_summary = assay_summary, n_assays = length(experiments), n_features = sum(assay_summary$features,
      na.rm = TRUE
    ), n_samples = length(unique_samples), n_subjects = length(subjects),
    subjects = subjects, visits = visits, groups = groups, estimators = estimators, selected_estimator = estimator,
    result_status = result_status, n_ots_classes = if (nrow(ots_distribution) > 0L) {
      dplyr::n_distinct(ots_distribution$topology_label)
    } else {
      0L
    }, ots_distribution = ots_distribution, top_ots = top_ots
  )
  class(out) <- "lot_summary"
  out
}


#' Print a LongOmicsTraj summary
#'
#' @param x A `lot_summary` object.
#' @param ... Additional arguments, currently ignored.
#'
#' @return The summary object, returned invisibly.
#'
#' @export
print.lot_summary <- function(
  x,
  ...
) {
  cat("\n")
  cat("LongOmicsTraj summary\n")
  cat(
    strrep("\u2500", 60),
    "\n",
    sep = ""
  )

  # ---------------------------------------------------------------------------
  # Dataset overview
  # ---------------------------------------------------------------------------

  cat("\nDataset\n")

  cat(
    sprintf(
      "  Assays      : %d\n",
      x$n_assays
    )
  )

  cat(
    sprintf(
      "  Features    : %d\n",
      x$n_features
    )
  )

  cat(
    sprintf(
      "  Samples     : %d\n",
      x$n_samples
    )
  )

  cat(
    sprintf(
      "  Subjects    : %d\n",
      x$n_subjects
    )
  )

  # ---------------------------------------------------------------------------
  # Assays
  # ---------------------------------------------------------------------------

  cat("\nAssays\n")

  if (nrow(x$assay_summary) == 0L) {
    cat("  None\n")
  } else {
    for (i in seq_len(nrow(x$assay_summary))) {
      cat(
        sprintf(
          "  %-18s %5d features \u00d7 %4d samples\n",
          x$assay_summary$assay[[i]],
          x$assay_summary$features[[i]],
          x$assay_summary$samples[[i]]
        )
      )
    }
  }

  # ---------------------------------------------------------------------------
  # Study design
  # ---------------------------------------------------------------------------

  cat("\nStudy design\n")

  if (length(x$visits) > 0L) {
    cat(
      sprintf(
        "  Visits      : %s\n",
        paste(
          x$visits,
          collapse = " \u2192 "
        )
      )
    )
  } else {
    cat("  Visits      : not available\n")
  }

  if (length(x$groups) > 0L) {
    cat(
      sprintf(
        "  Groups      : %d\n",
        length(x$groups)
      )
    )

    cat(
      sprintf(
        "                 %s\n",
        paste(
          x$groups,
          collapse = ", "
        )
      )
    )
  } else {
    cat("  Groups      : not available\n")
  }

  # ---------------------------------------------------------------------------
  # Analysis status
  # ---------------------------------------------------------------------------

  cat("\nAnalysis status\n")

  status_symbol <- function(value) {
    if (isTRUE(value)) {
      "\u2713"
    } else {
      "\u2013"
    }
  }

  for (nm in names(x$result_status)) {
    cat(
      sprintf(
        "  %-12s : %s\n",
        nm,
        status_symbol(
          x$result_status[[nm]]
        )
      )
    )
  }

  # ---------------------------------------------------------------------------
  # Estimators
  # ---------------------------------------------------------------------------

  cat("\nEstimators\n")

  if (length(x$estimators) > 0L) {
    cat(
      sprintf(
        "  %s\n",
        paste(
          x$estimators,
          collapse = ", "
        )
      )
    )
  } else {
    cat("  None available\n")
  }

  # ---------------------------------------------------------------------------
  # OTS summary
  # ---------------------------------------------------------------------------

  cat("\nOrdinal Trajectory States\n")

  cat(
    sprintf(
      "  Unique trajectory classes : %d\n",
      x$n_ots_classes
    )
  )

  if (nrow(x$top_ots) > 0L) {
    display_data <- x$top_ots |>
      dplyr::mutate(
        percentage = sprintf(
          "%.1f%%",
          100 * .data$proportion
        )
      )

    for (group_name in unique(display_data$group)) {
      cat("\n")

      cat(
        sprintf(
          "  %s\n",
          group_name
        )
      )

      group_data <- display_data[
        display_data$group == group_name, ,
        drop = FALSE
      ]

      for (i in seq_len(nrow(group_data))) {
        cat(
          sprintf(
            "    %-18s %5d (%6s)\n",
            group_data$topology_label[[i]],
            group_data$count[[i]],
            group_data$percentage[[i]]
          )
        )
      }
    }
  } else {
    cat("  No OTS results available.\n")
  }

  cat("\n")

  invisible(x)
}
