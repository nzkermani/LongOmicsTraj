# Internal steps for this workflow.
# Normalise options
.print_summary_normalise_options <- function() {
  cat("\n")
  cat("LongOmicsTraj summary\n")
  cat(
    strrep("\u2500", 60),
    "\n",
    sep = ""
  )
  invisible(NULL)
}

# Dataset overview
.print_summary_dataset_overview <- function(x) {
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
  invisible(NULL)
}

# Assays
.print_summary_assays <- function(x) {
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
  invisible(NULL)
}

# Study design
.print_summary_study_design <- function(x) {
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
  invisible(NULL)
}

# Analysis status
.print_summary_analysis_status <- function(x) {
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
  invisible(NULL)
}

# Estimators
.print_summary_estimators <- function(x) {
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
  invisible(NULL)
}
