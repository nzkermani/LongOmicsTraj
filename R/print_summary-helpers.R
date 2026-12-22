# Internal steps for print.lot_summary().
# Each helper returns the text of one section as a character vector, and
# print.lot_summary() writes all sections at once.

# Header
.ps_header <- function() {
  c("\n", "LongOmicsTraj summary\n", paste0(strrep("\u2500", 60), "\n"))
}

# Dataset overview
.ps_dataset_overview <- function(x) {
  c(
    "\nDataset\n",
    sprintf("  Assays      : %d\n", x$n_assays),
    sprintf("  Features    : %d\n", x$n_features),
    sprintf("  Samples     : %d\n", x$n_samples),
    sprintf("  Subjects    : %d\n", x$n_subjects)
  )
}

# Assays
.ps_assays <- function(x) {
  assays <- x$assay_summary
  if (nrow(assays) == 0L) {
    return(c("\nAssays\n", "  None\n"))
  }
  rows <- vapply(seq_len(nrow(assays)), function(i) {
    sprintf(
      "  %-18s %5d features \u00d7 %4d samples\n",
      assays$assay[[i]], assays$features[[i]], assays$samples[[i]]
    )
  }, character(1))
  c("\nAssays\n", rows)
}

# Study design
.ps_study_design <- function(x) {
  visits <- if (length(x$visits) > 0L) {
    sprintf("  Visits      : %s\n", paste(x$visits, collapse = " \u2192 "))
  } else {
    "  Visits      : not available\n"
  }
  groups <- if (length(x$groups) > 0L) {
    c(
      sprintf("  Groups      : %d\n", length(x$groups)),
      sprintf("                 %s\n", paste(x$groups, collapse = ", "))
    )
  } else {
    "  Groups      : not available\n"
  }
  c("\nStudy design\n", visits, groups)
}

# Analysis status
.ps_analysis_status <- function(x) {
  rows <- vapply(names(x$result_status), function(nm) {
    symbol <- if (isTRUE(x$result_status[[nm]])) "\u2713" else "\u2013"
    sprintf("  %-12s : %s\n", nm, symbol)
  }, character(1), USE.NAMES = FALSE)
  c("\nAnalysis status\n", rows)
}

# Estimators
.ps_estimators <- function(x) {
  if (length(x$estimators) > 0L) {
    c("\nEstimators\n", sprintf("  %s\n", paste(x$estimators, collapse = ", ")))
  } else {
    c("\nEstimators\n", "  None available\n")
  }
}
