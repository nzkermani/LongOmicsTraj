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
  cat(
    .ps_header(), .ps_dataset_overview(x), .ps_assays(x),
    .ps_study_design(x), .ps_analysis_status(x), .ps_estimators(x),
    sep = ""
  )
  cat("\nOrdinal Trajectory States\n")
  cat(sprintf("  Unique trajectory classes : %d\n", x$n_ots_classes))
  if (nrow(x$top_ots) > 0L) {
    display_data <- dplyr::mutate(x$top_ots, percentage = sprintf("%.1f%%", 100 * .data$proportion))
    for (group_name in unique(display_data$group)) {
      cat("\n")
      cat(sprintf("  %s\n", group_name))
      group_data <- display_data[display_data$group == group_name, , drop = FALSE]
      for (i in seq_len(nrow(group_data))) {
        cat(sprintf(
          "    %-18s %5d (%6s)\n", group_data$topology_label[[i]], group_data$count[[i]],
          group_data$percentage[[i]]
        ))
      }
    }
  } else {
    cat("  No OTS results available.\n")
  }
  cat("\n")
  invisible(x)
}
