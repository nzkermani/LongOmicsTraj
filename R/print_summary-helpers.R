# Pure formatting helpers; output is emitted only by the show method.
.print_summary_normalise_options <- function() {
    c("\n", "LongOmicsTraj summary\n", strrep("\u2500", 60), "\n")
}

.print_summary_dataset_overview <- function(x) {
    c(
        "\nDataset\n",
        sprintf(
            "  %-12s: %d\n",
            c("Assays", "Features", "Samples", "Subjects"),
            c(x$n_assays, x$n_features, x$n_samples, x$n_subjects)
        )
    )
}

.print_summary_assays <- function(x) {
    entries <- if (nrow(x$assay_summary)) {
        with(
            x$assay_summary,
            sprintf(
                "  %-18s %5d features \u00d7 %4d samples\n",
                assay,
                features,
                samples
            )
        )
    } else {
        "  None\n"
    }
    c("\nAssays\n", entries)
}

.print_summary_study_design <- function(x) {
    visits <- if (length(x$visits)) {
        paste(x$visits, collapse = " \u2192 ")
    } else {
        "not available"
    }
    groups <- if (length(x$groups)) {
        c(
            sprintf("  Groups      : %d\n", length(x$groups)),
            sprintf("                 %s\n", paste(x$groups, collapse = ", "))
        )
    } else {
        "  Groups      : not available\n"
    }
    c("\nStudy design\n", sprintf("  Visits      : %s\n", visits), groups)
}

.print_summary_analysis_status <- function(x) {
    symbols <- vapply(
        x$result_status,
        function(value) {
            if (isTRUE(value)) "\u2713" else "\u2013"
        },
        character(1)
    )
    c(
        "\nAnalysis status\n",
        sprintf("  %-12s : %s\n", names(x$result_status), symbols)
    )
}

.print_summary_estimators <- function(x) {
    entries <- if (length(x$estimators)) {
        sprintf("  %s\n", paste(x$estimators, collapse = ", "))
    } else {
        "  None available\n"
    }
    c("\nEstimators\n", entries)
}

.print_summary_ots <- function(x) {
    header <- c(
        "\nOrdinal Trajectory States\n",
        sprintf("  Unique trajectory classes : %d\n", x$n_ots_classes)
    )
    if (!nrow(x$top_ots)) {
        return(c(header, "  No OTS results available.\n"))
    }
    groups <- lapply(unique(x$top_ots$group), function(group_name) {
        rows <- x$top_ots[x$top_ots$group == group_name, , drop = FALSE]
        c(
            "\n",
            sprintf("  %s\n", group_name),
            sprintf(
                "    %-18s %5d (%6s)\n",
                rows$topology_label,
                rows$count,
                sprintf("%.1f%%", 100 * rows$proportion)
            )
        )
    })
    c(header, unlist(groups, use.names = FALSE))
}

.format_lot_summary <- function(x) {
    c(
        .print_summary_normalise_options(),
        .print_summary_dataset_overview(x),
        .print_summary_assays(x),
        .print_summary_study_design(x),
        .print_summary_analysis_status(x),
        .print_summary_estimators(x),
        .print_summary_ots(x),
        "\n"
    )
}
