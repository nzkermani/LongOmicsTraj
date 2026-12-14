# Internal steps for this workflow.
# Normalise options
.empirical_normalise_options <- function(
    object, assay, group_col = "group",
    visit_col = "visit", overwrite = FALSE
) {
    if (!assay %in% names(MultiAssayExperiment::experiments(lot_mae(object)))) {
        stop("Assay not found in lot_mae(object): ", assay, call. = FALSE)
    }

    if (nrow(lot_vmm(object)) > 0 && !overwrite) {
        stop("VMM already exists. Use overwrite = TRUE to replace.",
            call. = FALSE
        )
    }

    se <- MultiAssayExperiment::experiments(lot_mae(object))[[assay]]
    mat <- SummarizedExperiment::assay(se)
    meta <- SummarizedExperiment::colData(se)

    list(mat = mat, meta = meta)
}

# Correct validation
.empirical_correct_validation <- function(
    visits, visit_col = "visit", mat,
    meta
) {
    required_cols <- c("sample_id", "subject_id", "visit")

    missing_cols <- setdiff(required_cols, colnames(meta))

    if (length(missing_cols) > 0) {
        stop(
            "colData is missing required columns: ",
            paste(missing_cols, collapse = ", "),
            call. = FALSE
        )
    }

    missing_visits <- setdiff(visits, unique(meta$visit))

    if (length(missing_visits) > 0) {
        stop(
            "These visits are not present in colData$visit: ",
            paste(missing_visits, collapse = ", "),
            call. = FALSE
        )
    }

    if (missing(visits) || is.null(visits) || length(visits) < 2) {
        stop("At least two ordered visits are required.", call. = FALSE)
    }

    if (is.null(rownames(mat))) {
        rownames(mat) <- paste0("feature_", seq_len(nrow(mat)))
    }

    meta <- meta[meta[[visit_col]] %in% visits, , drop = FALSE]

    if (nrow(meta) == 0) {
        stop(
            "No samples matched the supplied visits. Check visit labels.",
            call. = FALSE
        )
    }

    if (is.null(rownames(meta))) {
        stop("colData must have rownames matching assay column names.",
            call. = FALSE
        )
    }
    list(
        required_cols = required_cols, missing_cols = missing_cols,
        missing_visits = missing_visits,
        mat = mat, meta = meta
    )
}

# Calculate feature means separately for each observed group/visit cell.
.empirical_visit_means <- function(
    assay, visits, group_col, visit_col,
    estimator, mat, meta
) {
    groups <- unique(as.character(meta[[group_col]]))
    out_list <- vector("list", length(groups) * length(visits))
    idx <- 1L
    for (grp in groups) {
        for (v in visits) {
            keep <- as.character(meta[[group_col]]) == grp & as.character(
                meta[[visit_col]]) ==
                v
            if (!any(keep)) {
                next
            }
            means <- matrixStats::rowMeans2(as.matrix(mat[, keep,
                drop = FALSE
            ]), na.rm = TRUE)
            out_list[[idx]] <- data.frame(
                object_id = rownames(mat), object_type = "gene",
                assay = assay, group = grp, visit = v,
                estimated_value = means, estimator = estimator,
                stringsAsFactors = FALSE
            )
            idx <- idx + 1L
        }
    }
    out_list <- out_list[!vapply(out_list, is.null, logical(1))]
    if (length(out_list) == 0) {
        stop(
            "No empirical VMM rows were created. Check that visits ",
            "match colData visit labels and that each group/visit ",
            "has samples.",
            call. = FALSE
        )
    }
    S4Vectors::DataFrame(do.call(rbind, out_list))
}
