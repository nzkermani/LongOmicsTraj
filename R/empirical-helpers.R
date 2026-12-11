# Internal stages for the clustering workflow.
# Normalise options
.empirical_normalise_options <- function(object, assay, group_col = "group", visit_col = "visit", overwrite = FALSE) {
  if (!assay %in% names(MultiAssayExperiment::experiments(lot_mae(object)))) {
    stop("Assay not found in lot_mae(object): ", assay, call. = FALSE)
  }

  if (nrow(lot_vmm(object)) > 0 && !overwrite) {
    stop("VMM already exists. Use overwrite = TRUE to replace.", call. = FALSE)
  }

  se <- MultiAssayExperiment::experiments(lot_mae(object))[[assay]]
  mat <- SummarizedExperiment::assay(se)
  meta <- SummarizedExperiment::colData(se)

  required_meta <- c(group_col, visit_col)
  list(mat = mat, meta = meta)
}

# Correct validation
.empirical_correct_validation <- function(visits, visit_col = "visit", mat, meta) {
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
    stop("colData must have rownames matching assay column names.", call. = FALSE)
  }
  list(
    required_cols = required_cols, missing_cols = missing_cols, missing_visits = missing_visits,
    mat = mat, meta = meta
  )
}
