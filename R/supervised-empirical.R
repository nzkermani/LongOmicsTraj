#' @rdname lot_trajectory_estimators
#' @examples
#' # These multi-feature model examples are excluded from routine checks
#' # because fitting all GLUCOLD features can be slow on build machines.
#' # Run them explicitly with example(..., run.donttest = TRUE).
#' \donttest{
#' data("lot_glucold")
#'
#' visits <- c(
#'   "Baseline",
#'   "6 Months",
#'   "30 Months"
#' )
#'
#' ## Work on a copy of the example object
#' lot_empirical <- lot_glucold
#'
#' ## Extract the transcriptomics experiment
#' experiments <- MultiAssayExperiment::experiments(
#'   lot_mae(lot_empirical)
#' )
#'
#' se <- experiments[["transcriptomics"]]
#'
#' metadata <- as.data.frame(
#'   SummarizedExperiment::colData(se)
#' )
#'
#' ## Define the chronological visit order
#' metadata$visit <- factor(
#'   metadata$visit,
#'   levels = visits,
#'   ordered = TRUE
#' )
#'
#' ## Ensure the grouping variable is treated as a factor
#' metadata$group <- factor(
#'   metadata$group
#' )
#'
#' stopifnot(
#'   !anyNA(metadata$visit)
#' )
#'
#' ## Return the updated metadata to the experiment
#' SummarizedExperiment::colData(se) <- S4Vectors::DataFrame(
#'   metadata,
#'   row.names = rownames(metadata)
#' )
#'
#' experiments[["transcriptomics"]] <- se
#'
#' lot_mae(lot_empirical) <- MultiAssayExperiment::MultiAssayExperiment(
#'   experiments = experiments
#' )
#'
#' ## Calculate empirical group-by-visit means
#' lot_empirical <- lot_from_empirical(
#'   object = lot_empirical,
#'   assay = "transcriptomics",
#'   visits = visits,
#'   group_col = "group",
#'   visit_col = "visit",
#'   estimator = "empirical",
#'   overwrite = TRUE,
#'   verbose = FALSE
#' )
#'
#' ## Inspect the Visit Mean Matrix
#' utils::head(
#'   as.data.frame(lot_vmm(lot_empirical))
#' )
#'
#' stopifnot(
#'   nrow(lot_vmm(lot_empirical)) == 852L,
#'   all(
#'     unique(
#'       as.character(
#'         lot_vmm(lot_empirical)$estimator
#'       )
#'     ) == "empirical"
#'   )
#' )
#' }
#' @export
setMethod(
  "lot_from_empirical",
  "LongOmicsTraj",
  function(
    object,
    assay,
    visits,
    group_col = "group",
    visit_col = "visit",
    estimator = "empirical",
    overwrite = FALSE,
    verbose = TRUE
  ) {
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
    # ------------------------------------------------------------
    # Correct validation
    # ------------------------------------------------------------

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

    # ------------------------------------------------------------
    # Correct validation
    # ------------------------------------------------------------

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

    mat <- mat[, rownames(meta), drop = FALSE]

    groups <- unique(as.character(meta[[group_col]]))

    out_list <- vector("list", length(groups) * length(visits))
    idx <- 1L

    for (grp in groups) {
      for (v in visits) {
        keep <- as.character(meta[[group_col]]) == grp &
          as.character(meta[[visit_col]]) == v

        if (!any(keep)) next

        means <- matrixStats::rowMeans2(
          as.matrix(mat[, keep, drop = FALSE]),
          na.rm = TRUE
        )

        out_list[[idx]] <- data.frame(
          object_id = rownames(mat),
          object_type = "gene",
          assay = assay,
          group = grp,
          visit = v,
          estimated_value = means,
          estimator = estimator,
          stringsAsFactors = FALSE
        )

        idx <- idx + 1L
      }
    }

    out_list <- out_list[!vapply(out_list, is.null, logical(1))]

    if (length(out_list) == 0) {
      stop(
        "No empirical VMM rows were created. Check that visits match colData visit labels and that each group/visit has samples.",
        call. = FALSE
      )
    }

    vmm_new <- S4Vectors::DataFrame(
      do.call(rbind, out_list)
    )

    if (overwrite || nrow(lot_vmm(object)) == 0) {
      lot_vmm(object) <- vmm_new
    } else {
      lot_vmm(object) <- S4Vectors::DataFrame(
        rbind(lot_vmm(object), vmm_new)
      )
    }

    lot_settings(object)[[paste0("empirical_", assay)]] <- list(
      assay = assay,
      estimator = estimator,
      visits = visits,
      group_col = group_col,
      visit_col = visit_col,
      time = Sys.time()
    )

    lot_history(object) <- c(
      lot_history(object),
      list(
        list(
          step = "lot_from_empirical",
          assay = assay,
          estimator = estimator,
          n_features = nrow(mat),
          n_vmm_rows = nrow(vmm_new),
          time = Sys.time()
        )
      )
    )

    if (verbose) {
      message(
        "Created empirical VMM for assay '", assay,
        "' with ", nrow(vmm_new), " rows."
      )
    }

    validObject(object)
    object
  }
)
