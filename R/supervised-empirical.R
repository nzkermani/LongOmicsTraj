#' @rdname lot_trajectory_estimators
#' @export
setMethod(
    "lot_from_empirical",
    "LongOmicsTraj",
    function(object,
                assay,
                visits,
                group_col = "group",
                visit_col = "visit",
                estimator = "empirical",
                overwrite = FALSE,
                verbose = TRUE) {
        # Normalise options
        stage <- .empirical_normalise_options(
            object, assay, group_col,
            visit_col, overwrite
        )
        mat <- stage$mat
        meta <- stage$meta
        # Correct validation
        stage <- .empirical_correct_validation(visits, visit_col, mat, meta)
        mat <- stage$mat
        meta <- stage$meta
        mat <- mat[, rownames(meta), drop = FALSE]
        vmm_new <- .empirical_visit_means(
            assay, visits, group_col, visit_col,
            estimator, mat, meta
        )
        if (overwrite || nrow(lot_vmm(object)) == 0) {
            lot_vmm(object) <- vmm_new
        } else {
            lot_vmm(object) <- S4Vectors::DataFrame(rbind(
                lot_vmm(object),
                vmm_new
            ))
        }
        lot_settings(object)[[paste0("empirical_", assay)]] <- list(
            assay = assay, estimator = estimator,
            visits = visits, group_col = group_col, visit_col = visit_col,
            time = Sys.time()
        )
        lot_history(object) <- c(lot_history(object), list(list(
            step = "lot_from_empirical", assay = assay,
            estimator = estimator, n_features = nrow(mat),
            n_vmm_rows = nrow(vmm_new), time = Sys.time()
        )))
        if (verbose) {
            message(
                "Created empirical VMM for assay '", assay, "' with ",
                nrow(vmm_new), " rows."
            )
        }
        validObject(object)
        object
    }
)
