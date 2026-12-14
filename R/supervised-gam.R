#' @rdname lot_trajectory_estimators
#' @export
setMethod(
    "lot_from_gam",
    "LongOmicsTraj",
    function(object,
                assay,
                formula_fixed,
                group_col = "group",
                visit_col = "visit",
                subject_col = "subject_id",
                visits,
                estimator = "gam",
                overwrite = FALSE,
                verbose = TRUE) {
        # Normalise options
        .gam_normalise_options(object, assay, overwrite)
        # Extract assay and sample metadata
        stage <- .gam_extract_assay_and_sample_metadata(
            object, assay,
            visit_col, visits
        )
        mat <- stage$mat
        meta <- stage$meta
        feature_ids <- stage$feature_ids
        # Build the prediction grid
        stage <- .gam_build_the_prediction_grid(
            group_col, visit_col,
            subject_col, visits, meta
        )
        grid <- stage$grid
        random_smooth_name <- stage$random_smooth_name
        # Fit gene models
        stage <- .gam_fit_gene_models(
            assay, formula_fixed, group_col,
            visit_col, subject_col, estimator, mat, meta, feature_ids, grid,
            random_smooth_name
        )
        res <- stage$res
        vmm_new <- S4Vectors::DataFrame(do.call(rbind, res))
        if (overwrite || nrow(lot_vmm(object)) == 0) {
            lot_vmm(object) <- vmm_new
        } else {
            lot_vmm(object) <- S4Vectors::DataFrame(rbind(
                lot_vmm(object),
                vmm_new
            ))
        }
        lot_history(object) <- c(lot_history(object), list(list(
            step = "lot_from_gam", assay = assay,
            n_features = length(feature_ids), n_success = length(res),
            time = Sys.time()
        )))
        if (verbose) {
            message(
                "Created GAM VMM for assay '", assay, "' with ",
                nrow(vmm_new), " rows."
            )
        }
        validObject(object)
        object
    }
)
