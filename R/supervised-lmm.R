#' @rdname lot_trajectory_estimators
#' @export
setMethod(
    "lot_from_lmm",
    "LongOmicsTraj",
    function(object,
                assay,
                formula_fixed,
                subject_col = "subject_id",
                group_col = "group",
                visit_col = "visit",
                visits,
                estimator = "lmm",
                BPPARAM = NULL,
                overwrite = FALSE,
                verbose = TRUE) {
        # ----------------------------------------------------------------------
        ## Check required packages
        # ----------------------------------------------------------------------

        # Normalise options
        stage <- .lmm_normalise_options(BPPARAM)
        BPPARAM <- stage$BPPARAM
        # Validate assay and existing results
        .lmm_validate_assay_and_existing_results(object, assay, overwrite)
        # Extract assay and metadata
        stage <- .lmm_extract_assay_and_metadata(object, assay)
        mat <- stage$mat
        meta <- stage$meta
        # Validate metadata
        stage <- .lmm_validate_metadata(
            subject_col, group_col, visit_col,
            visits, mat, meta
        )
        mat <- stage$mat
        # Restrict to requested visits and align samples
        stage <- .lmm_restrict_to_requested_visits_and_align_samples(
            visit_col,
            visits, mat, meta
        )
        meta <- stage$meta
        mat <- stage$mat
        feature_ids <- stage$feature_ids
        # Run independently testable feature models through BiocParallel.
        stage <- .lmm_run_feature_level_models(
            BPPARAM, feature_ids, assay,
            formula_fixed, group_col, visit_col, visits, estimator, verbose,
            mat, meta
        )
        res <- stage$res
        # Store VMM
        stage <- .lmm_store_vmm(object, overwrite, res)
        vmm_new <- stage$vmm_new
        object <- stage$object
        lot_history(object) <- c(lot_history(object), list(list(
            step = "lot_from_lmm", assay = assay,
            estimator = estimator, formula = paste(deparse(formula_fixed),
                collapse = " "
            ), visits = visits,
            n_features = length(feature_ids), n_success = length(res),
            BPPARAM = class(BPPARAM)[1],
            time = Sys.time()
        )))
        if (verbose) {
            message(
                "Created LMM VMM for assay '", assay, "' with ", nrow(vmm_new),
                " rows from ",
                length(res), " successfully fitted features."
            )
        }
        methods::validObject(object)
        object
    }
)
