# Internal steps for this workflow.
# Normalise options
.lmm_normalise_options <- function(BPPARAM = NULL) {
    if (!requireNamespace("lme4", quietly = TRUE)) {
        stop(
            "Package 'lme4' is required. Install it with ",
            "install.packages('lme4').",
            call. = FALSE
        )
    }

    if (!requireNamespace("emmeans", quietly = TRUE)) {
        stop(
            "Package 'emmeans' is required. Install it with ",
            "install.packages('emmeans').",
            call. = FALSE
        )
    }

    if (!requireNamespace("BiocParallel", quietly = TRUE)) {
        stop(
            "Package 'BiocParallel' is required. Install it with ",
            "BiocManager::install('BiocParallel').",
            call. = FALSE
        )
    }

    ## Use serial processing unless the user supplies another backend
    if (is.null(BPPARAM)) {
        BPPARAM <- BiocParallel::SerialParam()
    }
    list(BPPARAM = BPPARAM)
}

# Validate assay and existing results
.lmm_validate_assay_and_existing_results <- function(
    object, assay,
    overwrite = FALSE
) {
    if (!assay %in%
        names(MultiAssayExperiment::experiments(lot_mae(object)))) {
        stop(
            "Assay not found in lot_mae(object): ",
            assay,
            call. = FALSE
        )
    }

    if (nrow(lot_vmm(object)) > 0L && !overwrite) {
        stop(
            "VMM already exists. Use overwrite = TRUE to replace.",
            call. = FALSE
        )
    }
    invisible(NULL)
}

# Extract assay and metadata
.lmm_extract_assay_and_metadata <- function(object, assay) {
    se <- MultiAssayExperiment::experiments(lot_mae(object))[[assay]]

    assay_names <- SummarizedExperiment::assayNames(se)

    if (length(assay_names) == 0L) {
        stop(
            "The selected SummarizedExperiment contains no assay data.",
            call. = FALSE
        )
    }

    ## Use the first assay matrix
    mat <- SummarizedExperiment::assay(
        se,
        assay_names[1]
    )

    meta <- as.data.frame(
        SummarizedExperiment::colData(se)
    )
    list(mat = mat, meta = meta)
}

# Validate metadata
.lmm_validate_metadata <- function(
    subject_col = "subject_id", group_col = "group", visit_col = "visit",
        visits,
    mat, meta
) {
    required_meta <- unique(
        c(
            subject_col,
            group_col,
            visit_col
        )
    )

    missing_meta <- setdiff(
        required_meta,
        colnames(meta)
    )

    if (length(missing_meta) > 0L) {
        stop(
            "colData is missing required columns: ",
            paste(missing_meta, collapse = ", "),
            call. = FALSE
        )
    }

    if (missing(visits) || length(visits) < 2L) {
        stop(
            "'visits' must contain at least two ordered visit labels.",
            call. = FALSE
        )
    }

    if (is.null(rownames(meta))) {
        stop(
            "colData must have sample identifiers as row names.",
            call. = FALSE
        )
    }

    if (is.null(colnames(mat))) {
        stop(
            "The assay matrix must have sample identifiers as column names.",
            call. = FALSE
        )
    }

    if (is.null(rownames(mat))) {
        rownames(mat) <- paste0(
            "feature_",
            seq_len(nrow(mat))
        )
    }
    list(mat = mat)
}

# Restrict to requested visits and align samples
.lmm_restrict_to_requested_visits_and_align_samples <- function(
    visit_col = "visit", visits, mat, meta) {
    meta <- meta[
        meta[[visit_col]] %in% visits, ,
        drop = FALSE
    ]

    if (nrow(meta) == 0L) {
        stop(
            "No samples remained after filtering to the requested visits.",
            call. = FALSE
        )
    }

    meta[[visit_col]] <- factor(
        meta[[visit_col]],
        levels = visits,
        ordered = TRUE
    )

    missing_samples <- setdiff(
        rownames(meta),
        colnames(mat)
    )

    if (length(missing_samples) > 0L) {
        stop(
            "Some colData row names are missing from the assay matrix: ",
            paste(
                head(missing_samples, 10),
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    mat <- mat[
        ,
        rownames(meta),
        drop = FALSE
    ]

    feature_ids <- rownames(mat)
    list(meta = meta, mat = mat, feature_ids = feature_ids)
}

# Fit a single feature, retaining missing-response and failed-fit behaviour.
.lmm_fit_feature <- function(i, assay, formula_fixed, group_col, visit_col,
                                visits, estimator, verbose, mat, meta,
                                feature_ids) {
    df <- meta
    df$y <- as.numeric(mat[i, ])
    df <- df[is.finite(df$y), , drop = FALSE]
    if (!nrow(df)) {
        return(NULL)
    }
    fit <- tryCatch(lme4::lmer(formula_fixed, data = df, REML = FALSE),
        error = function(e) {
            if (verbose) {
                message(
                    "LMM failed for feature ", feature_ids[i], ": ",
                    conditionMessage(e)
                )
            }
            NULL
        }
    )
    if (is.null(fit)) {
        return(NULL)
    }
    emm <- .lmm_marginal_means(fit, df, group_col, visit_col, visits)
    if (is.null(emm) || !"emmean" %in% names(emm)) {
        return(NULL)
    }
    data.frame(
        object_id = feature_ids[i], object_type = "gene", assay = assay,
        group = as.character(emm[[group_col]]),
        visit = as.character(emm[[visit_col]]),
        estimated_value = as.numeric(emm$emmean), estimator = estimator,
        stringsAsFactors = FALSE
    )
}

# Use marginal means, with the existing fixed-effect prediction fallback.
.lmm_marginal_means <- function(fit, df, group_col, visit_col, visits) {
    tryCatch(
        as.data.frame(emmeans::emmeans(fit,
            specs = stats::as.formula(paste("~", group_col, "*", visit_col))
        )),
        error = function(e) {
            .lmm_fallback_predictions(
                fit, df, group_col,
                visit_col, visits
            )
        }
    )
}

.lmm_fallback_predictions <- function(fit, df, group_col, visit_col, visits) {
    design <- unique(df[, c(group_col, visit_col), drop = FALSE])
    design[[visit_col]] <- factor(design[[visit_col]],
        levels = visits,
        ordered = TRUE
    )
    predictions <- tryCatch(stats::predict(fit,
        newdata = design, re.form = NA,
        allow.new.levels = TRUE
    ), error = function(e) NULL)
    if (is.null(predictions)) {
        return(NULL)
    }
    design$emmean <- as.numeric(predictions)
    design
}

# Run named feature models through the selected BiocParallel backend.
.lmm_run_feature_level_models <- function(
    BPPARAM, feature_ids, assay,
    formula_fixed, group_col, visit_col, visits, estimator, verbose, mat, meta
) {
    res <- BiocParallel::bplapply(seq_along(feature_ids), .lmm_fit_feature,
        assay = assay, formula_fixed = formula_fixed, group_col = group_col,
        visit_col = visit_col, visits = visits, estimator = estimator,
        verbose = verbose, mat = mat, meta = meta, feature_ids = feature_ids,
        BPPARAM = BPPARAM
    )
    res <- Filter(Negate(is.null), res)
    if (!length(res)) {
        stop("No LMM models were successfully fitted.",
            call. = FALSE
        )
    }
    list(res = res)
}

# Store VMM
.lmm_store_vmm <- function(object, overwrite = FALSE, res) {
    vmm_new <- S4Vectors::DataFrame(
        do.call(
            rbind,
            res
        )
    )

    if (overwrite || nrow(lot_vmm(object)) == 0L) {
        lot_vmm(object) <- vmm_new
    } else {
        lot_vmm(object) <- S4Vectors::DataFrame(
            rbind(
                lot_vmm(object),
                vmm_new
            )
        )
    }
    list(vmm_new = vmm_new, object = object)
}
