# Internal steps for this workflow.
# Normalise options
.gam_normalise_options <- function(object, assay, overwrite = FALSE) {
    if (!requireNamespace("mgcv", quietly = TRUE)) {
        stop("Package 'mgcv' is required.", call. = FALSE)
    }
    if (!requireNamespace("dplyr", quietly = TRUE)) {
        stop("Package 'dplyr' is required.", call. = FALSE)
    }

    if (!assay %in% names(MultiAssayExperiment::experiments(lot_mae(object)))) {
        stop("Assay not found: ", assay, call. = FALSE)
    }

    if (nrow(lot_vmm(object)) > 0 && !overwrite) {
        stop("VMM exists. Use overwrite=TRUE.", call. = FALSE)
    }
    invisible(NULL)
}

# Extract assay and sample metadata
.gam_extract_assay_and_sample_metadata <- function(
    object,
    assay,
    visit_col = "visit",
    visits
) {
    se <- MultiAssayExperiment::experiments(lot_mae(object))[[assay]]
    mat <- SummarizedExperiment::assay(se)
    meta <- as.data.frame(SummarizedExperiment::colData(se))

    if (!"time" %in% colnames(meta)) {
        stop("GAM requires numeric 'time' column in colData.", call. = FALSE)
    }

    meta <- meta[meta[[visit_col]] %in% visits, , drop = FALSE]

    if (is.null(rownames(meta))) {
        stop("colData rownames must match sample IDs.", call. = FALSE)
    }

    mat <- mat[, rownames(meta), drop = FALSE]
    feature_ids <- rownames(mat)
    list(mat = mat, meta = meta, feature_ids = feature_ids)
}

# Build the prediction grid
.gam_build_the_prediction_grid <- function(
    group_col = "group",
    visit_col = "visit",
    subject_col = "subject_id",
    visits,
    meta
) {
    grid <- expand.grid(
        group = unique(meta[[group_col]]),
        visit = visits,
        stringsAsFactors = FALSE
    )

    colnames(grid)[colnames(grid) == "group"] <- group_col
    colnames(grid)[colnames(grid) == "visit"] <- visit_col

    visit_to_time <- dplyr::distinct(meta[, c(visit_col, "time"), drop = FALSE])

    grid <- dplyr::left_join(grid, visit_to_time, by = visit_col)

    # Pad subject column so predict.lm or predict.gam don't throw missing column
    # errors
    if (!subject_col %in% colnames(grid) && subject_col %in% colnames(meta)) {
        grid[[subject_col]] <- meta[[subject_col]][1]
    }

    # Name the subject smooth to exclude from population-level predictions.
    random_smooth_name <- paste0("s(", subject_col, ")")
    list(grid = grid, random_smooth_name = random_smooth_name)
}

# Fit gene models
.gam_fit_gene_models <- function(
    assay, formula_fixed,
    group_col = "group", visit_col = "visit", subject_col = "subject_id",
    estimator = "gam", mat, meta, feature_ids, grid, random_smooth_name
) {
    spec <- list(
        assay = assay, formula = formula_fixed, group = group_col,
        visit = visit_col, subject = subject_col, estimator = estimator,
        random_smooth = random_smooth_name
    )
    res <- lapply(seq_along(feature_ids), function(i) {
        .gam_fit_feature(as.numeric(mat[i, ]), feature_ids[i], meta, grid, spec)
    })
    list(res = res)
}

# Construct a consistent result for either predictions or a constant fallback.
.gam_feature_result <- function(values, feature, grid, spec) {
    data.frame(
        object_id = feature, object_type = "gene", assay = spec$assay,
        group = as.character(grid[[spec$group]]),
        visit = as.character(grid[[spec$visit]]),
        estimated_value = as.numeric(values), estimator = spec$estimator,
        stringsAsFactors = FALSE
    )
}

.gam_constant_prediction <- function(y) {
    value <- mean(y, na.rm = TRUE)
    if (is.finite(value)) value else 0
}

# Keep model fitting separate from feature iteration and fallback handling.
.gam_fit_model <- function(formula, data) {
    environment(formula) <- environment()
    fit <- tryCatch(mgcv::gam(formula = formula, data = data, method = "REML"),
        error = function(e) NULL
    )
    is_gam <- !is.null(fit)
    if (is.null(fit)) {
        fit <- tryCatch(lm(formula, data = data), error = function(e) NULL)
    }
    list(fit = fit, is_gam = is_gam)
}

.gam_predict_model <- function(model, grid, random_smooth) {
    if (is.null(model$fit)) {
        return(NULL)
    }
    tryCatch(
        {
            if (model$is_gam) {
                predict(model$fit,
                    newdata = grid, type = "response",
                    exclude = random_smooth
                )
            } else {
                predict(model$fit, newdata = grid, type = "response")
            }
        },
        error = function(e) NULL
    )
}

.gam_fit_feature <- function(y, feature, meta, grid, spec) {
    fallback <- .gam_constant_prediction(y)
    if (all(is.na(y)) || sd(y, na.rm = TRUE) == 0) {
        return(.gam_feature_result(fallback, feature, grid, spec))
    }
    df <- meta
    df$y <- y
    df[[spec$group]] <- as.factor(df[[spec$group]])
    df[[spec$subject]] <- as.factor(df[[spec$subject]])
    model <- .gam_fit_model(spec$formula, df)
    values <- .gam_predict_model(model, grid, spec$random_smooth)
    if (is.null(values)) values <- fallback
    .gam_feature_result(values, feature, grid, spec)
}
