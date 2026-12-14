# Internal steps for this workflow.
# Normalise options
.polynomial_normalise_options <- function(object, assay, overwrite = FALSE) {
    experiments <- MultiAssayExperiment::experiments(
        lot_mae(object)
    )

    if (!assay %in% names(experiments)) {
        stop(
            "Assay not found: ",
            assay,
            call. = FALSE
        )
    }

    if (
        nrow(lot_vmm(object)) > 0L &&
            !isTRUE(overwrite)
    ) {
        stop(
            "VMM exists. Use `overwrite = TRUE`.",
            call. = FALSE
        )
    }
    list(experiments = experiments)
}

# Extract expression and metadata
.polynomial_extract_expression_and_metadata <- function(assay, experiments) {
    se <- experiments[[assay]]

    mat <- as.matrix(
        SummarizedExperiment::assay(
            se
        )
    )

    meta <- as.data.frame(
        SummarizedExperiment::colData(
            se
        )
    )
    list(mat = mat, meta = meta)
}

# Validate sample metadata
.polynomial_validate_sample_metadata <- function(
    group_col = "group", visit_col = "visit", time_col = "time",
    subject_col = "subject_id",
    mat, meta
) {
    required_metadata <- c(
        group_col,
        visit_col,
        time_col,
        subject_col
    )

    missing_metadata <- setdiff(
        required_metadata,
        colnames(meta)
    )

    if (length(missing_metadata) > 0L) {
        stop(
            "Metadata are missing: ",
            paste(
                missing_metadata,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    if (is.null(rownames(meta))) {
        stop(
            "Metadata must have sample row names.",
            call. = FALSE
        )
    }

    if (!all(rownames(meta) %in% colnames(mat))) {
        stop(
            "Metadata samples could not be matched to assay columns.",
            call. = FALSE
        )
    }

    mat <- mat[
        ,
        rownames(meta),
        drop = FALSE
    ]
    list(mat = mat)
}

# Validate times and polynomial degree
.polynomial_validate_times_and_polynomial_degree <- function(
    group_col = "group", time_col = "time", visits, degree = NULL,
        verbose = TRUE,
    meta
) {
    time_values <- as.numeric(
        meta[[time_col]]
    )

    group_values <- factor(
        meta[[group_col]]
    )

    if (anyNA(time_values)) {
        stop(
            "The time column must contain numeric, non-missing values.",
            call. = FALSE
        )
    }

    if (
        missing(visits) ||
            length(visits) < 2L ||
            anyNA(visits)
    ) {
        stop(
            "`visits` must contain at least two ordered visit labels.",
            call. = FALSE
        )
    }

    if (is.null(degree)) {
        n_unique_times <- length(
            unique(
                time_values
            )
        )

        degree <- max(
            1L,
            n_unique_times - 1L
        )
    }

    if (
        length(degree) != 1L ||
            !is.numeric(degree) ||
            is.na(degree) ||
            !is.finite(degree) ||
            degree < 1L ||
            degree != as.integer(degree)
    ) {
        stop(
            "`degree` must be one positive integer.",
            call. = FALSE
        )
    }

    degree <- as.integer(
        degree
    )

    n_groups <- nlevels(
        group_values
    )

    if (isTRUE(verbose)) {
        message(
            "Fitting polynomial trajectories via multivariate regression..."
        )
    }
    list(
        time_values = time_values, group_values = group_values,
        degree = degree, n_groups = n_groups
    )
}

# Fit multivariate polynomial model
.polynomial_fit_multivariate_polynomial_model <- function(
    degree = NULL, mat,
    time_values, group_values, n_groups
) {
    model_data <- data.frame(
        Time = time_values,
        Group = group_values
    )

    if (n_groups > 1L) {
        fit <- stats::lm(
            t(mat) ~ stats::poly(
                Time,
                degree,
                raw = TRUE
            ) * Group,
            data = model_data
        )
    } else {
        fit <- stats::lm(
            t(mat) ~ stats::poly(
                Time,
                degree,
                raw = TRUE
            ),
            data = model_data
        )
    }

    coefficients <- t(
        stats::coef(
            fit
        )
    )

    coefficients[
        is.na(coefficients)
    ] <- 0

    feature_ids <- rownames(
        coefficients
    )
    list(coefficients = coefficients, feature_ids = feature_ids)
}

# Build visit prediction grid
.polynomial_build_visit_prediction_grid <- function(
    group_col = "group",
    visit_col = "visit", time_col = "time", visits, meta
) {
    prediction_grid <- expand.grid(
        group = unique(
            as.character(
                meta[[group_col]]
            )
        ),
        visit = visits,
        stringsAsFactors = FALSE
    )

    visit_map <- meta[
        ,
        c(
            visit_col,
            time_col
        ),
        drop = FALSE
    ]

    visit_map <- unique(
        visit_map
    )

    names(visit_map) <- c(
        "visit",
        "time_value"
    )

    prediction_grid <- merge(
        prediction_grid,
        visit_map,
        by = "visit",
        all.x = TRUE,
        sort = FALSE
    )

    visit_order <- match(
        prediction_grid$visit,
        visits
    )

    prediction_grid <- prediction_grid[
        order(
            prediction_grid$group,
            visit_order
        ), ,
        drop = FALSE
    ]

    if (anyNA(prediction_grid$time_value)) {
        missing_visits <- unique(
            prediction_grid$visit[
                is.na(
                    prediction_grid$time_value
                )
            ]
        )

        stop(
            "No numeric time mapping was found for visits: ",
            paste(
                missing_visits,
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    list(prediction_grid = prediction_grid)
}

# Predict visit estimates
.polynomial_predict_visit_estimates <- function(
    degree = NULL, group_values,
    n_groups, coefficients, prediction_grid
) {
    prediction_data <- data.frame(
        Time = as.numeric(
            prediction_grid$time_value
        ),
        Group = factor(
            prediction_grid$group,
            levels = levels(
                group_values
            )
        )
    )

    if (n_groups > 1L) {
        prediction_matrix <- stats::model.matrix(
            ~ stats::poly(
                Time,
                degree,
                raw = TRUE
            ) * Group,
            data = prediction_data
        )
    } else {
        prediction_matrix <- stats::model.matrix(
            ~ stats::poly(
                Time,
                degree,
                raw = TRUE
            ),
            data = prediction_data
        )
    }

    predicted_values <- coefficients %*%
        t(
            prediction_matrix
        )
    list(predicted_values = predicted_values)
}

# Construct the VMM
.polynomial_construct_the_vmm <- function(
    assay, estimator = "masigpro",
    feature_ids, prediction_grid, predicted_values
) {
    vmm_list <- lapply(
        seq_len(
            nrow(predicted_values)
        ),
        function(i) {
            data.frame(
                object_id = feature_ids[[i]],
                object_type = "gene",
                assay = assay,
                group = prediction_grid$group,
                visit = prediction_grid$visit,
                estimated_value = as.numeric(
                    predicted_values[
                        i, ,
                        drop = TRUE
                    ]
                ),
                estimator = estimator,
                stringsAsFactors = FALSE
            )
        }
    )

    vmm_new <- S4Vectors::DataFrame(
        do.call(
            rbind,
            vmm_list
        )
    )
    list(vmm_new = vmm_new)
}
