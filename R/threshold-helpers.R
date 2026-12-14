# Internal steps for this workflow.
# Normalise options
.threshold_normalise_options <- function(
    object, assay, method = c(
        "fixed", "global_mad", "gene_mad", "hybrid",
        "quantile"
    ),
    visits, overwrite = FALSE
) {
    method <- match.arg(method)

    if (missing(visits)) {
        visits <- lot_settings(object)$visits
    }

    if (
        is.null(visits) ||
            length(visits) < 2L
    ) {
        stop(
            "At least two ordered visits are required.",
            call. = FALSE
        )
    }

    old_thresholds <- lot_thresholds(object)

    if (
        nrow(old_thresholds) > 0L &&
            "assay" %in% colnames(old_thresholds) &&
            assay %in% old_thresholds$assay &&
            !isTRUE(overwrite)
    ) {
        stop(
            "Thresholds for assay '",
            assay,
            "' already exist. Use `overwrite = TRUE` to recompute.",
            call. = FALSE
        )
    }
    list(method = method, visits = visits, old_thresholds = old_thresholds)
}

# Delta-driven threshold calculation
.threshold_delta_driven_threshold_calculation <- function(object) {
    deltas <- lot_deltas(object)

    if (nrow(deltas) == 0L) {
        stop(
            "No deltas found. Run `lot_compute_deltas()` first.",
            call. = FALSE
        )
    }

    split_deltas <- split(
        deltas$delta_hat,
        deltas$object_id
    )

    diff_mat <- do.call(
        rbind,
        split_deltas
    )

    diff_mat <- as.matrix(
        diff_mat
    )

    rownames(diff_mat) <- names(
        split_deltas
    )

    abs_diff_mat <- abs(
        diff_mat
    )
    list(diff_mat = diff_mat, abs_diff_mat = abs_diff_mat)
}

# Threshold statistics
.threshold_threshold_statistics <- function(
    method = c("fixed", "global_mad", "gene_mad", "hybrid", "quantile"),
    delta_min = NULL,
    k = 0.25, prob = 0.75, diff_mat, abs_diff_mat
) {
    tau_g <- matrixStats::rowMads(
        diff_mat,
        constant = 1.4826,
        na.rm = TRUE
    )

    q_g <- matrixStats::rowQuantiles(
        abs_diff_mat,
        probs = prob,
        na.rm = TRUE,
        drop = TRUE
    )

    delta_min_0 <- stats::median(
        abs_diff_mat,
        na.rm = TRUE
    )

    if (is.null(delta_min)) {
        delta_min <- delta_min_0
    }

    tau_baseline <- stats::median(
        tau_g[
            is.finite(tau_g) &
                tau_g > 0
        ],
        na.rm = TRUE
    )

    q_baseline <- stats::median(
        q_g[
            is.finite(q_g) &
                q_g > 0
        ],
        na.rm = TRUE
    )

    if (!is.finite(tau_baseline)) {
        tau_baseline <- 0
    }

    if (!is.finite(q_baseline)) {
        q_baseline <- 0
    }

    tau_adjusted <- pmax(
        tau_g,
        tau_baseline,
        na.rm = TRUE
    )

    tau_adjusted[
        !is.finite(tau_adjusted)
    ] <- tau_baseline

    q_adjusted <- pmax(
        q_g,
        q_baseline,
        na.rm = TRUE
    )

    q_adjusted[
        !is.finite(q_adjusted)
    ] <- q_baseline

    global_mad_delta <- max(
        delta_min,
        k * tau_baseline
    )

    delta_g <- switch(method,
        fixed = rep(
            delta_min,
            nrow(diff_mat)
        ),
        global_mad = rep(
            global_mad_delta,
            nrow(diff_mat)
        ),
        gene_mad = k * tau_adjusted,
        hybrid = pmax(
            delta_min,
            k * tau_adjusted
        ),
        quantile = pmax(
            delta_min,
            q_adjusted
        )
    )
    list(
        tau_g = tau_g, q_g = q_g, delta_min_0 = delta_min_0,
        delta_min = delta_min,
        tau_baseline = tau_baseline, q_baseline = q_baseline,
        tau_adjusted = tau_adjusted,
        q_adjusted = q_adjusted, delta_g = delta_g
    )
}

# Build threshold results
.threshold_build_threshold_results <- function(
    assay, method = c("fixed", "global_mad", "gene_mad", "hybrid", "quantile"),
    delta_min = NULL, k = 0.25, prob = 0.75, diff_mat, tau_g, q_g, delta_min_0,
    tau_baseline,
    q_baseline, tau_adjusted, q_adjusted, delta_g
) {
    object_ids <- rownames(
        diff_mat
    )

    object_type <- ifelse(
        grepl(
            "^cluster_",
            object_ids
        ),
        "cluster",
        "gene"
    )

    new_thresholds <- S4Vectors::DataFrame(
        object_id = object_ids,
        object_type = object_type,
        assay = assay,
        threshold_method = method,
        n_adjacent_pairs = ncol(diff_mat),
        tau_g = tau_g,
        tau_baseline = tau_baseline,
        tau_adjusted = tau_adjusted,
        q_abs_delta = q_g,
        q_baseline = q_baseline,
        q_adjusted = q_adjusted,
        delta_min = delta_min,
        delta_min_0 = delta_min_0,
        k = k,
        prob = prob,
        delta_g = delta_g
    )
    list(new_thresholds = new_thresholds)
}

# Assign threshold results
.threshold_assign_threshold_results <- function(
    object, assay,
    overwrite = FALSE, old_thresholds, new_thresholds
) {
    if (
        nrow(old_thresholds) > 0L &&
            isTRUE(overwrite)
    ) {
        old_thresholds <- old_thresholds[
            old_thresholds$assay != assay, ,
            drop = FALSE
        ]
    }

    if (nrow(old_thresholds) > 0L) {
        lot_thresholds(object) <- S4Vectors::DataFrame(
            rbind(
                old_thresholds,
                new_thresholds
            )
        )
    } else {
        lot_thresholds(object) <- new_thresholds
    }
    list(object = object)
}
