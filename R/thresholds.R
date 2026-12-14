#' Compute molecular-change thresholds
#'
#' Computes feature-specific thresholds used to classify molecular changes
#' between consecutive visits as down, flat or up.
#'
#' Thresholds are calculated from the delta estimates already stored in the
#' `LongOmicsTraj` object. The function supports fixed, global MAD,
#' feature-specific MAD, hybrid and quantile-based thresholding.
#'
#' @param object A `LongOmicsTraj` object.
#' @param assay Name of the assay for which thresholds should be computed.
#' @param method Threshold-estimation method. One of `"fixed"`,
#'   `"global_mad"`, `"gene_mad"`, `"hybrid"` or `"quantile"`.
#' @param delta_min Optional minimum threshold value. When `NULL`, the median
#'   absolute delta across all objects and transitions is used.
#' @param k Numeric scaling factor applied to MAD-based thresholds.
#' @param prob Probability used for quantile-based threshold estimation.
#' @param visits Character vector giving the visits in chronological order.
#'   When omitted, `lot_settings(object)$visits` is used.
#' @param overwrite Logical; overwrite existing thresholds for the selected
#'   assay when `TRUE`.
#' @param verbose Logical; print progress messages.
#'
#' @return A `LongOmicsTraj` object with updated threshold results.
#'
#' @details
#' Delta values are grouped by molecular object and converted into a matrix
#' of adjacent-visit changes. The available thresholding methods are:
#'
#' \describe{
#'   \item{`fixed`}{
#'     Uses the same `delta_min` threshold for every object.
#'   }
#'   \item{`global_mad`}{
#'     Uses a single threshold based on the global median MAD.
#'   }
#'   \item{`gene_mad`}{
#'     Uses an object-specific MAD threshold.
#'   }
#'   \item{`hybrid`}{
#'     Uses the maximum of `delta_min` and the object-specific MAD threshold.
#'   }
#'   \item{`quantile`}{
#'     Uses the maximum of `delta_min` and an object-specific absolute-delta
#'     quantile.
#'   }
#' }
#'
#' The function supports both gene-level and cluster-level delta results.
#' Object type is inferred from identifiers beginning with `"cluster_"`.
#' @examples
#' data("lot_glucold_ots")
#'
#' visits <- c(
#'   "Baseline",
#'   "6 Months",
#'   "30 Months"
#' )
#'
#' fitted <- lot_compute_thresholds(
#'   object = lot_glucold_ots,
#'   assay = "transcriptomics",
#'   method = "hybrid",
#'   visits = visits,
#'   overwrite = TRUE
#' )
#'
#' thresholds <- as.data.frame(
#'   lot_thresholds(fitted)
#' )
#'
#' utils::head(
#'   thresholds[
#'     ,
#'     c(
#'       "object_id",
#'       "delta_g",
#'       "threshold_method"
#'     )
#'   ]
#' )
#' @rdname lot_compute_thresholds
#' @export
methods::setMethod(
    "lot_compute_thresholds",
    "LongOmicsTraj",
    function(
        object,
        assay,
        method = c(
            "fixed",
            "global_mad",
            "gene_mad",
            "hybrid",
            "quantile"
        ),
        delta_min = NULL,
        k = 0.25,
        prob = 0.75,
        visits,
        overwrite = FALSE,
        verbose = TRUE
    ) {
        # Normalise options
        stage <- .threshold_normalise_options(
            object, assay, method, visits,
            overwrite
        )
        method <- stage$method
        visits <- stage$visits
        old_thresholds <- stage$old_thresholds
        # Delta-driven threshold calculation
        stage <- .threshold_delta_driven_threshold_calculation(object)
        diff_mat <- stage$diff_mat
        abs_diff_mat <- stage$abs_diff_mat
        # Threshold statistics
        stage <- .threshold_threshold_statistics(
            method, delta_min, k, prob,
            diff_mat, abs_diff_mat
        )
        tau_g <- stage$tau_g
        q_g <- stage$q_g
        delta_min_0 <- stage$delta_min_0
        delta_min <- stage$delta_min
        tau_baseline <- stage$tau_baseline
        q_baseline <- stage$q_baseline
        tau_adjusted <- stage$tau_adjusted
        q_adjusted <- stage$q_adjusted
        delta_g <- stage$delta_g
        # Build threshold results
        stage <- .threshold_build_threshold_results(
            assay, method, delta_min, k,
            prob, diff_mat, tau_g, q_g, delta_min_0, tau_baseline, q_baseline,
            tau_adjusted, q_adjusted, delta_g
        )
        new_thresholds <- stage$new_thresholds
        # Assign threshold results
        stage <- .threshold_assign_threshold_results(
            object, assay, overwrite,
            old_thresholds, new_thresholds
        )
        object <- stage$object
        lot_settings(object)[[paste0("threshold_", assay)]] <- list(
            method = method, delta_min = delta_min,
            delta_min_0 = delta_min_0, k = k, prob = prob, visits = visits,
            time = Sys.time()
        )
        lot_history(object) <- c(lot_history(object), list(list(
            step = "lot_compute_thresholds",
            assay = assay, method = method, n_features = nrow(diff_mat),
            n_adjacent_pairs = ncol(diff_mat),
            time = Sys.time()
        )))
        if (isTRUE(verbose)) {
            message(
                "Computed ", method, " thresholds for assay '", assay,
                    "' using ",
                nrow(diff_mat),
                " objects and ", ncol(diff_mat), " transitions."
            )
        }
        methods::validObject(object)
        object
    }
)
