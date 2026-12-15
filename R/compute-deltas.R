#' Compute between-visit molecular changes
#'
#' Calculates feature-level changes between consecutive visits from the
#' visit-level molecular trajectories stored in a `LongOmicsTraj` object.
#'
#' @param object A `LongOmicsTraj` object.
#' @param assay Name of the assay to process.
#' @param visits Character vector giving the visits in chronological order.
#' @param overwrite Logical; overwrite existing delta results when `TRUE`.
#' @param center Character string controlling between-visit centring of the
#'   visit-level trajectories before changes are calculated. `"none"` (the
#'   default) uses the trajectories as estimated. `"median"` or `"mean"`
#'   subtracts, within each group and visit, the median or mean of the
#'   estimated values across all features of the assay. Centring removes
#'   visit-wide offsets that affect every feature in the same direction,
#'   such as differences in capture efficiency or tissue composition between
#'   ordered spatial windows, so that topology labels describe relative
#'   rather than global change. `"relative"` removes only each group's
#'   deviation from the shift shared by all groups: for every group and
#'   transition, the median change across features is computed, and the
#'   difference between that median and the median of it across groups is
#'   subtracted. Shifts common to all groups (likely biological) are kept;
#'   shifts specific to one group (likely technical) are removed.
#'
#' @return A `LongOmicsTraj` object with updated delta results. When
#'   centring is applied, the offset removed for each group and visit is
#'   stored in `results$visit_centring`.
#'
#' @details
#' `"median"` and `"mean"` centring assume that most features do not change
#' between consecutive visits, or change up and down in similar numbers. When
#' many features genuinely shift in one direction in every group, they remove
#' part of that real change. `"relative"` does not need this assumption, but
#' it needs at least three groups so that the shared shift can be estimated
#' robustly; with two groups the shared shift is their average.
#' For `"relative"`, `results$visit_centring` stores, per group and
#' transition, the offset removed from that group's changes.
#'
#' @examples
#' data("lot_glucold_ots")
#'
#' visits <- c(
#'   "Baseline",
#'   "6 Months",
#'   "30 Months"
#' )
#'
#' fitted <- lot_compute_deltas(
#'   object = lot_glucold_ots,
#'   assay = "transcriptomics",
#'   visits = visits,
#'   overwrite = TRUE
#' )
#'
#' deltas <- as.data.frame(
#'   lot_deltas(fitted)
#' )
#'
#' utils::head(
#'   deltas[
#'     ,
#'     c(
#'       "object_id",
#'       "group",
#'       "transition",
#'       "delta_hat"
#'     )
#'   ]
#' )
#'
#' # Remove visit-wide offsets before computing changes
#' centred <- lot_compute_deltas(
#'   object = lot_glucold_ots,
#'   assay = "transcriptomics",
#'   visits = visits,
#'   overwrite = TRUE,
#'   center = "median"
#' )
#'
#' as.data.frame(lot_results(centred)$visit_centring)
#'
#' @rdname lot_compute_deltas
#' @export
setMethod(
    "lot_compute_deltas",
    "LongOmicsTraj",
    function(
        object,
        assay,
        visits,
        overwrite = FALSE,
        center = c("none", "median", "mean", "relative")
    ) {
        center <- match.arg(center)

        if (!overwrite && nrow(lot_deltas(object)) > 0) {
            stop("Deltas already exist. Use overwrite=TRUE.", call. = FALSE)
        }

        vmm <- lot_vmm(object)

        if (nrow(vmm) == 0) {
            stop("VMM is empty. Run a lot_from_* method first.", call. = FALSE)
        }

        stage <- .delta_center_visits(object, vmm, center)
        object <- stage$object
        vmm <- stage$vmm
        # Ensure visit ordering
        vmm$visit <- factor(vmm$visit, levels = visits, ordered = TRUE)

        # Order properly
        vmm <- vmm[order(vmm$object_id, vmm$group, vmm$visit), ]

        stage <- .delta_profile_changes(vmm)
        deltas <- stage$deltas
        stage <- .delta_center_changes(object, deltas, center)
        object <- stage$object
        deltas <- stage$deltas
        lot_deltas(object) <- S4Vectors::DataFrame(deltas)

        object
    }
)
