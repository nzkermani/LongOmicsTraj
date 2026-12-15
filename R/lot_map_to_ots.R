#' Internal OTS computation
#'
#' Converts molecular deltas into transition states using feature-specific
#' thresholds and combines those states into Ordinal Trajectory State
#' labels.
#'
#' @param deltas A data frame or `DataFrame` containing molecular-change
#'   estimates.
#' @param thresholds A data frame or `DataFrame` containing feature-specific
#'   thresholds.
#'
#' @return A `DataFrame` containing Ordinal Trajectory State assignments.
#'
#' @keywords internal
.compute_ots <- function(deltas, thresholds) {
    .ots_validate_columns(deltas, thresholds)
    changes <- .ots_join_thresholds(deltas, thresholds)
    changes <- .ots_assign_states(changes)
    .ots_combine_states(changes)
}

#' Map molecular changes to Ordinal Trajectory States
#'
#' Classifies feature-level molecular changes between consecutive visits and
#' combines the transition states into Ordinal Trajectory State labels.
#'
#' The method uses delta estimates and thresholds already stored in the
#' `LongOmicsTraj` object.
#'
#' @param object A `LongOmicsTraj` object.
#' @param visits Character vector giving the visits in chronological order.
#' @param overwrite Logical; overwrite existing OTS results when `TRUE`.
#' @param ... Additional arguments reserved for future extensions.
#'
#' @return A `LongOmicsTraj` object with updated OTS assignments.
#' @examples
#' data("lot_glucold_ots")
#'
#' visits <- c(
#'   "Baseline",
#'   "6 Months",
#'   "30 Months"
#' )
#'
#' fitted <- lot_map_to_ots(
#'   object = lot_glucold_ots,
#'   visits = visits,
#'   overwrite = TRUE
#' )
#'
#' utils::head(
#'   as.data.frame(
#'     lot_ots(fitted)
#'   )
#' )
#' @rdname lot_map_to_ots
#' @export
methods::setMethod(
    "lot_map_to_ots",
    "LongOmicsTraj",
    function(object,
                visits,
                overwrite = FALSE,
                ...) {
        if (nrow(lot_ots(object)) > 0L && !isTRUE(overwrite)) {
            message(
                "OTS labels already exist. ",
                "Use `overwrite = TRUE` to recompute."
            )

            return(object)
        }

        if (nrow(lot_deltas(object)) == 0L) {
            stop(
                "No deltas found. Run `lot_compute_deltas()` before ",
                "`lot_map_to_ots()`.",
                call. = FALSE
            )
        }

        if (nrow(lot_thresholds(object)) == 0L) {
            stop(
                "No thresholds found. Run `lot_compute_thresholds()` before ",
                "`lot_map_to_ots()`.",
                call. = FALSE
            )
        }

        lot_ots(object) <- .compute_ots(
            deltas = lot_deltas(object),
            thresholds = lot_thresholds(object)
        )

        lot_history(object) <- c(
            lot_history(object),
            list(
                list(
                    step = "lot_map_to_ots",
                    time = Sys.time(),
                    visits = visits
                )
            )
        )

        methods::validObject(object)

        object
    }
)
