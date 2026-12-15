#' Calculate consensus trajectory assignments
#'
#' Combines OTS assignments stored in a `DFrame` and returns a consensus
#' topology label for each molecular feature.
#'
#' Multiple estimator and group-specific assignments are first collapsed to
#' one topology label per molecular feature, estimator and group. Consensus is
#' then calculated across the resulting assignments.
#'
#' @param x A `DFrame` containing OTS assignments from multiple estimators.
#' @param min_agreement Minimum number of assignments that must agree before a
#'   consensus topology is assigned.
#' @param mode Consensus rule. `"majority"` assigns the most frequent topology
#'   when its count is at least `min_agreement`. `"strict"` assigns a topology
#'   only when all available assignments agree and the number of assignments is
#'   at least `min_agreement`.
#'
#' @return A `DFrame` containing one row per molecular feature with the
#'   consensus topology, agreement count and number of available assignments.
#'
#'
#' @examples
#' assignments <- S4Vectors::DataFrame(
#'   object_id = rep(
#'     c("gene_1", "gene_2"),
#'     each = 3
#'   ),
#'   estimator = rep(
#'     c("empirical", "lmm", "gam"),
#'     times = 2
#'   ),
#'   group = "treated",
#'   topology_label = c(
#'     "up_down",
#'     "up_down",
#'     "flat_flat",
#'     "down_up",
#'     "down_up",
#'     "down_up"
#'   )
#' )
#'
#' consensus <- lot_consensus(
#'   assignments,
#'   min_agreement = 2L,
#'   mode = "majority"
#' )
#'
#' as.data.frame(consensus)
#'
#' @rdname lot_consensus
#' @export
methods::setMethod(
    "lot_consensus",
    signature(
        x = "DFrame"
    ),
    function(
        x,
        min_agreement = 2L,
        mode = c(
            "strict",
            "majority"
        )
    ) {
        # Normalise options
        stage <- .consensus_normalise_options(min_agreement, mode)
        mode <- stage$mode
        min_agreement <- stage$min_agreement
        # Validate assignment schema
        stage <- .consensus_validate_assignment_schema(x)
        df <- stage$df
        # Select complete assignments
        stage <- .consensus_select_complete_assignments(df)
        df <- stage$df
        # Construct consensus matrix
        stage <- .consensus_construct_consensus_matrix(df)
        wide <- stage$wide
        topology_matrix <- stage$topology_matrix
        # Evaluate feature agreement
        stage <- .consensus_evaluate_feature_agreement(
            min_agreement, mode,
            topology_matrix
        )
        consensus_result <- stage$consensus_result
        result <- data.frame(
            object_id = as.character(wide$object_id),
            consensus_topology = vapply(
                consensus_result,
                function(item) {
                    item$consensus_topology
                }, character(1)
            ), agreement_count = vapply(consensus_result, function(item) {
                item$agreement_count
            }, integer(1)), n_available = vapply(consensus_result, function(
                item) {
                item$n_available
            }, integer(1)), stringsAsFactors = FALSE
        )
        S4Vectors::DataFrame(result)
    }
)
