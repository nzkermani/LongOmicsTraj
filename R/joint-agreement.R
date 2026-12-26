#' Cross-group OTS agreement from joint resampling
#'
#' Estimates, for each feature, the probability that all groups share an
#' Ordinal Trajectory State (OTS) by resampling subjects within every group in
#' the same draw and re-estimating the workflow's centring from that draw's
#' changes of all groups before labelling them.
#'
#' @param object A `LongOmicsTraj` object on which [lot_from_empirical()],
#'   [lot_compute_deltas()] and [lot_compute_thresholds()] have been run for
#'   `assay`.
#' @param assay Assay name, as used in the workflow.
#' @param visits Visits in order, as used in the workflow.
#' @param group_col Column of the assay's `colData` giving the group.
#' @param center Centring to re-estimate in each draw: `"none"`, `"median"`,
#'   `"mean"` or `"relative"`. Defaults to the centring the workflow used.
#' @param n_draws Number of joint bootstrap draws.
#' @param seed Random seed.
#'
#' @details [lot_probabilistic_agreement()] multiplies the groups' OTS
#' probabilities, treating groups as independent with centring held at its
#' estimate. Centring estimated from all groups (for example relative
#' centring) makes the groups' changes dependent. Here each draw resamples
#' subjects with replacement within every group, recomputes each group's mean
#' profile per visit, re-applies the centring to all groups together, labels
#' the changes with the workflow's (fixed) thresholds, and records whether all
#' groups share an OTS. The mean over draws keeps the dependence that
#' centring creates. With centring `"none"` it equals the product formula up
#' to Monte Carlo error.
#'
#' The table has one row per feature: `object_id`, `p_shared` (the
#'   fraction of draws in which all groups had the same OTS) and
#'   `shared_label` (the most frequent shared OTS, `NA` if never shared),
#'   returned in `object@results$joint_agreement`, with the settings in
#'   `object@results$joint_agreement_settings`.
#'
#' @return The object, with these results added.
#'
#' @seealso [lot_ots_probabilities()], [lot_probabilistic_agreement()].
#'
#' @examples
#' ## See lot_ots_probabilities() for a workflow; then
#' ## lot <- lot_joint_agreement(lot, assay = "x", visits = visits)
#' ## head(lot@results$joint_agreement)
#' @export
lot_joint_agreement <- function(object, assay, visits, group_col = "group",
                                center = NULL, n_draws = 2000L, seed = 1L) {
    inp <- .lot_prob_inputs(object, assay, visits, group_col)
    if (is.null(center)) center <- .lot_workflow_centring(object)
    center <- match.arg(center, c("none", "median", "mean", "relative"))
    G <- length(inp$thr); nt <- length(visits) - 1L
    hits <- numeric(G); seen <- numeric(G)
    lab <- matrix(0L, G, 3L^nt)
    withr::with_seed(seed, for (b in seq_len(n_draws)) {
        mu <- lapply(inp$prof, function(a) {
            pick <- sample.int(dim(a)[3], replace = TRUE)
            rowMeans(a[, , pick, drop = FALSE], dims = 2L, na.rm = TRUE)
        })
        codes <- vapply(.lot_centre_changes(mu, center),
                        .lot_state_codes, integer(G), thr = inp$thr)
        ok <- stats::complete.cases(codes)
        same <- ok & apply(codes, 1, function(x) length(unique(x)) == 1L)
        hits <- hits + same; seen <- seen + ok
        idx <- which(same)
        lab[cbind(idx, codes[idx, 1] + 1L)] <- lab[cbind(idx, codes[idx, 1] + 1L)] + 1L
    })
    top <- max.col(lab, "first") - 1L
    tab <- S4Vectors::DataFrame(
        object_id = names(inp$thr), p_shared = hits / pmax(seen, 1),
        shared_label = ifelse(hits > 0, .lot_code_labels(top, nt), NA))
    object@results$joint_agreement <- tab
    object@results$joint_agreement_settings <- list(
        assay = assay, visits = visits, center = center, n_draws = n_draws,
        seed = seed)
    object
}

# The centring the workflow applied, from lot_compute_deltas()'s record.
.lot_workflow_centring <- function(object) {
    vc <- object@results$visit_centring
    if (is.null(vc) || !nrow(vc)) "none" else as.character(vc$method[1])
}

# Centred changes for each group from per-visit mean profiles (features x
# visits), applying the centring of lot_compute_deltas() to all groups.
.lot_centre_changes <- function(mu, center) {
    if (center %in% c("median", "mean")) {
        f <- if (center == "median") stats::median else base::mean
        mu <- lapply(mu, function(m) sweep(m, 2, apply(m, 2, f, na.rm = TRUE)))
    }
    d <- lapply(mu, function(m) m[, -1, drop = FALSE] - m[, -ncol(m), drop = FALSE])
    if (center != "relative") return(d)
    off <- t(vapply(d, function(x) apply(x, 2, stats::median, na.rm = TRUE),
                    numeric(ncol(d[[1]]))))
    shared <- apply(off, 2, stats::median)
    lapply(seq_along(d), function(i) sweep(d[[i]], 2, off[i, ] - shared))
}

# OTS as integer codes: up/flat/down per transition as base-3 digits
# (0 = up, 1 = flat, 2 = down), first transition least significant.
.lot_state_codes <- function(d, thr) {
    s <- (d > thr) - (d < -thr)
    as.integer(drop((1L - s) %*% 3L^(seq_len(ncol(d)) - 1L)))
}

# OTS labels (e.g. "up_flat") from integer codes.
.lot_code_labels <- function(code, nt) {
    dig <- vapply(seq_len(nt), function(t) (code %/% 3L^(t - 1L)) %% 3L,
                  numeric(length(code)))
    dig <- matrix(dig, ncol = nt)
    apply(dig, 1, function(x) paste(c("up", "flat", "down")[x + 1], collapse = "_"))
}
