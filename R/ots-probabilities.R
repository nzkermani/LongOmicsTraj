#' Probabilistic Ordinal Trajectory States
#'
#' Estimates, for every feature and group, the probability of each Ordinal
#' Trajectory State (OTS) instead of a single hard label, by propagating the
#' uncertainty of the group's changes between consecutive visits through the
#' same thresholds that [lot_map_to_ots()] uses.
#'
#' @param object A `LongOmicsTraj` object on which [lot_from_empirical()],
#'   [lot_compute_deltas()] and [lot_compute_thresholds()] have been run for
#'   `assay`.
#' @param assay Assay name, as used in the workflow.
#' @param visits Visits in order, as used in the workflow.
#' @param method `"model"` (default) or `"bootstrap"`. See Details.
#' @param group_col Column of the assay's `colData` giving the group.
#' @param n_draws Number of Monte Carlo draws (model) or bootstrap samples.
#' @param prior_df Prior degrees of freedom for moderating the subject-level
#'   variances of the changes (model only); 0 gives the unmoderated sample
#'   covariance.
#' @param seed Random seed.
#'
#' @details Each subject (for example a tissue section or a patient)
#' contributes one change per transition: its profile at the later visit minus
#' its profile at the earlier one. With `method = "model"`, the group's change
#' vector is taken as multivariate t around the workflow's (centred) estimate,
#' with scale matrix \eqn{\tilde S / n}, where \eqn{\tilde S} moderates the
#' subjects' sample covariance towards a diagonal prior built from the median
#' variance of each transition across features, with `prior_df` degrees of
#' freedom (as in empirical-Bayes moderated statistics), and \eqn{n} is the
#' number of subjects observed at every visit. Draws are labelled with the
#' feature's threshold. With `method = "bootstrap"`, subjects are resampled
#' with replacement within each group, the group's mean profile per visit is
#' recomputed, and the workflow's centring adjustment is subtracted. In both
#' methods centring offsets and thresholds are held fixed, so probabilities
#' describe uncertainty in the changes given the workflow's choices.
#'
#' Model draws are independent across features, so each feature's
#' probabilities are its own Monte Carlo estimate.
#'
#' With three subjects per group the bootstrap sees only a handful of
#' distinct resamples and tends to be overconfident, whereas the moderated
#' model stays slightly conservative; the model is therefore the default. In
#' simulation the bootstrap was better calibrated with eight subjects per
#' group.
#'
#' @return The object, with `object@results$ots_probabilities`: a `DataFrame`
#'   with columns `object_id`, `group`, `topology_label` and `probability`
#'   (labels with probability 0 are omitted), and
#'   `object@results$ots_probability_settings`.
#'
#' @seealso [lot_probabilistic_agreement()] for the probability that groups
#'   share an OTS.
#'
#' @examples
#' set.seed(1)
#' visits <- c("v1", "v2", "v3")
#' meta <- expand.grid(subject = 1:4, visit = visits, group = c("A", "B", "C"))
#' meta$subject_id <- paste(meta$group, meta$subject, sep = "_")
#' meta$sample_id <- paste(meta$subject_id, meta$visit, sep = "_")
#' expr <- matrix(rnorm(40 * nrow(meta)), 40,
#'                dimnames = list(paste0("g", 1:40), meta$sample_id))
#' expr[1:10, meta$visit == "v3"] <- expr[1:10, meta$visit == "v3"] + 2
#' lot <- lot_create(expression = expr, metadata = meta, assay = "x",
#'                   visit_levels = visits)
#' lot <- lot_from_empirical(lot, assay = "x", visits = visits,
#'                           group_col = "group", verbose = FALSE)
#' lot <- lot_compute_deltas(lot, assay = "x", visits = visits)
#' lot <- lot_compute_thresholds(lot, assay = "x", visits = visits,
#'                               verbose = FALSE)
#' lot <- lot_ots_probabilities(lot, assay = "x", visits = visits,
#'                              n_draws = 500)
#' head(lot@results$ots_probabilities)
#' head(lot_probabilistic_agreement(lot))
#'
#' @export
lot_ots_probabilities <- function(object, assay, visits,
                                  method = c("model", "bootstrap"),
                                  group_col = "group", n_draws = 2000L,
                                  prior_df = 4, seed = 1L) {
    method <- match.arg(method)
    inp <- .lot_prob_inputs(object, assay, visits, group_col)
    withr::with_seed(seed, {
        out <- lapply(names(inp$subj), function(g) {
            draws <- if (method == "model") {
                .lot_model_draws(inp$subj[[g]], inp$est[[g]], n_draws, prior_df)
            } else {
                .lot_boot_draws(inp$prof[[g]], inp$adj[[g]], n_draws)
            }
            .lot_tabulate_states(draws, inp$thr, g)
        })
    })
    object@results$ots_probabilities <- S4Vectors::DataFrame(do.call(rbind, out))
    object@results$ots_probability_settings <- list(
        assay = assay, visits = visits, method = method, n_draws = n_draws,
        prior_df = if (method == "model") prior_df else NA, seed = seed)
    object
}

# Collect subject profiles, subject-level changes, the workflow's centred
# group changes, their centring adjustment and the thresholds.
.lot_prob_inputs <- function(object, assay, visits, group_col) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop("`object` must be a LongOmicsTraj object.", call. = FALSE)
    }
    d <- as.data.frame(object@deltas)
    thr <- as.data.frame(object@thresholds)
    if (nrow(d) == 0L || nrow(thr) == 0L) {
        stop("Run lot_compute_deltas() and lot_compute_thresholds() first.",
             call. = FALSE)
    }
    if ("assay" %in% colnames(thr)) thr <- thr[thr$assay == assay, ]
    se <- MultiAssayExperiment::experiments(object@mae)[[assay]]
    if (is.null(se)) stop("Assay not found: ", assay, call. = FALSE)
    meta <- as.data.frame(SummarizedExperiment::colData(se))
    if (!group_col %in% colnames(meta)) {
        stop("Column not found in colData: ", group_col, call. = FALSE)
    }
    mat <- as.matrix(SummarizedExperiment::assay(se))
    feats <- unique(d$object_id)
    prof <- .lot_subject_profiles(mat[feats, , drop = FALSE], meta, visits,
                                  group_col)
    est <- .lot_group_changes(d, feats, visits)
    adj <- lapply(names(prof), function(g) {
        .lot_raw_changes(prof[[g]]) - est[[g]]
    })
    names(adj) <- names(prof)
    subj <- lapply(prof, .lot_subject_changes)
    list(prof = prof, subj = subj, est = est, adj = adj,
         thr = stats::setNames(thr$delta_g, thr$object_id)[feats])
}

# Per group, an array features x visits x subjects of subject profiles (mean
# of a subject's samples at a visit; NA where the visit is missing).
.lot_subject_profiles <- function(mat, meta, visits, group_col) {
    groups <- unique(as.character(meta[[group_col]]))
    out <- lapply(groups, function(g) {
        m <- meta[as.character(meta[[group_col]]) == g &
                      meta$visit %in% visits, , drop = FALSE]
        subs <- unique(as.character(m$subject_id))
        a <- array(NA_real_, c(nrow(mat), length(visits), length(subs)),
                   dimnames = list(rownames(mat), visits, subs))
        for (s in subs) for (v in visits) {
            ids <- rownames(m)[m$subject_id == s & m$visit == v]
            if (length(ids)) a[, v, s] <- rowMeans(mat[, ids, drop = FALSE])
        }
        a
    })
    stats::setNames(out, groups)
}

# Group changes between consecutive visits from subject profiles, computed
# as differences of visit means (as the empirical estimator does).
.lot_raw_changes <- function(a) {
    mu <- rowMeans(a, dims = 2L, na.rm = TRUE)
    mu[, -1, drop = FALSE] - mu[, -ncol(mu), drop = FALSE]
}

# Subject-level changes: an array features x transitions x subjects.
.lot_subject_changes <- function(a) {
    a[, -1, , drop = FALSE] - a[, -dim(a)[2], , drop = FALSE]
}

# The workflow's (centred) group changes as features x transitions matrices.
.lot_group_changes <- function(d, feats, visits) {
    d <- d[order(d$transition_index), ]
    groups <- unique(as.character(d$group))
    out <- lapply(groups, function(g) {
        dg <- d[d$group == g, ]
        m <- matrix(NA_real_, length(feats), length(visits) - 1L,
                    dimnames = list(feats, NULL))
        m[cbind(match(dg$object_id, feats), dg$transition_index)] <- dg$delta_hat
        m
    })
    stats::setNames(out, groups)
}

# Monte Carlo draws of a group's change vectors from a moderated multivariate
# t: returns an array features x transitions x draws.
.lot_model_draws <- function(sc, est, n_draws, prior_df) {
    nt <- dim(sc)[2]
    keep <- apply(!is.na(sc), 3, all)
    if (sum(keep) < 2L) {
        stop("Fewer than two subjects observed at every visit.", call. = FALSE)
    }
    sc <- sc[, , keep, drop = FALSE]
    n <- dim(sc)[3]
    S <- .lot_feature_cov(sc)
    s0 <- apply(S[, (seq_len(nt) - 1L) * nt + seq_len(nt), drop = FALSE], 2,
                stats::median, na.rm = TRUE)
    dfp <- n - 1 + prior_df
    out <- array(NA_real_, c(nrow(est), nt, n_draws))
    ok <- which(stats::complete.cases(S) & stats::complete.cases(est))
    for (i in ok) {   # independent draws for every feature
        z <- matrix(stats::rnorm(n_draws * nt), n_draws, nt)
        w <- sqrt(dfp / stats::rchisq(n_draws, dfp))
        Si <- ((n - 1) * matrix(S[i, ], nt) + prior_df * diag(s0, nt)) / dfp
        L <- chol(Si / n + diag(1e-12, nt))
        out[i, , ] <- t(sweep((z %*% L) * w, 2, est[i, ], "+"))
    }
    out
}

# Per-feature sample covariance of subject changes, flattened to features x
# (transitions^2).
.lot_feature_cov <- function(sc) {
    nt <- dim(sc)[2]
    n <- dim(sc)[3]
    ctr <- sweep(sc, c(1, 2), rowMeans(sc, dims = 2L))
    out <- matrix(0, dim(sc)[1], nt * nt)
    for (a in seq_len(nt)) for (b in seq_len(nt)) {
        out[, (b - 1) * nt + a] <- rowSums(ctr[, a, ] * ctr[, b, ]) / (n - 1)
    }
    out
}

# Bootstrap draws of a group's centred changes: subjects resampled with
# replacement; returns an array features x transitions x draws.
.lot_boot_draws <- function(prof, adj, n_draws) {
    ns <- dim(prof)[3]
    out <- array(NA_real_, c(dim(prof)[1], dim(prof)[2] - 1L, n_draws))
    for (b in seq_len(n_draws)) {
        pick <- sample.int(ns, ns, replace = TRUE)
        out[, , b] <- .lot_raw_changes(prof[, , pick, drop = FALSE]) - adj
    }
    out
}

# Label draws with feature thresholds and tabulate OTS probabilities.
.lot_tabulate_states <- function(draws, thr, group) {
    st <- ifelse(draws > thr, "up", ifelse(draws < -thr, "down", "flat"))
    lab <- apply(st, c(1, 3), paste, collapse = "_")
    rows <- lapply(seq_len(nrow(lab)), function(i) {
        tb <- table(lab[i, ][!grepl("NA", lab[i, ])])
        if (!length(tb)) return(NULL)
        data.frame(object_id = names(thr)[i], group = group,
                   topology_label = names(tb),
                   probability = as.numeric(tb) / sum(tb),
                   stringsAsFactors = FALSE)
    })
    do.call(rbind, rows)
}

#' Probability that groups share an Ordinal Trajectory State
#'
#' From the probabilistic OTS of [lot_ots_probabilities()], computes for each
#' feature the probability that all groups have the same OTS,
#' \eqn{\sum_s \prod_g P_g(s)}, treating groups as independent given the
#' estimated centring and thresholds, and each group's most likely OTS.
#' Centring estimated from all groups makes them dependent; for agreement,
#' [lot_joint_agreement()] keeps that dependence and is preferred.
#'
#' @param object A `LongOmicsTraj` object after [lot_ots_probabilities()].
#' @param groups Groups to compare; defaults to all.
#'
#' @return A `DataFrame` with one row per feature: `object_id`, `p_shared`,
#'   `shared_label` (the OTS with the highest joint probability) and, per
#'   group, `top_<group>` and `p_top_<group>` (most likely OTS and its
#'   probability). The mean of `p_shared` is the expected fraction of
#'   features with the same OTS in all groups.
#'
#' @examples
#' ## See lot_ots_probabilities() for a complete example.
#' @export
lot_probabilistic_agreement <- function(object, groups = NULL) {
    p <- as.data.frame(object@results$ots_probabilities)
    if (!nrow(p)) stop("Run lot_ots_probabilities() first.", call. = FALSE)
    if (is.null(groups)) groups <- unique(p$group)
    p <- p[p$group %in% groups, ]
    w <- stats::reshape(p, idvar = c("object_id", "topology_label"),
                        timevar = "group", direction = "wide")
    pc <- paste0("probability.", groups)
    for (cc in setdiff(pc, colnames(w))) w[[cc]] <- 0
    w[pc][is.na(w[pc])] <- 0
    w$joint <- apply(as.matrix(w[pc]), 1, prod)
    agg <- split(w, w$object_id)
    out <- do.call(rbind, lapply(agg, .lot_agree_row, groups = groups, p = p))
    S4Vectors::DataFrame(out, row.names = NULL)
}

# One row of lot_probabilistic_agreement().
.lot_agree_row <- function(w, groups, p) {
    r <- data.frame(object_id = w$object_id[1], p_shared = sum(w$joint),
                    shared_label = w$topology_label[which.max(w$joint)],
                    stringsAsFactors = FALSE)
    for (g in groups) {
        pg <- p[p$object_id == w$object_id[1] & p$group == g, ]
        r[[paste0("top_", g)]] <- pg$topology_label[which.max(pg$probability)]
        r[[paste0("p_top_", g)]] <- max(pg$probability)
    }
    r
}
