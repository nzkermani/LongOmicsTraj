# Validate each input before attempting a join.
.ots_validate_columns <- function(deltas, thresholds) {
    required_deltas <- c(
        "object_id", "object_type", "assay", "group",
        "estimator", "transition_index", "from_visit", "to_visit",
        "transition", "delta_hat"
    )
    required_thresholds <- c("object_id", "assay", "delta_g")
    for (name in c("deltas", "thresholds")) {
        required <- if (
            name == "deltas") required_deltas else required_thresholds
        data <- if (name == "deltas") deltas else thresholds
        missing <- setdiff(required, colnames(data))
        if (length(missing)) {
            details <- paste(missing, collapse = ", ")
            stop("`", name, "` is missing required columns: ", details,
                call. = FALSE
            )
        }
    }
    invisible(NULL)
}

# Join on both feature and assay; the same identifier can occur in two assays.
.ots_join_thresholds <- function(deltas, thresholds) {
    changes <- data.table::as.data.table(as.list(deltas))
    limits <- data.table::as.data.table(as.list(thresholds))
    limits <- limits[, .(object_id, assay, delta_g)]
    data.table::setkeyv(changes, c("object_id", "assay"))
    data.table::setkeyv(limits, c("object_id", "assay"))
    changes <- limits[changes]
    if (anyNA(changes$delta_g)) {
        missing <- unique(changes$object_id[is.na(changes$delta_g)])
        details <- paste(utils::head(missing, 10L), collapse = ", ")
        stop("Missing thresholds for objects: ", details, call. = FALSE)
    }
    changes
}

# Changes exactly on either boundary retain the flat state.
.ots_assign_states <- function(changes) {
    changes[, state := "flat"]
    changes[delta_hat > delta_g, state := "up"]
    changes[delta_hat < -delta_g, state := "down"]
    changes
}

# Preserve chronology within every feature/assay/group/estimator combination.
.ots_combine_states <- function(changes) {
    data.table::setorderv(changes, c(
        "object_id", "object_type", "assay",
        "group", "estimator", "transition_index"
    ))
    states <- changes[, .(
        topology_label = paste(state, collapse = "_"), n_transitions = .N
    ), by = .(object_id, object_type, assay, group, estimator)]
    S4Vectors::DataFrame(as.data.frame(states))
}
