# Internal stages for adjacent-visit changes.

# Internal delta center visits stage.
.delta_center_visits <- function(object, vmm, center) {
    # Optional between-visit centring (removes visit-wide offsets)
    if (center %in% c("median", "mean")) {
        fun <- if (center == "median") stats::median else base::mean
        key <- paste(vmm$group, vmm$visit, sep = "\r")
        offset <- tapply(vmm$estimated_value, key, fun, na.rm = TRUE)
        vmm$estimated_value <- vmm$estimated_value - offset[key]
        parts <- strsplit(names(offset), "\r", fixed = TRUE)
        lot_results(object)$visit_centring <- S4Vectors::DataFrame(
            group = vapply(parts, `[`, character(1), 1L),
            visit = vapply(parts, `[`, character(1), 2L),
            method = center,
            offset = as.numeric(offset)
        )
    }
    list(object = object, vmm = vmm)
}

# Internal delta profile changes stage.
.delta_profile_changes <- function(vmm) {
    # Compute deltas
    delta_list <- split(seq_len(nrow(vmm)),
        list(vmm$object_id, vmm$group),
        drop = TRUE
    )

    res <- lapply(delta_list, function(indices) {
        df <- vmm[indices, , drop = FALSE]

        if (nrow(df) < 2) {
            return(NULL)
        }

        df <- df[order(df$visit), ]

        data.frame(
            object_id = df$object_id[-1],
            object_type = df$object_type[-1],
            assay = df$assay[-1],
            group = df$group[-1],
            estimator = df$estimator[-1],
            transition_index = seq_len(nrow(df) - 1),
            from_visit = df$visit[-nrow(df)],
            to_visit = df$visit[-1],
            transition = paste(df$visit[-nrow(df)], df$visit[-1],
                sep = "_"),
            delta_hat = diff(df$estimated_value),
            stringsAsFactors = FALSE
        )
    })

    deltas <- do.call(rbind, res)
    list(deltas = deltas)
}

# Internal delta center changes stage.
.delta_center_changes <- function(object, deltas, center) {
    # Optional group-relative centring of changes
    if (center == "relative") {
        groups <- unique(deltas$group)
        if (length(groups) < 2L) {
            stop("center = \"relative\" needs at least two groups.",
                call. = FALSE)
        }
        if (length(groups) < 3L) {
            warning(
                "center = \"relative\" with two groups uses their average ",
                "shift as the shared shift.",
                call. = FALSE
            )
        }
        key <- paste(deltas$group, deltas$transition, sep = "\r")
        off <- tapply(deltas$delta_hat, key, stats::median, na.rm = TRUE)
        parts <- strsplit(names(off), "\r", fixed = TRUE)
        og <- vapply(parts, `[`, character(1), 1L)
        ot <- vapply(parts, `[`, character(1), 2L)
        shared <- tapply(as.numeric(off), ot, stats::median)
        adj <- as.numeric(off) - shared[ot]
        names(adj) <- names(off)
        deltas$delta_hat <- deltas$delta_hat - adj[key]
        lot_results(object)$visit_centring <- S4Vectors::DataFrame(
            group = og,
            transition = ot,
            method = center,
            shared_shift = as.numeric(shared[ot]),
            offset = as.numeric(adj)
        )
    }
    list(object = object, deltas = deltas)
}
