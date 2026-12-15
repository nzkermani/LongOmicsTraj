make_trajectory_test_object <- function(n_features = 12L) {
    visits <- paste0("v", 1:4)
    metadata <- expand.grid(
        visit = visits, subject = seq_len(6),
        group = c("control", "treated"),
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    metadata$sample_id <- paste0("s", seq_len(nrow(metadata)))
    metadata$subject_id <- paste(metadata$group, metadata$subject, sep = "_")
    metadata$time <- match(metadata$visit, visits) - 1
    expression <- vapply(seq_len(n_features), function(feature) {
        pattern <- switch(as.character((feature - 1L) %% 3L),
            "0" = metadata$time,
            "1" = -metadata$time,
            "2" = c(0, 1, 1, 0)[metadata$time + 1L]
        )
        5 + feature / 10 + pattern + metadata$subject / 5 +
            sin(metadata$subject * (metadata$time + 1) + feature) / 20
    }, numeric(nrow(metadata)))
    expression <- t(expression)
    dimnames(expression) <- list(
        paste0("g", seq_len(n_features)),
        metadata$sample_id
    )
    lot_create(expression, metadata,
        visit_levels = visits,
        time_values = stats::setNames(0:3, visits)
    )
}

make_trajectory_test_ots <- function() {
    object <- make_trajectory_test_object()
    object <- lot_from_empirical(object, "transcriptomics",
        visits = paste0("v", 1:4),
        verbose = FALSE
    )
    object <- lot_compute_deltas(object, "transcriptomics",
        visits = paste0("v", 1:4)
    )
    object <- lot_compute_thresholds(object, "transcriptomics",
        method = "fixed",
        delta_min = 0.2, visits = paste0("v", 1:4)
    )
    lot_map_to_ots(object, visits = paste0("v", 1:4))
}
