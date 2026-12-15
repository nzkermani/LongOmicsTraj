# Assign spatial windows before section-level aggregation.

# Internal spatial assign windows stage.
.spatial_assign_windows <- function(spots, window_col, depth_col, breaks,
    window_levels) {
    if (is.null(window_col) == is.null(depth_col)) {
        stop("Give exactly one of `window_col` or `depth_col`.", call. = FALSE)
    }
    if (!is.null(depth_col)) {
        if (is.null(breaks) || is.null(window_levels) || length(
            window_levels
        ) != length(breaks) - 1L) {
            stop(
                "With `depth_col`, give `breaks` and one ",
                "`window_levels` label per interval.",
                call. = FALSE
            )
        }
        window <- as.character(cut(spots[[depth_col]],
            breaks = breaks, labels = window_levels,
            include.lowest = TRUE
        ))
    } else {
        window <- as.character(spots[[window_col]])
        if (is.null(window_levels)) {
            stop("Give `window_levels` (window labels in depth order).",
                call. = FALSE
            )
        }
    }
    list(window = window, window_levels = window_levels)
}
