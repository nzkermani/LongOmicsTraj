# Stabilise dispersion estimates before applying a threshold rule.

# Internal threshold adjust dispersion stage.
.threshold_adjust_dispersion <- function(tau_g, q_g) {
    tau_baseline <- stats::median(
        tau_g[
            is.finite(tau_g) &
                tau_g > 0
        ],
        na.rm = TRUE
    )

    q_baseline <- stats::median(
        q_g[
            is.finite(q_g) &
                q_g > 0
        ],
        na.rm = TRUE
    )

    if (!is.finite(tau_baseline)) {
        tau_baseline <- 0
    }

    if (!is.finite(q_baseline)) {
        q_baseline <- 0
    }

    tau_adjusted <- pmax(
        tau_g,
        tau_baseline,
        na.rm = TRUE
    )

    tau_adjusted[
        !is.finite(tau_adjusted)
    ] <- tau_baseline

    q_adjusted <- pmax(
        q_g,
        q_baseline,
        na.rm = TRUE
    )

    q_adjusted[
        !is.finite(q_adjusted)
    ] <- q_baseline
    list(tau_baseline = tau_baseline, q_baseline = q_baseline,
        tau_adjusted = tau_adjusted, q_adjusted = q_adjusted)
}
