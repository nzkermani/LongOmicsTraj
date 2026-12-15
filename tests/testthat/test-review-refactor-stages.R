test_that("visit centring and differences retain known values", {
    object <- LongOmicsTraj()
    vmm <- S4Vectors::DataFrame(object_id = c("g1", "g2", "g1", "g2"),
        object_type = "gene", assay = "rna", group = "a",
        estimator = "empirical", visit = c("v1", "v1", "v2", "v2"),
        estimated_value = c(5, 7, 10, 12))
    centred <- LongOmicsTraj:::.delta_center_visits(object, vmm, "median")
    expect_equal(as.numeric(centred$vmm$estimated_value), c(-1, 1, -1, 1))
    expect_equal(lot_results(centred$object)$visit_centring$offset, c(6, 11))
    changes <- LongOmicsTraj:::.delta_profile_changes(vmm)$deltas
    expect_equal(changes$delta_hat, c(5, 5))
    expect_equal(as.character(changes$from_visit), c("v1", "v1"))
    expect_equal(as.character(changes$to_visit), c("v2", "v2"))
})

test_that("relative centring removes group offsets and retains shared change", {
    deltas <- data.frame(group = rep(c("a", "b", "c"), each = 2),
        transition = "v1_v2", delta_hat = rep(2:4, each = 2))
    result <- LongOmicsTraj:::.delta_center_changes(
        LongOmicsTraj(), deltas, "relative")
    expect_equal(as.numeric(result$deltas$delta_hat), rep(3, 6))
    offsets <- lot_results(result$object)$visit_centring
    expect_equal(offsets$offset, c(-1, 0, 1))
    expect_equal(offsets$shared_shift, rep(3, 3))
})

test_that("dispersion adjustment is finite and respects positive baselines", {
    result <- LongOmicsTraj:::.threshold_adjust_dispersion(
        c(NA, 0, 2, 4), c(NA, 0, 6, 10))
    expect_equal(result$tau_baseline, 3)
    expect_equal(result$q_baseline, 8)
    expect_equal(result$tau_adjusted, c(3, 3, 3, 4))
    expect_equal(result$q_adjusted, c(8, 8, 8, 10))
    zero <- LongOmicsTraj:::.threshold_adjust_dispersion(c(0, NA), c(0, NA))
    expect_equal(zero$tau_adjusted, c(0, 0))
    expect_equal(zero$q_adjusted, c(0, 0))
})

test_that("estimator selection keeps fitted profiles separate", {
    data <- data.frame(group = c("a", "a"),
        topology_label = c("up_down", "down_up"), estimator = c("m1", "m2"))
    selected <- LongOmicsTraj:::.summary_select_ots(data, "m1")
    expect_identical(selected$estimators, c("m1", "m2"))
    expect_identical(selected$ots_data$topology_label, "up_down")
    expect_error(LongOmicsTraj:::.summary_select_ots(data, "unknown"),
        "Available estimators")
    expect_error(LongOmicsTraj:::.flexmix_filter_estimator(data, NULL),
        "Multiple trajectory estimators")
    flexmix <- LongOmicsTraj:::.flexmix_filter_estimator(data, "m2")
    expect_identical(flexmix$vmm_data$topology_label, "down_up")
    expect_identical(flexmix$trajectory_estimator, "m2")
    expect_error(LongOmicsTraj:::.metrics_validate_columns(
        data.frame(parent_id = "cluster"), data), "child_id")
})

test_that("spatial windows handle boundaries and ambiguous inputs", {
    spots <- data.frame(depth = c(0, 0.5, 1), window = c("u", "u", "d"))
    result <- LongOmicsTraj:::.spatial_assign_windows(
        spots, NULL, "depth", c(0, 0.5, 1), c("u", "d"))
    expect_identical(result$window, c("u", "u", "d"))
    expect_identical(result$window_levels, c("u", "d"))
    expect_error(LongOmicsTraj:::.spatial_assign_windows(
        spots, "window", "depth", c(0, 1), "u"), "exactly one")
    expect_error(LongOmicsTraj:::.spatial_assign_windows(
        spots, NULL, "depth", c(0, 1), c("u", "d")), "label per interval")
})
