test_that("GAM fallback predictions retain a finite feature mean", {
    expect_equal(LongOmicsTraj:::.gam_constant_prediction(c(2, 4, NA)), 3)
    expect_equal(LongOmicsTraj:::.gam_constant_prediction(c(NA_real_, NA)), 0)
    grid <- data.frame(group = c("a", "b"), visit = c("v1", "v2"))
    spec <- list(
        assay = "rna", group = "group", visit = "visit",
        estimator = "gam", subject = "subject", formula = y ~ time,
        random_smooth = "s(subject)"
    )
    meta <- data.frame(group = c("a", "b"), subject = c("s1", "s2"))
    result <- LongOmicsTraj:::.gam_fit_feature(
        c(3, 3), "gene", meta, grid,
        spec
    )
    expect_equal(result$estimated_value, c(3, 3))
    expect_identical(result$group, grid$group)
    expect_identical(result$object_id, c("gene", "gene"))
    missing <- LongOmicsTraj:::.gam_fit_feature(
        c(NA_real_, NA),
        "gene", meta, grid, spec
    )
    expect_equal(missing$estimated_value, c(0, 0))
    expect_null(LongOmicsTraj:::.gam_predict_model(
        list(fit = NULL), grid, "s(subject)"
    ))
})
