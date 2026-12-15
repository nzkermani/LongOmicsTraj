test_that(
    "empirical means handle missing values and unobserved cells", {
    meta <- data.frame(group = c("a", "a", "a", "b"),
        visit = c("v1", "v1", "v2", "v1"))
    mat <- rbind(g1 = c(2, 4, 8, 10), g2 = c(NA, 6, 9, 12))
    result <- LongOmicsTraj:::.empirical_visit_means("rna", c("v1", "v2"),
        "group", "visit", "empirical", mat, meta)
    expect_equal(nrow(result), 6L)
    expect_equal(result$estimated_value, c(3, 6, 8, 9, 10, 12))
    expect_false(any(result$group == "b" & result$visit == "v2"))
})
