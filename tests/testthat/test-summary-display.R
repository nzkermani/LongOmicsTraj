test_that("summary formatting is silent and print delegates to show", {
    summary <- lot_summary(make_trajectory_test_ots())
    text <- NULL
    expect_output(text <- LongOmicsTraj:::.format_lot_summary(summary), NA)
    expect_type(text, "character")
    printed <- capture.output(returned <- print(summary))
    shown <- capture.output(methods::show(summary))
    expect_identical(printed, shown)
    expect_identical(returned, summary)
    expect_match(paste(printed, collapse = "\n"), "Ordinal Trajectory States")
})

test_that("summary formatting handles empty analysis components", {
    summary <- lot_summary(LongOmicsTraj())
    text <- paste(LongOmicsTraj:::.format_lot_summary(summary), collapse = "")
    expect_match(text, "No OTS results available")
    expect_match(text, "None available")
    expect_match(text, "Visits      : not available", fixed = TRUE)
})
