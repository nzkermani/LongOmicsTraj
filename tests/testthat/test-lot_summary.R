test_that("lot_summary returns a structured summary object", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  s <- lot_summary(
    lot_glucold_ots
  )

  expect_s3_class(
    s,
    "lot_summary"
  )

  expect_equal(
    s$n_features,
    71
  )

  expect_equal(
    s$n_samples,
    221
  )

  expect_true(
    nrow(s$ots_distribution) > 0L
  )
})


test_that("lot_summary reports estimators and OTS classes", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  s <- lot_summary(
    lot_glucold_ots
  )

  expect_true(
    "masigpro" %in% s$estimators
  )

  expect_gt(
    s$n_ots_classes,
    0L
  )
})


test_that("lot_summary filters by estimator", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  s <- lot_summary(
    lot_glucold_ots,
    estimator = "masigpro"
  )

  expect_equal(
    s$selected_estimator,
    "masigpro"
  )

  expect_true(
    nrow(s$ots_distribution) > 0L
  )
})


test_that("lot_summary rejects an unknown estimator", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  expect_error(
    lot_summary(
      lot_glucold_ots,
      estimator = "unknown_estimator"
    ),
    "Available estimators"
  )
})


test_that("lot_summary respects top_n", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  s <- lot_summary(
    lot_glucold_ots,
    top_n = 2
  )

  counts_per_group <- table(
    s$top_ots$group
  )

  expect_true(
    all(counts_per_group <= 2L)
  )
})


test_that("printed lot_summary contains key sections", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  s <- lot_summary(
    lot_glucold_ots
  )

  output <- capture.output(
    print(s)
  )

  output_text <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output_text,
    "LongOmicsTraj summary"
  )

  expect_match(
    output_text,
    "Ordinal Trajectory States"
  )

  expect_match(
    output_text,
    "masigpro"
  )

  expect_match(
    output_text,
    "Dataset"
  )

  expect_match(
    output_text,
    "Analysis status"
  )
})

test_that("print helpers return the text of each section", {
  x <- list(
    n_assays = 1L, n_features = 2L, n_samples = 3L, n_subjects = 1L,
    assay_summary = data.frame(assay = character(0), features = integer(0),
                               samples = integer(0)),
    visits = c("v1", "v2"), groups = character(0),
    result_status = list(vmm = TRUE, ots = FALSE), estimators = character(0)
  )
  expect_identical(LongOmicsTraj:::.ps_assays(x), c("\nAssays\n", "  None\n"))
  expect_identical(
    LongOmicsTraj:::.ps_dataset_overview(x)[2], "  Assays      : 1\n"
  )
  expect_identical(
    LongOmicsTraj:::.ps_study_design(x),
    c("\nStudy design\n", "  Visits      : v1 \u2192 v2\n",
      "  Groups      : not available\n")
  )
  expect_identical(
    LongOmicsTraj:::.ps_analysis_status(x),
    c("\nAnalysis status\n", "  vmm          : \u2713\n",
      "  ots          : \u2013\n")
  )
  expect_identical(
    LongOmicsTraj:::.ps_estimators(x), c("\nEstimators\n", "  None available\n")
  )
})
