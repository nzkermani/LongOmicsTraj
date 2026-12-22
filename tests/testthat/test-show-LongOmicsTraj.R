test_that("show displays a useful object summary", {

  data(
    "lot_glucold_ots",
    package = "LongOmicsTraj"
  )

  output <- capture.output(
    show(
      lot_glucold_ots
    )
  )

  output_text <- paste(
    output,
    collapse = "\n"
  )

  expect_match(
    output_text,
    "LongOmicsTraj object"
  )

  expect_match(
    output_text,
    "transcriptomics"
  )

  expect_match(
    output_text,
    "71 features"
  )

  expect_match(
    output_text,
    "221 samples"
  )

  expect_match(
    output_text,
    "Baseline"
  )

  expect_match(
    output_text,
    "masigpro"
  )
})

test_that("show lists the estimator before OTS labels exist", {
  data("lot_glucold", package = "LongOmicsTraj")

  fitted <- suppressMessages(lot_from_empirical(
    object = lot_glucold,
    assay = "transcriptomics",
    visits = c("Baseline", "6 Months", "30 Months"),
    overwrite = TRUE
  ))

  output_text <- paste(capture.output(show(fitted)), collapse = "\n")

  expect_match(output_text, "Estimators\n  empirical")
})
