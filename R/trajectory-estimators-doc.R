#' Estimate longitudinal molecular trajectories
#'
#' Estimate feature-level longitudinal molecular trajectories from repeated
#' measurements stored in a `LongOmicsTraj` object.
#'
#' The available methods include empirical visit-level summaries, linear
#' mixed-effects models, generalised additive models and maSigPro-style
#' polynomial regression.
#'
#' @param object A `LongOmicsTraj` object.
#' @param ... Additional method-specific arguments passed to the selected
#'   trajectory-estimation method.
#' @param assay Name of the assay or experiment to analyse.
#' @param visits Character vector giving the chronological visit order.
#' @param group_col Metadata column containing clinical or treatment groups.
#' @param visit_col Metadata column containing visit labels.
#' @param estimator Character label recorded for the fitted estimator.
#' @param overwrite Logical; overwrite existing visit-level trajectory
#'   results.
#' @param verbose Logical; print progress messages.
#' @param formula_fixed Fixed-effects model formula used by the linear
#'   mixed-effects estimator.
#' @param subject_col Metadata column containing subject identifiers.
#' @param BPPARAM A `BiocParallelParam` object controlling parallel execution.
#' @param time_col Metadata column containing numeric time values.
#' @param degree Polynomial degree used by the regression-based trajectory
#'   estimator.
#'
#' @return A `LongOmicsTraj` object with updated visit-level molecular model
#' results stored in the `vmm` component.
#'
#' @name lot_trajectory_estimators
#'
#' @aliases lot_from_empirical
#' @aliases lot_from_lmm
#' @aliases lot_from_gam
#' @aliases lot_from_masigpro
#' @aliases lot_from_empirical,LongOmicsTraj-method
#' @aliases lot_from_lmm,LongOmicsTraj-method
#' @aliases lot_from_gam,LongOmicsTraj-method
#' @aliases lot_from_masigpro,LongOmicsTraj-method
#'
#' @examples
#' # Fit two features while retaining all subjects and repeated visits.
#' data("lot_glucold")
#' visits <- c("Baseline", "6 Months", "30 Months")
#' experiments <- MultiAssayExperiment::experiments(lot_mae(lot_glucold))
#' se <- experiments[["transcriptomics"]][1:2, ]
#' SummarizedExperiment::colData(se)$time <- c(
#'     "Baseline" = 0, "6 Months" = 6, "30 Months" = 30
#' )[as.character(SummarizedExperiment::colData(se)$visit)]
#' example_object <- LongOmicsTraj(
#'     mae = MultiAssayExperiment::MultiAssayExperiment(
#'         experiments = list(transcriptomics = se)))
#' empirical <- lot_from_empirical(example_object, "transcriptomics",
#'     visits = visits, verbose = FALSE)
#' mixed <- lot_from_lmm(example_object, "transcriptomics",
#'     formula_fixed = y ~ group * visit + (1 | subject_id),
#'     visits = visits, BPPARAM = BiocParallel::SerialParam(), verbose = FALSE)
#' additive <- lot_from_gam(example_object, "transcriptomics",
#'     formula_fixed = y ~ group * time, visits = visits, verbose = FALSE)
#' polynomial <- lot_from_masigpro(example_object, "transcriptomics",
#'     visits = visits, degree = 2L, verbose = FALSE)
#' head(lot_vmm(empirical))
NULL
