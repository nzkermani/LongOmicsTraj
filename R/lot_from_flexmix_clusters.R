#' Cluster molecular features using FlexMix trajectory models
#'
#' Fits finite mixtures of longitudinal regression trajectories to molecular
#' features within one clinical or treatment group. Candidate cluster
#' resolutions are evaluated using likelihood-based model statistics and
#' LongOmicsTraj topology purity.
#'
#' Trajectories can be obtained from model-estimated values already stored in
#' `lot_vmm(object)`, or calculated as mean molecular values at each visit from the
#' original assay matrix.
#'
#' @param object A `LongOmicsTraj` object containing molecular data and
#'   feature-level OTS results.
#' @param assay Name of the experiment in the `MultiAssayExperiment`.
#' @param group Clinical or treatment group to analyse.
#' @param visits Character vector giving the chronological visit order.
#' @param k Integer vector containing candidate numbers of clusters.
#' @param assay_data Optional assay-matrix name. The first available matrix is
#'   used by default.
#' @param group_col Metadata column containing clinical groups.
#' @param visit_col Metadata column containing visits.
#' @param sample_col Metadata column containing sample identifiers.
#' @param trajectory_source Source of the gene trajectories: `"estimated"`
#'   uses `lot_vmm(object)`, while `"mean"` calculates visit-level assay means.
#' @param trajectory_estimator Optional estimator used to select trajectories
#'   from `lot_vmm(object)`, such as `"masigpro"`, `"gam"`, `"lmm"` or
#'   `"empirical"`.
#' @param model Trajectory regression model: `"quadratic"` or `"linear"`.
#' @param scale_features Logical; standardise each molecular-feature trajectory
#'   before clustering.
#' @param purity_threshold Minimum dominant-OTS proportion required for a
#'   cluster to pass the topology-purity criterion.
#' @param required_passing_fraction Minimum fraction of clusters required to
#'   pass the topology-purity criterion.
#' @param min_cluster_size Minimum allowed number of molecular features in a
#'   cluster.
#' @param nrep Number of repeated FlexMix initialisations for each candidate
#'   value of `k`.
#' @param seed Random seed.
#' @param store_fits Logical; store the fitted FlexMix models in
#'   `lot_results(object)`.
#' @param overwrite Logical; overwrite existing FlexMix clustering results.
#' @param verbose Logical; print progress messages.
#'
#' @return A `LongOmicsTraj` object containing model-comparison statistics,
#'   the selected cluster resolution, feature assignments, cluster
#'   trajectories, OTS distributions and topology-purity summaries.
#'
#' @details
#' The selected solution is the smallest candidate `k` for which:
#'
#' \itemize{
#'   \item the required fraction of clusters reaches `purity_threshold`; and
#'   \item all clusters contain at least `min_cluster_size` features.
#' }
#'
#' If no candidate satisfies both criteria, the solution with the lowest BIC
#' is selected.
#'
#' When `trajectory_source = "estimated"`, LongOmicsTraj trajectories stored
#' in `lot_vmm(object)` are used. This is generally preferred because trajectories
#' may already account for repeated measurements, smoothing or other model
#' assumptions.
#'
#' @export
#'
#' @examples
#' data(lot_glucold_ots)
#' fitted <- lot_from_flexmix_clusters(lot_glucold_ots,
#'   assay = "transcriptomics", group = "ICS 30 months",
#'   visits = c("Baseline", "6 Months", "30 Months"),
#'   trajectory_estimator = "masigpro", k = 2L, nrep = 1L,
#'   min_cluster_size = 1L, verbose = FALSE
#' )
#' lot_results(fitted)$flexmix_selected_k
#'
#' # These multi-feature model examples are excluded from routine checks
#' # because fitting all GLUCOLD features can be slow on build machines.
#' # Run them explicitly with example(..., run.donttest = TRUE).
#' \donttest{
#' data("lot_glucold_ots")
#'
#' lot_flexmix <- lot_from_flexmix_clusters(
#'   object = lot_glucold_ots,
#'   assay = "transcriptomics",
#'   group = "ICS 6 months then withdrawal",
#'   visits = c(
#'     "Baseline",
#'     "6 Months",
#'     "30 Months"
#'   ),
#'   trajectory_source = "estimated",
#'   trajectory_estimator = "masigpro",
#'   k = 2:5,
#'   purity_threshold = 0.90,
#'   required_passing_fraction = 0.80,
#'   min_cluster_size = 5
#' )
#' }
lot_from_flexmix_clusters <- function(
  object,
  assay,
  group,
  visits,
  k = 2:5,
  assay_data = NULL,
  group_col = "group",
  visit_col = "visit",
  sample_col = "sample_id",
  trajectory_source = c("estimated", "mean"),
  trajectory_estimator = NULL,
  model = c("quadratic", "linear"),
  scale_features = TRUE,
  purity_threshold = 0.90,
  required_passing_fraction = 0.80,
  min_cluster_size = 5L,
  nrep = 10L,
  seed = 42L,
  store_fits = FALSE,
  overwrite = FALSE,
  verbose = TRUE
) {
  # Normalise options
  stage <- .flexmix_normalise_options(trajectory_source, model)
  trajectory_source <- stage$trajectory_source
  model <- stage$model
  # Validate dependencies and object
  stage <- .flexmix_validate_dependencies_and_object(object, assay, group, visits, k, scale_features, purity_threshold, required_passing_fraction, min_cluster_size, nrep, seed, store_fits, overwrite, verbose)
  k <- stage$k
  min_cluster_size <- stage$min_cluster_size
  nrep <- stage$nrep
  seed <- stage$seed
  # Protect existing FlexMix results
  stage <- .flexmix_protect_existing_flexmix_results(object, overwrite)
  object <- stage$object
  # Extract experiment, assay matrix and metadata
  stage <- .flexmix_extract_experiment_assay_matrix_and_metadata(object, assay, assay_data, group_col, visit_col, sample_col)
  assay_data <- stage$assay_data
  expression_matrix <- stage$expression_matrix
  metadata <- stage$metadata
  # Select the requested clinical group and visits
  stage <- .flexmix_select_the_requested_clinical_group_and_visits(group, visits, group_col, visit_col, metadata)
  metadata_group <- stage$metadata_group
  visit_time <- stage$visit_time
  # Construct one longitudinal trajectory per feature
  stage <- .flexmix_construct_one_longitudinal_trajectory_per_feature(object, assay, group, visits, visit_col, sample_col, trajectory_source, trajectory_estimator, expression_matrix, metadata_group, visit_time)
  trajectory_estimator <- stage$trajectory_estimator
  trajectory_data <- stage$trajectory_data
  # Remove incomplete and invariant feature trajectories
  stage <- .flexmix_remove_incomplete_and_invariant_feature_trajectories(visits, k, min_cluster_size, trajectory_data)
  trajectory_data <- stage$trajectory_data
  n_features <- stage$n_features
  # Standardise feature trajectories
  stage <- .flexmix_standardise_feature_trajectories(scale_features, trajectory_data)
  trajectory_data <- stage$trajectory_data
  # Join existing feature-level OTS labels
  stage <- .flexmix_join_existing_feature_level_ots_labels(object, group, trajectory_estimator, verbose, trajectory_data)
  trajectory_data <- stage$trajectory_data
  # Fit each candidate using the same prepared trajectories.
  fitted_results <- lapply(k, .flexmix_fit_candidate,
    trajectory_data = trajectory_data, group = group, visits = visits,
    model = model, purity_threshold = purity_threshold,
    nrep = nrep, seed = seed, verbose = verbose
  )
  names(fitted_results) <- as.character(k)
  # Build model-comparison table
  stage <- .flexmix_build_model_comparison_table(k, trajectory_source, trajectory_estimator, required_passing_fraction, min_cluster_size, fitted_results)
  model_comparison <- stage$model_comparison
  # Select the cluster resolution
  stage <- .flexmix_select_the_cluster_resolution(k, fitted_results, model_comparison)
  selected_k <- stage$selected_k
  selection_reason <- stage$selection_reason
  selected_result <- stage$selected_result
  # Store selected and comparison results
  stage <- .flexmix_store_selected_and_comparison_results(object, store_fits, trajectory_data, fitted_results, model_comparison, selected_k, selection_reason, selected_result)
  object <- stage$object
  lot_history(object) <- c(lot_history(object), list(list(
    step = "lot_from_flexmix_clusters",
    assay = assay, assay_data = assay_data, group = group, visits = visits, candidate_k = k,
    selected_k = selected_k, trajectory_source = trajectory_source, trajectory_estimator = trajectory_estimator,
    model = model, scale_features = scale_features, purity_threshold = purity_threshold,
    required_passing_fraction = required_passing_fraction, min_cluster_size = min_cluster_size,
    nrep = nrep, seed = seed, n_features = n_features, selection_reason = selection_reason,
    time = Sys.time()
  )))
  if (isTRUE(verbose)) {
    message("Selected k = ", selected_k, ". ", selection_reason)
  }
  methods::validObject(object)
  object
}
