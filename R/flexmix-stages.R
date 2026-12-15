# Preparation and model-selection stages for FlexMix.

# Internal flexmix prepare input stage.
.flexmix_prepare_input <- function(object, assay, group, visits, assay_data,
    group_col, visit_col, sample_col, trajectory_source,
    trajectory_estimator, k, min_cluster_size, scale_features, verbose) {
    # Extract experiment, assay matrix and metadata
    stage <- .flexmix_extract_experiment_assay_matrix_and_metadata(
        object, assay,
        assay_data, group_col, visit_col, sample_col
    )
    assay_data <- stage$assay_data
    expression_matrix <- stage$expression_matrix
    metadata <- stage$metadata
    # Select the requested clinical group and visits
    stage <- .flexmix_select_the_requested_clinical_group_and_visits(
        group,
        visits, group_col, visit_col, metadata
    )
    metadata_group <- stage$metadata_group
    visit_time <- stage$visit_time
    # Construct one longitudinal trajectory per feature
    stage <- .flexmix_construct_one_longitudinal_trajectory_per_feature(
        object,
        assay, group, visits, visit_col, sample_col, trajectory_source,
        trajectory_estimator, expression_matrix, metadata_group, visit_time
    )
    trajectory_estimator <- stage$trajectory_estimator
    trajectory_data <- stage$trajectory_data
    # Remove incomplete and invariant feature trajectories
    stage <- .flexmix_remove_incomplete_and_invariant_feature_trajectories(
        visits, k, min_cluster_size, trajectory_data)
    trajectory_data <- stage$trajectory_data
    n_features <- stage$n_features
    # Standardise feature trajectories
    stage <- .flexmix_standardise_feature_trajectories(
        scale_features,
        trajectory_data
    )
    trajectory_data <- stage$trajectory_data
    # Join existing feature-level OTS labels
    stage <- .flexmix_join_existing_feature_level_ots_labels(
        object, group,
        trajectory_estimator, verbose, trajectory_data
    )
    trajectory_data <- stage$trajectory_data
    list(assay_data = assay_data,
        trajectory_estimator = trajectory_estimator,
        trajectory_data = trajectory_data, n_features = n_features)
}

# Internal flexmix select and store stage.
.flexmix_select_and_store <- function(object, k, trajectory_source,
    trajectory_estimator, required_passing_fraction, min_cluster_size,
    fitted_results, store_fits, trajectory_data) {
    # Build model-comparison table
    stage <- .flexmix_build_model_comparison_table(
        k, trajectory_source,
        trajectory_estimator, required_passing_fraction, min_cluster_size,
        fitted_results
    )
    model_comparison <- stage$model_comparison
    # Select the cluster resolution
    stage <- .flexmix_select_the_cluster_resolution(
        k, fitted_results,
        model_comparison
    )
    selected_k <- stage$selected_k
    selection_reason <- stage$selection_reason
    selected_result <- stage$selected_result
    # Store selected and comparison results
    stage <- .flexmix_store_selected_and_comparison_results(
        object, store_fits,
        trajectory_data, fitted_results, model_comparison, selected_k,
        selection_reason, selected_result
    )
    object <- stage$object
    list(object = object, selected_k = selected_k,
        selection_reason = selection_reason)
}

# Internal flexmix estimated input stage.
.flexmix_estimated_input <- function(object, assay, group, visits) {
    vmm_data <- as.data.frame(lot_vmm(object))
    if (nrow(vmm_data) == 0L) {
        stop("No estimated trajectories were found in `lot_vmm(object)`. ",
            "Run a trajectory estimator first or use ",
            "`trajectory_source = \"mean\"`.",
            call. = FALSE
        )
    }
    required_vmm_columns <- c(
        "object_id", "assay", "group", "visit",
        "estimated_value"
    )
    missing_vmm_columns <- setdiff(required_vmm_columns, colnames(vmm_data))
    if (length(missing_vmm_columns) > 0L) {
        stop("The estimated trajectories are missing: ",
            paste(missing_vmm_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }
    keep_vmm <- as.character(vmm_data$assay) == assay & as.character(
        vmm_data$group) ==
        group & as.character(vmm_data$visit) %in% visits
    vmm_data <- vmm_data[keep_vmm, , drop = FALSE]
    if (nrow(vmm_data) == 0L) {
        stop("No estimated trajectories were found for assay `", assay,
            "`, group `",
            group, "` and the requested visits.",
            call. = FALSE
        )
    }
    list(vmm_data = vmm_data)
}

# Internal flexmix filter estimator stage.
.flexmix_filter_estimator <- function(vmm_data, trajectory_estimator) {
    if ("estimator" %in% colnames(vmm_data)) {
        available_estimators <- sort(unique(as.character(
            vmm_data$estimator[!is.na(vmm_data$estimator)])))
        available_estimators <- available_estimators[nzchar(
            available_estimators)]
        if (!is.null(trajectory_estimator)) {
            if (!is.character(trajectory_estimator) || length(
                trajectory_estimator) !=
                1L || is.na(trajectory_estimator) || !nzchar(
                    trajectory_estimator)) {
                stop(
                    "`trajectory_estimator` must be one non-empty ",
                    "character ",
                    "string.",
                    call. = FALSE
                )
            }
            if (!trajectory_estimator %in% available_estimators) {
                stop("Trajectory estimator `", trajectory_estimator,
                    "` was not found. Available estimators: ",
                    paste(available_estimators, collapse = ", "),
                    call. = FALSE
                )
            }
            vmm_data <- vmm_data[as.character(
                vmm_data$estimator) == trajectory_estimator, ,
                drop = FALSE
            ]
        } else if (length(available_estimators) > 1L) {
            stop("Multiple trajectory estimators are available: ",
                paste(available_estimators,
                    collapse = ", "
                ), ". Select one using `trajectory_estimator`.",
                call. = FALSE
            )
        } else if (length(available_estimators) == 1L) {
            trajectory_estimator <- available_estimators[[1L]]
        }
    } else if (!is.null(trajectory_estimator)) {
        stop("`lot_vmm(object)` does not contain an `estimator` column.",
            call. = FALSE
        )
    }
    list(vmm_data = vmm_data, trajectory_estimator = trajectory_estimator)
}
