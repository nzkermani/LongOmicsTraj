# Input preparation and result storage for trajectory clustering.

# Internal clusters prepare input stage.
.clusters_prepare_input <- function(object, assay, group_col, visit_col,
    visits, k, estimator, assay_data, scale_features, standardise_ids, seed,
    require_gene_ots, overwrite, verbose) {
    # Normalise options
    stage <- .clusters_normalise_options(estimator)
    estimator <- stage$estimator
    # Validate arguments
    stage <- .clusters_validate_arguments(
        object, assay, visits, k,
        scale_features, standardise_ids, seed, require_gene_ots, overwrite
    )
    k <- stage$k
    seed <- stage$seed
    experiments <- stage$experiments
    # Extract molecular data and metadata
    stage <- .clusters_extract_molecular_data_and_metadata(
        assay, group_col,
        visit_col, visits, assay_data, experiments
    )
    assay_data <- stage$assay_data
    mat <- stage$mat
    metadata <- stage$metadata
    groups <- stage$groups
    # Prepare feature identifiers
    stage <- .clusters_prepare_feature_identifiers(standardise_ids, mat)
    feature_ids <- stage$feature_ids
    mat <- stage$mat
    # Construct the complete group-by-visit design
    stage <- .clusters_construct_the_complete_group_by_visit_design(
        group_col,
        visit_col, visits, verbose, metadata, groups
    )
    design_grid <- stage$design_grid
    missing_profiles <- stage$missing_profiles
    # Build the feature trajectory matrix
    stage <- .clusters_build_the_feature_trajectory_matrix(
        group_col,
        visit_col, mat, metadata, feature_ids, design_grid
    )
    traj_mat <- stage$traj_mat
    # Remove incomplete or invariant features
    stage <- .clusters_remove_incomplete_or_invariant_features(
        k, verbose,
        traj_mat
    )
    traj_mat <- stage$traj_mat
    # Scale feature trajectories
    stage <- .clusters_scale_feature_trajectories(scale_features, traj_mat)
    traj_for_clustering <- stage$traj_for_clustering
    list(k = k, seed = seed, estimator = estimator, assay_data = assay_data,
        groups = groups, missing_profiles = missing_profiles,
        design_grid = design_grid, traj_mat = traj_mat,
        traj_for_clustering = traj_for_clustering)
}

# Internal clusters store fit stage.
.clusters_store_fit <- function(object, assay, visits, estimator,
    scale_features, standardise_ids, require_gene_ots, verbose, design_grid,
    scaled_centers, raw_centers, cluster_assignments, k, seed,
    traj_for_clustering, fit, traj_mat) {
    # Store cluster-centre trajectories as VMM
    stage <- .clusters_store_cluster_centre_trajectories_as_vmm(
        object, assay,
        visits, estimator, scale_features, design_grid, scaled_centers,
        raw_centers
    )
    object <- stage$object
    # Store feature-to-cluster relationships
    stage <- .clusters_store_feature_to_cluster_relationships(
        object, assay,
        estimator, cluster_assignments
    )
    cluster_map <- stage$cluster_map
    object <- stage$object
    # Preserve and summarise existing feature-level OTS
    stage <-
        .clusters_preserve_and_summarise_existing_feature_level_ots(
        object, standardise_ids, require_gene_ots, verbose, cluster_map)
    object <- stage$object
    # Store cluster memberships and sizes
    object <- .clusters_store_cluster_memberships_and_sizes(
        object,
        cluster_assignments, cluster_map
    )$object
    # Store raw and scaled cluster profiles
    object <- .clusters_store_raw_and_scaled_cluster_profiles(
        object, visits,
        estimator, design_grid, scaled_centers, raw_centers
    )$object
    # Store clustering diagnostics
    object <- .clusters_store_clustering_diagnostics(
        object, k, estimator,
        scale_features, seed, traj_for_clustering, fit, cluster_assignments
    )$object
    # Store the retained trajectory matrix
    object <- .clusters_store_the_retained_trajectory_matrix(
        object, visits,
        design_grid, traj_mat, traj_for_clustering, cluster_assignments
    )$object
    list(object = object)
}
