#' Cluster molecular features by longitudinal trajectory
#'
#' Clusters molecular features using their combined group-by-visit
#' longitudinal profiles. Cluster centres are stored as visit-level
#' molecular models, while feature-to-cluster memberships and clustering
#' diagnostics are stored in the results and relationships slots.
#'
#' When feature-level OTS results already exist, they are preserved and
#' summarised within each trajectory cluster.
#'
#' @param object A `LongOmicsTraj` object.
#' @param assay Name of the assay to analyse.
#' @param group_col Metadata column defining clinical or treatment groups.
#' @param visit_col Metadata column defining visits.
#' @param visits Character vector giving the chronological visit order.
#' @param k Number of clusters.
#' @param estimator Clustering method: `"kmeans"` or `"pam"`.
#' @param assay_data Optional assay-matrix name. The first available matrix
#'   is used by default.
#' @param scale_features Logical; standardise each feature trajectory before
#'   clustering. The default is `TRUE`.
#' @param standardise_ids Logical; convert feature identifiers to uppercase
#'   before clustering and matching OTS results. The default is `FALSE`.
#' @param seed Random seed used by k-means.
#' @param require_gene_ots Logical; require existing feature-level OTS results.
#' @param overwrite Logical; overwrite an existing visit-level model.
#' @param verbose Logical; print progress messages.
#'
#' @return A `LongOmicsTraj` object containing cluster-centre trajectories,
#'   feature-to-cluster relationships, raw and scaled cluster profiles,
#'   clustering diagnostics and, when available, feature-level OTS
#'   distributions within clusters.
#'
#' @details
#' Each molecular feature is represented by a vector containing its mean
#' value for every observed group-by-visit combination. Clustering is
#' therefore based on the feature's combined longitudinal behaviour across
#' all included groups.
#'
#' When `scale_features = TRUE`, clustering and cluster-level OTS mapping
#' use standardised feature profiles. Both raw and scaled cluster centres
#' are retained in `lot_results(object)$cluster_profiles`.
#' @examples
#' data(lot_glucold_ots)
#' visits <- c("Baseline", "6 Months", "30 Months")
#' clustered <- lot_from_clusters(lot_glucold_ots, "transcriptomics",
#'   visits = visits, k = 3L, overwrite = TRUE, verbose = FALSE
#' )
#' head(lot_relationships(clustered))
#' lot_results(clustered)$cluster_sizes
#' @rdname lot_from_clusters
#' @export
methods::setMethod(
    "lot_from_clusters",
    signature = "LongOmicsTraj",
    function(
        object,
        assay,
        group_col = "group",
        visit_col = "visit",
        visits,
        k = 4L,
        estimator = c("kmeans", "pam"),
        assay_data = NULL,
        scale_features = TRUE,
        standardise_ids = FALSE,
        seed = 1L,
        require_gene_ots = FALSE,
        overwrite = FALSE,
        verbose = TRUE
    ) {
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
        # Cluster molecular features
        stage <- .clusters_cluster_molecular_features(
            k, estimator, seed,
            traj_for_clustering
        )
        fit <- stage$fit
        cluster_assignments <- stage$cluster_assignments
        cluster_levels <- stage$cluster_levels
        cluster_ids <- stage$cluster_ids
        # Calculate scaled and raw cluster centres
        stage <- .clusters_calculate_scaled_and_raw_cluster_centres(
            traj_mat,
            traj_for_clustering, cluster_assignments, cluster_levels,
                cluster_ids
        )
        scaled_centers <- stage$scaled_centers
        raw_centers <- stage$raw_centers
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
        lot_history(object) <- c(lot_history(object), list(list(
            step = "lot_from_clusters", assay = assay,
            assay_data = assay_data, estimator = estimator, n_clusters = k,
            n_features = nrow(traj_mat),
            n_profiles = ncol(traj_mat), scale_features = scale_features,
            standardise_ids = standardise_ids,
            seed = seed, visits = visits, groups = groups,
            omitted_group_visit_profiles = nrow(missing_profiles),
            time = Sys.time()
        )))
        if (isTRUE(verbose)) {
            message(
                "Created ", k, " trajectory clusters using `", estimator,
                    "` from ",
                nrow(traj_mat),
                " features and ", ncol(traj_mat), " group-by-visit profiles."
            )
        }
        if (!is.null(lot_results(object)$gene_ots) &&
            nrow(lot_results(object)$gene_ots) > 0L) {
            object <- .compute_ots_metrics(object)
        }
        methods::validObject(object)
        object
    }
)
