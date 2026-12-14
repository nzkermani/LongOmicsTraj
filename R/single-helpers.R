# Internal steps for this workflow.
# Normalise options
.single_normalise_options <- function(
    object, cluster_id, assay_name,
    visits_vector
) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
            call. = FALSE
        )
    }

    if (
        length(cluster_id) != 1L ||
            is.na(cluster_id)
    ) {
        stop(
            "`cluster_id` must contain one non-missing cluster identifier.",
            call. = FALSE
        )
    }

    cluster_id <- as.character(
        cluster_id
    )

    if (!nzchar(cluster_id)) {
        stop(
            "`cluster_id` must not be empty.",
            call. = FALSE
        )
    }

    if (
        length(assay_name) != 1L ||
            !is.character(assay_name) ||
            is.na(assay_name) ||
            !nzchar(assay_name)
    ) {
        stop(
            "`assay_name` must be one non-empty character string.",
            call. = FALSE
        )
    }

    if (
        !is.character(visits_vector) ||
            length(visits_vector) < 2L ||
            anyNA(visits_vector) ||
            any(!nzchar(visits_vector)) ||
            anyDuplicated(visits_vector)
    ) {
        stop(
            "`visits_vector` must contain at least two unique visit labels.",
            call. = FALSE
        )
    }

    experiments <- MultiAssayExperiment::experiments(
        lot_mae(object)
    )

    if (!assay_name %in% names(experiments)) {
        stop(
            "Assay `",
            assay_name,
            "` was not found.",
            call. = FALSE
        )
    }
    list(cluster_id = cluster_id, experiments = experiments)
}

# Relationships
.single_relationships <- function(object, cluster_id, assay_name) {
    relationship_data <- as.data.frame(
        lot_relationships(object)
    )

    required_relationship_columns <- c(
        "assay",
        "child_id",
        "parent_id"
    )

    missing_relationship_columns <- setdiff(
        required_relationship_columns,
        colnames(relationship_data)
    )

    if (length(missing_relationship_columns) > 0L) {
        stop(
            "Relationship data are missing: ",
            paste(
                missing_relationship_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    relationship_data <- relationship_data[
        as.character(relationship_data$assay) == assay_name, ,
        drop = FALSE
    ]

    if (nrow(relationship_data) == 0L) {
        stop(
            "No cluster relationships were found for assay `",
            assay_name,
            "`.",
            call. = FALSE
        )
    }

    relationship_data$child_id <- toupper(
        as.character(relationship_data$child_id)
    )

    relationship_data$parent_id <- as.character(
        relationship_data$parent_id
    )

    genes_in_cluster <- relationship_data |>
        dplyr::filter(
            .data$parent_id == .env$cluster_id
        ) |>
        dplyr::pull(
            .data$child_id
        ) |>
        unique()

    if (length(genes_in_cluster) == 0L) {
        stop(
            "No features were assigned to cluster `",
            cluster_id,
            "`.",
            call. = FALSE
        )
    }
    list(genes_in_cluster = genes_in_cluster)
}

# Expression matrix and metadata
.single_expression_matrix_and_metadata <- function(
    assay_name, visits_vector,
    experiments
) {
    se <- experiments[[assay_name]]

    raw_matrix <- SummarizedExperiment::assay(
        se
    )

    metadata <- as.data.frame(
        SummarizedExperiment::colData(se)
    )

    if (!is.numeric(raw_matrix)) {
        stop(
            "The assay matrix must be numeric.",
            call. = FALSE
        )
    }

    required_metadata_columns <- c(
        "visit",
        "group"
    )

    missing_metadata_columns <- setdiff(
        required_metadata_columns,
        colnames(metadata)
    )

    if (length(missing_metadata_columns) > 0L) {
        stop(
            "Metadata are missing: ",
            paste(
                missing_metadata_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    if (is.null(rownames(raw_matrix))) {
        stop(
            "The assay matrix must have feature row names.",
            call. = FALSE
        )
    }

    rownames(raw_matrix) <- toupper(
        rownames(raw_matrix)
    )

    if ("sample_id" %in% colnames(metadata)) {
        metadata$sample_id <- as.character(
            metadata$sample_id
        )
    } else {
        metadata$sample_id <- rownames(
            metadata
        )
    }

    metadata <- metadata[
        as.character(metadata$visit) %in% visits_vector, ,
        drop = FALSE
    ]

    if (nrow(metadata) == 0L) {
        stop(
            "No samples remained after filtering the requested visits.",
            call. = FALSE
        )
    }

    groups <- unique(
        as.character(metadata$group)
    )
    list(raw_matrix = raw_matrix, metadata = metadata, groups = groups)
}

# Build the trajectory matrix
.single_build_the_trajectory_matrix <- function(
    cluster_id, visits_vector,
    genes_in_cluster, raw_matrix, metadata, groups
) {
    traj_list <- lapply(
        groups,
        function(current_group) {
            meta_group <- metadata[
                as.character(metadata$group) == current_group, ,
                drop = FALSE
            ]

            vapply(
                visits_vector,
                function(current_visit) {
                    samples <- meta_group$sample_id[
                        as.character(meta_group$visit) ==
                            current_visit
                    ]

                    if (length(samples) == 0L) {
                        return(
                            rep(
                                NA_real_,
                                nrow(raw_matrix)
                            )
                        )
                    }

                    rowMeans(
                        raw_matrix[
                            ,
                            samples,
                            drop = FALSE
                        ],
                        na.rm = TRUE
                    )
                },
                numeric(
                    nrow(raw_matrix)
                )
            )
        }
    )

    trajectory_matrix <- do.call(
        cbind,
        traj_list
    )

    colnames(trajectory_matrix) <- as.vector(
        outer(
            groups,
            visits_vector,
            paste,
            sep = "_"
        )
    )

    trajectory_matrix <- trajectory_matrix[
        rownames(trajectory_matrix) %in% genes_in_cluster, ,
        drop = FALSE
    ]

    if (nrow(trajectory_matrix) == 0L) {
        stop(
            "No features from cluster `",
            cluster_id,
            "` were found in the assay matrix.",
            call. = FALSE
        )
    }

    trajectory_scaled <- t(
        base::scale(
            t(trajectory_matrix)
        )
    )

    complete_features <- rowSums(
        is.finite(trajectory_scaled)
    ) == ncol(trajectory_scaled)

    trajectory_scaled <- trajectory_scaled[
        complete_features, ,
        drop = FALSE
    ]

    if (nrow(trajectory_scaled) == 0L) {
        stop(
            "No complete, variable feature trajectories remained.",
            call. = FALSE
        )
    }
    list(trajectory_scaled = trajectory_scaled)
}

# Convert trajectories to long format
.single_convert_trajectories_to_long_format <- function(
    cluster_id,
    visits_vector, trajectory_scaled
) {
    gene_long <- as.data.frame(
        trajectory_scaled
    ) |>
        tibble::rownames_to_column(
            var = "gene_id"
        ) |>
        tidyr::pivot_longer(
            cols = -dplyr::all_of("gene_id"),
            names_to = "combined",
            values_to = "expression"
        ) |>
        tidyr::separate(
            col = "combined",
            into = c(
                "group",
                "visit"
            ),
            sep = "_",
            extra = "merge",
            fill = "right"
        ) |>
        dplyr::mutate(
            cluster = .env$cluster_id
        )

    gene_long$visit <- factor(
        gene_long$visit,
        levels = visits_vector,
        ordered = TRUE
    )
    list(gene_long = gene_long)
}

# Cluster-centre trajectory
.single_cluster_centre_trajectory <- function(
    object, cluster_id, assay_name,
    visits_vector
) {
    vmm_data <- as.data.frame(
        lot_vmm(object)
    )

    required_vmm_columns <- c(
        "assay",
        "object_id",
        "visit",
        "estimated_value"
    )

    missing_vmm_columns <- setdiff(
        required_vmm_columns,
        colnames(vmm_data)
    )

    if (length(missing_vmm_columns) > 0L) {
        stop(
            "VMM results are missing: ",
            paste(
                missing_vmm_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    vmm_data <- vmm_data |>
        dplyr::filter(
            .data$assay == .env$assay_name,
            as.character(.data$object_id) ==
                .env$cluster_id
        ) |>
        dplyr::transmute(
            cluster = as.character(
                .data$object_id
            ),
            visit = .data$visit,
            expression = .data$estimated_value
        )

    if (nrow(vmm_data) == 0L) {
        stop(
            "No representative trajectory was found for cluster `",
            cluster_id,
            "`.",
            call. = FALSE
        )
    }

    vmm_data$visit <- factor(
        vmm_data$visit,
        levels = visits_vector,
        ordered = TRUE
    )
    list(vmm_data = vmm_data)
}

# Build topology labels
.single_build_topology_labels <- function(gene_long) {
    topology_distribution <- gene_long |>
        dplyr::filter(
            !is.na(.data$topology_label)
        ) |>
        dplyr::count(
            .data$topology_label,
            name = "n"
        ) |>
        dplyr::mutate(
            pct = round(
                100 * .data$n /
                    sum(.data$n),
                1
            ),
            label = paste0(
                .data$topology_label,
                " (",
                .data$pct,
                "%)"
            )
        )

    gene_long <- gene_long |>
        dplyr::left_join(
            topology_distribution[
                ,
                c(
                    "topology_label",
                    "label"
                ),
                drop = FALSE
            ],
            by = "topology_label"
        )
    list(gene_long = gene_long)
}

# Cluster metrics
.single_cluster_metrics <- function(object, cluster_id) {
    if (
        is.null(lot_results(object)$ots_metrics) ||
            nrow(lot_results(object)$ots_metrics) == 0L
    ) {
        stop(
            "No OTS metrics were found in `lot_results(object)$ots_metrics`.",
            call. = FALSE
        )
    }

    metrics <- as.data.frame(
        lot_results(object)$ots_metrics
    )

    required_metric_columns <- c(
        "cluster_id",
        "purity",
        "entropy"
    )

    missing_metric_columns <- setdiff(
        required_metric_columns,
        colnames(metrics)
    )

    if (length(missing_metric_columns) > 0L) {
        stop(
            "OTS metrics are missing: ",
            paste(
                missing_metric_columns,
                collapse = ", "
            ),
            call. = FALSE
        )
    }

    cluster_metrics <- metrics |>
        dplyr::filter(
            as.character(.data$cluster_id) ==
                .env$cluster_id
        )

    purity_value <- if (nrow(cluster_metrics) > 0L) {
        round(
            cluster_metrics$purity[[1L]],
            2
        )
    } else {
        NA_real_
    }

    entropy_value <- if (nrow(cluster_metrics) > 0L) {
        round(
            cluster_metrics$entropy[[1L]],
            2
        )
    } else {
        NA_real_
    }
    list(purity_value = purity_value, entropy_value = entropy_value)
}
