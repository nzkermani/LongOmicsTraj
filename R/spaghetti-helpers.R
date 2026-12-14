# Internal steps for this workflow.
# Normalise options
.spaghetti_normalise_options <- function(
    object, assay_name, visits_vector,
    max_clusters = 3L
) {
    if (!methods::is(object, "LongOmicsTraj")) {
        stop(
            "`object` must be a LongOmicsTraj object.",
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

    if (
        length(max_clusters) != 1L ||
            !is.numeric(max_clusters) ||
            is.na(max_clusters) ||
            max_clusters < 1L ||
            max_clusters != as.integer(max_clusters)
    ) {
        stop(
            "`max_clusters` must be one positive integer.",
            call. = FALSE
        )
    }

    max_clusters <- as.integer(
        max_clusters
    )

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
    list(max_clusters = max_clusters, experiments = experiments)
}

# Relationships
.spaghetti_relationships <- function(object, assay_name) {
    rel_df <- as.data.frame(
        lot_relationships(object)
    )

    required_relationship_columns <- c(
        "assay",
        "child_id",
        "parent_id"
    )

    missing_relationship_columns <- setdiff(
        required_relationship_columns,
        colnames(rel_df)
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

    rel_df <- rel_df[
        as.character(rel_df$assay) == assay_name, ,
        drop = FALSE
    ]

    if (nrow(rel_df) == 0L) {
        stop(
            "No cluster relationships were found for assay `",
            assay_name,
            "`.",
            call. = FALSE
        )
    }

    rel_df$child_id <- toupper(
        as.character(rel_df$child_id)
    )

    rel_df$parent_id <- as.character(
        rel_df$parent_id
    )
    list(rel_df = rel_df)
}

# Expression matrix and metadata
.spaghetti_expression_matrix_and_metadata <- function(
    assay_name,
    visits_vector, experiments
) {
    se <- experiments[[assay_name]]

    raw_mat <- SummarizedExperiment::assay(
        se
    )

    meta_df <- as.data.frame(
        SummarizedExperiment::colData(se)
    )

    if (!is.numeric(raw_mat)) {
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
        colnames(meta_df)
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

    if (is.null(rownames(raw_mat))) {
        stop(
            "The assay matrix must have feature row names.",
            call. = FALSE
        )
    }

    rownames(raw_mat) <- toupper(
        rownames(raw_mat)
    )

    if ("sample_id" %in% colnames(meta_df)) {
        meta_df$sample_id <- as.character(
            meta_df$sample_id
        )
    } else {
        meta_df$sample_id <- rownames(
            meta_df
        )
    }

    meta_df <- meta_df[
        as.character(meta_df$visit) %in% visits_vector, ,
        drop = FALSE
    ]

    groups <- unique(
        as.character(meta_df$group)
    )

    if (length(groups) == 0L) {
        stop(
            "No groups remained after filtering the requested visits.",
            call. = FALSE
        )
    }
    list(raw_mat = raw_mat, meta_df = meta_df, groups = groups)
}

# Build feature-level trajectory matrix
.spaghetti_build_feature_level_trajectory_matrix <- function(
    visits_vector,
    rel_df, raw_mat, meta_df, groups
) {
    traj_list <- lapply(
        groups,
        function(current_group) {
            meta_group <- meta_df[
                as.character(meta_df$group) == current_group, ,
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
                                nrow(raw_mat)
                            )
                        )
                    }

                    rowMeans(
                        raw_mat[
                            ,
                            samples,
                            drop = FALSE
                        ],
                        na.rm = TRUE
                    )
                },
                numeric(
                    nrow(raw_mat)
                )
            )
        }
    )

    traj_mat <- do.call(
        cbind,
        traj_list
    )

    colnames(traj_mat) <- as.vector(
        outer(
            groups,
            visits_vector,
            paste,
            sep = "_"
        )
    )

    keep_genes <- unique(
        rel_df$child_id
    )

    traj_mat <- traj_mat[
        rownames(traj_mat) %in% keep_genes, ,
        drop = FALSE
    ]

    if (nrow(traj_mat) == 0L) {
        stop(
            "No clustered features were found in the assay matrix.",
            call. = FALSE
        )
    }

    traj_scaled <- t(
        base::scale(
            t(traj_mat)
        )
    )

    keep_variable <- rowSums(
        is.finite(traj_scaled)
    ) == ncol(traj_scaled)

    traj_scaled <- traj_scaled[
        keep_variable, ,
        drop = FALSE
    ]

    if (nrow(traj_scaled) == 0L) {
        stop(
            "No complete, variable feature trajectories remained.",
            call. = FALSE
        )
    }
    list(traj_scaled = traj_scaled)
}

# Convert trajectories to long format
.spaghetti_convert_trajectories_to_long_format <- function(
    visits_vector,
    rel_df, traj_scaled
) {
    gene_long <- as.data.frame(
        traj_scaled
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
        dplyr::left_join(
            rel_df[
                ,
                c(
                    "child_id",
                    "parent_id"
                ),
                drop = FALSE
            ],
            by = c(
                "gene_id" = "child_id"
            )
        ) |>
        dplyr::rename(
            cluster = "parent_id"
        )

    gene_long$visit <- factor(
        gene_long$visit,
        levels = visits_vector,
        ordered = TRUE
    )
    list(gene_long = gene_long)
}

# Join one state per feature and study group to plotted observations.
.join_feature_ots <- function(object, gene_long) {
    gene_ots <- lot_results(object)$gene_ots
    if (is.null(gene_ots) || !nrow(gene_ots)) {
        stop(
            "No gene-level OTS results were found in ",
            "lot_results(object)$gene_ots.",
            call. = FALSE
        )
    }
    required <- c("object_id", "topology_label")
    if (!all(required %in% names(gene_ots))) {
        stop("Gene-level OTS results are missing required columns.",
            call. = FALSE
        )
    }
    keys <- c(gene_id = "object_id")
    if ("group" %in% names(gene_ots)) keys <- c(keys, group = "group")
    selected <- as.data.frame(gene_ots[, c(unname(keys), "topology_label"),
        drop = FALSE
    ])
    selected$object_id <- toupper(as.character(selected$object_id))
    selected <- unique(selected)
    if (anyDuplicated(selected[, unname(keys), drop = FALSE])) {
        stop(
            "Multiple OTS labels match a feature and group. Select ",
            "one estimator.",
            call. = FALSE
        )
    }
    gene_long <- dplyr::left_join(gene_long, selected, by = keys)
    list(gene_long = gene_long)
}

# Cluster-centre trajectories
.spaghetti_cluster_centre_trajectories <- function(
    object, assay_name,
    visits_vector
) {
    vmm_df <- as.data.frame(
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
        colnames(vmm_df)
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

    vmm_df <- vmm_df |>
        dplyr::filter(
            .data$assay == .env$assay_name
        ) |>
        dplyr::transmute(
            cluster = as.character(
                .data$object_id
            ),
            visit = .data$visit,
            expression = .data$estimated_value
        )

    vmm_df$visit <- factor(
        vmm_df$visit,
        levels = visits_vector,
        ordered = TRUE
    )
    list(vmm_df = vmm_df)
}

# Cluster metrics
.spaghetti_cluster_metrics <- function(object) {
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
    list(metrics = metrics)
}

# Assemble aligned trajectories once before rendering individual clusters.
.spaghetti_prepare_plot_data <- function(object, assay, visits, max_clusters) {
    options <- .spaghetti_normalise_options(object, assay, visits, max_clusters)
    relationships <- .spaghetti_relationships(object, assay)$rel_df
    expression <- .spaghetti_expression_matrix_and_metadata(
        assay, visits, options$experiments
    )
    trajectories <- .spaghetti_build_feature_level_trajectory_matrix(
        visits, relationships, expression$raw_mat, expression$meta_df,
        expression$groups
    )$traj_scaled
    genes <- .spaghetti_convert_trajectories_to_long_format(
        visits, relationships, trajectories
    )$gene_long
    list(
        genes = .join_feature_ots(object, genes)$gene_long,
        centres = .spaghetti_cluster_centre_trajectories(
            object, assay, visits
        )$vmm_df,
        metrics = .spaghetti_cluster_metrics(object)$metrics,
        max_clusters = options$max_clusters
    )
}

.spaghetti_label_states <- function(genes) {
    distribution <- dplyr::count(
        dplyr::filter(genes, !is.na(.data$topology_label)),
        .data$topology_label,
        name = "n"
    )
    distribution <- dplyr::mutate(distribution,
        pct = round(100 * .data$n / sum(.data$n), 1),
        label = paste0(.data$topology_label, " (", .data$pct, "%)")
    )
    dplyr::left_join(genes, distribution[, c("topology_label", "label"),
        drop = FALSE
    ], by = "topology_label")
}

.spaghetti_plot_cluster <- function(id, genes, centres, metrics) {
    genes <- .spaghetti_label_states(
        dplyr::filter(genes, .data$cluster == .env$id)
    )
    centres <- dplyr::filter(centres, .data$cluster == .env$id)
    metrics <- dplyr::filter(
        metrics,
        as.character(.data$cluster_id) == .env$id
    )
    purity <- if (nrow(metrics)) round(metrics$purity[[1L]], 2) else NA_real_
    entropy <- if (nrow(metrics)) round(metrics$entropy[[1L]], 2) else NA_real_
    subtitle <- paste0(
        "n = ", dplyr::n_distinct(genes$gene_id),
        " | Purity = ", purity, " | Entropy = ", entropy
    )
    .spaghetti_render_plot(id, genes, centres, subtitle)
}

.spaghetti_render_plot <- function(id, genes, centres, subtitle) {
    ggplot2::ggplot() +
        ggplot2::geom_line(
            data = genes, mapping = ggplot2::aes(
                x = .data$visit, y = .data$expression,
                group = .data$gene_id, colour = .data$label
            ),
            alpha = 0.4, linewidth = 0.5
        ) +
        ggplot2::geom_line(
            data = centres, mapping = ggplot2::aes(
                x = .data$visit, y = .data$expression, group = .data$cluster
            ),
            colour = "black", linewidth = 1.5
        ) +
        ggplot2::geom_point(data = centres, mapping = ggplot2::aes(
            x = .data$visit, y = .data$expression
        ), colour = "black", size = 3) +
        ggplot2::scale_colour_brewer(palette = "Set2", na.value = "grey70") +
        ggplot2::labs(
            title = paste("Cluster:", id), subtitle = subtitle,
            x = "Visit", y = "Scaled expression", colour = "Topology (%)"
        ) +
        ggplot2::theme_minimal(base_size = 13) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            axis.title = ggplot2::element_text(face = "bold"),
            legend.position = "right"
        )
}
