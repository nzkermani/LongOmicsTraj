# Data preparation and rendering stages for trajectory plots.

# Internal topology select data stage.
.topology_select_data <- function(object, group, clusters) {
    # Check required clustering results
    .topology_plot_check_required_clustering_results(object)
    # Extract plotting tables
    stage <- .topology_plot_extract_plotting_tables(object)
    assignments <- stage$assignments
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    purity_data <- stage$purity_data
    feature_trajectories <- stage$feature_trajectories
    # Select the study group
    stage <- .topology_plot_select_the_study_group(
        group, assignments,
        cluster_trajectories, ots_distribution, purity_data
    )
    group <- stage$group
    purity_data <- stage$purity_data
    assignments <- stage$assignments
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    # Select clusters
    stage <- .topology_plot_select_clusters(clusters, purity_data)
    available_clusters <- stage$available_clusters
    # Subset cluster tables
    stage <- .topology_plot_subset_cluster_tables(
        assignments,
        cluster_trajectories, ots_distribution, purity_data, available_clusters
    )
    purity_data <- stage$purity_data
    assignments <- stage$assignments
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    list(group = group, assignments = assignments,
        cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution, purity_data = purity_data,
        feature_trajectories = feature_trajectories)
}

# Internal topology annotate data stage.
.topology_annotate_data <- function(sort_by, purity_data, assignments,
    cluster_trajectories, ots_distribution, feature_trajectories, value_type) {
    # Order clusters
    stage <- .topology_plot_order_clusters(sort_by, purity_data)
    purity_data <- stage$purity_data
    # Create cluster labels
    stage <- .topology_plot_create_cluster_labels(purity_data)
    purity_lookup <- stage$purity_lookup
    cluster_label_levels <- stage$cluster_label_levels
    # Join trajectory annotations
    stage <- .topology_plot_join_trajectory_annotations(
        assignments,
        cluster_trajectories, ots_distribution, feature_trajectories,
        purity_lookup
    )
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    feature_trajectories <- stage$feature_trajectories
    # Prepare plotting scales
    stage <- .topology_plot_prepare_plotting_scales(
        value_type,
        cluster_trajectories, ots_distribution, feature_trajectories,
        cluster_label_levels
    )
    cluster_trajectories <- stage$cluster_trajectories
    ots_distribution <- stage$ots_distribution
    feature_trajectories <- stage$feature_trajectories
    trajectory_y <- stage$trajectory_y
    feature_y <- stage$feature_y
    list(cluster_trajectories = cluster_trajectories,
        ots_distribution = ots_distribution,
        feature_trajectories = feature_trajectories,
        trajectory_y = trajectory_y, feature_y = feature_y)
}

.arms_render_plot <- function(plot_data, node_data, ncol) {
    ggplot2::ggplot() +
        ggplot2::geom_segment(
            data = plot_data, ggplot2::aes(
                x = 0.08, y = 0,
                xend = 0.78, yend = .data$end_y, colour = .data$topology_label,
                linewidth = .data$arm_width
            ),
            lineend = "round", arrow = grid::arrow(length = grid::unit(
                0.16,
                "inches"
            ), type = "closed")
        ) +
        ggplot2::geom_point(
            data = node_data, ggplot2::aes(x = .data$node_x, y = .data$node_y),
            size = 8, shape = 21, fill = "grey20", colour = "grey20"
        ) +
        ggplot2::geom_text(
            data = node_data,
            ggplot2::aes(
                x = .data$node_x, y = .data$node_y - 0.28,
                label = .data$cluster_id
            ),
            fontface = "bold", size = 3.3
        ) +
        ggplot2::geom_label(
            data = plot_data, ggplot2::aes(
                x = 0.92,
                y = .data$end_y, label = .data$arm_label,
                    fill = .data$topology_label
            ), hjust = 0,
            colour = "white", fontface = "bold", size = 3.1, linewidth = 0,
            label.padding = grid::unit(
                0.16,
                "lines"
            ), show.legend = FALSE
        ) +
        ggplot2::facet_wrap(
            facets = ggplot2::vars(.data$panel_id),
            ncol = ncol
        ) +
        ggplot2::scale_x_continuous(limits = c(-0.18, 1.65), expand = c(
            0,
            0
        )) +
        ggplot2::scale_y_continuous(limits = c(-1.3, 1.3), expand = c(0, 0)) +
        ggplot2::scale_linewidth_identity() +
        ggplot2::labs(
            title = "Trajectory arms within molecular-feature clusters",
            subtitle = paste0(
                "One cluster may contain multiple longitudinal OTS patterns; ",
                "arrow width represents the within-cluster proportion."
            ), colour = "Trajectory class"
        ) +
        ggplot2::coord_cartesian(clip = "off") +
        ggplot2::theme_void(base_size = 11) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(
                face = "bold",
                size = 13
            ), plot.subtitle = ggplot2::element_text(
                size = 10,
                margin = ggplot2::margin(b = 12)
            ),
            strip.text = ggplot2::element_text(face = "bold", size = 10),
            panel.spacing = grid::unit(
                1.3,
                "lines"
            ), legend.position = "bottom", plot.margin = ggplot2::margin(
                10, 75, 10,
                10
            )
        )
}

.trajectory_render_plot <- function(expression_long, summary_data, features,
    show_subjects, summary, facet_scales, ncol, feature_labels) {
    p <- ggplot2::ggplot()
    if (isTRUE(show_subjects)) {
        p <- p + ggplot2::geom_line(
            data = expression_long, ggplot2::aes(
                x = .data$visit,
                y = .data$value, group = interaction(.data$group,
                    .data$subject_id),
                colour = .data$group
            ),
            alpha = 0.12, linewidth = 0.3, show.legend = FALSE
        )
    }
    if (summary != "mean") {
        p <- p + ggplot2::geom_errorbar(data = summary_data, ggplot2::aes(
            x = .data$visit,
            ymin = .data$lower, ymax = .data$upper, colour = .data$group
        ), width = 0.08, linewidth = 0.45)
    }
    number_of_groups <- dplyr::n_distinct(expression_long$group)
    subtitle_text <- paste0(length(features), if (length(features) == 1L) {
        " molecular feature across "
    } else {
        " molecular features across "
    }, number_of_groups, if (number_of_groups == 1L) {
        " group"
    } else {
        " groups"
    })
    p + ggplot2::geom_line(data = summary_data, ggplot2::aes(
        x = .data$visit, y = .data$mean_value,
        group = .data$group, colour = .data$group
    ), linewidth = 1) + ggplot2::geom_point(
        data = summary_data,
        ggplot2::aes(x = .data$visit, y = .data$mean_value,
            colour = .data$group),
        size = 2
    ) +
        ggplot2::facet_wrap(
            facets = ggplot2::vars(.data$feature), scales = facet_scales,
            ncol = ncol, labeller = ggplot2::as_labeller(feature_labels)
        ) + ggplot2::labs(
            title = "Longitudinal molecular trajectories",
            subtitle = subtitle_text, x = "Visit", y = "Expression",
                colour = "Group"
        ) + ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(
            plot.title = ggplot2::element_text(face = "bold"),
            strip.text = ggplot2::element_text(face = "bold"),
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1),
            panel.grid.minor = ggplot2::element_blank(),
            legend.position = "bottom"
        )
}
