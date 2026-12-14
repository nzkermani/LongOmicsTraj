test_that("estimator comparison and consensus retain known states", {
    object <- make_trajectory_test_ots()
    compared <- lot_compare_estimators(object, object, .names = c("a", "b"))
    expect_s4_class(compared, "DataFrame")
    expect_setequal(unique(compared$estimator), c("a", "b"))
    consensus <- lot_consensus(compared, min_agreement = 2L)
    expect_true(all(consensus$agreement_count == consensus$n_available))
    expect_true(all(consensus$consensus_topology %in%
        c("up_up_up", "down_down_down", "up_flat_down")))
    expect_error(lot_compare_estimators(LongOmicsTraj(), object), "OTS")
    expect_error(lot_consensus(compared, min_agreement = 0), "positive integer")
})

test_that("Boolean queries select specified groups and temporal states", {
    object <- make_trajectory_test_ots()
    queried <- lot_query(object, conditions = list(
        control = "up_up_up",
        treated = "up_up_up"
    ))
    expect_setequal(unique(queried$object_id), c("g1", "g4", "g7", "g10"))
    excluded <- lot_query(object, conditions = list(control = NOT("up_up_up")))
    expect_false(any(excluded$object_id %in% queried$object_id))
    included <- lot_query(object, conditions = list(control = list(
        include = c("up_up_up", "down_down_down"), exclude = "down_down_down"
    )))
    expect_setequal(unique(included$object_id), unique(queried$object_id))
    expect_error(lot_query(object, conditions = list("up_up_up")), "named list")
    expect_error(lot_query(LongOmicsTraj()), "No OTS")
    expect_equal(nrow(lot_query(object, group = "unknown")), 0L)
})

test_that(
    "polynomial, mixed effects and GAM estimators produce visit estimates",
    {
        object <- make_trajectory_test_object(4L)
        visits <- paste0("v", 1:4)
        polynomial <- lot_from_masigpro(object, "transcriptomics",
            visits = visits,
            degree = 2L, verbose = FALSE
        )
        expect_equal(nrow(lot_vmm(polynomial)), 4L * 2L * 4L)
        expect_true(all(is.finite(lot_vmm(polynomial)$estimated_value)))
        expect_error(
            lot_from_masigpro(polynomial, "transcriptomics", visits = visits),
            "VMM exists"
        )
        mixed <- lot_from_lmm(object, "transcriptomics",
            formula_fixed = y ~ group * visit + (1 | subject_id),
                visits = visits,
            BPPARAM = BiocParallel::SerialParam(), verbose = FALSE
        )
        expect_equal(nrow(lot_vmm(mixed)), 4L * 2L * 4L)
        expect_true(all(is.finite(lot_vmm(mixed)$estimated_value)))
        gam <- lot_from_gam(object, "transcriptomics",
            formula_fixed = y ~ group * time,
            visits = visits, verbose = FALSE
        )
        expect_equal(nrow(lot_vmm(gam)), 4L * 2L * 4L)
        expect_true(all(is.finite(lot_vmm(gam)$estimated_value)))
    }
)

test_that("FlexMix uses prepared feature trajectories and records selection", {
    object <- make_trajectory_test_ots()
    visits <- paste0("v", 1:4)
    result <- lot_from_flexmix_clusters(object, "transcriptomics", "treated",
        visits,
        trajectory_estimator = "empirical", k = 2:3, min_cluster_size = 1L,
        nrep = 1L, verbose = FALSE, store_fits = TRUE
    )
    results <- lot_results(result)
    expect_setequal(results$flexmix_model_comparison$k, 2:3)
    expect_true(results$flexmix_selected_k %in% 2:3)
    expect_equal(length(unique(results$flexmix_gene_assignments$gene_id)), 12L)
    expect_true(all(results$flexmix_cluster_purity$purity >= 0 &
        results$flexmix_cluster_purity$purity <= 1))
    expect_error(
        lot_from_flexmix_clusters(result, "transcriptomics", "treated", visits,
            k = 2L, nrep = 1L, verbose = FALSE
        ),
        "already"
    )
})

test_that("trajectory filtering and scaling have explicit known results", {
    matrix <- rbind(
        increasing = c(0, 1, 2), decreasing = c(2, 1, 0),
        flat = c(1, 1, 1), missing = c(0, NA, 2)
    )
    retained <-
        LongOmicsTraj:::.clusters_remove_incomplete_or_invariant_features(
            k = 2L, verbose = FALSE, traj_mat = matrix
        )
    expect_setequal(rownames(retained$traj_mat), c("increasing", "decreasing"))
    scaled <- LongOmicsTraj:::.clusters_scale_feature_trajectories(
        scale_features = TRUE, traj_mat = retained$traj_mat
    )
    expect_equal(unname(scaled$traj_for_clustering[1, ]), c(-1, 0, 1))
    expect_equal(unname(scaled$traj_for_clustering[2, ]), c(1, 0, -1))
    expect_error(
        LongOmicsTraj:::.clusters_remove_incomplete_or_invariant_features(
            k = 3L, verbose = FALSE, traj_mat = matrix
        ), "features|clusters"
    )
})

test_that(
    "cluster diagnostics and spaghetti plots work from the public workflow",
    {
        object <- make_trajectory_test_ots()
        visits <- paste0("v", 1:4)
        clustered <- lot_from_clusters(object, "transcriptomics",
            visits = visits,
            k = 3L, overwrite = TRUE, verbose = FALSE
        )
        metrics <- lot_results(clustered)$ots_metrics
        expect_equal(nrow(metrics), 3L)
        expect_true(all(metrics$purity > 0 & metrics$purity <= 1))
        expect_true(all(metrics$entropy >= 0))
        single <- plot_cluster_spaghetti_single(
            clustered, "cluster_1",
            "transcriptomics", visits
        )
        expect_s3_class(single, "ggplot")
        plots <- plot_cluster_spaghetti(clustered, "transcriptomics", visits,
            max_clusters = 2L
        )
        expect_length(plots, 2L)
        expect_true(all(vapply(plots, inherits, logical(1), "ggplot")))
        expect_error(
            plot_cluster_spaghetti_single(
                clustered, "missing",
                "transcriptomics", visits
            ),
            "No|not|found"
        )
    }
)

test_that("standalone VMM deltas retain expected signed changes", {
    vmm <- data.frame(
        object_id = rep(c("a", "b"), each = 3),
        object_type = "gene", group = "treated", estimator = "empirical",
        visit = rep(c("v1", "v2", "v3"), 2), estimated_value = c(
            0, 1, 3, 3, 1,
            0
        )
    )
    result <- compute_vmm_deltas(vmm, c("v1", "v2", "v3"))
    expect_equal(result$delta_hat, c(1, 2, -2, -1))
    expect_equal(result$transition_index, rep(1:2, 2))
    expect_error(compute_vmm_deltas(vmm[, -1], c("v1", "v2")), "missing")
    expect_error(compute_vmm_deltas(vmm, "v1"), "At least two")
})

test_that("consensus helper handles discordance and missing assignments", {
    unanimous <- LongOmicsTraj:::.consensus_feature(
        c("up_down", "up_down"),
        2L, "strict"
    )
    expect_identical(unanimous$consensus_topology, "up_down")
    discordant <- LongOmicsTraj:::.consensus_feature(
        c("up_down", "down_up"),
        2L, "strict"
    )
    expect_true(is.na(discordant$consensus_topology))
    missing <- LongOmicsTraj:::.consensus_feature(
        c(NA_character_, ""), 2L,
        "majority"
    )
    expect_identical(missing$n_available, 0L)
    expect_identical(missing$agreement_count, 0L)
})
