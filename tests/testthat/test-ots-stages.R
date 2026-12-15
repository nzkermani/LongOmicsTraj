test_that(
    "OTS boundaries are inclusive and missing thresholds fail explicitly",
    {
        changes <- data.table::data.table(
            delta_hat = c(-0.3, -0.2, 0, 0.2, 0.3), delta_g = 0.2
        )
        states <- LongOmicsTraj:::.ots_assign_states(changes)
        expect_identical(states$state, c("down", "flat", "flat", "flat", "up"))
        expect_error(
            LongOmicsTraj:::.ots_validate_columns(
                S4Vectors::DataFrame(), S4Vectors::DataFrame()
            ),
            "deltas.*missing required columns"
        )
        expect_error(
            LongOmicsTraj:::.ots_join_thresholds(
                data.frame(object_id = "missing", assay = "rna", delta_hat = 1),
                data.frame(object_id = "other", assay = "rna", delta_g = 0.2)
            ),
            "Missing thresholds for objects: missing"
        )
    }
)

test_that("OTS aggregation respects assay, group, estimator and chronology", {
    rows <- expand.grid(
        object_id = "gene", assay = c("rna", "protein"),
        group = c("a", "b"), estimator = c("mean", "model"),
        transition_index = 1:2, stringsAsFactors = FALSE
    )
    rows$object_type <- "gene"
    rows$delta_hat <- ifelse(rows$transition_index == 1, 1, -1)
    rows$from_visit <- paste0("v", rows$transition_index)
    rows$to_visit <- paste0("v", rows$transition_index + 1)
    rows$transition <- paste(rows$from_visit, rows$to_visit, sep = "_")
    limits <- data.frame(
        object_id = "gene", assay = c("rna", "protein"),
        delta_g = c(0.2, 2)
    )
    result <- LongOmicsTraj:::.compute_ots(rows[nrow(rows):1, ], limits)
    expect_equal(nrow(result), 8L)
    expect_true(all(result$n_transitions == 2L))
    expect_true(all(result$topology_label[result$assay == "rna"] == "up_down"))
    expect_true(all(result$topology_label[result$assay == "protein"] ==
        "flat_flat"))
})
