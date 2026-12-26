make_prob_lot <- function(seed = 1, center = "none") {
    set.seed(seed)
    visits <- c("v1", "v2", "v3")
    meta <- expand.grid(subject = 1:4, visit = visits, group = c("A", "B", "C"),
                        stringsAsFactors = FALSE)
    meta$subject_id <- paste(meta$group, meta$subject, sep = "_")
    meta$sample_id <- paste(meta$subject_id, meta$visit, sep = "_")
    expr <- matrix(rnorm(30 * nrow(meta), sd = 0.2), 30,
                   dimnames = list(paste0("g", 1:30), meta$sample_id))
    expr[1:10, meta$visit != "v1"] <- expr[1:10, meta$visit != "v1"] + 3
    expr[11:20, meta$visit == "v3"] <- expr[11:20, meta$visit == "v3"] - 3
    lot <- lot_create(expression = expr, metadata = meta, assay = "x",
                      visit_levels = visits)
    lot <- lot_from_empirical(lot, assay = "x", visits = visits,
                              group_col = "group", verbose = FALSE)
    lot <- suppressWarnings(lot_compute_deltas(lot, assay = "x",
                                               visits = visits, center = center))
    lot <- lot_compute_thresholds(lot, assay = "x", visits = visits,
                                  verbose = FALSE)
    lot_map_to_ots(lot, assay = "x", visits = visits, verbose = FALSE)
}

test_that("OTS probabilities sum to one for each feature and group", {
    lot <- make_prob_lot()
    for (m in c("model", "bootstrap")) {
        res <- lot_ots_probabilities(lot, assay = "x", visits = c("v1", "v2", "v3"),
                                     method = m, n_draws = 300)
        p <- as.data.frame(res@results$ots_probabilities)
        s <- tapply(p$probability, paste(p$object_id, p$group), sum)
        expect_equal(as.numeric(s), rep(1, length(s)), tolerance = 1e-12)
        expect_equal(length(s), 30 * 3)
        expect_identical(res@results$ots_probability_settings$method, m)
    }
})

test_that("clear changes give the hard label with high probability", {
    lot <- make_prob_lot()
    res <- lot_ots_probabilities(lot, assay = "x", visits = c("v1", "v2", "v3"),
                                 n_draws = 500)
    p <- as.data.frame(res@results$ots_probabilities)
    top <- p[p$object_id == "g1" & p$group == "A", ]
    expect_identical(top$topology_label[which.max(top$probability)], "up_flat")
    expect_gt(sum(top$probability[startsWith(top$topology_label, "up_")]), 0.95)
    ots <- as.data.frame(res@ots)
    hard <- ots$topology_label[ots$object_id == "g15" & ots$group == "B"]
    pb <- p[p$object_id == "g15" & p$group == "B", ]
    expect_identical(pb$topology_label[which.max(pb$probability)], hard)
})

test_that("agreement probabilities are bounded and high for shared patterns", {
    lot <- lot_ots_probabilities(make_prob_lot(), assay = "x",
                                 visits = c("v1", "v2", "v3"), n_draws = 400)
    a <- as.data.frame(lot_probabilistic_agreement(lot))
    expect_equal(nrow(a), 30)
    expect_true(all(a$p_shared >= 0 & a$p_shared <= 1 + 1e-12))
    up_first <- as.data.frame(lot@results$ots_probabilities)
    up_first <- up_first[up_first$object_id %in% paste0("g", 1:10), ]
    pu <- tapply(up_first$probability * startsWith(up_first$topology_label, "up_"),
                 paste(up_first$object_id, up_first$group), sum)
    expect_true(all(pu > 0.95))
    expect_true(all(c("top_A", "p_top_A", "shared_label") %in% colnames(a)))
    two <- as.data.frame(lot_probabilistic_agreement(lot, groups = c("A", "B")))
    expect_true(all(two$p_shared >= a$p_shared - 1e-12))
})

test_that("probabilities respect relative centring and reproducible seeds", {
    lot <- make_prob_lot(center = "relative")
    r1 <- lot_ots_probabilities(lot, assay = "x", visits = c("v1", "v2", "v3"),
                                method = "bootstrap", n_draws = 200, seed = 7)
    r2 <- lot_ots_probabilities(lot, assay = "x", visits = c("v1", "v2", "v3"),
                                method = "bootstrap", n_draws = 200, seed = 7)
    expect_identical(r1@results$ots_probabilities, r2@results$ots_probabilities)
    p <- as.data.frame(r1@results$ots_probabilities)
    top <- p[p$object_id == "g12" & p$group == "C", ]
    expect_identical(top$topology_label[which.max(top$probability)], "flat_down")
})

test_that("informative errors", {
    visits <- c("v1", "v2", "v3")
    lot <- make_prob_lot()
    expect_error(lot_ots_probabilities(list(), "x", visits), "LongOmicsTraj")
    expect_error(lot_ots_probabilities(lot, "nope", visits), "Assay not found")
    expect_error(lot_ots_probabilities(lot, "x", visits, group_col = "zzz"),
                 "Column not found")
    lot@deltas <- S4Vectors::DataFrame()
    expect_error(lot_ots_probabilities(lot, "x", visits), "lot_compute_deltas")
    expect_error(lot_probabilistic_agreement(make_prob_lot()),
                 "lot_ots_probabilities")
})

test_that("model draws are independent across features", {
    lot <- make_prob_lot()
    inp <- LongOmicsTraj:::.lot_prob_inputs(lot, "x", c("v1", "v2", "v3"), "group")
    set.seed(3)
    d <- LongOmicsTraj:::.lot_model_draws(inp$subj$A, inp$est$A, 400, 4)
    z <- sweep(d[, 1, ], 1, inp$est$A[, 1])
    r <- cor(z[1, ], z[2, ])
    expect_lt(abs(r), 0.2)
})

test_that("joint agreement matches the product formula without centring", {
    lot <- make_prob_lot()
    v <- c("v1", "v2", "v3")
    j <- as.data.frame(lot_joint_agreement(lot, assay = "x", visits = v,
                                           n_draws = 1500)@results$joint_agreement)
    b <- lot_ots_probabilities(lot, assay = "x", visits = v, method = "bootstrap",
                               n_draws = 1500, seed = 2)
    a <- as.data.frame(lot_probabilistic_agreement(b))
    m <- merge(j, a, by = "object_id")
    expect_equal(nrow(j), 30)
    expect_true(all(j$p_shared >= 0 & j$p_shared <= 1))
    expect_lt(max(abs(m$p_shared.x - m$p_shared.y)), 0.1)
    expect_identical(j$shared_label[j$object_id == "g1"], "up_flat")
})

test_that("joint agreement re-estimates relative centring", {
    lot <- make_prob_lot(center = "relative")
    j <- lot_joint_agreement(lot, assay = "x", visits = c("v1", "v2", "v3"),
                             n_draws = 300)
    expect_identical(j@results$joint_agreement_settings$center, "relative")
    expect_identical(LongOmicsTraj:::.lot_code_labels(c(0L, 1L, 5L, 8L), 2L),
                     c("up_up", "flat_up", "down_flat", "down_down"))
})
