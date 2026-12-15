test_that("constructor validates nested Bioconductor objects", {
    object <- LongOmicsTraj()
    expect_true(methods::validObject(object))
    expect_s4_class(lot_mae(object), "MultiAssayExperiment")
    expect_s4_class(lot_vmm(object), "DataFrame")
    expect_error(LongOmicsTraj(vmm = data.frame(x = 1)), "invalid|assignment")
})

test_that("replacement accessors retain native components", {
    object <- LongOmicsTraj()
    values <- S4Vectors::DataFrame(
        object_id = c("g1", "g2"),
        estimated_value = c(1, 3)
    )
    lot_vmm(object) <- values
    expect_identical(lot_vmm(object), values)
    lot_results(object)$diagnostic <- c(1, 2)
    expect_identical(lot_results(object)$diagnostic, c(1, 2))
    lot_settings(object)$visits <- c("v1", "v2")
    expect_identical(lot_settings(object)$visits, c("v1", "v2"))
    expect_error(lot_vmm(object) <- data.frame(x = 1), "invalid|assignment")
    expect_identical(lot_vmm(object), values)
})

test_that("all component getters and setters preserve component types", {
    object <- LongOmicsTraj()
    for (name in c(
        "mae", "vmm", "deltas", "thresholds", "ots",
        "relationships", "results", "cache", "settings", "history"
    )) {
        getter <- getExportedValue("LongOmicsTraj", paste0("lot_", name))
        setter <- getExportedValue("LongOmicsTraj", paste0("lot_", name, "<-"))
        value <- getter(object)
        updated <- setter(object, value)
        expect_identical(getter(updated), value)
        expect_true(methods::validObject(updated))
    }
})
