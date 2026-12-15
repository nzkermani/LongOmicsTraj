# Adapted from the maintainer's supplied script.R (11 December 2026).
# Reconstruct the processed CSV inputs from GEO GSE36221.
# The supplied script uses GEO's processed expression values, removes probes
# without Gene symbol annotations, and averages probes sharing the same symbol.
# The package's distributed gene IDs define the fixed demonstration subset.
# No Marchi signature inference is made from the placeholder list in script.R.
# Assisted-by: OpenAI Codex

prepare_glucold_inputs <- function(
    output_dir = tempdir(),
    cache_dir = tempdir()
) {
    stopifnot(
        requireNamespace("GEOquery", quietly = TRUE),
        requireNamespace("Biobase", quietly = TRUE)
    )
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    series <- GEOquery::getGEO("GSE36221",
        GSEMatrix = TRUE,
        AnnotGPL = TRUE, destdir = cache_dir
    )
    eset <- series[[1L]]
    annotation <- Biobase::fData(eset)
    keep <- !is.na(annotation[["Gene symbol"]]) & nzchar(
        annotation[["Gene symbol"]]
    )
    eset <- eset[keep, ]
    expression <- aggregate(Biobase::exprs(eset),
        by = list(Gene = Biobase::fData(eset)[["Gene symbol"]]), FUN = mean
    )
    rownames(expression) <- expression$Gene
    expression$Gene <- NULL
    expression <- as.matrix(expression)
    metadata <- Biobase::pData(eset)
    time_col <- paste0(
        "time-point (0=baseline, 6 = after 6 months of treatment, ",
        "30 = after 30 months of treatment):ch1"
    )
    treatment_col <- paste0(
        "treatment (0=placebo 30 months, 1=fluticasone 30 months, ",
        "2=fluticasone/salmeterol 30 months, ",
        "3 = fluticasone 6 months and then ",
        "placebo for the remaining 24 months of the study:ch1"
    )
    patient_col <- "patient glucold study id:ch1"
    stopifnot(all(c(time_col, treatment_col, patient_col) %in% names(metadata)))
    example_genes <- readLines("data-raw/glucold-example-features.txt")
    reference_expression <- utils::read.csv(
        "inst/extdata/lot_glucold_expression.csv",
        row.names = 1L, check.names = FALSE
    )
    reference_clinical <- utils::read.csv(
        "inst/extdata/lot_glucold_clinical.csv",
        colClasses = "character"
    )
    stopifnot(
        all(example_genes %in% rownames(expression)),
        all(reference_clinical$sample_id %in% colnames(expression))
    )
    expression <- expression[example_genes, reference_clinical$sample_id,
        drop = FALSE
    ]
    metadata <- metadata[match(
        reference_clinical$sample_id,
        rownames(metadata)
    ), , drop = FALSE]
    clinical <- data.frame(
        sample_id = rownames(metadata),
        subject_id = as.character(metadata[[patient_col]]),
        visit = unname(c(
            "0" = "Baseline", "6" = "6 Months",
            "30" = "30 Months"
        )[
            as.character(metadata[[time_col]])
        ]),
        group = unname(c(
            "0" = "Placebo", "1" = "ICS 30 months",
            "2" = "ICS/LABA 30 months", "3" = "ICS 6 months then withdrawal"
        )[
            as.character(metadata[[treatment_col]])
        ]),
        stringsAsFactors = FALSE
    )
    stopifnot(!anyNA(clinical))
    # Check values against the distributed inputs before writing any
    # replacement.
    stopifnot(
        isTRUE(all.equal(unname(expression),
            unname(as.matrix(reference_expression)),
            tolerance = 1e-7
        )),
        identical(
            unname(as.matrix(clinical)),
            unname(as.matrix(reference_clinical))
        )
    )
    utils::write.csv(
        data.frame(
            gene_id = rownames(expression), expression,
            check.names = FALSE
        ),
        file.path(output_dir, "lot_glucold_expression.csv"),
        row.names = FALSE
    )
    utils::write.csv(clinical, file.path(
        output_dir,
        "lot_glucold_clinical.csv"
    ), row.names = FALSE)
    invisible(list(expression = expression, clinical = clinical))
}
