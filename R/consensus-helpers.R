# Internal steps for this workflow.
# Normalise options
.consensus_normalise_options <- function(min_agreement = 2L, mode = c(
                                                "strict",
                                                "majority"
                                            )) {
    mode <- match.arg(
        mode
    )

    if (
        length(min_agreement) != 1L ||
            !is.numeric(min_agreement) ||
            is.na(min_agreement) ||
            !is.finite(min_agreement) ||
            min_agreement < 1L ||
            min_agreement != as.integer(min_agreement)
    ) {
        stop(
            "`min_agreement` must be one positive integer.",
            call. = FALSE
        )
    }

    min_agreement <- as.integer(
        min_agreement
    )
    list(mode = mode, min_agreement = min_agreement)
}

# Validate assignment schema
.consensus_validate_assignment_schema <- function(x) {
    df <- as.data.frame(
        x
    )

    required_columns <- c(
        "object_id",
        "estimator",
        "group",
        "topology_label"
    )

    missing_columns <- setdiff(
        required_columns,
        colnames(df)
    )

    if (length(missing_columns) > 0L) {
        stop(
            "Input is missing required columns: ",
            paste(
                missing_columns,
                collapse = ", "
            ),
            ". The input should come from `lot_compare_estimators()`.",
            call. = FALSE
        )
    }
    list(df = df)
}

# Select complete assignments
.consensus_select_complete_assignments <- function(df) {
    df <- df[
        !is.na(df$object_id) &
            !is.na(df$estimator) &
            !is.na(df$group) &
            !is.na(df$topology_label), ,
        drop = FALSE
    ]

    if (nrow(df) == 0L) {
        stop(
            "No complete OTS assignments were available.",
            call. = FALSE
        )
    }
    list(df = df)
}

# Construct consensus matrix
.consensus_construct_consensus_matrix <- function(df) {
    df_collapsed <- df |>
        dplyr::group_by(
            .data$object_id,
            .data$estimator,
            .data$group
        ) |>
        dplyr::summarise(
            topology_label = dplyr::first(
                .data$topology_label
            ),
            .groups = "drop"
        )

    wide <- df_collapsed |>
        tidyr::pivot_wider(
            names_from = c("estimator", "group"),
            values_from = "topology_label",
            names_sep = "__"
        )

    topology_matrix <- wide[
        ,
        setdiff(
            colnames(wide),
            "object_id"
        ),
        drop = FALSE
    ]
    list(wide = wide, topology_matrix = topology_matrix)
}

# Evaluate each feature with an independently testable consensus rule.
.consensus_evaluate_feature_agreement <- function(
    min_agreement, mode,
    topology_matrix
) {
    consensus_result <- lapply(
        seq_len(nrow(topology_matrix)),
        function(row_index) {
            .consensus_feature(unlist(topology_matrix[row_index, ,
                drop = FALSE],
                use.names = FALSE
            ), min_agreement, mode)
        }
    )
    list(consensus_result = consensus_result)
}

.consensus_feature <- function(values, min_agreement, mode) {
    values <- as.character(values)
    values <- values[!is.na(values) & nzchar(values)]
    n_available <- length(values)
    if (!n_available) {
        return(list(
            consensus_topology = NA_character_,
            agreement_count = 0L, n_available = 0L
        ))
    }
    frequency <- table(values)
    dominant <- names(frequency)[which.max(frequency)]
    agreement_count <- as.integer(max(frequency))
    accepted <- if (mode == "strict") {
        length(frequency) == 1L && n_available >= min_agreement
    } else {
        agreement_count >= min_agreement
    }
    list(
        consensus_topology = if (accepted) dominant else NA_character_,
        agreement_count = agreement_count, n_available = n_available
    )
}
