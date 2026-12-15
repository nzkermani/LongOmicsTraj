# Audit literal source spans, including anonymous and S4 method functions.
rows <- list()
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) {
    parsed <- utils::getParseData(parse(file, keep.source = TRUE))
    functions <- parsed[parsed$token == "FUNCTION", ]
    for (i in seq_len(nrow(functions))) {
        expression <- parsed[parsed$id == functions$parent[i], ]
        rows[[length(rows) + 1L]] <- data.frame(
            file = file, line = expression$line1,
            lines = expression$line2 - expression$line1 + 1L
        )
    }
}
spans <- do.call(rbind, rows)
spans <- spans[order(-spans$lines, spans$file, spans$line), ]
print(utils::head(spans, 12L), row.names = FALSE)
cat("Functions:", nrow(spans), "\n")
cat("Maximum source span:", max(spans$lines), "lines\n")
cat("Functions over 50 lines:", sum(spans$lines > 50L), "\n")
if (any(spans$lines >= 100L)) {
    stop("A package function still spans at least 100 literal lines.")
}
