#' Print a LongOmicsTraj summary
#'
#' @param x A `lot_summary` object.
#' @param ... Additional arguments, currently ignored.
#'
#' @return `print()` returns the summary invisibly; `show()` returns
#'   `NULL` invisibly.
#'
#' @export
print.lot_summary <- function(x, ...) {
    methods::show(x)
    invisible(x)
}

# Register the existing S3 summary class for S4 display dispatch.
methods::setOldClass("lot_summary")
#' @rdname print.lot_summary
#' @param object A `lot_summary` object.
#' @export
methods::setMethod("show", "lot_summary", function(object) {
    cat(.format_lot_summary(object), sep = "")
    invisible(NULL)
})
