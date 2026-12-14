#' The LongOmicsTraj Class
#'
#' S4 container for supervised and unsupervised longitudinal omics topology
#' analysis.
#'
#' @slot mae MultiAssayExperiment object storing raw/normalised multi-omics
#'   data.
#' @slot vmm Visit Mean Matrix as S4Vectors::DataFrame.
#' @slot deltas Adjacent visit-to-visit changes.
#' @slot thresholds Feature/object-specific topology thresholds.
#' @slot ots Ordinal Trajectory State labels.
#' @slot relationships Child-parent relationships, e.g. gene-to-cluster.
#' @slot results List of query, enrichment, diagnostic, or model outputs.
#' @slot cache List for reusable intermediate objects.
#' @slot settings List of analysis settings.
#' @slot history List recording processing steps.
#'
#' @importFrom methods setClass setGeneric setMethod setReplaceMethod
#'   validObject setValidity show signature
#' @importFrom MultiAssayExperiment MultiAssayExperiment
#' @importFrom S4Vectors DataFrame
#' @export
setClass(
    "LongOmicsTraj",
    slots = list(
        mae           = "MultiAssayExperiment",
        vmm           = "DataFrame",
        deltas        = "DataFrame",
        thresholds    = "DataFrame",
        ots           = "DataFrame",
        relationships = "DataFrame",
        results       = "list",
        cache         = "list",
        settings      = "list",
        history       = "list"
    ),
    prototype = list(
        mae           = MultiAssayExperiment::MultiAssayExperiment(),
        vmm           = S4Vectors::DataFrame(),
        deltas        = S4Vectors::DataFrame(),
        thresholds    = S4Vectors::DataFrame(),
        ots           = S4Vectors::DataFrame(),
        relationships = S4Vectors::DataFrame(),
        results       = list(),
        cache         = list(),
        settings      = list(),
        history       = list()
    )
)

# Validate contained Bioconductor objects as well as the outer slot classes.
setValidity("LongOmicsTraj", function(object) {
    components <- list(
        mae = object@mae, vmm = object@vmm, deltas = object@deltas,
        thresholds = object@thresholds, ots = object@ots,
        relationships = object@relationships
    )
    problems <- unlist(lapply(names(components), function(name) {
        validity <- methods::validObject(components[[name]],
            test = TRUE,
            complete = TRUE
        )
        if (isTRUE(validity)) {
            return(character())
        }
        paste0(name, ": ", validity)
    }), use.names = FALSE)
    if (length(problems)) problems else TRUE
})

#' Construct a LongOmicsTraj container
#'
#' @param mae A valid MultiAssayExperiment.
#' @param vmm,deltas,thresholds,ots,relationships S4Vectors DataFrame
#'   components.
#' @param results,cache,settings,history Lists containing analysis outputs,
#'   intermediate objects, settings and processing history.
#' @return A validated LongOmicsTraj object. For matrix and sample metadata
#'   input, use [lot_create()].
#' @examples
#' object <- LongOmicsTraj()
#' methods::validObject(object)
#' lot_vmm(object)
#' @export
LongOmicsTraj <- function(
    mae = MultiAssayExperiment::MultiAssayExperiment(),
    vmm = S4Vectors::DataFrame(), deltas = S4Vectors::DataFrame(),
    thresholds = S4Vectors::DataFrame(), ots = S4Vectors::DataFrame(),
    relationships = S4Vectors::DataFrame(), results = list(),
    cache = list(), settings = list(), history = list()
) {
    object <- methods::new("LongOmicsTraj",
        mae = mae, vmm = vmm,
        deltas = deltas, thresholds = thresholds, ots = ots,
        relationships = relationships, results = results, cache = cache,
        settings = settings, history = history
    )
    methods::validObject(object)
    object
}
