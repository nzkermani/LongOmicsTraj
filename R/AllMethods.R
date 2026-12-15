# Component access is confined to these validated methods.

#' @rdname lot_accessors
#' @export
setMethod("lot_mae", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@mae
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_mae", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@mae <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_vmm", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@vmm
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_vmm", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@vmm <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_deltas", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@deltas
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_deltas", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@deltas <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_thresholds", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@thresholds
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_thresholds", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@thresholds <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_ots", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@ots
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_ots", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@ots <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_relationships", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@relationships
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_relationships", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@relationships <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_results", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@results
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_results", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@results <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_cache", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@cache
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_cache", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@cache <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_settings", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@settings
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_settings", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@settings <- value
    methods::validObject(object)
    object
})

#' @rdname lot_accessors
#' @export
setMethod("lot_history", "LongOmicsTraj", function(object) {
    methods::validObject(object)
    object@history
})

#' @rdname lot_accessors
#' @export
setReplaceMethod("lot_history", "LongOmicsTraj", function(object, value) {
    methods::validObject(object)
    object@history <- value
    methods::validObject(object)
    object
})
