#' The pixels of an image
#'
#' Internal reader used by [register_images()]. Returns the pixels of an image as
#' a (height x width) matrix or a (height x width x channels) array, indexed
#' `[row, column, channel]`.
#'
#' @param x An image: a matrix (taken to be height x width already), an EBImage
#'   `Image` (stored as width x height, so it is transposed), the path to a tif
#'   or png file, or an `ImageArray` (a pyramidal image from the 'ImageArray'
#'   package).
#' @param ... Passed to methods (e.g. `channel` or `level`).
#'   `channel` (default 1) picks the plane to use from an image with several
#'   gray channels or frames.
#'   `level` (default 1, the full resolution) picks the level of an image
#'   pyramid if an `ImageArray` object is input.
#' @keywords internal

setGeneric(".as_image_data", function(x, ...) standardGeneric(".as_image_data"))
