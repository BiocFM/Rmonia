#' Convert an image to a gray matrix
#'
#' Internal converter used by [register_images()]. Returns a grayscale
#' (height x width) matrix, indexed `[row, column]`. Colour images (RGB or RGBA,
#' alpha ignored) are converted to luminance, `0.299 R + 0.587 G + 0.114 B`,
#' whatever type of object they come in. Images from other packages (e.g. 'magick')
#' are not supported directly; convert them to an EBImage `Image` first.
#'
#' @param x An image: a matrix (taken to be height x width already), an EBImage
#'   `Image` (stored as width x height, so it is transposed), the path to a tif
#'   or png file, or an `ImageArray` (a pyramidal image from the 'ImageArray'
#'   package).
#' @param ... Passed to methods (e.g. `channel` or `level`).
#'   `channel` (default 1) picks the plane to use from an image with several
#'   gray channels or frames: an EBImage `Image` in `Grayscale` mode with a third
#'   dimension, or a multi-channel or multi-page tif. It is not used for colour
#'   images, which are converted to gray, nor for png files. Values are not
#'   rescaled, so a 16 bit tif keeps its 0-65535 range.
#'   `level` (default 1, the full resolution) picks the level of an `ImageArray`;
#'   only that level is loaded into memory. Its channels (a `c` axis) are
#'   treated as an array's: 1 or 2 (gray, gray + alpha) give the first, 3 or 4
#'   (RGB, RGBA) are converted to gray. Any `z` or `t` axis must have a single
#'   plane.
#' @keywords internal

setGeneric("as_gray", function(x, ...) standardGeneric("as_gray"))
