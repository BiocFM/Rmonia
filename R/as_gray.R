#' @include AllGenerics.R
NULL

# Weights of OpenCV's COLOR_RGB2GRAY, which pipeline.cpp applies to any colour
# array it is handed directly.
.gray_weights <- c(0.299, 0.587, 0.114)

#' @noRd
.channels_to_gray <- function(arr) {
  k <- dim(arr)[3]
  if (k < 1L || k > 4L) {
    stop("Expected an image with 1 to 4 channels (gray, gray + alpha, RGB or RGBA), ",
         "found ", k, ".", call. = FALSE)
  }
  if (k <= 2L) return(arr[, , 1])
  .gray_weights[1] * arr[, , 1] + .gray_weights[2] * arr[, , 2] +
    .gray_weights[3] * arr[, , 3]
}

#' @noRd
.check_channel <- function(channel) {
  if (!is.numeric(channel) || length(channel) != 1L || is.na(channel) ||
      channel < 1 || channel != round(channel)) {
    stop("'channel' must be a single positive whole number.", call. = FALSE)
  }
  invisible(channel)
}

# A matrix is taken to be (height x width) already.
setMethod("as_gray", "matrix", function(x, ...) x)

#' @importFrom EBImage imageData colorMode
setMethod("as_gray", "Image", function(x, channel = 1, ...) {
  .check_channel(channel)
  d <- EBImage::imageData(x)
  nd <- length(dim(d))
  if (nd == 2L) return(t(d))
  if (nd != 3L) {
    stop("An EBImage 'Image' must be 2-d or 3-d (width x height x channels), not ",
         nd, "-d.", call. = FALSE)
  }
  if (EBImage::colorMode(x) == EBImage::Color) {
    .channels_to_gray(aperm(d, c(2, 1, 3)))
  } else {
    if (channel > dim(d)[3]) {
      stop("'channel' is ", channel, " but the image has only ", dim(d)[3],
           " channels.", call. = FALSE)
    }
    t(d[, , channel])
  }
})

setMethod("as_gray", "character", function(x, channel = 1, ...) {
  .check_channel(channel)
  if (!file.exists(x)) stop("File not found: ", x, call. = FALSE)
  ext <- tolower(x)
  if (grepl("\\.tiff?$", ext)) {
    .read_tif_gray(x, channel)
  } else if (grepl("\\.png$", ext)) {
    if (!requireNamespace("png", quietly = TRUE))
      stop("Please install the png package to read png images!", call. = FALSE)
    arr <- png::readPNG(x)
    if (length(dim(arr)) == 3L) .channels_to_gray(arr) else arr
  } else {
    stop("Unsupported file type: ", basename(x), call. = FALSE)
  }
})

# 'ImageArray' is only suggested: naming the class with its package defines the
# method without the class being available (no "no definition for class" note).
# Only the given level is loaded into memory. Channels (a 'c' axis) are converted
# to gray as for other images; any z or t axis must have a single plane.
setMethod("as_gray", methods::className("ImageArray", "ImageArray"),
          function(x, level = 1, ...) {
  .check_imagearray()
  if (!is.numeric(level) || length(level) != 1L || is.na(level) || level < 1 ||
      level != round(level) || level > length(x)) {
    stop("'level' must be a whole number from 1 to ", length(x),
         ", the number of levels of the ImageArray.", call. = FALSE)
  }
  ax <- ImageArray::axes(x)
  arr <- ImageArray::realize(x, level = level)
  d <- stats::setNames(dim(arr), ax)
  other <- setdiff(ax, c("y", "x", "c"))
  several <- other[d[other] > 1L]
  if (length(several) > 0L) {
    stop("ImageArray inputs must have a single plane along the ",
         paste(several, collapse = " and "), if (length(several) > 1L) " axes" else " axis",
         "; select one with ImageArray::crop() first.", call. = FALSE)
  }
  if ("c" %in% ax && d[["c"]] > 4L) {
    stop("The ImageArray has ", d[["c"]], " channels; select the one to register ",
         "with ImageArray::crop(), e.g. crop(x, index = list(c = 1)).", call. = FALSE)
  }
  keep <- intersect(c("y", "x", "c"), ax)
  arr <- aperm(arr, c(match(keep, ax), match(other, ax)))
  dim(arr) <- unname(d[keep])
  storage.mode(arr) <- "double"
  if (length(keep) == 3L) .channels_to_gray(arr) else arr
})

#' @noRd
.read_tif_gray <- function(path, channel) {
  if (!requireNamespace("ijtiff", quietly = TRUE))
    stop("Please install the ijtiff package to read tif images!", call. = FALSE)
  n_frames <- ijtiff::count_frames(path)
  read_frame <- function(frame) {
    if (frame > n_frames) {
      stop("'channel' is ", channel, " but the file has only ",
           if (n_frames == 1L) "1 plane" else paste(n_frames, "pages"), ".", call. = FALSE)
    }
    ijtiff::read_tif(path, frames = frame, msg = FALSE)
  }
  if (identical(ijtiff::read_tags(path)[[1]]$PhotometricInterpretation, "RGB")) {
    return(.channels_to_gray(read_frame(channel)[, , , 1]))
  }
  n_channels <- dim(read_frame(1))[3]
  if (channel > n_channels * n_frames) {
    stop("'channel' is ", channel, " but the file has only ", n_channels * n_frames,
         " planes.", call. = FALSE)
  }
  read_frame((channel - 1L) %/% n_channels + 1L)[, , (channel - 1L) %% n_channels + 1L, 1]
}
