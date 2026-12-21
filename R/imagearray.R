.roma_input_size <- 864L

.zarr_note <- new.env(parent = emptyenv())

#' @noRd
.check_imagearray <- function() {
  if (!requireNamespace("ImageArray", quietly = TRUE)) {
    stop("ImageArray inputs need the 'ImageArray' package. Install it from ",
         "Bioconductor with:\n  BiocManager::install(\"ImageArray\")", call. = FALSE)
  }
  invisible(TRUE)
}

#' @noRd
.level_sizes <- function(x) {
  ax <- ImageArray::axes(x)
  lapply(seq_len(length(x)), function(i) stats::setNames(dim(x[[i]]), ax)[c("x", "y")])
}

# The level whose longer side is closest, on a log scale, to 'target' pixels. On
# a tie, the higher resolution wins.
#' @noRd
.closest_level <- function(x, target) {
  longest <- vapply(.level_sizes(x), max, numeric(1))
  which.min(abs(log(longest / target)))
}

#' @noRd
.level_scale <- function(x, level) {
  sc <- x@scales
  sc[[level]][c("x", "y")] / sc[[1]][c("x", "y")]
}

#' @noRd
.check_level <- function(level) {
  if (!is.numeric(level) || !length(level) %in% 1:2 || anyNA(level) ||
      any(level < 1) || any(level != round(level))) {
    stop("'level' must be a positive whole number, or two of them: c(moving, fixed).",
         call. = FALSE)
  }
  rep_len(as.integer(level), 2L)
}

# The level of each ImageArray input to register, NA for the other inputs: 'level'
# (1, the full resolution, by default) for SIFT; the level closest to the size the
# detector shrinks images to for SuperPoint ('input_size') and RoMa.
#' @noRd
.choose_levels <- function(images, detector, level = NULL, input_size = NULL) {
  is_pyramid <- vapply(images, inherits, logical(1), what = "ImageArray")
  if (!is.null(level)) {
    if (!any(is_pyramid)) {
      warning("'level' only applies to ImageArray inputs; it is ignored.", call. = FALSE)
      level <- NULL
    } else if (detector != "sift") {
      warning("detector = \"", detector, "\" chooses the level of ImageArray inputs ",
              "itself; 'level' is ignored.", call. = FALSE)
      level <- NULL
    }
  }
  if (any(is_pyramid)) .check_imagearray()
  level <- if (is.null(level)) c(1L, 1L) else .check_level(level)
  target <- switch(detector, superpoint = input_size, roma = .roma_input_size)

  out <- stats::setNames(rep(NA_integer_, length(images)), names(images))
  for (i in which(is_pyramid)) {
    x <- images[[i]]
    if (is.null(target)) {
      if (level[i] > length(x)) {
        stop("'level' is ", level[i], " but the ", names(images)[i], " ImageArray has ",
             "only ", length(x), if (length(x) == 1L) " level." else " levels.",
             call. = FALSE)
      }
      out[[i]] <- level[i]
    } else {
      out[[i]] <- .closest_level(x, target)
      size <- .level_sizes(x)[[out[[i]]]]
      message("Using level ", out[[i]], " (", size[["x"]], " x ", size[["y"]],
              " pixels) of the ", names(images)[i], " ImageArray.")
    }
  }
  out
}

# 'level' of an ImageArray to read in C++ with Rcppz5, as list(path, axes), or
# NULL to realize it in R. It is read in C++ if it is a zarr array in a local
# store with no delayed operation on top (a ZarrArray holds only its seed, so a
# crop, for example, makes it a plain DelayedArray), Rmonia was built with
# Rcppz5 (see src/zarr.cpp) and Rcppz5 is installed, and
# options(Rmonia.rcppz5 = FALSE) has not turned this off.
#' @noRd
.zarr_level <- function(x, level) {
  lvl <- x[[level]]
  if (!methods::is(lvl, "ZarrArray") || !isTRUE(getOption("Rmonia.rcppz5", TRUE))) {
    return(NULL)
  }
  if (!rcppz5_built_cpp()) {
    if (!isTRUE(.zarr_note$shown) && requireNamespace("Rcppz5", quietly = TRUE)) {
      .zarr_note$shown <- TRUE
      message("Rmonia was installed without Rcppz5, so it reads zarr-backed ",
              "ImageArray levels in R. Reinstall Rmonia to read them in C++, ",
              "faster and with less memory.")
    }
    return(NULL)
  }
  if (!requireNamespace("Rcppz5", quietly = TRUE)) return(NULL)
  path <- ImageArray::path(lvl)
  if (!dir.exists(path)) return(NULL)   # e.g. a store on S3
  list(path = normalizePath(path), axes = ImageArray::axes(x))
}

#' @noRd
.level_to_full <- function(scale) {
  rbind(c(scale[[1]], 0, (scale[[1]] - 1) / 2),
        c(0, scale[[2]], (scale[[2]] - 1) / 2),
        c(0, 0, 1))
}

#' @noRd
.rescale_keypoints <- function(kp, scale) {
  kp$x <- scale[[1]] * (kp$x + 0.5) - 0.5
  kp$y <- scale[[2]] * (kp$y + 0.5) - 0.5
  kp$size <- kp$size * sqrt(scale[[1]] * scale[[2]])
  kp
}

#' @noRd
.rescale_transformation_matrix <- function(res, scale_moving, scale_fixed) {
  A <- res$transformation
  if (length(A) > 0L) {   # empty when RANSAC failed
    affine <- nrow(A) == 2L
    H <- if (affine) rbind(A, c(0, 0, 1)) else A
    H <- .level_to_full(scale_fixed) %*% H %*% solve(.level_to_full(scale_moving))
    res$transformation <- if (affine) H[1:2, , drop = FALSE] else H / H[3, 3]
  }
  res$keypoints1 <- .rescale_keypoints(res$keypoints1, scale_moving)
  res$keypoints2 <- .rescale_keypoints(res$keypoints2, scale_fixed)
  res
}
