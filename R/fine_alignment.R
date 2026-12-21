# Stops with installation instructions unless SimpleITK with Elastix is available.
.check_simpleitk <- function() {
  install <- paste0(
    "  install.packages(\"SimpleITK.foyer\", ",
    "repos = \"https://simpleitk.r-universe.dev\", type = \"source\")\n",
    "  SimpleITK.foyer::install_simpleitk()"
  )
  if (!requireNamespace("SimpleITK", quietly = TRUE)) {
    stop("B-spline alignment needs the 'SimpleITK' package (>= 2.5.7). ",
         "Install it from R-universe with:\n", install, call. = FALSE)
  }
  if (!exists("ElastixImageFilter", envir = asNamespace("SimpleITK"), inherits = FALSE)) {
    stop("B-spline alignment needs 'SimpleITK' built with Elastix (>= 2.5.7). ",
         "Reinstall it with:\n",
         sub("install_simpleitk()", "install_simpleitk(force = TRUE)", install, fixed = TRUE),
         call. = FALSE)
  }
  invisible(TRUE)
}

#' @noRd
matrix_to_sitk <- function(x) {
  SimpleITK::Cast(SimpleITK::as.image(x), "sitkFloat32")
}

#' @noRd
sitk_to_matrix <- function(img) {
  SimpleITK::as.array(img)
}

# The gray image Elastix registers, made in SimpleITK from an (x, y) or
# (x, y, channels) array (EBImage's layout). SimpleITK has no colour to gray
# filter: each channel becomes an image, and SimpleITK's image arithmetic sums
# the luminance, 0.299 R + 0.587 G + 0.114 B, the weights OpenCV uses for the
# coarse step. Gray + alpha images give their first channel.
#' @noRd
.sitk_gray <- function(x) {
  if (length(dim(x)) == 2L) dim(x) <- c(dim(x), 1L)
  channel <- function(i) SimpleITK::Cast(SimpleITK::as.image(x[, , i]), "sitkFloat32")
  if (dim(x)[3] <= 2L) return(channel(1))
  0.299 * channel(1) + 0.587 * channel(2) + 0.114 * channel(3)
}

# The B-spline step of register_images(). Both images are made gray in SimpleITK
# at about 'size' pixels (their longer side), the moving one is warped onto the
# fixed one by the coarse transformation 'A', and Elastix fits the B-spline
# between them. The spacing and origin of both images put them in the pixel
# coordinates of the full-resolution images, so the fitted transformation is one
# of the full-resolution images whatever size it was fitted at (its control
# points are FinalGridSpacingInPhysicalUnits = 100 full-resolution pixels apart):
# only the grid it is applied on is changed, to the full-resolution fixed image.
# 'images' are the inputs, 'pixels' and 'level' what the coarse step registered.
#' @noRd
.bspline_registration <- function(images, pixels, level, A, size, verbose = FALSE) {
  if (length(A) == 0L) {
    stop("The coarse registration found no transformation, so the B-spline step ",
         "cannot run.", call. = FALSE)
  }
  moving <- .bspline_image(images$moving, pixels$moving, level[["moving"]], size)
  fixed <- .bspline_image(images$fixed, pixels$fixed, level[["fixed"]], size)
  coarse <- SimpleITK::Resample(moving$image, fixed$image, .coarse_itk_transform(A),
                                "sitkLinear", 0)
  message("Running B-spline fine alignment with SimpleITK (Elastix) on ",
          paste(fixed$image$GetSize(), collapse = " x "), " pixels ...")
  tp <- .bspline_alignment(coarse, fixed$image, verbose = verbose)$transformation
  tp$Size <- as.character(fixed$full_size)
  tp$Spacing <- c("1", "1")
  tp$Origin <- c("0", "0")
  tp
}

# One image of the B-spline step, gray, in SimpleITK, at about 'size' pixels: the
# level of an ImageArray closest to it (as for SuperPoint), other images shrunk
# by the whole factor that brings them closest to it (BinShrink averages bins).
# Its spacing is its scale to the full-resolution image and its origin
# (scale - 1) / 2: full-resolution pixel coordinates, pixel centres at 0, 1, ...
# (see .level_to_full()). 'pixels' (height x width [x channels]) are reused when
# the coarse step read the same level in R. Also returns the full-resolution
# size, (width, height).
#' @noRd
.bspline_image <- function(x, pixels, level, size) {
  if (inherits(x, "ImageArray")) {
    k <- .closest_level(x, size)
    if (is.na(level) || level != k || !is.numeric(pixels)) {
      pixels <- .as_image_data(x, level = k, in_r = TRUE)
    }
    scale <- unname(.level_scale(x, k))
    full_size <- unname(.level_sizes(x)[[1]])
  } else {
    full_size <- dim(pixels)[2:1]
    k <- .closest_factor(max(full_size), size)
  }
  image <- .sitk_gray(if (length(dim(pixels)) == 3L) aperm(pixels, c(2, 1, 3)) else t(pixels))
  if (inherits(x, "ImageArray")) {
    image$SetSpacing(scale)
    image$SetOrigin((scale - 1) / 2)
  } else if (k > 1L) {
    image <- SimpleITK::BinShrink(image, c(k, k))   # spacing k, origin (k - 1) / 2
  }
  list(image = image, full_size = full_size)
}

# The whole shrink factor that brings 'longest' pixels closest, on a log scale,
# to 'size' pixels; 1 for images that are not larger.
#' @noRd
.closest_factor <- function(longest, size) {
  if (longest <= size) return(1L)
  k <- unique(c(floor(longest / size), ceiling(longest / size)))
  as.integer(k[which.min(abs(log(longest / k / size)))])
}

# The coarse transformation 'A' (2 x 3, as register_images() returns it: in the
# convention of EBImage::affine(), which users apply it with) as an ITK transform
# for SimpleITK::Resample(), which maps the points of the output (fixed) image to
# the input (moving) one. ITK puts pixel centres at whole coordinates, as OpenCV
# does, so 'A' is turned back to that convention first.
#' @noRd
.coarse_itk_transform <- function(A) {
  A <- .shift_pixel_centres(A, -0.5)
  inverse <- solve(A[, 1:2, drop = FALSE])
  tr <- SimpleITK::AffineTransform(2L)
  tr$SetMatrix(as.vector(t(inverse)))               # row by row
  tr$SetTranslation(as.vector(-inverse %*% A[, 3]))
  tr
}

# Fits the B-spline: 'moving' and 'fixed' are gray SimpleITK images, already on
# the same grid. Returns the Elastix transform parameters as a list.
#' @noRd
.bspline_alignment <- function(moving, fixed, verbose = FALSE) {

  # check SimpleITK
  .check_simpleitk()

  # fine: Elastix writes its files to an output directory, so give it a fresh one
  outdir <- tempfile("Rmonia_elastix_")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  elx <- SimpleITK::ElastixImageFilter()
  elx$SetOutputDirectory(outdir)
  if(!verbose)
    elx$LogToConsoleOff()
  elx$SetFixedImage(fixed)
  elx$SetMovingImage(moving)
  elx$SetParameterMap(elx$ReadParameterFile(
    system.file("extdata", "bspline_map.txt", package = "Rmonia", mustWork = TRUE)
  ))
  aligned <- tryCatch(
    elx$Execute(),
    error = function(e) {
      stop("B-spline fine alignment failed: ", conditionMessage(e), call. = FALSE)
    }
  )

  # keep the fitted transform. GetTransformParameterMap() is a pointer into C++
  # memory that cannot be inspected or serialised from R, so read it from the file
  # Elastix writes to its (temporary) output directory and keep it as a list.
  tp_file <- file.path(outdir, "TransformParameters.0.txt")
  if (!file.exists(tp_file)) {
    stop("B-spline fine alignment ran, but Elastix wrote no transform parameters.",
         call. = FALSE)
  }
  list(transformation = .parse_elastix_parameters(readLines(tp_file)))
}

#' @noRd
.parse_elastix_parameters <- function(lines) {
  lines <- trimws(lines[grepl("^\\s*\\(", lines)])
  body <- sub("\\)\\s*$", "", sub("^\\(", "", lines))
  key <- sub("\\s.*$", "", body)
  value <- trimws(sub("^\\S+\\s*", "", body))
  values <- lapply(value, function(v) {
    gsub("\"", "", regmatches(v, gregexpr("\"[^\"]*\"|[^ ]+", v))[[1]])
  })
  stats::setNames(values, key)
}

#' bspline
#'
#' Applies a B-spline transform (an Elastix parameter map as a list
#'
#' @param image An EBImage `Image`, with one or several channels. A plain numeric
#'   matrix is taken to be in the layout of an `Image` data, i.e. `[x, y]` (width x
#'   height), not the (height x width) layout of the matrices that
#'   [register_images()] works on: pass `t(m)` for such a matrix `m`.
#' @param parameters B-spline parameters
#' @param verbose verbose
#'
#' @returns An object of Image class
#'
#' @export
bspline <- function(image, parameters, verbose = TRUE) {
  .check_simpleitk()
  is_image <- methods::is(image, "Image")
  data <- if (is_image) EBImage::imageData(image) else image
  d <- dim(data)
  if (!is.numeric(data) || !length(d) %in% c(2L, 3L)) {
    stop("'image' must be a numeric matrix or an Image with one or several channels.",
         call. = FALSE)
  }
  if (length(d) == 2L) {
    return(EBImage::Image(.bspline_channel(data, parameters, verbose)))
  }
  channels <- lapply(seq_len(d[3]), function(i) {
    .bspline_channel(data[, , i], parameters, verbose)
  })
  EBImage::Image(array(unlist(channels, use.names = FALSE), dim = d),
                 colormode = if (is_image) EBImage::colorMode(image) else EBImage::Grayscale)
}

#' @noRd
.bspline_channel <- function(image, parameters, verbose) {
  outdir <- tempfile("Rmonia_transformix_")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)

  tfx <- SimpleITK::TransformixImageFilter()
  tfx$SetOutputDirectory(outdir)
  if(!verbose)
    tfx$LogToConsoleOff()
  tfx$SetMovingImage(matrix_to_sitk(image))
  tfx$SetTransformParameterMap(SimpleITK::ElastixImageFilter()$GetDefaultParameterMap("bspline"))
  for (key in names(parameters)) tfx$SetTransformParameter(key, parameters[[key]])
  sitk_to_matrix(tfx$Execute())
}
