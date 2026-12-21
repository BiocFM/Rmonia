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

#' @noRd
.bspline_alignment <- function(moving, fixed, verbose = FALSE) {

  # check SimpleITK
  .check_simpleitk()

  # Elastix needs single-channel 2-d images
  if (length(dim(moving)) != 2L || length(dim(fixed)) != 2L) {
    stop("B-spline alignment needs single-channel (2-d) images.", call. = FALSE)
  }

  # fine: Elastix writes its files to an output directory, so give it a fresh one
  outdir <- tempfile("Rmonia_elastix_")
  dir.create(outdir)
  on.exit(unlink(outdir, recursive = TRUE), add = TRUE)
  elx <- SimpleITK::ElastixImageFilter()
  elx$SetOutputDirectory(outdir)
  if(!verbose)
    elx$LogToConsoleOff()
  elx$SetFixedImage(matrix_to_sitk(fixed))
  elx$SetMovingImage(matrix_to_sitk(moving))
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
