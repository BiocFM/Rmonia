#' Register two images
#'
#' Detects keypoints with SIFT, SuperPoint or RoMa methods. SIFT and SuperPoint
#' keypoints are matched with the FLANN method. An optional refinement of
#' alignment can be performed using a non-rigid B-spline registration
#' (see `fine_alignment`).
#'
#' @param moving,fixed The images: EBImage `Image` objects, (height x width)
#'   matrices, paths to tif or png files, or `ImageArray` objects (pyramidal
#'   images, see the section on them below).
#' @param detector Keypoint detector: `"sift"`, `"superpoint"` or `"roma"`.
#' @param transformation Coarse transformation estimated from the matches:
#'   `"affine"` or `"homography"`. A `"homography"` cannot be combined with
#'   `fine_alignment = "b-spline"`.
#' @param fine_alignment Fine alignment after the coarse transformation:
#'   `"none"` (default) or `"b-spline"`, a non-rigid B-spline registration of
#'   the coarse-aligned `moving` image to `fixed` with Elastix (multi-resolution,
#'   mutual information). Needs the 'SimpleITK' package, see Details.
#' @param max_keypoints the number of keypoints for SIFT
#' @param input_size SuperPoint only: images whose longer side is larger than
#'   this are shrunk to it before detection (default 2048). Ignored, with a
#'   warning, for the other detectors.
#' @param B-spline only: the size, in pixels of their longer side,
#'  of the images the B-spline transformation is fitted on (default 2048).
#' @param level The level of `ImageArray` inputs to register, one
#'   number for both images or two, `c(moving, fixed)`. Defaults to 1, the full
#'   resolution. The `level` argument is used for SIFT only, and ignored for
#'   other methods.
#' @param model_path the path to the scripted model, if not provided, the default model will be used.
#' @param device device
#' @param verbose verbose
#'
#' @details
#' `fine_alignment = "b-spline"` uses the 'SimpleITK' package (>= 2.5.7, which
#' includes Elastix). It is not on CRAN; install it from R-universe with
#' ```
#' install.packages("SimpleITK.foyer",
#'                  repos = "https://simpleitk.r-universe.dev", type = "source")
#' SimpleITK.foyer::install_simpleitk()
#' ```
#'
#' @section ImageArray inputs:
#' An `ImageArray` (from the Bioconductor package 'ImageArray') holds an image at
#' several resolutions, its levels. Only one level of each image is loaded into
#' memory and registered: for SIFT the one given by `level`; for SuperPoint and
#' RoMa the one whose longer side is closest, on a log scale, to the size the
#' detector shrinks images to (`input_size` for SuperPoint, 864 pixels for RoMa).
#'
#' If the 'Rcppz5' package was installed before Rmonia (it is used when
#' Rmonia is built), a level stored in a local zarr store (e.g. written by
#' `ImageArray::writeImageArray(format = "zarr")`) is read in C++ rather than in
#' R. Levels with delayed operations on top (e.g. after
#' `ImageArray::crop()`), in memory or in HDF5 are read in R. Set
#' `options(Rmonia.rcppz5 = FALSE)` to read zarr levels in R as well.
#'
#' @importFrom hfhub hub_download
#'
#' @return A list with the transformations
#'
#' @export
register_images <- function(moving, fixed,
                            detector = c("sift", "superpoint", "roma"),
                            transformation = c("affine", "homography"),
                            fine_alignment = c("none", "b-spline"),
                            max_keypoints = 20000,
                            input_size = 2048,
                            bspline_size = 2048,
                            level = NULL,
                            model_path = NULL,
                            device = "cpu",
                            verbose = FALSE){

  # arguments
  detector <- match.arg(detector)
  transformation <- match.arg(transformation)
  fine_alignment <- match.arg(fine_alignment)

  # input_size only applies to SuperPoint
  if (detector != "superpoint" && !missing(input_size)) {
    warning("detector = \"", detector, "\" has no input_size parameter; it is ignored.",
            call. = FALSE)
  }

  # bspline_size only applies to the B-spline step
  if (fine_alignment != "b-spline" && !missing(bspline_size)) {
    warning("bspline_size only applies to fine_alignment = \"b-spline\"; it is ignored.",
            call. = FALSE)
  }
  if (!is.numeric(bspline_size) || length(bspline_size) != 1L || is.na(bspline_size) ||
      bspline_size < 1) {
    stop("'bspline_size' must be a single positive number of pixels.", call. = FALSE)
  }

  # the level to register of ImageArray inputs (NA for other inputs)
  level <- .choose_levels(list(moving = moving, fixed = fixed), detector,
                          level = level, input_size = input_size)

  # check coarse-to-fine transformations
  if (fine_alignment == "b-spline") {
    # the coarse warp of the B-spline step is an affine (2 x 3) transformation
    if (transformation == "homography") {
      stop("fine_alignment = \"b-spline\" needs an affine coarse transformation, ",
           "not a homography. Use transformation = \"affine\".", call. = FALSE)
    }

    # check SimpleITK
    .check_simpleitk()
  }

  # parse image data
  imgm <- .as_image_data(moving, level = level[["moving"]])
  imgf <- .as_image_data(fixed, level = level[["fixed"]])

  # show method
  show_result <- function(name, res) {
    cat("\n=====", name, "=====\n")
    print(unlist(res$stats))
    cat("\n ===== Transformation =====\n")
    cat("Transformation:\n")
    print(res$transformation)
  }

  # check lantern
  ensure_lantern()

  if (detector == "sift"){
    res <- registerimages_cpp(image1 = imgm,
                              image2 = imgf,
                              parameters = list(detection = "SIFT",
                                                transformation = transformation))
  } else if(detector == "superpoint"){
    if(is.null(model_path)){
      message("Using default SuperPoint model from 'biocfm/img.matching' at HuggingFace!")
      model_path <- hub_download("biocfm/img.matching", "superpoint_scripted.pt")
    }
    res <- registerimages_cpp(
      image1 = imgm,
      image2 = imgf,
      parameters = list(detection  = "SuperPoint",
                        model_path = model_path,
                        device = device,
                        input_size = input_size))
  } else if(detector == "roma"){
    if(is.null(model_path)){
      message("Using default RoMa model from 'biocfm/img.matching' at HuggingFace!")
      model_path <- hub_download("biocfm/img.matching", "roma_outdoor_traced_cpu.pt")
    }
    if(!device=="cpu")
      stop("The RoMa matcher can only be used with 'cpu' device!")
    res <- registerimages_cpp(
      image1 = imgm,
      image2 = imgf,
      parameters = list(detection  = "RoMa",
                        model_path = model_path,
                        device = device))
  } else{
    stop("Detector is invalid. Choose either superpoint or sift")
  }

  # ImageArray inputs: from the registered levels to the full-resolution images
  if (any(!is.na(level))) {
    scale_of <- function(x, k) if (is.na(k)) c(x = 1, y = 1) else .level_scale(x, k)
    scale_moving <- scale_of(moving, level[["moving"]])
    scale_fixed <- scale_of(fixed, level[["fixed"]])
    if (any(c(scale_moving, scale_fixed) != 1)) {
      res <- .rescale_transformation_matrix(res, scale_moving, scale_fixed)
    }
    res$level <- level
  }

  # in the pixel convention of EBImage::affine(), which users apply it with
  res$transformation <- .shift_pixel_centres(res$transformation, 0.5)
  show_result(c(sift = "SIFT", superpoint = "SuperPoint", roma = "RoMa")[[detector]], res)

  # fitted at about bspline_size pixels, for the full-resolution images
  if (fine_alignment == "b-spline") {
    res$bspline_transformation <- .bspline_registration(
      images = list(moving = moving, fixed = fixed),
      pixels = list(moving = imgm, fixed = imgf),
      level = level, A = res$transformation, size = bspline_size, verbose = verbose)
  }
  invisible(res)
}

# OpenCV, which estimates the coarse transformation, puts pixel centres at whole
# coordinates (0, 1, ...); EBImage::affine(), which users apply it with, at half
# ones (0.5, 1.5, ...: pixel i covers [i - 1, i]). A transformation (2 x 3 affine
# or 3 x 3 homography) from the first convention to the second (shift = 0.5), or
# back (shift = -0.5).
#' @noRd
.shift_pixel_centres <- function(A, shift) {
  if (length(A) == 0L) return(A)                 # empty when RANSAC failed
  affine <- nrow(A) == 2L
  H <- if (affine) rbind(A, c(0, 0, 1)) else A
  C <- rbind(c(1, 0, shift), c(0, 1, shift), c(0, 0, 1))
  H <- C %*% H %*% solve(C)
  if (affine) H[1:2, , drop = FALSE] else H / H[3, 3]
}
