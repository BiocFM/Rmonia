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

    # the B-spline step runs on the registered images, so they must be full size
    if (any(level > 1L, na.rm = TRUE)) {
      stop("fine_alignment = \"b-spline\" needs level 1 of ImageArray inputs, but ",
           "level ", max(level, na.rm = TRUE), " is registered. Use ",
           "detector = \"sift\" with level = 1.", call. = FALSE)
    }

    # check SimpleITK
    .check_simpleitk()
  }

  # convert to grayscale ('level' is used by ImageArray inputs, ignored by others)
  imgm <- as_gray(moving, level = level[["moving"]])
  imgf <- as_gray(fixed, level = level[["fixed"]])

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
  show_result(c(sift = "SIFT", superpoint = "SuperPoint", roma = "RoMa")[[detector]], res)

  if (fine_alignment == "b-spline") {
    coarse <- EBImage::affine(x = EBImage::Image(t(imgm)),
                              m = t(res$transformation),
                              output.dim = rev(dim(imgf)), filter = "bilinear")

    message("Running B-spline fine alignment with SimpleITK (Elastix) ...")
    bspline_transformation <- .bspline_alignment(moving = coarse,
                                                 fixed = EBImage::Image(t(imgf)),
                                                 verbose = verbose)
    res$bspline_transformation <- bspline_transformation$transformation
  }
  invisible(res)
}
