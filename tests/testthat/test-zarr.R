# Levels of zarr-backed ImageArray inputs, read in C++ with Rcppz5.
skip_if_not_installed("ImageArray")
skip_if_not_installed("Rcppz5")
skip_if_not(rcppz5_built_cpp(), "Rmonia was built without Rcppz5")

img <- nuclei_image()[1:360, 1:240]                        # 360 wide x 240 high
ref <- EBImage::rotate(img, angle = 30, bg.col = 0)

# an ImageArray written to a zarr store in the session's temporary directory
zarr_pyramid <- function(x, axes = NULL, n.levels = 2) {
  ImageArray::writeImageArray(ImageArray::ImageArray(x, axes = axes, n.levels = n.levels),
                              output = tempfile(fileext = ".zarr"))
}

# The keypoints SIFT finds in an image given to registerimages_cpp() as it is:
# a fingerprint of the gray image the C++ code makes of it.
sift_keypoints <- function(pixels) {
  registerimages_cpp(pixels, pixels, list(detection = "SIFT"))$keypoints1
}

register_quietly <- function(...) {
  res <- NULL
  utils::capture.output(res <- suppressMessages(register_images(...)))
  res
}

test_that("zarr levels read in C++ are the images read in R", {
  skip_if_torch_unsupported()
  d <- EBImage::imageData(img)
  rgb <- array(c(d, d^2, 1 - d), c(dim(d), 3))
  images <- list(
    gray = list(img, NULL),
    rgb = list(rgb, c("x", "y", "c")),
    rgba = list(array(c(rgb, rep(1, length(d))), c(dim(d), 4)), c("x", "y", "c")),
    gray_alpha = list(array(c(d, rep(1, length(d))), c(dim(d), 2)), c("x", "y", "c")),
    cyx = list(aperm(rgb, c(3, 2, 1)), c("c", "y", "x")),          # as in OME files
    yxc = list(aperm(rgb, c(2, 1, 3)), c("y", "x", "c")),
    integer = list(array(as.integer(round(rgb * 65535)), dim(rgb)), c("x", "y", "c"))
  )
  for (name in names(images)) {
    z <- zarr_pyramid(images[[name]][[1]], axes = images[[name]][[2]])
    for (level in 1:2) {
      in_cpp <- .as_image_data(z, level = level)
      expect_type(in_cpp, "list")
      expect_identical(sift_keypoints(in_cpp),
                       sift_keypoints(.as_image_data(z, level = level, in_r = TRUE)), label = name)
    }
  }
  expect_identical(sift_keypoints(.as_image_data(zarr_pyramid(img), level = 1)),
                   sift_keypoints(.as_image_data(img)))
})

test_that("levels with delayed operations, in memory or with the option off are read in R", {
  z <- zarr_pyramid(img)
  expect_type(.zarr_level(z, 1), "list")
  old <- options(Rmonia.rcppz5 = FALSE)
  expect_null(.zarr_level(z, 1))
  options(old)
  expect_null(.zarr_level(ImageArray::ImageArray(img, n.levels = 2), 1))
  expect_null(.zarr_level(ImageArray::flip(z), 1))

  # a crop puts a delayed subset on top of the zarr array
  five <- zarr_pyramid(array(runif(64 * 48 * 5), c(64, 48, 5)), axes = c("x", "y", "c"),
                       n.levels = 1)
  one <- ImageArray::crop(five, index = list(c = 2))
  expect_null(.zarr_level(one, 1))
  expect_equal(drop(.as_image_data(one, level = 1)), t(ImageArray::realize(five, level = 1)[, , 2]))
})

test_that("without Rcppz5 at build time, zarr levels are read in R, with a note", {
  z <- zarr_pyramid(img)
  local_mocked_bindings(rcppz5_built_cpp = function() FALSE)
  old <- .zarr_note$shown
  on.exit(.zarr_note$shown <- old, add = TRUE)
  .zarr_note$shown <- NULL
  expect_message(expect_null(.zarr_level(z, 1)), "Reinstall Rmonia")
  expect_silent(expect_null(.zarr_level(z, 1)))              # only once a session
  expect_identical(.as_image_data(z, level = 1), .as_image_data(img))
})

test_that("zarr levels are checked before they are read", {
  five <- zarr_pyramid(array(runif(64 * 48 * 5), c(64, 48, 5)), axes = c("x", "y", "c"),
                       n.levels = 1)
  expect_error(.as_image_data(five, level = 1), "has 5 channels")
  planes <- zarr_pyramid(array(runif(64 * 48 * 2), c(64, 48, 2)), axes = c("x", "y", "z"),
                         n.levels = 1)
  expect_error(.as_image_data(planes, level = 1), "single plane along the z axis")

  m <- matrix(runif(64 * 48), 64, 48)
  missing <- list(path = tempfile(), axes = c("x", "y"))
  expect_error(registerimages_cpp(missing, m, list()), "cannot open the zarr array")
  m[5, 5] <- NaN
  nan <- .as_image_data(zarr_pyramid(m, axes = c("x", "y"), n.levels = 1), level = 1)
  expect_error(registerimages_cpp(nan, nan, list()), "contains NA, NaN or Inf")
})

test_that("zarr-backed ImageArrays are registered as their in-memory copies", {
  skip_if_torch_unsupported()
  moving <- zarr_pyramid(img)
  fixed <- zarr_pyramid(ref)
  # handed to C++ to read, unless asked for in R (for the B-spline step)
  expect_equal(.as_image_data(moving, level = 2L), .zarr_level(moving, 2L))
  expect_type(.as_image_data(moving, level = 2L), "list")
  expect_true(is.matrix(.as_image_data(moving, level = 2L, in_r = TRUE)))

  for (level in list(1L, c(2L, 1L))) {
    reg <- register_quietly(moving, fixed, detector = "sift", level = level)
    in_memory <- register_quietly(ImageArray::ImageArray(img, n.levels = 2),
                                  ImageArray::ImageArray(ref, n.levels = 2),
                                  detector = "sift", level = level)
    # the same keypoints; the matches can differ a little between any two runs
    # (FLANN's randomized kd-trees)
    expect_identical(reg$keypoints1, in_memory$keypoints1)
    expect_identical(reg$keypoints2, in_memory$keypoints2)
    expect_equal(reg$transformation, in_memory$transformation, tolerance = 0.01)
    expect_equal(rotation_degrees(reg$transformation), 30, tolerance = 0.03)
  }
})

test_that("zarr-backed ImageArrays go through the B-spline step", {
  skip_if_torch_unsupported()
  skip_if_no_simpleitk()
  reg <- register_quietly(zarr_pyramid(img), zarr_pyramid(ref), detector = "sift",
                          fine_alignment = "b-spline")
  expect_equal(rotation_degrees(reg$transformation), 30, tolerance = 0.03)
  expect_type(reg$bspline_transformation, "list")
})
