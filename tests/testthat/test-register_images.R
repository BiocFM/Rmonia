# Skip if torch is not supported for a build
skip_if_torch_unsupported()

test_that("invalid detector or transformation is rejected", {
  m <- matrix(runif(64), 8, 8)
  expect_error(register_images(m, m, detector = "foo"), "should be one of")
  expect_error(register_images(m, m, transformation = "foo"), "should be one of")
})

# detectors
detectors <- list(
  sift       = list(model_file = NULL),
  superpoint = list(model_file = "superpoint_scripted.pt"),
  roma       = list(model_file = "roma_outdoor_traced_cpu.pt")
)

# images
img <- nuclei_image()
ref <- EBImage::rotate(img, angle = 45)

for (detector in names(detectors)) {
  local({
    detector <- detector
    cfg <- detectors[[detector]]
    test_that(paste(detector, "recovers a known 45 degree rotation"), {
      reg <- register_images(moving = img, fixed = ref, detector = detector,
                             device = "cpu")
      expect_named(reg, c("transformation", "keypoints1", "keypoints2", "matches", "stats"))
      expect_equal(dim(reg$transformation), c(2, 3))
      expect_gt(reg$stats$n_inliers, 10)
      A <- reg$transformation
      # signed: swapping x and y (a transposed input) flips the sign of a rotation
      expect_equal(rotation_degrees(A), 45, tolerance = 0.03)
      expect_equal(det(A[, 1:2]), 1, tolerance = 0.03)   # pure rotation: no scaling/shear
    })
  })
}

# A non-square image tells x (column) from y (row); on a square one, a transposed
# input still gives a rotation of the right size, only of the wrong sign.
moving_ns <- img[1:360, 1:240]                                    # 360 wide x 240 high
fixed_ns <- EBImage::rotate(moving_ns, angle = 30, bg.col = 0)
register_sift <- function(moving, fixed) {
  A <- NULL
  utils::capture.output(
    A <- suppressMessages(register_images(moving, fixed, detector = "sift"))$transformation
  )
  A
}

test_that("the transformation is in the pixel convention of EBImage::affine()", {
  # OpenCV's x' = 2 x (pixel centres at whole coordinates) sends the pixel centred
  # at (2, 3) to (4, 6). Converted, EBImage::affine() does the same: the bright
  # pixel at [3, 4] (1-based) lands, whole, on [5, 7]
  A <- .shift_pixel_centres(cbind(2 * diag(2), 0), 0.5)
  x <- matrix(0, 12, 12)
  x[3, 4] <- 1
  w <- EBImage::imageData(EBImage::affine(EBImage::Image(x), m = t(A), output.dim = c(12, 12),
                                          filter = "bilinear"))
  expect_equal(which(w == max(w), arr.ind = TRUE, useNames = FALSE), matrix(c(5, 7), 1))
  expect_equal(max(w), 1)

  # and back, for affine and homography matrices
  B <- rbind(c(0.9, -0.3, 12), c(0.25, 1.1, -7))
  expect_equal(.shift_pixel_centres(.shift_pixel_centres(B, 0.5), -0.5), B)
  H <- rbind(B, c(1e-4, -2e-4, 1))
  expect_equal(.shift_pixel_centres(.shift_pixel_centres(H, 0.5), -0.5), H)
  expect_equal(.shift_pixel_centres(matrix(numeric(0), 0, 0), 0.5), matrix(numeric(0), 0, 0))
})

test_that("the transformation is in (x = column, y = row) coordinates", {
  A <- register_sift(moving_ns, fixed_ns)
  expect_equal(rotation_degrees(A), 30, tolerance = 0.03)
  # applied the way the vignette does, it maps moving onto fixed
  warped <- EBImage::affine(moving_ns, t(A), output.dim = dim(fixed_ns)[1:2],
                            bg.col = 0, filter = "bilinear")
  expect_lt(mean(abs(EBImage::imageData(warped) - EBImage::imageData(fixed_ns))), 0.005)
})

test_that("images, (height x width) matrices and png files register the same way", {
  A_img <- register_sift(moving_ns, fixed_ns)

  # a matrix is (height x width), the transpose of EBImage's data
  A_mat <- register_sift(t(EBImage::imageData(moving_ns)), t(EBImage::imageData(fixed_ns)))
  # not identical: RANSAC is random. A transposed input would be off by a rotation
  # of the opposite sign.
  expect_equal(A_mat, A_img, tolerance = 0.01)

  skip_if_not_installed("png")
  f_moving <- tempfile(fileext = ".png")
  f_fixed <- tempfile(fileext = ".png")
  on.exit(unlink(c(f_moving, f_fixed)))
  EBImage::writeImage(moving_ns, f_moving)
  EBImage::writeImage(fixed_ns, f_fixed)
  A_png <- register_sift(f_moving, f_fixed)
  expect_equal(rotation_degrees(A_png), 30, tolerance = 0.03)
  expect_equal(A_png, A_img, tolerance = 0.01)       # the png has 8 bit values
})

test_that("a colour image registers like its luminance", {
  color <- function(g) {
    d <- EBImage::imageData(g)
    EBImage::Image(array(c(d, d, d), dim = c(dim(d), 3)), colormode = "Color")
  }
  expect_equal(register_sift(color(moving_ns), color(fixed_ns)),
               register_sift(moving_ns, fixed_ns), tolerance = 0.01)
})

test_that("RoMa refuses non-cpu devices", {
  m <- matrix(runif(64 * 64), 64, 64)
  expect_error(
    suppressMessages(
      register_images(m, m, detector = "roma", model_path = "unused.pt", device = "mps")
    ),
    "only be used with 'cpu'"
  )
})
