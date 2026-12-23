# Skip if torch is not supported for a build
skip_if_torch_unsupported()

# function to apply coarse warp of an image with EBImage
.coarse_warp <- function(moving, A, dim_out) {
  EBImage::affine(x = EBImage::Image(t(moving)), m = t(A),
                  output.dim = rev(dim_out), filter = "bilinear")
}

test_that("invalid fine_alignment is rejected", {
  m <- matrix(runif(64), 8, 8)
  expect_error(register_images(m, m, fine_alignment = "foo"), "should be one of")
})

test_that("b-spline cannot follow a homography", {
  m <- matrix(runif(64), 8, 8)
  # rejected before SimpleITK is even looked for, so no skip_if_no_simpleitk()
  expect_error(register_images(m, m, transformation = "homography",
                               fine_alignment = "b-spline"),
               "affine coarse transformation")
})

test_that("bspline_size is checked, and ignored with a warning without b-spline", {
  # all rejected before the registration
  m <- matrix(runif(64), 8, 8)
  expect_error(register_images(m, m, fine_alignment = "b-spline", bspline_size = 0),
               "single positive number")
  expect_error(register_images(m, m, fine_alignment = "b-spline", bspline_size = c(100, 200)),
               "single positive number")
  expect_warning(expect_error(register_images(m, m, bspline_size = "a"), "single positive"),
                 "bspline_size only applies")
})

test_that("images are shrunk by the whole factor closest to bspline_size", {
  expect_equal(.closest_factor(1000, 2048), 1L)     # never enlarged
  expect_equal(.closest_factor(2048, 2048), 1L)
  expect_equal(.closest_factor(4096, 2048), 2L)
  expect_equal(.closest_factor(5000, 2048), 2L)     # 2500 is closer than 1667
  expect_equal(.closest_factor(6000, 2048), 3L)     # 2000 is closer than 3000
})

test_that("b-spline without SimpleITK fails early with installation instructions", {
  skip_if(requireNamespace("SimpleITK", quietly = TRUE), "SimpleITK is installed")
  m <- matrix(runif(64), 8, 8)
  expect_error(register_images(m, m, fine_alignment = "b-spline"), "SimpleITK.foyer")
})

test_that("the coarse warp works in (x = column, y = row) coordinates", {
  # (height x width) matrix, 10 rows x 12 columns, one bright pixel at row 2, column 5
  m <- matrix(0, 10, 12)
  m[2, 5] <- 1
  # shift by 3 columns (x) and 4 rows (y), onto a grid of 8 rows x 20 columns
  w <- .coarse_warp(m, cbind(diag(2), c(3, 4)), dim_out = c(8, 20))
  expect_s4_class(w, "Image")
  expect_equal(dim(w), c(20, 8))                  # EBImage is [x, y]
  d <- EBImage::imageData(w)
  expect_equal(which(d == max(d), arr.ind = TRUE, useNames = FALSE), matrix(c(8, 6), 1))
  expect_equal(max(d), 1)
})

# an image that is not square, so that x and y cannot be mixed up unnoticed
img <- nuclei_image()[1:360, 1:240]

test_that("the B-spline step warps the moving image as EBImage::affine() does", {
  skip_if_no_simpleitk()
  # users apply the coarse transformation with EBImage::affine() (see README),
  # so the B-spline must be fitted on the same warp
  th <- 30 * pi / 180
  A <- cbind(1.1 * rbind(c(cos(th), -sin(th)), c(sin(th), cos(th))), c(40.3, -12.7))
  x <- EBImage::imageData(img)
  eb <- EBImage::imageData(EBImage::affine(img, m = t(A), output.dim = c(300, 280),
                                           filter = "bilinear"))
  grid <- SimpleITK::Image(c(300L, 280L), "sitkFloat32")
  itk <- SimpleITK::as.array(SimpleITK::Resample(.sitk_gray(x), grid,
                                                 .coarse_itk_transform(A), "sitkLinear", 0))
  inner <- array(FALSE, dim(eb))
  inner[20:280, 20:260] <- TRUE
  inner <- inner & eb > 0                     # away from the edges of the warped image
  expect_lt(mean(abs(eb - itk)[inner]), 1e-4)
})

test_that("the B-spline images are in full-resolution pixel coordinates", {
  skip_if_no_simpleitk()
  pixels <- .as_image_data(img)               # 240 x 360
  full <- .bspline_image(img, pixels, NA, size = 2048)
  expect_equal(full$full_size, c(360L, 240L))
  expect_equal(full$image$GetSize(), c(360L, 240L))
  expect_equal(full$image$GetSpacing(), c(1, 1))
  expect_equal(full$image$GetOrigin(), c(0, 0))
  # 360 is closer to 120 shrunk by 3 than by 2: bins of 3 x 3, centred
  small <- .bspline_image(img, pixels, NA, size = 120)
  expect_equal(small$full_size, c(360L, 240L))
  expect_equal(small$image$GetSize(), c(120L, 80L))
  expect_equal(small$image$GetSpacing(), c(3, 3))
  expect_equal(small$image$GetOrigin(), c(1, 1))
  expect_equal(SimpleITK::as.array(small$image)[1, 1], mean(pixels[1:3, 1:3]), tolerance = 1e-6)
})

test_that("the B-spline step converts images to gray in SimpleITK, as OpenCV does", {
  skip_if_no_simpleitk()
  # [x, y, channel]: one pixel each of red, green, blue and alpha (ignored)
  a <- array(0, dim = c(12, 10, 4))
  a[cbind(5:8, 2, 1:4)] <- 1
  g <- SimpleITK::as.array(.sitk_gray(a))
  expect_equal(dim(g), c(12, 10))
  expect_equal(g[5:8, 2], c(0.299, 0.587, 0.114, 0), tolerance = 1e-6)
  expect_equal(SimpleITK::as.array(.sitk_gray(a[, , 1:2])), a[, , 1])   # gray + alpha
  expect_equal(SimpleITK::as.array(.sitk_gray(a[, , 1])), a[, , 1])
})

# The end-to-end tests: a textured image (768 x 512) and a smoothly deformed copy
# of it, which only the B-spline step aligns. The B-spline is fitted on both
# shrunk by 4 (bspline_size = 200, 192 x 128 pixels): with the Elastix settings
# of bspline_map.txt, some random seeds make the fit diverge at full size (and on
# small sparse images such as the nuclei one); at this size none did.
tex <- EBImage::readImage(system.file("images", "sample.png", package = "EBImage"))
tex_moving <- EBImage::Image(t(deform_image(t(EBImage::imageData(tex)), amplitude = 10,
                                            period = 400)))

# Mean absolute difference to the fixed image after the coarse warp and after the
# B-spline step, applied to the full-resolution images as users apply them (the
# fitted parameters themselves cannot be compared between runs: RANSAC is random,
# and Elastix amplifies the tiny differences in the coarse warp).
alignment_errors <- function(reg, moving = tex_moving, fixed = tex) {
  mad <- function(a, b) mean(abs(EBImage::imageData(a) - EBImage::imageData(b)))
  coarse <- EBImage::affine(moving, m = t(reg$transformation),
                            output.dim = dim(fixed)[1:2], filter = "bilinear")
  aligned <- bspline(coarse, reg$bspline_transformation, verbose = FALSE)
  expect_equal(dim(aligned), dim(fixed))
  c(coarse = mad(coarse, fixed), aligned = mad(aligned, fixed))
}

test_that("a B-spline fitted on shrunk images aligns the full-resolution ones", {
  skip_if_no_simpleitk()
  expect_message(reg <- register_images(moving = tex_moving, fixed = tex, detector = "sift",
                                        fine_alignment = "b-spline", bspline_size = 200),
                 "on 192 x 128 pixels")
  tp <- reg$bspline_transformation
  expect_type(tp, "list")
  expect_equal(as.numeric(tp$Size), dim(tex))        # the full-resolution fixed image
  expect_equal(as.numeric(tp$Spacing), c(1, 1))
  expect_equal(as.numeric(tp$Origin), c(0, 0))
  # about 0.07 -> 0.02; a diverged fit or mixed-up coordinates would not halve it
  e <- alignment_errors(reg)
  expect_lt(e[["aligned"]], 0.5 * e[["coarse"]])

  # it is a function of full-resolution pixel coordinates: Transformix gives the
  # same displacements (in full-resolution pixels) at the same points, on the
  # full-resolution grid or on one twice coarser
  field <- function(tp) {
    tfx <- SimpleITK::TransformixImageFilter()
    tfx$SetOutputDirectory(tempdir())
    tfx$LogToConsoleOff()
    tfx$ComputeDeformationFieldOn()
    tfx$SetMovingImage(SimpleITK::Image(as.integer(tp$Size), "sitkFloat32"))
    tfx$SetTransformParameterMap(SimpleITK::ElastixImageFilter()$GetDefaultParameterMap("bspline"))
    for (key in names(tp)) tfx$SetTransformParameter(key, tp[[key]])
    tfx$Execute()
    SimpleITK::as.array(tfx$GetDeformationField())       # [x, y, (dx, dy)]
  }
  coarse <- tp
  coarse$Size <- as.character(dim(tex) / 2)
  coarse$Spacing <- c("2", "2")
  coarse$Origin <- c("0", "0")                       # points (0, 0), (2, 0), ...
  f <- field(tp)
  expect_gt(max(abs(f)), 5)                          # it does move pixels
  expect_equal(field(coarse), f[seq(1, 767, 2), seq(1, 511, 2), ], tolerance = 1e-5)
})

test_that("B-spline alignment of (height x width) matrices aligns like Images do", {
  skip_if_no_simpleitk()
  reg <- register_images(moving = t(EBImage::imageData(tex_moving)),
                         fixed = t(EBImage::imageData(tex)), detector = "sift",
                         fine_alignment = "b-spline", bspline_size = 200)
  e <- alignment_errors(reg)
  expect_lt(e[["aligned"]], 0.5 * e[["coarse"]])
})

test_that("B-spline alignment of colour images", {
  skip_if_no_simpleitk()
  # gray content in all three channels: its luminance is the gray image itself
  colour <- function(x) {
    d <- EBImage::imageData(x)
    EBImage::Image(array(c(d, d, d), c(dim(d), 3)), colormode = "Color")
  }
  reg <- register_images(moving = colour(tex_moving), fixed = colour(tex), detector = "sift",
                         fine_alignment = "b-spline", bspline_size = 200)
  e <- alignment_errors(reg, colour(tex_moving), colour(tex))
  expect_lt(e[["aligned"]], 0.5 * e[["coarse"]])
})
