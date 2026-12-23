# .as_image_data(): the pixels as registerimages_cpp() takes them, a (height x width)
# matrix or a (height x width x channels) array. Nothing is converted to gray in R.

test_that("matrices pass through unchanged", {
  m <- matrix(runif(64), 8, 8)
  expect_identical(.as_image_data(m), m)
})

test_that("EBImage images become (height x width) matrices, indexed [row, column]", {
  # asymmetric image, 12 wide x 10 high (EBImage is [x, y]), with a single bright
  # pixel at x = 5, y = 2, i.e. row 2, column 5. A square image cannot tell
  # a matrix from its transpose.
  a <- array(0, dim = c(12, 10))
  a[5, 2] <- 1
  m <- .as_image_data(EBImage::Image(a))
  expect_true(is.matrix(m))
  expect_equal(dim(m), c(10, 12))
  expect_equal(which(m == max(m), arr.ind = TRUE, useNames = FALSE), matrix(c(2, 5), 1))
  expect_equal(dim(.as_image_data(nuclei_image())), rev(dim(nuclei_image())[1:2]))
})

test_that("colour EBImage images keep their channels", {
  # green at x = 5, y = 2: row 2, column 5, channel 2
  a <- array(0, dim = c(12, 10, 3))
  a[5, 2, 2] <- 1
  p <- .as_image_data(EBImage::Image(a, colormode = "Color"))
  expect_equal(dim(p), c(10, 12, 3))
  expect_equal(which(p == 1, arr.ind = TRUE, useNames = FALSE), matrix(c(2, 5, 2), 1))
})

test_that("colour images are converted to gray in C++, as registered", {
  # a colour image registers onto its own luminance with the identity
  skip_if_torch_unsupported()
  d <- t(EBImage::imageData(nuclei_image()))
  rgb <- array(c(d, d^2, 1 - d), c(dim(d), 3))
  gray <- 0.299 * rgb[, , 1] + 0.587 * rgb[, , 2] + 0.114 * rgb[, , 3]
  for (colour in list(rgb, array(c(rgb, rep(0.5, length(d))), c(dim(d), 4)))) {
    reg <- registerimages_cpp(colour, gray, list(detection = "SIFT"))
    expect_equal(reg$transformation, cbind(diag(2), 0), tolerance = 1e-3)
    expect_equal(reg$stats$n_inliers, reg$stats$n_keypoints1)
  }
})

test_that("a stack of gray images gives the channel asked for", {
  # 3 gray frames, 12 wide x 10 high, each with its bright pixel somewhere else
  st <- array(0, dim = c(12, 10, 3))
  st[cbind(c(5, 7, 9), c(2, 4, 6), 1:3)] <- 1
  img <- EBImage::Image(st, colormode = "Grayscale")
  for (ch in 1:3) {
    m <- .as_image_data(img, channel = ch)
    expect_equal(dim(m), c(10, 12))
    expect_equal(which(m == 1, arr.ind = TRUE, useNames = FALSE),
                 matrix(c(c(2, 4, 6)[ch], c(5, 7, 9)[ch]), 1))
  }
  expect_equal(.as_image_data(img), .as_image_data(img, channel = 1))   # first one by default
  expect_error(.as_image_data(img, channel = 4), "only 3 channels")
  expect_error(.as_image_data(img, channel = 0), "positive whole number")
  expect_error(.as_image_data(img, channel = 1.5), "positive whole number")
})

test_that("EBImage images that are not 2-d or 3-d are rejected", {
  expect_error(.as_image_data(EBImage::Image(array(0, dim = c(8, 8, 2, 2)))), "2-d or 3-d")
})

test_that("EBImage and file readers agree on a real image", {
  skip_if_not_installed("ijtiff")
  m_ebi  <- .as_image_data(nuclei_image())
  m_file <- .as_image_data(nuclei_path())
  expect_equal(dim(m_ebi), dim(m_file))
  expect_gt(cor(as.vector(m_ebi), as.vector(m_file)), 0.99)
})

test_that("file paths are read (tif and png)", {
  skip_if_not_installed("ijtiff")
  expect_true(is.matrix(.as_image_data(nuclei_path())))
  skip_if_not_installed("png")
  rgb <- array(runif(10 * 12 * 3), dim = c(10, 12, 3))
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f))
  png::writePNG(rgb, f)
  expect_equal(dim(.as_image_data(f)), c(10, 12, 3))
})

test_that("a png and the same pixels as an EBImage give the same pixels", {
  skip_if_not_installed("png")
  # 8 bit values, so that the png stores them exactly; 10 rows x 12 columns
  rgb <- array(sample(0:255, 10 * 12 * 3, replace = TRUE) / 255, dim = c(10, 12, 3))
  f <- tempfile(fileext = ".png")
  on.exit(unlink(f))
  png::writePNG(rgb, f)
  img <- EBImage::Image(aperm(rgb, c(2, 1, 3)), colormode = "Color")   # [x, y, colour]
  expect_equal(.as_image_data(f), .as_image_data(img), tolerance = 1e-6)
  # and RGBA: the alpha channel is kept, as the fourth
  rgba <- array(c(rgb, sample(0:255, 10 * 12, replace = TRUE) / 255), dim = c(10, 12, 4))
  png::writePNG(rgba, f)
  expect_equal(.as_image_data(f), rgba, tolerance = 1e-6)
})

test_that("an RGB tif keeps its channels, like any other colour image", {
  skip_if_not_installed("ijtiff")
  rgb <- array(sample(0:255, 12 * 10 * 3, replace = TRUE) / 255, dim = c(12, 10, 3))  # [x, y, colour]
  img <- EBImage::Image(rgb, colormode = "Color")
  f <- tempfile(fileext = ".tif")
  on.exit(unlink(f))
  EBImage::writeImage(img, f, bits.per.sample = 8L)
  # tif values are the raw 0-255 ones; compare on the same scale
  expect_equal(.as_image_data(f), .as_image_data(img) * 255, tolerance = 1e-6, ignore_attr = TRUE)
})

test_that("channel picks the page of a multi-page tif", {
  skip_if_not_installed("ijtiff")
  st <- array(sample(0:255, 12 * 10 * 3, replace = TRUE) / 255, dim = c(12, 10, 3))
  f <- tempfile(fileext = ".tif")
  on.exit(unlink(f))
  EBImage::writeImage(EBImage::Image(st, colormode = "Grayscale"), f, bits.per.sample = 8L)
  for (ch in 1:3) {
    expect_equal(.as_image_data(f, channel = ch), t(st[, , ch]) * 255, tolerance = 1e-6,
                 ignore_attr = TRUE)
  }
  expect_equal(.as_image_data(f), .as_image_data(f, channel = 1))
  expect_error(.as_image_data(f, channel = 4), "only 3")
})

test_that("bad file paths give clear errors", {
  expect_error(.as_image_data("does-not-exist.png"), "File not found")
  f <- tempfile(fileext = ".bmp")
  file.create(f)
  on.exit(unlink(f))
  expect_error(.as_image_data(f), "Unsupported file type")
})
