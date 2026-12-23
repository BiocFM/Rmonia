# ImageArray (pyramidal image) inputs. The ImageArray package is only suggested.
skip_if_not_installed("ImageArray")

# images: not square, so that x and y cannot be mixed up unnoticed
img <- nuclei_image()[1:360, 1:240]                        # 360 wide x 240 high
ref <- EBImage::rotate(img, angle = 30, bg.col = 0)        # 432 x 388

# an ImageArray whose levels halve the size: 360 x 240, 180 x 120, 90 x 60, ...
pyramid <- function(x, n.levels = 3) ImageArray::ImageArray(x, n.levels = n.levels)

register_quietly <- function(...) {
  res <- NULL
  utils::capture.output(res <- suppressMessages(register_images(...)))
  res
}

# (x, y) points mapped by a 2 x 3 affine or 3 x 3 homography transformation
transform_points <- function(A, x, y) {
  H <- if (nrow(A) == 2L) rbind(A, c(0, 0, 1)) else A
  p <- cbind(x, y, 1) %*% t(H)
  p[, 1:2, drop = FALSE] / p[, 3]
}

# largest distance between where two transformations send the corners of a
# w x h image
corner_distance <- function(A, B, w, h) {
  x <- c(0, w - 1, 0, w - 1)
  y <- c(0, 0, h - 1, h - 1)
  max(sqrt(rowSums((transform_points(A, x, y) - transform_points(B, x, y))^2)))
}

# median distance between the inlier keypoints of the fixed image and those of
# the moving image mapped by the transformation (keypoints put pixel centres at
# whole coordinates, the transformation, as EBImage::affine(), at half ones)
inlier_residual <- function(reg) {
  m <- reg$matches[reg$matches$inlier, ]
  k1 <- reg$keypoints1[m$idx1, ]
  k2 <- reg$keypoints2[m$idx2, ]
  stats::median(sqrt(rowSums((transform_points(reg$transformation, k1$x + 0.5, k1$y + 0.5) -
                                cbind(k2$x + 0.5, k2$y + 0.5))^2)))
}

test_that("a level of an ImageArray has the pixels of the image itself", {
  p <- pyramid(img)
  expect_equal(.as_image_data(p), .as_image_data(img))                  # level 1 by default
  expect_equal(dim(.as_image_data(p, level = 2)), c(120, 180))     # (height x width)
  for (bad in list(0, 4, 1.5, 1:2, NA, "1")) {
    expect_error(.as_image_data(p, level = bad), "whole number from 1 to 3")
  }

  d <- EBImage::imageData(img)
  color <- EBImage::Image(array(c(d, d^2, 1 - d), dim = c(dim(d), 3)), colormode = "Color")
  expect_equal(.as_image_data(pyramid(color), level = 1), .as_image_data(color))
})

test_that("planes and channels that cannot be told apart must be selected first", {
  planes <- ImageArray::ImageArray(array(runif(64 * 48 * 2), c(64, 48, 2)),
                                   axes = c("x", "y", "z"), n.levels = 1)
  expect_error(.as_image_data(planes, level = 1), "single plane along the z axis")

  channels <- pyramid(EBImage::Image(array(runif(64 * 48 * 5), c(64, 48, 5))), n.levels = 1)
  expect_error(.as_image_data(channels, level = 1), "has 5 channels")
  one <- ImageArray::crop(channels, index = list(c = 2))
  expect_equal(drop(.as_image_data(one, level = 1)),
               t(ImageArray::realize(channels, level = 1)[, , 2]))
})

test_that("SIFT registers the given level, SuperPoint and RoMa the closest to their size", {
  # levels whose longer sides are 1800, 900 and 450 pixels
  p <- ImageArray::ImageArray(list(matrix(0, 1800, 1200), matrix(0, 900, 600),
                                   matrix(0, 450, 300)), axes = c("x", "y"))
  images <- list(moving = p, fixed = img)
  choose <- function(...) suppressMessages(.choose_levels(images, ...))

  expect_equal(choose("sift"), c(moving = 1L, fixed = NA))
  expect_equal(choose("sift", level = 3), c(moving = 3L, fixed = NA))
  expect_equal(choose("superpoint", input_size = 2048), c(moving = 1L, fixed = NA))
  expect_equal(choose("superpoint", input_size = 512), c(moving = 3L, fixed = NA))
  expect_equal(choose("roma"), c(moving = 2L, fixed = NA))     # 900 is closest to 864
  expect_message(.choose_levels(images, "roma"), "level 2 \\(900 x 600 pixels\\) of the moving")
})

test_that("'level' is checked", {
  p <- pyramid(img)
  images <- list(moving = p, fixed = p)
  expect_equal(.choose_levels(images, "sift", level = c(2, 3)), c(moving = 2L, fixed = 3L))
  expect_error(.choose_levels(images, "sift", level = 4), "has only 3 levels")
  for (bad in list(0, 1.5, 1:3, NA, "1")) {
    expect_error(.choose_levels(images, "sift", level = bad), "positive whole number")
  }
  expect_warning(.choose_levels(list(moving = img, fixed = img), "sift", level = 2),
                 "only applies to ImageArray inputs")
  expect_warning(suppressMessages(.choose_levels(images, "roma", level = 2)),
                 "'level' is ignored")
})

test_that("level coordinates map to full resolution with pixel centres at whole numbers", {
  # on the moving level a pixel covers 2 x 2 full-resolution pixels, on the fixed
  # one 4 x 3: the centre of level pixel 0 is at (s - 1) / 2 at full resolution
  A <- rbind(c(0.9, -0.4, 3), c(0.4, 0.9, -1))
  H <- rbind(A, c(1e-3, -2e-3, 1))
  for (tr in list(A, H)) {
    kp1 <- data.frame(x = c(0, 9, 3.5), y = c(0, 4, 7), response = 1, size = 1)
    kp2 <- kp1
    kp2[c("x", "y")] <- transform_points(tr, kp1$x, kp1$y)
    res <- .rescale_transformation_matrix(
      list(transformation = tr, keypoints1 = kp1, keypoints2 = kp2),
      scale_moving = c(x = 2, y = 2), scale_fixed = c(x = 4, y = 3)
    )
    expect_equal(res$keypoints1$x, c(0.5, 18.5, 7.5))
    expect_equal(res$keypoints1$y, c(0.5, 8.5, 14.5))
    expect_equal(res$keypoints1$size, c(2, 2, 2))
    expect_equal(res$keypoints2$x, 4 * kp2$x + 1.5)
    expect_equal(res$keypoints2$y, 3 * kp2$y + 1)
    # the transformation maps the full-resolution keypoints as the level one did
    expect_equal(dim(res$transformation), dim(tr))
    expect_equal(transform_points(res$transformation, res$keypoints1$x, res$keypoints1$y),
                 cbind(res$keypoints2$x, res$keypoints2$y), ignore_attr = TRUE)
  }
  expect_equal(res$transformation[3, 3], 1)
})

test_that("SIFT on lower levels finds the transformation of the full-resolution images", {
  skip_if_torch_unsupported()
  full <- register_quietly(img, ref, detector = "sift")$transformation
  for (level in list(c(2L, 1L), c(2L, 2L))) {
    reg <- register_quietly(pyramid(img), pyramid(ref), detector = "sift", level = level)
    expect_equal(reg$level, c(moving = level[1], fixed = level[2]))
    A <- reg$transformation
    expect_equal(rotation_degrees(A), 30, tolerance = 0.03)
    expect_equal(det(A[, 1:2]), 1, tolerance = 0.03)       # the scale of the levels is undone
    expect_lt(corner_distance(A, full, 360, 240), 2)
    # the keypoints are at full resolution too
    expect_lt(inlier_residual(reg), 1)
  }

  # an ImageArray with an image, and a homography. Fitted on the few matches of
  # level 2, the homography is less sure far from them, at the corners; a wrong
  # scale would put them hundreds of pixels away.
  reg <- register_quietly(pyramid(img), ref, detector = "sift", level = 2,
                          transformation = "homography")
  expect_equal(reg$level, c(moving = 2L, fixed = NA))
  expect_equal(dim(reg$transformation), c(3, 3))
  expect_equal(reg$transformation[3, 3], 1)
  expect_lt(corner_distance(reg$transformation, full, 360, 240), 5)
  expect_lt(inlier_residual(reg), 1)
})

test_that("SuperPoint registers the level closest to input_size", {
  skip_if_torch_unsupported()
  # 1600 x 1600 and 2263 x 2263: with input_size = 1024, level 2 of both is closest
  big <- EBImage::resize(nuclei_image(), w = 1600, h = 1600)
  big_ref <- EBImage::rotate(big, angle = 45)
  reg <- register_quietly(pyramid(big), pyramid(big_ref), detector = "superpoint",
                          input_size = 1024)
  expect_equal(reg$level, c(moving = 2L, fixed = 2L))
  A <- reg$transformation
  expect_equal(rotation_degrees(A), 45, tolerance = 0.03)
  expect_equal(det(A[, 1:2]), 1, tolerance = 0.03)
  # EBImage::rotate() turns the image about (0, 0), then shifts it right by
  # 1600 sin(45 degrees)
  truth <- rbind(c(cos(pi / 4), -sin(pi / 4), 1600 * sin(pi / 4)),
                 c(sin(pi / 4), cos(pi / 4), 0))
  expect_lt(corner_distance(A, truth, 1600, 1600), 5)
})

test_that("the B-spline step uses the ImageArray level closest to bspline_size", {
  skip_if_no_simpleitk()
  p <- pyramid(img)                                  # 360 x 240, 180 x 120, 90 x 60
  level3 <- t(ImageArray::realize(p, level = 3))     # (height x width)
  b <- .bspline_image(p, NULL, NA, size = 100)
  expect_equal(b$full_size, c(360, 240))
  expect_equal(b$image$GetSize(), c(90L, 60L))
  # in full-resolution pixel coordinates: 4 x 4 pixels per pixel, centred
  expect_equal(b$image$GetSpacing(), unname(.level_scale(p, 3)))
  expect_equal(b$image$GetSpacing(), c(4, 4))
  expect_equal(b$image$GetOrigin(), c(1.5, 1.5))
  expect_equal(t(SimpleITK::as.array(b$image)), level3, tolerance = 1e-6, ignore_attr = TRUE)
  # the pixels the coarse step read are used when they are of that level
  reused <- .bspline_image(p, level3 * 0, 3L, size = 100)
  expect_equal(max(SimpleITK::as.array(reused$image)), 0)
  expect_equal(.bspline_image(p, level3 * 0, 2L, size = 100)$image$GetSize(), c(90L, 60L))
  expect_gt(max(SimpleITK::as.array(.bspline_image(p, level3 * 0, 2L, size = 100)$image)), 0)
})

test_that("SIFT on a level and the B-spline step on another align the full-resolution images", {
  skip_if_torch_unsupported()
  skip_if_no_simpleitk()
  # a textured image and a smoothly deformed copy (see test-fine_alignment.R):
  # SIFT registers level 2 (384 x 256), the B-spline step level 3 (192 x 128)
  tex <- EBImage::readImage(system.file("images", "sample.png", package = "EBImage"))
  tex_moving <- EBImage::Image(t(deform_image(t(EBImage::imageData(tex)), amplitude = 10,
                                              period = 400)))
  utils::capture.output(
    expect_message(reg <- register_images(pyramid(tex_moving), pyramid(tex), detector = "sift",
                                          level = 2, fine_alignment = "b-spline",
                                          bspline_size = 200),
                   "on 192 x 128 pixels"))
  expect_equal(reg$level, c(moving = 2L, fixed = 2L))
  expect_equal(as.numeric(reg$bspline_transformation$Size), dim(tex))
  mad <- function(a) mean(abs(EBImage::imageData(a) - EBImage::imageData(tex)))
  coarse <- EBImage::affine(tex_moving, m = t(reg$transformation), output.dim = dim(tex),
                            filter = "bilinear")
  aligned <- bspline(coarse, reg$bspline_transformation, verbose = FALSE)
  expect_lt(mad(aligned), 0.5 * mad(coarse))
})
