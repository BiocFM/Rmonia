# Shared fixtures: the bundled nuclei image, and a copy rotated by 45 degrees.
nuclei_path <- function() {
  system.file("extdata", "nuclei.tif", package = "Rmonia")
}

nuclei_image <- function() {
  EBImage::readImage(nuclei_path())
}

# Rotation angle (degrees) encoded in the linear part of a 2x3 transformation.
rotation_degrees <- function(A) {
  atan2(A[2, 1], A[1, 1]) * 180 / pi
}

# Smooth non-rigid deformation of a matrix image, which no affine transformation
# undoes: output pixel (r, c) is the input, bilinearly sampled, at
# (r + amplitude * sin(2 pi c / period), c + amplitude * sin(2 pi r / period)).
deform_image <- function(m, amplitude = 8, period = 500) {
  nr <- nrow(m); nc <- ncol(m)
  rr <- as.vector(row(m)); cc <- as.vector(col(m))
  sr <- pmin(pmax(rr + amplitude * sin(2 * pi * cc / period), 1), nr)
  sc <- pmin(pmax(cc + amplitude * sin(2 * pi * rr / period), 1), nc)
  r0 <- floor(sr); c0 <- floor(sc)
  r1 <- pmin(r0 + 1, nr); c1 <- pmin(c0 + 1, nc)
  fr <- sr - r0; fc <- sc - c0
  matrix((1 - fr) * (1 - fc) * m[cbind(r0, c0)] + (1 - fr) * fc * m[cbind(r0, c1)] +
           fr * (1 - fc) * m[cbind(r1, c0)] + fr * fc * m[cbind(r1, c1)], nr, nc)
}
