# Rmonia

## Introduction

``` r

library(Rmonia)
#> LibTorch is not installed: run torch::install_torch()
library(EBImage)
```

``` r

# image
moving <- EBImage::readImage(
  system.file("extdata", "nuclei.tif", package = "Rmonia") 
)

# create fixed image
fixed <- EBImage::rotate(moving, angle = 45)
```

## SuperPoint

``` r

reg <- register_images(fixed = fixed, 
                       moving = moving,
                       detector = "sift",
                       device = "cpu")
```

Aligning images with `EBImage`.

``` r

img_reg <- EBImage::affine(x = moving,
                           m = t(reg$transformation),
                           output.dim = dim(fixed)[1:2],
                           filter = "bilinear")
plot(img_reg)
```

Using other devices.

``` r

reg <- register_images(fixed = fixed, 
                       moving = moving,
                       detector = "superpoint",
                       device = "mps")
```

## RoMa

``` r

reg <- register_images(fixed = fixed,
                       moving = moving,
                       detector = "roma",
                       device = "cpu")
```

## ImageArray inputs

Pyramidal images from the
[ImageArray](https://bioconductor.org/packages/ImageArray) package can
be registered at one of their lower-resolution levels, chosen with
`level` for SIFT (SuperPoint and RoMa choose it themselves). The
transformation is returned in the pixel coordinates of the
full-resolution images. Install ImageArray from Bioconductor with:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("ImageArray")
```

``` r

library(ImageArray)

# pyramids of 3 levels, each half the size of the previous one
moving_pyr <- ImageArray(moving, n.levels = 3)
fixed_pyr <- ImageArray(fixed, n.levels = 3)

# register level 2 of both images
reg <- register_images(fixed = fixed_pyr,
                       moving = moving_pyr,
                       detector = "sift",
                       level = 2)

# the transformation applies to the full-resolution images
img_reg <- ImageArray::affine(x = moving_pyr,
                              m = t(reg$transformation),
                              output.dim = dim(fixed)[1:2],
                              filter = "bilinear")
plot(as.raster(img_reg))
```

For large images stored as OME-Zarr, see
[`vignette("omezarr")`](https://biocfm.github.io/img.matching/articles/omezarr.md).

## B-spline fine alignment

The coarse (affine) alignment can be refined with a non-rigid B-spline
registration, run with Elastix through the
[SimpleITK](https://simpleitk.org) package. Since SimpleITK is not on
CRAN; install it from R-universe with:

``` r

install.packages("SimpleITK.foyer",
                 repos = "https://simpleitk.r-universe.dev", type = "source")
SimpleITK.foyer::install_simpleitk()
```

``` r

reg <- register_images(fixed = fixed,
                       moving = moving,
                       detector = "sift",
                       fine_alignment = "b-spline")
```

Apply affine transformation with `EBImage` followed by an b-spline
transformation.

``` r

img_affine <- EBImage::affine(x = moving,
                              m = t(reg$transformation),
                              output.dim = dim(fixed)[1:2],
                              filter = "bilinear")
img_bspline <- bspline(img_affine, reg$bspline_transformation, verbose = TRUE)

# visualize
layout(matrix(1:2, nrow = 1))
plot(img_affine)
plot(img_bspline)
```
