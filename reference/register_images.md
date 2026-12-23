# Register two images

Detects keypoints with SIFT, SuperPoint or RoMa methods. SIFT and
SuperPoint keypoints are matched with the FLANN method. An optional
refinement of alignment can be performed using a non-rigid B-spline
registration (see `fine_alignment`).

## Usage

``` r
register_images(
  moving,
  fixed,
  detector = c("sift", "superpoint", "roma"),
  transformation = c("affine", "homography"),
  fine_alignment = c("none", "b-spline"),
  max_keypoints = 20000,
  input_size = 2048,
  bspline_size = 2048,
  level = NULL,
  model_path = NULL,
  device = "cpu",
  verbose = FALSE
)
```

## Arguments

- moving, fixed:

  The images: EBImage `Image` objects, (height x width) matrices, paths
  to tif or png files, or `ImageArray` objects (pyramidal images, see
  the section on them below).

- detector:

  Keypoint detector: `"sift"`, `"superpoint"` or `"roma"`.

- transformation:

  Coarse transformation estimated from the matches: `"affine"` or
  `"homography"`. A `"homography"` cannot be combined with
  `fine_alignment = "b-spline"`.

- fine_alignment:

  Fine alignment after the coarse transformation: `"none"` (default) or
  `"b-spline"`, a non-rigid B-spline registration of the coarse-aligned
  `moving` image to `fixed` with Elastix (multi-resolution, mutual
  information). Needs the 'SimpleITK' package, see Details.

- max_keypoints:

  the number of keypoints for SIFT

- input_size:

  SuperPoint only: images whose longer side is larger than this are
  shrunk to it before detection (default 2048). Ignored, with a warning,
  for the other detectors.

- level:

  The level of `ImageArray` inputs to register, one number for both
  images or two, `c(moving, fixed)`. Defaults to 1, the full resolution.
  The `level` argument is used for SIFT only, and ignored for other
  methods.

- model_path:

  the path to the scripted model, if not provided, the default model
  will be used.

- device:

  device

- verbose:

  verbose

- B-spline:

  only: the size, in pixels of their longer side, of the images the
  B-spline transformation is fitted on (default 2048).

## Value

A list with the transformations

## Details

`fine_alignment = "b-spline"` uses the 'SimpleITK' package (\>= 2.5.7,
which includes Elastix). It is not on CRAN; install it from R-universe
with

    install.packages("SimpleITK.foyer",
                     repos = "https://simpleitk.r-universe.dev", type = "source")
    SimpleITK.foyer::install_simpleitk()

## ImageArray inputs

An `ImageArray` (from the Bioconductor package 'ImageArray') holds an
image at several resolutions, its levels. Only one level of each image
is loaded into memory and registered: for SIFT the one given by `level`;
for SuperPoint and RoMa the one whose longer side is closest, on a log
scale, to the size the detector shrinks images to (`input_size` for
SuperPoint, 864 pixels for RoMa).

If the 'Rcppz5' package was installed before Rmonia (it is used when
Rmonia is built), a level stored in a local zarr store (e.g. written by
`ImageArray::writeImageArray(format = "zarr")`) is read in C++ rather
than in R. Levels with delayed operations on top (e.g. after
[`ImageArray::crop()`](https://rdrr.io/pkg/ImageArray/man/ImageArray-methods.html)),
in memory or in HDF5 are read in R. Set `options(Rmonia.rcppz5 = FALSE)`
to read zarr levels in R as well.
