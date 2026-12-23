# B-spline fine alignment of large images

This document describes how
`register_images(fine_alignment = "b-spline")` fits its B-spline
transformation, and why the transformation applies to the
full-resolution images even when it was fitted on smaller copies of
them. No code in it is run when the package is built.

## The two steps

[`register_images()`](https://biocfm.github.io/img.matching/reference/register_images.md)
aligns a `moving` image to a `fixed` one in two steps:

1.  **Coarse:** keypoints are detected (SIFT, SuperPoint or RoMa) and
    matched, and an affine transformation is estimated from the matches:
    `reg$transformation`, a 2 x 3 matrix.
2.  **Fine (optional):** after the coarse transformation, a non-rigid
    B-spline transformation is fitted with Elastix, through SimpleITK:
    `reg$bspline_transformation`, an Elastix parameter map stored as a
    list.

Both apply to the full-resolution images, in this order:

``` r

reg <- register_images(moving, fixed, detector = "sift",
                       fine_alignment = "b-spline")
coarse  <- EBImage::affine(moving, m = t(reg$transformation),
                           output.dim = dim(fixed)[1:2], filter = "bilinear")
aligned <- bspline(coarse, reg$bspline_transformation)
```

## Pixel coordinates

Both transformations map (x = column, y = row) coordinates of the
full-resolution moving image to those of the fixed one. Where a pixel
sits depends on the convention:

| Convention | Centre of pixel *i* (1-based) | Used by |
|----|----|----|
| Pixel centres at whole numbers | *i* − 1 | OpenCV, ITK/Elastix, `reg$keypoints1/2` |
| Pixel centres at half numbers | *i* − 0.5 | [`EBImage::affine()`](https://rdrr.io/pkg/EBImage/man/spatial.html), `reg$transformation` |
| Pixel centres at whole numbers, from 1 | *i* | [`plot()`](https://rdrr.io/r/graphics/plot.default.html) of an EBImage `Image` |

OpenCV estimates the coarse matrix with pixel centres at whole numbers.
[`register_images()`](https://biocfm.github.io/img.matching/reference/register_images.md)
returns it in the convention of
[`EBImage::affine()`](https://rdrr.io/pkg/EBImage/man/spatial.html)
instead, since that is the function it is applied with. The linear part
*M* stays the same, and the translation *t* becomes *t* − (*M* − *I*)
(0.5, 0.5).
[`EBImage::affine()`](https://rdrr.io/pkg/EBImage/man/spatial.html) then
moves every pixel to where OpenCV’s matrix sends it. Applied as is,
OpenCV’s matrix would be off by (*M* − *I*) (0.5, 0.5), about 0.37
pixels for a rotation by 30°.

The keypoints are kept in OpenCV’s coordinates. Add 0.5 to map them with
`reg$transformation`, and 1 to draw them on an image shown with
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

The B-spline transformation uses ITK’s convention: the full-resolution
images have spacing 1 and origin 0, so pixel centres are at whole
numbers.
[`bspline()`](https://biocfm.github.io/img.matching/reference/bspline.md)
sets this up itself. To use the parameter map in another Elastix/ITK
tool, give it images with spacing 1 and origin 0.

## Why the B-spline is fitted on smaller images

Elastix holds the images it registers in memory as 32-bit floats,
together with its own multi-resolution pyramid of them. For a
whole-slide image of tens of thousands of pixels a side, that is many
gigabytes. So the B-spline is fitted on smaller copies of the images,
and the result is used at full resolution.

Other registration tools do the same:

| Tool | Size of the non-rigid step | Back to full resolution |
|----|----|----|
| VALIS | `max_non_rigid_registration_dim_px`, longest side (default 2048) | upsamples the displacement field and scales its vectors |
| DeeperHistReg | `initial_resolution`, shorter side (default 2048) | upsamples the displacement field |
| wsireg | `downsampling`, a whole factor | none needed: Elastix works in physical units (µm) |
| Rmonia | `bspline_size`, longest side (default 2048) | none needed: Elastix works in full-resolution pixel units |

Upsampling a displacement field is an approximation, and a
full-resolution field takes 8 bytes per pixel. Rmonia takes wsireg’s
approach instead, with full-resolution pixels as the physical unit.

## The size the B-spline is fitted on: `bspline_size`

`bspline_size` (default 2048) is the longest side, in pixels, the images
are shrunk to. The moving and fixed images are shrunk separately:

- **`ImageArray` inputs** (pyramidal images): the level whose longest
  side is closest to `bspline_size` on a log scale, the same rule
  SuperPoint uses for `input_size`. Only that level is read, in R.
- **Other inputs** (EBImage `Image`, matrix, tif or png file): the image
  is shrunk by the whole factor *k* that brings its longest side closest
  to `bspline_size` on a log scale.
  [`SimpleITK::BinShrink()`](https://rdrr.io/pkg/SimpleITK/man/BinShrink.html)
  averages *k* x *k* pixels into one. Images are never enlarged.

| Input | Fitted on |
|----|----|
| 1500 x 1000 image | 1500 x 1000 (not shrunk) |
| 3000 x 2000 image | 1500 x 1000 (*k* = 2) |
| 10000 x 7500 image | 2000 x 1500 (*k* = 5) |
| 40000 x 30000 image | 2000 x 1500 (*k* = 20) |
| `ImageArray`, longest sides 40000, 20000, …, 2500, 1250 | the 2500 level |

The size used is reported:
`Running B-spline fine alignment with SimpleITK (Elastix) on 2000 x 1500 pixels ...`.

## How the fit lands in full-resolution coordinates

There is no rescaling step after the fit. The smaller images are placed
in full-resolution coordinates before Elastix sees them, so it fits the
transformation of the full-resolution images directly.

**1. The shrunk images carry their scale.** An ITK image puts pixel *j*
at `origin + spacing * j`. A copy shrunk by *s* gets spacing *s* and
origin (*s* − 1) / 2. Its pixel *j* then sits at *s j* + (*s* − 1) / 2,
the centre of the *s* x *s* block of full-resolution pixels it covers:

    full-resolution pixel centres:   0    1    2    3    4    5
    pixel centres shrunk by s = 2:     0.5       2.5       4.5

`BinShrink()` sets this spacing and origin itself. For `ImageArray`
levels it is set from the scales of the levels. *s* can differ between x
and y, and between the moving and fixed images.

**2. The coarse warp is done in those coordinates.** Both images are
converted to gray in SimpleITK (0.299 R + 0.587 G + 0.114 B, the weights
OpenCV uses for the coarse step). The moving image is then warped onto
the shrunk fixed image’s grid with
[`SimpleITK::Resample()`](https://rdrr.io/pkg/SimpleITK/man/Resample.html)
and the coarse transformation. This is the warp
[`EBImage::affine()`](https://rdrr.io/pkg/EBImage/man/spatial.html)
applies at full resolution, sampled on the shrunk grid, so the B-spline
is fitted on the same coarse alignment that users apply.

**3. Elastix fits in full-resolution pixels.** The B-spline
transformation is

*T*(*x*) = *x* + Σ*ₖ* *cₖ* β((*x* − *gₖ*) / *h*)

over positions *x*. The control-point positions *gₖ* (`GridOrigin`),
their spacing *h* (`GridSpacing`) and the displacements *cₖ*
(`TransformParameters`) all come out in full-resolution pixels. The
control points are 100 full-resolution pixels apart
(`FinalGridSpacingInPhysicalUnits` in `inst/extdata/bspline_map.txt`),
whatever the size it is fitted on.

**4. Only the output grid is changed.** The parameter map also says on
which grid Transformix produces its output image (`Size`, `Spacing`,
`Origin`). After the fit, that is still the shrunk fixed image’s grid.
[`register_images()`](https://biocfm.github.io/img.matching/reference/register_images.md)
replaces it with the full-resolution fixed image’s: its size, spacing 1,
origin 0. `GridOrigin`, `GridSpacing` and `TransformParameters` are not
touched.
[`bspline()`](https://biocfm.github.io/img.matching/reference/bspline.md)
evaluates the same *T*(*x*) at every full-resolution pixel.

When an image is not a multiple of *k* pixels, `BinShrink()` drops the
last incomplete row and column of bins. The control-point grid reaches
beyond the image on every side, so the transformation still covers those
pixels, smoothly.

For comparison: if Elastix had fitted in pixels of the shrunk image, the
transformation would be brought back to full resolution with
`GridSpacing` x *s*, `GridOrigin` x *s* + (*s* − 1) / 2 and
`TransformParameters` x *s* (per axis). That is equivalent in theory,
but in tests the fit on small images failed or diverged far more often:
Elastix’s step sizes then suit the shrunk pixels, which makes them
relatively large.

## What to expect

- **Not the same transformation as a fit at full size.** A shrunk image
  is a different input, so Elastix ends up somewhere else. Elastix does
  not reproduce itself on tiny input changes either: changing the input
  by 1e-7 moved control points by up to 2 pixels. What can be compared
  is how well the results align the images. On EBImage’s sample image
  (768 x 512), smoothly deformed, the mean absolute difference to the
  fixed image was:

  | Fitted on             | Mean absolute difference |
  |-----------------------|--------------------------|
  | not aligned           | 0.053                    |
  | 768 x 512 (full size) | 0.0094                   |
  | 384 x 256 (*k* = 2)   | 0.0092                   |
  | 192 x 128 (*k* = 4)   | 0.0094                   |
  | 96 x 64 (*k* = 8)     | 0.0105                   |

  How this changes with `bspline_size` on large images remains to be
  benchmarked.

- **Control points are 100 full-resolution pixels apart at every size.**
  With large shrink factors they are only a few shrunk pixels apart: 5
  pixels for *k* = 20. That is finer than the shrunk image can support,
  and it makes many parameters to fit.

- **Run time.** Elastix draws a fixed number of samples (50000) at each
  iteration, so in tests on small images fitting took about the same
  time at every size. A smaller `bspline_size` mostly saves memory, and
  the time spent reading and preparing the images.

- **Stability.** With the current Elastix settings, some random seeds
  make the fit diverge, at full size as well as on shrunk images,
  especially on sparse images such as fluorescent nuclei. Check the
  result, e.g. against the coarse alignment alone.

## For developers

| Where | What |
|----|----|
| [`register_images()`](https://biocfm.github.io/img.matching/reference/register_images.md), `R/register_images.R` | `bspline_size`; the coarse matrix to EBImage’s convention (`.shift_pixel_centres()`) |
| `.bspline_registration()`, `R/fine_alignment.R` | the B-spline step: images, coarse warp, Elastix, output grid |
| `.bspline_image()`, `.closest_factor()`, `R/fine_alignment.R` | the gray images at about `bspline_size`, with spacing and origin |
| `.coarse_itk_transform()`, `R/fine_alignment.R` | the returned coarse matrix as an ITK transform for `Resample()` |
| `.bspline_alignment()`, [`bspline()`](https://biocfm.github.io/img.matching/reference/bspline.md), `R/fine_alignment.R` | the Elastix fit, and applying it with Transformix |
| `.closest_level()`, `.level_scale()`, `R/imagearray.R` | `ImageArray` levels and their scales |
| `inst/extdata/bspline_map.txt` | the Elastix parameters |

The tests in `tests/testthat/test-fine_alignment.R` check these claims:
the coarse warp matches
[`EBImage::affine()`](https://rdrr.io/pkg/EBImage/man/spatial.html), the
shrunk images’ spacing and origin, and that the transformation gives the
same displacements on the full-resolution grid and on a coarser one.
