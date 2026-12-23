# Rmonia

`Rmonia` registers pairs of images in R: it estimates the affine
transformation (or homography) that aligns a *moving* image to a *fixed*
one from keypoints matched with SIFT ([Lowe
2004](https://doi.org/10.1023/B:VISI.0000029664.99615.94)) through
[OpenCV](https://opencv.org), SuperPoint ([DeTone et
al. 2018](https://doi.org/10.1109/CVPRW.2018.00060)) or RoMa ([Edstedt
et al. 2024](https://doi.org/10.1109/CVPR52733.2024.01871)), the latter
two run on LibTorch through [torch](https://torch.mlverse.org). The
result can be refined with a non-rigid B-spline registration
([Elastix](https://elastix.dev) through
[SimpleITK](https://simpleitk.org)).

| `detector`     | Method                         | `device`                   |
|----------------|--------------------------------|----------------------------|
| `"sift"`       | Classical keypoints (OpenCV)   | `"cpu"`                    |
| `"superpoint"` | Learned keypoints, descriptors | `"cpu"`, `"cuda"`, `"mps"` |
| `"roma"`       | Dense deep learning matcher    | `"cpu"`                    |

`moving` and `fixed` can be EBImage `Image` objects, (height x width)
matrices, paths to tif or png files, or pyramidal
[ImageArray](https://bioconductor.org/packages/ImageArray) objects, in
memory or on disk (HDF5, Zarr, OME-Zarr), registered at one of their
lower-resolution levels. OME-Zarr ([Moore et
al. 2023](https://doi.org/10.1007/s00418-023-02209-1)) implements the
OME next-generation file format, OME-NGFF ([Moore et
al. 2021](https://doi.org/10.1038/s41592-021-01326-w)).

## Installation

``` r

# Rmonia needs the OpenCV system library to build, e.g.
#   macOS: brew install opencv
#   Debian/Ubuntu: sudo apt install libopencv-dev
#   Fedora/RHEL: sudo dnf install opencv-devel
#   Windows: Rtools provides it.
if (!requireNamespace("remotes", quietly = TRUE))
  install.packages("remotes")
remotes::install_github("BiocFM/img.matching")

# LibTorch, for the deep learning detectors (restart R afterwards)
torch::install_torch()

# SimpleITK, for B-spline fine alignment (from R-universe)
if (!requireNamespace("SimpleITK", quietly = TRUE)) {
  install.packages("SimpleITK.foyer",
                   repos = "https://simpleitk.r-universe.dev", type = "source")
  SimpleITK.foyer::install_simpleitk()
}
```

## Usage

``` r

library(Rmonia)
library(EBImage)

# read images
moving <- readImage(system.file("extdata", "nuclei.tif", package = "Rmonia"))
fixed <- rotate(moving, angle = 45)

# coarse-to-fine alignment with:
#   1. affine alignment using SuperPoint landmarks and 
#   2. B-spline alignment
reg <- register_images(moving = moving, fixed = fixed,
                       detector = "superpoint",
                       device = "cpu", # or "cuda" / "mps"
                       fine_alignment = "b-spline")
```

`reg$transformation` is the estimated affine matrix, and
`reg$bspline_transformation` the B-spline transformation that follows
it. Apply them with `affine` function from `EBImage` package, and
[`bspline()`](https://biocfm.github.io/img.matching/reference/bspline.md):

``` r

# coarse affine transformation
aligned <- affine(x = moving, m = t(reg$transformation),
                  output.dim = dim(fixed)[1:2], filter = "bilinear")

# bspline fine transformation
aligned <- bspline(aligned, reg$bspline_transformation, verbose = FALSE)

layout(matrix(1:3, nrow = 1))
plot(moving)
plot(fixed)
plot(aligned)
```

![](reference/figures/README-align-1.png)

See
[`vignette("Rmonia")`](https://biocfm.github.io/img.matching/articles/Rmonia.md)
for more examples,
[`vignette("omezarr")`](https://biocfm.github.io/img.matching/articles/omezarr.md)
for OME-Zarr images and
[`vignette("bspline")`](https://biocfm.github.io/img.matching/articles/bspline.md)
for B-spline fine alignment.
