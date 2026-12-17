# img.matching

`img.matching` registers pairs of images in R. It estimates the
geometric transformation that aligns a *moving* image to a *fixed* one,
in two steps:

1.  **Coarse alignment:** keypoints are matched with classical SIFT
    ([OpenCV](https://opencv.org)), learned
    [SuperPoint](https://arxiv.org/abs/1712.07629) features, or the
    dense [RoMa](https://arxiv.org/abs/2305.15404) matcher, and an
    affine transformation or homography is estimated from the matches.
    The deep learning models run on LibTorch through the
    [torch](https://torch.mlverse.org) package.

| `detector`     | Method                         | `device`                   |
|----------------|--------------------------------|----------------------------|
| `"sift"`       | Classical keypoints (OpenCV)   | `"cpu"`                    |
| `"superpoint"` | Learned keypoints, descriptors | `"cpu"`, `"cuda"`, `"mps"` |
| `"roma"`       | Dense deep learning matcher    | `"cpu"`                    |

2.  **Fine alignment (optional):** a non-rigid B-spline registration
    with [Elastix](https://elastix.dev) through
    [SimpleITK](https://simpleitk.org).

## Installation

``` r

# install.packages("remotes")
remotes::install_github("BiocFM/img.matching")

# LibTorch is needed by the deep learning detectors
torch::install_torch()
```

B-spline fine alignment additionally needs SimpleITK, available from
R-universe:

``` r

install.packages("SimpleITK.foyer",
                 repos = "https://simpleitk.r-universe.dev", type = "source")
SimpleITK.foyer::install_simpleitk()
```

## Usage

``` r

library(img.matching)
library(EBImage)
```

`moving` and `fixed` can be EBImage `Image` objects, (height x width)
matrices, paths to tif or png files, or pyramidal
[ImageArray](https://bioconductor.org/packages/ImageArray) objects.

``` r

moving <- readImage(system.file("extdata", "nuclei.tif", package = "img.matching"))
fixed <- rotate(moving, angle = 45)
```

``` r

reg <- register_images(moving = moving,
                       fixed = fixed,
                       detector = "superpoint",
                       device = "cpu") # or "cuda" / "mps"
#> Using default SuperPoint model from 'biocfm/img.matching' at HuggingFace!
#> 
#> ===== SuperPoint =====
#> n_keypoints1 n_keypoints2    n_matches    n_inliers inlier_ratio  runtime_sec 
#>  739.0000000  752.0000000   99.0000000   81.0000000    0.8181818    1.1633872 
#> 
#>  ===== Transformation =====
#> Transformation:
#>           [,1]       [,2]        [,3]
#> [1,] 0.7080256 -0.7052984 281.6709540
#> [2,] 0.7073013  0.7052609   0.5570761
```

`reg$transformation` is the estimated affine matrix. Apply it with
`EBImage` (left to right: moving, fixed and aligned image):

``` r

aligned <- affine(x = moving,
                  m = t(reg$transformation),
                  output.dim = dim(fixed)[1:2],
                  filter = "bilinear")

layout(matrix(1:3, nrow = 1))
plot(moving)
plot(fixed)
plot(aligned)
```

![](reference/figures/README-align-1.png)

To refine the result with a B-spline registration, set
`fine_alignment = "b-spline"` and apply the returned parameters with
[`bspline()`](https://biocfm.github.io/img.matching/reference/bspline.md):

``` r

reg <- register_images(moving = moving, fixed = fixed,
                       detector = "sift", fine_alignment = "b-spline")

aligned <- affine(moving, m = t(reg$transformation),
                  output.dim = dim(fixed)[1:2], filter = "bilinear")
refined <- bspline(aligned, reg$bspline_transformation)
```

See
[`vignette("imgmatching")`](https://biocfm.github.io/img.matching/articles/imgmatching.md)
for more details.
