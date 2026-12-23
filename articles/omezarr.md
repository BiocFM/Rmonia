# Aligning OME-Zarr images

## Introduction

This vignette aligns two large images stored as OME-Zarr, an
immunofluorescence image and a rotated copy of it, read as
[ImageArray](https://bioconductor.org/packages/ImageArray) objects.
Install ImageArray, and
[BiocFileCache](https://bioconductor.org/packages/BiocFileCache) to
download the images, from Bioconductor with:

``` r

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("ImageArray", "BiocFileCache"))
```

``` r

library(Rmonia)
library(ImageArray)
```

## ImageArray

[ImageArray](https://bioconductor.org/packages/ImageArray) provides
on-disk and in-memory image arrays, specifically for pyramidal images
stored in HDF5, Zarr and life sciences image file formats (OME
Bio-Formats). An ImageArray object holds the levels of a pyramid, the
image at several resolutions, each level a lazy array: operations such
as cropping or an affine transformation are not computed when they are
called, and pixels are read from disk only when they are needed, for
example to plot a crop of the image.

Pyramidal images from ImageArray can be registered at one of their
lower-resolution levels, chosen with `level` for SIFT (SuperPoint and
RoMa choose it themselves). The transformation is returned in the pixel
coordinates of the full-resolution images. See
[`vignette("Rmonia")`](https://biocfm.github.io/img.matching/articles/Rmonia.md)
for a small example.

## OME-Zarr

OME-Zarr is the file format for bioimaging data developed by the [Open
Microscopy Environment](https://www.openmicroscopy.org/) (OME), as an
implementation of its next-generation file format (NGFF) specification
([Moore et al. 2021](#references); [Moore et al. 2023](#references)). It
stores images in [Zarr](https://zarr.dev/), a format for large
n-dimensional arrays split into compressed chunks, each chunk in a file
of its own, so that a region of an image can be read without reading the
rest. An OME-Zarr image is a folder that holds the image at several
resolutions, a pyramid: each level is a Zarr array, here half the size
of the previous one.

ImageArray reads each level as a lazy array, so only the levels and the
chunks that an operation needs are read from disk. As an OME-Zarr image
is a folder of many files, the example images are shared as zip files.
See the [OME-NGFF specification](https://ngff.openmicroscopy.org/),
version [0.4](https://ngff.openmicroscopy.org/0.4/) for the images here,
for details.

## Example images

The immunofluorescence (IF) image of the 10x Genomics Xenium FFPE Human
Breast Cancer (Rep1) dataset ([Janesick et al. 2023](#references)), and
a copy of it rotated 55 degrees clockwise, are available on Zenodo
([doi:10.5281/zenodo.25394310](https://doi.org/10.5281/zenodo.25394310))
as zipped OME-Zarr pyramids of 5 levels.

### Download with BiocFileCache

We first download the OME-Zarr version of the IF image (and the rotated
image) from the Zenodo store
[here](https://zenodo.org/records/25394310). The files are zipped so we
download and unzip them in a temporary folder.

``` r

library(BiocFileCache)

base_url <- "https://zenodo.org/records/25394310/files"

files <- c(original = "Xenium_FFPE_Human_Breast_Cancer_Rep1_if_image.ome.zarr.zip",
           rotated = "Xenium_FFPE_Human_Breast_Cancer_Rep1_if_image_rotated.ome.zarr.zip")

bfc <- BiocFileCache(ask = FALSE)

get_omezarr <- function(file) {
  zip_path <- bfcrpath(bfc, paste(base_url, file, sep = "/"))
  zarr_path <- sub("\\.zip$", "", zip_path)
  if (!dir.exists(zarr_path))
    utils::unzip(zip_path, exdir = zarr_path)
  zarr_path
}

zarr_paths <- vapply(files, get_omezarr, character(1))
```

### Read OME-Zarr images as ImageArray objects

Each level of an OME-Zarr pyramid is a zarr array, listed in the
`multiscales` attributes of the image together with its axes.

``` r

read_omezarr <- function(zarr_path) {
  ms <- Rarr::read_zarr_attributes(zarr_path)$multiscales[[1]]
  levels <- lapply(ms$datasets, function(d)
    ZarrArray::ZarrArray(file.path(zarr_path, d$path)))
  ImageArray(levels, axes = vapply(ms$axes, `[[`, character(1), "name"))
}

# original image
original <- read_omezarr(zarr_paths[["original"]])
original

# rotated image
rotated <- read_omezarr(zarr_paths[["rotated"]])
rotated

# the DAPI channel of both images
original_dapi <- crop(original, index = list(c = 3))
rotated_dapi <- crop(rotated, index = list(c = 3))
```

## Align the images

The transformation maps the full-resolution original image onto the
full-resolution rotated image. ImageArray applies it lazily, so a crop
of the warped image can be shown without warping the whole image.

``` r

reg <- register_images(fixed = rotated_dapi,
                       moving = original_dapi,
                       detector = "roma")

# a 55 degree clockwise rotation
reg$transformation
atan2(reg$transformation[2, 1], reg$transformation[1, 1]) * 180 / pi

# warp the original image onto the rotated one, lazily; output.dim is the
# width and height of the full-resolution rotated image
original_reg <- ImageArray::affine(x = original_dapi,
                                   m = t(reg$transformation),
                                   output.dim = dim(rotated_dapi)[3:2],
                                   filter = "bilinear")

# a crop of 4000 x 4000 full-resolution pixels of both images, brightened
idx <- list(x = 6001:10000, y = 6501:10500)
layout(matrix(1:2, nrow = 1))
plot(as.raster(modulate(crop(original_reg, index = idx), brightness = 300),
               max.pixel.size = 1000))
plot(as.raster(modulate(crop(rotated_dapi, index = idx), brightness = 300),
               max.pixel.size = 1000))
```

## B-spline fine alignment

The coarse alignment can be refined with a B-spline transformation,
which needs the SimpleITK package (see
[`vignette("bspline")`](https://biocfm.github.io/img.matching/articles/bspline.md)).

``` r

reg <- register_images(fixed = rotated_dapi,
                       moving = original_dapi,
                       detector = "roma",
                       bspline_size = 6000,
                       fine_alignment = "b-spline")

# the size of the full-resolution rotated image
reg$bspline_transformation$Size
```

## References

Janesick A, Shelansky R, Gottscho AD, et al. High resolution mapping of
the tumor microenvironment using integrated single-cell, spatial and in
situ analysis. *Nature Communications* 14, 8353 (2023).
[doi:10.1038/s41467-023-43458-x](https://doi.org/10.1038/s41467-023-43458-x)

Moore J, Allan C, Besson S, et al. OME-NGFF: a next-generation file
format for expanding bioimaging data-access strategies. *Nature Methods*
18, 1496–1498 (2021).
[doi:10.1038/s41592-021-01326-w](https://doi.org/10.1038/s41592-021-01326-w)

Moore J, Basurto-Lozada D, Besson S, et al. OME-Zarr: a cloud-optimized
bioimaging file format with international community support.
*Histochemistry and Cell Biology* 160, 223–251 (2023).
[doi:10.1007/s00418-023-02209-1](https://doi.org/10.1007/s00418-023-02209-1)
