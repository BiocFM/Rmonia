# img.matching: A deep learning powered image registration tool

Registers pairs of images by estimating the geometric transformation
that aligns them. Correspondences can be found with classical keypoint
matching based on SIFT (Lowe, 2004) implemented through 'OpenCV', with
learned keypoints and descriptors from 'SuperPoint' (DeTone et al.,
2018), or with the dense deep learning matcher 'RoMa' (Edstedt et al.,
2024). The deep learning methods run on 'LibTorch' via the 'torch'
package. Alignments can be refined with non-rigid B-spline registration
using 'Elastix' through 'SimpleITK'. The optional 'SimpleITK' package is
not on CRAN or Bioconductor; it can be installed with
install_simpleitk() from the 'SimpleITK.foyer' package, available at
<https://simpleitk.r-universe.dev>.

## See also

Useful links:

- <https://github.com/BiocFM/img.matching>

- <https://biocfm.github.io/img.matching/>

- Report bugs at <https://github.com/BiocFM/img.matching/issues>

## Author

**Maintainer**: Dominik Sagebiel <domin.sage@gmail.com>

Authors:

- Dominik Sagebiel <domin.sage@gmail.com>

Other contributors:

- Artür Manukyan <artur-man@hotmail.com>
  ([ORCID](https://orcid.org/0000-0002-0441-9517)) \[contributor\]
