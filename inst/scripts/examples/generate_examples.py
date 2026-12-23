# /// script
# requires-python = "==3.13.0"
# dependencies = [
#   "ome-zarr==0.19.0",
#   "scipy==1.18.1",
#   "tifffile==2026.5.15",
#   "imagecodecs==2026.5.10",
#   "pooch==1.9.0"
# ]
# ///
#
# Downloads the IF OME-TIFF image of the 10x Genomics Xenium FFPE Human Breast
# Cancer (Rep1) dataset, rotates it 55 degrees clockwise, and writes both the
# original and the rotated image as OME-Zarr, and zipped OME-Zarr, in this folder.
#
# Usage:
#   uv run inst/scripts/examples/generate_examples.py
import os
import zipfile
from pathlib import Path
import dask.array as da
import pooch
import tifffile
from scipy import ndimage
from ome_zarr import OMEZarrImage, OMEZarrMultiscale

url = "https://cf.10xgenomics.com/samples/xenium/1.0.1/Xenium_FFPE_Human_Breast_Cancer_Rep1"

# 14239 x 9777 pixels, 3 channels, 0.2125 um per pixel, 64 MB
name = "Xenium_FFPE_Human_Breast_Cancer_Rep1_if_image"
known_hash = "sha256:c1937d2b70e51bc1f9b65b71dd5807cffe6f3c3e1948d9c596d18bf420975849"
channel_names = ["CD20", "HER2", "DAPI"]
channel_colors = ["00FF00", "FF0000", "0000FF"]

# clockwise, about the image centre, as EBImage::rotate(angle = 55)
angle = 55

scale_factors = (2, 4, 8, 16)
version = "0.4"

folder = Path(__file__).resolve().parent

# download, unless the file is already there with the same hash
tif_path = pooch.retrieve(
    url=f"{url}/{name}.ome.tif",
    known_hash=known_hash,
    fname=f"{name}.ome.tif",
    path=folder
)

# read image, as c, y, x
with tifffile.TiffFile(tif_path) as tif:
    data = tif.series[0].asarray()
    pixels = tifffile.xml2dict(tif.ome_metadata)["OME"]["Image"]["Pixels"]

# rotate image, enlarging it to keep all of it, with bilinear interpolation
rotated = ndimage.rotate(data, -angle, axes=(1, 2), reshape=True, order=1, cval=0)

images = {
    name: data,
    f"{name}_rotated": rotated
}

for image_name, image_data in images.items():

    # write image
    image = OMEZarrImage(
        da.from_array(image_data, chunks=(1, 1024, 1024)),
        axes=["c", "y", "x"],
        scale={"c": 1.0, "y": float(pixels["PhysicalSizeY"]), "x": float(pixels["PhysicalSizeX"])},
        axes_units={"y": "micrometer", "x": "micrometer"}
    )

    multiscales = OMEZarrMultiscale(
        image=image,
        scale_factors=scale_factors,
        method="resize",
        channel_names=channel_names,
        channel_colors=channel_colors
    )

    zarr_path = folder / f"{image_name}.ome.zarr"
    multiscales.to_ome_zarr(str(zarr_path), version=version, overwrite=True)
    print(f"Wrote {zarr_path}")

    # zip files (stored, as the zarr chunks are compressed already)
    zip_path = folder / f"{image_name}.ome.zarr.zip"
    with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_STORED) as z:
        for root, dirs, files in os.walk(zarr_path):
            dirs.sort()
            files.sort()
            for file in files:
                full_path = os.path.join(root, file)
                rel_path = os.path.relpath(full_path, zarr_path)
                z.write(full_path, arcname=rel_path)
    print(f"Wrote {zip_path}")
