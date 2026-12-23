# Model export scripts

This folder holds the Python scripts that generate the `.pt` model files used by the package. 
A `.pt` file here is a TorchScript model: a PyTorch network (architecture + weights) saved as a single 
self-contained file, so it can be loaded and run from C++/R (libtorch).

Each folder is associated with another landmark detection models whose 
script declares its own dependencies (and Python 3.13.0), so you need to 
install `uv` to run these scripts.

Please visit https://docs.astral.sh/uv/getting-started/installation/ for more information

Here is an example for the SuperPoint model.

```
# run
uv run SuperPoint/superpoint.py
```

For the RoMa model, give a pair of images (paths to any two images, e.g. a
moving and a fixed image), and optionally more pairs. The first pair is used
for tracing the model, and the traced model is checked against RoMa on every
pair. The model is saved as `roma_outdoor_traced_cpu.pt` in the folder the
script is run from.

```
# run
uv run RoMa/Trace_RoMa.py imgA.png imgB.png [valA.png valB.png]
```

# Example images

`examples/generate_examples.py` downloads the immunofluorescence (IF) image of
the 10x Genomics Xenium FFPE Human Breast Cancer (Rep1) dataset, rotates it
55 degrees clockwise, and writes the original and the rotated image as OME-Zarr
and as zipped OME-Zarr, in the `examples` folder. These are the images used in
`vignette("omezarr")`, available on Zenodo
([doi:10.5281/zenodo.25394310](https://doi.org/10.5281/zenodo.25394310)). Git
ignores the downloaded and generated files.

```
# run
uv run examples/generate_examples.py
```
