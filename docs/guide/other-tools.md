# Lumen and other tools

Lumen computes an analysis from your counts on your own device and shows each step in linked views. Other tools do other jobs better.

| You want to | Use |
|---|---|
| Analyze your own section or samples without installing anything | Lumen |
| Run the same analysis on many sections, or inside a closed network | Lumen in a [container](server.md) |
| Show finished results to others on a website | [Vitessce](https://vitessce.io) |
| Look at very large microscopy images with many channels | [Vitessce](https://vitessce.io) or [TissUUmaps](https://tissuumaps.github.io) |
| Analyze single cells without positions in the browser | [kana](https://github.com/kanaverse/kana), which also runs on your device |
| Write your own methods | [Scanpy](https://scanpy.readthedocs.io) and [Squidpy](https://squidpy.readthedocs.io) in Python, or Seurat and Giotto in R |
| Segment cells from images | Cellpose, StarDist or Baysor. Then open their result in Lumen |

## Work with them together

Lumen opens .h5ad files and keeps the groupings that other packages left in them. Its own steps can be saved as a Python script. See [other packages](other-packages.md).

## What Lumen cannot do yet

- It does not separate the cell types inside one Visium spot (deconvolution).
- It reads tissue pictures up to the size that Space Ranger writes, not the full microscope image.
- It does not find cell borders.
- Files have to fit in the memory of your browser tab. The largest section tested has 512,848 bins.
