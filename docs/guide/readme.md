# README

Lumen is a workspace for spatial omics in the browser. It takes a section from quality control to spatial statistics, cell signaling, comparison of samples and 3D, with linked views that you can turn, select and export.

**Research use only. Not for clinical use.** Do not use Lumen for diagnosis, treatment or any other decision about a patient.

**Everything runs on your own device.** Your files are not uploaded. See [where your data stay](privacy.md).

![The workspace with the human lymph node: tissue, embedding and genes show the same cells.](img/views-1.webp)

## Start

1. Open [lumen-omics.github.io](https://lumen-omics.github.io). Choose an example, or press “Open your data”. Lumen reads .h5ad, 10x .h5 from Visium and Xenium, .csv and its own .lum files. Examples can be downloaded as sample files. See [your own data](own-data.md).
2. Run a step in the Analysis panel. Each step has a “How it works” link to its page here.
3. Draw around cells in any view. Every other view shows the same cells.
4. Save figures as SVG or PNG, tables as CSV, and the whole session as a Python script. See [export figures](figures.md).

## What it can do

There are {{count}} analyses. Each name opens a page with pictures, settings, how to read the result and when not to trust it.

{{functions}}

## Worked examples

Each page can replay its example on your device.

{{uses}}

## Example data

Twelve datasets from ten technologies are included, and one simulated tissue with a known answer.

{{examples}}

## Results from other packages

Lumen reads groupings and scores that Scanpy, Squidpy, CellCharter, BANKSY and others leave in an .h5ad file, and shows them with its own. See [other packages](other-packages.md).

## How it is built

The numerical methods are written once in Blood and compiled to WebAssembly for the browser and to a native library for Python. WebGPU draws the cells. Where WebGPU is missing, WebGL 2 does.

For five methods, with equal results, the Blood code ran 1.1 to 3.3 times faster in the browser than plain JavaScript, and up to 6.5 times in a permutation test. Against C from the same compiler it was equal to about 30% slower. The Speed page measures this on your own device.

## How it was checked

| Part | Checked against | Result |
|---|---|---|
| Moran’s I, twelve datasets | Scanpy and SciPy | Differences below 0.00000002 |
| Tests between conditions | edgeR, limma, speckle | Same values, six mouse brains |
| Change in two places | edgeR and limma in R | Same values, twelve mouse brains |
| Pathways and factors | decoupler 2.3.1 | Largest difference 0.0003 |
| Cell type models | CellTypist | Same labels |

Some parts are slower than the original. Aligning six brains takes 8.6 s, where harmonypy takes 0.3 s. Scoring 486 transcription factors takes 1.5 s, where decoupler takes 0.7 s.

Lumen was run in Chromium 159, Firefox 162 and WebKit 26, the engine of Safari, on Linux. It has not been tested in Safari itself yet.

## Use it on a server or cluster

A container for Docker or Apptainer holds the app, its examples and the Python package. See [run Lumen on a server or cluster](server.md).

## Use it in Python

```
pip install .
```

Run this in the source folder. The package works on AnnData objects. See [use Lumen in Python](python.md).

## Licenses

Models, gene lists and example data keep their own licenses. See [licenses and credits](licenses.md).
