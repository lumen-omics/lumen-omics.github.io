# Lumen

Lumen is a workspace for spatial omics in the browser. It takes a section from quality control to spatial statistics, cell signaling, comparison of samples and 3D, with linked views that you can turn, select and export.

**Research use only. Not for clinical use.** Do not use Lumen for diagnosis, treatment or any other decision about a patient.

**Everything runs on your own device.** Your files are not uploaded. See [where your data stay](lumen/web/guide/privacy.md).

![The workspace with the human lymph node: tissue, embedding and genes show the same cells.](lumen/web/guide/img/views-1.webp)

## Start

1. Open [lumen-omics.github.io](https://lumen-omics.github.io). Choose an example, or press “Open your data”. Lumen reads .h5ad, 10x .h5 from Visium and Xenium, .csv and its own .lum files. Examples can be downloaded as sample files. See [your own data](lumen/web/guide/own-data.md).
2. Run a step in the Analysis panel. Each step has a “How it works” link to its page here.
3. Draw around cells in any view. Every other view shows the same cells.
4. Save figures as SVG or PNG, tables as CSV, and the whole session as a Python script. See [export figures](lumen/web/guide/figures.md).

## What it can do

There are 30 analyses. Each name opens a page with pictures, settings, how to read the result and when not to trust it.

### Cells

| Analysis | Question | Method |
|---|---|---|
| [Quality control](lumen/web/guide/f-qc.md) | Which cells hold too little signal to trust? | Median absolute deviations |
| [Clusters and layout](lumen/web/guide/f-cells.md) | Which groups of similar cells are there? | PCA, Leiden, UMAP, Harmony |
| [Split a group](lumen/web/guide/f-sub.md) | Does this group have parts? | Leiden |
| [Compare two groupings](lumen/web/guide/f-agree.md) | Do two groupings say the same? | Adjusted Rand index |

![Clusters and layout](lumen/web/guide/img/f-cells-1.webp)
![Quality control](lumen/web/guide/img/f-qc-1.webp)

### Names

| Analysis | Question | Method |
|---|---|---|
| [Marker genes](lumen/web/guide/f-markers.md) | Which genes describe each group? | Wilcoxon test |
| [Name cells by markers](lumen/web/guide/f-annotate.md) | What cell type is each group? | Marker gene lists |
| [Name domains](lumen/web/guide/f-name.md) | Which part of the tissue is each domain? | Cell types and marker genes |
| [Name cells from a reference](lumen/web/guide/f-refer.md) | Which known cell type is closest? | Correlation with a reference |
| [Name cells with CellTypist](lumen/web/guide/f-typist.md) | What would a CellTypist model call these cells? | CellTypist models |
| [Add results from other packages](lumen/web/guide/f-results.md) | Can I see results from another package here? | Any package, .csv or .tsv |

![Marker genes](lumen/web/guide/img/f-markers-1.webp)
![Name domains](lumen/web/guide/img/f-name-1.webp)

### Tissue

| Analysis | Question | Method |
|---|---|---|
| [Spatial graph](lumen/web/guide/f-graph.md) | Which cells are neighbors? | Nearest neighbors, radius or Visium grid |
| [Spatial genes](lumen/web/guide/f-svg.md) | Which genes form a pattern in the tissue? | Moran’s I, Geary’s C |
| [Hot spots](lumen/web/guide/f-hot.md) | Where is this gene high? | Getis-Ord Gi* |
| [Gene gradient](lumen/web/guide/f-field.md) | In which direction does a gene rise? | Local gradient |
| [Neighborhoods](lumen/web/guide/f-near.md) | Which cell groups touch more than chance? | Permutation test |
| [Niches](lumen/web/guide/f-niche.md) | Which zones have a similar mix of cells? | k-means on neighbor shares |
| [Spatial domains](lumen/web/guide/f-domains.md) | Which regions does the tissue have? | Expression with that of neighbors, as in BANKSY |
| [Domains from a foundation model](lumen/web/guide/f-novae.md) | What does a model trained on many tissues see? | Novae, a graph foundation model |
| [Pair correlation](lumen/web/guide/f-pairs.md) | At which distance do groups attract or avoid each other? | Pair correlation function |
| [Pathway and factor activity](lumen/web/guide/f-activity.md) | Which pathways and factors are at work? | PROGENy, CollecTRI |
| [Cell signaling](lumen/web/guide/f-signal.md) | Which cells could be talking to each other? | connectomeDB2020, permutation test |
| [Distance to a group](lumen/web/guide/f-distance.md) | How far is each cell from a group? | Nearest cell of a group |
| [3D surface](lumen/web/guide/f-surface.md) | What shape does a group have in 3D? | Density surface |
| [Co-expression in space](lumen/web/guide/f-coex.md) | Which genes share a pattern? | Lee’s L |

![Hot spots](lumen/web/guide/img/f-hot-p2.webp)
![Spatial domains](lumen/web/guide/img/f-domains-1.webp)

### Differences

| Analysis | Question | Method |
|---|---|---|
| [Group against group](lumen/web/guide/f-between.md) | Which genes differ between two groups? | Wilcoxon test |
| [Expression between conditions](lumen/web/guide/f-bulk.md) | Which genes change between conditions? | Pseudobulk, as in edgeR and limma |
| [Change in two places](lumen/web/guide/f-inter.md) | Does a change differ between two regions or cell groups? | Interaction test, paired by sample |
| [Cell groups between conditions](lumen/web/guide/f-shares.md) | Which cell groups become more or less common? | As in propeller |
| [Map of samples](lumen/web/guide/f-map.md) | Which samples resemble each other? | Principal components of samples |
| [Gene sets](lumen/web/guide/f-sets.md) | Which processes lie behind a gene list? | Camera, Hallmark sets |

![Compare two groups](lumen/web/guide/img/two-groups-1.webp)
![Compare samples](lumen/web/guide/img/samples-1.webp)

## Worked examples

Each page can replay its example on your device.

- [A first look](lumen/web/guide/first-look.md): Open an example and explore linked views.
- [The views](lumen/web/guide/views.md): What each view shows and how they work together.
- [Check quality](lumen/web/guide/quality.md): Find weak cells and see where they lie.
- [Find cell groups](lumen/web/guide/clusters.md): Clusters, a map of cells, and finer parts of one group.
- [Name cell types](lumen/web/guide/name-cells.md): From marker genes, a reference, or a CellTypist model.
- [Name tissue domains](lumen/web/guide/name-domains.md): A suggested name for each region, with its evidence.
- [Find genes with a pattern](lumen/web/guide/spatial-genes.md): Spatial genes, hot spots and gradients.
- [See who is next to whom](lumen/web/guide/neighbors.md): Neighborhoods, distances and niches.
- [Divide tissue into domains](lumen/web/guide/domains.md): Spatial domains and the Novae foundation model.
- [Score pathways and factors](lumen/web/guide/activity.md): Pathway and transcription factor activity in each cell.
- [Look for cell signals](lumen/web/guide/signals.md): Ligands and receptors in neighboring cells.
- [Explore tissue in 3D](lumen/web/guide/three-d.md): Stacked sections, surfaces and depth.
- [Compare two groups of cells](lumen/web/guide/two-groups.md): Genes and gene sets that differ.
- [Compare samples](lumen/web/guide/samples.md): Conditions with animals or patients as replicates.
- [Work with Visium HD](lumen/web/guide/visium-hd.md): Hundreds of thousands of bins and a whole transcriptome.
- [Add results from other packages](lumen/web/guide/other-packages.md): BANKSY, CellCharter, cell2location, CellTypist and more.

## Example data

Twelve datasets from ten technologies are included, and one simulated tissue with a known answer.

| Data | Technology | Size |
|---|---|---|
| Human lymph node | Visium | 4,035 spots, 3,587 genes |
| Human breast cancer | Xenium | 167,780 cells, 313 genes |
| Mouse hypothalamus in 3D | MERFISH | 73,655 cells, 161 genes, 12 sections |
| Mouse embryo | seqFISH | 19,416 cells, 351 genes |
| Mouse hippocampus | Slide-seqV2 | 41,786 beads, 2,000 genes |
| Breast cancer proteins | Imaging mass cytometry | 4,668 cells, 34 markers |
| Mouse small intestine | Visium HD | 346,075 bins, 18,616 genes |
| Aging mouse brain | MERFISH | 378,918 cells, 374 genes, 12 mice |
| Alzheimer’s model, six brains | Xenium | 346,092 cells, 6 samples |
| Human lung cancer | CosMx | 87,618 cells, 960 genes |
| Human ovarian cancer | MERSCOPE | 67,773 cells, 500 genes |
| Mouse hippocampus and cortex | STARmap PLUS | 8,186 cells, 2,766 genes |
| Simulated tissue in 3D | Simulation | 40,000 cells, 60 genes |

## Results from other packages

Lumen reads groupings and scores that Scanpy, Squidpy, CellCharter, BANKSY and others leave in an .h5ad file, and shows them with its own. See [other packages](lumen/web/guide/other-packages.md).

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

A container for Docker or Apptainer holds the app, its examples and the Python package. See [run Lumen on a server or cluster](lumen/web/guide/server.md).

## Use it in Python

```
pip install .
```

Run this in the source folder. The package works on AnnData objects. See [use Lumen in Python](lumen/web/guide/python.md).

## Licenses

Models, gene lists and example data keep their own licenses. See [licenses and credits](lumen/web/guide/licenses.md).
