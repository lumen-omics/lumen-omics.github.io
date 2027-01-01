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

There are 30 analyses. Each name opens a page with pictures, settings, how to read the result and when not to trust it.

### Cells

| Analysis | Question | Method |
|---|---|---|
| [Quality control](f-qc.md) | Which cells hold too little signal to trust? | Median absolute deviations |
| [Clusters and layout](f-cells.md) | Which groups of similar cells are there? | PCA, Leiden, UMAP, Harmony |
| [Split a group](f-sub.md) | Does this group have parts? | Leiden |
| [Compare two groupings](f-agree.md) | Do two groupings say the same? | Adjusted Rand index |

![Clusters and layout](img/f-cells-1.webp)
![Quality control](img/f-qc-1.webp)

### Names

| Analysis | Question | Method |
|---|---|---|
| [Marker genes](f-markers.md) | Which genes describe each group? | Wilcoxon test |
| [Name cells by markers](f-annotate.md) | What cell type is each group? | Marker gene lists |
| [Name domains](f-name.md) | Which part of the tissue is each domain? | Cell types and marker genes |
| [Name cells from a reference](f-refer.md) | Which known cell type is closest? | Correlation with a reference |
| [Name cells with CellTypist](f-typist.md) | What would a CellTypist model call these cells? | CellTypist models |
| [Add results from other packages](f-results.md) | Can I see results from another package here? | Any package, .csv or .tsv |

![Marker genes](img/f-markers-1.webp)
![Name domains](img/f-name-1.webp)

### Tissue

| Analysis | Question | Method |
|---|---|---|
| [Spatial graph](f-graph.md) | Which cells are neighbors? | Nearest neighbors, radius or Visium grid |
| [Spatial genes](f-svg.md) | Which genes form a pattern in the tissue? | Moran’s I, Geary’s C |
| [Hot spots](f-hot.md) | Where is this gene high? | Getis-Ord Gi* |
| [Gene gradient](f-field.md) | In which direction does a gene rise? | Local gradient |
| [Neighborhoods](f-near.md) | Which cell groups touch more than chance? | Permutation test |
| [Niches](f-niche.md) | Which zones have a similar mix of cells? | k-means on neighbor shares |
| [Spatial domains](f-domains.md) | Which regions does the tissue have? | Expression with that of neighbors, as in BANKSY |
| [Domains from a foundation model](f-novae.md) | What does a model trained on many tissues see? | Novae, a graph foundation model |
| [Pair correlation](f-pairs.md) | At which distance do groups attract or avoid each other? | Pair correlation function |
| [Pathway and factor activity](f-activity.md) | Which pathways and factors are at work? | PROGENy, CollecTRI |
| [Cell signaling](f-signal.md) | Which cells could be talking to each other? | connectomeDB2020, permutation test |
| [Distance to a group](f-distance.md) | How far is each cell from a group? | Nearest cell of a group |
| [3D surface](f-surface.md) | What shape does a group have in 3D? | Density surface |
| [Co-expression in space](f-coex.md) | Which genes share a pattern? | Lee’s L |

![Hot spots](img/f-hot-p2.webp)
![Spatial domains](img/f-domains-1.webp)

### Differences

| Analysis | Question | Method |
|---|---|---|
| [Group against group](f-between.md) | Which genes differ between two groups? | Wilcoxon test |
| [Expression between conditions](f-bulk.md) | Which genes change between conditions? | Pseudobulk, as in edgeR and limma |
| [Change in two places](f-inter.md) | Does a change differ between two regions or cell groups? | Interaction test, paired by sample |
| [Cell groups between conditions](f-shares.md) | Which cell groups become more or less common? | As in propeller |
| [Map of samples](f-map.md) | Which samples resemble each other? | Principal components of samples |
| [Gene sets](f-sets.md) | Which processes lie behind a gene list? | Camera, Hallmark sets |

![Compare two groups](img/two-groups-1.webp)
![Compare samples](img/samples-1.webp)

## Worked examples

Each page can replay its example on your device.

- [A first look](first-look.md): Open an example and explore linked views.
- [The views](views.md): What each view shows and how they work together.
- [Check quality](quality.md): Find weak cells and see where they lie.
- [Find cell groups](clusters.md): Clusters, a map of cells, and finer parts of one group.
- [Name cell types](name-cells.md): From marker genes, a reference, or a CellTypist model.
- [Name tissue domains](name-domains.md): A suggested name for each region, with its evidence.
- [Find genes with a pattern](spatial-genes.md): Spatial genes, hot spots and gradients.
- [See who is next to whom](neighbors.md): Neighborhoods, distances and niches.
- [Divide tissue into domains](domains.md): Spatial domains and the Novae foundation model.
- [Score pathways and factors](activity.md): Pathway and transcription factor activity in each cell.
- [Look for cell signals](signals.md): Ligands and receptors in neighboring cells.
- [Explore tissue in 3D](three-d.md): Stacked sections, surfaces and depth.
- [Compare two groups of cells](two-groups.md): Genes and gene sets that differ.
- [Compare samples](samples.md): Conditions with animals or patients as replicates.
- [Work with Visium HD](visium-hd.md): Hundreds of thousands of bins and a whole transcriptome.
- [Add results from other packages](other-packages.md): BANKSY, CellCharter, cell2location, CellTypist and more.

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
