# Use Lumen in Python

The Python package runs the same compiled methods as the browser. Use it for large data, for many samples or on a cluster.

## Install

Lumen is not on PyPI yet. Run this in its source folder:

```
pip install .
```

## A whole analysis

```
import anndata as ad, lumen as lm
a = ad.read_h5ad("section.h5ad")
lm.expression.qc(a)
a = a[a.obs["qc_pass"]].copy()
lm.expression.normalize(a)
lm.expression.variable_genes(a)
lm.expression.pca(a)
lm.expression.neighbors(a)
lm.expression.leiden(a, resolution=1, key="Cluster")
lm.expression.umap(a)
lm.graph.spatial_neighbors(a, k=6)
genes = lm.spatial.variable_genes(a)
near = lm.spatial.enrichment(a, "Cluster")
```

Results are stored in the AnnData object, so Scanpy, Squidpy and other tools can go on from there.

## Describe the H&E image

`lumen.images.pathology` cuts a square out of the H&E image around each spot, describes it with a model that was trained on 33 million pieces of pathology slides, and groups spots that look alike. It uses the image alone, so you can compare its groups with clusters from gene expression.

In the lymph node example, one group follows the connective tissue, and the others differ less clearly. The groups agree little with the expression clusters (adjusted Rand index 0.08). The features in `a.obsm["X_pathology"]` say more: in parts of the tissue that were left out, a linear model predicts CR2, CCL21 and IGKC from them with correlations near 0.5.

```python
# positions in pixels of the full-resolution image, and the micrometers per pixel
lm.images.pathology(a, "tissue_image.tif", pixel=0.73, groups=7)
a.obs["Tissue look"]
```

The model (87 MB) comes from huggingface.co and is for non-commercial use only. Nothing from your data is sent. About 4,000 spots take about 10 minutes on four cores. The groups are no diagnosis, and a different stain or scanner changes them, so compare slides with care. This step is in the Python package and not yet in the browser. The human lymph node example shows its result as “Tissue look”.

## Modules

| Module | What it holds |
|---|---|
| expression | Quality, normalization, components, clusters, UMAP, marker genes |
| graph, spatial | Neighbors, spatial genes, hot spots, neighborhoods, niches, distances, signaling |
| samples | Harmony, pseudobulk, cell shares, domains, names, gene sets |
| activity, typist, models | Pathways and factors, CellTypist, Novae |
| images | What an H&E image shows around each spot, with a pathology model |
| packages | Results from other packages |
| volume | Aligning and stacking sections, density, surfaces |
| studio | Writing files for the browser |
