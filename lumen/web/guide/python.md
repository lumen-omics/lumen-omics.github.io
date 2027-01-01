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

## Modules

| Module | What it holds |
|---|---|
| expression | Quality, normalization, components, clusters, UMAP, marker genes |
| graph, spatial | Neighbors, spatial genes, hot spots, neighborhoods, niches, distances, signaling |
| samples | Harmony, pseudobulk, cell shares, domains, names, gene sets |
| activity, typist, models | Pathways and factors, CellTypist, Novae |
| packages | Results from other packages |
| volume | Aligning and stacking sections, density, surfaces |
| studio | Writing files for the browser |
