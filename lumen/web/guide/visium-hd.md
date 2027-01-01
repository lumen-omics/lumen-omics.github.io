# Work with Visium HD

Visium HD measures the whole transcriptome in 8 µm bins. This section of mouse intestine has 346,075 bins and 18,616 genes.

![Muc2, the gene of mucus-producing goblet cells.](img/visium-hd-1.webp)

![Clusters over the whole section.](img/visium-hd-2.webp)

## Steps

1. Open “Mouse small intestine”.
2. Type any gene in “Genes”. It is loaded when you ask for it, so the first view opens quickly.
3. Zoom in. Below about 0.5 mm, single bins appear as squares over the H&E image.

## Your own data

Prepare it once in Python. This writes one file for the cells and the variable genes, and a folder from which every other gene is loaded on demand:

```
import anndata as ad, lumen as lm
a = ad.read_h5ad("hd_8um.h5ad")
a.obs["library"] = a.X.sum(1).A1
b = a.copy()
lm.expression.normalize(b)
lm.expression.variable_genes(b)
more = lm.studio.write_genes(a, "hd-genes")
lm.studio.write(a, "hd.lum", genes=b.var["highly_variable"], more=more, library="library")
```

## Take care

A bin is not a cell. Cells cross bins, and RNA spreads a few micrometres. Use 8 µm bins or larger for clustering, since 2 µm bins are nearly empty.
