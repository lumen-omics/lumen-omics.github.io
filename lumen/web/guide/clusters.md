# Find cell groups

Clustering sorts cells by expression. Here, a lymph node is divided into groups, each group gets its marker genes, and one group is divided further.

![Map of the spots by similarity.](img/clusters-1.webp)
![The clusters on the tissue.](img/clusters-3.webp)

## Steps

1. Run [clusters and layout](f-cells.md). It prints: “12 clusters from 2,000 genes and 30 components.”
2. Run [marker genes](f-markers.md). It prints: “31 top markers drawn in “Genes by group”.”
3. Click “Cluster 1” in “Cell groups” and run [split a group](f-sub.md). It prints: “Cluster 1 has 3 parts.”

![Marker genes of each cluster. Dot size is the share of spots with the gene, color the mean expression.](img/clusters-2.webp)

## What you see here

The ring-shaped follicles and the zones between them fall into different clusters, although the method never saw the coordinates. CR2 and FDCSP mark follicles. CCL21 and TRAC mark the T cell zone.

## Take care

The number of groups is your choice, not a property of the tissue. Visium spots hold several cells, so a cluster here is a mixture, not a cell type.
