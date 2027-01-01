# Clusters and layout

**Which groups of similar cells are there?** Counts are scaled to 10,000 per cell and logged. The 2,000 most variable genes are reduced to principal components. Each cell is joined to its nearest neighbors in that space, the Leiden method cuts this graph into groups, and UMAP draws it in two or three dimensions. Coordinates in the tissue play no part.

![The settings in the Analysis panel](img/f-cells-0.webp)
![The map of spots, colored by cluster.](img/f-cells-1.webp)

![The same clusters on the tissue. They were found without coordinates, so shapes that follow the anatomy support them.](img/f-cells-2.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Cluster resolution | 1 | Higher values give more groups. |
| Principal components | 30 | How many dimensions of the data are kept. 20 to 50 suits most datasets. |
| Neighbors | 15 | Neighbors per cell in the graph. More neighbors smooth over small groups. |
| Layout | 2D | Draw the map in two or three dimensions. |
| Align samples (Harmony) | from your data | The grouping that holds the samples. Harmony then aligns them before clustering. |

## What “Cluster resolution” changes

![0.4: few, broad groups](img/f-cells-p1.webp)
![2: many, fine groups](img/f-cells-p2.webp)

## How to read it

- There is no single right number of groups. Try two or three resolutions and keep the one whose groups have clear marker genes.
- In UMAP, neighbors are similar cells. The size of an island and the distance between islands mean little.

## Take care

With several samples, clusters can follow the sample instead of the cell type. Choose the sample under “Align samples”, and check the mixing value that the step prints.

## Source

Leiden: Traag et al. 2019. UMAP: McInnes et al. 2018. Harmony: Korsunsky et al. 2019.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
