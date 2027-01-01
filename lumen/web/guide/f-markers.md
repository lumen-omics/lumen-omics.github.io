# Marker genes

**Which genes describe each group?** For every gene, the Wilcoxon rank sum test compares the cells of one group with all other cells. P values are corrected for the number of genes (Benjamini and Hochberg).

![The settings in the Analysis panel](img/f-markers-0.webp)
![The top genes of each cluster. Dot size is the share of spots with the gene, color the mean expression.](img/f-markers-1.webp)

![All results in a table, which you can filter and save.](img/f-markers-2.webp)

## How to read it

- A good marker is dark and large in one row and small in the others.
- Click a gene name to color every view by it.

## Take care

The groups were made from the same genes, so small p values are expected. Use them to rank genes, not as proof that the groups exist.

## Source

The test is the one used in Scanpy and Seurat; Lumen’s values equal Scanpy’s.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
