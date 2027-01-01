# Name cell types

Clusters have numbers. This page gives them names, in a breast tumor with 167,780 cells.

![Cells colored by the suggested type.](img/name-cells-1.webp)

## Steps

1. Run “Name cells by markers” with the list for breast tissue. It prints: “10x cluster named with 47 marker genes. 3 fit no list clearly and stay “Not assigned”. Check the scores, then correct names with “Edit” in “Cell groups”.”
2. Look at the scores. A good name has one clearly red square in its row.
3. Correct names with “Edit” in “Cell groups”.

![Scores of each list (columns) in each cluster (rows).](img/name-cells-2.webp)

## Which way to choose

| You have | Use |
|---|---|
| Marker genes that you trust | [Name cells by markers](f-annotate.md) |
| A labeled dataset of the same tissue | [Name cells from a reference](f-refer.md) |
| Mouse brain | The reference that comes with Lumen, in the same step |
| A CellTypist model | [Name cells with CellTypist](f-typist.md) |
| Names from scANVI, cell2location or another tool | [Add results from other packages](f-results.md) |

## Take care

Use two ways and compare them with [compare two groupings](f-agree.md). Cells on which they disagree deserve a closer look.
