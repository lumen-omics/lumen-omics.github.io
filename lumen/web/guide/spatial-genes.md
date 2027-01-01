# Find genes with a pattern

Some genes mark a place. This page ranks all genes of a lymph node by how clearly they form a pattern, and then outlines where one of them is high.

![Genes ranked by Moran’s I.](img/spatial-genes-1.webp)

## Steps

1. Run [spatial genes](f-svg.md). It prints: “Strongest pattern: IGKC (I = 0.73).”
2. Click CXCL13 in the gene list.
3. Run [hot spots](f-hot.md). It prints: “583 spots in hot spots of CXCL13 (q < 0.05).”

![CXCL13 in each spot.](img/spatial-genes-2.webp)
![Hot and cold spots of CXCL13.](img/spatial-genes-3.webp)

## What you see here

Antibody genes lead the list, because plasma cells gather in a few zones. CXCL13 is high in the follicles.

To see in which direction a gene rises, use [gene gradient](f-field.md). To group genes that share zones, use [co-expression in space](f-coex.md).

## Take care

Almost every gene is significant in a dataset with thousands of cells. Read the rank and the value of I, not the p value.
