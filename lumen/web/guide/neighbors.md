# See who is next to whom

Which cells sit together in a tumor? This example has 4,668 cells of a breast cancer, measured with 34 protein markers.

![Six niches: zones with a similar mix of cells.](img/neighbors-1.webp)

## Steps

1. Run [spatial graph](f-graph.md). It prints: “31,322 links, mean length 12.6 µm.”
2. Run [neighborhoods](f-near.md) to see which groups touch.
3. Run [pair correlation](f-pairs.md) to see at which distance.
4. Run [niches](f-niche.md). It prints: “6 niches from the 30 nearest cells, by Cell type.”

![Pair correlation. Above 1, cells are found together more than by chance.](img/neighbors-2.webp)

![The cells that make up each niche.](img/neighbors-3.webp)

## What you see here

T cells and macrophages meet in one niche. Two others consist almost entirely of tumor cells labeled as apoptotic.

## Take care

Being close is not the same as acting on each other. Results also depend on the cell types, so check those first.
