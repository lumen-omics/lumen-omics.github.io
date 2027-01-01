# Look for cell signals

A ligand on one cell and its receptor on the next may be a signal. Lumen lists pairs that match more than chance.

![Results in the lymph node, strongest first.](img/signals-1.webp)

## Steps

1. Run [clusters and layout](f-cells.md) and [spatial graph](f-graph.md).
2. Run [cell signaling](f-signal.md) with the long list. It prints: “391 pairs tested of 433 in this dataset (each gene in at least 10% of its group), 162 results with q < 0.05.”
3. Click a ligand or a receptor to see it on the tissue.

![CCL21, which guides T cells into the T cell zone.](img/signals-2.webp)

## What you see here

CCL21 and CCL19 with their receptor CCR7 are among the top results. They are known to lead T cells to their zone in lymph nodes, so the method finds what it should.

## Take care

The result is a lead and not proof that cells communicate. RNA is not protein, and a Visium spot holds several cells.
