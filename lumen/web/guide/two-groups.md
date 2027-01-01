# Compare two groups of cells

What sets one group of a tumor apart from another? This page compares two clusters and looks for the processes behind the difference.

![Each dot is a gene: change to the sides, evidence upwards.](img/two-groups-1.webp)

## Steps

1. Run [group against group](f-between.md) and choose two groups. It prints: “274 genes differ (q < 0.05, at least 1.4-fold).”
2. Run [gene sets](f-sets.md). It prints: “6 of 29 sets with q < 0.05. This panel covers only part of each set.”

![Gene sets behind the difference.](img/two-groups-2.webp)

## A region that you draw

1. Choose the lasso and draw around the region.
2. Press “Compare with the rest” in the bar above the views.
3. Press “Save as group” to keep the region. Draw a second one to compare the two.

## Take care

The cells of one section are not independent samples. Such a test describes this section. To speak about patients or animals, [compare samples](samples.md).
