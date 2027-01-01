# Check quality

Some cells hold too few molecules to say anything. This page finds them in a lymph node and asks where they lie before removing them.

![Molecules per spot on the tissue.](img/quality-1.webp)
![The same values as a histogram.](img/quality-2.webp)

## Steps

1. Run “Quality control”. It prints: “53 of 4,035 fall below the limits. They are shown on the tissue.”
2. Color the tissue by “Total counts” and look for dark and pale zones.
3. If the flagged cells are scattered or lie on a torn edge, press “Remove them”. Then run the other steps.

## What you see here

Counts are low in one patch at the edge, and high around the follicles. The low patch is where most of the flagged spots lie.

## Take care

Fewer molecules can be biology. Dense zones of small cells and necrotic tissue have low counts as well. The help page of [quality control](f-qc.md) shows how a stricter limit begins to remove whole zones of this lymph node.
