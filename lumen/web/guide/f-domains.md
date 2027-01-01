# Spatial domains

**Which regions does the tissue have?** Each cell is described by its own expression beside the mean of its neighbors. Cells are then clustered on both together, an idea taken from BANKSY. The result follows tissue regions more than plain clusters do.

![The settings in the Analysis panel](img/f-domains-0.webp)
![Seven spatial domains in mouse hippocampus and cortex.](img/f-domains-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Weight of the neighbors | 0.8 | 0 ignores the neighbors, 1 uses only them. |
| Resolution | 0.6 | Higher values give more domains, when their number is automatic. |
| Number of domains (0: automatic) | 0 | Ask for an exact number, or leave 0. |

## What “Weight of the neighbors” changes

![0: expression of the cell alone](img/f-domains-p1.webp)
![0.5: both count the same](img/f-domains-p2.webp)

## How to read it

- Name the regions with “Name domains”.
- Compare them with Novae or another package in “Compare two groupings”.

## Take care

The settings matter. Against the four regions drawn by the authors of this dataset, the adjusted Rand index is 0.25 for 7 domains and 0.51 for 4, at the weight of 0.8 that Lumen starts with. At 0.5 the values are 0.22 and 0.35. Without neighbors it stays below 0.2. BANKSY reaches 0.42 and CellCharter 0.32, each with 7 domains.

## Source

BANKSY: Singhal et al. 2024.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
