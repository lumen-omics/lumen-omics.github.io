# Spatial genes

**Which genes form a pattern in the tissue?** Moran’s I asks whether neighbors have similar values. It is near 0 for a gene scattered at random and near 1 when high cells sit beside high cells. Geary’s C measures the same with the opposite sign: small means a pattern.

![The settings in the Analysis panel](img/f-svg-0.webp)
![All genes, ranked by Moran’s I.](img/f-svg-1.webp)

## What a high and a low value look like

![IGKC, I = 0.73: antibody-producing zones](img/f-svg-p1.webp)
![The gene at the end of the list: no pattern](img/f-svg-p2.webp)

## How to read it

- Rank by I. With thousands of cells, even a faint pattern has a tiny p value.
- Click a gene in the table to see it on the tissue.

## Take care

Tissue thickness and cell density also form patterns. A gene that follows “Total counts” may tell you about the section, not about biology.

## Source

Moran 1950; Geary 1954.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
