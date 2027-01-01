# Gene sets

**Which processes lie behind a gene list?** Lumen takes the last comparison, ranks all genes by their test statistic and asks for each gene set whether its genes lie higher or lower than the others. The Camera test allows for genes that move together.

Run “Group against group” or “Expression between conditions” first.

![The settings in the Analysis panel](img/f-sets-0.webp)
![Hallmark sets behind the difference between two clusters of a breast tumor.](img/f-sets-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Gene sets | from your data | 50 Hallmark sets, or your own. |
| Own sets: one per line, “Name: GENE1, GENE2”, or GMT | from your data | One set per line, or the GMT format. |

## How to read it

- “Up” sets are higher in the first group of the comparison.

## Take care

A panel of some hundred genes covers part of each set, and the genes were chosen for a purpose. Trust sets with many genes in the data.

## Source

Camera: Wu and Smyth 2012. Hallmark: Liberzon et al. 2015.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
