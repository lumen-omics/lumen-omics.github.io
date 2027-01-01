# Group against group

**Which genes differ between two groups?** The Wilcoxon rank sum test compares the cells of two groups for every gene, with correction for the number of genes.

![The settings in the Analysis panel](img/f-between-0.webp)
![Each dot is a gene: change to the right or left, evidence upwards.](img/f-between-1.webp)

![The same genes as a table.](img/f-between-2.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Group | from your data | Genes higher here lie on the right. |
| against | from your data | Genes higher here lie on the left. |

## How to read it

- Genes far to a side and high up are the clearest differences.
- For a region that you drew yourself, use “Compare with the rest” in the bar above the views.

## Take care

Cells of one section are not independent samples, so p values are far too small to speak about patients or animals. For conditions, use “Expression between conditions”.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
