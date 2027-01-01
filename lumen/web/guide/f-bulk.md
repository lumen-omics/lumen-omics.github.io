# Expression between conditions

**Which genes change between conditions?** Counts are added up per sample, so that each animal or patient is one observation. They are scaled (TMM) and compared with a moderated t test, as edgeR and limma do.

![The settings in the Analysis panel](img/f-bulk-0.webp)
![Alzheimer’s model against control, three brains each. No gene passes q < 0.05 in this small design, and Lumen says so.](img/f-bulk-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Samples | from your data | The grouping that holds the samples. |
| Condition | from your data | The grouping that holds the conditions. |
| Compare | from your data | The starting point, such as control. |
| with | from your data | The condition set against it. Positive changes are higher here. |
| Take into account | from your data | A second property of the samples, such as age. |
| Cells | from your data | All cells, one group, or your selection. |

## How to read it

- Use “Cells” to test one cell type. Changes inside a type are hidden when all cells are added up.
- “Take into account” removes the effect of age, sex or batch.

## Take care

Three samples per side find only large changes. No result does not mean no difference. Here, the oldest brains also differ in age between the genotypes.

## Source

edgeR: Robinson et al. 2010. limma: Ritchie et al. 2015.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
