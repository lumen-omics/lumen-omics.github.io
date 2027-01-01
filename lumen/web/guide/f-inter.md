# Change in two places

**Does a change differ between two regions or cell groups?** Counts are added up per sample, once for each of the two places. The model has one term per sample, so each animal or patient is compared with itself. A moderated t test then asks whether the change between conditions is larger in one place than in the other.

![The settings in the Analysis panel](img/f-inter-0.webp)
![Oligodendrocytes of old and young mice. Genes on the right rise more with age in white matter than in the cortex.](img/f-inter-1.webp)

![The change in each place, and the difference between them.](img/f-inter-2.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Samples | from your data | The grouping that holds the samples. |
| Condition | from your data | The grouping that holds the conditions. |
| Compare | from your data | The starting point, such as young or control. |
| with | from your data | The condition set against it. |
| Places or groups | from your data | The grouping that holds the two places, such as regions or cell types. |
| First | from your data | The place to start from. |
| Second | from your data | The place set against it. Positive values: the change is higher here. |
| Cells | from your data | Limit the test to one cell type or other group. |
| Only | from your data | Which one. |

## How to read it

- The first number is the difference between two changes. Read the two changes beside it before you judge it: a gene can rise in both places, only faster in one.
- Zero means the same change in both, not that nothing changes.

## Take care

Two separate tests, significant in one place and not in the other, do not show a difference between the places. This test does. It needs cells of both places in every sample.

## Source

limma: Ritchie et al. 2015. edgeR: Robinson et al. 2010.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
