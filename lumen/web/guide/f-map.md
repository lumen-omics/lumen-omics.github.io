# Map of samples

**Which samples resemble each other?** Counts are added up per sample, scaled and reduced to two principal components. Samples close together have similar expression.

![The settings in the Analysis panel](img/f-map-0.webp)
![Six mouse brains. Color is the condition.](img/f-map-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Samples | from your data | The grouping that holds the samples. |
| Condition | from your data | Colors the samples. |

## How to read it

- Look for samples that stand alone, and for order by batch, age or slide instead of condition.

## Take care

Do this before any test between conditions. If samples group by batch, take the batch into account.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
