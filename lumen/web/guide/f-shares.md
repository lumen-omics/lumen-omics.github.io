# Cell groups between conditions

**Which cell groups become more or less common?** For each sample, Lumen takes the share of every group, transforms it (logit) and compares conditions with a moderated t test across samples. This is the propeller method.

![The settings in the Analysis panel](img/f-shares-0.webp)
![The share of each cell group in each of six brains.](img/f-shares-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Samples | from your data | The grouping that holds the samples. |
| Condition | from your data | The grouping that holds the conditions. |
| Compare | from your data | The starting point, such as control. |
| with | from your data | The condition set against it. Positive changes are higher here. |
| Take into account | from your data | A second property of the samples, such as age. |

## How to read it

- Look at the single samples, not only at the test. One outlier can make a difference.
- Shares add up to 1. If one group grows, the others shrink.

## Take care

A section that holds a little more of one brain region changes all shares.

## Source

Phipson et al. 2022.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
