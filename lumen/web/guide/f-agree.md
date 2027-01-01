# Compare two groupings

**Do two groupings say the same?** Lumen counts how many cells fall in each combination of the two groupings and prints two scores. The adjusted Rand index is 0 for chance and 1 for full agreement. Normalized mutual information runs from 0 to 1.

![The settings in the Analysis panel](img/f-agree-0.webp)
![Domains from BANKSY (rows) against the regions drawn by the authors of the dataset (columns), in mouse hippocampus.](img/f-agree-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| First | from your data | Rows of the table. |
| Second | from your data | Columns of the table. |

## How to read it

- A row with one dark square is a group that the other grouping has too. A row spread over several squares was divided.

## Take care

Low agreement does not say which grouping is better. Two methods can describe different, equally real features.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
