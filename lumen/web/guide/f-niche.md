# Niches

**Which zones have a similar mix of cells?** For each cell, Lumen takes the nearest cells and notes the share of every group among them. Cells with similar shares form a niche (k-means clustering).

![The settings in the Analysis panel](img/f-niche-0.webp)
![Six niches in a breast tumor.](img/f-niche-1.webp)

![What each niche is made of: shares of the cell types, from 0 to 1.](img/f-niche-2.webp)

## How it works

![One cell, its 30 nearest cells, and the mix that describes its surroundings.](img/f-niche-idea.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Niches | 6 | How many niches to form. |
| Nearest cells | 30 | How many of the nearest cells describe the surroundings. |
| Describe them by | Cell groups | Cell groups: the share of each group. Gene expression: the mean expression of the nearest cells, for when the cells have no reliable names yet. |

## What “Nearest cells” changes

![10: small, patchy zones](img/f-niche-p1.webp)
![100: large, smooth zones](img/f-niche-p2.webp)

## How to read it

- Read the matrix first and give each niche a name from its mix.

## Take care

You choose the number of niches, and the method always returns that number. Try a few values and keep zones that stay.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
