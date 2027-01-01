# Pair correlation

**At which distance do groups attract or avoid each other?** Around each cell of one group, Lumen counts cells of another group in rings of growing distance. It divides by the number expected if they were spread evenly and corrects for the edges of the section.

![The settings in the Analysis panel](img/f-pairs-0.webp)
![Pair correlation in a breast tumor. 1 is chance. Above 1, cells are found together at that distance.](img/f-pairs-1.webp)

## How it works

![Left: one T cell (yellow) with the macrophages in a ring 30 to 40 µm away (green) and elsewhere (pink). Right: the count in each ring, averaged over T cells, against the count expected by chance.](img/f-pairs-idea.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Largest distance (empty: automatic) | empty | The longest distance, in the units of your coordinates. Empty lets Lumen choose. |

## How to read it

- Start at the left, where distances are about one cell wide.
- Choose the group in the first menu and the statistic in the second.

## Take care

Holes and irregular outlines raise all curves, because cells are crowded into part of the area. Compare curves with each other, not only with 1.

## Source

Ripley 1976; Baddeley et al. 2015.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
