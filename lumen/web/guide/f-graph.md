# Spatial graph

**Which cells are neighbors?** Most tissue functions need to know which cells touch or lie close together. This step draws links between them.

![The settings in the Analysis panel](img/f-graph-0.webp)

## How it works

![The three methods on the same kind of data. Left: links to the six nearest cells. Middle: links to all cells within 20 µm. Right: the six touching spots of a Visium slide.](img/f-graph-idea.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Method | Nearest neighbors | “Visium grid” for Visium. “Nearest neighbors” for most single-cell data. “Radius” when distance itself matters. |
| Neighbors | 6 | Used by “Nearest neighbors”. |
| Radius | 30 | Used by “Radius”, in the units of your coordinates. |

## How to read it

- The step prints the number of links and their mean length. Compare that length with the size of a cell.
- Cells without neighbors are left out of tissue statistics.

## Take care

The graph changes every later result. Nearest neighbors reach across empty space, and a radius gives crowded areas many more links.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
