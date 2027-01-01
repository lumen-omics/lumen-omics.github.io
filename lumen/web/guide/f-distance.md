# Distance to a group

**How far is each cell from a group?** Lumen measures the straight line from each cell to the nearest cell of the highlighted group. Inside the group the value is negative: the distance to the nearest cell outside it. Zero is the border.

Click a group in “Cell groups” first.

![The settings in the Analysis panel](img/f-distance-0.webp)
![Distance to the basal tumor cells in a breast tumor.](img/f-distance-1.webp)

## How to read it

- Use it as “Color”, or in a histogram beside a gene.

## Take care

In a thin section, a cell that looks far away may have a neighbor just above or below.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
