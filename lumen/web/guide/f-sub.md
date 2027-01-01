# Split a group

**Does this group have parts?** Lumen takes the cells of the highlighted group alone, chooses the genes that vary among them, and clusters them again. The other groups keep their names.

Click a group in “Cell groups” first.

![The settings in the Analysis panel](img/f-sub-0.webp)
![Cluster 1 of the lymph node, divided again. The other clusters are unchanged.](img/f-sub-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Cluster resolution | 0.5 | Higher values give more parts. |

## How to read it

- Parts are numbered inside the group, from the largest.
- Run “Marker genes” on “Subclusters” to see what sets the parts apart. If no gene does, the division is not useful.

## Take care

Any group can be divided further, also one with no real parts. Keep a part only if its marker genes make sense.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
