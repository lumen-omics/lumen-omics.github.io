# Quality control

**Which cells hold too little signal to trust?** For every cell, Lumen counts the molecules and the genes found. It takes the logarithm of both and measures how far each cell lies below the median, in units of the typical spread (the scaled median absolute deviation). Cells beyond the cut-off are flagged. Nothing is removed until you press “Remove them”.

![The settings in the Analysis panel](img/f-qc-0.webp)
![Flagged spots on the lymph node. One patch lies at the lower left edge. The others are single spots.](img/f-qc-1.webp)

## How it works

![How the limit is set. The bars count the spots of the lymph node by their number of molecules. The line is the limit, five deviations below the median. A second limit on the number of genes works the same way.](img/f-qc-idea.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Cut-off (median absolute deviations) | 5 | How far below the median a cell may lie. Lower values flag more cells. |
| Mitochondrial limit, % (100: off) | 100 | Flags cells with a larger share of mitochondrial counts. 100 turns it off. |

## What “Cut-off” changes

![2.5 deviations: whole zones inside the tissue are flagged too](img/f-qc-p1.webp)
![5 deviations, the default: only the extremes](img/f-qc-p2.webp)

## How to read it

- Look at where the flagged cells lie before you remove them. A scattered few are usually failed cells. A compact region can be real tissue with little RNA, such as fat, necrosis or dense small cells.
- “Total counts” and “Genes found” become measurements. Choose them under “Color” or in a histogram.

## Take care

A mitochondrial limit can remove healthy tissue. In this lymph node the share runs only from 2.0 to 5.4%, and a limit of five deviations would drop 374 spots that form tissue regions. That is why the limit is off at first.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
