# Cell signaling

**Which cells could be talking to each other?** For a ligand and its receptor, Lumen multiplies ligand expression in one cell by receptor expression in its neighbor and averages over all links between two groups. The receptor values are then shuffled inside each group. A small p value means that neighbors match better than their types alone explain.

![The settings in the Analysis panel](img/f-signal-0.webp)
![Results in the lymph node, strongest first.](img/f-signal-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Pairs | from your data | 40 well-known pairs, or 2,264 pairs from the literature. |
| Permutations | 1000 | More give finer p values and take longer. |

## How to read it

- “Sender” holds the ligand, “receiver” the receptor.
- Click a gene to see where it is expressed.

## Take care

RNA is not protein, and both genes in neighboring cells do not prove a signal. In spots that hold several cells, sender and receiver may sit in the same spot. Treat each result as a lead for an experiment.

## Source

connectomeDB2020: Hou et al. 2020.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
