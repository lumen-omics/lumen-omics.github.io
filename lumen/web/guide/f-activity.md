# Pathway and factor activity

**Which pathways and factors are at work?** A factor is judged by the genes it controls, not by its own expression. Lumen fits a linear model in each cell between the expression of all genes and the known effect of the factor on them. The t value is the activity score.

![The settings in the Analysis panel](img/f-activity-0.webp)
![Mean activity of 14 pathways in the clusters of the lymph node, scaled across clusters.](img/f-activity-1.webp)

![One pathway on the tissue.](img/f-activity-2.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Score | from your data | 14 signaling pathways, or several hundred transcription factors. |
| Species | from your data | Human or mouse gene names. |
| Always show (optional) | empty | Names that should be shown even when they are not among the top ones. |

## How to read it

- Positive: the targets behave as if the pathway were on. Negative: the opposite.
- Compare groups within one pathway. Scores of different pathways are not on one scale.

## Take care

Panels with a few hundred genes hold few targets. Lumen warns below 2,000 genes, and the scores are then only a guide.

## Source

decoupler: Badia-i-Mompel et al. 2022. PROGENy: Schubert et al. 2018. CollecTRI: Müller-Dott et al. 2023.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
