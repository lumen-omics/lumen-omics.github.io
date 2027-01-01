# Co-expression in space

**Which genes share a pattern?** Lee’s L joins two questions: do two genes rise together, and do their neighborhoods as well? It is high when both hold.

Run “Spatial genes” or “Marker genes” first. Their top genes are compared.

![The settings in the Analysis panel](img/f-coex-0.webp)
![The top spatial genes of the lymph node against each other. Red genes share their zones, blue genes avoid each other.](img/f-coex-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Genes | 20 | How many genes of the last list to compare. |

## How to read it

- Blocks of red along the diagonal are genes of one tissue zone.

## Take care

Genes that only follow the number of counts also correlate.

## Source

Lee 2001.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
