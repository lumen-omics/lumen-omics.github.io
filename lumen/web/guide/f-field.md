# Gene gradient

**In which direction does a gene rise?** Around each cell, Lumen fits a plane to the values of the nearest cells. The slope gives the direction and the strength of the change. One arrow is drawn per small square of tissue.

Choose a gene first: click it in “Genes”.

![The settings in the Analysis panel](img/f-field-0.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Cells per estimate | 30 | How many of the nearest cells each slope uses. |

## What “Cells per estimate” changes

![6: local detail, more noise](img/f-field-p1.webp)
![200: broad trends](img/f-field-p2.webp)

## How to read it

- Arrows point to higher values. Arrows that meet mark a center of expression.
- Turn the arrows off in the display settings of the tissue view.

## Take care

An arrow describes expression. It does not show that molecules or cells move.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
