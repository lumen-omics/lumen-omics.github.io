# Name cells with CellTypist

**What would a CellTypist model call these cells?** A CellTypist model is a set of weights for each cell type. Lumen scales each cell as the model expects, adds the weights and takes the type with the highest probability.

Make the model file once in Python: `lm.typist.pack("model.pkl", "model.json")`. A .pkl file can run code when it is opened, so use only files you trust.

![The settings in the Analysis panel](img/f-typist-0.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Model file (.json) | a file | The .json file made by `pack`. |
| Decide | from your data | Name each cell alone, or give each group its most frequent name. |
| Lowest probability | 0.5 | Cells below this probability become “Not assigned”. |

## How to read it

- “CellTypist probability” shows how sure the model is for each cell.
- The step prints how many of the model’s genes your data hold. Below half, check every name against marker genes.

## Take care

Models are trained on dissociated cells. Small gene panels and spots with several cells are outside what they learned. Lumen includes no model: check the terms of the one you open.

## Source

Dominguez Conde et al. 2022.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
