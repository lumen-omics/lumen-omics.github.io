# Add results from other packages

Lumen can show what other tools found, on the same cells and beside its own results.

![Domains from BANKSY.](img/other-packages-1.webp)
![Domains from CellCharter.](img/other-packages-2.webp)

## Steps

1. Run your tool in Python or R, and save an .h5ad file or a table with the cell names in the first column.
2. Open [add results from other packages](f-results.md) and choose the file.
3. Use [compare two groupings](f-agree.md). Here it prints: “Adjusted Rand index 0.388, normalized mutual information 0.526 (1 is full agreement).”

![BANKSY (rows) against CellCharter (columns).](img/other-packages-3.webp)

## What is recognized

| Tool | What appears |
|---|---|
| BANKSY, CellCharter, SpaGCN, GraphST, STAGATE | Domains |
| cell2location, RCTD | Abundance of each cell type, and the main type of each spot |
| CellTypist, scANVI | Cell types and their probability |
| decoupler, LIANA and others | Any table with one row per cell |

## From Python

```
lm.packages.banksy(a, k=7)
lm.packages.cellcharter(a, k=7)
lm.packages.add_results(a, "results.csv")
```

BANKSY and CellCharter are separate installs and keep their own licenses.
