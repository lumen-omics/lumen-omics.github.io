# Add results from other packages

**Can I see results from another package here?** Lumen reads groupings, measurements and layouts from an .h5ad file or a table, and matches them to the open cells by name. It recognizes the usual column names of BANKSY, CellCharter, SpaGCN, GraphST, cell2location, scANVI, CellTypist and others.

![The settings in the Analysis panel](img/f-results-0.webp)
![Domains computed with BANKSY in Python and added to the cells in Lumen.](img/f-results-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Result file | a file | An .h5ad file, or a .csv or .tsv table with cell names in the first column. |

## How to read it

- Each added column appears under “Color”, in “Cell groups” and in every menu.
- Use “Compare two groupings” to set a result beside Lumen’s own.

## Take care

Without cell names, rows are matched by order. Check that both files hold the same cells in the same order.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
