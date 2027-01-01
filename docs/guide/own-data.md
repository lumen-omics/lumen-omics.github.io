# Your own data

Lumen reads your files in the browser. They are [not sent anywhere](privacy.md).

## Files

| File | What it needs |
|---|---|
| .h5ad (AnnData) | Coordinates in `obsm["spatial"]`. Groupings, measurements, layouts and a Visium tissue picture are read too. |
| 10x .h5, Visium | Select `tissue_positions.csv` at the same time. For the tissue picture, add `scalefactors_json.json` and `tissue_hires_image.png`. |
| 10x .h5, Xenium | Select `cells.csv.gz` at the same time. |
| .csv or .tsv | One row per cell, cell names in the first column, and columns named x and y. The positions may also be in a second table. |
| .lum | Lumen’s own format, written by the Python package. It opens fastest. |

Press “Open your data”, or drop the files on the page.

To select several files at once, hold Ctrl (Cmd on a Mac) while you click them. Lumen cannot read .parquet tables. Save those as .csv first.

Visium positions are turned into µm, because spots lie 100 µm apart.

## Sample files

Open any example and look at the view “About this dataset”. Under “Download” you get the example as .lum and as .csv. Open the .csv again to see the form that Lumen expects, or use it as a template for your own table.

## Take your results with you

The same view saves one row per cell with its position, groups and measurements (“Cells and results”). Other programs can read this table.

## Counts or normalized values

Raw counts are best. Lumen looks for them in the file and normalizes by itself. If the file holds only normalized values, quality control and tests between conditions are switched off, because they need counts.

## Size

A browser page may use about 4 GB of memory. As a guide, 350,000 bins with a whole transcriptome work when the file was made by the Python package, because genes then load one at a time. Larger datasets run in Python.

```
import anndata as ad, lumen as lm
a = ad.read_h5ad("section.h5ad")
lm.studio.write(a, "section.lum")
```

## Several samples

Put them in one file with one column that names the sample and one that names the condition. See [compare samples](samples.md).
