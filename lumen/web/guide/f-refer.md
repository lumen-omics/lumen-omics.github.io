# Name cells from a reference

**Which known cell type is closest?** Lumen compares each cell, or each group, with the average profile of every type in a labeled reference. The type with the highest correlation gives the name, and “Match to reference” holds that correlation.

![The settings in the Analysis panel](img/f-refer-0.webp)
![Mouse hippocampus. Each group of cells got the name of its closest class in the whole mouse brain reference that comes with Lumen.](img/f-refer-1.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Reference | from your data | The built-in mouse brain, by class or subclass, or your own file. |
| Decide | from your data | Name each cell alone, or each group as a whole. |
| Labeled .h5ad or .lum file | a file | An .h5ad file with a column of cell types, used with “My own file”. |

## How to read it

- Color the cells by “Match to reference”. Low values mark cells that fit no type well.
- Naming whole groups is steadier than naming single cells when counts are low.

## Take care

Every cell gets the closest type, even if its true type is missing from the reference. The built-in mouse brain names may be used for non-commercial work only.

## Source

Mouse brain reference: Zhang et al. 2023.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
