# Name cells by markers

**What cell type is each group?** Each marker gene is averaged per group and scaled across groups. A list scores the mean of its genes, and the group takes the name of the best list. If no list is clearly ahead, the group stays “Not assigned”.

![The settings in the Analysis panel](img/f-annotate-0.webp)
![Scores in a breast tumor: clusters in rows, lists in columns. Red is above the average of all clusters.](img/f-annotate-1.webp)

![The same tumor colored by the suggested names.](img/f-annotate-2.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Marker lists | from your data | A list for your tissue, or your own. |
| One line per cell type. You can edit them. | from your data | The genes that will be used. One line per type: the name, a colon, then genes. |

## How to read it

- Look for one clearly red square in each row. Two red squares mean a mixed group or two related types.
- Correct names with “Edit” in “Cell groups”.

## Take care

A list can only find the types it holds. The lists that come with Lumen are short starting points, so edit them for your tissue.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
