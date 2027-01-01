# Name domains

**Which part of the tissue is each domain?** Two kinds of evidence count equally. One is the mean expression of region marker genes, scaled across domains. The other asks whether the expected cell types are more common in the domain than elsewhere. The best region gives the name.

![The settings in the Analysis panel](img/f-name-0.webp)
![Names suggested for seven BANKSY domains in mouse hippocampus and cortex.](img/f-name-1.webp)

![The evidence for each name: score, second-best region, lead and the genes behind it.](img/f-name-2.webp)

![Scores of every region in every domain.](img/f-name-3.webp)

## Settings

| Setting | At the start | What it does |
|---|---|---|
| Domains | from your data | The domains to name. |
| Cell types | from your data | Cell types to use as second evidence. “Not used” relies on genes alone. |
| Regions | from your data | Regions for your tissue, or your own list. |
| Region: genes / words in cell type names | from your data | One line per region: name, colon, genes, then a bar and words found in cell type names. |

## How to read it

- “A or B” means that two regions fit equally well. “Not assigned” means that none fits.
- Read the “lead” column. A small lead is a weak name.

## Take care

These are suggestions from short lists. In a cortex sample with layers drawn by experts, all 7 layers got the right name, but the list and the layers rest on the same literature, so the test was easy. Names cannot repair poor domains.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
