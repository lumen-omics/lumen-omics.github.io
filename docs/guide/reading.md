# Read the results with care

What the numbers in Lumen mean, and what they cannot show.

| Result | What it means |
|---|---|
| Quality control | Cells far below the median are flagged, not removed. Look at where they lie first. |
| Clusters | Groups with similar expression. Their number depends on the resolution you choose. |
| UMAP | A map of similarity. Distances between separate islands carry little meaning. |
| Moran’s I | Near 0: no pattern. Near 1: neighbors have very similar values. Rank by it. |
| Hot spots | Areas where a gene is higher than expected, corrected for the number of cells. |
| Neighborhoods | Above 0, two groups touch more often than after shuffling. Compare pairs within one dataset. |
| Pair correlation | The density of one group around another by distance. 1 means no relation. |
| Cell signaling | Ligand and receptor in neighboring cells. A lead, not proof. |
| Activity | How far the targets of a factor behave as expected. Not a measurement of protein. |
| Domain names | A suggestion with its evidence. |

## P and q values

A p value is the chance of a result at least this strong if nothing were going on. A q value corrects it for the number of tests. With many cells, tiny effects get tiny p values, so read the size of the effect first.

## Cells are not samples

Two thousand cells from one mouse are still one mouse. Tests on a single section describe that section. To compare conditions, use several samples per condition.

## Not for clinical use

Lumen is research software. It is not a medical device and has not been validated for clinical use. Its results must not guide diagnosis, treatment or any decision about a patient. This holds for every function, also for cell and domain names and for the foundation models.
