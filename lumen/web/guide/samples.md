# Compare samples

Twelve mice at 4, 24 and 90 weeks of age. The question is what changes in the brain with age, and whether white matter changes more than the cortex. The animal is the unit, not the cell.

![C4b, a gene of the complement system, in the sections of all mice. Each pair of rows is one age, the oldest at the bottom.](img/samples-1.webp)

## Steps

1. Run [map of samples](f-map.md) first, and look for animals that stand apart.
2. Run [expression between conditions](f-bulk.md) for one cell type. For oligodendrocytes, 90 against 4 weeks, it prints: “36 of 374 genes with q < 0.05, from 9 samples.”
3. Run [change in two places](f-inter.md) with cortex and white matter. It prints: “The change differs for 29 of 374 genes (q < 0.05), from 9 samples.”
4. Click C4b in the plot. The samples view then shows one point per mouse.

![C4b in each cell type. One point per mouse.](img/samples-2.webp)
![Genes whose change with age differs between white matter and cortex.](img/samples-3.webp)

![The mice by similarity of their expression.](img/samples-4.webp)

## What you see here

C4b rises with age in oligodendrocytes of both places, and more in white matter. Serpina3n and Il33 do the same. The authors of the data found that glia change most in white matter. The result holds here with mice as the unit.

Only four young and five old mice are compared. In astrocytes ten genes pass as well, but leaving out a single mouse can remove all of them, so that part is less certain.

## When nothing passes

The example “Alzheimer’s model, six brains” has three animals per side. No gene passes there. Only large effects can with so few, and no result does not mean no difference.

## Take care

Plan at least three samples per condition, better six. If samples differ in batch, sex or age, set that under “Take into account”. Counting single cells as samples gives hundreds of “significant” genes, most of them misleading.
