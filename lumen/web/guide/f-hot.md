# Hot spots

**Where is this gene high?** The Getis-Ord statistic Gi* compares the mean of a cell and its neighbors with the mean of the whole tissue. Areas above chance after correction for the number of cells are hot, areas below are cold.

Choose a gene first: click it in “Genes”.

![The settings in the Analysis panel](img/f-hot-0.webp)

## From expression to hot spots

![CXCL13 in each spot](img/f-hot-p1.webp)
![Hot and cold spots of CXCL13](img/f-hot-p2.webp)

## How to read it

- In this lymph node the hot areas are the follicles, where CXCL13 draws in B cells.
- Single bright cells do not become hot spots. Their neighbors have to be bright too.

## Take care

A gene that is rare everywhere can give large cold areas that mean little. Look at the gene and at the hot spots together.

## Source

Getis and Ord 1992; Ord and Getis 1995.

## In Python

Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings.
