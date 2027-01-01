# Divide tissue into domains

Domains follow anatomy better than clusters do, because each cell is judged together with its neighbors.

![Seven domains in mouse hippocampus and cortex.](img/domains-1.webp)

## Steps

1. Run [spatial graph](f-graph.md).
2. Run [spatial domains](f-domains.md) and ask for 7. It prints: “7 domains.”
3. Compare them with the regions drawn by the authors. It prints: “Adjusted Rand index 0.246, normalized mutual information 0.413 (1 is full agreement).”

![Lumen’s domains (rows) against the drawn regions (columns).](img/domains-2.webp)

## Another way: a foundation model

[Novae](f-novae.md) was trained on many tissues. It needs no tuning, and its own types keep the same meaning between samples. Domains from BANKSY, CellCharter, SpaGCN or GraphST can be [added from a file](f-results.md).

## Take care

Methods disagree, also good ones. Keep borders that two methods share, and say in your text which method drew the others.
