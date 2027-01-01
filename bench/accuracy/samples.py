"""Differences between samples on the six Xenium brains: Lumen against edgeR, limma and speckle.

    python samples.py BRAINS.h5ad HALLMARK.gmt RSCRIPT OUT.json

BRAINS.h5ad holds raw counts, obs Sample, Genotype, Age and Cluster. Both sides get the same summed counts.
"""
import json, subprocess, sys, tempfile
from pathlib import Path

import anndata as ad, numpy as np, pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import lumen as lm
from lumen import samples as M

source, gmt, rscript, out = sys.argv[1:5]
R_CODE = r"""
suppressMessages({library(limma); library(edgeR); library(speckle)}); options(digits=17)
C <- as.matrix(read.csv('c.csv', row.names=1, check.names=FALSE)); s <- read.csv('s.csv'); g <- factor(s$side); b <- factor(s$age)
d <- calcNormFactors(DGEList(C)); y <- cpm(d, log=TRUE, prior.count=2); write.csv(data.frame(nf=d$samples$norm.factors), 'nf.csv')
T <- as.matrix(read.csv('t.csv', row.names=1, check.names=FALSE)); G <- strsplit(readLines('sets.txt'), '\t'); G <- setNames(lapply(G, function(v) match(v[-1], rownames(C))), sapply(G, `[`, 1))
for (k in 1:2) { X <- if (k == 1) model.matrix(~g) else model.matrix(~g+b)
  f <- eBayes(lmFit(y, X)); write.csv(data.frame(effect=f$coefficients[,2], t=f$t[,2], p=f$p.value[,2], q=p.adjust(f$p.value[,2], 'BH')), paste0('de', k, '.csv'))
  r <- cameraPR(f$t[,2], G, sort=FALSE); write.csv(r, paste0('set', k, '.csv'))
  # the design of propeller.ttest has one column per group
  Z <- if (k == 1) model.matrix(~0+g) else model.matrix(~0+g+b); P <- (T + .5) / rep(colSums(T + .5), each=nrow(T)); pl <- list(Counts=T, TransformedProps=log(P/(1-P)), Proportions=T/rep(colSums(T), each=nrow(T)))
  r <- propeller.ttest(pl, Z, contrasts=c(-1, 1, rep(0, ncol(Z)-2)), robust=FALSE, trend=FALSE, sort=FALSE); write.csv(data.frame(t=r$Tstatistic, p=r$P.Value, q=r$FDR, row.names=rownames(r)), paste0('share', k, '.csv')) }
cat(R.version.string, as.character(packageVersion('edgeR')), as.character(packageVersion('limma')), as.character(packageVersion('speckle')), sep='\n', file='versions.txt')
"""
a = ad.read_h5ad(source); a.layers["counts"] = a.X
sets = {l.split("\t")[0]: l.rstrip("\n").split("\t")[2:] for l in open(gmt)}; gap = lambda x, y: float(np.abs(np.asarray(x, float) - np.asarray(y, float)).max())
with tempfile.TemporaryDirectory() as w:
    w = Path(w); s = a.obs.groupby("Sample", observed=True)[["Genotype", "Age"]].first(); s = s.sort_values("Genotype", key=lambda v: v.astype(str) != "Wild type"); g = (s.Genotype.astype(str) != "Wild type").astype(int).to_numpy()
    code = pd.Categorical(a.obs.Sample.astype(str), list(s.index.astype(str))).codes; c = np.stack([np.asarray(a.X[code == i].sum(0)).ravel() for i in range(len(s))]); lib = c.sum(1)
    keep = ((c / lib[:, None] * 1e6 >= 10 / np.median(lib) * 1e6).sum(0) >= 3) & (c.sum(0) >= 15); genes = a.var_names[keep]
    pd.DataFrame(c[:, keep].T, genes).to_csv(w / "c.csv"); pd.DataFrame(dict(side=g, age=s.Age.astype(str).to_numpy())).to_csv(w / "s.csv", index=False)
    t = pd.crosstab(a.obs.Cluster.astype(str), code); t.to_csv(w / "t.csv")
    up = {v.upper(): v for v in genes}; used = {k: sorted({up[v.upper()] for v in gs if v.upper() in up}) for k, gs in sets.items()}; used = {k: v for k, v in used.items() if len(v) >= 5}; (w / "sets.txt").write_text("".join("\t".join([k, *v]) + "\n" for k, v in used.items()))
    subprocess.run([rscript, "-e", R_CODE], cwd=w, check=True); ver = (w / "versions.txt").read_text().split("\n")
    R = dict(dataset="Xenium, six mouse brain hemispheres (TgCRND8 and wild type at three ages)", cells=a.n_obs, versions=dict(zip(("R", "edgeR", "limma", "speckle"), ver)), samples={str(i): [str(v) for v in r] for i, r in zip(s.index, s.to_numpy())}, tests={})
    R["TMM factors, largest difference"] = gap(M.tmm(c[:, keep]), pd.read_csv(w / "nf.csv").nf)
    for k, block in ((1, None), (2, "Age")):
        kw = {} if block is None else dict(block=block)
        d = M.pseudobulk(a, "Sample", "Genotype", ("Wild type", "TgCRND8"), **kw); r = pd.read_csv(w / f"de{k}.csv", index_col=0).loc[d.gene if "gene" in d else d.index]
        sh = M.shares(a, "Cluster", "Sample", "Genotype", ("Wild type", "TgCRND8"), **kw); rs = pd.read_csv(w / f"share{k}.csv", index_col=0); key = sh.gene if "gene" in sh else sh.index; rs = rs.loc[list(key)]
        cs = M.gene_sets(d, sets).set_index("set"); rc = pd.read_csv(w / f"set{k}.csv", index_col=0).loc[list(cs.index)]
        R["tests"]["~ genotype" if k == 1 else "~ genotype + age"] = {
            "expression (edgeR TMM and log CPM, limma eBayes)": dict(genes=len(d), log2_fold_change=gap(d.log2_fold_change, r.effect), t=gap(d.t, r.t), p=gap(d.p, r.p), q=gap(d.q, r.q), significant_lumen=int((d.q < .05).sum()), significant_reference=int((r.q < .05).sum())),
            "cell groups (speckle propeller.ttest, logit)": dict(groups=len(sh), t=gap(sh.t, rs.t), p=gap(sh.p, rs.p), q=gap(sh.q, rs.q), significant_lumen=int((sh.q < .05).sum()), significant_reference=int((rs.q < .05).sum())),
            "gene sets (limma cameraPR)": dict(sets=len(cs), p=gap(cs.p, rc.PValue), q=gap(cs.q, rc.FDR), significant_lumen=int((cs.q < .05).sum()), significant_reference=int((rc.FDR < .05).sum()))}
        d.to_csv(Path(out).with_name(f"six-brains-expression-{k}.csv"), index=False); sh.to_csv(Path(out).with_name(f"six-brains-cell-groups-{k}.csv"), index=False); cs.to_csv(Path(out).with_name(f"six-brains-gene-sets-{k}.csv"))
json.dump(R, open(out, "w"), indent=1); print(json.dumps(R, indent=1))
