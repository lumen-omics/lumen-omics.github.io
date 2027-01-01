"""Simulations with a known answer.

    python run.py PART OUT_FOLDER [REPEATS]      PART: null spatial domains clusters samples shares contact batch

Each part writes PART.csv with one row per repeat and setting. Seeds are the repeat numbers.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1"); os.environ.setdefault("OMP_NUM_THREADS", "1")
import sys, time, warnings
from pathlib import Path

import numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings("ignore")
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import lumen as lm
from lumen import simulate as sim, spatial as sp, samples as sa, expression as ex, graph as gr

lm.kernels.set_threads(1)
part, out = sys.argv[1], Path(sys.argv[2]); repeats = int(sys.argv[3]) if len(sys.argv) > 3 else 20
rows, began = [], time.time()
ari = lambda a, x, y: sa.agreement(a.obs[x], a.obs[y])["ari"]


def rates(p, q, true):
    hit = np.asarray(q) < 0.05; true = np.asarray(true, bool)
    return dict(power=hit[true].mean() if true.any() else np.nan, fdr=(hit & ~true).sum() / max(hit.sum(), 1), found=int(hit.sum()), false_rate_p05=(np.asarray(p)[~true] < 0.05).mean())


def prepare(a, pcs=20):
    a.layers["counts"] = a.X.copy(); ex.normalize(a); ex.pca(a, pcs, use_variable=False); return a


def null():
    """No structure at all: every p-value should be below 0.05 in one case of twenty."""
    for s in range(repeats):
        a = sim.tissue(3000, 400, types=6, purity=0, markers=10, fold=3, spatial_genes=0, seed=s); gr.spatial_neighbors(a); ex.normalize(a)
        t = sp.variable_genes(a); rows.append(dict(test="Moran's I", seed=s, tests=len(t), below=(t.p < 0.05).mean(), fdr_hits=int((t.q < 0.05).sum())))
        rows.append(dict(test="Geary's C", seed=s, tests=len(t), below=(t.p_geary < 0.05).mean(), fdr_hits=int((lm.expression.bh(t.p_geary) < 0.05).sum())))
        e = sp.enrichment(a, "cell_type", 999, s); u = np.triu_indices(6)
        for k, n in (("p_enriched", "Neighborhoods, more"), ("p_depleted", "Neighborhoods, less")):
            v = e[k].to_numpy()[u]; rows.append(dict(test=n, seed=s, tests=len(v), below=(v < 0.05).mean(), fdr_hits=int((ex.bh(v) < 0.05).sum())))
        pairs = [(f"Gene{100 + 2 * i}", f"Gene{101 + 2 * i}") for i in range(8)]
        for kind in ("within", "labels"):
            r = sp.signaling(a, "cell_type", pairs, 499, kind, s); rows.append(dict(test=f"Signaling, null {kind}", seed=s, tests=len(r), below=(r.p < 0.05).mean(), fdr_hits=int((r.q < 0.05).sum())))
        a.obs["v"] = np.random.default_rng(s).normal(size=a.n_obs); sp.hotspots(a, "v"); rows.append(dict(test="Hot spots", seed=s, tests=a.n_obs, below=(stats.norm.sf(a.obs["v_gi"]) < 0.05).mean(), fdr_hits=int((a.obs["v_hotspot"] == "hot").sum())))


def spatial():
    """Genes that rise across layers in every cell type. Types are mixed, so nothing else is spatial."""
    for fold in (1.1, 1.2, 1.35, 1.5, 2.0):
        for depth in (200, 1000):
            for s in range(repeats):
                a = sim.tissue(3000, 400, purity=0, markers=10, spatial_genes=40, spatial_fold=fold, depth=depth, seed=s); gr.spatial_neighbors(a); ex.normalize(a)
                t = sp.variable_genes(a); rows.append(dict(fold=fold, depth=depth, seed=s, **rates(t.p, t.q, a.var.role.reindex(t.gene) == "spatial")))


def domains():
    """Layers that differ in their mixture of cell types only, with the number of layers given."""
    for purity in (0.2, 0.4, 0.6, 0.8):
        for s in range(repeats):
            a = prepare(sim.tissue(3000, 400, purity=purity, fold=3, depth=500, spatial_genes=0, seed=s)); gr.spatial_neighbors(a)
            for w in (0.0, 0.2, 0.5, 0.8):
                sa.domains(a, w, k=4, key="d", seed=s); rows.append(dict(purity=purity, method=f"Domains, weight {w}", seed=s, ari=ari(a, "d", "domain")))
            sp.niches(a, "cell_type", 4, seed=s); rows.append(dict(purity=purity, method="Niches, true cell types", seed=s, ari=ari(a, "niche", "domain")))
            sp.niches(a, None, 4, features="X_pca", seed=s); rows.append(dict(purity=purity, method="Niches, components", seed=s, ari=ari(a, "niche", "domain")))


def clusters():
    """Cell types from the counts alone."""
    for fold in (1.5, 2.0, 3.0, 4.0):
        for depth in (200, 1000):
            for s in range(repeats):
                a = prepare(sim.tissue(3000, 400, purity=0.5, fold=fold, depth=depth, spatial_genes=0, seed=s)); ex.neighbors(a, seed=s); ex.leiden(a, 1.0, seed=s)
                rows.append(dict(fold=fold, depth=depth, seed=s, ari=ari(a, "leiden", "cell_type"), groups=a.obs["leiden"].nunique(), true_groups=6))


def samples():
    """Differential expression: samples as replicates, and single cells as if they were replicates."""
    for each in (3, 5, 8):
        for effect in (1.0, 1.5, 2.0):
            for s in range(repeats):
                a = sim.samples(each, 200, 1000, 50, effect, seed=s); a.layers["counts"] = a.X.copy(); true = pd.Series(a.var.log2_fold_change != 0, a.var_names)
                r = sa.pseudobulk(a, "sample", "condition", ("A", "B"), layer="counts"); rows.append(dict(each=each, effect=effect, method="Samples", seed=s, **rates(r.p, r.q, true.loc[r.index if r.index[0] in true.index else r.gene])))
                ex.normalize(a); c = (a.obs["condition"] == "B").to_numpy(); x = a.X.toarray()
                p = stats.ranksums(x[c], x[~c]).pvalue if False else stats.mannwhitneyu(x[c], x[~c], method="asymptotic").pvalue
                p = np.nan_to_num(p, nan=1.0); rows.append(dict(each=each, effect=effect, method="Cells", seed=s, **rates(p, ex.bh(p), true)))


def shares():
    """One cell type with other odds in condition B."""
    for each in (3, 5, 8):
        for share in (1.0, 2.0, 3.0):
            for s in range(repeats * 5):
                a = sim.samples(each, 300, 90, 0, 1, share=share, types=4, seed=s); r = sa.shares(a, "cell_type", "sample", "condition", ("A", "B")); i = r.index if "Type 1" in r.index else r.iloc[:, 0]
                p = r["p"].to_numpy()[np.asarray(i) == "Type 1"][0] if "Type 1" in list(i) else r.set_index(r.columns[[c for c in range(r.shape[1]) if "Type 1" in r.iloc[:, c].astype(str).tolist()][0]]).loc["Type 1", "p"]
                rows.append(dict(each=each, share=share, seed=s, detected=p < 0.05))


def contact():
    """Ligand raised where the partner type touches. Five true pairs and five decoys made of ordinary genes."""
    for fold in (1.0, 1.5, 2.0, 3.0):
        for s in range(repeats):
            a = sim.tissue(3000, 400, types=4, purity=0.3, markers=10, spatial_genes=0, pairs=5, pair_fold=fold, seed=s); gr.spatial_neighbors(a); ex.normalize(a)
            pairs = [(f"Ligand{i}", f"Receptor{i}") for i in range(1, 6)] + [(f"Gene{200 + 2 * i}", f"Gene{201 + 2 * i}") for i in range(5)]
            for kind in ("within", "labels"):
                r = sp.signaling(a, "cell_type", pairs, 999, kind, s); true = r.ligand.str.startswith("Ligand") & (r.sender == "Type 1") & (r.receiver == "Type 2")
                rows.append(dict(fold=fold, null=kind, seed=s, **rates(r.p, r.q, true)))


def batch():
    """Samples with a technical shift that also differs between cell types."""
    for size in (0.0, 0.3, 0.6):
        for s in range(repeats):
            a = prepare(sim.samples(2, 500, 1000, 0, 1, between=0, batch=size, fold=3, seed=s)); 
            for method in ("None", "Harmony"):
                basis = "X_pca"
                if method == "Harmony":
                    sa.harmony(a, "sample", key="X_h", seed=s); basis = "X_h"
                ex.neighbors(a, basis=basis, seed=s); ex.leiden(a, 1.0, key="l", seed=s); mix = sa.mixing(a.obsm["knn_indices"], a.obs["sample"].cat.codes.to_numpy())
                rows.append(dict(shift=size, method=method, seed=s, ari=ari(a, "l", "cell_type"), mixing=float(np.mean(mix)) if not isinstance(mix, dict) else mix, groups=a.obs["l"].nunique()))


globals()[part]()
out.mkdir(parents=True, exist_ok=True); t = pd.DataFrame(rows); t.to_csv(out / f"{part}.csv", index=False)
by = [c for c in ("test", "fold", "depth", "purity", "each", "effect", "share", "shift", "null", "method") if c in t and part != "x"]
print(part, round(time.time() - began), "s"); print(t.drop(columns="seed").groupby(by).mean(numeric_only=True).round(3).to_string())
