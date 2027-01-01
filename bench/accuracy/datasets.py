"""Lumen against the reference tables made with SciPy and Scanpy, one dataset at a time.

    python datasets.py NAME INPUT REFERENCE_FOLDER OUT.json

The input is prepared with NumPy and SciPy exactly as in the reference scripts (m.py, m2.py, hd.py, st_ref.py), so the
numbers below test Lumen's neighbor search, Moran's I, its p-value and the enrichment counts, and nothing else.
"""
import json, sys, time
from pathlib import Path

import anndata as ad, numpy as np, pandas as pd, scanpy as sc
from scipy import sparse, stats
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import lumen as lm
from lumen.graph import Graph, Grid

name, source, reference, out = sys.argv[1:5]
ref = Path(reference)
label = dict(imc="cell type", seqfish="celltype_mapped_refined", merfish="Cell_class", slideseq="cluster", mibitof="Cluster", cosmx="Cluster", starmap="Cell type", stereo="annotation", **{"4i": "cluster"}).get(name)
section, grid4 = None, None
if name == "xenium":
    a = sc.read_10x_h5(f"{source}/m.h5"); c = pd.read_csv(f"{source}/cells.csv.gz").set_index("cell_id"); c.index = c.index.astype(str)
    a.obsm["spatial"] = c.loc[a.obs_names, ["x_centroid", "y_centroid"]].to_numpy(float); a = a[np.asarray(a.X.sum(1)).ravel() >= 20].copy()
    sc.pp.normalize_total(a, target_sum=100); sc.pp.log1p(a); x = a.X
elif name == "hd":
    a = sc.read_10x_h5(f"{source}/filtered_feature_bc_matrix.h5"); a.var_names_make_unique(); p = pd.read_parquet(f"{source}/spatial/tissue_positions.parquet").set_index("barcode").loc[a.obs_names]
    grid4 = p[["array_row", "array_col"]].to_numpy(); ok = np.asarray(a.X.sum(1)).ravel() >= 50; a, grid4 = a[ok].copy(), grid4[ok]; a = a[:, a.X.getnnz(0) >= 10].copy()
    sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a); x = a.X
elif name == "stereo":
    a = ad.read_h5ad(source); m = (a.layers["counts"] if "counts" in a.layers else a.X).tocsr().astype("f4"); total = np.asarray(m.sum(1)).ravel(); keep = m.getnnz(0) >= 10; a = a[:, keep].copy()
    x = (sparse.diags((1e4 / np.maximum(total, 1)).astype("f4")) @ m[:, keep]).tocsr(); x.data = np.log1p(x.data)
    xy = np.asarray(a.obsm["spatial"], float); g = np.round(xy - xy.min(0)).astype("i8"); step = [np.diff(np.unique(g[:, i])).min() for i in (0, 1)]; grid4 = np.round((xy - xy.min(0)) / step).astype("i8")
else:
    a = ad.read_h5ad(source)
    if name == "mibitof": a = a.raw.to_adata() if a.raw is not None else a
    a.var_names_make_unique(); x = np.asarray(a.X.toarray() if sparse.issparse(a.X) else a.X, float)
    if name == "merfish": ok = ~np.isnan(x).any(0); x, a = np.log1p(x[:, ok]), a[:, ok].copy(); section = a.obs.Bregma.astype(float).to_numpy()
    if name == "mibitof": section = a.obs.library_id.astype(str).to_numpy()
    if name == "seqfish": x = np.log1p(x)
    if name == "imc": x = np.arcsinh(x)
    if name in ("cosmx", "starmap"): t = x.sum(1); x = np.log1p(x / np.maximum(t, 1)[:, None] * np.median(t))
n = a.n_obs; R = dict(dataset=name, observations=n)

if grid4 is None:
    xy = np.asarray(a.obsm["spatial"], float)[:, :2]; ours, scipy_ = np.empty((n, 6), int), np.empty((n, 6)); t0 = 0
    for s in [None] if section is None else np.unique(section):
        i = np.arange(n) if s is None else np.flatnonzero(section == s); t = time.perf_counter(); j, d = Grid(xy[i]).knn(6); t0 += time.perf_counter() - t
        ours[i] = i[j]; dist, tree = cKDTree(xy[i]).query(xy[i], 7); scipy_[i] = dist[:, 1:]
    near = np.empty((n, 6), int)
    for v in [None] if section is None else np.unique(section): i = np.arange(n) if v is None else np.flatnonzero(section == v); near[i] = i[cKDTree(xy[i]).query(xy[i], 7)[1][:, 1:]]
    R["points with another neighbor at the same distance"] = int((np.sort(near, 1) != np.sort(ours, 1)).any(1).sum())
    mine = np.sqrt(((xy[ours] - xy[:, None]) ** 2).sum(2)); R["graph"] = "six nearest neighbors" + ("" if section is None else " within a section"); R["largest neighbor distance difference, relative"] = float((np.abs(np.sort(mine, 1) - scipy_) / np.maximum(scipy_, 1e-12)).max())
    A = sparse.csr_matrix((np.ones(n * 6, "f4"), (np.repeat(np.arange(n), 6), ours.ravel())), (n, n)); W = Graph.of(A).row_standardized()
else:
    i, d = Grid(grid4.astype(float)).radius(1.01)[:2]; A = sparse.csr_matrix((np.ones(len(d), "f4"), d, i), (n, n)); W = Graph.of(A); R["graph"] = "four bins that share an edge"; R["links"] = int(A.nnz)
t = time.perf_counter(); r = lm.spatial.autocorrelation(W, x if sparse.issparse(x) else np.asarray(x, "f4")); R["Moran seconds"] = round(time.perf_counter() - t, 2)
r = pd.DataFrame(r) if not isinstance(r, pd.DataFrame) else r
I = np.asarray(r["I"]); z = np.asarray(r["z_I"] if "z_I" in r else r["z"]); T = pd.read_csv(ref / f"{name}_moran.csv"); names = pd.Index(a.var_names)
if names.is_unique and T.feature.is_unique: at = names.get_indexer(T.feature.astype(str))
else: seen = {}; order = []; where = {}; [where.setdefault(k, []).append(q) for q, k in enumerate(names)]; at = np.array([min(where[f], key=lambda q: abs(I[q] - v)) for f, v in zip(T.feature, T.I)])
assert (at >= 0).all()
if grid4 is None and R["points with another neighbor at the same distance"]:
    V = Graph.of(sparse.csr_matrix((np.ones(n * 6, "f4"), (np.repeat(np.arange(n), 6), near.ravel())), (n, n))).row_standardized(); I2 = np.asarray(pd.DataFrame(lm.spatial.autocorrelation(V, x if sparse.issparse(x) else np.asarray(x, "f4")))["I"]); R["Moran's I on SciPy's graph, largest difference"] = float(np.abs(I2[at] - T.I).max())
p = stats.norm.sf(z[at]); q = stats.false_discovery_control(p); R |= {"features compared": len(T), "Moran's I, largest difference": float(np.abs(I[at] - T.I).max()), "p, largest difference": float(np.abs(p - T.p).max()), "features with q < 0.05, reference": int((T.q < .05).sum()), "features with q < 0.05, Lumen": int((q < .05).sum()), "features on the other side of 0.05": int(((q < .05) != (T.q < .05)).sum())}
if label:
    cat = pd.Categorical(a.obs[label].astype(str)); m = len(cat.categories); M = sparse.csr_matrix((np.ones(n), (np.arange(n), cat.codes)), (n, m)); exact = (M.T @ A.astype(float) @ M).toarray(); a.obs["g"] = cat
    e = lm.spatial.enrichment(a, "g", permutations=200, graph=A); R["label pairs"] = m * m; R["link counts, largest difference"] = float(np.abs(np.asarray(e["count"]) - exact).max())
    if section is None:
        zr = pd.read_csv(ref / f"{name}_enrichment.csv", index_col=0); zl = e["z"].loc[list(zr.index), list(zr.columns)].to_numpy(); R["enrichment z, correlation (different random permutations)"] = float(np.corrcoef(zl.ravel(), zr.to_numpy().ravel())[0, 1])
        big = np.abs(zr.to_numpy()) > 5; R["pairs with |z| > 5 and the same sign"] = f"{int((np.sign(zl[big]) == np.sign(zr.to_numpy()[big])).sum())} of {int(big.sum())}"
json.dump(R, open(out, "w"), indent=1); print(json.dumps(R, indent=1))
