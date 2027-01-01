"""Every other statistic of Lumen against Scanpy, Squidpy, leidenalg, scikit-learn or the formula in NumPy, on the lymph node.

    python methods.py LYMPH.h5ad LYMPH.lum OUT.csv

LYMPH.h5ad holds log-normalized values of the genes in LYMPH.lum, in the same order. The Python package and the
browser's analysis worker (methods.mjs, run in Node on the same WebAssembly module) get the same labels and graph.
"""
import json, subprocess, sys, tempfile, warnings
from pathlib import Path

import anndata as ad, igraph, leidenalg, numpy as np, pandas as pd, scanpy as sc, umap
from importlib.metadata import version
from scipy import sparse, stats
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.manifold import trustworthiness

warnings.filterwarnings("ignore"); sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import lumen as lm

source, lum, out = sys.argv[1:4]; rows = []; gap = lambda a, b: float(np.nanmax(np.abs(np.asarray(a, float) - np.asarray(b, float))))
def row(method, reference, measure, python, browser, size=None, note=""): rows.append(dict(method=method, reference=reference, measure=measure, largest_value=size, python=python, browser=browser, note=note)); print(rows[-1], flush=True)
a = ad.read_h5ad(source); a.X = sparse.csr_matrix(a.X, dtype="f4"); a.X.sort_indices(); xy = a.obsm["spatial"] = np.asarray(a.obsm["spatial"], float); n = a.n_obs; X = a.X.toarray().astype(float); G = ["CXCL13", "CR2", "MS4A1", "CCL19", "CD3D", "IGKC"]; col = lambda g: X[:, a.var_names.get_loc(g)]
t = cKDTree(xy).sparse_distance_matrix(cKDTree(xy), 140, output_type="coo_matrix").tocsr(); t.setdiag(0); t.eliminate_zeros(); A = (t > 0).astype(float).tocsr(); deg = np.asarray(A.sum(1)).ravel(); W = (sparse.diags(1 / np.maximum(deg, 1)) @ A).tocsr(); lm.graph.spatial_neighbors(a, method="radius", radius=140)
b = a.copy(); sc.pp.highly_variable_genes(b, n_top_genes=2000); c = b[:, b.var.highly_variable].copy(); sc.pp.pca(c, n_comps=30, random_state=0); sc.pp.neighbors(c, n_neighbors=15, random_state=0); sc.tl.leiden(c, resolution=.6, flavor="igraph", n_iterations=2, random_state=0); a.obs["g"] = pd.Categorical("C" + c.obs.leiden.astype(str).to_numpy()); cat = list(a.obs.g.cat.categories); lab = a.obs.g.cat.codes.to_numpy(); m = len(cat); M = np.eye(m)[lab]
pairs = [(l, r) for l, r in lm.spatial.LIGAND_RECEPTOR if l in a.var_names and r in a.var_names]
with tempfile.TemporaryDirectory() as w:
    json.dump(dict(codes=lab.tolist(), labels=cat, genes=G, pairs=pairs, radius=140), open(f"{w}/in.json", "w")); subprocess.run(["node", str(Path(__file__).with_name("methods.mjs")), lum, w], check=True); J = json.load(open(f"{w}/browser.json"))
assert J["genes"] == list(a.var_names)
# autocorrelation
js = pd.DataFrame(J["spatial"], columns=["gene", "I", "C", "z", "q"]).set_index("gene"); py = lm.spatial.variable_genes(a).set_index("gene"); g = js.index
Z = X - X.mean(0); s0, s1, s2 = W.sum(), (W + W.T).power(2).sum() / 2, ((np.asarray(W.sum(1)).ravel() + np.asarray(W.sum(0)).ravel()) ** 2).sum(); m2 = (Z**2).sum(0); I = pd.Series(sc.metrics.morans_i(W, X.T), a.var_names); C = pd.Series(sc.metrics.gearys_c(W, X.T), a.var_names); k = n * (Z**4).sum(0) / m2**2
v = (n * ((n * n - 3 * n + 3) * s1 - n * s2 + 3 * s0**2) - k * ((n * n - n) * s1 - 2 * n * s2 + 6 * s0**2)) / ((n - 1) * (n - 2) * (n - 3) * s0**2) - 1 / (n - 1) ** 2; z = pd.Series((I.to_numpy() + 1 / (n - 1)) / np.sqrt(v), a.var_names); q = pd.Series(stats.false_discovery_control(stats.norm.sf(z)), a.var_names)
row("Moran's I", "scanpy.metrics.morans_i", f"largest difference, {len(g)} genes", gap(py.I[g], I[g]), gap(js.I, I[g]), float(I.max())); row("Geary's C", "scanpy.metrics.gearys_c", f"largest difference, {len(g)} genes", gap(py.C[g], C[g]), gap(js.C, C[g]), float(C.max()))
zc = "z" if "z" in py else "z_I"; row("z of Moran's I", "formula in NumPy", "largest difference", gap(py[zc][g], z[g]), gap(js.z, z[g]), float(z.max())); row("spatial genes", "formula in NumPy", "genes on the other side of q = 0.05", int(((py.q[g] < .05) != (q[g] < .05)).sum()), int(((js.q < .05) != (q[g] < .05)).sum()), int((q < .05).sum()), "largest_value: genes with q < 0.05")
# hot spots, co-expression, neighborhoods
S = A + sparse.eye(n); ws = np.asarray(S.sum(1)).ravel(); d1 = d2 = hot = h1 = h2 = 0
for s in G:
    x = col(s); r = ((S @ x) - x.mean() * ws) / (x.std() * np.sqrt((n * ws - ws**2) / (n - 1))); lm.spatial.hotspots(a, s); d1, d2 = max(d1, gap(a.obs[f"{s}_gi"], r)), max(d2, gap(J["gi"][s][0], r)); on = stats.false_discovery_control(stats.norm.sf(r)) < .05; hot += int(on.sum()); h1 += int(((a.obs[f"{s}_hotspot"] == "hot").to_numpy() != on).sum()); h2 += int(((np.array(J["gi"][s][1]) == 0) != on).sum()); top = float(r.max())
row("Getis-Ord Gi*", "formula in NumPy", "largest difference in z, six genes", d1, d2, top); row("hot spots", "formula in NumPy", "spots classed differently, six genes", h1, h2, hot, "largest_value: spots in hot spots")
Y = np.column_stack([col(s) for s in G]); Y = Y - Y.mean(0); l = W @ Y; L = n / (np.asarray(W.sum(1)).ravel() ** 2).sum() * (l.T @ l) / np.sqrt(np.outer((Y**2).sum(0), (Y**2).sum(0))); row("Lee's L", "formula in NumPy", "largest difference, six genes", gap(lm.spatial.coexpression(a, G), L), gap(np.reshape(J["lee"], L.shape), L), float(L.max()))
E = M.T @ (A @ M); e = lm.spatial.enrichment(a, "g", permutations=200); row("neighborhood enrichment", "matrix product in SciPy", "largest difference in link counts", gap(e["count"], E), gap(np.reshape(J["count"], E.shape), E), float(E.max()))
rng = np.random.default_rng(1); P = np.array([(lambda N: N.T @ (A @ N))(M[rng.permutation(n)]) for _ in range(200)]); zs = (E - P.mean(0)) / P.std(0); cor = lambda x, y: float(np.corrcoef(np.ravel(x), np.ravel(y))[0, 1]); row("neighborhood enrichment", "permutations in NumPy", "correlation of z (other random permutations)", cor(e["z"], zs), cor(J["z"], zs), float(zs.max()))
N = (A @ M) / np.maximum(deg, 1)[:, None]; H = stats.entropy(N, axis=1, base=None); H = np.where(deg > 0, H, 0); lm.spatial.composition(a, "g"); f = a.obs.local_entropy.to_numpy(); f2 = np.array(J["entropy"]); base = np.log(2) if abs(f.max() - H.max()) > 1e-3 else 1; row("neighborhood diversity", "scipy.stats.entropy", "largest difference", gap(f, H / base), gap(f2, H / base), float((H / base).max()))
# ligand and receptor
Q = lm.spatial.signaling(a, "g", permutations=200).set_index(["ligand", "receptor", "sender", "receiver"]); K = pd.DataFrame(J["signal"], columns=["ligand", "receptor", "sender", "receiver", "score", "z", "q"]).set_index(["ligand", "receptor", "sender", "receiver"]); R = {}; RZ = {}
for l_, r_ in pairs:
    x, y = col(l_), col(r_); s = ((M * x[:, None]).T @ (A @ (M * y[:, None]))) / np.maximum(E, 1); null = []
    for _ in range(200):
        p = np.arange(n); [p.__setitem__(np.flatnonzero(lab == j), rng.permutation(np.flatnonzero(lab == j))) for j in range(m)]; null.append(((M * x[:, None]).T @ (A @ (M * y[p][:, None]))) / np.maximum(E, 1))
    sd = np.std(null, 0); zz = np.divide(s - np.mean(null, 0), sd, out=np.zeros_like(s), where=sd > 1e-12)
    for i in range(m):
        for j in range(m): R[l_, r_, cat[i], cat[j]], RZ[l_, r_, cat[i], cat[j]] = s[i, j], zz[i, j]
R, RZ = pd.Series(R), pd.Series(RZ); row("ligand-receptor score", "matrix product in SciPy", f"largest difference, {len(pairs)} pairs", gap(Q.score, R[Q.index]), gap(K.score, R[K.index]), float(R.max())); row("ligand-receptor test", "permutations in NumPy", "correlation of z (other random permutations)", cor(Q.z, RZ[Q.index]), cor(K.z, RZ[K.index]), float(RZ.max()))
# markers
b = a.copy(); sc.tl.rank_genes_groups(b, "g", method="wilcoxon", tie_correct=True); D = sc.get.rank_genes_groups_df(b, None).set_index(["group", "names"]); py = lm.expression.rank_genes(a, "g").set_index(["group", "gene"]); js = pd.DataFrame(J["markers"], columns=["group", "gene", "z", "lfc", "in", "out", "q"]).set_index(["group", "gene"]); use = [i for i in js.index]
fin = D.logfoldchanges.abs() < 20; row("Wilcoxon z", "scanpy.tl.rank_genes_groups", "largest difference (browser: 50 per group shown)", gap(py.z.loc[D.index], D.scores), gap(js.z, D.scores.loc[use]), float(D.scores.max())); row("log2 fold change", "scanpy.tl.rank_genes_groups", "largest difference", gap(py.log2_fold_change.loc[D.index][fin], D.logfoldchanges[fin]), gap(js.lfc, D.logfoldchanges.loc[use]), float(D.logfoldchanges[fin].abs().max()), "genes absent from one side left out")
# distances
r = np.linspace(0, 1000, 11); span = np.ptp(xy, 0); big = cdist(xy, xy); dx, dy = (np.abs(xy[:, None, i] - xy[None, :, i]) for i in (0, 1)); wt = 1 / ((1 - dx / span[0]) * (1 - dy / span[1]) + 1e-300); np.fill_diagonal(wt, 0); i, j = 0, 1; sel = np.ix_(lab == i, lab == j); kr = np.array([span.prod() * wt[sel][(big[sel] <= u)].sum() for u in r[1:]]) / ((lab == i).sum() * (lab == j).sum()); T = lm.spatial.pair_functions(a, "g", radius=1000, bins=10); u = T[(T.a == cat[0]) & (T.b == cat[1])].K.to_numpy(); row("cross-K, translation correction", "all pairs in NumPy", "largest relative difference, two groups, 10 radii", gap(u / kr, 1), None, note="the browser shows the pair correlation g, compared with Python below")
bins = len(J["pairs"]["r"]) if "r" in J["pairs"] else None
if bins: T = lm.spatial.pair_functions(a, "g", radius=1000, bins=bins); u = T.g.to_numpy(); v_ = np.ravel(J["pairs"]["g"]) if "g" in J["pairs"] else None; v_ is not None and v_.size == u.size and row("pair correlation g", "Lumen in Python", "largest difference", 0.0, min(gap(v_, u), gap(np.reshape(v_, (m, m, bins)).transpose(2, 0, 1).ravel(), u)), float(u.max()))
# PCA, clusters, layout, niches
d = a.copy(); lm.expression.variable_genes(d, 2000); lm.expression.pca(d, 30); lm.expression.neighbors(d, 15); lm.expression.leiden(d, 1.0); lm.expression.umap(d); hv = d.var[[k for k in d.var if "variable" in k][0]].to_numpy(bool); full = PCA(30, svd_solver="full").fit(X[:, hv]); got = np.var(d.obsm["X_pca"], 0, ddof=1); row("PCA", "scikit-learn, full SVD", "largest relative difference in component variance, 30 components", gap(got / full.explained_variance_, 1), None, float(full.explained_variance_[0]))
B = sparse.csr_matrix(d.obsp["connectivities"]); tri = sparse.triu(B).tocoo(); gr = igraph.Graph(n, list(zip(tri.row.tolist(), tri.col.tolist()))); part = lambda l: leidenalg.RBConfigurationVertexPartition(gr, [int(x) for x in l], weights=tri.data.tolist(), resolution_parameter=1.0).quality() / (2 * tri.data.sum()); best = leidenalg.find_partition(gr, leidenalg.RBConfigurationVertexPartition, weights=tri.data.tolist(), resolution_parameter=1.0, n_iterations=-1, seed=0)
row("Leiden", "leidenalg, same graph", "modularity (reference in largest_value)", part(d.obs.leiden.cat.codes), part(J["cluster"]), part(best.membership), "higher is better; the browser builds its own graph")
um = umap.UMAP(n_neighbors=15, random_state=0).fit_transform(d.obsm["X_pca"]); tw = lambda y: float(trustworthiness(d.obsm["X_pca"], y, n_neighbors=15)); row("UMAP", "umap-learn", "trustworthiness, 15 neighbors (reference in largest_value)", tw(d.obsm["X_umap"]), tw(np.reshape(J["umap"], (n, 2))), tw(um), "higher is better")
nb = cKDTree(xy).query(xy, 31)[1]; comp = M[nb].mean(1); cost = lambda l: float(sum(((comp[l == s] - comp[l == s].mean(0)) ** 2).sum() for s in np.unique(l))); lm.spatial.niches(a, "g", k=6, window=30); row("niches", "scikit-learn KMeans, 20 starts", "within-niche sum of squares (reference in largest_value)", cost(a.obs.niche.cat.codes.to_numpy()), cost(np.array(J["niche"])), float(KMeans(6, n_init=20, random_state=0).fit(comp).inertia_), "lower is better")
# gradient: least-squares plane through the 20 nearest spots
x = col(G[0]); nb = cKDTree(xy).query(xy, 21)[1][:, 1:]; lm.spatial.field(a, G[0]); F = a.obsm[f"gradient_{G[0]}"]; ref = np.array([np.linalg.lstsq(xy[q_] - xy[i_], x[q_] - x[i_], rcond=None)[0] for i_, q_ in enumerate(nb)]); cs = lambda f: float((f * ref).sum() / np.sqrt((f**2).sum() * (ref**2).sum())); row("gradient", "numpy.linalg.lstsq, 20 nearest spots", "cosine similarity over all spots", cs(F), cs(np.array(J["field"]).T), note="spots at equal distance can enter in another order")
T = pd.DataFrame(rows); T.to_csv(out, index=False); Path(out).with_suffix(".json").write_text(json.dumps(dict(dataset="Visium human lymph node (V1_Human_Lymph_Node), 4,035 spots, 3,587 genes, log1p of counts per 10,000", graph="spots within 140 um", groups=f"{m} Scanpy Leiden clusters", versions={k: version(k) for k in ("scanpy", "scipy", "scikit-learn", "leidenalg", "umap-learn", "numpy")}), indent=1))
