"""Spatial statistics: autocorrelation, hotspots, cell-type organization, signaling,
niches, distances, paths and fields. Every function works in 2D and 3D."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse, stats

from .expression import bh, column, csr, labels
from .graph import Graph, Grid, coordinates, kmeans, spatial_graph
from .kernels import K, blocks, workers
from .record import recorded


def _merge(parts):
    return [sum(p[i] for p in parts) for i in range(len(parts[0]))]


def _permutations(n, task):
    """Split permutations over threads. Every permutation has its own random stream."""
    return blocks(n, task, least=1)


# ------------------------------------------------------------------ autocorrelation


def autocorrelation(graph, x, block=256):
    """Moran's I, Geary's C and randomisation z-scores for the columns of ``x``."""
    g = Graph.of(graph)
    n, m = x.shape
    if n != g.n:
        raise ValueError("Graph and matrix have different numbers of rows.")
    mom = np.empty(3)
    K.graph_moments(n, g.ip, g.ix, g.w, np.empty(n), mom)
    s0, s1, s2 = mom
    I, C, b2 = np.empty(m), np.empty(m), np.empty(m)
    if sparse.issparse(x):
        x = x.tocsc()

    def run(lo, hi):
        part = x[:, lo:hi]
        part = part.toarray().T if sparse.issparse(part) else np.asarray(part).T
        out = [np.empty(hi - lo) for _ in range(3)]
        K.autocorrelation(0, hi - lo, n, g.ip, g.ix, g.w, s0, np.ascontiguousarray(part, "f4").ravel(), *out)
        I[lo:hi], C[lo:hi], b2[lo:hi] = out

    workers(range(0, m, block), lambda lo: run(lo, min(m, lo + block)))
    e = -1 / (n - 1)
    w2 = s0 * s0
    vi = (n * ((n * n - 3 * n + 3) * s1 - n * s2 + 3 * w2) - b2 * ((n * n - n) * s1 - 2 * n * s2 + 6 * w2)) / (
        (n - 1) * (n - 2) * (n - 3) * w2
    ) - e * e
    vc = (
        (n - 1) * s1 * (n * n - 3 * n + 3 - (n - 1) * b2)
        - (n - 1) * s2 * (n * n + 3 * n - 6 - (n * n - n + 2) * b2) / 4
        + w2 * (n * n - 3 - (n - 1) ** 2 * b2)
    ) / (n * (n - 2) * (n - 3) * w2)
    ok = b2 > 0
    zi = np.divide(I - e, np.sqrt(np.maximum(vi, 0)), out=np.zeros(m), where=ok & (vi > 0))
    zc = np.divide(1 - C, np.sqrt(np.maximum(vc, 0)), out=np.zeros(m), where=ok & (vc > 0))
    return pd.DataFrame({"I": I, "z": zi, "p": stats.norm.sf(zi), "C": C, "z_geary": zc, "p_geary": stats.norm.sf(zc)})


@recorded
def variable_genes(a, genes=None, permutations=0, seed=0, layer=None, graph=None, standardize=True):
    """Spatially variable genes by Moran's I and Geary's C.

    Weights are row-standardized by default. ``p`` and ``p_geary`` are one-sided
    (positive autocorrelation) under randomisation, with Benjamini-Hochberg ``q``.
    With ``permutations`` the column ``p_permutation`` holds (1 + hits) / (1 + permutations).
    The table is sorted by I and stored in ``uns["spatial_genes"]``.
    """
    g = spatial_graph(a, graph)
    g = g.row_standardized() if standardize else g
    names = list(a.var_names if genes is None else genes)
    x = (a.layers[layer] if layer else a.X)[:, a.var_names.get_indexer(names)]
    t = autocorrelation(g, x)
    t.insert(0, "gene", names)
    t["q"] = bh(t["p"])
    if permutations:
        x = x.tocsc() if sparse.issparse(x) else np.asarray(x)
        ps = []
        s0 = float(g.w.sum(dtype="f8"))
        for j in range(len(names)):
            v = x[:, [j]].toarray().ravel() if sparse.issparse(x) else x[:, j]
            null = moran_null(g, v, permutations, seed) / s0
            ps.append((1 + (null >= t["I"][j]).sum()) / (1 + permutations))
        t["p_permutation"] = ps
    t = t.sort_values("I", ascending=False, kind="stable").reset_index(drop=True)
    a.uns["spatial_genes"] = t
    return t


def moran_null(graph, x, permutations=999, seed=0):
    """Moran's I times S0 of ``permutations`` random relabelings of one column."""
    g = Graph.of(graph)
    z = np.asarray(x, "f8")
    z = z - z.mean()
    scale = g.n / (z**2).sum()
    zf = np.ascontiguousarray(z, "f4")
    out = np.empty(permutations)
    _permutations(permutations, lambda lo, hi: K.moran_null(lo, hi, seed, g.n, g.ip, g.ix, g.w, zf, np.empty(g.n, "i4"), np.empty(g.n, "f4"), out))
    return out * scale


@recorded
def hotspots(a, feature, alpha=0.05, graph=None, layer=None):
    """Getis-Ord Gi* with binary weights that include the point itself.

    Writes ``obs["<feature>_gi"]`` (z-score) and ``obs["<feature>_hotspot"]`` with
    the labels hot, cold and none at a one-sided BH q below ``alpha``.
    """
    g = spatial_graph(a, graph).binary()
    x = column(a, feature, layer)
    z, local = np.empty(g.n), np.empty(g.n)
    K.local_statistics(0, g.n, g.n, g.ip, g.ix, g.w, x, z, local)
    hot, cold = bh(stats.norm.sf(z)) < alpha, bh(stats.norm.cdf(z)) < alpha
    a.obs[f"{feature}_gi"] = z
    a.obs[f"{feature}_hotspot"] = pd.Categorical(np.select([hot, cold], ["hot", "cold"], "none"), ["hot", "cold", "none"])
    return a.obs[[f"{feature}_gi", f"{feature}_hotspot"]]


@recorded
def local_moran(a, feature, permutations=999, alpha=0.05, seed=0, graph=None, layer=None):
    """Local Moran's I with conditional permutation and the four LISA classes.

    HH and LL are clusters of high and low values. HL and LH are spatial outliers.
    """
    g = spatial_graph(a, graph).row_standardized()
    x = column(a, feature, layer)
    n = g.n
    gi, local = np.empty(n), np.empty(n)
    K.local_statistics(0, n, n, g.ip, g.ix, g.w, x, gi, local)
    z = x.astype("f8") - x.mean(dtype="f8")
    scale = 1 / (z**2).mean()
    zf = z.astype("f4")
    p = np.empty(n)
    # Blocks start from a fresh pool, so their edges are fixed for reproducibility.
    edges = np.linspace(0, n, 33).astype(int)
    workers(
        [(lo, hi) for lo, hi in zip(edges, edges[1:]) if hi > lo],
        lambda s: K.local_moran_null(s[0], s[1], seed, permutations, n, g.ip, g.w, zf, local, scale, np.empty(n, "i4"), p),
    )
    lag = np.empty(n, "f4")
    K.spatial_lag(0, n, g.ip, g.ix, g.w, zf, 0.0, 0, lag)
    q = bh(p)
    lisa = np.where(z > 0, np.where(lag > 0, "HH", "HL"), np.where(lag > 0, "LH", "LL")).astype(object)
    lisa[(q >= alpha) | (g.degree == 0)] = "none"
    a.obs[f"{feature}_local_i"] = local
    a.obs[f"{feature}_local_p"] = p
    a.obs[f"{feature}_lisa"] = pd.Categorical(lisa, ["HH", "LL", "HL", "LH", "none"])
    return a.obs[[f"{feature}_local_i", f"{feature}_local_p", f"{feature}_lisa"]]


def lag_matrix(graph, x, own=0.0, mean=True):
    """Neighbor average (or weighted sum) of each column of a dense matrix."""
    g = Graph.of(graph)
    x = np.asarray(x.toarray() if sparse.issparse(x) else x)
    out = np.empty(x.shape, "f4")

    def run(j):
        o = np.empty(g.n, "f4")
        K.spatial_lag(0, g.n, g.ip, g.ix, g.w, np.ascontiguousarray(x[:, j], "f4"), own, int(mean), o)
        out[:, j] = o

    workers(range(x.shape[1]), run)
    return out


@recorded
def smooth(a, rounds=1, own=1.0, layer="smoothed", graph=None):
    """Average expression over each point and its neighbors, for display only."""
    g = spatial_graph(a, graph)
    x = a.X
    for _ in range(rounds):
        x = lag_matrix(g, x, own)
    a.layers[layer] = x


@recorded
def coexpression(a, genes, graph=None):
    """Lee's L, a bivariate spatial correlation, for every pair of genes."""
    g = spatial_graph(a, graph).row_standardized()
    x = np.column_stack([column(a, k) for k in genes]).astype("f8")
    x -= x.mean(0)
    lag = lag_matrix(g, x, mean=False).astype("f8")
    lag_c = lag
    den = np.sqrt((x**2).sum(0))
    row = np.bincount(np.repeat(np.arange(g.n), g.degree), g.w, g.n)
    L = g.n / (row**2).sum() * (lag_c.T @ lag_c) / np.outer(den, den)
    return pd.DataFrame(L, list(genes), list(genes))


# ------------------------------------------------------------------ cell types


@recorded
def enrichment(a, group, permutations=1000, seed=0, graph=None):
    """Neighborhood enrichment: edge counts between labels against label permutations.

    Returns a dict of data frames: ``count``, ``z``, ``p_enriched`` and ``p_depleted``.
    """
    g = spatial_graph(a, graph)
    lab, names = labels(a, group)
    m = len(names)
    obs = np.zeros(m * m, "i8")
    K.edge_counts(0, g.n, g.ip, g.ix, lab, m, obs)

    def run(lo, hi):
        out = np.zeros(m * m), np.zeros(m * m), np.zeros(m * m, "i8")
        K.edge_null(lo, hi, seed, g.n, g.ip, g.ix, lab, m, obs, np.empty(g.n, "i4"), np.empty(m * m, "i8"), *out)
        return out

    s, q, ge = _merge(_permutations(permutations, run))
    mean = s / permutations
    sd = np.sqrt(np.maximum(q / permutations - mean**2, 0))
    z = np.divide(obs - mean, sd, out=np.zeros(m * m), where=sd > 0)
    # Permutations equal to the observed count are included in both tails.
    table = {
        "count": obs,
        "z": z,
        "p_enriched": (ge + 1) / (permutations + 1),
    }
    table["p_depleted"] = np.minimum(1, (permutations - ge + 1) / (permutations + 1))
    out = {k: pd.DataFrame(v.reshape(m, m), names, names) for k, v in table.items()}
    a.uns[f"{group}_nhood_enrichment"] = {"zscore": out["z"].to_numpy(), "count": out["count"].to_numpy()}
    return out


@recorded
def composition(a, group, graph=None, include_self=False, key="composition"):
    """Label fractions among neighbors, with Shannon entropy and Simpson diversity."""
    g = spatial_graph(a, graph)
    lab, names = labels(a, group)
    m = len(names)
    out = np.empty((g.n, m), "f4")
    blocks(g.n, lambda lo, hi: K.composition(lo, hi, g.ip, g.ix, lab, m, int(include_self), out))
    h, s = np.empty(g.n, "f4"), np.empty(g.n, "f4")
    blocks(g.n, lambda lo, hi: K.diversity(lo, hi, m, out, h, s))
    a.obsm[key] = out
    a.obs["local_entropy"] = h
    a.obs["local_simpson"] = np.where(g.degree > 0, s, 0)
    a.obs["boundary_fraction"] = np.where(g.degree > 0, 1 - out[np.arange(g.n), lab], 0) if not include_self else np.nan
    return pd.DataFrame(out, a.obs_names, names)


@recorded
def niches(a, group=None, k=6, window=30, basis="spatial", features=None, key="niche", seed=0, restarts=8):
    """Tissue niches from the make-up of each point's ``window`` nearest points.

    With ``group`` the make-up is the fraction of each label. With ``features`` (an
    ``obsm`` key such as ``X_pca`` or a foundation-model embedding) it is the mean vector.
    """
    grid = Grid(coordinates(a, basis))
    idx, _ = grid.knn(min(window, a.n_obs - 1))
    n = a.n_obs
    full = np.column_stack([np.arange(n), idx]).astype("i4")
    g = Graph(np.arange(0, full.size + 1, full.shape[1], dtype="i8"), np.ascontiguousarray(full.ravel()), np.ones(full.size, "f4"))
    if features is not None:
        x = lag_matrix(g, np.asarray(a.obsm[features], "f4"))
        names = [f"{features}_{i}" for i in range(x.shape[1])]
    else:
        lab, names = labels(a, group)
        x = np.empty((n, len(names)), "f4")
        K.composition(0, n, g.ip, g.ix, lab, len(names), 0, x)
    lab, center, _ = kmeans(x, k, seed=seed, restarts=restarts)
    size = np.bincount(lab, minlength=k)
    rank = np.empty(k, int)
    rank[np.argsort(-size, kind="stable")] = np.arange(k)
    a.obs[key] = pd.Categorical([f"N{i + 1}" for i in rank[lab]], [f"N{i + 1}" for i in range(k)])
    return pd.DataFrame(center[np.argsort(rank)], [f"N{i + 1}" for i in range(k)], names)


@recorded
def pair_functions(a, group=None, radius=None, bins=50, basis="spatial", correct=True, permutations=0, seed=0):
    """Distance-dependent statistics for every ordered pair of labels.

    Returns a long table with cross-K, L - r, the pair correlation function g and the
    co-occurrence ratio P(b within a bin of a) / P(b). Edge correction is by translation
    in the bounding box. With ``permutations``, ``g_low`` and ``g_high`` give the 2.5 and
    97.5 percent points under random labeling, which suits irregular tissue outlines.
    """
    xy = coordinates(a, basis)
    xy = xy[:, np.ptp(xy, axis=0) > 0]
    d = xy.shape[1]
    span = np.ptp(xy, axis=0)
    radius = float(radius or span.min() / 4)
    if radius >= span.min():
        raise ValueError("radius must be smaller than the shortest side.")
    lab, names = labels(a, group) if group else (np.zeros(len(xy), "i4"), ["all"])
    m, n = len(names), len(xy)
    grid = Grid(xy, size=radius / 2)
    space = np.array([*span, *[0.0] * (3 - d)])

    def count(codes):
        s = np.ascontiguousarray(codes[grid.order], "i4")

        def run(lo, hi):
            out = np.zeros(bins * m * m)
            K.pair_counts(lo, hi, grid.geo, grid.start, grid.sx, grid.sy, grid.sz, s, m, bins, radius, int(correct), space, out)
            return out

        return sum(blocks(n, run, least=512)).reshape(bins, m, m)

    size = np.bincount(lab, minlength=m).astype("f8")
    edge = np.linspace(0, radius, bins + 1)
    ball = (np.pi * edge**2) if d == 2 else (4 / 3 * np.pi * edge**3)
    pairs = np.outer(size, size) - np.diag(size)
    volume = span.prod()

    def pcf(c):
        return volume * c / pairs / np.diff(ball)[:, None, None]

    c = count(lab)
    k = volume * np.cumsum(c, 0) / pairs
    root = np.sqrt(k / np.pi) if d == 2 else np.cbrt(3 * k / (4 * np.pi))
    g = pcf(c)
    cond = c / np.maximum(c.sum(2, keepdims=True), 1e-300)
    prior = c.sum(1, keepdims=True) / np.maximum(c.sum((1, 2), keepdims=True), 1e-300)
    occ = np.divide(cond, prior, out=np.zeros_like(cond), where=prior > 0)
    ia, ib = np.meshgrid(np.arange(m), np.arange(m), indexing="ij")
    t = pd.DataFrame(
        {
            "r": np.repeat(edge[1:], m * m),
            "a": np.tile(np.array(names, object)[ia.ravel()], bins),
            "b": np.tile(np.array(names, object)[ib.ravel()], bins),
            "K": k.ravel(), "L_minus_r": (root - edge[1:, None, None]).ravel(),
            "g": g.ravel(), "co_occurrence": occ.ravel(),
        }
    )
    if permutations:
        rng = np.random.default_rng(seed)
        null = np.stack([pcf(count(rng.permutation(lab))) for _ in range(permutations)])
        lo, hi = np.quantile(null, [0.025, 0.975], axis=0)
        t["g_low"], t["g_high"] = lo.ravel(), hi.ravel()
    return t


LIGAND_RECEPTOR = [
    ("CXCL13", "CXCR5"), ("CCL19", "CCR7"), ("CCL21", "CCR7"), ("CXCL12", "CXCR4"), ("CCL5", "CCR5"),
    ("CXCL9", "CXCR3"), ("CXCL10", "CXCR3"), ("CCL2", "CCR2"), ("CD40LG", "CD40"), ("CD80", "CD28"),
    ("CD86", "CTLA4"), ("CD274", "PDCD1"), ("PDCD1LG2", "PDCD1"), ("LGALS9", "HAVCR2"), ("TGFB1", "TGFBR2"),
    ("TNF", "TNFRSF1A"), ("IFNG", "IFNGR1"), ("IL7", "IL7R"), ("IL21", "IL21R"), ("IL6", "IL6R"),
    ("CSF1", "CSF1R"), ("VEGFA", "KDR"), ("VEGFA", "FLT1"), ("PDGFB", "PDGFRB"), ("EGF", "EGFR"),
    ("AREG", "EGFR"), ("HGF", "MET"), ("FGF2", "FGFR1"), ("DLL4", "NOTCH1"), ("JAG1", "NOTCH1"),
    ("WNT5A", "FZD5"), ("TNFSF13B", "TNFRSF13C"), ("TNFSF11", "TNFRSF11A"), ("FASLG", "FAS"), ("SPP1", "CD44"),
    ("FN1", "ITGB1"), ("COL1A1", "ITGB1"), ("ICAM1", "ITGAL"), ("VCAM1", "ITGA4"), ("SELPLG", "SELL"),
]


@recorded
def signaling(a, group, pairs=None, permutations=1000, null="within", seed=0, graph=None, min_cells=10, share=0, tail=None):
    """Ligand-receptor co-expression across graph edges, by sender and receiver label.

    The score is the mean of ligand(sender) x receptor(receiver) over directed edges.
    ``null="within"`` shuffles receptor values among cells of the same label, so a small
    p-value means that neighboring cells match beyond what their types explain.
    ``null="labels"`` shuffles the labels and asks whether the type pair stands out.
    ``pairs`` is a list of (ligand, receptor), or ``"connectomedb2020"`` for 2,264 pairs. With ``share``, only results
    with the ligand in that share of the senders and the receptor in that share of the receivers are tested.
    ``tail`` (on for the built-in list) takes p from the normal tail of z where no permutation reached the score and
    there are at least 30 links: with thousands of tests, 1 / (permutations + 1) is too large to pass any correction.
    """
    if null not in ("within", "labels"):
        raise ValueError("null must be 'within' or 'labels'.")
    g = spatial_graph(a, graph)
    lab, names = labels(a, group)
    m = len(names)
    tail = isinstance(pairs, str) if tail is None else tail
    if isinstance(pairs, str):
        if pairs.lower() != "connectomedb2020":
            raise ValueError("The built-in list is called 'connectomedb2020'.")
        pairs = json.loads((Path(__file__).parent / "web" / "data" / "ligand-receptor.json").read_text())["pairs"]
    at = {v.upper(): v for v in a.var_names[::-1]}
    pairs = [(at[l.upper()], at[r.upper()]) for l, r in (pairs or LIGAND_RECEPTOR) if l.upper() in at and r.upper() in at]
    if share > 0:
        size, common = np.bincount(lab, minlength=m), {}
        for v in {v for p in pairs for v in p}:
            common[v] = (np.bincount(lab[column(a, v) > 0], minlength=m) >= share * np.maximum(size, 1))
        pairs = [p for p in pairs if common[p[0]].any() and common[p[1]].any()]
    order = np.argsort(lab, kind="stable").astype("i4")
    first = np.concatenate([[0], np.cumsum(np.bincount(lab, minlength=m))]).astype("i8")
    edges = np.zeros(m * m, "i8")
    K.edge_counts(0, g.n, g.ip, g.ix, lab, m, edges)
    frames = []
    for number, (l, r) in enumerate(pairs):
        x, y = column(a, l), column(a, r)
        if (x > 0).sum() < min_cells or (y > 0).sum() < min_cells:
            continue
        s = np.zeros(m * m)
        K.ligand_receptor(g.n, g.ip, g.ix, lab, m, x, y, s)
        obs = np.divide(s, edges, out=np.zeros(m * m), where=edges > 0)

        def run(lo, hi):
            out = np.zeros(m * m), np.zeros(m * m), np.zeros(m * m, "i8")
            K.ligand_receptor_null(
                lo, hi, seed + 7919 * number, int(null == "within"), g.n, g.ip, g.ix, lab, m, x, y, order, first, obs,
                edges.astype("f8"), np.empty(g.n, "i4"), np.empty(g.n, "f4"), np.empty(g.n, "i4"), np.empty(m * m), np.empty(m * m), *out,
            )
            return out

        t, q, ge = _merge(_permutations(permutations, run))
        mean = t / permutations
        sd = np.sqrt(np.maximum(q / permutations - mean**2, 0))
        frames.append(
            pd.DataFrame(
                {
                    "ligand": l, "receptor": r, "sender": np.repeat(names, m), "receiver": np.tile(names, m), "edges": edges,
                    "score": obs, "z": np.divide(obs - mean, sd, out=np.zeros(m * m), where=sd > 1e-12), "p": (ge + 1) / (permutations + 1),
                }
            )[(edges > 0) & (obs > 0) & (np.outer(common[l], common[r]).ravel() if share > 0 else True)]
        )
    if not frames:
        return pd.DataFrame(columns=["ligand", "receptor", "sender", "receiver", "edges", "score", "z", "p", "q"])
    t = pd.concat(frames, ignore_index=True)
    if tail:
        far = (t.edges >= 30) & (t.p < 1.5 / (permutations + 1))
        t.loc[far, "p"] = np.minimum(t.p[far], stats.norm.sf(t.z[far]))
    t["q"] = bh(t["p"])
    return t.sort_values(["p", "z"], ascending=[True, False], kind="stable").reset_index(drop=True)


@recorded
def clusters_by_density(a, radius, least=10, basis="spatial", where=None, key="density_cluster"):
    """DBSCAN over coordinates, optionally for the points where ``obs[where]`` is true."""
    xy = coordinates(a, basis)
    at = np.arange(len(xy)) if where is None else np.flatnonzero(a.obs[where].to_numpy(bool))
    ip, ix, _ = Grid(xy[at], size=radius).radius(radius)
    lab = np.empty(len(at), "i4")
    K.density_clusters(len(at), ip, ix, least, lab, np.empty(len(at), "i4"))
    out = np.full(len(xy), -1)
    out[at] = lab
    a.obs[key] = pd.Categorical(out.astype(str), [str(i) for i in range(-1, lab.max(initial=-1) + 1)])


@recorded
def regions(a, group, graph=None, key=None, min_size=1):
    """Connected patches of points with the same label, for example separate follicles."""
    g = spatial_graph(a, graph)
    lab, names = labels(a, group)
    i = np.repeat(np.arange(g.n), g.degree)
    same = lab[i] == lab[g.ix]
    ip = np.concatenate([[0], np.cumsum(np.bincount(i[same], minlength=g.n))]).astype("i8")
    out = np.empty(g.n, "i4")
    c = K.components(g.n, ip, np.ascontiguousarray(g.ix[same]), out, np.empty(g.n, "i4"))
    size = np.bincount(out, minlength=c)
    a.obs[key or f"{group}_region"] = np.where(size[out] >= min_size, out, -1)
    t = pd.DataFrame({"region": np.arange(c), "size": size})
    t[group] = np.array(names, object)[lab[np.unique(out, return_index=True)[1]]]
    return t[t["size"] >= min_size].sort_values("size", ascending=False).reset_index(drop=True)


# ------------------------------------------------------------------ distance and direction


@recorded
def distance_to(a, group, label, basis="spatial", signed=True, key=None):
    """Distance to the nearest point with a label. Inside that label the value is the
    negative distance to the nearest point without it, so zero marks the boundary."""
    xy = coordinates(a, basis)
    inside = (a.obs[group].astype(str) == str(label)).to_numpy()
    if not inside.any() or inside.all():
        raise ValueError("The label must cover some but not all points.")
    out = np.empty(len(xy))
    out[~inside] = Grid(xy[inside]).knn(1, xy[~inside])[1][:, 0]
    out[inside] = -Grid(xy[~inside]).knn(1, xy[inside])[1][:, 0] if signed else 0
    key = key or f"distance_to_{label}"
    a.obs[key] = out
    return out


@recorded
def gradient_genes(a, distance, limits=None, bins=10, genes=None):
    """Expression against a distance column: binned means and Spearman correlation."""
    d = a.obs[distance].to_numpy("f8")
    use = np.isfinite(d) if limits is None else (d >= limits[0]) & (d <= limits[1])
    names = list(a.var_names if genes is None else genes)
    x = a[use, names].X
    x = np.asarray(x.toarray() if sparse.issparse(x) else x, "f8")
    d = d[use]
    rank = lambda v: stats.rankdata(v, axis=0)  # noqa: E731
    rx, rd = rank(x), rank(d)
    rx -= rx.mean(0)
    rd -= rd.mean()
    den = np.sqrt((rx**2).sum(0) * (rd**2).sum())
    rho = np.divide(rd @ rx, den, out=np.zeros(x.shape[1]), where=den > 0)
    n = len(d)
    p = 2 * stats.t.sf(np.abs(rho) * np.sqrt((n - 2) / np.maximum(1 - rho**2, 1e-300)), n - 2)
    edge = np.linspace(d.min(), d.max(), bins + 1)
    b = np.clip(np.digitize(d, edge) - 1, 0, bins - 1)
    size = np.bincount(b, minlength=bins)
    mean = np.stack([np.bincount(b, x[:, j], bins) for j in range(x.shape[1])]) / np.maximum(size, 1)
    t = pd.DataFrame({"gene": names, "rho": rho, "p": p, "q": bh(p)})
    for j in range(bins):
        t[f"{(edge[j] + edge[j + 1]) / 2:.4g}"] = mean[:, j]
    return t.sort_values("rho", key=np.abs, ascending=False, kind="stable").reset_index(drop=True)


@recorded
def path_distance(a, source, graph="spatial_distances", key="path_distance"):
    """Shortest path length along the graph from the points where ``obs[source]`` is true.

    Use ``graph="distances"`` for a pseudotime on the expression graph.
    """
    m = a.obsp[graph]
    m = sparse.csr_matrix(m.maximum(m.T))
    m.sort_indices()
    dist = np.where(a.obs[source].to_numpy(bool), 0.0, 1e300)
    if not (dist == 0).any():
        raise ValueError("No source points.")
    n = a.n_obs
    K.geodesic(n, m.indptr.astype("i8"), m.indices.astype("i4"), m.data.astype("f4"), dist, np.empty(n, "i4"), np.empty(n, "i4"))
    dist[dist >= 1e299] = np.nan
    a.obs[key] = dist
    return dist


@recorded
def field(a, feature, basis="spatial", window=20, key=None):
    """Local gradient of a gene or ``obs`` column, a vector field for display."""
    grid = Grid(coordinates(a, basis))
    n = a.n_obs
    idx, _ = grid.knn(min(window, n - 1))
    flat = int(len(np.unique(grid.z)) == 1)
    f = np.nan_to_num(column(a, feature))
    out = [np.empty(n, "f4") for _ in range(3)]
    ip = np.arange(0, idx.size + 1, idx.shape[1], dtype="i8")
    blocks(n, lambda lo, hi: K.gradient_field(lo, hi, ip, idx, grid.x, grid.y, grid.z, f, flat, *out))
    a.obsm[key or f"gradient_{feature}"] = np.column_stack(out[: 2 if flat else 3])


# ------------------------------------------------------------------ samples and molecules


def compare_composition(a, sample, condition, group, permutations=10000, seed=0):
    """Difference in label proportions between two conditions, with samples as replicates.

    Uses the centerd log-ratio with a pseudocount of 0.5 and exact permutation of sample
    labels when few enough, so the smallest p-value depends on the number of samples.
    """
    from itertools import combinations
    from math import comb

    t = pd.crosstab(a.obs[sample], a.obs[group])
    c = a.obs.groupby(sample, observed=True)[condition].first().loc[t.index]
    levels = sorted(c.unique())
    if len(levels) != 2:
        raise ValueError("Need exactly two conditions.")
    y = np.log(t.to_numpy() + 0.5)
    y -= y.mean(1, keepdims=True)
    hit = (c == levels[1]).to_numpy()
    n, k = len(hit), int(hit.sum())
    effect = y[hit].mean(0) - y[~hit].mean(0)
    if comb(n, k) <= permutations:
        sets = [np.isin(np.arange(n), s) for s in combinations(range(n), k)]
        add = 0
    else:
        rng = np.random.default_rng(seed)
        sets = [rng.permutation(hit) for _ in range(permutations)]
        add = 1
    null = np.array([y[s].mean(0) - y[~s].mean(0) for s in sets])
    p = ((np.abs(null) >= np.abs(effect) - 1e-12).sum(0) + add) / (len(sets) + add)
    share = t.div(t.sum(1), axis=0)
    return pd.DataFrame(
        {group: t.columns, levels[0]: share[~hit].mean().to_numpy(), levels[1]: share[hit].mean().to_numpy(), "clr_difference": effect, "p": p, "q": bh(p)}
    )


def assign_molecules(molecules, cells, max_distance):
    """Nearest cell of each molecule, or -1 when none lies within ``max_distance``."""
    idx, d = Grid(cells).knn(1, molecules)
    return np.where(d[:, 0] <= max_distance, idx[:, 0], -1)


def count_matrix(cell, gene, n_cells, n_genes):
    """Cells by genes counts from molecule assignments."""
    ok = cell >= 0
    return sparse.csr_matrix((np.ones(ok.sum(), "f4"), (cell[ok], gene[ok])), (n_cells, n_genes))
