"""Quality control, normalization, embedding, clustering and marker genes."""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, stats

from .graph import Graph, dense_knn, symmetric
from .kernels import K, blocks, workers
from .record import recorded


def csr(x):
    """A float32 CSR view or copy without explicit zeros."""
    m = x if sparse.issparse(x) and x.format == "csr" else sparse.csr_matrix(x)
    if m.nnz and not m.data.all():
        m = m.copy()
        m.eliminate_zeros()
    return m.indptr.astype("i8"), m.indices.astype("i4", copy=False), np.ascontiguousarray(m.data, "f4"), m.shape


def column(a, name, layer=None):
    """A gene or numeric ``obs`` column as float32."""
    if name in a.var_names:
        x = (a.layers[layer] if layer else a.X)[:, a.var_names.get_loc(name)]
        x = x.toarray() if sparse.issparse(x) else np.asarray(x)
        return np.ascontiguousarray(x.ravel(), "f4")
    if name in a.obs:
        return np.ascontiguousarray(a.obs[name], "f4")
    raise KeyError(f"{name!r} is neither a gene nor an obs column.")


def labels(a, key):
    """Integer codes (i32) and category names of an ``obs`` column without gaps."""
    c = a.obs[key].astype("category").cat.remove_unused_categories()
    codes = np.ascontiguousarray(c.cat.codes, "i4")
    if (codes < 0).any():
        raise ValueError(f"obs[{key!r}] has missing labels.")
    return codes, [str(v) for v in c.cat.categories]


def bh(p):
    """Benjamini-Hochberg adjusted p-values."""
    return stats.false_discovery_control(np.clip(p, 0, 1)) if len(p) else np.asarray(p)


@recorded
def qc(a, layer=None, mito="MT-", mads=5.0, max_mito=None, min_counts=0, min_genes=0):
    """Per-cell and per-gene quality metrics, with a proposed filter in ``obs["qc_pass"]``.

    Cells more than ``mads`` scaled median absolute deviations below the median of
    log1p counts or log1p detected genes fail. Mitochondrial share is reported but
    filters only when ``max_mito`` (percent) is set. A MAD rule on that share can
    discard healthy tissue when its spread is small. Nothing is removed here.
    """
    ip, ix, d, (n, g) = csr(a.layers[layer] if layer else a.X)
    if len(d) and d.min() < 0:
        raise ValueError("QC needs nonnegative counts.")
    flag = np.asarray(a.var_names.str.upper().str.startswith(mito.upper()), "i4") if mito else np.zeros(g, "i4")
    total, part, top = (np.empty(n, "f8") for _ in range(3))
    genes = np.empty(n, "i4")
    blocks(n, lambda lo, hi: K.qc_cells(lo, hi, ip, ix, d, flag, total, genes, part, top))

    def gene_block(lo, hi):
        out = np.zeros(g, "f8"), np.zeros(g, "f8"), np.zeros(g, "i8")
        K.qc_genes(lo, hi, ip, ix, d, *out)
        return out

    done = blocks(n, gene_block, least=20000)
    safe = np.where(total > 0, total, 1)
    a.obs["total_counts"] = total
    a.obs["n_genes"] = genes
    a.obs["pct_mito"] = 100 * part / safe
    a.obs["pct_top_gene"] = 100 * top / safe
    a.var["total_counts"] = sum(o[0] for o in done)
    a.var["n_cells"] = sum(o[2] for o in done)
    ok = (total >= min_counts) & (genes >= min_genes) & (total > 0)
    for v in (np.log1p(total), np.log1p(genes)):
        m = np.median(v)
        s = 1.4826 * np.median(np.abs(v - m))
        if mads and s > 0:
            ok &= v >= m - mads * s
    if max_mito is not None:
        ok &= a.obs["pct_mito"].to_numpy() <= max_mito
    a.obs["qc_pass"] = ok
    return a.obs[["total_counts", "n_genes", "pct_mito", "pct_top_gene", "qc_pass"]]


@recorded
def normalize(a, target=1e4, log=True, layer=None):
    """Scale cells to ``target`` counts and take log1p. Raw counts move to ``layers["counts"]``."""
    x = a.layers[layer] if layer else a.X
    ip, ix, d, shape = csr(x)
    if layer is None and "counts" not in a.layers:
        a.layers["counts"] = sparse.csr_matrix((d.copy(), ix.copy(), ip), shape)
    out = np.empty(len(d), "f4")
    blocks(shape[0], lambda lo, hi: K.normalize(lo, hi, ip, d, float(target), int(log), out))
    a.X = sparse.csr_matrix((out, ix.copy(), ip), shape)
    a.uns["log1p"] = {}


@recorded
def variable_genes(a, n_top=2000, bins=20):
    """Highly variable genes by binned normalized dispersion (the Seurat flavour)."""
    ip, ix, d, (n, g) = csr(a.X)
    e = np.expm1(d.astype("f8")).astype("f4")

    def part(lo, hi):
        out = np.zeros(g, "f8"), np.zeros(g, "f8"), np.zeros(g, "i8")
        K.qc_genes(lo, hi, ip, ix, e, *out)
        return out

    done = blocks(n, part, least=20000)
    s, q = sum(o[0] for o in done), sum(o[1] for o in done)
    mean = s / n
    var = np.maximum(q / n - mean**2, 0) * n / (n - 1)
    score = np.empty(g, "f8")
    K.dispersion(g, mean, var, bins, score, np.empty(g, "i4"), np.empty(3 * bins, "f8"))
    score[score < -1e299] = np.nan
    a.var["means"] = np.log1p(mean)
    a.var["dispersions_norm"] = score
    order = np.argsort(-np.nan_to_num(score, nan=-np.inf), kind="stable")[: min(n_top, g)]
    chosen = np.zeros(g, bool)
    chosen[order] = True
    a.var["highly_variable"] = chosen & ~np.isnan(score)


def _pca(ip, ix, d, n, g, k, seed=0, block=16, rtol=1e-5, most=40):
    """Leading components by block Lanczos with full reorthogonalisation.

    Stops when every residual is below ``rtol`` times the smallest wanted eigenvalue.
    """
    chunks = np.linspace(0, n, 17).astype(int)  # fixed, so threads do not change sums
    spans = [(lo, hi) for lo, hi in zip(chunks, chunks[1:]) if hi > lo]
    mean = np.bincount(ix, d, g) / n

    def forward(b):
        b = np.ascontiguousarray(b)
        out, shift = np.empty((n, b.shape[1])), mean @ b
        workers(spans, lambda s: K.csr_dense(s[0], s[1], ip, ix, d, b.shape[1], b, shift, out))
        return out

    def back(q):
        def part(s):
            out, total = np.zeros((g, q.shape[1])), np.zeros(q.shape[1])
            K.csr_dense_t(s[0], s[1], ip, ix, d, q.shape[1], q, out, total)
            return out, total

        parts = workers(spans, part)
        return sum(p[0] for p in parts) - np.outer(mean, sum(p[1] for p in parts))

    block = min(block, g, n)
    v = np.ascontiguousarray(np.random.default_rng(seed).standard_normal((g, block)))
    K.orthonormal(g, block, v)
    basis, t = v, np.zeros((0, 0))
    for _ in range(most):
        w = back(forward(v))
        m, size = basis.shape[1], v.shape[1]
        h = basis.T @ w
        w = w - basis @ h
        again = basis.T @ w
        w = np.ascontiguousarray(w - basis @ again)
        grown = np.zeros((m, m))
        grown[: len(t), : len(t)] = t
        grown[:, m - size :] = h + again
        grown[m - size :, :] = (h + again).T
        t = grown
        nxt = w[:, : max(0, min(size, g - m))].copy()
        if nxt.shape[1]:
            K.orthonormal(g, nxt.shape[1], nxt)
        val, y = np.linalg.eigh((t + t.T) / 2)
        val, y = val[::-1], y[:, ::-1]
        if m >= k:
            left = np.linalg.norm(nxt.T @ w @ y[m - size :, :k], axis=0)
            if left.max(initial=0) <= rtol * max(val[k - 1], 1e-300) or not nxt.shape[1]:
                break
        v = nxt
        basis = np.hstack([basis, nxt])
    load = np.ascontiguousarray(basis[:, : len(y)] @ y[:, :k])
    load *= np.sign(load[np.abs(load).argmax(0), np.arange(k)])
    return forward(load), load, val[:k] / (n - 1)


@recorded
def pca(a, k=30, seed=0, use_variable=True):
    """Centerd PCA of log expression by block Lanczos iteration."""
    x = a.X
    keep = np.ones(a.n_vars, bool)
    if use_variable and "highly_variable" in a.var:
        keep = a.var["highly_variable"].to_numpy()
        x = x[:, keep]
    ip, ix, d, (n, g) = csr(x)
    k = min(k, n - 1, g - 1)
    score, load, var = _pca(ip, ix, d, n, g, k, seed)
    full = np.zeros((a.n_vars, k))
    full[keep] = load
    a.obsm["X_pca"] = score.astype("f4")
    a.varm["PCs"] = full
    mean = np.bincount(ix, d, g) / n
    total = (np.bincount(ix, d.astype("f8") ** 2, g) / n - mean**2).sum() * n / (n - 1)
    a.uns["pca"] = {"variance": var, "variance_ratio": var / total}


@recorded
def neighbors(a, k=15, basis="X_pca", probe=None, seed=0):
    """Fuzzy k-neighbor graph in a feature space, weighted as in UMAP."""
    idx, dist = dense_knn(a.obsm[basis], k, probe=probe, seed=seed)
    w = np.empty(dist.shape, "f4")
    blocks(len(dist), lambda lo, hi: K.fuzzy_weights(lo, hi, k, dist, w))
    g = symmetric(idx, w)
    a.obsp["connectivities"] = g.scipy()
    a.obsm["knn_indices"] = idx
    a.uns["neighbors"] = {
        "connectivities_key": "connectivities",
        "distances_key": "distances",
        "params": {"n_neighbors": k + 1, "method": "umap", "use_rep": basis},
    }
    n = len(idx)
    a.obsp["distances"] = sparse.csr_matrix((dist.ravel(), idx.ravel(), np.arange(0, n * k + 1, k)), (n, n))


def leiden_labels(graph, resolution=1.0, seed=0, iterations=4):
    """Leiden communities by modularity, with a greedy refinement step."""
    g0 = Graph.of(graph)
    n = g0.n
    lab = np.arange(n, dtype="i4")
    m2 = float(g0.w.sum(dtype="f8"))
    if m2 <= 0:
        return lab
    for it in range(iterations):
        g, comm, member = g0, lab.copy(), np.arange(n)
        K.compact(n, comm, n, np.empty(n, "i4"))
        while True:
            m = g.n
            deg = np.add.reduceat(np.append(g.w, g.w.dtype.type(0)).astype("f8"), g.ip[:-1]) if len(g.w) else np.zeros(m)
            deg[g.degree == 0] = 0
            deg = np.ascontiguousarray(deg)
            tot = np.bincount(comm, deg, m).astype("f8")
            s = [np.empty(m, "i4") for _ in range(3)]
            link = np.zeros(m, "f8")
            K.leiden_move(m, g.ip, g.ix, g.w, deg, m2, resolution, seed + it, comm, tot, *s, link)
            nc = K.compact(m, comm, m, s[0])
            if nc == m:
                break
            tot = np.bincount(comm, deg, m).astype("f8")
            part = np.empty(m, "i4")
            K.leiden_refine(m, g.ip, g.ix, g.w, deg, m2, resolution, comm, tot, part, s[1], s[2], np.empty(m), link, np.empty(m))
            np_ = K.compact(m, part, m, s[0])
            if np_ == m:
                part, np_ = comm.copy(), nc
            op, ox, ow = np.empty(np_ + 1, "i8"), np.empty(len(g.ix), "i4"), np.empty(len(g.ix), "f4")
            nnz = K.collapse(m, g.ip, g.ix, g.w, part, np_, op, ox, ow, np.empty(np_ + 1, "i8"), np.empty(m, "i4"), np.empty(np_, "i4"), np.zeros(np_))
            above = np.empty(np_, "i4")
            above[part] = comm
            member = part[member]
            g, comm = Graph(op, ox[:nnz].copy(), ow[:nnz].copy()), above
        new = comm[member].astype("i4")
        same = len(np.unique(new * np.int64(n) + lab)) == len(np.unique(new)) == len(np.unique(lab))
        lab = new
        if same:
            break
    _, lab, size = np.unique(lab, return_inverse=True, return_counts=True)
    rank = np.empty(len(size), "i4")
    rank[np.argsort(-size, kind="stable")] = np.arange(len(size))
    return rank[lab]


def modularity(graph, lab, resolution=1.0):
    g = Graph.of(graph)
    w = g.w.astype("f8")
    m2 = w.sum()
    i = np.repeat(np.arange(g.n), g.degree)
    k = np.bincount(i, w, g.n)
    tot = np.bincount(lab, k)
    return w[lab[i] == lab[g.ix]].sum() / m2 - resolution * (tot**2).sum() / m2**2


@recorded
def leiden(a, resolution=1.0, key="leiden", graph="connectivities", seed=0):
    """Graph communities written to ``obs[key]``, numbered from the largest."""
    lab = leiden_labels(a.obsp[graph], resolution, seed)
    a.obs[key] = pd.Categorical(lab.astype(str), [str(i) for i in range(lab.max() + 1)])


LAYOUT_A = 1.9290


@recorded
def umap(a, dims=2, epochs=None, negatives=5, seed=0, graph="connectivities"):
    """UMAP-style layout of the fuzzy graph, started from the first principal components.

    The low-dimensional curve is 1/(1 + a d^2), that is b = 1 with ``a`` fitted for a
    minimum distance of 0.1. Edges are drawn in proportion to their weight.
    """
    g = Graph.of(a.obsp[graph])
    n = g.n
    epochs = epochs or (400 if n <= 10000 else 200)
    start = np.asarray(a.obsm["X_pca"][:, :dims], "f8")
    y = np.ascontiguousarray(10 * (start - start.mean(0)) / np.abs(start - start.mean(0)).max(), "f4")
    y += np.random.default_rng(seed).normal(0, 1e-3, y.shape).astype("f4")
    w = (g.w / g.w.max()).astype("f4")
    K.layout(0, epochs, epochs, n, dims, g.ip, g.ix, w, LAYOUT_A, negatives, 1.0, seed, y)
    a.obsm["X_umap" if dims == 2 else f"X_umap{dims}d"] = y


@recorded
def rank_genes(a, group, tie_correct=True, layer=None):
    """Wilcoxon rank-sum test of each group against the rest, with BH q-values per group."""
    codes, names = labels(a, group)
    ip, ix, d, (n, g) = csr(a.layers[layer] if layer else a.X)
    m = len(names)
    cp, cx, cd = np.empty(g + 1, "i8"), np.empty(len(ix), "i4"), np.empty(len(d), "f4")
    K.transpose(n, g, ip, ix, d, cp, cx, cd)
    size = np.bincount(codes, minlength=m).astype("f8")
    sums, ties = np.empty((g, m)), np.empty(g)

    def run(lo, hi):
        K.rank_sums(lo, hi, n, cp, cx, cd, codes, m, size, sums, ties, np.empty(n, "f4"), np.empty(n, "i4"), np.empty(n, "i4"), np.empty(2048, "i8"))

    blocks(g, run, least=64)
    total, det = np.zeros((g, m)), np.zeros((g, m))
    K.group_sums(0, n, ip, ix, d, codes, m, total, det)
    rest = n - size
    expected = size * (n + 1) / 2
    factor = (1 - ties / (n**3 - n))[:, None] if tie_correct else 1.0
    sd = np.sqrt(size * rest * (n + 1) / 12 * factor)
    z = np.divide(sums - expected, sd, out=np.zeros_like(sums), where=sd > 0)
    p = 2 * stats.norm.sf(np.abs(z))
    mean_in = total / size
    mean_out = (total.sum(1, keepdims=True) - total) / np.maximum(rest, 1)
    lfc = np.log2((np.expm1(mean_in) + 1e-9) / (np.expm1(mean_out) + 1e-9))
    frames = []
    for j, name in enumerate(names):
        f = pd.DataFrame(
            {
                "group": name, "gene": a.var_names, "z": z[:, j], "log2_fold_change": lfc[:, j],
                "p": p[:, j], "q": bh(p[:, j]), "fraction_in": det[:, j] / size[j],
                "fraction_out": (det.sum(1) - det[:, j]) / max(rest[j], 1),
            }
        )
        frames.append(f.sort_values("z", ascending=False, kind="stable"))
    return pd.concat(frames, ignore_index=True)


@recorded
def score_genes(a, genes, key="score", control=50, bins=25, seed=0):
    """Mean expression of a gene set minus expression-matched control genes."""
    found = [g for g in genes if g in a.var_names]
    if not found:
        raise KeyError("None of the genes are present.")
    ip, ix, d, (n, g) = csr(a.X)
    mean = np.bincount(ix, d, g) / n
    cut = pd.Series(mean).rank(method="first").floordiv(g / (bins - 1) if g > bins else 1).to_numpy()
    at = a.var_names.get_indexer(found)
    rng = np.random.default_rng(seed)
    pool = set()
    for b in np.unique(cut[at]):
        near = np.setdiff1d(np.flatnonzero(cut == b), at)
        pool.update(rng.choice(near, min(control, len(near)), replace=False).tolist())
    v = np.zeros(g)
    v[at] = 1 / len(at)
    if pool:
        v[list(pool)] -= 1 / len(pool)
    out = np.empty(n)
    blocks(n, lambda lo, hi: K.row_product(lo, hi, ip, ix, d, v, out))
    a.obs[key] = out
