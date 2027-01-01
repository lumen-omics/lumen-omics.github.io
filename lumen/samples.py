"""Comparing samples, naming cells and testing differences. The same methods as in the browser app."""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from . import expression as ex
from .expression import bh, csr, labels
from .graph import dense_knn, kmeans, spatial_graph, symmetric
from .kernels import K, blocks
from .record import recorded

# ---------------------------------------------------------------- linear models on samples


def design(side, block=None):
    """Intercept, second condition against the first, then any blocking variable."""
    cols = [np.ones(len(side)), (np.asarray(side) == 1).astype(float)]
    if block is not None:
        cols += [(np.asarray(block) == b).astype(float) for b in sorted(set(block))[1:]]
    return np.column_stack(cols)


def moderated(y, x, names=None):
    """Moderated t-test of the second column of the design for each row of ``y`` (limma's eBayes, Smyth 2004)."""
    y, x = np.asarray(y, float), np.asarray(x, float)
    n, p = x.shape
    if np.linalg.matrix_rank(x) < p:
        raise ValueError("The blocking variable and the condition cannot be told apart in these samples.")
    df = n - p
    if df < 1:
        raise ValueError("There are too few samples for this comparison.")
    v = np.linalg.inv(x.T @ x)
    b = y @ x @ v
    s2 = ((y - b @ x.T) ** 2).sum(1) / df
    d0, s0 = 0.0, 0.0
    if len(y) > 2:
        e = np.log(np.maximum(s2, 1e-5 * (np.median(s2) or 1))) - special.digamma(df / 2) + np.log(df / 2)
        extra = e.var(ddof=1) - special.polygamma(1, df / 2)
        if extra > 0:
            d0 = 2 * optimize.brentq(lambda u: special.polygamma(1, np.exp(u)) - extra, -20, 20, xtol=1e-13)
            d0 = 2 * np.exp(d0 / 2)
            s0 = np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2))
        else:
            d0, s0 = np.inf, s2.mean()
    post = np.full(len(y), s0) if np.isinf(d0) else (d0 * s0 + df * s2) / (d0 + df)
    t = b[:, 1] / np.sqrt(post * v[1, 1])
    total = min(d0 + df, df * len(y))
    pv = 2 * stats.t.sf(np.abs(t), total)
    return pd.DataFrame({"effect": b[:, 1], "mean": y.mean(1), "t": t, "p": pv, "q": bh(pv)}, index=names)


def tmm(counts):
    """TMM factors of a samples by genes matrix (Robinson and Oshlack 2010), with edgeR's defaults."""
    c = np.asarray(counts, float)
    c = c[:, (c > 0).any(0)]
    lib = c.sum(1)
    q = np.array([np.quantile(r, 0.75) for r in c]) / lib
    ref = np.argmax(np.sqrt(c).sum(1)) if np.median(q) < 1e-20 else np.argmin(np.abs(q - q.mean()))
    r, f = c[ref], np.ones(len(c))
    for s, o in enumerate(c):
        ok = (o > 0) & (r > 0)
        a, b = o[ok] / lib[s], r[ok] / lib[ref]
        ratio, level = np.log2(a / b), np.log2(a * b) / 2
        w = (lib[s] - o[ok]) / lib[s] / o[ok] + (lib[ref] - r[ok]) / lib[ref] / r[ok]
        if not len(ratio) or np.abs(ratio).max() < 1e-6:
            continue
        n = len(ratio)
        lo, ls = np.floor(n * 0.3) + 1, np.floor(n * 0.05) + 1
        rr, rl = stats.rankdata(ratio), stats.rankdata(level)
        keep = (rr >= lo) & (rr <= n + 1 - lo) & (rl >= ls) & (rl <= n + 1 - ls)
        f[s] = 2 ** (np.sum(ratio[keep] / w[keep]) / np.sum(1 / w[keep])) if keep.any() else 1.0
    return f / np.exp(np.log(f).mean())


def log_cpm(counts, factor, prior=2.0):
    """log2 counts per million, genes by samples, as edgeR's ``cpm(log=TRUE)``."""
    c = np.asarray(counts, float)
    lib = c.sum(1) * factor
    add = prior * lib / lib.mean()
    return np.log2((c + add[:, None]) / (lib + 2 * add)[:, None] * 1e6).T


# ---------------------------------------------------------------- samples


def _sums(a, codes, m, layer=None):
    ip, ix, d, (n, g) = csr(a.layers[layer] if layer else a.X)
    total, det = np.zeros((g, m)), np.zeros((g, m))
    K.group_sums(0, n, ip, ix, d, np.ascontiguousarray(codes, "i4"), m, total, det)
    return total.T


def _sides(a, sample, condition, compare, block):
    codes, names = labels(a, sample)
    table = a.obs.groupby(sample, observed=True)[[condition] + ([block] if block else [])].nunique()
    if (table > 1).any().any():
        raise ValueError("Each sample needs one condition.")
    first = a.obs.drop_duplicates(sample).set_index(sample)
    of = [str(first.loc[s, condition]) if s in first.index else None for s in names]
    side = np.array([compare.index(c) if c in compare else -1 for c in of])
    return codes, names, side, None if not block else np.array([str(first.loc[s, block]) for s in names])


def _counts_layer(a, layer):
    if layer is None and "counts" in a.layers:
        layer = "counts"
    x = a.layers[layer] if layer else a.X
    d = x.data if hasattr(x, "data") and not isinstance(x, np.ndarray) else np.asarray(x).ravel()
    if not np.array_equal(d[:10000], np.rint(d[:10000])):
        raise ValueError("This test needs raw counts: give the layer that holds them.")
    return layer


@recorded
def pseudobulk(a, sample, condition, compare, block=None, cells=None, group=None, layer=None, least=10):
    """Differential expression between two conditions, with samples as the replicates.

    Counts are summed per sample (TMM, log CPM, moderated t-test). ``cells`` is a mask, or a label of ``group``.
    """
    layer = _counts_layer(a, layer)
    codes, names, side, blocks_ = _sides(a, sample, condition, tuple(compare), block)
    if cells is not None:
        mask = (a.obs[group].astype(str) == cells).to_numpy() if isinstance(cells, str) else np.asarray(cells, bool)
        codes = np.where(mask, codes, -1)
    size = np.bincount(codes[codes >= 0], minlength=len(names))
    use = np.flatnonzero((side >= 0) & (size >= least))
    few = min((side[use] == 0).sum(), (side[use] == 1).sum())
    if few < 2:
        raise ValueError(f"Each condition needs at least two samples with {least} cells or more.")
    c = _sums(a, codes, len(names), layer)[use]
    lib = c.sum(1)
    cpm = c / lib[:, None] * 1e6
    keep = ((cpm >= 10 / np.median(lib) * 1e6).sum(0) >= few) & (c.sum(0) >= 15)
    y = log_cpm(c[:, keep], tmm(c[:, keep]))
    r = moderated(y, design(side[use], None if blocks_ is None else blocks_[use]), a.var_names[keep])
    return r.rename(columns={"effect": "log2_fold_change", "mean": "mean_log2_cpm"}).sort_values("p")


@recorded
def interaction(a, sample, condition, compare, part, parts, cells=None, group=None, layer=None, least=10):
    """Does the change between two conditions differ between two parts of the same samples?

    ``part`` is an ``obs`` column, such as a region or a cell type, and ``parts`` names the two labels to compare.
    Counts are summed per sample and part. The model has one term per sample, so each animal or patient is compared
    with itself. ``log2_difference`` is the change in the second part minus the change in the first. Only samples with
    at least ``least`` cells in both parts are used. ``cells`` is a mask, or a label of ``group``.
    """
    layer = _counts_layer(a, layer)
    codes, names, side, _ = _sides(a, sample, condition, tuple(compare), None)
    first, second = (a.obs[part].astype(str) == p for p in parts)
    use = (first | second).to_numpy()
    if cells is not None:
        use &= (a.obs[group].astype(str) == cells).to_numpy() if isinstance(cells, str) else np.asarray(cells, bool)
    unit = np.where(use & (codes >= 0), 2 * codes + second.to_numpy(), -1)
    size = np.bincount(unit[unit >= 0], minlength=2 * len(names)).reshape(-1, 2)
    keep = np.flatnonzero((side >= 0) & (size >= least).all(1))
    few = min((side[keep] == 0).sum(), (side[keep] == 1).sum())
    if few < 2:
        raise ValueError(f"Each condition needs at least two samples with {least} cells or more in both parts.")
    c = _sums(a, unit, 2 * len(names), layer)[np.column_stack([2 * keep, 2 * keep + 1]).ravel()]
    lib = c.sum(1)
    genes = ((c / lib[:, None] * 1e6 >= 10 / np.median(lib) * 1e6).sum(0) >= few) & (c.sum(0) >= 15)
    y = log_cpm(c[:, genes], tmm(c[:, genes]))
    of, in_second = np.repeat(np.arange(len(keep)), 2), np.tile([0.0, 1.0], len(keep))
    changed = side[keep][of] == 1
    x = np.column_stack([np.ones(len(of)), changed * in_second, in_second, *[(of == s).astype(float) for s in range(1, len(keep))]])
    r = moderated(y, x, a.var_names[genes])
    for i, p in enumerate(parts):
        v = y[:, i::2]
        r.insert(1 + i, f"log2 fold change in {p}", v[:, side[keep] == 1].mean(1) - v[:, side[keep] == 0].mean(1))
    return r.rename(columns={"effect": "log2_difference", "mean": "mean_log2_cpm"}).sort_values("p")


@recorded
def shares(a, group, sample, condition, compare, block=None):
    """Change in the share of each cell group, on the logit scale (propeller, Phipson et al. 2022)."""
    codes, names, side, blocks_ = _sides(a, sample, condition, tuple(compare), block)
    lab, types = labels(a, group)
    t = np.zeros((len(names), len(types)))
    np.add.at(t, (codes, lab), 1)
    use = (side >= 0) & (t.sum(1) > 0)
    t, side = t[use], side[use]
    keep = t.any(0)
    p = (t[:, keep] + 0.5) / (t[:, keep] + 0.5).sum(1, keepdims=True)
    r = moderated(np.log(p / (1 - p)).T, design(side, None if blocks_ is None else blocks_[use]), np.asarray(types)[keep])
    part = t / t.sum(1, keepdims=True)
    r.insert(0, f"share in {compare[0]}", part[side == 0].mean(0)[keep])
    r.insert(1, f"share in {compare[1]}", part[side == 1].mean(0)[keep])
    return r.drop(columns=["effect", "mean"]).sort_values("p")


@recorded
def sample_map(a, sample, layer=None, k=2):
    """Principal components of the summed counts of each sample."""
    layer = _counts_layer(a, layer)
    codes, names = labels(a, sample)
    c = _sums(a, codes, len(names), layer)
    c = c[:, c.sum(0) >= 10 * len(c)]
    y = log_cpm(c, tmm(c))
    u, s, v = np.linalg.svd(y - y.mean(1, keepdims=True), full_matrices=False)
    f = pd.DataFrame(v[:k].T * s[:k], index=names, columns=[f"PC{i + 1}" for i in range(k)])
    f.attrs["variance_ratio"] = s[:k] ** 2 / (s**2).sum()
    return f


# ---------------------------------------------------------------- integration


def _unit(x):
    return np.ascontiguousarray(x / np.maximum(np.linalg.norm(x, axis=1, keepdims=True), 1e-12), "f4")


def _learn(x, batch, nb, k, theta, sigma, ridge, rounds, inner, seed):
    n, d = x.shape
    rng = np.random.default_rng(seed)
    z, c = x.copy(), _unit(x)
    some = np.linspace(0, n - 1, min(n, 20000)).astype(int)
    y = _unit(kmeans(c[some], k, seed=seed, rounds=25, restarts=1)[1])
    r = np.zeros((n, k), "f4")
    share = np.bincount(batch, minlength=nb) / n
    seen, total, push = np.zeros((k, nb)), np.zeros(k), np.zeros((k, nb))

    def sweep(order, size, strength):
        for lo in range(0, n, size):
            K.harmony_block(lo, min(n, lo + size), order, d, c, k, y, batch, nb, share, sigma, strength, r, seen, total, push)

    def sums(rows):
        out = np.zeros((k, nb, d))
        K.harmony_sums(n, d, rows, k, r, batch, nb, out)
        return out

    sweep(np.arange(n, dtype="i4"), n, 0.0)
    steps, before = [], np.inf
    for _ in range(rounds):
        last = np.inf
        for it in range(inner):
            y[:] = _unit(sums(c).sum(1))
            sweep(rng.permutation(n).astype("i4"), -(-n // 20), theta)
            pick = slice(None, None, max(1, n // 4000))
            p = r[pick]
            fit = (p * (2 * (1 - c[pick] @ y.T) + sigma * np.log(np.maximum(p, 1e-30)))).sum() * max(1, n // 4000)
            now = fit + sigma * theta * (seen * np.log((seen + 1) / (total[:, None] * share + 1))).sum()
            done = it > 1 and abs(last - now) < 1e-4 * abs(now)
            last = now
            if done:
                break
        # Ridge regression on the batch within each soft cluster, in closed form for one batch variable.
        s = sums(x)
        w = ridge / (seen + ridge)
        base = (s * w[:, :, None]).sum(1) / np.maximum((seen * w).sum(1), 1e-12)[:, None]
        shift = (s - seen[:, :, None] * base[:, None]) / (seen + ridge)[:, :, None]
        steps.append((y.copy(), push.copy(), shift))
        K.harmony_correct(0, n, d, x, k, r, batch, nb, shift, z)
        c[:] = _unit(z)
        if abs(before - last) < 1e-4 * abs(last):
            break
        before = last
    return z, steps


@recorded
def harmony(a, batch, basis="X_pca", key=None, theta=2.0, sigma=0.1, ridge=1.0, rounds=10, inner=12, seed=0, most=30000):
    """Align samples in principal component space (Harmony, Korsunsky et al. 2019).

    Above ``most`` cells the shifts are learned on an even sample of each batch and then applied to every cell.
    The result replaces ``obsm[basis]`` unless ``key`` is given; the original stays in ``obsm[basis + "_unaligned"]``.
    """
    x = np.ascontiguousarray(a.obsm[basis], "f4")
    codes, names = labels(a, batch)
    codes = np.ascontiguousarray(codes, "i4")
    n, d = x.shape
    if n <= most:
        z, steps = _learn(x, codes, len(names), min(100, max(5, round(n / 30))), theta, sigma, ridge, rounds, inner, seed)
    else:
        rows = []
        for b in range(len(names)):
            at = np.flatnonzero(codes == b)
            rows.append(at[np.linspace(0, len(at) - 1, min(len(at), max(500, round(most * len(at) / n)))).astype(int)])
        rows = np.concatenate(rows)
        k = min(100, round(len(rows) / 30))
        _, steps = _learn(np.ascontiguousarray(x[rows]), np.ascontiguousarray(codes[rows]), len(names), k, theta, sigma, ridge, rounds, inner, seed)
        z = x.copy()

        def run(lo, hi):
            part, b, r, m = np.ascontiguousarray(x[lo:hi]), codes[lo:hi].copy(), np.empty((hi - lo, k), "f4"), hi - lo
            now = part.copy()
            for y, push, shift in steps:
                c = _unit(now)
                K.harmony_assign(0, m, d, c, k, y, b, len(names), sigma, push.copy(), r)
                K.harmony_correct(0, m, d, part, k, r, b, len(names), shift, now)
            z[lo:hi] = now

        blocks(n, run, least=5000)
    if key is None:
        a.obsm[basis + "_unaligned"] = a.obsm[basis]
    a.obsm[key or basis] = z
    return len(steps)


def mixing(idx, batch):
    """Mean entropy of the batch labels among the neighbors in ``idx``: 0 is apart, 1 is as in the whole data."""
    b = pd.factorize(np.asarray(batch))[0]
    m = b.max() + 1
    p = np.stack([(b[idx] == j).mean(1) for j in range(m)], 1)
    return float(-special.xlogy(p, p).sum(1).mean() / stats.entropy(np.bincount(b)))


# ---------------------------------------------------------------- clusterings


@recorded
def subcluster(a, group, label, resolution=0.5, key=None, n_top=2000, k=15, seed=0):
    """Clusters inside one group. The other groups keep their names."""
    on = (a.obs[group].astype(str) == label).to_numpy()
    b = a[on].copy()
    if b.n_vars > 500:
        ex.variable_genes(b, n_top)
    ex.pca(b, min(20, b.n_vars - 1, b.n_obs - 1), seed=seed)
    ex.neighbors(b, min(k, b.n_obs - 1), seed=seed)
    lab = ex.leiden_labels(b.obsp["connectivities"], resolution, seed)
    out = a.obs[group].astype(str).to_numpy(dtype=object)
    out[on] = [f"{label}.{i + 1}" for i in lab]
    a.obs[key or f"{group} split"] = pd.Categorical(out)
    return int(lab.max() + 1)


def agreement(first, second):
    """Adjusted Rand index, normalized mutual information and the cross table of two groupings."""
    t = pd.crosstab(np.asarray(first), np.asarray(second))
    x = t.to_numpy(float)
    n, r, c = x.sum(), x.sum(1), x.sum(0)
    pairs = lambda v: (v * (v - 1) / 2).sum()  # noqa: E731
    want = pairs(r) * pairs(c) / (n * (n - 1) / 2)
    top = (pairs(r) + pairs(c)) / 2
    h = lambda v: stats.entropy(v.ravel())  # noqa: E731
    both = h(r) + h(c)
    return {"ari": 1.0 if top == want else (pairs(x) - want) / (top - want), "nmi": 2 * (both - h(x)) / both if both else 1.0, "table": t}


@recorded
def domains(a, weight=0.8, resolution=0.6, k=0, basis="X_pca", key="Spatial domain", graph=None, seed=0):
    """Clusters on a cell's components beside the mean of its neighbors (after BANKSY, Singhal et al. 2024)."""
    g = spatial_graph(a, graph)
    x = np.ascontiguousarray(a.obsm[basis], "f4")
    near = np.empty_like(x)
    blocks(len(x), lambda lo, hi: K.neighbour_mean(lo, hi, g.ip, g.ix, x.shape[1], x, near))
    both = np.ascontiguousarray(np.hstack([np.sqrt(1 - weight) * x, np.sqrt(weight) * near]), "f4")
    if k > 1:
        lab = kmeans(both, k, seed=seed)[0]
    else:
        idx, dist = dense_knn(both, 15, seed=seed)
        w = np.empty(dist.shape, "f4")
        blocks(len(dist), lambda lo, hi: K.fuzzy_weights(lo, hi, 15, dist, w))
        lab = ex.leiden_labels(symmetric(idx, w).scipy(), resolution, seed)
    size = np.bincount(lab)
    rank = np.argsort(np.argsort(-size, kind="stable"))
    a.obs[key] = pd.Categorical([f"Domain {i + 1}" for i in rank[lab]], [f"Domain {i + 1}" for i in range(len(size))])


# ---------------------------------------------------------------- naming cells


@recorded
def _list_scores(a, codes, m, lists):
    """Mean scaled expression of each gene list in each group, and the scaled expression of its genes."""
    at = {g.upper(): i for i, g in enumerate(a.var_names)}
    mean = _sums(a, codes, m) / np.bincount(codes, minlength=m)[:, None]
    sd = mean.std(0)
    z = np.clip(np.divide(mean - mean.mean(0), sd, out=np.zeros_like(mean), where=sd > 1e-9), -2, 3)
    score = {}
    for name, genes in lists.items():
        on = [at[g.upper()] for g in genes if g.upper() in at]
        if len(on) > 1 or (on and len(genes) == 1):
            score[name] = z[:, on].sum(1) / np.sqrt(len(on) * max(2, len(on)))
    return score, {g.upper(): z[:, at[g.upper()]] for genes in lists.values() for g in genes if g.upper() in at}


def annotate(a, group, markers, key="Cell type", least=0.35, margin=0.1):
    """Name each group after the marker list that scores best in it. ``markers`` is {name: [genes]}.

    Each gene is scaled across groups. A group stays "Not assigned" when no list is clearly ahead. Returns the scores.
    """
    codes, names = labels(a, group)
    s = pd.DataFrame(_list_scores(a, codes, len(names), markers)[0], index=names)
    order = np.sort(s.to_numpy(), 1)[:, ::-1]
    clear = (order[:, 0] >= least) & ((order[:, 0] - order[:, 1] >= margin) if s.shape[1] > 1 else True)
    best = np.where(clear, s.columns.to_numpy()[s.to_numpy().argmax(1)], "Not assigned")
    a.obs[key] = pd.Categorical(best[codes])
    return s


def regions(name=None):
    """The region lists that come with Lumen: {region: (genes, words found in cell type names)}."""
    d = json.loads((Path(__file__).parent / "web" / "data" / "regions.json").read_text())
    if name is None:
        return list(d)
    out = {}
    for line in d[name].splitlines():
        region, rest = line.split(":", 1)
        genes, _, words = rest.partition("|")
        out[region.strip()] = ([g for g in genes.replace(",", " ").split()], [w.strip() for w in words.split(",") if w.strip()])
    return out


def _matches(word, label):
    return re.search(rf"(?<![a-z0-9]){re.escape(word.lower())}" + (r"(?![a-z0-9])" if len(word) < 4 else ""), label.lower()) is not None


def annotate_domains(a, domain, lists, cells=None, key="Domain name", least=0.35, margin=0.1):
    """Suggest a name for each domain from region markers and, with ``cells``, from the cell types inside it.

    ``lists`` is the name of a built-in list (see ``regions()``) or {region: (genes, words)}. The marker score is the
    mean of the scaled expression of the genes, as in ``annotate``. The cell score is the log2 ratio of the share
    of matching cell types in the domain to their share elsewhere in the sample, between -2 and 2. Both count
    the same. A domain stays "Not assigned" when nothing reaches ``least`` or the lead is below ``margin``;
    with two equal fits of at least 1 it gets both names. Returns one row of evidence per domain.
    """
    lists = regions(lists) if isinstance(lists, str) else lists
    lists = {k: v if isinstance(v, tuple) else (v, []) for k, v in lists.items()}
    codes, names = labels(a, domain)
    score, z = _list_scores(a, codes, len(names), {k: g for k, (g, _) in lists.items()})
    evidence = [[] for _ in names]
    if cells is not None:
        of, types = labels(a, cells)
        t = np.zeros((len(names), len(types)))
        np.add.at(t, (codes, of), 1)
        inside, rest = t / np.maximum(t.sum(1, keepdims=True), 1), (t.sum(0) - t) / np.maximum(t.sum() - t.sum(1, keepdims=True), 1)
        for k, (_, words) in lists.items():
            on = [i for i, c in enumerate(types) if any(_matches(w, c) for w in words)]
            if on:
                ratio = np.clip(np.log2((inside[:, on].sum(1) + 0.01) / (rest[:, on].sum(1) + 0.01)), -2, 2)
                score[k] = (score[k] + ratio) / 2 if k in score else ratio / 2
        lift = np.log2((inside + 0.01) / (rest + 0.01))
        evidence = [[f"{types[j]} {inside[i, j]:.0%}" for j in np.argsort(-lift[i])[:3] if lift[i, j] > 0.5] for i in range(len(names))]
    s = pd.DataFrame(score, index=names)
    rows, called = [], []
    for i, name in enumerate(names):
        v = s.iloc[i].sort_values(ascending=False, kind="stable")
        lead = v.iloc[0] - (v.iloc[1] if len(v) > 1 else -np.inf)
        both = v.iloc[0] >= 1 and lead < margin
        called.append(f"{v.index[0]} or {v.index[1]}" if both else v.index[0] if v.iloc[0] >= least and lead >= margin else "Not assigned")
        high = sorted(((z[g.upper()][i], g) for g in dict.fromkeys(lists[v.index[0]][0]) if g.upper() in z), reverse=True)
        rows.append([called[-1], v.index[0], v.iloc[0], v.index[1] if len(v) > 1 else "", lead, ", ".join(g for x, g in high[:4] if x > 0.3), ", ".join(evidence[i]), int((codes == i).sum())])
    a.obs[key] = pd.Categorical(np.array(called, object)[codes])
    return pd.DataFrame(rows, index=names, columns=["name", "best fit", "score", "second", "lead", "markers", "cell types", "cells"])


def profiles(reference, group, layer=None):
    """Mean profile of each label of an annotated dataset, for ``match_reference``."""
    codes, names = labels(reference, group)
    mean = _sums(reference, codes, len(names), layer) / np.bincount(codes, minlength=len(names))[:, None]
    return pd.DataFrame(mean, index=names, columns=reference.var_names)


def builtin_reference(level="class"):
    """Mean profiles of mouse brain cells by class or subclass (Zhang et al. 2023, CC BY 4.0).

    The cell type names follow the Allen whole mouse brain taxonomy (CC BY-NC 4.0, non-commercial use only).
    """
    r = json.loads((Path(__file__).parent / "web" / "data" / "ref-mouse-brain.json").read_text())
    part = r["levels"][level]
    return pd.DataFrame(np.reshape(part["mean"], (len(r["genes"]), -1)).T, index=part["types"], columns=r["genes"])


@recorded
def match_reference(a, reference, key="Cell type (reference)", group=None, top=500):
    """Give each cell, or each group of cells, the reference type with the highest correlation."""
    at = {g.upper(): i for i, g in enumerate(reference.columns)}
    shared = [(j, at[g.upper()]) for j, g in enumerate(a.var_names) if g.upper() in at]
    if len(shared) < 20:
        raise ValueError(f"Only {len(shared)} genes are shared with the reference. At least 20 are needed.")
    m = reference.to_numpy(float)
    shared = sorted(shared, key=lambda s: -m[:, s[1]].var())[:top]
    p = m[:, [r for _, r in shared]]
    p = p - p.mean(1, keepdims=True)
    p = np.ascontiguousarray((p / np.maximum(np.linalg.norm(p, axis=1, keepdims=True), 1e-12)).T, "f4")
    keep = np.full(a.n_vars, -1, "i4")
    keep[[j for j, _ in shared]] = np.arange(len(shared))
    ip, ix, d, (n, _) = csr(a.X)
    out = np.empty((n, len(m)), "f4")
    blocks(n, lambda lo, hi: K.profile_match(lo, hi, ip, ix, d, keep, len(shared), len(m), p, out))
    best = out.argmax(1)
    if group:
        codes, names = labels(a, group)
        best = np.array([out[codes == c].mean(0).argmax() for c in range(len(names))])[codes]
    two = np.partition(out, -2, axis=1)[:, -2:]
    a.obs[key] = pd.Categorical(reference.index.to_numpy()[best])
    a.obs["Match to reference"] = two[:, 1]
    a.obs["Lead over second match"] = two[:, 1] - two[:, 0]
    return len(shared)


# ---------------------------------------------------------------- differences


@recorded
def between(a, group, first, second):
    """Wilcoxon rank sum test of one group against another, on single cells."""
    b = a[a.obs[group].astype(str).isin([first, second]).to_numpy()].copy()
    b.obs["_side"] = pd.Categorical(b.obs[group].astype(str), [first, second])
    r = ex.rank_genes(b, "_side")
    return r[r.group == first].drop(columns="group").reset_index(drop=True)


def gene_sets(result, sets, by=None, rho=0.01, least=5):
    """Are the genes of a set ranked above the others? Camera test on a gene statistic (Wu and Smyth 2012).

    ``result`` is a table from ``pseudobulk`` or ``between``, or a Series of statistics by gene.
    """
    if isinstance(result, pd.DataFrame):
        by = by or ("t" if "t" in result else "z")
        result = result.set_index("gene")[by] if "gene" in result else result[by]
    stat = result.to_numpy(float)
    at = {g.upper(): i for i, g in enumerate(result.index)}
    n, mean, var, rows = len(stat), stat.mean(), stat.var(ddof=1), []
    for name, genes in sets.items():
        on = sorted({at[g.upper()] for g in genes if g.upper() in at})
        m = len(on)
        if m < least or m > n - 2:
            continue
        delta = n / (n - m) * (stat[on].mean() - mean)
        pooled = ((n - 1) * var - delta**2 * m * (n - m) / n) / (n - 2)
        t = delta / np.sqrt(pooled * ((1 + (m - 1) * rho) / m + 1 / (n - m)))
        rows.append((name, m, delta, t, 2 * stats.t.sf(abs(t), n - 2)))
    f = pd.DataFrame(rows, columns=["set", "genes", "difference", "t", "p"])
    f["q"] = bh(f.p.to_numpy()) if len(f) else []
    return f.sort_values("p", ignore_index=True)
