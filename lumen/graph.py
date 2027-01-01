"""Spatial and feature-space neighbor graphs."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import sparse

from .kernels import K, blocks
from .record import recorded


@dataclass
class Graph:
    """CSR graph with sorted rows: ``ip`` (i64), ``ix`` (i32), weights ``w`` (f32)."""

    ip: np.ndarray
    ix: np.ndarray
    w: np.ndarray

    @property
    def n(self):
        return len(self.ip) - 1

    @property
    def degree(self):
        return np.diff(self.ip)

    def scipy(self):
        return sparse.csr_matrix((self.w, self.ix, self.ip), (self.n, self.n))

    def binary(self):
        return Graph(self.ip, self.ix, np.ones(len(self.ix), "f4"))

    def row_standardized(self):
        s = np.asarray(self.scipy().sum(1), "f8").ravel()
        inv = np.divide(1, s, out=np.zeros_like(s), where=s > 0)
        return Graph(self.ip, self.ix, (self.w * np.repeat(inv, self.degree)).astype("f4"))

    @classmethod
    def of(cls, m):
        if isinstance(m, cls):
            return m
        m = sparse.csr_matrix(m, copy=True)
        m.sum_duplicates()
        m.eliminate_zeros()
        return cls(m.indptr.astype("i8"), m.indices.astype("i4"), m.data.astype("f4"))


class Grid:
    """Uniform cell list over 2D or 3D points, the index behind every spatial query."""

    def __init__(self, xyz, size=None, per_cell=3.0):
        xyz = np.asarray(xyz)
        if xyz.ndim != 2 or xyz.shape[1] not in (2, 3) or not len(xyz):
            raise ValueError("Coordinates must be a nonempty n by 2 or n by 3 array.")
        if not np.isfinite(xyz).all():
            raise ValueError("Coordinates must be finite.")
        self.n, self.dims = xyz.shape
        cols = [np.ascontiguousarray(xyz[:, j], "f4") for j in range(self.dims)]
        while len(cols) < 3:
            cols.append(np.zeros(self.n, "f4"))
        self.x, self.y, self.z = cols
        low = np.array([c.min() for c in cols], "f8")
        span = np.array([c.max() for c in cols], "f8") - low
        used = span > 0
        if size is None:
            d = max(1, used.sum())
            size = (np.prod(span[used]) * per_cell / self.n) ** (1 / d) if used.any() else 1.0
        # Keep the number of cells in proportion to the number of points.
        size = max(float(size), 1e-12)
        while np.prod(np.floor(span / size) + 1) > 4 * self.n + 64:
            size *= 1.26
        shape = np.floor(span / size) + 1
        self.size = size
        self.geo = np.array([*low, 1 / size, *shape], "f8")
        cells = int(shape.prod())
        self.start = np.empty(cells + 1, "i8")
        self.order = np.empty(self.n, "i4")
        self.sx, self.sy, self.sz = (np.empty(self.n, "f4") for _ in range(3))
        K.grid_build(self.n, self.x, self.y, self.z, self.geo, np.empty(self.n, "i4"), self.start, self.order, self.sx, self.sy, self.sz)

    def _queries(self, points):
        if points is None:
            return self.x, self.y, self.z, self.order, 1
        p = np.asarray(points, "f4")
        cols = [np.ascontiguousarray(p[:, j]) for j in range(p.shape[1])]
        while len(cols) < 3:
            cols.append(np.zeros(len(p), "f4"))
        return *cols, np.arange(len(p), dtype="i4"), 0

    def knn(self, k, points=None):
        """Indices and distances of the k nearest points. -1 marks a missing neighbor."""
        x, y, z, visit, own = self._queries(points)
        idx = np.empty((len(x), k), "i4")
        dist = np.empty((len(x), k), "f4")
        blocks(len(x), lambda a, b: K.grid_knn(a, b, visit, x, y, z, own, self.geo, self.start, self.order, self.sx, self.sy, self.sz, k, idx, dist))
        return idx, dist

    def radius(self, r, points=None):
        """Neighbors within ``r`` as CSR arrays (ip, ix, distance)."""
        x, y, z, visit, own = self._queries(points)
        n = len(x)
        count = np.empty(n, "i8")
        ip = np.zeros(n + 1, "i8")
        none_i, none_f = np.empty(1, "i4"), np.empty(1, "f4")

        def run(a, b, fill, ix, d):
            K.grid_radius(a, b, visit, x, y, z, own, self.geo, self.start, self.order, self.sx, self.sy, self.sz, float(r), fill, count, ip, ix, d)

        blocks(n, lambda a, b: run(a, b, 0, none_i, none_f))
        np.cumsum(count, out=ip[1:])
        ix, d = np.empty(max(1, ip[-1]), "i4"), np.empty(max(1, ip[-1]), "f4")
        blocks(n, lambda a, b: run(a, b, 1, ix, d))
        return ip, ix[: ip[-1]], d[: ip[-1]]


def symmetric(idx, weight=None):
    """Union of directed neighbor lists as a symmetric :class:`Graph`."""
    n, k = idx.shape
    val = np.ones(idx.shape, "f4") if weight is None else np.ascontiguousarray(weight, "f4")
    ip, ix, w = np.empty(n + 1, "i8"), np.empty(2 * n * k, "i4"), np.empty(2 * n * k, "f4")
    nnz = K.symmetrize(n, k, np.ascontiguousarray(idx, "i4"), val, ip, ix, w)
    return Graph(ip, ix[:nnz].copy(), w[:nnz].copy())


def _balance(x, center, lab, rng, most=2.5):
    """Split crowded partitions, which would otherwise take most of the search time."""
    d = x.shape[1]
    want = most * len(x) / len(center)
    for _ in range(4):
        size = np.bincount(lab, minlength=len(center))
        crowded = np.flatnonzero(size > want)
        if not len(crowded):
            break
        order = np.argsort(lab, kind="stable")
        end = np.cumsum(size)
        for c in crowded:
            rows = order[end[c] - size[c] : end[c]]
            parts = int(min(64, np.ceil(2 * size[c] / want)))
            some = rows if len(rows) <= 64 * parts else rng.choice(rows, 64 * parts, replace=False)
            _, sub, _ = kmeans(x[some], parts, rounds=8, restarts=1)
            sub = np.ascontiguousarray(sub, "f4")
            own, near = np.ascontiguousarray(x[rows]), np.empty(len(rows), "i4")
            K.assign_centres(0, len(rows), d, own, parts, sub, near)
            lab[rows] = np.where(near == 0, c, len(center) + near - 1)
            center = np.concatenate([center, sub[1:]])
            center[c] = sub[0]
    return np.ascontiguousarray(center, "f4"), lab


def dense_knn(x, k, probe=None, lists=None, seed=0):
    """k nearest rows of a dense matrix. Exact up to 4,096 rows, otherwise an inverted
    file search that scans the ``probe`` nearest of ``lists`` partitions."""
    x = np.ascontiguousarray(x, "f4")
    n, d = x.shape
    if k >= n:
        raise ValueError("k must be smaller than the number of rows.")
    if lists is None:
        lists = 1 if n <= 4096 else int((1 if n <= 50000 else 2) * np.sqrt(n))
    probe = min(lists, probe or max(1, 16))
    if lists == 1:
        center = np.zeros((1, d), "f4")
        lab = np.zeros(n, "i4")
    else:
        rng = np.random.default_rng(seed)
        sample = x[np.sort(rng.choice(n, min(n, lists * 64), replace=False))]
        _, center, _ = kmeans(sample, lists, seed=seed, rounds=8, restarts=1)
        lab = np.empty(n, "i4")
        blocks(n, lambda a, b: K.assign_centres(a, b, d, x, lists, center, lab))
        center, lab = _balance(x, center, lab, rng)
        lists = len(center)
    order = np.argsort(lab, kind="stable").astype("i4")
    start = np.concatenate([[0], np.cumsum(np.bincount(lab, minlength=lists))]).astype("i8")
    idx, dist = np.empty((n, k), "i4"), np.empty((n, k), "f4")
    blocks(
        n,
        lambda a, b: K.dense_knn(a, b, d, x, lists, center, start, order, probe, k, idx, dist, np.empty(probe, "i4"), np.empty(probe, "f4")),
        least=256,
    )
    return idx, dist


def kmeans(x, k, seed=0, rounds=100, restarts=4):
    """Labels, centers and within-cluster sum of squares of the best of several restarts."""
    from .kernels import workers

    x = np.ascontiguousarray(x, "f4")
    n, d = x.shape
    if not 1 <= k <= n:
        raise ValueError("k must lie between 1 and the number of rows.")

    def run(r):
        lab, center = np.empty(n, "i4"), np.empty((k, d), "f4")
        cost = K.kmeans(n, d, x, k, seed * 1000 + r, rounds, lab, center, np.empty(k * d, "f8"), np.empty(n, "f8"), np.empty(k, "i8"))
        return cost, r, lab, center

    cost, _, lab, center = min(workers(range(restarts), run), key=lambda t: t[:2])
    return lab, center, cost


def coordinates(a, basis="spatial"):
    if basis not in a.obsm:
        raise KeyError(f"obsm[{basis!r}] is missing.")
    xy = np.asarray(a.obsm[basis], "f8")
    return xy[:, :3] if xy.shape[1] >= 3 else xy[:, :2]


@recorded
def spatial_neighbors(a, method="knn", k=6, radius=None, basis="spatial", sample=None):
    """Build the spatial graph.

    Parameters
    ----------
    method
        ``"knn"`` joins each point to its ``k`` nearest, in either direction.
        ``"radius"`` joins points within ``radius``. ``"delaunay"`` uses the
        triangulation, cut at ``radius`` when given. ``"hex"`` uses ``obs`` columns
        ``array_row`` and ``array_col`` of a Visium array.
    sample
        ``obs`` column of section labels. Points of different sections never connect.

    Writes ``obsp["spatial_connectivities"]`` and ``obsp["spatial_distances"]``.
    """
    xy = coordinates(a, basis)
    n = len(xy)
    if method == "hex":
        row, col = (np.asarray(a.obs[c]).astype(int) for c in ("array_row", "array_col"))
        where = {(r, c): i for i, (r, c) in enumerate(zip(row, col))}
        pairs = [
            (i, where[(r + p, c + q)])
            for (r, c), i in where.items()
            for p, q in ((0, 2), (0, -2), (1, 1), (1, -1), (-1, 1), (-1, -1))
            if (r + p, c + q) in where
        ]
        i, j = np.array(pairs).T
        m = sparse.csr_matrix((np.ones(len(i), "f4"), (i, j)), (n, n))
    elif method == "delaunay":
        from scipy.spatial import Delaunay

        t = Delaunay(xy).simplices
        i = np.concatenate([t[:, p] for p in range(t.shape[1]) for q in range(t.shape[1]) if p != q])
        j = np.concatenate([t[:, q] for p in range(t.shape[1]) for q in range(t.shape[1]) if p != q])
        if radius:
            near = np.linalg.norm(xy[i] - xy[j], axis=1) <= radius
            i, j = i[near], j[near]
        m = sparse.csr_matrix((np.ones(len(i), "f4"), (i, j)), (n, n))
        m.data[:] = 1
    elif method in ("knn", "radius"):
        codes = np.zeros(n, int) if sample is None else np.asarray(a.obs[sample].astype("category").cat.codes)
        rows, cols = [], []
        for c in np.unique(codes):
            at = np.flatnonzero(codes == c)
            grid = Grid(xy[at], size=radius if method == "radius" else None)
            if method == "knn":
                g = symmetric(grid.knn(min(k, len(at) - 1))[0])
                ip, ix = g.ip, g.ix
            else:
                if not radius or radius <= 0:
                    raise ValueError("Give a positive radius.")
                ip, ix, _ = grid.radius(radius)
            rows.append(np.repeat(at, np.diff(ip)))
            cols.append(at[ix])
        rows, cols = np.concatenate(rows), np.concatenate(cols)
        m = sparse.csr_matrix((np.ones(len(rows), "f4"), (rows, cols)), (n, n))
    else:
        raise ValueError("method must be knn, radius, delaunay or hex.")
    if sample is not None and method in ("hex", "delaunay"):
        codes = np.asarray(a.obs[sample].astype("category").cat.codes)
        m = m.tocoo()
        same = codes[m.row] == codes[m.col]
        m = sparse.csr_matrix((m.data[same], (m.row[same], m.col[same])), (n, n))
    m = m.tocsr()
    m.sort_indices()
    i = np.repeat(np.arange(n), np.diff(m.indptr))
    d = np.linalg.norm(xy[i] - xy[m.indices], axis=1)
    a.obsp["spatial_connectivities"] = m
    a.obsp["spatial_distances"] = sparse.csr_matrix((d.astype("f4"), m.indices, m.indptr), m.shape)
    a.uns["spatial_neighbors"] = {"method": method, "k": k, "radius": radius or 0.0}
    return Graph.of(m)


def spatial_graph(a, graph=None):
    """The stored spatial graph, or the one given."""
    if graph is not None:
        return Graph.of(graph)
    if "spatial_connectivities" not in a.obsp:
        raise KeyError("Run graph.spatial_neighbors(a) first.")
    return Graph.of(a.obsp["spatial_connectivities"])
