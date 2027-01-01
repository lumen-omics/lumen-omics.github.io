"""Inputs for the comparison, written as raw little-endian columns that Python and the browser both read.

    python data.py OUT lymph=lymph_proc.h5ad merfish=merfish.h5ad uniform-1m=1000000 uniform-10m=10000000
"""
import json, sys
from pathlib import Path
import anndata as ad, numpy as np
from scipy.sparse import csc_matrix
from scipy.spatial import cKDTree

GENES = {"lymph": 200, "merfish": 50, "uniform-1m": 10, "uniform-10m": 2}
out = Path(sys.argv[1])
for pair in sys.argv[2:]:
    name, source = pair.split("=", 1)
    rng, g = np.random.default_rng(1), GENES[name]
    if source.isdigit():
        n = int(source)
        xyz = (rng.random((n, 2)) * np.sqrt(n) * 10).astype("f4")
        s = xyz / xyz.max()
        labels = (np.minimum(s[:, 0] * 5, 4).astype("i4") * 2 + (s[:, 1] > 0.5)).astype("i4")
        noise = rng.random(n) < 0.3
        labels[noise] = rng.integers(0, 10, noise.sum())
        x = np.stack([np.log1p(rng.poisson(1 + (labels == k % 10) * 2)) for k in range(g)]).astype("f4")
    else:
        a = ad.read_h5ad(source)
        xyz = np.asarray(a.obsm["spatial3d"] if "spatial3d" in a.obsm else a.obsm["spatial"], "f4")
        n, m = len(xyz), csc_matrix(a.X)
        v = np.asarray(m.multiply(m).mean(0) - np.square(m.mean(0))).ravel()
        x = m[:, np.sort(np.argsort(-v)[:g])].toarray().T.astype("f4")
        key = next(k for k in ("leiden", "Cluster", "Cell_class", "cluster") if k in a.obs)
        labels = a.obs[key].astype("category").cat.codes.to_numpy("i4")
    ix = np.sort(cKDTree(xyz).query(xyz, 7, workers=-1)[1][:, 1:], 1).astype("i4").ravel()
    m = int(labels.max()) + 1
    src = np.repeat(labels, 6).astype("i8")
    observed = np.bincount(src * m + labels[ix], minlength=m * m).astype("i8")
    lo, hi = xyz[:, :2].min(0), xyz[:, :2].max(0)
    c, r, t = (lo + hi) / 2, (hi - lo) * 0.32, np.arange(64) * 2 * np.pi / 64
    k = 1 + 0.12 * np.sin(5 * t)  # a hand-drawn outline of 64 corners around the middle
    folder = out / name
    folder.mkdir(parents=True, exist_ok=True)
    for key, v in dict(x=xyz[:, 0], y=xyz[:, 1], genes=x, ix=ix, lab=labels, observed=observed,
                       ip=np.arange(n + 1, dtype="i8") * 6, w=np.full(6 * n, 1 / 6, "f4"),
                       vx=(c[0] + r[0] * k * np.cos(t)).astype("f4"), vy=(c[1] + r[1] * k * np.sin(t)).astype("f4")).items():
        np.ascontiguousarray(v).tofile(folder / f"{key}.bin")
    scale = float(min(1200 / (hi - lo)[0], 800 / (hi - lo)[1]) * 0.98)
    (folder / "meta.json").write_text(json.dumps(dict(
        name=name, n=n, genes=x.shape[0], labels=m, left=float(lo[0]), top=float(lo[1]), scale=scale, w=1200, h=800)))
    print(name, n, x.shape, m, flush=True)
