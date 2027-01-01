"""Three-dimensional tissue: section alignment, density volumes and surfaces."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .graph import Grid
from .kernels import K


@dataclass
class Volume:
    """Values on a regular lattice, indexed [z, y, x]."""

    values: np.ndarray
    origin: np.ndarray
    spacing: float

    @property
    def geo(self):
        return np.array([*self.origin, 1 / self.spacing, *self.values.shape[::-1]], "f8")


def density(xyz, weights=None, spacing=None, sigma=2.0, frame=None):
    """Gaussian density of weighted 3D points. ``sigma`` is in voxels."""
    xyz = np.ascontiguousarray(xyz, "f4")
    lo, hi = (xyz.min(0), xyz.max(0)) if frame is None else map(np.asarray, frame)
    spacing = float(spacing or np.max(hi - lo) / 96)
    pad = np.ceil(3 * sigma) + 1
    origin = lo - pad * spacing
    shape = np.ceil((hi - lo) / spacing).astype(int) + 2 * int(pad) + 2
    if shape.prod() > 5e8:
        raise ValueError("Volume too large. Increase spacing.")
    vol = np.zeros(shape[::-1], "f4")
    out = Volume(vol, origin.astype("f8"), spacing)
    w = np.ones(len(xyz), "f4") if weights is None else np.ascontiguousarray(weights, "f4")
    cols = [np.ascontiguousarray(xyz[:, j]) for j in range(3)]
    K.voxelize(len(xyz), *cols, w, out.geo, vol)
    nx, ny, nz = map(int, shape)
    for axis in range(3):
        K.blur_axis(nx, ny, nz, axis, float(sigma), vol, np.empty(max(shape)))
    return out


def surface(volume, level):
    """Triangles (t, 3, 3) of the isosurface at ``level``, wound outwards."""
    v = np.ascontiguousarray(volume.values, "f4")
    count = K.isosurface(v, volume.geo, float(level), 0, np.empty(1, "f4"))
    out = np.empty((count, 3, 3), "f4")
    if count:
        K.isosurface(v, volume.geo, float(level), count + 1, out)
    return out


def enclosed_volume(triangles):
    a, b, c = (triangles[:, i].astype("f8") for i in range(3))
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6)


def _rigid(p, q):
    """Rotation r and shift t minimizing |p r + t - q|."""
    cp, cq = p.mean(0), q.mean(0)
    u, _, vt = np.linalg.svd((p - cp).T @ (q - cq))
    flip = np.ones(p.shape[1])
    flip[-1] = np.sign(np.linalg.det(u @ vt))
    r = (u * flip) @ vt
    return r, cq - cp @ r


def align(moving, fixed, moving_labels=None, fixed_labels=None, starts=24, rounds=60, trim=0.8, sample=4000, seed=0):
    """Rigid registration of one section to another by trimmed iterative closest point.

    Several start angles are tried. With labels, points match only within their label.
    Returns the moved coordinates, the rotation, the shift and the trimmed RMS distance.
    Sections must not be mirrored.
    """
    rng = np.random.default_rng(seed)
    moving, fixed = np.asarray(moving, "f8")[:, :2], np.asarray(fixed, "f8")[:, :2]
    pick = np.sort(rng.choice(len(moving), min(sample, len(moving)), replace=False))
    p0 = moving[pick]
    if moving_labels is not None:
        ml, fl = np.asarray(moving_labels).astype(str)[pick], np.asarray(fixed_labels).astype(str)
        common = [c for c in np.unique(ml) if (fl == c).sum() > 0]
        groups = [(np.flatnonzero(ml == c), np.flatnonzero(fl == c)) for c in common]
    else:
        groups = [(np.arange(len(p0)), np.arange(len(fixed)))]
    grids = [Grid(fixed[f]) for _, f in groups]

    def nearest(p):
        who, dist = np.full(len(p), -1), np.full(len(p), np.inf)
        for (m, f), grid in zip(groups, grids):
            i, d = grid.knn(1, p[m])
            who[m], dist[m] = f[i[:, 0]], d[:, 0]
        return who, dist

    def refine(r, t, rounds):
        last = np.inf
        for _ in range(rounds):
            p = p0 @ r + t
            who, d = nearest(p)
            keep = np.argsort(d, kind="stable")[: max(3, int(trim * np.isfinite(d).sum()))]
            err = np.sqrt((d[keep] ** 2).mean())
            if last - err < 1e-9 * (1 + err):
                break
            last = err
            r, t = _rigid(p0[keep], fixed[who[keep]])
        return err, r, t

    best = []
    for angle in 2 * np.pi * np.arange(starts) / starts:
        r = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
        best.append(refine(r, fixed.mean(0) - p0.mean(0) @ r, 12))
    best.sort(key=lambda s: s[0])
    err, r, t = min((refine(r, t, rounds) for _, r, t in best[:4]), key=lambda s: s[0])
    return moving @ r + t, r, t, float(err)


def stack(a, section, spacing, basis="spatial", group=None, key="spatial3d", reference=None):
    """Align consecutive sections and place them at multiples of ``spacing``."""
    names = list(a.obs[section].astype("category").cat.categories)
    xy = np.asarray(a.obsm[basis], "f8")[:, :2]
    lab = a.obs[group].astype(str).to_numpy() if group else None
    code = a.obs[section].astype(str).to_numpy()
    out = np.empty((a.n_obs, 3))
    start = names.index(reference) if reference is not None else 0
    done = {}
    report = {}
    for i in [*range(start, len(names)), *range(start - 1, -1, -1)]:
        at = code == str(names[i])
        prior = None if i == start else (i - 1 if i > start else i + 1)
        if prior is None:
            moved, err = xy[at], 0.0
        else:
            ref = code == str(names[prior])
            moved, _, _, err = align(xy[at], done[prior], lab[at] if group else None, lab[ref] if group else None)
        done[i] = moved
        report[str(names[i])] = err
        out[at] = np.column_stack([moved, np.full(at.sum(), i * spacing)])
    a.obsm[key] = out
    return report
