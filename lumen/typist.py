"""CellTypist models (Dominguez Conde et al. 2022), applied by the Blood kernels in Python and in the browser."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

from .expression import labels
from .kernels import K, blocks


def read_model(path):
    """Weights of a CellTypist model: a .pkl file of the celltypist package, or a file written by ``pack``.

    A .pkl file can run code when it is opened. Use only files from a source you trust.
    """
    if hasattr(path, "classifier"):
        m = path
    elif str(path).endswith(".json"):
        d = json.loads(Path(path).read_text())
        g, t = len(d["genes"]), len(d["types"])
        return {**d, "weight": np.asarray(d["weight"], "f4").reshape(g, t), **{k: np.asarray(d[k], "f8") for k in ("mean", "scale", "intercept")}}
    else:
        from celltypist import models

        m = models.Model.load(str(path))
    c, s, about = m.classifier, m.scaler, m.description or {}
    w, b, types = np.asarray(c.coef_), np.asarray(c.intercept_), [str(x) for x in c.classes_]
    if len(types) == 2 and len(w) == 1:
        raise ValueError("Models with two cell types are not supported.")
    return {"genes": [str(x) for x in c.features], "types": types, "weight": w.T.astype("f4"), "intercept": b, "mean": np.asarray(s.mean_), "scale": np.asarray(s.scale_),
            "source": " ".join(str(about.get(k, "")) for k in ("details", "source", "date", "version")).strip() or Path(str(path)).stem}


def pack(model, out, digits=4):
    """Write a model as JSON, for the browser. Values keep ``digits`` significant digits."""
    m = read_model(model)
    short = lambda v: [float(f"{x:.{digits}g}") for x in np.ravel(v)]
    Path(out).write_text(json.dumps({"kind": "celltypist", **{k: m[k] for k in ("genes", "types", "source")}, **{k: short(m[k]) for k in ("weight", "intercept", "mean", "scale")}}, separators=(",", ":")))
    return Path(out).stat().st_size


def celltypist(a, model, vote=None, least=0, key="CellTypist"):
    """Cell types from a CellTypist model. ``a.X`` holds log1p values normalized to 10,000 counts per cell.

    ``vote`` names a clustering: every cluster then gets its most frequent label, as in majority voting. Cells with
    a probability below ``least`` become "Not assigned". Adds ``obs[key]`` and ``obs[key + " probability"]``.
    """
    m = read_model(model)
    x = csc_matrix(a.X).astype("f4")
    x.sort_indices()
    at = {str(v): j for j, v in enumerate(a.var_names)}
    pair = [(i, at[g]) for i, g in enumerate(m["genes"]) if g in at]
    if len(pair) < 10:
        raise ValueError(f"The model shares {len(pair)} genes with this dataset. Check the species and the gene names.")
    i, j = np.array(pair).T
    x = x[:, j]
    mean, scale, w = m["mean"][i], m["scale"][i], m["weight"][i]
    # CellTypist limits scaled values to 10.
    data = np.minimum(x.data, np.repeat(mean + 10 * scale, np.diff(x.indptr)).astype("f4"))
    score = np.tile((m["intercept"] - (mean / scale) @ w).astype("f4"), (a.n_obs, 1))
    gp, cell, gain, flat = x.indptr.astype("i8"), x.indices.astype("i4"), (1 / scale).astype("f4"), np.ascontiguousarray(w, "f4")
    blocks(a.n_obs, lambda lo, hi: K.project_genes(lo, hi, len(i), gp, cell, data, gain, w.shape[1], flat, score))
    types, best = np.array(m["types"], object), score.argmax(1)
    p = 1 / (1 + np.exp(-score.max(1).astype("f8")))
    name = np.where(p >= least, types[best], "Not assigned")
    if vote:
        codes, groups = labels(a, vote)
        most = [pd.Series(name[codes == c]).value_counts(sort=True).index[0] if (codes == c).any() else "" for c in range(len(groups))]
        name = np.array(most, object)[codes]
    a.obs[key], a.obs[f"{key} probability"] = pd.Categorical(name), p
    a.uns.setdefault("lumen_packages", {})[key] = f"CellTypist model {m['source']}, {len(i)} of {len(m['genes'])} genes"
    return pd.DataFrame(score, a.obs_names, m["types"])
