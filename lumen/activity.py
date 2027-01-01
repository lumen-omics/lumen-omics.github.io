"""Activity of pathways and transcription factors, from the genes they control.

The linear models of decoupler (Badia-i-Mompel et al. 2022) with PROGENy and CollecTRI, run by the Blood kernels.
"""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import csc_matrix

from .expression import labels
from .kernels import K, blocks
from .record import recorded

DATA = Path(__file__).parent / "web" / "data"


def network(name="progeny", organism="human"):
    """A table of source, target and weight: ``progeny`` (14 pathways) or ``collectri`` (transcription factors)."""
    d = json.loads((DATA / f"activity-{organism}.json").read_text())
    genes = np.array(d["genes"], object)
    return pd.concat([pd.DataFrame({"source": s, "target": genes[i], "weight": w}) for s, (i, w) in d[name]["sets"].items()], ignore_index=True)


@recorded
def activity(a, net="progeny", organism="human", method=None, least=5, layer=None, key=None):
    """Score every source of ``net`` in every cell. The score is the t-value of its weights in a linear model of the cell.

    ``method="ulm"`` fits one source at a time (default for ``collectri``), ``"mlm"`` all sources together (default
    for ``progeny``). Sources with fewer than ``least`` genes in the data are left out. ``net`` can also be a table
    with the columns source, target and weight. Stores ``obsm["X_<name>"]`` and returns the scores.
    """
    name = net if isinstance(net, str) else "activity"
    method = method or ("mlm" if name == "progeny" else "ulm")
    if method not in ("ulm", "mlm"):
        raise ValueError("method must be 'ulm' or 'mlm'.")
    table = network(net, organism) if isinstance(net, str) else net
    x = csc_matrix(a.layers[layer] if layer else a.X).astype("f4")
    x.sort_indices()
    used = np.flatnonzero(np.diff(x.indptr))
    at = {str(a.var_names[j]).upper(): i for i, j in enumerate(used)}
    x = x[:, used]
    n, g = x.shape
    row = table.target.astype(str).str.upper().map(at)
    table = table[row.notna()].assign(row=row.dropna().astype(int))
    size = table.groupby("source").row.nunique()
    names = list(size.index[size >= least])
    if not names:
        raise ValueError(f"No pathway or factor has {least} or more target genes in this dataset.")
    table = table[table.source.isin(names)]
    w = np.zeros((g, len(names)))
    w[table.row, table.source.map({s: i for i, s in enumerate(names)})] = table.weight
    mean = np.asarray(x.sum(1), "f8").ravel() / g
    square = np.asarray(x.multiply(x).sum(1), "f8").ravel() - g * mean**2
    centerd = w - w.mean(0)
    dot = np.zeros((n, len(names)), "f4")
    gp, cell, flat = x.indptr.astype("i8"), x.indices.astype("i4"), np.ascontiguousarray(centerd, "f4")
    blocks(n, lambda lo, hi: K.project_genes(lo, hi, g, gp, cell, x.data, np.ones(g, "f4"), len(names), flat, dot))
    with np.errstate(divide="ignore", invalid="ignore"):
        if method == "ulm":
            r = dot / np.sqrt((centerd**2).sum(0) * square[:, None])
            t = r * np.sqrt((g - 2) / ((1 - r + 1e-16) * (1 + r + 1e-16)))
        else:
            back = np.linalg.inv(centerd.T @ centerd)
            beta = dot @ back
            rest = (square - (beta * dot).sum(1)) / (g - len(names) - 1)
            t = beta / np.sqrt(rest[:, None] * np.diag(back))
    t = pd.DataFrame(np.nan_to_num(t), a.obs_names, names)
    a.obsm[key or f"X_{name}"] = t
    return t


def by_group(a, scores, group, top=3):
    """Mean score per group, scaled across groups, for the ``top`` sources of each group."""
    codes, names = labels(a, group)
    m = pd.DataFrame(np.stack([scores.to_numpy()[codes == i].mean(0) for i in range(len(names))]), names, scores.columns)
    z = (m - m.mean()) / m.std(ddof=0).replace(0, np.inf)
    lead = list(dict.fromkeys(s for g in names for s in z.loc[g].nlargest(top).index))
    return z[lead]
