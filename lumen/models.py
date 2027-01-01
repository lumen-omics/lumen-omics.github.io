"""Published foundation models, run by the Blood kernels. Weights come from Hugging Face on request."""

import gzip
import json
import os
import re
import struct
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse import csc_matrix, csr_matrix

from .graph import kmeans
from .kernels import K, blocks
from .record import recorded

NOVAE = {k: f"prism-oncology/novae-{k}-0" for k in ("human", "mouse", "brain")}
INCLUDED = Path(__file__).parent / "web" / "models"
VECTORS = {"human": "general", "mouse": "general", "brain": "brain"}  # the human and mouse models share their gene vectors


def _read(where, lo=None, hi=None):
    """Bytes lo..hi of a local file or of a file on the web."""
    if Path(where).exists():
        with open(where, "rb") as f:
            f.seek(lo or 0)
            return f.read(None if hi is None else hi - (lo or 0))
    head = {"User-Agent": "lumen"} | ({} if hi is None else {"Range": f"bytes={lo}-{hi - 1}"})
    with urllib.request.urlopen(urllib.request.Request(where, headers=head), timeout=60) as r:
        return r.read()


def _final(where):
    """Where a Hugging Face address leads. Asking once avoids its limit on requests."""
    if Path(where).exists():
        return where
    request = urllib.request.Request(where, headers={"User-Agent": "lumen", "Range": "bytes=0-7"})
    with urllib.request.urlopen(request, timeout=60) as r:
        return r.geturl()


def _pieces(where, spans, gap=262144):
    """Several byte ranges, with close neighbors read together."""
    order, runs = np.argsort([s[0] for s in spans]), []
    for i in order:
        lo, hi = spans[i]
        if runs and lo - runs[-1][1] <= gap:
            runs[-1][1] = max(hi, runs[-1][1])
            runs[-1][2].append(i)
        else:
            runs.append([lo, hi, [i]])
    out = [None] * len(spans)
    with ThreadPoolExecutor(12) as pool:
        for (lo, _, members), data in zip(runs, pool.map(lambda r: _read(where, r[0], r[1]), runs)):
            for i in members:
                out[i] = data[spans[i][0] - lo:spans[i][1] - lo]
    return out


def _tensors(base, genes):
    """Encoder tensors, rows of the known genes and their vectors, from a folder or from Hugging Face."""
    names = {g.lower(): i for i, g in enumerate(json.loads(_read(f"{base}/config.json"))["var_names"])}
    file = _final(f"{base}/model.safetensors")
    size = struct.unpack("<Q", _read(file, 0, 8))[0]
    table = json.loads(_read(file, 8, 8 + size))
    start = lambda k: 8 + size + table[k]["data_offsets"][0]
    keys = [k for k in table if k not in ("__metadata__", "cell_embedder.embedding.weight")]
    found = [(i, names[g.lower()]) for i, g in enumerate(genes) if g.lower() in names]
    at, d = start("cell_embedder.embedding.weight"), table["cell_embedder.embedding.weight"]["shape"][1] * 4
    got = _pieces(file, [(start(k), 8 + size + table[k]["data_offsets"][1]) for k in keys] + [(at + r * d, at + r * d + d) for _, r in found])
    w = {k: np.frombuffer(b, "f4").reshape(table[k]["shape"]) for k, b in zip(keys, got)}
    return w, [i for i, _ in found], np.stack([np.frombuffer(b, "f4") for b in got[len(keys):]]) if found else np.empty((0, 512), "f4")


def _named(gene):
    """False for clone and accession names such as AC012065.4, which the included copy leaves out."""
    return not re.search(r"\.\d+$|^(rp\d+-|ct[a-d]-|kb-|xx|gs1-|ll\w*-|abc\d+-|ensg|metazoa|dkfz|cmb9)", gene.lower())


def pack_novae(folders, out=INCLUDED, keep=_named):
    """Write the copy of Novae that comes with Lumen: weights in half precision, gene vectors in 8 bits.

    ``folders`` maps human, mouse and brain to folders with config.json and model.safetensors.
    """
    from .studio import _Writer

    def save(name, head, **arrays):
        w = _Writer()
        text = json.dumps(head | {k: w.add(v) for k, v in arrays.items()}, separators=(",", ":")).encode()
        text += b" " * (-len(text) % 4)
        (Path(out) / f"{name}.bin").write_bytes(gzip.compress(b"LUM2" + len(text).to_bytes(4, "little") + text + b"".join(w.parts), 9, mtime=0))

    Path(out).mkdir(parents=True, exist_ok=True)
    for kind, folder in folders.items():
        names = [g for g in json.loads(Path(folder, "config.json").read_text())["var_names"] if keep(g)]
        w, _, vectors = _tensors(str(folder), names)
        save(f"novae-{kind}", {"shapes": {k: list(v.shape) for k, v in w.items()}, "source": NOVAE[kind]}, weights=np.concatenate([v.ravel() for v in w.values()]).astype("f2").view("u2"))
        if kind != "mouse":
            step = np.abs(vectors).max(1) / 127
            save(f"novae-vectors-{VECTORS[kind]}", {"genes": names}, step=step.astype("f4"), vectors=np.rint(vectors / step[:, None]).astype("i1").view("u1").ravel())


def _included(kind, genes):
    """The same three things as `_tensors`, from the copy that comes with Lumen."""

    def load(name):
        b = gzip.decompress((INCLUDED / f"{name}.bin").read_bytes())
        at = 8 + int.from_bytes(b[4:8], "little")
        head = json.loads(b[8:at])

        def get(key, dtype):  # the bytes of a column are stored plane by plane
            size, n = np.dtype(dtype).itemsize, head[key]["length"]
            return np.frombuffer(b, "u1", n * size, at + head[key]["at"]).reshape(size, n).T.ravel().view(dtype)

        return head, get

    head, get = load(f"novae-{kind}")
    flat, w, q = get("weights", "f2").astype("f4"), {}, 0
    for k, shape in head["shapes"].items():
        size = int(np.prod(shape))
        w[k], q = flat[q : q + size].reshape(shape), q + size
    head, get = load(f"novae-vectors-{VECTORS[kind]}")
    at = {g: i for i, g in enumerate(head["genes"])}
    found = [(i, at[g.lower()]) for i, g in enumerate(genes) if g.lower() in at]
    rows = [r for _, r in found]
    return w, [i for i, _ in found], get("vectors", "i1").reshape(-1, 512)[rows] * get("step", "f4")[rows, None]


def novae_weights(model, genes, full=False):
    """The encoder, prototypes and gene vectors of Novae for a list of genes.

    ``model`` is "human", "mouse", "brain" or a folder with config.json and model.safetensors.
    The first three are read from huggingface.co. The requests can show which of your genes the model knows,
    but hold no counts and no positions. A build with a reduced copy in web/models uses that, unless ``full`` is set.
    Returns the row of each known gene, and the weights packed for the kernels.
    """
    if os.path.isdir(model):
        w, known, vectors = _tensors(str(model), genes)
    elif full or not (INCLUDED / f"novae-{model}.bin").exists():
        print("Lumen reads Novae from huggingface.co. The requests can show which of your genes the model knows, but no counts and no positions.")
        w, known, vectors = _tensors(f"https://huggingface.co/{NOVAE[model]}/resolve/main", genes)
    else:
        w, known, vectors = _included(model, genes)
    w = {k.replace("encoder.gnn.convs.", "").replace("encoder.node_aggregation.attention_aggregation.", ""): v for k, v in w.items()}
    vectors = vectors @ w["cell_embedder.linear.weight"].T + w["cell_embedder.linear.bias"]
    vectors /= np.maximum(np.linalg.norm(vectors, axis=0), 1e-12)
    swap = lambda c: np.arange(16 * c).reshape(16, c).T.ravel()  # heads by channels to channels by heads
    parts, before, first = [], None, None
    for k in range(10):
        c = 64 if k == 9 else 8
        o = swap(c)
        sides = []
        for s in "lr":
            m = w[f"{k}.lin_{s}.weight"][o]
            sides.append((m if before is None else m[:, before], w[f"{k}.lin_{s}.bias"][o]))
        if k == 0:
            first = [(vectors @ m.T, b) for m, b in sides]
        else:
            parts += [v for m, b in sides for v in (m.T, b)]
        parts += [w[f"{k}.lin_edge.weight"][o], w[f"{k}.att"].reshape(-1)[o], w[f"{k}.bias"] if k == 9 else w[f"{k}.bias"][o]]
        before = o
    parts += [w["gate_nn.weight"], w["gate_nn.bias"], w["nn.weight"].T, w["nn.bias"]]
    return dict(genes=np.array(known, int), first=first, packed=np.concatenate([np.ravel(p) for p in parts]).astype("f4"),
                prototypes=w["swav_head._prototypes"])


def encode(x, graph, weights, scale=1.0):
    """Novae's 64 numbers per cell. ``x`` is log-normalized cells by known genes, ``graph`` holds distances."""
    x, g = csc_matrix(x).astype("f4"), csr_matrix(graph)
    x.sort_indices()
    n, genes = x.shape
    mean = np.asarray(x.mean(0), "f8").ravel()
    sd = np.sqrt(np.maximum(np.asarray(x.multiply(x).mean(0), "f8").ravel() - mean**2, 0)) + 1e-8
    sides = []
    for m, b in weights["first"]:
        o = np.tile((b - (mean / sd) @ m).astype("f4"), (n, 1))
        w, gp, cell = np.ascontiguousarray(m, "f4"), x.indptr.astype("i8"), x.indices.astype("i4")
        blocks(n, lambda lo, hi: K.project_genes(lo, hi, genes, gp, cell, x.data, (1 / sd).astype("f4"), 128, w, o))
        sides.append(o)
    ip, ix = g.indptr.astype("i8"), g.indices.astype("i4")
    dist = (g.data * scale / 20).astype("f4")
    near = np.diff(ip)
    reach = 1 + near + np.add.reduceat(np.append(near[ix], 0), np.minimum(ip[:-1], len(ix))) * (near > 0)
    cap = int(min(n, reach.max()))
    room = cap * int(near.max() + 1)
    out = np.zeros((n, 64), "f4")

    def run(lo, hi):
        f = lambda *s: np.empty(s, "f4")
        bad = K.graph_encoder(lo, hi, ip, ix, dist, *sides, weights["packed"], cap, room, np.full(n, -1, "i4"), np.empty(cap, "i4"), np.empty(cap + 1, "i8"),
                              np.empty(room, "i4"), f(room), f(cap, 1024), f(cap, 1024), f(cap, 128), f(max(1024, cap)), f(room, 16), out)
        assert bad < 0

    blocks(n, run, 64)
    return out, near > 0


@recorded
def novae(a, model, domains=7, by="clusters", layer=None, distances="spatial_distances", scale=1.0, key="Novae domain", full=False):
    """Neighborhood embeddings and spatial domains from Novae (Blampey et al., Nature Methods 2025).

    The model is used as published, without further training. ``a`` holds log-normalized values and a
    spatial graph whose distances, times ``scale``, are in micrometres. Stores ``obsm["X_novae"]``.
    ``by="clusters"`` divides these cells by k-means on the direction of their embedding. ``by="model"``
    assigns each cell to the nearest of the model's 512 prototypes and merges those, as Novae does.
    """
    w = novae_weights(model, list(a.var_names), full)
    if len(w["genes"]) < 20:
        raise ValueError(f"Novae knows {len(w['genes'])} of these genes and needs at least 20. Check the gene names and the species.")
    x = a.layers[layer] if layer else a.X
    z, valid = encode(x[:, w["genes"]], a.obsp[distances], w, scale)
    a.obsm["X_novae"] = z
    names = np.full(len(z), None, dtype=object)
    if by == "model":
        leaf = (z @ w["prototypes"].T).argmax(1)
        names[valid] = prototype_domains(w["prototypes"], leaf[valid], domains)[leaf[valid]]
    else:
        lab = kmeans(z[valid] / np.maximum(np.linalg.norm(z[valid], axis=1, keepdims=True), 1e-12), domains)[0]
        rank = np.argsort(np.argsort(-np.bincount(lab), kind="stable"), kind="stable")
        names[valid] = [f"Domain {rank[v] + 1}" for v in lab]
    a.obs[key] = pd.Categorical(names, [f"Domain {i + 1}" for i in range(domains) if f"Domain {i + 1}" in set(names[valid])])
    return a.obs[key]


def prototype_domains(prototypes, leaves, count):
    """Name of each prototype after merging them until ``count`` groups hold cells."""
    tree, used = linkage(prototypes, "average", metric="cosine"), np.unique(leaves)
    for k in range(1, len(prototypes) + 1):
        group = fcluster(tree, k, "maxclust")
        if len(np.unique(group[used])) >= min(count, len(used)):
            break
    size = pd.Series(group[leaves]).value_counts()
    rank = {g: f"Domain {i + 1}" for i, g in enumerate(size.index)}
    return np.array([rank.get(g) for g in group], dtype=object)
