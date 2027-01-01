"""Write a dataset for the browser app.

A `.lum` file is gzip over: the magic `LUM2`, a 4-byte header length, a JSON header and the arrays.
Each array is stored as byte planes (all first bytes, then all second bytes), which compresses well.
Counts travel as sparse rows, so the app can run the whole analysis again from raw data.
"""

import gzip
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from scipy import sparse

TYPES = {"u8": np.uint8, "u16": np.uint16, "i32": np.int32, "f32": np.float32}


def _small(x):
    x = np.asarray(x)
    if x.dtype.kind == "f" and not np.array_equal(x, np.rint(x)):
        return x.astype(np.float32)
    top = x.max(initial=0)
    if x.min(initial=0) < 0 or top > 65535:
        return x.astype(np.int32 if top < 2**31 else np.float32)
    return x.astype(np.uint8 if top < 256 else np.uint16)


class _Writer:
    def __init__(self):
        self.parts, self.size = [], 0

    def raw(self, data):
        at = self.size
        self.parts.append(data)
        self.size += len(data)
        return at

    def add(self, x, kind=None):
        x = np.ascontiguousarray(np.asarray(x, TYPES[kind]) if kind else _small(x)).ravel()
        name = next(k for k, t in TYPES.items() if x.dtype == t)
        planes = x.view(np.uint8).reshape(-1, x.itemsize).T.tobytes()
        return {"type": name, "length": len(x), "at": self.raw(planes)}


def write(adata, path, *, layer=None, genes=None, library=None, values="counts", basis="spatial", embeddings=(), sets=(), numbers=(), image=None, image_rect=None, bits=None, level=9, more=None, **about):
    """Write `adata` to `path` and return the file size in bytes.

    layer       matrix to store; `values` says what it holds: "counts" or "log"
    genes       optional subset of genes. Give `library` (an obs column) so that normalization still uses the full library size
    embeddings  obsm keys, for example ["X_umap"]
    sets        categorical obs columns; numbers: numeric obs columns
    image       PNG, JPEG or WebP path, with image_rect = (x0, y0, x1, y1) in the units of the coordinates
    bits        keep only this many mantissa bits of non-integer values (smaller files, relative error 2**-bits)
    more        what `write_genes` returned, so that the app can fetch any other gene when it is asked for
    about       title, text, source, license, unit, organism, technology, view
    """
    out = _Writer()
    a = adata if genes is None else adata[:, genes]
    x = a.X if layer is None else a.layers[layer]
    x = sparse.csr_matrix(x)
    x.sort_indices()
    x.eliminate_zeros()
    data = x.data
    if more:
        about["more"] = more
    if bits and not np.array_equal(data, np.rint(data)):
        drop = 23 - bits
        data = ((data.astype(np.float32).view(np.uint32) + (1 << (drop - 1))) >> drop << drop).view(np.float32)
    gaps = np.diff(x.indices, prepend=0).astype(np.int64)
    first = x.indptr[:-1][np.diff(x.indptr) > 0]
    gaps[first] = x.indices[first]
    head = {"format": 2, "n": a.n_obs, "genes": list(map(str, a.var_names)), "values": values, **about}
    head["matrix"] = {"rows": out.add(np.diff(x.indptr)), "gaps": out.add(gaps), "data": out.add(data)}
    xyz = np.asarray(a.obsm[basis], float)
    head["position"] = [out.add(c, "f32") for c in xyz.T[:3]]
    head["embeddings"] = {k.removeprefix("X_"): {"dims": min(3, a.obsm[k].shape[1]), **out.add(np.asarray(a.obsm[k])[:, :3], "f32")} for k in embeddings}
    head["sets"] = {}
    for k in sets:
        c = a.obs[k].astype("category").cat
        # An extra code marks missing values.
        head["sets"][k] = {"labels": list(map(str, c.categories)), **out.add(np.where(c.codes < 0, len(c.categories), c.codes).astype(np.int32))}
    head["numbers"] = {k: out.add(np.asarray(a.obs[k], np.float32)) for k in numbers}
    if library is not None:
        head["library"] = out.add(np.asarray(a.obs[library], np.float32))
    if image:
        blob = Path(image).read_bytes()
        kind = {".png": "png", ".jpg": "jpeg", ".jpeg": "jpeg", ".webp": "webp"}[Path(image).suffix.lower()]
        head["image"] = {"at": out.raw(blob), "length": len(blob), "type": f"image/{kind}", "rect": list(map(float, image_rect))}
    text = json.dumps(head, separators=(",", ":")).encode()
    text += b" " * (-len(text) % 4)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(gzip.compress(b"LUM2" + len(text).to_bytes(4, "little") + text + b"".join(out.parts), level, mtime=0))
    return path.stat().st_size


def write_genes(adata, folder, *, layer=None, per=256, level=6):
    """Write every gene of `adata` to small files in `folder`, so that the app loads a gene only when someone asks for it.

    Use it for whole transcriptomes that are too large to open at once. Counts only. Returns the entry for `write(more=...)`.
    """
    x = adata.X if layer is None else adata.layers[layer]
    x = sparse.csc_matrix(x)
    x.sort_indices()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)

    def part(k):
        block = x[:, k * per : (k + 1) * per]
        out = _Writer()
        gaps = np.diff(block.indices, prepend=0).astype(np.int64)
        first = block.indptr[:-1][np.diff(block.indptr) > 0]
        gaps[first] = block.indices[first]
        # Gaps are nearly always below 255; larger ones are listed apart.
        far = np.flatnonzero(gaps > 254)
        near = np.where(gaps > 254, 255, gaps).astype(np.uint8)
        head = {"cells": out.add(np.diff(block.indptr)), "near": out.add(near, "u8"), "far": out.add(gaps[far], "i32"), "data": out.add(block.data)}
        text = json.dumps(head, separators=(",", ":")).encode()
        text += b" " * (-len(text) % 4)
        blob = gzip.compress(b"LUM2" + len(text).to_bytes(4, "little") + text + b"".join(out.parts), level, mtime=0)
        (folder / f"{k}.bin").write_bytes(blob)
        return len(blob)

    with ThreadPoolExecutor() as pool:
        size = sum(pool.map(part, range(-(-x.shape[1] // per))))
    return {"folder": folder.name, "per": per, "genes": list(map(str, adata.var_names)), "bytes": size}
