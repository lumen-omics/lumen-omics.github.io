"""Foundation model for H&E images: what the tissue looks like around each spot or cell."""

import json
import os
import struct

import numpy as np
import pandas as pd

from .graph import kmeans
from .kernels import K, blocks
from .models import _read
from .record import recorded

LUNIT = "https://huggingface.co/1aurent/vit_small_patch16_224.lunit_dino/resolve/main/model.safetensors"
MEAN, SPREAD = np.array([0.485, 0.456, 0.406], "f4"), np.array([0.229, 0.224, 0.225], "f4")


def vit_weights(model="lunit"):
    """Weights of a ViT in the layout of timm, packed for the kernel. ``model`` is "lunit" or a .safetensors file.

    "lunit" is the ViT-S/16 of Kang et al. (CVPR 2023), trained on 33 million patches of pathology slides. It is read
    from huggingface.co (87 MB) under the public license of Lunit, for non-commercial use only.
    """
    if not os.path.exists(model):
        if model != "lunit":
            raise FileNotFoundError(f"No model file at {model}.")
        print("Lumen reads the Lunit ViT-S/16 from huggingface.co (87 MB, non-commercial use only). Nothing from your data is sent.")
        model = LUNIT
    b = _read(model)
    size = struct.unpack("<Q", b[:8])[0]
    table = json.loads(b[8:8 + size])
    w = {k: np.frombuffer(b[8 + size + v["data_offsets"][0]:8 + size + v["data_offsets"][1]], "f4").reshape(v["shape"])
         for k, v in table.items() if k != "__metadata__"}
    d = w["cls_token"].shape[-1]
    depth = 1 + max(int(k.split(".")[1]) for k in w if k.startswith("blocks."))
    linear = lambda k: [w[f"{k}.weight"].reshape(w[f"{k}.weight"].shape[0], -1).T, w[f"{k}.bias"]]
    norm = lambda k: [w[f"{k}.weight"], w[f"{k}.bias"]]
    parts = [*linear("patch_embed.proj"), w["cls_token"], w["pos_embed"]]
    for i in range(depth):
        b = f"blocks.{i}."
        parts += norm(b + "norm1") + linear(b + "attn.qkv") + linear(b + "attn.proj") + norm(b + "norm2") + linear(b + "mlp.fc1") + linear(b + "mlp.fc2")
    packed = np.concatenate([np.ravel(p) for p in parts + norm("norm")]).astype("f4")
    return dict(packed=packed, d=d, heads=d // 64, depth=depth, tokens=w["pos_embed"].shape[1], patch=w["patch_embed.proj.weight"].shape[-1])


def encode_tiles(tiles, weights):
    """One row of features for each tile (n x side x side x 3, 0 to 255)."""
    n, p, d, s = len(tiles), weights["patch"], weights["d"], weights["tokens"]
    g = tiles.shape[1] // p
    if g * g + 1 != s:
        raise ValueError(f"The model takes tiles of {round((s - 1) ** 0.5) * p} pixels.")
    out, f = np.empty((n, d), "f4"), 3 * p * p

    def task(lo, hi):
        x = (np.asarray(tiles[lo:hi], "f4") / 255 - MEAN) / SPREAD
        x = np.ascontiguousarray(x.reshape(hi - lo, g, p, g, p, 3).transpose(0, 1, 3, 5, 2, 4), "f4").reshape(hi - lo, -1)
        room = [np.empty(k, "f4") for k in (s * d, s * d, s * max(4 * d, f), s * 4 * d, s * (d // weights["heads"]), s)]
        K.vision_encoder(0, hi - lo, d, weights["heads"], weights["depth"], s, f, x, weights["packed"], *room, out[lo:hi])

    blocks(n, task, least=4)
    return out


def cut_tiles(image, centers, side, size=224):
    """Square tiles of ``side`` image pixels around x, y centers, resampled to ``size``. White lies beyond the edge."""
    grid = (np.arange(size) + 0.5) * side / size - side / 2 - 0.5
    steps = max(1, int(np.ceil(side / size)))  # average several samples where the image is finer than the tile
    shift = (np.arange(steps) - (steps - 1) / 2) * side / size / steps
    h, w = image.shape[:2]
    out = np.empty((len(centers), size, size, 3), "f4")
    for i, (cx, cy) in enumerate(np.asarray(centers, "f8")):
        x0, y0 = int(np.floor(cx - side / 2)) - 2, int(np.floor(cy - side / 2)) - 2
        m = int(np.ceil(side)) + 6
        part = np.full((m, m, 3), 255, "f4")
        a, b, c, d = max(0, y0), min(h, y0 + m), max(0, x0), min(w, x0 + m)
        if b > a and d > c:
            part[a - y0:b - y0, c - x0:d - x0] = image[a:b, c:d, :3]
        total = 0
        for s in shift:
            y = np.clip(cy + grid + s - y0, 0, m - 1.001)
            x = np.clip(cx + grid + s - x0, 0, m - 1.001)
            j, k = y.astype(int), x.astype(int)
            v, u = (y - j)[:, None, None].astype("f4"), (x - k)[None, :, None].astype("f4")
            rows = part[j] * (1 - v) + part[j + 1] * v
            total = total + rows[:, k] * (1 - u) + rows[:, k + 1] * u
        out[i] = total / steps
    return out


def _open(image):
    if isinstance(image, (str, os.PathLike)):
        if str(image).lower().endswith((".tif", ".tiff")):
            import tifffile

            return tifffile.imread(image)
        from PIL import Image

        Image.MAX_IMAGE_PIXELS = None
        return np.asarray(Image.open(image).convert("RGB"))
    return np.asarray(image)


@recorded
def pathology(a, image, pixel, model="lunit", groups=7, tile=112.0, spatial="spatial", key="Tissue look", components=30, seed=0):
    """Describe the H&E image around each spot or cell with a pathology foundation model, and group similar looks.

    ``image`` is the full-resolution image (file or array), ``pixel`` its micrometers per pixel, and
    ``a.obsm[spatial]`` holds positions in pixels of that image. ``tile`` is the side of the square that the model
    sees, in micrometers. Features go to ``a.obsm["X_pathology"]``, groups to ``a.obs[key]``.
    The groups use the image alone. They are no diagnosis, and staining differences between slides change them.
    """
    im, weights = _open(image), vit_weights(model)
    if im.ndim != 3 or im.dtype != np.uint8:
        raise ValueError("The image needs three colors with values from 0 to 255.")
    at, side, n = np.asarray(a.obsm[spatial])[:, :2], tile / pixel, a.n_obs
    size = round((weights["tokens"] - 1) ** 0.5) * weights["patch"]
    z = np.empty((n, weights["d"]), "f4")
    for lo in range(0, n, 128):
        z[lo:lo + 128] = encode_tiles(cut_tiles(im, at[lo:lo + 128], side, size), weights)
    a.obsm["X_pathology"] = z
    c = z - z.mean(0)
    u, s, _ = np.linalg.svd(c, full_matrices=False)
    k = min(components, len(s))
    labels = kmeans(np.ascontiguousarray(u[:, :k] * s[:k], "f4"), groups, seed=seed)[0]
    order = np.argsort(-np.bincount(labels, minlength=groups), kind="stable")
    a.obs[key] = pd.Categorical.from_codes(np.argsort(order)[labels], [f"Look {i + 1}" for i in range(groups)])
    return z
