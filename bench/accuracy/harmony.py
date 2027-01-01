"""Alignment of samples: Lumen's Harmony against harmonypy on 30,000 cells of the six Xenium brains.

    python harmony.py BRAINS.h5ad OUT.json

Both start from the same 30 principal components. The browser code runs in Node on the same WebAssembly module.
"""
import json, subprocess, sys, tempfile, time
from pathlib import Path

import anndata as ad, harmonypy, numpy as np
from importlib.metadata import version
from sklearn.metrics import adjusted_rand_score

ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT))
import lumen as lm
from lumen.graph import dense_knn

source, out = sys.argv[1:3]
a = ad.read_h5ad(source); a = a[np.sort(np.random.default_rng(0).choice(a.n_obs, 30000, replace=False))].copy()
lm.expression.normalize(a, target=float(np.median(np.asarray(a.X.sum(1))))); lm.expression.pca(a, 30, use_variable=False); x = a.obsm["X_pca"].astype("f4"); b = a.obs.Sample.astype(str).astype("category")
t = time.time(); h = harmonypy.run_harmony(x.astype(float), a.obs[["Sample"]], ["Sample"], max_iter_harmony=10, random_state=0, verbose=False); z = np.asarray(h.Z_corr); z = (z if len(z) == len(x) else z.T).astype("f4"); th = time.time() - t
t = time.time(); rounds = lm.samples.harmony(a, "Sample"); tl = time.time() - t; key = [k for k in a.obsm if "harmony" in k.lower()]; y = np.asarray(a.obsm[key[0] if key else "X_pca"], "f4")
with tempfile.TemporaryDirectory() as w:
    x.tofile(f"{w}/x"); b.cat.codes.to_numpy().astype("i4").tofile(f"{w}/b"); t = time.time(); subprocess.run(["node", str(Path(__file__).with_name("harmony.mjs")), w, str(b.nunique())], check=True); v = np.fromfile(f"{w}/y", "f4").reshape(x.shape); tb = json.load(open(f"{w}/t"))["seconds"]
def clusters(q): c = ad.AnnData(np.zeros((len(q), 1), "f4")); c.obsm["X_pca"] = q; lm.expression.neighbors(c, 15); lm.expression.leiden(c, 1.0); return c.obs.leiden.astype(str).to_numpy()
mix = lambda q: float(lm.samples.mixing(dense_knn(q, 15)[0], a.obs.Sample)); K = {k: clusters(q) for k, q in (("before", x), ("harmonypy", z), ("python", y), ("browser", v))}
cos = lambda p, q: float((p * q).sum() / np.sqrt((p**2).sum() * (q**2).sum()))
R = dict(dataset="30,000 random cells (seed 0) of the six Xenium brains, 30 principal components, batch = sample", versions=dict(harmonypy=version("harmonypy")),
    mixing="share of the 15 nearest neighbors from other samples, relative to random mixing (1 = fully mixed)", mixing_before=mix(x), mixing_harmonypy=mix(z), mixing_lumen_python=mix(y), mixing_lumen_browser_code=mix(v),
    cosine_corrected_python_harmonypy=cos(y, z), cosine_corrected_browser_harmonypy=cos(v, z), clusters="Leiden, resolution 1, 15 neighbors; agreement is the adjusted Rand index", ari_python_harmonypy=adjusted_rand_score(K["python"], K["harmonypy"]), ari_browser_harmonypy=adjusted_rand_score(K["browser"], K["harmonypy"]), ari_before_harmonypy=adjusted_rand_score(K["before"], K["harmonypy"]),
    seconds_harmonypy=round(th, 2), seconds_lumen_python=round(tl, 2), seconds_lumen_browser_code_one_thread=round(tb, 2))
json.dump(R, open(out, "w"), indent=1); print(json.dumps(R, indent=1))
