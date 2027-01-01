"""Novae inside Lumen against the original package.

    python novae.py REFERENCE.h5ad WEIGHTS_FOLDER BROWSER_FOLDER DATASET MODEL OUT.json

REFERENCE.h5ad comes from novae_reference.py (novae with PyTorch). BROWSER_FOLDER holds the output of novae.mjs (z.bin, genes.json).
"""
import json, sys, time
from pathlib import Path

import anndata as ad, numpy as np
from sklearn.metrics import adjusted_rand_score

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
import lumen as lm

source, weights, browser, dataset, model, out = sys.argv[1:7]
b = ad.read_h5ad(source); use = b.var[[c for c in b.var.columns if "use_gene" in c][0]].to_numpy(); ref = b.obsm["novae_latent"]; c = b[:, use]
w = lm.models.novae_weights(weights, list(c.var_names)); d = [k for k in b.obsp if "dist" in k][0]; t = time.time(); z, _ = lm.models.encode(c.X[:, w["genes"]], b.obsp[d], w); s = time.time() - t
ok = np.abs(ref).sum(1) > 0; leaf = (z @ w["prototypes"].T).argmax(1); lr = np.array([int(str(x)[1:]) if str(x)[0] == "D" else -1 for x in b.obs["novae_leaves"]]); dom = b.obs.iloc[:, -1].astype(str).to_numpy(); k = len(set(dom[ok])); mine = np.asarray(lm.models.prototype_domains(w["prototypes"], leaf[ok], k))
def same(x, y):
    # share of observations in the same domain after matching the names one to one
    from scipy.optimize import linear_sum_assignment
    u, x = np.unique(x, return_inverse=True); v, y = np.unique(y, return_inverse=True); m = np.zeros((len(u), len(v))); np.add.at(m, (x, y), 1); return float(m[linear_sum_assignment(-m)].sum() / len(x))
R = dict(dataset=dataset, model=model, observations=b.n_obs, encoded=int(ok.sum()), genes_used=int(use.sum()), largest_embedding_value=float(np.abs(ref).max()), domains=k,
    python=dict(largest_embedding_difference=float(np.abs(z - ref)[ok].max()), same_prototype=float((leaf == lr)[ok].mean()), same_domain=same(mine[leaf[ok]], dom[ok]), adjusted_rand_index=float(adjusted_rand_score(mine[leaf[ok]], dom[ok])), seconds=round(s, 1)))
v = np.fromfile(f"{browser}/z.bin", "f4").reshape(len(b), -1); lb = (v @ w["prototypes"].T).argmax(1); mb = np.asarray(lm.models.prototype_domains(w["prototypes"], lb[ok], k))
R["browser"] = dict(largest_embedding_difference=float(np.abs(v - ref)[ok].max()), same_prototype=float((lb == lr)[ok].mean()), same_domain=same(mb[lb[ok]], dom[ok]), adjusted_rand_index=float(adjusted_rand_score(mb[lb[ok]], dom[ok])))
json.dump(R, open(out, "w"), indent=1); print(json.dumps(R, indent=1))
