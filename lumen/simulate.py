"""Simulated tissue with a known answer, to check a method or to plan an experiment."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

__all__ = ["tissue", "samples"]


def _counts(rng, rate, depth, spread, dispersion):
    """Negative binomial counts: variance = mean + dispersion * mean^2."""
    size = depth * rng.lognormal(-spread**2 / 2, spread, len(rate))
    mean = rate / rate.sum(1, keepdims=True) * size[:, None]
    if dispersion > 0:
        mean = mean * rng.gamma(1 / dispersion, dispersion, mean.shape)
    return rng.poisson(mean).astype("f4")


def _place(rng, cells, domains, spacing):
    """Cells on a jittered grid, in layers with a wavy border. Returns positions and layer."""
    side = int(np.ceil(np.sqrt(cells)))
    at = np.stack(np.unravel_index(np.arange(side * side)[:cells], (side, side)), 1).astype(float)
    xy = (at + rng.uniform(-0.35, 0.35, at.shape)) * spacing
    u = xy / (side * spacing)
    depth = u[:, 1] + 0.05 * np.sin(2 * np.pi * (1.5 * u[:, 0] + rng.random()))
    cut = np.quantile(depth, np.linspace(0, 1, domains + 1)[1:-1])
    return xy, np.searchsorted(cut, depth)


def _mixture(domains, types, purity):
    """Share of each type in each layer. ``purity`` 0: the same everywhere. 1: each type in its own layers only."""
    home = np.zeros((domains, types))
    home[np.arange(types) % domains, np.arange(types)] = 1
    home = np.where(home.sum(1, keepdims=True) > 0, home, 1)
    return purity * home / home.sum(1, keepdims=True) + (1 - purity) / types


def tissue(cells=5000, genes=500, types=6, domains=4, purity=0.7, markers=20, fold=4.0, spatial_genes=40, spatial_fold=1.5,
           pairs=0, pair_fold=3.0, depth=1000, spread=0.3, dispersion=0.2, spacing=10.0, seed=0):
    """One tissue section with known cell types, layers, spatial genes and contact pairs.

    Parameters
    ----------
    purity
        How strongly each cell type keeps to its own layers, from 0 (mixed) to 1.
    markers, fold
        Number of marker genes of each type and how much higher they are in it.
    spatial_genes, spatial_fold
        Genes that rise across the layers in every cell type, and the ratio between the last layer and the first.
    pairs, pair_fold
        Ligand and receptor pairs. A ligand is raised in cells of Type 1 that touch a cell of Type 2, and its
        receptor in cells of Type 2 that touch a cell of Type 1.

    Returns an AnnData object with counts. ``obs`` holds ``cell_type`` and ``domain``, ``var`` holds ``role``
    (marker, spatial, ligand, receptor or none) and ``marker_of``. ``uns["simulation"]`` holds the settings.
    """
    need = types * markers + spatial_genes + 2 * pairs
    if need > genes:
        raise ValueError(f"These settings need at least {need} genes.")
    rng = np.random.default_rng(seed)
    xy, layer = _place(rng, cells, domains, spacing)
    share = np.cumsum(_mixture(domains, types, purity), 1)
    kind = np.minimum((rng.random(cells)[:, None] > share[layer]).sum(1), types - 1)
    rate = np.tile(rng.lognormal(0, 1, genes), (cells, 1))
    role, of = np.full(genes, "none", object), np.full(genes, "", object)
    for t in range(types):
        g = slice(t * markers, (t + 1) * markers)
        rate[kind == t, g] *= fold
        role[g], of[g] = "marker", f"Type {t + 1}"
    at = types * markers
    if spatial_genes:
        rate[:, at : at + spatial_genes] *= (spatial_fold ** (layer / max(domains - 1, 1)))[:, None]
        role[at : at + spatial_genes] = "spatial"
        at += spatial_genes
    names = np.array([f"Gene{i + 1}" for i in range(genes)], object)
    if pairs:
        from scipy.spatial import cKDTree

        near = cKDTree(xy).query(xy, 7)[1][:, 1:]
        a, b = kind == 0, kind == 1
        touch = sparse.csr_matrix((np.ones(near.size), near.ravel(), np.arange(0, near.size + 1, 6)), (cells, cells))
        touch = touch + touch.T
        send, get = a & (touch @ b > 0), b & (touch @ a > 0)
        for p in range(pairs):
            rate[send, at + 2 * p] *= pair_fold
            rate[get, at + 2 * p + 1] *= pair_fold
            role[at + 2 * p], role[at + 2 * p + 1] = "ligand", "receptor"
            names[at + 2 * p], names[at + 2 * p + 1] = f"Ligand{p + 1}", f"Receptor{p + 1}"
    out = ad.AnnData(sparse.csr_matrix(_counts(rng, rate, depth, spread, dispersion)))
    out.obs_names, out.var_names = [f"cell{i}" for i in range(cells)], list(names)
    out.obs["cell_type"] = pd.Categorical([f"Type {k + 1}" for k in kind], [f"Type {k + 1}" for k in range(types)])
    out.obs["domain"] = pd.Categorical([f"Layer {k + 1}" for k in layer], [f"Layer {k + 1}" for k in range(domains)])
    out.var["role"], out.var["marker_of"] = role.astype(str), of.astype(str)
    out.obsm["spatial"] = xy
    out.uns["simulation"] = dict(purity=purity, fold=fold, spatial_fold=spatial_fold, pair_fold=pair_fold, depth=depth, dispersion=dispersion, seed=seed)
    return out


def samples(each=4, cells=500, genes=1000, changed=50, effect=2.0, between=0.25, types=4, share=1.0, batch=0.0,
            markers=20, fold=4.0, depth=1000, spread=0.3, dispersion=0.2, seed=0):
    """Samples of two conditions, with variation between samples.

    Parameters
    ----------
    each, cells
        Samples in each condition, and cells in each sample.
    changed, effect
        Number of genes that differ in condition B, half up and half down, and by how much.
    between
        Standard deviation of the log expression between samples of the same condition (natural log).
    share
        How many times the odds of Type 1 differ in condition B.
    batch
        Standard deviation of a shift per sample that differs between cell types as well (natural log).

    ``obs`` holds ``sample``, ``condition`` and ``cell_type``. ``var`` holds ``log2_fold_change`` (the truth).
    """
    if types * markers + changed > genes:
        raise ValueError(f"These settings need at least {types * markers + changed} genes.")
    rng = np.random.default_rng(seed)
    base = rng.lognormal(0, 1, genes)
    center = np.tile(base, (types, 1))
    for t in range(types):
        center[t, t * markers : (t + 1) * markers] *= fold
    truth = np.zeros(genes)
    truth[genes - changed :] = np.where(np.arange(changed) % 2, 1, -1) * np.log2(effect)
    x, obs = [], []
    for s in range(2 * each):
        b = s >= each
        odds = np.ones(types)
        # The mixture varies between samples too, by the same amount.
        odds = odds * rng.lognormal(0, between, types)
        odds[0] *= share if b else 1
        kind = rng.choice(types, cells, p=odds / odds.sum())
        rate = center * rng.lognormal(0, between, genes) * (2.0**truth if b else 1)
        if batch:
            rate = rate * rng.lognormal(0, batch, genes) * rng.lognormal(0, batch / 3, (types, genes))
        x.append(_counts(rng, rate[kind], depth, spread, dispersion))
        obs.append(pd.DataFrame({"sample": f"S{s + 1}", "condition": "B" if b else "A", "cell_type": [f"Type {k + 1}" for k in kind]}))
    obs = pd.concat(obs, ignore_index=True).astype("category")
    obs.index = [f"cell{i}" for i in range(len(obs))]
    out = ad.AnnData(sparse.csr_matrix(np.vstack(x)), obs=obs)
    out.var_names = [f"Gene{i + 1}" for i in range(genes)]
    out.var["log2_fold_change"] = truth
    return out
