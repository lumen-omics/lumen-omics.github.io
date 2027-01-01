"""Results of other packages beside Lumen's own: read them, name their origin and show them on the same cells."""

import re
from pathlib import Path

import numpy as np
import pandas as pd

KNOWN = [
    (r"^spatial_cluster$|cellcharter", "CellCharter"), (r"^(refined_pred|pred)$|^spagcn", "SpaGCN"), (r"banksy", "BANKSY"),
    (r"graphst|^emb(_pca)?$", "GraphST"), (r"stagate", "STAGATE"), (r"novae", "Novae"),
    (r"^(predicted_labels|majority_voting|over_clustering|conf_score)$", "CellTypist"), (r"scanvi", "scANVI"), (r"scvi", "scVI"),
    (r"cell_abundance_w_sf", "cell2location"), (r"rctd|^weights$", "RCTD"), (r"tangram", "Tangram"),
    (r"^score_(ulm|mlm|waggr|aucell|viper|gsea|zscore)", "decoupler"), (r"harmony", "Harmony"),
]


def origin(name):
    """The package that usually writes a column or matrix of this name, or None."""
    return next((p for r, p in KNOWN if re.search(r, name, re.I)), None)


def tables_to_obs(a, least=2):
    """Copy tables in ``obsm`` with named columns (cell2location, decoupler, RCTD) to ``obs``, one column each.

    Abundances also give ``Main cell type (<package>)``. Returns the new column names.
    """
    new = []
    for key in list(a.obsm):
        t = a.obsm[key]
        if not isinstance(t, pd.DataFrame) or t.shape[1] < least:
            continue
        name = origin(key) or key
        amount = re.search(r"cell_abundance_w_sf|rctd|weights|deconv|proportion|tangram", key, re.I)
        short = [re.sub(r"^(means|q05|q95|stds)_?cell_abundance_w_sf_(means_per_cluster_mu_fg_)?", "", str(c)) for c in t.columns]
        short = [f"{s} ({name})" if amount else f"{s} {re.sub(r'^(X|score)_', '', key)}" for s in short]
        add = pd.DataFrame(t.to_numpy("f4"), a.obs_names, short)
        if amount:
            add[f"Main cell type ({name})"] = pd.Categorical([s.removesuffix(f" ({name})") for s in np.array(short)[t.to_numpy().argmax(1)]])
        for c in add:
            a.obs[c] = add[c]
        new += list(add)
    return new


def add_results(a, source, columns=None):
    """Add columns of another AnnData, data frame, .h5ad or .csv file to ``a.obs``, matched by cell name.

    Equal numbers of rows are the fallback when no name matches. Returns {column: package} for recognized names.
    """
    if isinstance(source, (str, Path)):
        if str(source).endswith(".h5ad"):
            import anndata

            source = anndata.read_h5ad(source)
        else:
            source = pd.read_csv(source, index_col=0, sep=None, engine="python")
    if hasattr(source, "obsm"):
        source = source.copy()
        tables_to_obs(source)
        for k, v in source.obsm.items():
            if k not in a.obsm and not isinstance(v, pd.DataFrame) and source.obs_names.equals(a.obs_names):
                a.obsm[k] = v
        source = source.obs
    source = source.set_axis(source.index.astype(str))
    if not source.index.isin(a.obs_names).any():
        if len(source) != a.n_obs:
            raise ValueError(f"No cell name matches, and there are {len(source)} rows for {a.n_obs} cells.")
        source = source.set_axis(a.obs_names)
    found = {}
    for c in columns or source.columns:
        name = f"{c} (added)" if c in a.obs else c
        a.obs[name] = source[c].reindex(a.obs_names)
        if origin(str(c)):
            found[name] = origin(str(c))
    return found


def _version(name):
    from importlib.metadata import version

    return version(name)


def banksy(a, weight=0.8, resolution=None, k=7, neighbors=15, components=20, key="BANKSY", seed=0):
    """Domains with BANKSY (Singhal et al. 2024), run by the pybanksy package. ``weight`` is its lambda.

    ``a.X`` holds normalized values. The clustering uses ``k`` groups unless a ``resolution`` is given.
    """
    from banksy.embed_banksy import generate_banksy_matrix
    from banksy.initialize_banksy import initialize_banksy
    from sklearn.decomposition import PCA
    from sklearn.mixture import GaussianMixture

    b = a.copy()
    x = b.X.toarray() if hasattr(b.X, "toarray") else np.asarray(b.X)
    b.X = (x - x.mean(0)) / np.maximum(x.std(0), 1e-9)
    b.obs["xcoord"], b.obs["ycoord"] = np.asarray(b.obsm["spatial"], float)[:, :2].T
    d = initialize_banksy(b, ("xcoord", "ycoord", "spatial"), neighbors, nbr_weight_decay="scaled_gaussian", max_m=1, plt_edge_hist=False, plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
    _, m = generate_banksy_matrix(b, d, [weight], 1)
    z = PCA(components, random_state=seed).fit_transform(np.nan_to_num(m.X.toarray() if hasattr(m.X, "toarray") else np.asarray(m.X)))
    a.obsm["X_banksy"] = z
    if resolution:
        import scanpy as sc

        sc.pp.neighbors(a, use_rep="X_banksy", key_added="banksy", random_state=seed)
        sc.tl.leiden(a, resolution, neighbors_key="banksy", key_added=key, random_state=seed, flavor="igraph", n_iterations=2)
    else:
        lab = GaussianMixture(k, covariance_type="tied", random_state=seed, n_init=3).fit_predict(z)
        a.obs[key] = pd.Categorical([f"BANKSY {i + 1}" for i in lab])
    a.uns.setdefault("lumen_packages", {})[key] = f"pybanksy {_version('pybanksy')}, lambda {weight}"
    return a.obs[key]


def cellcharter(a, k=7, layers=3, components=30, key="CellCharter", seed=0):
    """Domains with CellCharter (Varrone et al. 2024): features of a cell and its neighbors, then a mixture model."""
    import cellcharter as cc
    import squidpy as sq
    from sklearn.decomposition import TruncatedSVD

    b = a.copy()
    b.obsm["X_pca"] = TruncatedSVD(components, random_state=seed).fit_transform(b.X)
    sq.gr.spatial_neighbors(b, coord_type="generic", delaunay=True)
    cc.gr.remove_long_links(b)
    cc.gr.aggregate_neighbors(b, n_layers=layers, use_rep="X_pca")
    model = cc.tl.Cluster(n_clusters=k, random_state=seed)
    model.fit(b, use_rep="X_cellcharter")
    lab = np.asarray(model.predict(b, use_rep="X_cellcharter")).astype(int)
    a.obs[key] = pd.Categorical([f"CellCharter {i + 1}" for i in lab])
    a.uns.setdefault("lumen_packages", {})[key] = f"cellcharter {_version('cellcharter')}, {layers} layers"
    return a.obs[key]
