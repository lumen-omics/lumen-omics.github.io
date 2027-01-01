"""Each analysis against a known answer or an independent calculation."""
import numpy as np, pandas as pd, pytest
from scipy import sparse, stats

import lumen as lm
from lumen import expression as ex, graph as gr, samples as sa, simulate as sim, spatial as sp


@pytest.fixture(scope="module")
def tissue():
    a = sim.tissue(2000, 300, types=4, purity=0.8, markers=15, spatial_fold=3, pairs=3, seed=1)
    a.layers["counts"] = a.X.copy()
    ex.normalize(a); ex.pca(a, 15, use_variable=False); ex.neighbors(a); gr.spatial_neighbors(a)
    return a


def test_neighbors_equal_scipy(tissue):
    from scipy.spatial import cKDTree
    near = cKDTree(tissue.obsm["spatial"]).query(tissue.obsm["spatial"], 7)[1][:, 1:]
    want = sparse.csr_matrix((np.ones(near.size), near.ravel(), np.arange(0, near.size + 1, 6)), (2000, 2000))
    want = ((want + want.T) > 0).astype(int)
    assert abs((tissue.obsp["spatial_connectivities"] > 0).astype(int) - want).sum() == 0


def test_moran_equals_its_formula(tissue):
    w = tissue.obsp["spatial_connectivities"].toarray(); w = w / w.sum(1, keepdims=True)
    t = sp.variable_genes(tissue).set_index("gene")
    for g in ("Gene1", "Gene70", "Gene200"):
        z = tissue[:, g].X.toarray().ravel().astype(float); z -= z.mean()
        assert t.I[g] == pytest.approx(len(z) / w.sum() * (z @ w @ z) / (z @ z), abs=1e-6)


def test_spatial_genes_are_found(tissue):
    t = sp.variable_genes(tissue).set_index("gene"); role = tissue.var["role"]
    assert (t.q[role.index[role == "spatial"]] < 0.05).mean() > 0.9
    assert (t.q[role.index[role == "none"]] < 0.05).mean() < 0.1


def test_principal_components_equal_svd(tissue):
    x = tissue.X.toarray().astype(float); s = np.linalg.svd(x - x.mean(0), compute_uv=False)[:15]
    assert np.allclose(np.linalg.norm(tissue.obsm["X_pca"], axis=0), s, rtol=1e-3)


def test_clusters_and_zones(tissue):
    ex.leiden(tissue)
    assert sa.agreement(tissue.obs["leiden"], tissue.obs["cell_type"])["ari"] > 0.8
    sp.niches(tissue, "cell_type", 4)
    assert sa.agreement(tissue.obs["niche"], tissue.obs["domain"])["ari"] > 0.8
    sp.niches(tissue, None, 4, features="X_pca")
    assert sa.agreement(tissue.obs["niche"], tissue.obs["domain"])["ari"] > 0.8


def test_marker_test_equals_scipy(tissue):
    r = ex.rank_genes(tissue, "cell_type"); inside = (tissue.obs["cell_type"] == "Type 1").to_numpy()
    for g in r[r.group == "Type 1"].gene[[0, 20, 150]]:
        x = tissue[:, g].X.toarray().ravel().astype(float)
        p = stats.mannwhitneyu(x[inside], x[~inside], method="asymptotic", use_continuity=False).pvalue
        z = float(r[(r.group == "Type 1") & (r.gene == g)].z.iloc[0])
        assert 2 * stats.norm.sf(abs(z)) == pytest.approx(p, rel=1e-3, abs=0)


def test_contact_pairs(tissue):
    pairs = [(f"Ligand{i}", f"Receptor{i}") for i in (1, 2, 3)]
    r = sp.signaling(tissue, "cell_type", pairs, 499)
    hit = r[(r.sender == "Type 1") & (r.receiver == "Type 2")]
    assert (hit.q < 0.05).sum() >= 2


def test_no_structure_gives_few_findings():
    share = []
    for seed in range(4):
        a = sim.tissue(1500, 300, purity=0, markers=5, spatial_genes=0, seed=seed); ex.normalize(a); gr.spatial_neighbors(a)
        share.append((sp.variable_genes(a).p < 0.05).mean())
    assert 0.02 < np.mean(share) < 0.09


def test_samples_as_replicates():
    a = sim.samples(6, 200, 600, 60, 2.5, seed=3); a.layers["counts"] = a.X.copy()
    r = sa.pseudobulk(a, "sample", "condition", ("A", "B"), layer="counts"); true = a.var["log2_fold_change"].reindex(r.index)
    hit = r.q < 0.05
    assert hit[true != 0].mean() > 0.8 and (hit & (true == 0)).sum() <= 0.15 * hit.sum()
    both = hit & (true != 0)
    assert (np.sign(r.log2_fold_change[both]) == np.sign(true[both])).all()


def test_same_seed_same_result():
    a, b = (sim.tissue(800, 200, markers=10, spatial_genes=10, seed=5) for _ in range(2))
    assert (a.X != b.X).nnz == 0
    for x in (a, b): ex.normalize(x); ex.pca(x, 10, use_variable=False); ex.neighbors(x); ex.leiden(x)
    assert (a.obs["leiden"] == b.obs["leiden"]).all()


def test_simulation_says_what_is_missing():
    with pytest.raises(ValueError, match="at least"):
        sim.tissue(100, 50)


def test_change_in_two_places():
    a = sim.samples(5, 400, 500, 0, 1, types=2, between=0.2, seed=4)
    x = a.X.toarray(); rng = np.random.default_rng(0); up = np.arange(470, 500)
    here = ((a.obs["condition"] == "B") & (a.obs["cell_type"] == "Type 2")).to_numpy()
    x[np.ix_(here, up)] += rng.poisson(2 * x[np.ix_(here, up)])
    a.X = sparse.csr_matrix(x)
    r = sa.interaction(a, "sample", "condition", ("A", "B"), "cell_type", ("Type 1", "Type 2"))
    true = r.index.isin(a.var_names[up]); hit = r.q < 0.05
    assert hit[true].mean() > 0.8 and (hit & ~true).sum() <= 3
    assert np.allclose(r.log2_difference, r["log2 fold change in Type 2"] - r["log2 fold change in Type 1"])
