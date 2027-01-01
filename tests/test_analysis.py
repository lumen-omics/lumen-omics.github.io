"""Each analysis against a known answer or an independent calculation."""
import anndata as ad, numpy as np, pandas as pd, pytest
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


def test_vision_model_equals_its_formula(tmp_path):
    """A small vision transformer with random weights, written out in NumPy."""
    import json, struct
    from scipy.special import erf
    from lumen import images

    r, d, p, g, depth = np.random.default_rng(2), 128, 4, 3, 2
    shapes = {"cls_token": (1, 1, d), "pos_embed": (1, g * g + 1, d), "patch_embed.proj.weight": (d, 3, p, p), "patch_embed.proj.bias": (d,), "norm.weight": (d,), "norm.bias": (d,)}
    for i in range(depth):
        for k, (a, b) in {"attn.qkv": (d, 3 * d), "attn.proj": (d, d), "mlp.fc1": (d, 4 * d), "mlp.fc2": (4 * d, d)}.items():
            shapes |= {f"blocks.{i}.{k}.weight": (b, a), f"blocks.{i}.{k}.bias": (b,)}
        for k in ("norm1", "norm2"):
            shapes |= {f"blocks.{i}.{k}.weight": (d,), f"blocks.{i}.{k}.bias": (d,)}
    w = {k: (r.normal(size=s) * 0.1).astype("f4") for k, s in shapes.items()}
    table, at = {}, 0
    for k, v in w.items():
        table[k] = dict(dtype="F32", shape=v.shape, data_offsets=[at, at + v.nbytes]); at += v.nbytes
    head = json.dumps(table).encode()
    file = tmp_path / "m.safetensors"
    file.write_bytes(struct.pack("<Q", len(head)) + head + b"".join(v.tobytes() for v in w.values()))

    tiles = r.integers(0, 256, (3, p * g, p * g, 3)).astype("u1")
    x = ((tiles / 255 - images.MEAN) / images.SPREAD).reshape(3, g, p, g, p, 3).transpose(0, 1, 3, 5, 2, 4).reshape(3, g * g, -1)
    line = lambda k, v: v @ w[f"{k}.weight"].reshape(len(w[f"{k}.bias"]), -1).T + w[f"{k}.bias"]
    norm = lambda k, v: (v - v.mean(-1, keepdims=True)) / np.sqrt(v.var(-1, keepdims=True) + 1e-6) * w[f"{k}.weight"] + w[f"{k}.bias"]
    h = np.concatenate([np.repeat(w["cls_token"], 3, 0), line("patch_embed.proj", x)], 1) + w["pos_embed"]
    for i in range(depth):
        q, k, v = line(f"blocks.{i}.attn.qkv", norm(f"blocks.{i}.norm1", h)).reshape(3, -1, 3, d // 64, 64).transpose(2, 0, 3, 1, 4)
        s = q @ k.transpose(0, 1, 3, 2) / 8
        s = np.exp(s - s.max(-1, keepdims=True))
        h = h + line(f"blocks.{i}.attn.proj", (s / s.sum(-1, keepdims=True) @ v).transpose(0, 2, 1, 3).reshape(3, -1, d))
        m = line(f"blocks.{i}.mlp.fc1", norm(f"blocks.{i}.norm2", h))
        h = h + line(f"blocks.{i}.mlp.fc2", m * 0.5 * (1 + erf(m / 2**0.5)))
    assert np.allclose(images.encode_tiles(tiles, images.vit_weights(str(file))), norm("norm", h)[:, 0], atol=2e-5)


def test_tiles_keep_position_and_color():
    from lumen import images
    y, x = np.mgrid[:60, :80]
    im = np.stack([x, y, np.full_like(x, 9)], -1).astype("u1")
    t = images.cut_tiles(im, [[40, 30]], 20, 10)[0]
    assert np.allclose(t[:, :, 0], 30.5 + 2 * np.arange(10) + 0.0, atol=1e-3) and np.allclose(t[0, 0], [30.5, 20.5, 9])
    assert (images.cut_tiles(im, [[500, 500]], 20, 10) == 255).all()


def test_command_line_and_version(tmp_path):
    from pathlib import Path

    from lumen.__main__ import main

    assert f"VERSION = '{lm.__version__}'" in Path(lm.__file__).with_name("web").joinpath("app/content.js").read_text()
    r = np.random.default_rng(0)
    x, rate = r.uniform(0, 1000, (600, 2)), np.full((600, 80), 2.0)
    rate[x[:, 0] < 500, :30] = 9
    a = ad.AnnData(r.poisson(rate).astype("float32"), obsm={"spatial": x})
    a.write_h5ad(tmp_path / "a.h5ad")
    main(["run", str(tmp_path / "a.h5ad"), str(tmp_path / "out")])
    assert ad.read_h5ad(tmp_path / "out/result.h5ad").obs["Cluster"].nunique() > 1
    genes = pd.read_csv(tmp_path / "out/spatial_genes.csv")["gene"][:30]
    assert sum(int(g) < 30 for g in genes) > 27
    a.X = a.X + 0.5
    a.write_h5ad(tmp_path / "b.h5ad")
    with pytest.raises(SystemExit, match="raw counts"):
        main(["run", str(tmp_path / "b.h5ad"), str(tmp_path / "out")])
