"""Lumen on the command line.

    lumen serve                       the app in the browser, from this computer
    lumen run section.h5ad results    a whole analysis without a screen, for example as a cluster job
"""

import argparse
import functools
import http.server
import json
from pathlib import Path

NOTE = "Research use only. Not for clinical use."


class _Files(http.server.SimpleHTTPRequestHandler):
    extensions_map = {**http.server.SimpleHTTPRequestHandler.extensions_map, ".js": "text/javascript", ".wasm": "application/wasm", ".webp": "image/webp"}

    def end_headers(self):
        self.send_header("Cache-Control", "no-cache")
        super().end_headers()

    def log_message(self, *args):
        pass  # no record of who opened what


def serve(host="127.0.0.1", port=8080):
    """Serve the app. It only sends files: analyses run in the browser of the person who opens it."""
    web = Path(__file__).with_name("web")
    with http.server.ThreadingHTTPServer((host, port), functools.partial(_Files, directory=str(web))) as server:
        print(f"Lumen is at http://{'localhost' if host in ('0.0.0.0', '127.0.0.1') else host}:{server.server_port}. {NOTE} Stop it with Ctrl+C.", flush=True)
        try:
            server.serve_forever()
        except KeyboardInterrupt:
            pass


def run(source, folder, *, resolution=1.0, neighbors=6, layer=None, seed=0):
    """Quality control, clusters, layout, marker genes, spatial genes and neighborhoods of one file with raw counts."""
    import anndata as ad

    from . import __version__, expression, graph, spatial, studio

    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    a = ad.read_h5ad(source)
    a.var_names_make_unique()
    if layer:
        a.X = a.layers[layer].copy()
    if "spatial" not in a.obsm:
        raise SystemExit(f"{source}: obsm['spatial'] with the coordinates is missing.")
    some = expression.csr(a.X)[2][:100000]
    if some.size and ((some < 0).any() or (some % 1).any()):
        raise SystemExit(f"{source}: the values are not raw counts. Name the layer that holds them with --layer.")
    before = a.n_obs
    expression.qc(a)
    a = a[a.obs["qc_pass"].to_numpy()].copy()
    a.layers["counts"] = a.X.copy()
    expression.normalize(a)
    expression.variable_genes(a)
    expression.pca(a, seed=seed)
    expression.neighbors(a, seed=seed)
    expression.leiden(a, resolution=resolution, key="Cluster", seed=seed)
    expression.umap(a, seed=seed)
    graph.spatial_neighbors(a, k=neighbors)
    tables = {"markers": expression.rank_genes(a, "Cluster"), "spatial_genes": spatial.variable_genes(a), "neighborhoods": spatial.enrichment(a, "Cluster", seed=seed)}
    tables["neighborhoods"] = tables["neighborhoods"]["z"]
    for name, t in tables.items():
        t.to_csv(folder / f"{name}.csv", index=name == "neighborhoods")
    a.write_h5ad(folder / "result.h5ad")
    studio.write(a, folder / "result.lum", layer="counts", embeddings=["X_umap"], sets=["Cluster"], title=Path(source).stem)
    done = {"lumen": __version__, "source": Path(source).name, "cells": before, "cells_kept": a.n_obs, "genes": a.n_vars, "clusters": int(a.obs["Cluster"].nunique()), "resolution": resolution, "neighbors": neighbors, "seed": seed, "note": NOTE}
    (folder / "run.json").write_text(json.dumps(done, indent=1) + "\n")
    print(f"{before:,} cells, {a.n_obs:,} kept, {done['clusters']} clusters. Results are in {folder}. {NOTE}")
    return tables


def main(argv=None):
    from . import __version__

    p = argparse.ArgumentParser(prog="lumen", description=f"Spatial omics analysis. {NOTE}")
    p.add_argument("--version", action="version", version=__version__)
    sub = p.add_subparsers(dest="what", required=True)
    s = sub.add_parser("serve", help="open the app from this computer")
    s.add_argument("--host", default="127.0.0.1", help="0.0.0.0 lets other computers open it")
    s.add_argument("--port", type=int, default=8080)
    r = sub.add_parser("run", help="analyze one .h5ad file with raw counts")
    r.add_argument("source")
    r.add_argument("folder")
    r.add_argument("--resolution", type=float, default=1.0)
    r.add_argument("--neighbors", type=int, default=6)
    r.add_argument("--layer", help="layer that holds the raw counts, if not X")
    r.add_argument("--seed", type=int, default=0)
    o = vars(p.parse_args(argv))
    {"serve": serve, "run": run}[o.pop("what")](**o)


if __name__ == "__main__":
    main()
