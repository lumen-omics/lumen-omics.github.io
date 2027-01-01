"""Time and peak memory of whole calls: Lumen from Python against the tools people use now.

    python approach.py DATA OUT.csv [dataset ...]      every run is a process of its own
"""
import csv, json, subprocess, sys, time, warnings
from pathlib import Path

HERE = Path(__file__).resolve().parent
TASKS = {"graph": ("Squidpy", "Lumen"), "moran": ("Squidpy", "Lumen"), "enrichment": ("Squidpy", "Lumen"), "lasso": ("Matplotlib and NumPy", "Lumen")}


def one(folder, task, tool, threads, repeats):
    warnings.filterwarnings("ignore")
    sys.path.insert(0, str(HERE.parents[1]))
    import anndata as ad, numba, numpy as np, pandas as pd
    from scipy.sparse import csr_matrix

    numba.set_num_threads(threads)
    d = json.loads((folder / "meta.json").read_text())
    read = lambda k, t: np.fromfile(folder / f"{k}.bin", t)
    n, x = d["n"], read("genes", "f4").reshape(d["genes"], -1)
    a = ad.AnnData(x.T.copy(order="C") if task in ("lasso",) else csr_matrix(x.T))
    a.var_names = [f"g{i}" for i in range(a.n_vars)]
    lab = read("lab", "i4")
    a.obs["label"] = pd.Categorical(lab.astype(str))
    a.obsm["spatial"] = np.stack([read("x", "f4"), read("y", "f4")], 1)
    v = np.stack([read("vx", "f4"), read("vy", "f4")], 1)
    import lumen as lm
    from lumen.kernels import K, set_threads

    set_threads(threads)
    if tool == "Squidpy":
        import squidpy as sq
    if task in ("moran", "enrichment"):
        lm.graph.spatial_neighbors(a, k=6)
    perms = 100
    if task == "graph":
        run = (lambda: sq.gr.spatial_neighbors(a, n_neighs=6, coord_type="generic")) if tool == "Squidpy" else (lambda: lm.graph.spatial_neighbors(a, k=6))
    elif task == "moran":
        run = (lambda: sq.gr.spatial_autocorr(a, mode="moran", genes=list(a.var_names), n_perms=None, n_jobs=threads, copy=True, show_progress_bar=False)) if tool == "Squidpy" else (lambda: lm.spatial.variable_genes(a))
    elif task == "enrichment":
        run = (lambda: sq.gr.nhood_enrichment(a, "label", n_perms=perms, seed=0, n_jobs=threads, copy=True, show_progress_bar=False)) if tool == "Squidpy" else (lambda: lm.spatial.enrichment(a, "label", permutations=perms))
    elif tool == "Lumen":
        px, py, cols, vx, vy = *[np.ascontiguousarray(c) for c in a.obsm["spatial"].T], x, v[:, 0].copy(), v[:, 1].copy()
        sel = np.empty(n, "i4")
        run = lambda: (K.polygon(n, px, py, len(v), vx, vy, sel), [K.average(n, cols[g], sel, 1) for g in range(a.n_vars)])
    else:
        from matplotlib.path import Path as Outline
        run = lambda: a.X[Outline(v).contains_points(a.obsm["spatial"])].mean(0, dtype="f8")

    status = lambda k: next(int(line.split()[1]) / 1024 for line in open("/proc/self/status") if line.startswith(k))
    Path("/proc/self/clear_refs").write_text("5")  # restart the high-water mark
    before, ms = status("VmRSS"), []
    for _ in range(repeats + 1):
        t = time.perf_counter()
        r = run()
        ms.append((time.perf_counter() - t) * 1e3)
    print(json.dumps(dict(first=ms[0], ms=ms[1:], before=before, peak=status("VmHWM"))))


if sys.argv[1] == "one":
    one(Path(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6]))
else:
    data, out = Path(sys.argv[1]), sys.argv[2]
    rows = []
    for name in sys.argv[3:]:
        for threads in (1, 4):
            for task, tools in TASKS.items():
                if threads == 4 and task == "lasso":
                    continue
                for tool in tools:
                    repeats = 10 if name != "uniform-1m" else 4
                    r = subprocess.run([sys.executable, __file__, "one", data / name, task, tool, str(threads), str(repeats)], capture_output=True, text=True)
                    if r.returncode:
                        print(name, task, tool, threads, "FAILED", r.stderr[-400:])
                        continue
                    q = json.loads(r.stdout.strip().splitlines()[-1])
                    print(name, threads, task, tool, "first", round(q["first"], 1), "median", round(sorted(q["ms"])[len(q["ms"]) // 2], 1), "extra MB", round(q["peak"] - q["before"], 1), flush=True)
                    rows += [[name, task, tool, threads, i, v, q["first"], q["before"], q["peak"]] for i, v in enumerate(q["ms"])]
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow("dataset task tool threads repeat ms first_ms rss_before_mb rss_peak_mb".split())
        w.writerows(rows)
