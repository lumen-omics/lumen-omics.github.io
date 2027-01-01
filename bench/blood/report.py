"""Collect the raw timings into results, the site's data file and the figure.

    python report.py RAW_DIR OUT_DIR
RAW_DIR holds browser*.csv, native*.csv (with their .json), approach*.csv and latency.json.
"""
import json, platform, subprocess, sys
from pathlib import Path
import matplotlib as mpl, pandas as pd
mpl.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
raw, out = Path(sys.argv[1]), Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
LABEL = {"lymph": "Lymph node, 3,986 spots", "merfish": "Hypothalamus, 73,655 cells", "uniform-1m": "Simulated, 1 million cells", "uniform-10m": "Simulated, 10 million cells"}
TASK = {"moran": "Moran's I, per gene", "hotspots": "Hotspots (Gi*)", "enrichment": "Neighbourhood enrichment", "projection": "Drawing on the screen grid", "lasso": "Lasso and means"}
frames = {k: pd.concat([pd.read_csv(f) for f in sorted(raw.glob(f"{k}*.csv"))]) for k in ("browser", "native")}
agree = [[k, *a] for k in frames for f in sorted(raw.glob(f"{k}*.json")) for a in json.loads(f.read_text())["agreement"]]
pd.DataFrame([[a[0], a[1], a[2], a[3], a[-1]] for a in agree], columns="where dataset task engine largest_relative_difference_from_blood".split()).to_csv(out / "agreement.csv", index=False)
for k, d in frames.items():
    d.to_csv(out / f"{k}-raw.csv", index=False)
every = pd.concat([d.assign(where=k) for k, d in frames.items()])
s = every.groupby(["where", "dataset", "points", "task", "engine", "threads"], sort=False).ms.agg(median="median", min="min", max="max", repeats="size").reset_index()
base = s[s.engine == "Blood"].set_index(["where", "dataset", "task", "threads"])["median"]
s["relative_to_blood"] = s["median"] / [base[k] for k in zip(s["where"], s.dataset, s.task, s.threads)]
s.round(4).to_csv(out / "summary.csv", index=False)
one = s[s.threads == 1]
pick = lambda where, name, engines: {e: {t: round(float(v), 4) for t, v in q.set_index("task")["median"].items()} for e in engines if len(q := one[(one["where"] == where) & (one.dataset == name) & (one.engine == e)])}
site = [dict(name=n, label=LABEL[n].split(", ")[1], browser=pick("browser", n, ["Blood", "C", "JavaScript"]), native=pick("native", n, ["Blood", "C", "Numba"])) for n in LABEL if n in set(one.dataset)]
text = json.loads((HERE / "text.json").read_text()) if (HERE / "text.json").exists() else dict(text=[], method=[])
(HERE.parents[1] / "lumen/web/data/speed.json").write_text(json.dumps(dict(datasets=site, **text)))

mpl.rcParams.update({"font.family": "Liberation Sans", "font.size": 7, "svg.fonttype": "none", "pdf.fonttype": 42, "axes.linewidth": 0.5, "xtick.major.width": 0.5, "xtick.major.size": 2.5})
INK = {"Blood": ("#087f74", "o"), "C": ("#14222a", "D"), "JavaScript": ("#c8742a", "s"), "Numba": ("#6b6fb0", "^")}
names = [n for n in LABEL if n in set(one.dataset)]
fig, ax = plt.subplots(2, len(names), figsize=(174 / 25.4, 88 / 25.4), sharex=True, sharey=True)
for row, (where, engines) in enumerate({"browser": ["JavaScript", "C", "Blood"], "native": ["Numba", "C", "Blood"]}.items()):
    for col, n in enumerate(names):
        a = ax[row, col]
        for y, t in enumerate(TASK):
            a.axhline(y, color="#e3e8e8", lw=0.5, zorder=0)
            for e in engines:
                q = one[(one["where"] == where) & (one.dataset == n) & (one.task == t) & (one.engine == e)]
                if len(q):
                    b = base[where, n, t, 1]
                    a.plot([q["min"].iloc[0] / b, q["max"].iloc[0] / b], [y, y], color=INK[e][0], lw=0.8, zorder=2)
                    a.plot(q["median"] / b, [y], INK[e][1], color=INK[e][0], ms=3.6 if e != "C" else 3, mec="white", mew=0.3, zorder=3 + (e == "Blood"))
        a.axvline(1, color="#9fb0b6", lw=0.5, zorder=1)
        a.set_xscale("log", base=2); a.set_xticks([0.5, 1, 2, 4, 8], ["0.5", "1", "2", "4", "8"]); a.set_xlim(0.45, 9); a.minorticks_off()
        a.set_yticks(range(5), TASK.values()); a.set_ylim(4.6, -0.6); a.tick_params(left=False)
        a.spines[["top", "right", "left"]].set_visible(False)
        if row == 0: a.set_title(LABEL[n].replace(", ", "\n"), fontsize=7, loc="left")
    handles = [mpl.lines.Line2D([], [], ls="", marker=INK[e][1], color=INK[e][0], ms=4, label=e) for e in engines[::-1]]
    ax[row, 0].annotate("ab"[row], (0, 1), (-91, 20 if row == 0 else 8), xycoords="axes fraction", textcoords="offset points", fontsize=8, fontweight="bold")
    ax[row, -1].legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, handletextpad=0.1, title={"browser": "In the browser", "native": "From Python"}[where], title_fontsize=7, alignment="left")
fig.supxlabel("Time relative to Blood (Blood = 1; lines span the fastest and slowest of 12 runs)", fontsize=7)
fig.subplots_adjust(left=0.19, right=0.87, top=0.89, bottom=0.12, wspace=0.1, hspace=0.18)
for ext in ("svg", "pdf", "png"):
    fig.savefig(out / f"blood-timings.{ext}", dpi=600)
print(one.pivot_table(index=["where", "dataset", "task"], columns="engine", values="relative_to_blood", sort=False).round(2).to_string())
