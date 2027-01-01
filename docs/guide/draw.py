"""draw.py IMC.json LYMPH.json: small drawings of the idea behind a method, made from the cells of the examples."""
import io, json, pathlib, sys
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt, numpy as np
from PIL import Image
from scipy.spatial import cKDTree

OUT = pathlib.Path(__file__).parents[2] / "lumen" / "web" / "guide" / "img"
INK, SOFT, LINE, TEAL, GOLD, PINK, BLUE = "#14222a", "#5b6b73", "#c9d1d4", "#047b6e", "#f2b01e", "#e88be8", "#6a5fe0"
plt.rcParams.update({"font.family": "Liberation Sans", "font.size": 7, "axes.linewidth": 0.5, "axes.edgecolor": INK, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False})
MM = 1 / 25.4


def save(fig, name):
    b = io.BytesIO(); fig.savefig(b, dpi=220, facecolor="white"); plt.close(fig); im = Image.open(b).convert("RGB"); im.save(OUT / f"f-{name}-idea.webp", quality=88, method=6); print(name, im.size)


imc = json.load(open(sys.argv[1])); xy = np.c_[imc["x"], imc["y"]]; kind = np.array(imc["c"]); names = imc["l"]; tree = cKDTree(xy); center = xy.mean(0)
here = tree.query(center)[1]; near = np.array(tree.query_ball_point(xy[here], 60)); colors = dict(zip(np.argsort(-np.bincount(kind, minlength=len(names))), [TEAL, GOLD, PINK, BLUE, "#8a9a00", "#9c4a12", "#7a2a8c", "#00a68c", "#4a8fc0", "#58d68d", "#b07818"]))


def field(ax, half, unit=True):
    c = xy[here]; ax.set_aspect("equal"); ax.set_xlim(c[0] - half, c[0] + half); ax.set_ylim(c[1] + half, c[1] - half); ax.axis("off")
    if unit: ax.plot([c[0] + half - 22, c[0] + half - 2], [c[1] + half - 2] * 2, color=INK, lw=1); ax.text(c[0] + half - 12, c[1] + half - 4, "20 µm", ha="center", va="bottom")


# The neighbor graph, three ways.
fig, axs = plt.subplots(1, 3, figsize=(150 * MM, 52 * MM)); fig.subplots_adjust(0.01, 0.01, 0.99, 0.9, 0.06)
for ax, title, links in ((axs[0], "Nearest neighbors, 6", lambda i: tree.query(xy[i], 7)[1][1:]), (axs[1], "Radius, 20 µm", lambda i: [j for j in tree.query_ball_point(xy[i], 20) if j != i])):
    for i in near:
        for j in links(i): ax.plot(*xy[[i, j]].T, color=LINE, lw=0.5, zorder=1)
    for j in links(here): ax.plot(*xy[[here, j]].T, color=TEAL, lw=1.2, zorder=2)
    ax.scatter(*xy[near].T, s=9, color=SOFT, lw=0, zorder=3); ax.scatter(*xy[list(links(here))].T, s=16, color=TEAL, lw=0, zorder=4); ax.scatter(*xy[here], s=26, color=GOLD, lw=0, zorder=5); field(ax, 38); ax.set_title(title, fontsize=7, pad=3)
h = np.array([[c + (r % 2) / 2, r * 3**0.5 / 2] for r in range(-4, 5) for c in range(-5, 5)]); t = cKDTree(h); i = t.query([0, 0])[1]; ax = axs[2]
for a, b in t.query_pairs(1.01): ax.plot(*h[[a, b]].T, color=LINE, lw=0.5, zorder=1)
for j in t.query(h[i], 7)[1][1:]: ax.plot(*h[[i, j]].T, color=TEAL, lw=1.2, zorder=2); ax.scatter(*h[j], s=42, color=TEAL, lw=0, zorder=4)
ax.scatter(*h.T, s=28, color=SOFT, lw=0, zorder=3); ax.scatter(*h[i], s=48, color=GOLD, lw=0, zorder=5); ax.set_aspect("equal"); ax.set_xlim(-2.9, 2.9); ax.set_ylim(-2.9, 2.9); ax.axis("off"); ax.plot([1.8, 2.8], [-2.75, -2.75], color=INK, lw=1); ax.text(2.3, -2.68, "100 µm", ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=0.5)); ax.set_title("Visium grid", fontsize=7, pad=3)
save(fig, "graph")

# One ring of the pair correlation.
fig, axs = plt.subplots(1, 2, figsize=(150 * MM, 62 * MM), gridspec_kw=dict(width_ratios=[1, 1.15])); fig.subplots_adjust(0.01, 0.16, 0.985, 0.97, 0.22); ax = axs[0]
T, M = names.index("T cells"), names.index("macrophages"); tcells = np.where(kind == T)[0]
macs = cKDTree(xy[kind == M]); inner = (xy[tcells] > xy.min(0) + 60).all(1) & (xy[tcells] < xy.max(0) - 60).all(1); i = max(tcells[inner], key=lambda k: min(len(macs.query_ball_point(xy[k], 40)) - len(macs.query_ball_point(xy[k], 30)), 6)); c = xy[i]; d = np.hypot(*(xy - c).T)
ring = (d >= 30) & (d < 40) & (kind == M); ax.add_patch(plt.Circle(c, 40, color="#dcefec", lw=0)); ax.add_patch(plt.Circle(c, 30, color="white", lw=0)); m = (d < 75)
ax.scatter(*xy[m & (kind != M)].T, s=5, color=LINE, lw=0); ax.scatter(*xy[m & (kind == M)].T, s=10, color=PINK, lw=0); ax.scatter(*xy[ring].T, s=16, color=TEAL, lw=0); ax.scatter(*c, s=26, color=GOLD, lw=0)
ax.set_aspect("equal"); ax.set_xlim(c[0] - 55, c[0] + 55); ax.set_ylim(c[1] + 55, c[1] - 55); ax.axis("off"); ax.plot([c[0] + 33, c[0] + 53], [c[1] + 53] * 2, color=INK, lw=1); ax.text(c[0] + 43, c[1] + 51, "20 µm", ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=0.5))
ax = axs[1]; edges = np.arange(0, 101, 10); A = np.prod(xy.max(0) - xy.min(0)); ok = tcells[(xy[tcells] > xy.min(0) + 100).all(1) & (xy[tcells] < xy.max(0) - 100).all(1)]; cum = np.array([sum(len(q) for q in macs.query_ball_point(xy[ok], r)) for r in edges]); g = np.diff(cum) / (len(ok) * macs.n / A * np.pi * np.diff(edges**2))
ax.axhline(1, color=SOFT, lw=0.6, ls=(0, (3, 2))); ax.plot(edges[:-1] + 5, g, color=LINE, lw=1.2, zorder=1); ax.scatter(edges[:-1] + 5, g, s=12, color=SOFT, lw=0, zorder=2); ax.scatter([35], g[3:4], s=26, color=TEAL, lw=0, zorder=3); ax.annotate("this ring, all T cells", (35, g[3]), (38, g[3] + 0.28 * np.ptp(g)), arrowprops=dict(arrowstyle="-", lw=0.5, color=INK)); ax.set_xlabel("Distance (µm)"); ax.set_ylabel("Macrophages near T cells\n(1 = chance)"); ax.set_ylim(0); ax.set_xlim(0, 100)
save(fig, "pairs"); print("ring cells", ring.sum(), "inner T cells", len(ok), g.round(2))

# The window of a niche.
fig, axs = plt.subplots(1, 2, figsize=(150 * MM, 56 * MM), gridspec_kw=dict(width_ratios=[1, 1])); fig.subplots_adjust(0.01, 0.02, 0.97, 0.98, 0.3); ax = axs[0]; share = np.array([len(np.unique(kind[q])) for q in tree.query(xy[near], 30)[1]]); i = near[share.argmax()]; w = tree.query(xy[i], 30)[1]; c = xy[i]
m = np.hypot(*(xy - c).T) < 90; ax.scatter(*xy[m].T, s=16, color="#e4e8ea", lw=0)
for k in np.unique(kind[w]): q = w[kind[w] == k]; ax.scatter(*xy[q].T, s=22, color=colors[k], lw=0)
ax.scatter(*c, s=44, facecolor="none", edgecolor=INK, lw=1); ax.set_aspect("equal"); ax.set_xlim(c[0] - 50, c[0] + 50); ax.set_ylim(c[1] + 44, c[1] - 44); ax.axis("off"); ax.plot([c[0] + 28, c[0] + 48], [c[1] + 41] * 2, color=INK, lw=1); ax.text(c[0] + 38, c[1] + 39.5, "20 µm", ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=0.5))
ax = axs[1]; n = np.bincount(kind[w], minlength=len(names)); o = [k for k in np.argsort(n) if n[k]]; ax.barh(range(len(o)), n[o] / 30, color=[colors[k] for k in o], height=0.62); ax.set_yticks(range(len(o)), [names[k] for k in o]); ax.tick_params(left=False, bottom=False, labelbottom=False)
for s in ax.spines.values(): s.set_visible(False)
for y, k in enumerate(o): ax.text(n[k] / 30 + 0.01, y, f"{n[k]} of 30", va="center")
ax.set_position([0.66, 0.14, 0.26, 0.72]); save(fig, "niche")

# Shuffled labels behind a z score.
e = np.unique(np.sort(np.array([(i, j) for i, q in enumerate(tree.query(xy, 7)[1]) for j in q[1:]]), 1), axis=0); rng = np.random.default_rng(0)
count = lambda k: int((((k[e[:, 0]] == T) & (k[e[:, 1]] == M)) | ((k[e[:, 0]] == M) & (k[e[:, 1]] == T))).sum()); real = count(kind); null = np.array([count(rng.permutation(kind)) for _ in range(1000)]); z = (real - null.mean()) / null.std()
fig, ax = plt.subplots(figsize=(150 * MM, 45 * MM)); fig.subplots_adjust(0.08, 0.2, 0.98, 0.95); ax.hist(null, bins=np.arange(null.min() - 0.5, null.max() + 2, max(1, round(np.ptp(null) / 24))), color="#b9c4c8"); ax.axvline(real, color=TEAL, lw=1.6); top = ax.get_ylim()[1]
side = -1 if real > null.mean() else 1; ax.text(real + side * 0.01 * abs(real - null.mean()), top * 0.95, f"observed: {real:,} links \nz = {z:.1f} ", ha="right" if side < 0 else "left", va="top"); ax.text(null.mean(), top * 1.0, "after shuffling", ha="center", va="bottom", color=SOFT); ax.set_ylim(0, top * 1.12); ax.set_xlabel("Links between T cells and macrophages"); ax.set_ylabel("Shuffles"); save(fig, "near"); print(real, null.mean(), z)

# The quality limit.
t = np.log1p(np.array(json.load(open(sys.argv[2]))["t"], float)); med = np.median(t); mad = 1.4826 * np.median(abs(t - med)); cut = med - 5 * mad
fig, ax = plt.subplots(figsize=(150 * MM, 48 * MM)); fig.subplots_adjust(0.08, 0.2, 0.98, 0.95); v, b = np.histogram(t, bins=90); ax.bar(b[:-1], v, np.diff(b), align="edge", color=["#b9c4c8" if x >= cut else "#c8441b" for x in b[1:]])
ax.axvline(med, color=INK, lw=0.6, ls=(0, (3, 2))); ax.axvline(cut, color="#c8441b", lw=1.2); top = ax.get_ylim()[1]; ax.text(med, top, "median ", ha="right", va="top"); ax.text(cut, top, f"limit: {np.expm1(cut):,.0f} molecules \n{int((t < cut).sum())} spots below ", ha="right", va="top", color="#a83410")
ticks = [x for x in (100, 300, 1000, 3000, 10000, 30000) if t.min() <= np.log(x) <= t.max() + 0.2]; ax.set_xticks(np.log1p(ticks), [f"{x:,}" for x in ticks]); ax.set_xlabel("Molecules per spot (log scale)"); ax.set_ylabel("Spots"); save(fig, "qc"); print(cut, (t < cut).sum())

# What moves between the device and the network.
from matplotlib.patches import Rectangle
fig = plt.figure(figsize=(150 * MM, 62 * MM)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 150); ax.set_ylim(62, 0); ax.axis("off")
ax.add_patch(Rectangle((52, 3), 95, 56, fc="#e9f4f2", ec="none")); ax.text(55, 8.5, "Your device", fontweight="bold", va="center")


def box(x, y, w, h, title, text, fc="white", ec=INK):
    ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec=ec, lw=0.6)); ax.text(x + 2.5, y + 4, title, fontweight="bold", va="center"); ax.text(x + 2.5, y + 7, text, va="top", linespacing=1.35)


def arrow(a, b, color=INK, style="-"): ax.annotate("", b, a, arrowprops=dict(arrowstyle="-|>,head_width=0.16,head_length=0.32", lw=0.9, color=color, ls=style, shrinkA=0, shrinkB=0))


box(3, 13, 34, 15, "Lumen website", "program, gene lists,\nexamples", ec=SOFT); box(3, 38, 34, 15, "huggingface.co", "Novae model,\nonly if you ask for it", ec=SOFT)
box(58, 13, 36, 40, "The page in your browser", "Quality control, clusters,\nstatistics, 3D, Novae.\n\nCompiled Blood code and\nyour graphics card.", fc="white", ec=TEAL)
box(109, 13, 34, 15, "Your files", "counts, positions, images"); box(109, 38, 34, 15, "Your downloads", "figures, tables, scripts")
arrow((37, 20.5), (57.6, 20.5), SOFT); arrow((37, 45.5), (57.6, 45.5), SOFT, (0, (3, 2))); arrow((109, 20.5), (94.4, 20.5), TEAL); arrow((94, 45.5), (108.6, 45.5), TEAL)
save(fig, "privacy"); (OUT / "f-privacy-idea.webp").rename(OUT / "privacy.webp")
