"""build.py [page ...]: runs the worked examples in a browser, takes the pictures and writes the pages.

Sources are docs/guide/<page>.md. In a source, {{step}} becomes the text that the step printed in this run.
"""
import base64, functools, http.server, io, json, pathlib, re, sys, threading, time
from PIL import Image, ImageDraw, ImageFont
from playwright.sync_api import sync_playwright
from recipes import GROUPS
from functions import F

HERE = pathlib.Path(__file__).parent; WEB = HERE.parents[1] / "lumen" / "web"; OUT = WEB / "guide"
names = json.loads((HERE / "said.json").read_text()) if (HERE / "said.json").exists() else {}
pages = [p for _, g in GROUPS for p in g]
SETUP = json.loads((HERE / "steps.json").read_text()) if (HERE / "steps.json").exists() else []


def replays(k, f):
    """The runs that give the pictures of one function: its own example, then one run for each picture of a pair."""
    example, steps = f["play"]; n = len(f["shots"])
    main = {str(i + 1): s[0] for i, s in enumerate(f["shots"])}
    yield dict(id=f"f-{k}", example=example, steps=steps, shots={"0": f"card:{k}", **main})
    for i, (_, more, where) in enumerate(f["pair"][1] if "pair" in f else []):
        yield dict(id=f"f-{k}", example=example, steps=steps if more == "last" else [*(steps if more[0][0] == "gene" and len(more) == 1 else []), *more], last=more == "last", shots={f"p{i + 1}": where}, quiet=True)


jobs = [*pages, *(j for k, f in F.items() for j in replays(k, f))]
args = sys.argv[1:]; want = [a for a in args if a != "--text"] or [p["id"] for p in jobs]


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass


FIGURE = """async ([t, k, width]) => {
  const { toFigure } = await import('/app/figure.js'), v = lumen.S.views.filter((x) => x.spec.type === t)[k];
  const svg = await toFigure(v.view, width, 220), w = 1500, box = svg.viewBox.baseVal, h = Math.round((w * box.height) / box.width);
  svg.setAttribute('width', w); svg.setAttribute('height', h);
  const im = new Image(); im.src = URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(svg)], { type: 'image/svg+xml' })); await im.decode();
  const c = document.createElement('canvas'); c.width = w; c.height = h; c.getContext('2d').drawImage(im, 0, 0, w, h); return c.toDataURL('image/png').split(',')[1];
}"""


MARKS = [".steps", ".bar select", ".bar .push", "Tissue|.tools", "Genes", "Cell groups", "UMAP"]


def window(g):
    """The whole window, with a number on each part that the text explains."""
    at = g.evaluate("""(want) => want.map((w) => {
      const [title, inner] = w.split('|'), v = lumen.S.views.find((x) => (x.node.querySelector('h2, h3, .title, b')?.textContent || '').trim() === title), n = w.startsWith('.') ? document.querySelector(w) : inner ? v?.node.querySelector(inner) || v?.node : v?.node;
      if (!n) return null; const r = n.getBoundingClientRect(); return [r.left, r.top, r.width, r.height]; })""", MARKS)
    im = Image.open(io.BytesIO(g.screenshot())).convert("RGB"); k = im.width / 1440; d = ImageDraw.Draw(im); font = ImageFont.truetype("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf", round(13 * k))
    for n, r in enumerate(at, 1):
        if not r: print("  no mark", n); continue
        x, y = (r[0] + (r[2] / 2 if r[3] < 60 else {1: 100, 7: 205}.get(n, 110))) * k, (r[1] + (r[3] + 9 if r[3] < 60 else 25 if n == 1 else 17)) * k; q = 11 * k
        d.ellipse([x - q, y - q, x + q, y + q], fill="#14222a", outline="white", width=round(2 * k)); d.text((x, y), str(n), fill="white", font=font, anchor="mm")
    b = io.BytesIO(); im.save(b, "PNG"); return b.getvalue()


def shoot(g, where, file):
    """A picture of a view as Lumen exports it, of a table or settings as they look on screen, or of the page."""
    kind, _, k = where.partition(":")
    if where == "page":
        raw = g.screenshot()
    elif where == "window":
        raw = window(g)
    elif kind == "card":
        g.evaluate("(k) => { document.querySelector(`[data-step='${k}']`).open = true; }", k); raw = g.locator(f'[data-step="{k}"]').screenshot()
    elif kind not in ("table", "genes", "groups", "about", "samples"):
        raw = base64.b64decode(g.evaluate(FIGURE, [kind, int(k or 0), 120 if kind in ("tissue", "tissue3d", "embedding") else 150]))
    else:
        v = g.evaluate_handle("([t,k]) => { const v = lumen.S.views.filter((x) => x.spec.type === t)[k]; v.node.scrollIntoView({block:'center'}); return v.node; }", [kind, int(k or 0)]).as_element()
        g.wait_for_timeout(500)
        raw = v.screenshot()
    im = Image.open(io.BytesIO(raw)).convert("RGB")
    if im.width > 1200: im = im.resize((1200, round(im.height * 1200 / im.width)), Image.LANCZOS)
    im.save(OUT / "img" / file, quality=78, method=6)


if "--text" not in args:
    fresh = {}
    srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(WEB))); threading.Thread(target=srv.serve_forever, daemon=True).start()
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path="/opt/pw-browsers/chromium", args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
        for page in jobs:
            if page["id"] not in want or not page.get("example"): continue
            g = b.new_page(viewport={"width": 1440, "height": 900}, device_scale_factor=1.6); g.set_default_timeout(20000)
            g.on("pageerror", lambda e: print("  ERR", str(e)[:200]))
            g.goto(f"http://127.0.0.1:{srv.server_address[1]}/index.html?draw=webgl"); g.wait_for_function("window.lumen"); g.click("text=I understand"); g.add_style_tag(content=".status { visibility: hidden; }"); t = time.time()
            if not (HERE / "steps.json").exists() or page is jobs[0]: (HERE / "steps.json").write_text(json.dumps(g.evaluate("lumen.steps()"), ensure_ascii=False, indent=1))
            said = {}
            for steps, shots in [[page["steps"], page["shots"]], *([page["more"]] if "more" in page else [])]:
                if steps is page["steps"]: g.evaluate("(p) => lumen.play(p)", page)
                else: g.evaluate("(s) => { for (const [k, n] of s) lumen.setColor({ kind: k, name: n }); }", steps)
                if page.get("last"): g.evaluate("() => { const t = lumen.S.tables['Spatial genes'].rows; lumen.setColor({ kind: 'gene', name: t.at(-1)[0] }); }")
                g.wait_for_function("document.querySelector('#say, .say, [role=status]')?.textContent.length >= 0"); g.wait_for_timeout(4000 if 'dots' in shots.values() else 1500)
                for n, where in shots.items():
                    try: shoot(g, where, f"{page['id']}-{n}.webp")
                    except Exception as e: print("  no picture", page["id"], where, str(e)[:160])
            if page.get("quiet"): print(page["id"], list(page["shots"])); g.close(); continue
            for s in page["steps"]:
                c = g.locator(f'[data-step="{s[0]}"] .out')
                if c.count(): said[s[0]] = re.sub(r"\s*[\d.,]+ (ms|s)( [A-Z].*)?$", "", " ".join(c.inner_text().split()))
            names[page["id"]] = fresh[page["id"]] = said; print(page["id"], round(time.time() - t, 1), "s", said); g.close()
        b.close()
    names = {**(json.loads((HERE / "said.json").read_text()) if (HERE / "said.json").exists() else {}), **fresh}  # another run may have added some
    (HERE / "said.json").write_text(json.dumps(names, indent=1, ensure_ascii=False))

CARD = {s["id"]: s for s in SETUP or json.loads((HERE / "steps.json").read_text())}
cell = lambda v: str(v).replace("|", "/").replace("\n", " ")


def value(d):
    if d.get("file"): return "a file"
    v, o = d.get("value"), d.get("options")
    if o: v = next((x for x in o if x == v), o[0] if v is None or not isinstance(v, (int, float)) else v)
    return "from your data" if v is None else "empty" if v == "" else v


def function(k, f):
    """One function as a Markdown page."""
    c = CARD[k]; pic = lambda n, text: f"![{text}](img/f-{k}-{n}.webp)"; out = [f"# {c['title']}", f"**{f['ask']}** {f['how']}"]
    if "first" in f: out.append(f["first"])
    first, *rest = f["shots"] or [None]
    out.append("\n".join([pic("0", "The settings in the Analysis panel"), *([pic("1", first[1])] if first else [])]))
    out += [pic(i + 2, s[1]) for i, s in enumerate(rest)]
    if "draw" in f: out += ["## How it works", pic("idea", f["draw"][1])]
    if "set" in f:
        out += ["## Settings", "| Setting | At the start | What it does |\n|---|---|---|\n" + "\n".join(f"| {cell(d['label'])} | {cell(value(d))} | {cell(f['set'][d['key']])} |" for d in c["params"])]
        assert {d["key"] for d in c["params"]} == set(f["set"]), (k, [d["key"] for d in c["params"]], list(f["set"]))
    else: assert not c["params"], k
    if "pair" in f: out += [f"## {f['pair'][0]}" if "set" not in f else f"## What “{f['pair'][0]}” changes", "\n".join(pic(f"p{i + 1}", p[0]) for i, p in enumerate(f["pair"][1]))]
    out += ["## How to read it", "\n".join(f"- {r}" for r in f["read"]), "## Take care", f["care"]]
    if "cite" in f: out += ["## Source", f["cite"]]
    out += ["## In Python", "Run the step, then open “Python script of this session” below the steps. It holds the same call with your settings."]
    return "\n\n".join(out) + "\n"


BY = dict(qc="Median absolute deviations", cells="PCA, Leiden, UMAP, Harmony", sub="Leiden", agree="Adjusted Rand index", markers="Wilcoxon test", annotate="Marker gene lists", name="Cell types and marker genes", refer="Correlation with a reference", typist="CellTypist models", results="Any package, .csv or .tsv",
  graph="Nearest neighbors, radius or Visium grid", svg="Moran’s I, Geary’s C", hot="Getis-Ord Gi*", field="Local gradient", near="Permutation test", niche="k-means on neighbor shares", domains="Expression with that of neighbors, as in BANKSY", novae="Novae, a graph foundation model", pairs="Pair correlation function",
  activity="PROGENy, CollecTRI", inter="Interaction test, paired by sample", signal="connectomeDB2020, permutation test", distance="Nearest cell of a group", surface="Density surface", coex="Lee’s L", between="Wilcoxon test", bulk="Pseudobulk, as in edgeR and limma", shares="As in propeller", map="Principal components of samples", sets="Camera, Hallmark sets")
def readme():
    """The tables of the README come from the same lists as the rest of the guide."""
    row = lambda *c: "| " + " | ".join(c) + " |"; fun = []
    for t in ("Cells", "Names", "Tissue", "Differences"):
        ks = [k for k in F if CARD[k]["section"] == t]; pics = {"Cells": ("f-cells-1", "f-qc-1"), "Names": ("f-markers-1", "f-name-1"), "Tissue": ("f-hot-p2", "f-domains-1"), "Differences": ("two-groups-1", "samples-1")}[t]
        fun += [f"### {t}", "\n".join([row("Analysis", "Question", "Method"), "|---|---|---|", *(row(f"[{CARD[k]['title']}](f-{k}.md)", F[k]["ask"], BY[k]) for k in ks)]), "\n".join(f"![{CARD[x.split('-')[1]]['title'] if x[:2] == 'f-' else {'two-groups-1': 'Compare two groups', 'samples-1': 'Compare samples'}[x]}](img/{x}.webp)" for x in pics)]
    ex = re.findall(r"\{ id: '\w+', title: '([^']+)', tech: '([^']+)', size: '([^']+)'", (WEB / "app" / "content.js").read_text())
    return dict(count=str(len(F)), functions="\n\n".join(fun), uses="\n".join(f"- [{p['title']}]({p['id']}.md): {p['text']}" for _, g in GROUPS for p in g if p.get("example")), examples="\n".join([row("Data", "Technology", "Size"), "|---|---|---|", *(row(*e) for e in ex)]))
names["readme"] = readme()

for k, f in F.items(): (OUT / f"f-{k}.md").write_text(function(k, f))
for page in pages:
    f = HERE / f"{page['id']}.md"
    if not f.exists(): print("no text yet:", page["id"]); continue
    (OUT / f.name).write_text(re.sub(r"\{\{(\w+)\}\}", lambda m: names[page["id"]][m[1]], f.read_text()))
top = (OUT / "readme.md").read_text().replace("# README", "# Lumen", 1)
(HERE.parents[1] / "README.md").write_text(re.sub(r"\]\((img/[\w.-]+|[\w-]+\.md)\)", r"](lumen/web/guide/\1)", top))  # the same page for GitHub
(OUT / "pages.json").write_text(json.dumps({f.stem: f.read_text() for f in sorted(OUT.glob("*.md"))}, ensure_ascii=False))
titles = dict(re.findall(r"\{ id: '(\w+)', title: '([^']+)'", (WEB / "app" / "content.js").read_text()))
entry = lambda p: {**{k: p[k] for k in ("id", "title", "text", "example", "steps") if k in p}, **({"dataset": titles[p["example"]], "cover": f"{p['id']}-{min(p['shots'])}.webp"} if p.get("example") else {}), **({"cover": p["cover"]} if "cover" in p else {})}
def fun(k):
    f = F[k]; has = f["shots"] or "pair" in f or "draw" in f; cover = ("1" if f["shots"] else "p2" if "pair" in f else "idea") if has else "0"
    return dict(id=f"f-{k}", title=CARD[k]["title"], text=f["ask"], cover=f"f-{k}-{cover}.webp", **(dict(example=f["play"][0], steps=f["play"][1], dataset=titles[f["play"][0]]) if f["play"][1] else {}))


(OUT / "guide.json").write_text(json.dumps({"text": "Each page answers one question, shows a worked example with real data, and can replay it on your device.", "groups": [{"title": t, "pages": [entry(p) for p in g]} for t, g in GROUPS],
  "functions": [{"title": t, "pages": [fun(k) for k in F if CARD[k]["section"] == t]} for t in ("Cells", "Names", "Tissue", "Differences")]}, ensure_ascii=False))

# The list of program files for work without a network.
W = WEB
f=sorted(str(p.relative_to(W)) for d in ('app', 'assets', 'vendor') for p in (W / d).rglob('*') if p.is_file())+sorted(f'data/{p.name}' for p in (W / 'data').glob('*.json'))+['guide/guide.json','guide/pages.json']+['index.html','lumen.wasm','kernels.json']
(W/'sw.js').write_text('''// Keeps a copy of the program, never of data, so that Lumen opens and works without a network.
// Written by docs/guide/build.py: the list holds every file of the program. Examples are left out because of their size.
const FILES = %s;
const KEEP = 'lumen-program', own = new Set(['./', ...FILES].map((f) => new URL(f, self.registration.scope).href));
self.addEventListener('install', (e) => e.waitUntil(caches.open(KEEP).then((c) => c.addAll(['./', ...FILES])).then(() => self.skipWaiting())));
self.addEventListener('activate', (e) => e.waitUntil(self.clients.claim()));
// The network comes first, so a new version is used at once. The copy answers only when the network does not.
self.addEventListener('fetch', (e) => {
  const key = e.request.url.split(/[?#]/)[0];
  if (e.request.method !== 'GET' || !own.has(key)) return;
  e.respondWith(fetch(e.request).then((r) => { if (r.ok) { const copy = r.clone(); e.waitUntil(caches.open(KEEP).then((c) => c.put(key, copy))); } return r; }, async () => (await caches.match(key)) || Response.error()));
});
''' % json.dumps(f,indent=0).replace('"',"'"))
