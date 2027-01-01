"""views.py OUT [name …]: the app's own exports for the paper, as SVG with real text and PNG at 600 dpi.
Every picture comes from the export function that users have (app/figure.js), on the data that ship with Lumen."""
import functools, http.server, json, os, pathlib, sys, threading, time, base64
from playwright.sync_api import sync_playwright
ROOT = pathlib.Path(__file__).resolve().parents[2]; WEB = ROOT / "lumen" / "web"; OUT = pathlib.Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True); WANT = sys.argv[2:]
class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass
srv = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(WEB))); threading.Thread(target=srv.serve_forever, daemon=True).start()
run = lambda *s: ["run", *s]
# name: example, steps, then one or more pictures (file, view type, setup in the page, width in mm)
CAM = "(v, x, y, um) => { const c = v.cam(); c.x = x; c.y = y; c.k = 1; c.k = v.w / um / c.scale(v.w, v.h); }"
LYMPH = [("cells", {}), ("graph", {}), ("near", {})]
# The densest place: the cell with most cells of a group within 150 µm.
# Two cell groups in color, the rest in gray.
PICK = "((set, names) => { const s = lumen.S.data.sets[set], on = new Set(names.map((n) => s.labels.indexOf(n))); lumen.setColor({kind:'set',name:set}); lumen.select(Uint8Array.from(s.codes, (c) => +on.has(c))); })"
TURN = "(() => { const v = lumen.S.views.find((x) => x.spec.type === 'tissue3d').view, c = v.cam(); c.yaw = 0.5; c.pitch = 0.85; v.draw(); })()"
# A window of 500 µm with clear structure: among full windows on a 250 µm grid with three or more groups above 15%, the one whose squares of 40 µm are purest.
ZOOM = """(() => { const v = lumen.S.views.find((x) => x.spec.type === 'tissue').view, [x, y] = lumen.S.data.pos, k = lumen.S.data.sets['10x cluster'], w = new Map(), f = (c) => Math.floor(c / 40);
  for (let i = 0; i < x.length; i++) for (const a of [0, 1]) for (const b of [0, 1]) { const q = (Math.floor(x[i] / 250) - a) + ',' + (Math.floor(y[i] / 250) - b), m = w.get(q) || w.set(q, { n: 0, c: new Map(), s: new Map() }).get(q); m.n++; m.c.set(k.codes[i], (m.c.get(k.codes[i]) || 0) + 1); const t = f(x[i]) * 1e4 + f(y[i]), o = m.s.get(t) || m.s.set(t, new Map()).get(t); o.set(k.codes[i], (o.get(k.codes[i]) || 0) + 1); }
  for (const m of w.values()) { let p = 0; for (const o of m.s.values()) p += Math.max(...o.values()); m.p = p / m.n; m.k = [...m.c.values()].filter((c) => c > m.n * 0.15).length; }
  const best = [...w].map(([q, m]) => [q, m.n > 2400 && m.k > 2 ? m.p : 0]).sort((a, b) => b[1] - a[1])[0], [a, b] = best[0].split(',').map(Number), c = v.cam();
  [c.x, c.y] = window.center || [(a + 1) * 250, (b + 1) * 250]; c.k = 1; c.k = Math.min(v.w, v.h) / 500 / c.scale(v.w, v.h); v.spec.size = 1; v.spec.tiles = false; v.spec.points = 0.75; v.spec.image = 1; v.draw(); window.zoomed = [c.x, c.y, best[1]]; console.log('center', c.x, c.y, best[1]); })()"""
# The section of one age with the most cells in white matter, in a frame of 5.2 mm.
SECTION = """((age) => { lumen.setColor({kind:'gene',name:'C4b'}); const [x, y] = lumen.S.data.pos, D = lumen.S.data.sets, w = D['White or gray matter'].labels.indexOf('White matter'), a = D.Age.labels.indexOf(age), K = D.Section, n = K.labels.map(() => 0);
  for (let i = 0; i < x.length; i++) if (D.Age.codes[i] === a && D['White or gray matter'].codes[i] === w) n[K.codes[i]]++;
  const k = n.indexOf(Math.max(...n)); let l = [1e9, 1e9], h = [-1e9, -1e9];
  for (let i = 0; i < x.length; i++) if (K.codes[i] === k) { l = [Math.min(l[0], x[i]), Math.min(l[1], y[i])]; h = [Math.max(h[0], x[i]), Math.max(h[1], y[i])]; }
  const v = lumen.S.views[0].view, c = v.cam(); c.x = (l[0] + h[0]) / 2; c.y = (l[1] + h[1]) / 2; c.k = 1; c.k = Math.min(v.w, v.h) / 5200 / c.scale(v.w, v.h); v.spec.size = 1.4; v.draw(); console.log(age, K.labels[k], n[k] + ' cells in white matter'); })"""
WHOLE = "(() => { const v = lumen.S.views[0].view; v.cam().fit(v.lo, v.hi); v.spec.size = 1; v.draw(); })()"
JOBS = {
 "lymph": ("lymph", LYMPH, [
   ("lymph-clusters", "tissue", "lumen.setColor({kind:'set',name:'Cluster'})", 85),
   ("lymph-cxcl13", "tissue", "lumen.setColor({kind:'gene',name:'CXCL13'})", 85),
   ("lymph-neighborhoods", "matrix", "1", 85),
   ("lymph-cxcl13-hotspots", "tissue", "lumen.setColor({kind:'gene',name:'CXCL13'}), lumen.run('hot')", 85),
   ("lymph-ccl19-hotspots", "tissue", "lumen.setColor({kind:'gene',name:'CCL19'}), lumen.run('hot')", 85),
   ("lymph-markers", "dots", "lumen.setColor({kind:'set',name:'Cluster'}), lumen.run('markers')", 174)]),
 "merfish": ("merfish", [], [("merfish-3d", "tissue3d", PICK + "('Cell class', ['Ependymal', 'OD Mature 2']), " + TURN, 85)]),
 "brains": ("alzheimer", [("bulk", {}), ("shares", {}), ("map", {})], [
   ("brains-tissue", "tissue", "lumen.setColor({kind:'set',name:'Cluster'})", 174), ("brains-shares", "samples", "1", 174), ("brains-expression", "volcano", "1", 85), ("brains-map", "samplemap", "1", 85)]),
 "ageing": ("ageing", [], [("ageing-c4b-4-weeks", "tissue", SECTION + "('4 weeks')", 85), ("ageing-c4b-90-weeks", "tissue", SECTION + "('90 weeks')", 85), ("ageing-c4b-all", "tissue", WHOLE, 174),
   ("ageing-c4b-mice", "samples", "lumen.setColor({kind:'gene',name:'C4b'})", 174), ("ageing-difference", "volcano", "lumen.run('inter')", 85)]),
 "intestine": ("intestine", [], [("intestine-clusters", "tissue", "lumen.setColor({kind:'set',name:'10x cluster'})", 85), ("intestine-zoom", "tissue", "(window.center = [2500, 4500]), " + ZOOM, 85)]),
 "colon": ("colon", [], [("colon-clusters", "tissue", "lumen.setColor({kind:'set',name:'10x cluster'})", 85), ("colon-zoom", "tissue", ZOOM, 85)]),
}
JS = """async ([type, width, dpi]) => {
  const { toFigure, toPng } = await import('./app/figure.js'), v = lumen.S.views.find((x) => x.spec.type === type)?.view; if (!v) throw Error('no view ' + type);
  const svg = await toFigure(v, width, dpi), text = new XMLSerializer().serializeToString(svg), png = await toPng(svg, dpi), b = new Uint8Array(await png.arrayBuffer());
  let s = ''; for (let i = 0; i < b.length; i += 32768) s += String.fromCharCode(...b.subarray(i, i + 32768)); return [text, btoa(s)]; }"""
def main():
    with sync_playwright() as p:
        b = p.chromium.launch(executable_path=os.environ.get("CHROMIUM"), args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
        for name, (ex, steps, shots) in JOBS.items():
            if WANT and name not in WANT: continue
            g = b.new_page(viewport={"width": 1400, "height": 900}); g.set_default_timeout(100000); g.on("pageerror", lambda e: print("  ERR", str(e)[:300]))
            g.goto(f"http://127.0.0.1:{srv.server_address[1]}/index.html?draw=webgl"); g.wait_for_function("window.lumen"); g.click("text=I understand"); t = time.time()
            g.on("console", lambda m: print("  ", m.text) if m.type == "log" else None)
            if (WEB / "data" / f"{ex}.bin").exists(): g.evaluate("(e) => lumen.open(e)", ex)
            else: g.set_input_files("header input[type=file]", str(ROOT / "examples" / f"{ex}.lum")); g.wait_for_function("lumen.S.data", timeout=100000); g.wait_for_timeout(1500)
            for s, f in steps: step(g, s, f)
            for file, kind, js, mm in shots:
                g.evaluate(f"async () => {{ await ({js}); }}"); g.wait_for_timeout(1200)
                svg, png = g.evaluate(JS, [kind, mm, 600]); (OUT / f"{file}.svg").write_text(svg); (OUT / f"{file}.png").write_bytes(base64.b64decode(png))
            print(name, round(time.time() - t, 1), "s", [s[0] for s in shots]); g.close()
        b.close()
def step(g, s, f):
    """Run a step as a user does: open its card, fill in the form, press Run."""
    c = g.locator(f'[data-step="{s}"]')
    if not c.evaluate("e => e.open"): c.locator("summary").click()
    for k, v in f.items():
        i = c.locator(f'[name="{k}"]'); i.select_option(label=v) if i.evaluate("e => e.tagName") == "SELECT" else i.fill(str(v))
    c.locator("button.main").click(); g.wait_for_function("!document.body.classList.contains('busy')"); print("  ", s, " ".join(c.locator(".out").inner_text().split())[:120])
if __name__ == "__main__": main()
