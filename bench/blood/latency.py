"""Response of the whole app: drawing a selection, comparing it with the rest, and panning.

    python latency.py OUT.json example[=points] ...
"""
import json, os, statistics, sys, threading
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[2] / "lumen/web"


class Quiet(SimpleHTTPRequestHandler):
    def log_message(self, *a):
        pass


server = ThreadingHTTPServer(("127.0.0.1", 0), partial(Quiet, directory=str(WEB)))
threading.Thread(target=server.serve_forever, daemon=True).start()
WATCH = """() => { const c = [...document.querySelectorAll('canvas')].filter(e => e.getBoundingClientRect().width > 200)[0];
  const b = c.getBoundingClientRect(); window.T = { up: [], frames: [] };
  addEventListener('pointerup', (e) => { if (e.target !== c) return; const t = performance.now();
    const settle = () => requestAnimationFrame(() => setTimeout(() => T.up.push(performance.now() - t)));
    settle(); }, true);
  return [b.x, b.y, b.width, b.height]; }"""
PAN = """async ([x, y, w, h]) => { const c = document.elementFromPoint(x + w / 2, y + h / 2), out = [];
  const send = (k, a, b) => c.dispatchEvent(new PointerEvent(k, { pointerId: 1, button: 0, buttons: k === 'pointerup' ? 0 : 1, clientX: a, clientY: b, bubbles: true }));
  send('pointerdown', x + w / 2, y + h / 2); let last = performance.now();
  for (let i = 1; i <= 40; i++) { send('pointermove', x + w / 2 + i * 3, y + h / 2 + i); await new Promise(requestAnimationFrame); const n = performance.now(); out.push(n - last); last = n; }
  send('pointerup', x + w / 2 + 120, y + h / 2 + 40); return out.slice(5); }"""
out = {}
with sync_playwright() as p:
    b = p.chromium.launch(executable_path=os.environ.get("CHROMIUM"), args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
    for name in sys.argv[2:]:
        g = b.new_page(viewport={"width": 1440, "height": 900})
        g.set_default_timeout(60000)
        g.goto(f"http://127.0.0.1:{server.server_port}/index.html?draw=webgl")
        g.wait_for_function("window.lumen")
        g.click("text=I understand")
        g.evaluate(f"lumen.open('{name}')")
        g.wait_for_timeout(1500)
        x, y, w, h = g.evaluate(WATCH)
        frames = g.evaluate(PAN, [x, y, w, h])
        g.locator('[data-mode="lasso"]').first.click()
        import math
        for r in range(10):
            pts = [(x + w / 2 + w * 0.2 * math.cos(t / 20 * 6.283) + r, y + h / 2 + h * 0.2 * math.sin(t / 20 * 6.283)) for t in range(21)]
            g.mouse.move(*pts[0]); g.mouse.down()
            for q in pts[1:]:
                g.mouse.move(*q)
            g.mouse.up()
            g.wait_for_timeout(300)
        up = g.evaluate("T.up")
        chosen = g.inner_text(".chosen").split("\n")[0]
        q95 = lambda v: sorted(v)[int(0.95 * (len(v) - 1) + 0.5)]
        out[name] = dict(selection_ms=up, frame_ms=frames, selected=chosen)
        print(name, chosen, "selection", round(statistics.median(up), 1), round(q95(up), 1), "frame", round(statistics.median(frames), 1), round(q95(frames), 1), flush=True)
        g.close()
    out["browser"] = "Chromium " + b.version + ", 1440 x 900, WebGL 2 drawn by SwiftShader on the processor (no GPU)"
Path(sys.argv[1]).write_text(json.dumps(out, indent=1))
