"""Time Blood and C as WebAssembly and plain JavaScript in one worker of a Chromium page.

    python browser.py DATA OUT.csv [dataset ...]
"""
import csv, json, os, statistics, sys, threading
from functools import partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent
data, out, names = Path(sys.argv[1]).resolve(), Path(sys.argv[2]), sys.argv[3:]
APP = HERE.parents[1] / "lumen/web/app/speed"
place = {"/lumen.wasm": HERE.parents[1] / "lumen/web/lumen.wasm", "/c.wasm": HERE / "build/c.wasm"}


class Handler(SimpleHTTPRequestHandler):
    def translate_path(self, path):
        path = path.split("?")[0]
        return str(place.get(path) or (data / path[6:] if path.startswith("/data/") else (APP if path.endswith('.js') else HERE) / path[1:]))

    def end_headers(self):  # isolation gives timers of 5 microseconds
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Cross-Origin-Embedder-Policy", "require-corp")
        super().end_headers()

    def log_message(self, *a):
        pass


server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
threading.Thread(target=server.serve_forever, daemon=True).start()
rows, agreement, memory = [], [], []
with sync_playwright() as p:
    browser = p.chromium.launch(executable_path=os.environ.get("CHROMIUM"))
    for name in names:
        page = browser.new_page()
        page.set_default_timeout(0)
        page.goto(f"http://127.0.0.1:{server.server_port}/page.html")
        r = page.evaluate("""([name, repeats]) => new Promise((ok, no) => { const w = new Worker('/worker.js', { type: 'module' });
            w.onmessage = (e) => e.data.rows && ok(e.data); w.onerror = (e) => no(Error(e.message)); w.postMessage({ name, repeats, kernels: { Blood: '/lumen.wasm', C: '/c.wasm' } }); })""", [name, 12])
        assert r["isolated"]
        rows += r["rows"]; agreement += r["agreement"]; memory += r["bytes"]
        for task in dict.fromkeys(q[2] for q in r["rows"]):
            print(name, task, {e: round(statistics.median(q[-1] for q in r["rows"] if q[2] == task and q[3] == e), 3)
                               for e in dict.fromkeys(q[3] for q in r["rows"] if q[2] == task)}, flush=True)
        page.close()
    version = browser.version
with out.open("w", newline="") as f:
    w = csv.writer(f)
    w.writerow("dataset points task engine threads repeat loops ms".split())
    w.writerows(rows)
out.with_suffix(".json").write_text(json.dumps(dict(browser="Chromium " + version, agreement=agreement, bytes=memory), indent=1))
print(version, max(a[-1] for a in agreement if "xorshift" not in a[2]), memory)
