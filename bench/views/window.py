"""window.py OUT: the whole app at three times screen resolution, lymph node, with a lasso around a T-cell zone and its genes."""
import sys; OUT = sys.argv[1]; sys.argv = ["views.py", OUT]
from views import *
with sync_playwright() as p:
    b = p.chromium.launch(executable_path=os.environ.get("CHROMIUM"), args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"]); g = b.new_page(viewport={"width": 1400, "height": 900}, device_scale_factor=3); g.set_default_timeout(60000); g.on("pageerror", lambda e: print("ERR", str(e)[:300]))
    g.add_init_script("window.lumenSharpness = 3"); g.goto(f"http://127.0.0.1:{srv.server_address[1]}/index.html?draw=webgl"); g.wait_for_function("window.lumen"); g.click("text=I understand"); g.evaluate("lumen.open('lymph')"); step(g, "cells", {})
    g.evaluate("lumen.setColor({kind:'set',name:'Cluster'})"); g.wait_for_timeout(1500)
    # The T-cell zone: the spot whose surroundings of 350 µm hold most CCL19 and CCL21. Then a real lasso around it.
    at = g.evaluate("""async () => { const a = await lumen.call('column', { gene: 'CCL19' }), c = await lumen.call('column', { gene: 'CCL21' }), [x, y] = lumen.S.data.pos; let best = 0, s = -1;
      for (let i = 0; i < x.length; i++) { let t = 0, n = 0; for (let j = 0; j < x.length; j++) if (Math.hypot(x[i] - x[j], y[i] - y[j]) < 350) { t += a[j] + c[j]; n++; } if (n > 35 && t / n > s) { s = t / n; best = i; } }
      const v = lumen.S.views.find((q) => q.spec.type === 'tissue').view, r = v.canvas.getBoundingClientRect(), k = v.cam().scale(v.w, v.h), cam = v.cam(); return [r.x + v.w / 2 + (x[best] - cam.x) * k, r.y + v.h / 2 + (y[best] - cam.y) * k, 600 * k, x[best], y[best]]; }""")
    print("center", at); g.locator('.view:has(canvas) button[data-mode="lasso"]').first.click()
    import math
    pts = [(at[0] + at[2] * math.cos(t / 24 * 2 * math.pi), at[1] + at[2] * math.sin(t / 24 * 2 * math.pi)) for t in range(25)]
    g.mouse.move(*pts[0]); g.mouse.down(); [g.mouse.move(*q) for q in pts[1:]]; g.mouse.up(); g.wait_for_timeout(500); print("selected", g.evaluate("lumen.S.selected"))
    g.click("text=Compare with the rest"); g.wait_for_function("!document.body.classList.contains('busy')"); g.wait_for_timeout(2500); print(g.evaluate("[lumen.S.selected, lumen.S.views.map((v) => v.spec.type + ':' + (v.spec.name || ''))]"))
    print(g.evaluate("Object.values(lumen.S.tables).at(-1).rows.slice(0, 12).map((r) => r[0]).join(' ')"))
    # Four views that answer one question: where, in which groups, and with which genes.
    g.evaluate("""() => { const T = lumen.S.tables, name = Object.keys(T).at(-1), layout = { version: 1, color: { kind: 'set', name: 'Cluster' }, group: 'Cluster', views: LAYOUT };
      return lumen.openFiles([new File([JSON.stringify(layout)], 'layout.json')]); }""".replace("LAYOUT", "[{type:'tissue',w:5,h:7},{type:'embedding',basis:'UMAP',w:4,h:7},{type:'groups',w:3,h:7},{type:'table',name,w:6,h:5},{type:'volcano',name,w:6,h:5}]")); g.wait_for_timeout(2500)
    print(g.evaluate("[lumen.S.selected, lumen.S.views.map((v) => v.spec)]"))
    g.evaluate("document.querySelector('.status')?.remove()"); g.mouse.move(5, 5); g.wait_for_timeout(400); g.screenshot(path=f"{OUT}/window.png"); b.close()
