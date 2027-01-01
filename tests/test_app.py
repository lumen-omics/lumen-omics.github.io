"""The web app in a real browser: an example and a user's file, no other address, and work without a network."""
import contextlib, functools, http.server, os, threading
from pathlib import Path

import pytest

pytest.importorskip("playwright")
from playwright.sync_api import sync_playwright

WEB = Path(__file__).resolve().parents[1] / "lumen" / "web"


class Quiet(http.server.SimpleHTTPRequestHandler):
    def log_message(self, *a): pass


@contextlib.contextmanager
def served():
    s = http.server.ThreadingHTTPServer(("127.0.0.1", 0), functools.partial(Quiet, directory=str(WEB)))
    threading.Thread(target=s.serve_forever, daemon=True).start()
    try: yield s, f"http://127.0.0.1:{s.server_port}"
    finally: s.shutdown(); s.server_close()


@pytest.fixture(scope="module")
def page():
    with served() as (_, home), sync_playwright() as p:
        b = p.chromium.launch(executable_path=os.environ.get("CHROMIUM") or None, args=["--use-angle=swiftshader", "--enable-unsafe-swiftshader"])
        g = b.new_page(); g.asked, g.errors = [], []
        g.on("request", lambda r: g.asked.append((r.method, r.url))); g.on("pageerror", lambda e: g.errors.append(str(e)))
        g.goto(f"{home}/index.html?draw=webgl"); g.wait_for_function("window.lumen"); g.home = home
        yield g
        b.close()


def test_notice_comes_first(page):
    assert page.is_visible("#notice") and "Not for clinical use" in page.inner_text("#notice")
    page.click("text=I understand"); assert not page.is_visible("#notice")
    assert "Not for clinical use" in page.inner_text("#limits")


def test_own_file_is_analyzed_on_the_device(page, tmp_path):
    from lumen import simulate
    f = tmp_path / "mine.h5ad"; simulate.tissue(600, 200, types=3, markers=15, spatial_genes=20, seed=2).write_h5ad(f)
    page.set_input_files("input[type=file]", str(f)); page.wait_for_function("window.lumen.S.data?.title === 'mine'", timeout=30000)
    before = len(page.asked)
    for step in ("cells", "graph", "svg"): page.evaluate("(s) => lumen.run(s)", step)
    assert page.evaluate("Object.keys(lumen.S.data.sets)").count("Cluster") == 1
    assert all(u.startswith((page.home, "blob:", "data:")) and m == "GET" for m, u in page.asked), page.asked[before:]


def test_help_pages_open(page):
    for p in ("readme", "privacy", "f-niche", "other-tools"):
        page.evaluate("(p) => { location.hash = `help/${p}`; }", p); page.wait_for_timeout(250)
        assert len(page.inner_text("main")) > 400, p


def test_no_script_errors(page):
    assert page.errors == []
