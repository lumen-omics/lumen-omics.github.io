"""Write the list of analyses as CSV from docs/guide/steps.json, functions.py and build.py.

    python functions.py OUT.csv
"""
import csv, json, sys
from pathlib import Path

G = Path(__file__).resolve().parents[2] / "docs" / "guide"
sys.path.insert(0, str(G))
from functions import F
src = (G / "build.py").read_text(); i = src.index("BY = dict("); ns = {}; exec(src[i : src.index("def readme")], ns)
S = json.loads((G / "steps.json").read_text())
with open(sys.argv[1], "w", newline="") as f:
    w = csv.writer(f); w.writerow(["group", "function", "question", "method", "settings and defaults", "help page", "sources"])
    for s in S:
        v = "; ".join(f"{d['label']} = {d['value'] if d['value'] not in (None, '') else 'from the data'}" for d in s["params"] if not d["file"])
        w.writerow([s["section"], s["title"], F[s["id"]]["ask"], ns["BY"][s["id"]], v, f"f-{s['id']}", F[s["id"]].get("cite", "")])
