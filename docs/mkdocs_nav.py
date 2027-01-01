"""Write mkdocs.yml from the page list of the in-app guide, so that Read the Docs and the app show the same text.

    python docs/mkdocs_nav.py
"""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
g = json.loads((ROOT / "lumen/web/guide/guide.json").read_text())
line = lambda p: f"    - {json.dumps(p['title'], ensure_ascii=False)}: {p['id']}.md"
nav = []
for group in g["groups"] + [dict(x, title=f"Functions: {x['title'].lower()}") for x in g["functions"]]:
    pages = [p for p in group["pages"] if p["id"] != "readme"]
    nav.append(f"  - {json.dumps(group['title'])}:\n" + "\n".join(line(p) for p in pages))
(ROOT / "mkdocs.yml").write_text(f"""# Written by docs/mkdocs_nav.py
site_name: Lumen
site_description: Spatial omics analysis in the browser and in Python. Research use only, not for clinical use.
docs_dir: lumen/web/guide
exclude_docs: |
  *.json
theme:
  name: material
  font: false
  palette:
    - scheme: default
      primary: teal
      accent: teal
markdown_extensions: [attr_list, tables, md_in_html]
copyright: Research use only. Not for clinical use.
nav:
  - README: readme.md
""" + "\n".join(nav) + "\n")
