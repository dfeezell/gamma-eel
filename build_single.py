"""Write the whole tool as one HTML file that opens with a double click: python build_single.py [output.html]

The Python engine, the examples, the scripts and the style sheet are placed inside the page. Plotly, Pyodide and numpy still
load from cdn.jsdelivr.net, so the first start needs an internet connection.
"""
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent


def build():
    html = (ROOT / "index.html").read_text("utf-8")
    files = {str(p.relative_to(ROOT).as_posix()): p.read_text("utf-8")
             for d, pat in (("eel_sim", "*.py"), ("examples", "*.json")) for p in sorted((ROOT / d).glob(pat))}
    data = json.dumps(files, ensure_ascii=False).replace("</", "<\\/")
    html = re.sub(r'<link rel="stylesheet" href="web/app.css">', lambda m: "<style>\n" + (ROOT / "web/app.css").read_text("utf-8") + "</style>", html)
    html = html.replace('<script src="web/app.js">', f"<script>window.EEL_FILES = {data};</script>\n<script src=\"web/app.js\">", 1)
    return re.sub(r'<script src="(web/[^"]+)"></script>',
                  lambda m: "<script>\n" + (ROOT / m[1]).read_text("utf-8").replace("</script", "<\\/script") + "</script>", html)


if __name__ == "__main__":
    out = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "GAMMA-EEL.html")
    out.write_text(build(), "utf-8")
    print(f"{out} ({out.stat().st_size / 1e3:.0f} kB)")
