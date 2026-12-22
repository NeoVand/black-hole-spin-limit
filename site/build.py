"""Puts the formulas (math/*.svg) into index.src.html and writes index.html."""
import pathlib
import re

DEPTH = {"P": .001, "Q": 1.2, "lam": .001, "ratio": 3.0, "defs": 3.0}      # how far a formula in a line of text hangs below the line, in points
here = pathlib.Path(__file__).resolve().parent


def formula(m):
    name = m[1]
    s = (here / "math" / (name + ".svg")).read_text().strip()
    s = re.sub(r"(id='|xlink:href='#|href='#)", lambda k: k[1] + name + "-", s)
    w, h = re.search(r"width='([\d.]+)pt' height='([\d.]+)pt'", s).groups()
    style = "height:%.3fem" % (float(h) / 10.6)
    log = DEPTH.get(name)
    if log:
        style += ";width:%.3fem;vertical-align:-%.3fem" % (float(w) / 10.6, log / 10.6)
    return re.sub(r"width='[\d.]+pt' height='[\d.]+pt'", "aria-hidden='true' style='%s'" % style, s, count=1)


html = (here / "index.src.html").read_text()
(here / "index.html").write_text(re.sub(r"\{\{([\w-]+)\}\}", formula, html))
