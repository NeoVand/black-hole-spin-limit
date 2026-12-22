"""Puts the formulas (math/*.svg, made by formulas.py) and the icons (icons/*.svg, from Hugeicons) into index.src.html and writes index.html."""
import hashlib
import pathlib
import re

here = pathlib.Path(__file__).resolve().parent
seen = {}
POINTS = 10.6           # so many points of the typesetting are one em of the page; the letters of the text and of the formulas then have the same height


def formula(name):
    s = (here / "math" / (name + ".svg")).read_text().strip()
    seen[name] = seen.get(name, 0) + 1         # every copy gets its own ids
    s = re.sub(r"(id='|xlink:href='#)", lambda k: "%s%s%d-" % (k[1], name, seen[name]), s)
    s = re.sub(r"<use ([^>]*)xlink:href=", r"<use \1href=", s).replace(" xmlns:xlink='http://www.w3.org/1999/xlink'", "").replace(" version='1.1' xmlns='http://www.w3.org/2000/svg'", "")
    depth, w, h = (float(x) / POINTS for x in re.search(r"data-depth='([\d.]+)' width='([\d.]+)pt' height='([\d.]+)pt'", s).groups())
    s = re.sub(r"(\d\.\d{3})\d+", r"\1", s)
    return re.sub(r"<svg data-depth='[\d.]+' width='[\d.]+pt' height='[\d.]+pt'", "<svg class='tex' aria-hidden='true' style='width:%.3fem;height:%.3fem;vertical-align:%.3fem'" % (w, h, -depth), s, count=1)


def icon(name):
    s = (here / "icons" / (name + ".svg")).read_text()
    return s[s.index("<svg"):].strip().replace('xmlns="http://www.w3.org/2000/svg"', 'class="icon" aria-hidden="true"')


html = (here / "index.src.html").read_text()
html = re.sub(r"\{\{icon:([\w-]+)\}\}", lambda m: icon(m[1]), html)
html = re.sub(r"\{\{([\w-]+)\}\}", lambda m: formula(m[1]), html)
for name in ("style.css", "main.js"):       # a changed file gets a new address, so that no browser mixes old and new
    html = html.replace('"%s"' % name, '"%s?%s"' % (name, hashlib.sha256((here / name).read_bytes()).hexdigest()[:8]))
(here / "index.html").write_text(html)
