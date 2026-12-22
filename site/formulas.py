"""Typesets the formulas of the page (math/*.svg) with LaTeX and dvisvgm. Every symbol carries its name as a class, and style.css gives it its color."""
import pathlib
import re
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor

OUT = pathlib.Path(__file__).resolve().parent / "math"
MARK = {"J": "010101", "P": "020202", "Q": "030303", "L": "040404", "A": "050505"}     # stand-in colors, replaced by the class names below
FORMULAS = {
    "J": r"\J", "P": r"\P", "Q": r"\Q", "L": r"\L", "A": r"\A",
    "limit-1": r"\displaystyle\Bigl(\frac{8\pi\J}{\A}\Bigr)^{\!2}+(4\P)^2",
    "limit-2": r"\displaystyle{}+\Bigl(\frac{4\pi\Q^2}{\A}+\frac{\L\A}{12\pi}\Bigr)^{\!2}",
    "limit-3": r"\displaystyle{}\le\,\Bigl(1-\frac{\L\A}{6\pi}\Bigr)^{\!2}",
    "alpha": r"\langle|\boldsymbol\alpha|^2\rangle=1-\b-\c",
    "beta": r"\langle|\boldsymbol\beta|^2\rangle=1-\tfrac13\b+\c",
    "product": r"\langle\bar{\boldsymbol\alpha}\cdot\boldsymbol\beta\rangle=4\P-i\j",
    "is-b": r"\b=\L\A/4\pi", "is-c": r"\c=4\pi\Q^2\!/\A", "is-j": r"\j=8\pi\J/\A",
    "share": r"1-(8\pi\J/\A)^2",
    "ratio": r"\Q^2\!/2|\J|",
}
PREAMBLE = r"""\documentclass[12pt]{article}\usepackage[T1]{fontenc}\usepackage{lmodern,amsmath,amssymb,xcolor}\pagestyle{empty}
\newcommand{\ink}[2]{{\color[HTML]{#1}#2}}
""" + "".join(r"\%s{\%s}{\ink{%s}{%s}}" % (how, name, MARK[mark], tex) + "\n" for how, name, mark, tex in [
    ("newcommand", "J", "J", "J"), ("renewcommand", "P", "P", r"\mathcal P"), ("newcommand", "Q", "Q", r"\mathcal Q"),
    ("renewcommand", "L", "L", r"\Lambda"), ("newcommand", "A", "A", "A"),
    ("renewcommand", "b", "L", "b"), ("renewcommand", "c", "Q", "c"), ("renewcommand", "j", "J", "j")])


def draw(item):
    name, tex = item
    with tempfile.TemporaryDirectory() as d:
        d = pathlib.Path(d)
        (d / "f.tex").write_text(PREAMBLE + r"\begin{document}\setbox0\hbox{$" + tex + r"$}\typeout{DEPTH \the\dp0}\copy0\end{document}")
        subprocess.run(["latex", "-interaction=nonstopmode", "-halt-on-error", "f.tex"], cwd=d, check=True, capture_output=True)
        subprocess.run(["dvisvgm", "--no-fonts", "--no-styles", "--exact-bbox", "--currentcolor", "-o", "f.svg", "f.dvi"], cwd=d, check=True, capture_output=True)
        depth = re.search(r"DEPTH ([\d.]+)pt", (d / "f.log").read_text(errors="replace"))[1]
        s = (d / "f.svg").read_text()
    s = s[s.index("<svg"):]
    for cls, mark in MARK.items():
        s = re.sub(r"(fill|stroke)='#%s'" % mark, "class='%s'" % cls, s)
    assert "'#0" not in s, name
    (OUT / (name + ".svg")).write_text(s.replace("<svg ", "<svg data-depth='%s' " % depth, 1))
    return name


if __name__ == "__main__":
    for old in OUT.glob("*.svg"):
        old.unlink()
    with ThreadPoolExecutor(6) as pool:
        print("typeset:", ", ".join(pool.map(draw, FORMULAS.items())))
