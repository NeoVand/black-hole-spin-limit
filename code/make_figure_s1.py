"""Figure S1 of the Supplemental Material: the equality surfaces for Lambda = 0 and the potential of a horizon without charge and spin.

    python make_figure_s1.py
"""
import math
import pathlib

import numpy as np
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
import style as mf  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

mf.setup_fonts()
kap = brentq(lambda k: 2 * k * ((1 + k * k) * math.atan(1 / k) - k) - 1, 0.1, 5, xtol=1e-15)
fig = plt.figure(figsize=(7.0, 3.0))

ax = fig.add_axes([0.065, 0.16, 0.385, 0.80])
t = np.linspace(0, 2 * np.pi, 600)
ax.fill(np.cos(t), np.sin(t), color="#ece9e4", lw=0, zorder=0)
ax.plot([-1, 1], [0, 0], color=mf.INK, lw=1.6, zorder=3)
ax.plot(np.cos(t) / math.sqrt(1 + kap**2), np.sin(t), color=mf.ACCENT, lw=1.6, zorder=4)
ax.plot([0, 0], [-1, 1], "o", ms=5, mfc=mf.PAGE, mec=mf.ACCENT, mew=1.2, zorder=5)
ax.text(0, 0.07, r"extreme Kerr-Newman", color=mf.INK, fontsize=8, ha="center", va="bottom", zorder=6)
ax.text(0, 0.62, r"$\mathcal{Q}^2=2\kappa_*|J|$", color=mf.ACCENT, fontsize=8, ha="center", va="center", zorder=6)
ax.set(xlim=(-1.12, 1.12), ylim=(-1.12, 1.12), xlabel=r"spin, $8\pi J/A$", ylabel=r"polar asymmetry, $4\mathcal{P}$")
ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_yticks([-1, -0.5, 0, 0.5, 1])
ax.set_aspect("equal")

ax = fig.add_axes([0.56, 0.16, 0.42, 0.80])
u = 0.6
b0 = 1.5 * (1 - u * u) / (3 + u * u)
x = -np.cos(np.linspace(0, np.pi, 40001))
m = np.sqrt(b0 + b0 * (1 - u * u) ** 2 / (1 - u * x) ** 4)
s = np.concatenate([[0], np.cumsum((m[1:] + m[:-1]) / 2 * np.diff(x))])
v = np.linspace(0, 2 * np.pi, 200001)
dv = np.sqrt(np.cos(v) ** 2 + 4 * np.cos(2 * v) ** 2)
arc = np.concatenate([[0], np.cumsum((dv[1:] + dv[:-1]) / 2 * np.diff(v))])
sc = s[-1] / arc[-1]
curve = lambda X: (lambda w: (sc * np.sin(w), sc * np.sin(2 * w)))(np.interp(np.interp(X, x, s) / sc, arc, v))
ax.plot(*curve(x), color=mf.ACCENT2, lw=1.5, zorder=3)
marks = np.arange(-0.8, 0.81, 0.2)
ax.plot(*curve(marks), "o", ms=3.6, mfc=mf.PAGE, mec=mf.ACCENT2, mew=1.0, zorder=4)
off = {-0.8: (4, 5), -0.4: (5, -9), 0.0: (6, 4), 0.4: (-6, -11), 0.6: (-8, 4), 0.8: (4, 5)}
for X, (dx, dy) in off.items():
    ax.annotate(("$%.1f$" % X), xy=curve(X), xytext=(dx, dy), textcoords="offset points", fontsize=7.5, color=mf.DIM, ha="left" if dx > 0 else "right", va="center")
ax.plot([0], [0], "o", ms=4.5, color=mf.INK, zorder=5)
ax.annotate(r"both poles, $x=\pm1$", xy=(0, 0.006), xytext=(0, 0.205), fontsize=8, color=mf.INK, ha="center", va="center", arrowprops=dict(arrowstyle="-", lw=0.6, color=mf.INK, shrinkA=2, shrinkB=2))
ax.set_ylim(-0.2, 0.225)
ax.set(xlabel=r"$\mathrm{Re}\,z$", ylabel=r"$\mathrm{Im}\,z$")
ax.set_aspect("equal")
ax.margins(0.1)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.savefig(HERE.parent / "paper" / "figure_s1.pdf")
print("kappa* = %.15f" % kap)
