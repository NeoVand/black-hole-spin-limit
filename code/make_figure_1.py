"""Figure 1 of the Letter: spin and asymmetry against charge, for three values of the cosmological constant.

    python make_figure_1.py
"""
import math
import pathlib

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

HERE = pathlib.Path(__file__).resolve().parent
import style as mf  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

mf.setup_fonts()


def black_holes(b, n, rng):
    """Exact Kerr-Newman-(anti-)de Sitter horizons with Lambda R^2 = b and temperature not negative: charge and spin."""
    out = []
    while len(out) < n:
        a, e, r = rng.uniform(0, 1.7), rng.uniform(0, 2.2), 1.0
        L = b / (r * r + a * a - b * a * a / 3)
        Xi = 1 + L * a * a / 3
        m = ((r * r + a * a) * (1 - L * r * r / 3) + e * e) / (2 * r)
        slope = 2 * r * (1 - L * r * r / 3) - (r * r + a * a) * 2 * L * r / 3 - 2 * m
        R2 = (r * r + a * a) / Xi
        c, j = (e / Xi) ** 2 / R2, 2 * a * m / Xi**2 / R2
        if Xi > 0 and slope >= 0:
            assert j * j + (c + b / 3) ** 2 <= (1 - 2 * b / 3) ** 2 + 1e-12
            out.append((c, j))
    return np.array(out)


def pulled(be, al):
    """Appendix C: Lambda R^2, charge, spin and asymmetry of the horizon with mu = be + i al."""
    g = be + 1j * al
    G, dG = lambda x: (g / (1 + g * x)).real, lambda x: -(g * g / (1 + g * x) ** 2).real
    m2, src = lambda x: abs(g / (1 + g * x)) ** 2, lambda x: abs(1 - g * g) ** 2 / abs(1 - g * x) ** 4
    end = lambda b, c, y: solve_ivp(lambda x, y: [y[1], -2 * (b + c * src(x) + y[1] * G(x) + y[0] * (dG(x) + m2(x)))], (1, -1), y, rtol=1e-10, atol=1e-12).y[:, -1]
    h, B, C = end(0, 0, [0, -2]), end(1, 0, [0, 0]), end(0, 1, [0, 0])
    b, c = np.linalg.solve(np.array([B, C]).T, [-h[0], 2 - h[1]])
    N = 1 - b / 3 + c
    return b, c, al * N, be * N / 4


rng = np.random.default_rng(8)
fig = plt.figure(figsize=(3.4, 2.75))
ax = fig.add_axes([0.125, 0.15, 0.855, 0.83])
styles = {-3: (mf.ACCENT, "-", 1.5), -1.5: (mf.ACCENT2, (0, (6, 1.6)), 1.3), 0: (mf.INK, "-", 1.1)}
for b, (col, ls, lw) in styles.items():
    c = np.linspace(0, 1 - b, 800)
    ax.plot(c, np.sqrt(np.clip((1 - b - c) * (1 - b / 3 + c), 0, None)), color=col, ls=ls, lw=lw, zorder=4)
d = black_holes(-3, 260, rng)
ax.scatter(d[:, 0], d[:, 1], s=2.4, color=mf.DIM, lw=0, alpha=0.6, zorder=2)
for b, (col, _, _) in styles.items():
    for be in (0.1, 0.25, 0.4, 0.55) if b else (0.15, 0.3, 0.45):
        try:
            al = brentq(lambda s: pulled(be, s)[0] - b, 0.05, 1.05)
        except ValueError:
            continue
        _, c, j, p = pulled(be, al)
        y = math.hypot(j, 4 * p)
        assert abs(y * y - (1 - b - c) * (1 - b / 3 + c)) < 1e-7 and c > 0
        print("Lambda R^2 = %5.2f  charge %.4f  spin %.4f  asymmetry %.4f" % (b, c, j, p))
        ax.plot(c, y, "o", ms=4, mfc=mf.PAGE, mec=col, mew=1.0, zorder=6)
for b, x, y, s in ((-3, 2.72, 2.72, r"$\Lambda R^2=-3$"), (-1.5, 2.48, 0.88, r"$-1.5$"), (0, 0.70, 0.83, r"$0$")):
    ax.text(x, y, s, color=styles[b][0], fontsize=7.5, ha="left", va="bottom")
ax.set(xlim=(0, 4.15), ylim=(0, 3.3), xlabel=r"charge, $4\pi\mathcal{Q}^2/A$", ylabel=r"spin and asymmetry, $[(8\pi J/A)^2+(4\mathcal{P})^2]^{1/2}$")
ax.set_aspect("equal")
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
fig.savefig(HERE.parent / "paper" / "figure_1.pdf")
