"""Two examples of Sec. S8.
1. Stability is needed. The horizon of the Schwarzschild black hole in a Bertotti-Robinson magnetic field B (exact solution), y = mB:
   F = (1-x^2)(1+y^2x^2)/(1+y^2),  w = 0,  |z'|^2 = 4x^2 y^2/(1+y^2).  The curvature of the four-dimensional metric is computed to confirm
   that it solves the Einstein-Maxwell equations and that the normal field is the one given here. Then the stability eigenvalue.
2. A horizon with J = 0, charge zero or small, and real mu > 1, on which 1 - mu x vanishes."""
import math
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import brentq

mp.mp.dps = 40


def ricci(y, r0, th0):
    """Ricci tensor R^a_b at one point (m = 1), by differences of the metric in 40 digits."""
    B = mp.mpf(y)

    def g(p):
        r, th = p[1], p[2]
        P, D = 1 + B ** 2 * mp.cos(th) ** 2, (1 - B ** 2) * r ** 2 - 2 * r
        Q, O = (1 + B ** 2 * r ** 2) * D, 1 + B ** 2 * r ** 2 - B ** 2 * D * mp.cos(th) ** 2
        return [-Q / r ** 2 / O, r ** 2 / Q / O, r ** 2 / P / O, P * r ** 2 * mp.sin(th) ** 2 / O]

    e = mp.mpf(10) ** -9
    p0 = [mp.mpf(0), mp.mpf(r0), mp.mpf(th0), mp.mpf(0)]

    def sh(p, i, s):
        q = list(p)
        q[i] += s * e
        return q

    def dg(p, i):
        return [(-c + 8 * b - 8 * a + d) / (12 * e) for a, b, c, d in zip(g(sh(p, i, -1)), g(sh(p, i, 1)), g(sh(p, i, 2)), g(sh(p, i, -2)))]

    def gam(p):
        G, d = g(p), [dg(p, i) if i in (1, 2) else [mp.mpf(0)] * 4 for i in range(4)]
        return [[[((d[c][a] if a == b else 0) + (d[b][a] if a == c else 0) - (d[a][b] if b == c else 0)) / (2 * G[a]) for c in range(4)] for b in range(4)] for a in range(4)]

    G0, g0 = gam(p0), g(p0)
    dG = {}
    for i in (1, 2):
        v = [gam(sh(p0, i, s)) for s in (-2, -1, 1, 2)]
        dG[i] = lambda a, b, c, v=v: (v[0][a][b][c] - 8 * v[1][a][b][c] + 8 * v[2][a][b][c] - v[3][a][b][c]) / (12 * e)
    D = lambda i, a, b, c: dG[i](a, b, c) if i in dG else mp.mpf(0)
    R = lambda b, c: sum(D(a, a, b, c) - D(c, a, b, a) + sum(G0[a][a][k] * G0[k][b][c] - G0[a][c][k] * G0[k][b][a] for k in range(4)) for a in range(4))
    return mp.matrix(4, 4) + mp.matrix([[R(b, c) / g0[b] for c in range(4)] for b in range(4)])


worst = 0
for y, r, th in ((.6, 5., .9), (1.3, -4., 1.1), (2.5, -.7, .5), (.4, 3., 2.)):
    M = ricci(y, r, th)
    S = M * M
    n = sum(S[i, i] for i in range(4)) / 4
    worst = max(worst, abs(sum(M[i, i] for i in range(4))) / mp.sqrt(n), max(abs(S[i, j] - (n if i == j else 0)) for i in range(4) for j in range(4)) / n)
print('Einstein-Maxwell equations (trace and Rainich condition), worst relative error %.0e' % worst)
err = 0
for y in (.5, 1.4, 2.5):
    rh = 2 / (1 - mp.mpf(y) ** 2)
    for x in (.3, .8):
        R2 = 4 / (1 + mp.mpf(y) ** 2) ** 3                 # A/4pi with m = 1
        err = max(err, abs(-ricci(y, rh * (1 + mp.mpf(10) ** -6), mp.acos(x))[1, 1] * R2 - 4 * x * x * y * y / (1 + y * y)))
print('normal field on the horizon against 4x^2y^2/(1+y^2), worst error %.0e' % err)

L = np.polynomial.legendre
gx, gw = L.leggauss(120)
n = 40
V = L.legvander(gx, n - 1)
dV = np.stack([L.legval(gx, L.legder(np.eye(n)[i])) if i else 0 * gx for i in range(n)], 1)
norm = np.sqrt((V * V * gw[:, None]).sum(0))


def lam(y):                                               # lowest eigenvalue of -R^2 Delta + R^2 K - |z'|^2
    F = (1 - gx ** 2) * (1 + y * y * gx ** 2) / (1 + y * y)
    pot = ((1 - y * y) + 2 * y * y * gx ** 2) / (1 + y * y)
    H = dV.T @ (dV * (gw * F)[:, None]) + V.T @ (V * (gw * pot)[:, None])
    return np.linalg.eigvalsh(H / np.outer(norm, norm))[0]


yc = brentq(lam, .5, 3)
print('no rotation: stable for mB < %.4f, where the total strength of the normal field is %.4f; it exceeds the bound 1 for mB > %.4f' % (yc, 4 * yc ** 2 / 3 / (1 + yc ** 2), math.sqrt(3)))
for y in (.5, 1., 1.5, 2., 3.):
    print('  mB=%.1f  lambda R^2 %+.4f  total strength %.4f' % (y, lam(y), 4 * y * y / 3 / (1 + y * y)))

v = np.linspace(0, 2 * math.pi, 400001)
for cut in (0, .02):                                       # the figure eight, traversed for cut < v < 2 pi - cut
    vs = cut - 1 + (2 * math.pi - 2 * cut + 1) * (v / (2 * math.pi))      # the curve is continued before its start
    G, dG = np.sin(vs) + 1j * np.sin(2 * vs), np.cos(vs) + 2j * np.cos(2 * vs)
    ds = np.abs(dG)
    s = np.concatenate([[0], np.cumsum((ds[1:] + ds[:-1]) / 2 * np.diff(vs))])
    s -= np.interp(cut, vs, s)
    k = 2 / s[-1]                                          # length 2
    x = np.linspace(-1, 1, 200001)
    u = x + x * x                                          # runs from 0 to -1/4, back to 0, and on to 2
    phi = np.interp(u, s * k, vs)
    z = k * (np.sin(phi) + 1j * np.sin(2 * phi))
    av = lambda f: ((f[1:] + f[:-1]) / 2 * np.diff(x)).sum() / 2
    z1 = np.gradient(z, x)
    q = (z[-1] - z[0]) / 2
    N, P4 = 7 / 3 + abs(q) ** 2, 2 * av(x * (1 + 2 * x) ** 2)
    print('round sphere, Lambda R^2=-4: |z(1)-z(-1)|/2 %.4f, z(1)+z(-1) %.0e, spin %.0e, 4P %.5f, mu %.5f, 1-mu x = 0 at x = %.4f, max | |z\'|-|1+2x| | %.0e' % (abs(q), abs(z[-1] + z[0]), abs(av((z.conj() * z1).imag)), P4, P4 / N, N / P4, np.abs(np.abs(z1) - np.abs(1 + 2 * x))[5:-5].max()))
sys.exit(not (worst < 1e-10 and err < 1e-4 and lam(3.) < 0 < lam(1.)))
