"""Checks of the statements in the Letter on exact Kerr-Newman-(anti-)de Sitter horizons and on random data.

Conventions of the Letter: k = grad n, w = -k(nu, d_phi), z' = R (E_nu + i B_nu), x = cos(theta) increasing towards the pole about which
phi is right-handed, j = 2J/R^2 = (1/2) int [w + Im(conj(z) z')] dx.
"""
import math
import numpy as np

rng = np.random.default_rng(22)
gx, gw = np.polynomial.legendre.leggauss(160)
I = lambda y: float((gw * y).sum())


def horizon(L, a, e, r):
    """Exact data on the outer horizon r. Returns b, c, j_exact, w(x), E(x), B(x), F(x), T-like slope, R2."""
    Xi = 1 + L * a * a / 3
    m = ((r * r + a * a) * (1 - L * r * r / 3) + e * e) / (2 * r)
    x = gx
    s2, Dt, Sg = 1 - x * x, 1 + L * a * a * x * x / 3, lambda r: r * r + a * a * x * x
    Dr = lambda r: (r * r + a * a) * (1 - L * r * r / 3) - 2 * m * r + e * e
    gpp = lambda r: s2 / (Sg(r) * Xi**2) * (Dt * (r * r + a * a) ** 2 - Dr(r) * a * a * s2)
    om = lambda r: a * s2 / (Sg(r) * Xi) * (Dt * (r * r + a * a) - Dr(r)) / gpp(r)
    d = 1e-4 * r                                                                        # four-point derivative of the dragging rate
    dom = (8 * (om(r + d) - om(r - d)) - (om(r + 2 * d) - om(r - 2 * d))) / (12 * d)
    w = -gpp(r) * dom / (2 * np.sqrt(Sg(r) * Dt * s2 / (Xi**2 * gpp(r))))               # -k(nu, d_phi), k = grad n
    E, B = e * (r * r - a * a * x * x) / Sg(r) ** 2, 2 * e * r * a * x / Sg(r) ** 2
    R2 = (r * r + a * a) / Xi
    slope = 2 * r * (1 - L * r * r / 3) - (r * r + a * a) * 2 * L * r / 3 - 2 * m
    return L * R2, (e / Xi) ** 2 / R2, 2 * a * m / Xi**2 / R2, w, E, B, gpp(r) / R2, slope, R2, m, Xi


W = dict(j=0.0, viol=0, viol3=0, split=0, weak=0)
n = 0
while n < 4000:
    L, a, e, r = rng.uniform(-6, .5), rng.uniform(.02, 1.4), rng.uniform(-1.6, 1.6), rng.uniform(.2, 2)
    if 1 + L * a * a / 3 < .05:
        continue
    b, c, j, w, E, B, F, slope, R2, m, Xi = horizon(L, a, e, r)
    if slope < 0 or b + c > 1:
        continue
    n += 1
    R = math.sqrt(R2)
    # z on the nodes: exact potentials, z = R*(int E) + i R*(int B), antisymmetric constants
    Sg = r * r + a * a * gx**2
    z = (e / Xi / R) * (gx * (r * r + a * a) / Sg - 1j * a * r * (1 - gx**2) / Sg)
    zp = R * (E + 1j * B)
    jk, jem = I(w) / 2, I((z.conj() * zp).imag) / 2
    W["j"] = max(W["j"], abs(jk + jem - j) / (1 + abs(j)))
    lim = (1 - b - c) * (1 - b / 3 + c)
    W["viol"] += j * j > lim * (1 + 1e-12)
    W["viol3"] += abs(j) > 1 - 2 * b / 3 + 1e-12
    W["split"] += (abs(jk) + abs(jem)) ** 2 > lim * (1 + 1e-9)
    W["weak"] += b < 0 and lim > (1 - b) ** 2 - c * c + 1e-9 and j * j + c * c > (1 - b) ** 2
    # the difference of the two sides of the inequality without the asymmetry has the sign of the temperature
    diff = lim - j * j
    assert (diff > 0) == (slope > 0) or abs(diff) < 1e-9
print("4000 exact horizons, both signs of Lambda and of the charge")
print("  j from the data on the horizon against 2aM/(Xi^2 R^2), worst  %.1e" % W["j"])
print("  violations: the inequality without the asymmetry %d, bound for any charge %d, bound with |J_K|+|J_EM| %d, weaker bound for Lambda < 0 %d" % (W["viol"], W["viol3"], W["split"], W["weak"]))
print("  the two sides of the inequality without the asymmetry differ with the sign of the temperature in every case")

# random data: F, w, z, with b set to the largest value that stability allows for f = sqrt(h) with any a, and for all f in a polynomial space
P = np.polynomial.polynomial
viol = cnt = 0
least = 9.0
for _ in range(6000):
    u = [1, 0, -1]
    p = rng.normal(size=rng.integers(1, 6)) * rng.uniform(.05, .8)
    Fp = P.polymul(u, P.polyadd([1], P.polymul(u, p)))
    F = P.polyval(gx, Fp)
    if F.min() <= 0:
        continue
    F2 = P.polyval(gx, P.polyder(Fp, 2))
    w = F * P.polyval(gx, rng.normal(size=4)) * rng.uniform(0, 2)
    q = (rng.normal() + 1j * rng.normal()) * rng.uniform(0, 1)
    zp_ = P.polyadd([0, q], P.polymul(u, (rng.normal(size=3) + 1j * rng.normal(size=3)) * rng.uniform(0, .5)))
    z, zp = P.polyval(gx, zp_), P.polyval(gx, P.polyder(zp_))
    N = 14
    V = np.polynomial.legendre.legvander(gx, N - 1)
    D = np.stack([np.polynomial.legendre.legval(gx, np.polynomial.legendre.legder(np.eye(N)[i])) if i else 0 * gx for i in range(N)], 1)
    G = (D * (gw * F)[:, None]).T @ D - (V * (gw * (F2 / 2 + w * w / F + abs(zp) ** 2))[:, None]).T @ V
    M = (V * gw[:, None]).T @ V
    b = np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(M), np.linalg.solve(np.linalg.cholesky(M), G).T))[0]   # largest b allowed
    c = abs(q) ** 2
    j = (abs(I(w)) + abs(I((z.conj() * zp).imag))) / 2
    lim = (1 - b - c) * (1 - b / 3 + c)
    cnt += 1
    viol += (b + c > 1 + 1e-9) or j * j > lim * (1 + 1e-9)
    least = min(least, (lim - j * j) / (1 + lim))
print("%d random surfaces with the largest Lambda that stability allows: %d violations, least relative margin %.1e" % (cnt, viol, least))
