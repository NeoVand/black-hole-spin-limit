"""The two shares of the angular momentum, J_G (rotation) and J_EM (field), with the potentials centered as in Appendix B.
1. Random horizons: sqrt(jG^2+4P^2) + sqrt(jEM^2+4P^2) <= sqrt((1-b-c)(1-b/3+c)), and lambda R^2 (1+|mu|^2/3) <= <|alpha-mu beta|^2>.
2. Horizons with P != 0 that reach the limit: J_G = J_EM.
3. Extreme Kerr-Newman, Lambda = 0: J_G = J/2 exactly at the ratio Q^2/2J = 0.660068..."""
import math
import sys

import numpy as np
from scipy.optimize import brentq

from fam import fam

pol = np.polynomial.polynomial
gx, gw = np.polynomial.legendre.leggauss(200)
av = lambda f: (gw * f).sum() / 2
rng = np.random.default_rng(41)
U = [1, 0, -1]
n = bad = bad_l = weak = 0
best = 0
while n < 40000:
    Fp = pol.polymul(U, pol.polyadd([1], pol.polymul(U, rng.normal(size=rng.integers(1, 5)) * rng.uniform(0, .5))))
    F = pol.polyval(gx, Fp)
    if F.min() <= 0:
        continue
    n += 1
    m = rng.normal(size=3) * .5
    v, dv = F * pol.polyval(gx, m), pol.polyval(gx, pol.polyder(pol.polymul(Fp, m)))
    w = F * pol.polyval(gx, rng.normal(size=3) * rng.uniform(0, 1.2))
    q = (rng.normal() + 1j * rng.normal()) * rng.uniform(0, .8)
    zp = pol.polyadd([0, q], pol.polymul(U, (rng.normal(size=4) + 1j * rng.normal(size=4)) * rng.uniform(0, .6)))
    z, z1 = pol.polyval(gx, zp), pol.polyval(gx, pol.polyder(zp))
    rest = -pol.polyval(gx, pol.polyder(Fp, 2)) / 2 - dv - (v * v + w * w) / F - abs(z1) ** 2
    low = rest.min()
    b = low - rng.choice([0, rng.uniform(0, 2)])          # rho = rest - b >= 0, not constant
    ell, c = low - b, abs(q) ** 2
    C, N = 1 - b - c, 1 - b / 3 + c
    jg, je, P2 = av(w), av((z.conj() * z1).imag), av(gx * abs(z1) ** 2)
    left = math.hypot(jg, P2) + math.hypot(je, P2)
    bad += left > math.sqrt(C * N) * (1 + 1e-10)
    weak += left < math.hypot(abs(jg) + abs(je), 2 * P2) * (1 - 1e-12)
    best = max(best, left / math.sqrt(C * N))
    mu2 = ((2 * P2) ** 2 + (jg + je) ** 2) / N ** 2
    bad_l += ell * (1 + mu2 / 3) > (C - mu2 * N) * (1 + 1e-10)
print('%d random horizons: violations of the inequality for the two shares %d (largest ratio %.3f), cases where it is weaker than Eq. (2) %d, violations of the bound on lambda %d' % (n, bad, best, weak, bad_l))

worst = 0
for be, al in ((-.2, .6), (-.5, .5), (-.8, .8), (-.2, 1.), (-.3, .45), (-.9, .131), (-.05, .7), (-.5, 1.), (-1.2, 1.)):
    b, c, j, M1, _, Fmin, _ = fam(be, al)
    g = -be + 1j * al
    z, z1 = math.sqrt(c) * (gx - g) / (1 - g * gx), math.sqrt(c) * (1 - g * g) / (1 - g * gx) ** 2
    je = av((z.conj() * z1).imag)
    worst = max(worst, abs(je / j - .5))
    print('mu=%.2f+%.3fi  Lambda R^2 %8.4f  P %.4f  min F %.1e  J_EM/J = %.10f' % (g.real, g.imag, b, M1 / 2, Fmin, je / j))

k0 = brentq(lambda k: 2 * k * ((1 + k * k) * math.atan(1 / k) - k) - 1, .1, 5, xtol=1e-15)
def share(k):                                             # J_G/J of extreme Kerr-Newman with Q^2/2J = k, by quadrature
    a = -k + math.sqrt(1 + k * k)                         # k = (1-a^2)/(2a)
    return av(a * (1 - gx ** 2) * (1 + a * a) / (1 + a * a * gx ** 2) ** 2) / (2 * a / (1 + a * a))
k1 = brentq(lambda k: share(k) - .5, .05, 5, xtol=1e-15)
closed = max(abs(share(k) - (1 + k * k) * (1 - k * math.atan(1 / k))) for k in (.01, .3, 1, 4))
print('extreme Kerr-Newman: J_G = J/2 at Q^2/2J = %.12f, root of (S14) %.12f, closed form of the share, worst error %.0e' % (k1, k0, closed))
sys.exit(bool(bad or bad_l or weak or worst > 1e-8 or abs(k1 - k0) > 1e-10))
