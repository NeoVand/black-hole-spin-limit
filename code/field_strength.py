"""All polar caps, and the total strength of the normal fields, compared with the potential z_a = q (x-ia)/(1-iax), a = j/N.
With D = 1-b-c-j^2/N:   |z-z_a|^2 <= D (1-x^2)/(1+a^2x^2),   <|z'-z_a'|^2>^(1/2) <= (1+2|a|/pi) D^(1/2).
Also: the example that shows why mu cannot be used in place of ia for every cap."""
import math
import sys

import numpy as np

pol = np.polynomial.polynomial
gx, gw = np.polynomial.legendre.leggauss(240)
av = lambda f: (gw * f).sum() / 2
rng = np.random.default_rng(5)
U = [1, 0, -1]
n = bad_cap = bad_l2 = bad_ref = 0
big_cap = big_l2 = 0
while n < 40000:
    n += 1
    if n % 2:                                             # shape and rotation of an extreme black hole, any field with rho >= 0
        a0, b0 = rng.uniform(-1.6, 1.6), rng.uniform(-6, .9)
        s, h = a0 * a0, 1 + a0 * a0 * gx ** 2
        c0 = (1 - b0 - s * (1 - b0 / 3)) / (1 + s)
        if c0 <= 0:
            continue
        w = a0 * (1 - gx ** 2) / h ** 2 * (1 + s - b0 * s / 3 * (1 - gx ** 2))
        speed2 = c0 * (1 + s) ** 2 / h ** 2               # b0 + speed2 = b + |z'|^2 + rho
        zp = pol.polymul(U, (rng.normal(size=5) + 1j * rng.normal(size=5)))
        q = (rng.normal() + 1j * rng.normal()) * rng.choice([0, 1])
        zp = pol.polyadd([0, q], zp)
        f = math.sqrt((speed2 / abs(pol.polyval(gx, pol.polyder(zp))) ** 2).min()) * rng.uniform(.6, 1)
        zp, q, b = zp * f, q * f, b0
    else:
        Fp = pol.polymul(U, pol.polyadd([1], pol.polymul(U, rng.normal(size=4) * rng.uniform(0, .5))))
        F = pol.polyval(gx, Fp)
        if F.min() <= 0:
            continue
        m = rng.normal(size=3) * .5
        v, dv = F * pol.polyval(gx, m), pol.polyval(gx, pol.polyder(pol.polymul(Fp, m)))
        w = F * pol.polyval(gx, rng.normal(size=3) * .8)
        q = (rng.normal() + 1j * rng.normal()) * rng.uniform(0, .8)
        zp = pol.polyadd([0, q], pol.polymul(U, (rng.normal(size=4) + 1j * rng.normal(size=4)) * rng.uniform(0, .5)))
        b = (-pol.polyval(gx, pol.polyder(Fp, 2)) / 2 - dv - (v * v + w * w) / F - abs(pol.polyval(gx, pol.polyder(zp))) ** 2).min()
    z, z1, c = pol.polyval(gx, zp), pol.polyval(gx, pol.polyder(zp)), abs(q) ** 2
    C, N = 1 - b - c, 1 - b / 3 + c
    j, P4 = av(w + (z.conj() * z1).imag), 2 * av(gx * abs(z1) ** 2)
    a, D = j / N, C - j * j / N
    za, za1 = q * (gx - 1j * a) / (1 - 1j * a * gx), q * (1 + a * a) / (1 - 1j * a * gx) ** 2
    r = (abs(z - za) ** 2 * (1 + a * a * gx ** 2) / (1 - gx ** 2)).max() / D
    l = math.sqrt(av(abs(z1 - za1) ** 2) / D) / (1 + 2 * abs(a) / math.pi)
    mu, gap = (P4 + 1j * j) / N, C - (P4 ** 2 + j * j) / N
    ref = (abs((1 - mu * gx) * z - q * (gx - mu)) ** 2 + gap / N * abs(gx * z - q) ** 2) / (1 - gx ** 2)
    bad_cap += r > 1 + 1e-9
    bad_l2 += l > 1 + 1e-9
    bad_ref += ref.max() > gap * (1 + 1e-9)
    big_cap, big_l2 = max(big_cap, r), max(big_l2, l)
print('%d horizons: violations for the caps %d (largest ratio %.3f), for the total strength %d (largest ratio %.3f), for the refined estimate with mu %d' % (n, bad_cap, big_cap, bad_l2, big_l2, bad_ref))

x = np.linspace(-1, 1, 400001)
mean = lambda f: float(((f[1:] + f[:-1]) / 2).sum() * (x[1] - x[0]) / 2)
for e in (.05, .01, .002):
    u = .5 * (1 + np.tanh(x / e)) * np.tanh((.55 - x) / e)
    q, P4 = math.sqrt(7) * mean(u), 2 * mean(x * 7 * u * u)
    N = 3 + q * q
    print('round sphere, Lambda R^2 = -6, with dust, width %.3f: q %.5f (limit %.5f), 4P %.4f, mu %.4f, pole of (22) at x = %.4f, (4P)^2/((1-b-c)N) %.3f' % (e, q, math.sqrt(7) / 20, P4, P4 / N, N / P4, P4 ** 2 / ((7 - q * q) * N)))
sys.exit(bool(bad_cap or bad_l2 or bad_ref))
