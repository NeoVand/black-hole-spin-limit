"""Smooth electrovacuum fields without charge and with a prescribed spin that approach the bound on the flux (Sec. S9).
z' = exp(i chi) z0', chi = pi/2 + (pi/2 - arctan(a) + delta) S(x/eps) with S odd, smooth and equal to the sign for |x| > eps.
The two numbers delta and a are determined by q = 0 and j = j*. Only x > 0 is integrated: z'(-x) = -conj(z'(x)).
The program fails if the charge or the spin is not the required one."""
import math
import sys

import numpy as np
from scipy.optimize import root

gx, gw = np.polynomial.legendre.leggauss(400)


def S(u):                                                 # smooth, odd, S = 1 for u >= 1
    e = lambda s: np.where(s > 0, np.exp(-1 / np.maximum(s, 1e-9)), 0.)
    return (e(1 + u) - e(1 - u)) / (e(1 + u) + e(1 - u))


def horizon(a, delta, b, eps):
    """Charge, spin, asymmetry and |z(0)|^2, integrated from the definitions on [0, eps] and [eps, 1]."""
    s, c0 = a * a, (1 - b - a * a * (1 - b / 3)) / (1 + a * a)
    x = np.concatenate([eps * (gx + 1) / 2, eps + (1 - eps) * (gx + 1) / 2])
    W = np.concatenate([eps * gw / 2, (1 - eps) * gw / 2])
    dz = lambda t: np.exp(1j * (math.pi / 2 + (math.pi / 2 - math.atan(a) + delta) * S(t / eps))) * math.sqrt(c0) * (1 + s) / (1 - 1j * a * t) ** 2
    I = (W * dz(x)).sum()                                 # z(1) - z(0)
    q = 1j * I.imag                                       # z(1) = q = -z(-1)
    # z(x) = q - integral from x to 1, with its own quadrature for every x
    z = np.empty(len(x), complex)
    for k, t in enumerate(x):
        cuts = [t, eps, 1.] if t < eps else [t, 1.]
        z[k] = q - sum(((v - u) / 2 * gw * dz(u + (v - u) * (gx + 1) / 2)).sum() for u, v in zip(cuts, cuts[1:]))
    w = a * (1 - x * x) / (1 + s * x * x) ** 2 * (1 + s - b * s / 3 * (1 - x * x))
    jem = (W * (z.conj() * dz(x)).imag).sum()             # Im(conj(z) z') is even, so the average is the integral over x > 0
    return abs(q), (W * w).sum() + jem, abs(q - I) ** 2, I.imag


worst = 0
print('  Lambda R^2   spin j*    eps      a         delta       |q|      |j-j*|   flux^2/(pi A) / bound')
for b, js in ((0., 0.), (0., .6), (-2., 4 / 3), (-5., 3.2), (.4, -13 / 30)):
    for eps in (.05, .005, .0005):
        N = 1 - b / 3
        f = lambda y: (lambda h: [h[3], h[1] - js])(horizon(y[1], y[0], b, eps))
        r = root(f, [0., js / N], tol=1e-13)
        qq, j, z02, _ = horizon(r.x[1], r.x[0], b, eps)
        worst = max(worst, qq, abs(j - js))
        print('%10.2f %11.5f %7.4f %9.5f %11.2e %9.0e %9.0e   %.6f' % (b, js, eps, r.x[1], r.x[0], qq, abs(j - js), z02 / (1 - b - js * js / N)))
print('largest error of charge or spin %.0e' % worst)
if worst > 1e-10:
    sys.exit('charge or spin not reached')
