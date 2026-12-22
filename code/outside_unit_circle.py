"""A horizon that reaches the limit with |mu| > 1: mu = 1/2 + i (end of Sec. S3). The numbers used in the proof, and the shape F."""
import math
import sys

import numpy as np

from fam import fam

p, t = .5, 1.
s, d = p * p + t * t, 1 - p * p - t * t
M, th = d * d + 4 * t * t, math.atan2(2 * t, d)
T = -d / t ** 2 + M / (2 * t ** 3) * th
gx, gw = np.polynomial.legendre.leggauss(200)
print('T = %.10f, by quadrature %.10f' % (T, M / p * (gw * gx / (1 - 2 * p * gx + s * gx ** 2) ** 2).sum()))
c = 2 / ((3 - s) * T - 4)
b = 3 * ((1 - s) * T - 2) / ((3 - s) * T - 4)
f = fam(-p, t)
print('b %.10f c %.10f j %.10f 4P %.10f' % (b, c, t * c * T, p * c * T))
print('direct solution of the shape equation: b %.10f c %.10f j %.10f 4P %.10f, smallest F inside %.2e' % (f[0], f[1], f[2], 2 * f[3], f[5]))
B = lambda x: b + c * M / (1 - 2 * p * x + s * x * x) ** 2
print('force/c at 0, 2/5, 1: %.4f %.4f %.4f; b/c + 3 + 3T/8 = %.0e' % (B(0) / c, B(.4) / c, B(1.) / c, b / c + 3 + 3 * T / 8))
ph = lambda x: 2 * math.atan((s * x + p) / t)
print('phases/pi: [-1,1] %.4f (must not be an integer), [-1,2/5] %.4f, [0,1] %.4f; 2 arctan 7 and 2 arctan 2/3: %.4f %.4f' % tuple(v / math.pi for v in (ph(1) - ph(-1), ph(.4) - ph(-1), ph(1) - ph(0), 2 * math.atan(7), 2 * math.atan(2 / 3))))
sys.exit(not (abs(f[0] - b) < 1e-8 and abs(f[1] - c) < 1e-8 and f[5] > 0 and B(0) < 0 < B(.4) and B(1.) < 0))
