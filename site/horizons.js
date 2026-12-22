// The horizons in the picture. Every dot is a horizon in initial data of the Einstein-Maxwell equations (Supplemental
// Material, Secs. S1-S5). If the shape F, the rotation w and the function psi are given, the field equation fixes only the
// strength of the normal field, |z'|^2 = S(x) - b with b = Lambda R^2, and its direction is free. There are two families.
// 1. F, w and psi of a horizon that reaches the limit for b = b0, with the parameter mu = p + i t:
//    S = b0 + c0 |1 - mu^2|^2 / |1 - mu x|^4. The direction is the one at the limit plus a smooth angle.
// 2. Round spheres, F = 1 - x^2, with w = v F and psi = exp(k x):  S = (1 + k x)^2 - k^2 - v^2 (1 - x^2). The direction is a smooth angle.
// The smooth angle is A0 x + A1 sin(pi x) + A2 cos(pi x). When Lambda changes, shape and rotation stay the same.
// In both cases S = s0 + s1 x + s2 x^2 + c0 |1 - mu^2|^2 / |1 - mu x|^4.

export const N0 = b => 1 - b / 3;
export const center = b => -b / 3;            // of the ball, on the axis of charge
export const radius = b => 1 - 2 * b / 3;

// b0, c0 and the rotational part of the spin for given mu; for p = 0 (extreme black holes) b0 is free
export function base(p, t, bFree) {
  const s = p * p + t * t, d = 1 - s, M = d * d + 4 * t * t;
  if (p === 0) {
    const a = t, b = bFree, c = (1 - b - a * a * (1 - b / 3)) / (1 + a * a);
    let g = 0; const n = 400;                 // <a F / (1 + a^2 x^2)>
    for (let i = 0; i < n; i++) {
      const x = (i + .5) / n, u = 1 - x * x, h = 1 + a * a * x * x;
      g += a * u / (h * h) * (1 + a * a - a * a * b / 3 * u) / n;
    }
    return { b0: b, c0: c, jG: g, M };
  }
  const T = t > 1e-3 ? -d / (t * t) + M / (2 * t ** 3) * Math.atan2(2 * t, d) : 8 / (3 * d);
  const k = (3 - s) * T - 4, c = 2 / k;
  return { b0: 3 * ((1 - s) * T - 2) / k, c0: c, jG: t * c * T / 2, M };   // half of the spin is rotational
}

export const round = (k, v) => ({ p: 0, t: 0, s0: 1 - k * k - v * v, s1: 2 * k, s2: k * k + v * v, c0: 0, M: 1, jG: 2 * v / 3 });

// spin, four times the asymmetry, charge, and the two parts of the spin, for one horizon at the given b
export function evaluate(h, b, n = 48) {
  const { p, t, s0, s1, s2, c0, M, jG, A0, A1, A2 } = h, dx = 2 / n;
  let zr = 0, zi = 0, P4 = 0, area = 0, least = Infinity;
  for (let i = 0; i < n; i++) {
    const x = -1 + (i + .5) * dx, re = 1 - p * x, im = -t * x, L = re * re + im * im;
    const m2 = s0 + x * (s1 + s2 * x) - b + c0 * M / (L * L);
    if (m2 < least) least = m2;
    const m = Math.sqrt(Math.max(m2, 0));
    const f = -2 * Math.atan2(im, re) + A0 * x + A1 * Math.sin(Math.PI * x) + A2 * Math.cos(Math.PI * x);
    const ur = m * Math.cos(f) * dx, ui = m * Math.sin(f) * dx;
    area += (zr + ur / 2) * ui - (zi + ui / 2) * ur;      // integral of Im(conj(z) z'), z(-1) = 0
    zr += ur; zi += ui;
    P4 += x * m2 * dx;                                    // 2 <x |z'|^2>
  }
  // the sum uses z(-1) = 0; the choice z(1) = -z(-1) of the Letter gives the same value
  const qr = zr / 2, qi = zi / 2, jE = area / 2;
  return { j: h.sG * jG + jE, a: P4, c: qr * qr + qi * qi, jG: h.sG * jG, jE, least };
}
