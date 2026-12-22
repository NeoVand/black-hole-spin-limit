// A magnetic field around a rotating black hole: the formulas of the second picture.
//
// The black hole is Kerr's, with horizon area 4 pi (the unit of length is the radius R of a sphere with the area of the horizon). Its spin is
// j = 8 pi J / A, from 0 to 1. The field is Wald's solution (Phys. Rev. D 10, 1680, 1974): weak, uniform far away, along the axis, no charge.
// Its potential is A_phi = (B/2) (g_phiphi + 2 a g_tphi). A field line keeps its angle phi and its value of A_phi. We label a line by the
// distance from the axis that it has far away, rho = sqrt(2 A_phi / B). The line enters the horizon if rho < sqrt(1 - j^2), and so the
// flux through half of the horizon is  B (A/4) (1 - j^2).

export const hole = j => { const M = Math.sqrt(1 + j * j) / 2, rp = 2 * M / (1 + j * j); return { j, M, a: rp * j, rp }; };

// rho / sin(theta) for u = cos(theta)
export function stretch({ M, a }, r, u) {
  const s2 = 1 - u * u, D = r * r - 2 * M * r + a * a, S = r * r + a * a * u * u;
  return Math.sqrt(Math.max(0, ((r * r + a * a) ** 2 - D * a * a * s2 - 4 * M * a * a * r) / S));
}
export const label = (h, r, u) => Math.sqrt(1 - u * u) * stretch(h, r, u);
export const reach = j => Math.sqrt(Math.max(0, 1 - j * j));      // lines with a smaller label enter the horizon
export const flux = j => 1 - j * j;                               // as a share of the flux without spin, for the same area and field

// The picture shows the lines of one plane through the axis, the plane that faces the viewer. Far away they stand at equal distances. They are
// always the same lines: the spin only bends them, and a stronger field moves them closer together.
export const WIDTH = 2.75, spacing = B => .2 / Math.sqrt(B);

// smallest stable circular orbit of the gas, which turns with the black hole
export function innerEdge({ M, a }) {
  const x = a / M, z1 = 1 + Math.cbrt(1 - x * x) * (Math.cbrt(1 + x) + Math.cbrt(1 - x)), z2 = Math.sqrt(3 * x * x + z1 * z1);
  return M * (3 + z2 - Math.sqrt(Math.max(0, (3 - z1) * (3 + z1 + 2 * z2))));
}

// Light. With the Mino parameter, w = 1/r and the direction n = (sin theta cos phi1, sin theta sin phi1, cos theta) obey
//   w'' = (1/2) dW/dw,   W = (1 + (a^2 - a L) w^2)^2 - (1 - 2 M w + a^2 w^2) K w^2,
//   n'' = a^2 n_z (e_z - n_z n) - (N + a^2 n_z^2) n,   N + a^2 n_z^2 = |n'|^2,
// and phi = phi1 + phi2 with phi2' = a (P / Delta - 1). These equations are regular on the axis and at infinity. The shader in hole.js uses them.
export function trace({ M, a, rp }, x, d, step = .05, most = 4000) {
  const R0 = Math.hypot(...x), n = x.map(c => c / R0), dn = d[0] * n[0] + d[1] * n[1] + d[2] * n[2], v = d.map((c, i) => R0 * (c - dn * n[i]));
  const L = -(n[0] * v[1] - n[1] * v[0]), v2 = v[0] ** 2 + v[1] ** 2 + v[2] ** 2, N = v2 - a * a * n[2] ** 2, K = v2 - a * a * n[2] ** 2 - 2 * a * L + a * a, q = a * a - a * L;
  const W = w => (1 + q * w * w) ** 2 - (1 - 2 * M * w + a * a * w * w) * K * w * w, acc = w => 2 * q * w * (1 + q * w * w) - K * w * (1 - 3 * M * w + 2 * a * a * w * w);
  let w = 1 / R0, dw = -Math.sign(dn) * Math.sqrt(Math.max(0, W(w))), f2 = 0, p = [...n], pv = [...v], turned = 0;
  const accn = m => { const k = a * a * m[2], g = N + 2 * a * a * m[2] ** 2; return [-g * m[0], -g * m[1], k - g * m[2]]; };
  const spin = w => a * ((1 + q * w * w) / (1 - 2 * M * w + a * a * w * w) - 1);
  for (let i = 0; i < most; i++) {
    const h = Math.min(step / Math.sqrt(v2 + .05), step * .6 / Math.max(.1, Math.abs(dw)));
    const k1 = acc(w), n1 = accn(p), wm = w + h / 2 * dw + h * h / 8 * k1, pm = p.map((c, m) => c + h / 2 * pv[m] + h * h / 8 * n1[m]), k2 = acc(wm), n2 = accn(pm);
    const w1 = w + h * dw + h * h / 2 * k2, p1 = p.map((c, m) => c + h * pv[m] + h * h / 2 * n2[m]), k3 = acc(w1), n3 = accn(p1);
    if (w1 > .9995 / rp) return { fell: true };
    f2 -= h / 6 * (spin(w) + 4 * spin(wm) + spin(w1));
    if (w1 <= 0) { const t = w / (w - w1), e = p.map((c, m) => c + t * (p1[m] - c)), len = Math.hypot(...e), c = Math.cos(f2), s = Math.sin(f2); return { fell: false, out: [(e[0] * c - e[1] * s) / len, (e[0] * s + e[1] * c) / len, e[2] / len], turned }; }
    turned += Math.acos(Math.min(1, p.reduce((s, c, m) => s + c * p1[m], 0) / Math.hypot(...p) / Math.hypot(...p1)));
    dw += h / 6 * (k1 + 4 * k2 + k3); pv = pv.map((c, m) => c + h / 6 * (n1[m] + 4 * n2[m] + n3[m])); w = w1; p = p1;
  }
  return { fell: true, lost: true };
}

// one field line in a cut through the axis, as points (distance from the axis, height); it ends on the horizon if it enters it
export function cut(h, q, top) {
  const at = u => { let lo = h.rp, hi = 60; for (let i = 0; i < 44; i++) { const m = (lo + hi) / 2; label(h, m, u) < q ? lo = m : hi = m; } return lo; };
  const enters = q < reach(h.j), pts = []; let u0 = 0;
  if (enters) { let lo = 0, hi = 1; for (let i = 0; i < 44; i++) { const m = (lo + hi) / 2; label(h, h.rp, m) > q ? lo = m : hi = m; } u0 = hi; }
  let end = 1, lo = u0; for (let i = 0; i < 40; i++) { const m = (lo + end) / 2; at(m) * m > top ? end = m : lo = m; }
  for (let i = 0; i <= 48; i++) { const u = u0 + (end - u0) * (1 - (1 - i / 48) ** 1.6), r = at(u); pts.push([Math.sqrt((r * r + h.a * h.a) * (1 - u * u)), r * u]); }
  return { enters, pts };
}
