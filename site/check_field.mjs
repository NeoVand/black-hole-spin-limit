// Checks the formulas of the second picture (field.js). Run: node check_field.mjs
import { hole, stretch, label, reach, flux, innerEdge, trace } from './field.js';
let bad = 0; const test = (name, off, max) => { const ok = off <= max; if (!ok) bad++; console.log(ok ? 'ok  ' : 'FAIL', name, off.toExponential(1)); };

// the horizon: area 4 pi, and spin 8 pi J / A = j
let e = 0, f = 0, g = 0; for (let j = 0; j <= 1.0001; j += .05) { const h = hole(Math.min(j, 1)), A = 4 * Math.PI * (h.rp ** 2 + h.a ** 2); e = Math.max(e, Math.abs(A - 4 * Math.PI), Math.abs(8 * Math.PI * h.a * h.M / A - h.j), Math.abs(h.rp ** 2 - 2 * h.M * h.rp + h.a ** 2)); f = Math.max(f, Math.abs(label(h, h.rp, 0) - reach(h.j)), Math.abs(label(h, h.rp, 0) ** 2 - flux(h.j))); }
test('area and spin of the horizon', e, 1e-12); test('flux through half of the horizon = B (A/4) (1 - j^2)', f, 1e-7);
// King, Lasota and Kundt 1975: pi r^2 B (1 - a^4 / r^4)
for (let j = 0; j <= 1; j += .1) { const h = hole(j); g = Math.max(g, Math.abs(h.rp ** 2 * (1 - (h.a / h.rp) ** 4) - flux(j))); } test('the same flux in the form of King, Lasota and Kundt', g, 1e-12);

// Maxwell's equations without charges and currents, d_mu (sqrt(-g) F^{mu phi}) = d_mu (sqrt(-g) F^{mu t}) = 0, for A = (B/2)(d_phi + 2 a d_t)
let worst = 0;
for (const j of [0, .5, .9, 1]) { const { M, a, rp } = hole(j);
  const met = (r, t) => { const s = Math.sin(t) ** 2, S = r * r + a * a * Math.cos(t) ** 2, D = r * r - 2 * M * r + a * a; return { S, D, tt: -(1 - 2 * M * r / S), tp: -2 * M * a * r * s / S, pp: ((r * r + a * a) ** 2 - D * a * a * s) * s / S }; };
  const At = (r, t) => { const m = met(r, t); return .5 * (m.tp + 2 * a * m.tt); }, Ap = (r, t) => { const m = met(r, t); return .5 * (m.pp + 2 * a * m.tp); };
  const d = (F, r, t, k, h = 1e-3) => k ? (8 * (F(r, t + h) - F(r, t - h)) - F(r, t + 2 * h) + F(r, t - 2 * h)) / (12 * h) : (8 * (F(r + h, t) - F(r - h, t)) - F(r + 2 * h, t) + F(r - 2 * h, t)) / (12 * h);
  const up = (k, i) => (r, t) => { const m = met(r, t), det = m.tt * m.pp - m.tp ** 2, gi = i ? [-m.tp / det, m.tt / det] : [m.pp / det, -m.tp / det]; return m.S * Math.sin(t) * (k ? 1 / m.S : m.D / m.S) * (gi[0] * d(At, r, t, k) + gi[1] * d(Ap, r, t, k)); };
  for (const r of [rp + .3, rp + 1, 4]) for (const t of [.4, 1, 1.5, 2.4]) for (const i of [0, 1]) { const x = d(up(0, i), r, t, 0), y = d(up(1, i), r, t, 1); worst = Math.max(worst, Math.abs(x + y) / (1e-3 + Math.abs(x) + Math.abs(y))); }
  for (const r of [rp + .3, 3]) for (const t of [.5, 1.3]) worst = Math.max(worst, Math.abs(2 * Ap(r, t) - (Math.sin(t) * stretch({ M, a }, r, Math.cos(t))) ** 2)); }
test("Maxwell's equations and the label of the lines", worst, 2e-6);

// light: the edge of the shadow and the bending far away
const edge = (h, sgn, D = 400) => { let lo = 0, hi = 12 * h.M; for (let i = 0; i < 40; i++) { const b = (lo + hi) / 2, s = b / D, r = trace(h, [D, 0, 0], [-Math.sqrt(1 - s * s), sgn * s, 0], .04); r.fell ? lo = b : hi = b; } return (lo + hi) / 2; };
const s0 = hole(0); test('edge of the shadow without spin, sqrt(27) M', Math.abs(edge(s0, 1) / (Math.sqrt(27) * s0.M) - 1), 2e-4);
for (const j of [.5, .9]) { const h = hole(j), x = h.a / h.M, bc = s => { const r = 2 * (1 + Math.cos(2 / 3 * Math.acos(-s * x))); return 3 * Math.sqrt(r) - s * x; };    // Bardeen 1973, equator
  const u = [edge(h, 1) / h.M, edge(h, -1) / h.M], v = [Math.abs(bc(-1)), Math.abs(bc(1))];   // light that passes on the side y > 0 moves against the spin
  test(`edges of the shadow on the equator, j = ${j}`, Math.max(Math.abs(u[0] / v[0] - 1), Math.abs(u[1] / v[1] - 1)), 2e-3); }
{ const D = 1e5, b = 300, h = s0, s = b / D, r = trace(h, [D, 0, 0], [-Math.sqrt(1 - s * s), s, 0], .01, 40000), angle = Math.PI - Math.asin(s) + 4 * h.M / b, off = Math.atan2(r.out[1], r.out[0]) - angle; test('bending of light far away, 4 M / b', Math.abs(Math.atan2(Math.sin(off), Math.cos(off)) / (4 * h.M / b)), 2e-2); }
test('inner edge of the gas, 6 M without spin and M at the largest spin', Math.max(Math.abs(innerEdge(hole(0)) / .5 - 6), Math.abs(innerEdge(hole(1)) / hole(1).M - 1)), 1e-5);
process.exit(bad ? 1 : 0);
