// Checks every dot at many values of Lambda against the inequality of the Letter. Run: node check_cloud.mjs
import cloud from './cloud.js';
import { evaluate, base, center, radius } from './horizons.js';
const read = r => { const [p, t, s0, s1, s2, c0, jG, sG, A0, A1, A2] = r, s = p * p + t * t; return { p, t, s0, s1, s2, c0, jG, sG, A0, A1, A2, M: (1 - s) ** 2 + 4 * t * t }; };
let bad = 0, worst = 0, seen = 0, bases = 0;
const at = {};
for (const r of cloud) {
  const h = read(r);
  if (h.p) { const e = base(Math.abs(h.p), Math.abs(h.t)); bases = Math.max(bases, Math.abs(e.b0 - h.s0), Math.abs(e.c0 - h.c0) / (1 + h.c0)); }
  for (let b = -1.8; b <= .8001; b += .1) {
    const v = evaluate(h, b, 400);
    if (v.least < 0) continue;                        // no such horizon at this Lambda; it is not drawn
    const q = Math.hypot(v.j, v.a, v.c - center(b)) / radius(b);
    seen++; worst = Math.max(worst, q); if (q > 1 + 2e-4) bad++;
    const k = b.toFixed(1); (at[k] ||= [0, 0]); at[k][0]++; at[k][1] = Math.max(at[k][1], q);
    const w = evaluate(h, b);                         // the coarser sum used on the page
    if (Math.hypot(w.j - v.j, w.a - v.a, w.c - v.c) > .03) at.coarse = (at.coarse || 0) + 1;
  }
}
for (const k of ['-1.8', '-1.0', '-0.0', '0.0', '0.4', '0.8']) if (at[k]) console.log('Lambda R^2 =', k, ' horizons', at[k][0], ' largest distance from the center / radius', at[k][1].toFixed(5));
console.log(`${seen} horizons checked, ${bad} outside the limit, largest ratio ${worst.toFixed(5)}, rounding of the parameters ${bases.toExponential(1)}, coarse sums off by more than 0.03: ${at.coarse || 0}`);
process.exit(bad ? 1 : 0);
