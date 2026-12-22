// Chooses the horizons for the picture and writes cloud.js. Run: node make_cloud.mjs
import { writeFileSync } from 'node:fs';
import { base, round, evaluate, center, radius } from './horizons.js';

let seed = 20261222;
const rnd = () => { seed = (seed + 0x6D2B79F5) | 0; let t = Math.imul(seed ^ (seed >>> 15), 1 | seed); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
const gauss = () => Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());
const cells = new Map(), out = [], WANT = 3600, LAMBDAS = [.3, -.3, -1, -1.8];
let tried = 0;
while (out.length < WANT && tried < 3e6) {
  tried++;
  const sp = rnd() < .5 ? -1 : 1, st = rnd() < .5 ? -1 : 1, kind = rnd();
  let h, k;
  if (kind < .4) {                                        // round spheres
    k = rnd() < .1 ? 0 : 3 * rnd() ** 1.2;
    h = { ...round(sp * 1.36 * Math.sqrt(rnd()), 1.7 * rnd()), sG: st };
  } else {                                                // shapes of horizons that reach the limit
    let p = 0, t, bf;
    if (kind < .55) { t = .06 + rnd() * 1.4; bf = 1 - 2.8 * rnd(); }
    else { const r = Math.sqrt(rnd()) * .985, f = rnd() * Math.PI / 2; p = Math.max(.02, r * Math.cos(f)); t = r * Math.sin(f); if (rnd() < .06) t = 0; }
    const e = base(p, t, bf);
    if (!(e.c0 > 0) || e.b0 < -2.2) continue;
    k = rnd() < .12 ? 0 : 2.6 * rnd() ** 1.3;
    // mirror images: x -> -x changes the sign of p, z -> conj(z) with w -> -w the sign of t
    h = { p: sp * p, t: st * t, s0: e.b0, s1: 0, s2: 0, c0: e.c0, M: e.M, jG: e.jG, sG: (st < 0 ? -1 : 1) * (rnd() < .2 ? -1 : 1) };
  }
  Object.assign(h, { A0: k * gauss(), A1: k * gauss() * .7, A2: k * gauss() * .7 });
  // spread them evenly: at each of four values of Lambda, a small cube holds only a few of them
  const g = .2, keys = [];
  let ok = true;
  for (const b of LAMBDAS) {
    const v = evaluate(h, b);
    if (v.least < 0) continue;
    const near = Math.hypot(v.j, v.a, v.c - center(b)) / radius(b) > .985 ? 7 : 3, key = b + ':' + [v.j, v.a, v.c].map(q => Math.floor(q / g)).join();
    if ((cells.get(key) || 0) >= near) { ok = false; break; }
    keys.push(key);
  }
  if (!ok || !keys.length) continue;
  for (const k of keys) cells.set(k, (cells.get(k) || 0) + 1);
  out.push(h);
}
const f = (v, n = 4) => +v.toFixed(n);
const rows = out.map(h => [f(h.p), f(h.t), f(h.s0), f(h.s1), f(h.s2), f(h.c0), f(h.jG), h.sG, f(h.A0, 2), f(h.A1, 2), f(h.A2, 2)]);
writeFileSync(new URL('./cloud.js', import.meta.url), '// Written by make_cloud.mjs: p, t, s0, s1, s2, c0, rotational spin, its sign, A0, A1, A2\nexport default ' + JSON.stringify(rows) + ';\n');
console.log(out.length, 'horizons from', tried, 'attempts');
