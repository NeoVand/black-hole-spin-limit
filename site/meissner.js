// The controls of the second picture, the small cut beside it, and the numbers.
import { mount } from './hole.js';
import { hole, flux, cut } from './field.js';

const $ = s => document.querySelector(s), panel = $('.field'), canvas = $('#hole'), calm = matchMedia('(prefers-reduced-motion: reduce)');
const spin = $('#f-spin'), strength = $('#f-strength'), angle = $('#f-angle'), gas = $('#f-gas'), bend = $('#f-bend');
const state = {
  j: calm.matches ? .6 : 0, B: 1, inc: 1.43, az: .3, gas: true, bend: true,
  view(w, h) {                                              // where the hole stands in the picture, and how much of the space is in it
    const text = $('.tell').getBoundingClientRect(), box = canvas.getBoundingClientRect(), beside = text.bottom > box.top + 40 && text.top < box.bottom;
    const left = beside ? text.right - box.left : 0, free = w - left;
    return { x: (left + free * (left ? .52 : .5)) / w, y: .5, scale: Math.max(8.8, (left ? 12.2 : 11) * h / free) };
  }
};
const picture = mount(canvas, state);
if (!picture) { panel.classList.add('plain'); state.j = .6; }

const NS = 'http://www.w3.org/2000/svg', svg = $('#cut'), steps = [...Array(13).keys()].map(i => .1 + .2 * i);
const paths = steps.flatMap(q => [1, -1].map(side => { const p = document.createElementNS(NS, 'path'); svg.append(p); return { q, side, p }; }));
const body = document.createElementNS(NS, 'ellipse'); body.setAttribute('class', 'body'); svg.append(body);
function numbers() {
  const h = hole(state.j), share = Math.round(100 * flux(state.j));
  $('#f-count').textContent = `${share}%`;
  $('#f-spin-is').textContent = `${Math.round(100 * state.j)}% of the largest`; $('#f-angle-is').textContent = `${Math.round(state.inc * 180 / Math.PI)}° from the axis`;
  spin.setAttribute('aria-valuetext', `${$('#f-spin-is').textContent}. Flux ${share}%.`);
  body.setAttribute('rx', 1); body.setAttribute('ry', h.rp);
  const done = {}; for (const { q, side, p } of paths) {
    const { enters, pts } = done[q] ||= cut(h, q, 1.62), up = pts.map(([x, z]) => `${(side * x).toFixed(3)} ${(-z).toFixed(3)}`), down = pts.map(([x, z]) => `${(side * x).toFixed(3)} ${z.toFixed(3)}`);
    p.setAttribute('class', enters ? 'in' : 'by'); p.setAttribute('d', enters ? `M${up.join('L')}M${down.join('L')}` : `M${[...up].reverse().concat(down.slice(1)).join('L')}`);
  }
}
const changed = () => { numbers(); picture?.change(); };
const put = () => { spin.value = state.j; angle.value = state.inc * 180 / Math.PI; };

let play = calm.matches || !picture ? null : 0;             // once, when the picture comes into view: the spin goes up to its limit and back
const stop = () => { play = null; };
spin.addEventListener('input', () => { stop(); state.j = +spin.value; changed(); });
strength.addEventListener('input', () => { stop(); state.B = 2 ** +strength.value; changed(); });
angle.addEventListener('input', () => { stop(); state.inc = +angle.value * Math.PI / 180; changed(); });
gas.addEventListener('change', () => { state.gas = gas.checked; changed(); });
bend.addEventListener('change', () => { state.bend = bend.checked; changed(); });
let held = null;
const tilt = d => { state.inc = Math.max(.09, Math.min(1.5533, state.inc + d)); put(); };
canvas.addEventListener('pointerdown', e => { stop(); held = [e.clientX, e.clientY]; canvas.setPointerCapture(e.pointerId); });
canvas.addEventListener('pointermove', e => { if (!held) return; state.az -= (e.clientX - held[0]) * .007; if (e.pointerType !== 'touch') tilt(-(e.clientY - held[1]) * .005); held = [e.clientX, e.clientY]; changed(); });
for (const t of ['pointerup', 'pointercancel']) canvas.addEventListener(t, () => { held = null; });
canvas.addEventListener('keydown', e => { const d = { ArrowLeft: [.1, 0], ArrowRight: [-.1, 0], ArrowUp: [0, -.06], ArrowDown: [0, .06] }[e.key]; if (!d) return; e.preventDefault(); stop(); state.az += d[0]; tilt(d[1]); changed(); });

let seen = 0, last = 0, skip = 0;
new IntersectionObserver(([e]) => { seen = e.intersectionRatio; }, { threshold: [0, .02, .2, .4, .6] }).observe(canvas);
new ResizeObserver(() => picture?.change()).observe(canvas);
const ease = t => t * t * (3 - 2 * t);
put(); numbers();
if (picture) requestAnimationFrame(function loop(now) {
  const dt = Math.min(100, now - last); last = now;
  if (seen > 0 && !document.hidden) {
    if (play !== null && seen >= .4) {
      play += dt / 1000; const t = play; state.j = t < 1.2 ? 0 : t < 10.2 ? ease((t - 1.2) / 9) : t < 13 ? 1 : 1 - .45 * ease(Math.min(1, (t - 13) / 3)); if (t > 16) play = null; put(); changed();
    }
    skip += dt; const busy = !picture.done(); if (busy || skip > 30) { picture.frame(busy ? dt : skip, !calm.matches); skip = 0; }   // the gas alone needs 30 pictures a second
  }
  requestAnimationFrame(loop);
});
panel.dataset.ready = '1';
