import cloud from './cloud.js';
import { center, radius, N0 } from './horizons.js';

const $ = s => document.querySelector(s);
const canvas = $('#dome'), stage = $('.stage'), slider = $('#lam'), word = $('#word'), root = document.documentElement;
const calm = matchMedia('(prefers-reduced-motion: reduce)');
const gl = canvas.getContext('webgl2', { antialias: true, alpha: false });

// ---- the horizons: everything that does not depend on Lambda is computed once -----------------------------------------
const N = 32, n = cloud.length, dx = 2 / N;
const S = new Float32Array(n * N), C = new Float32Array(n * N), I = new Float32Array(n * N), spinRot = new Float32Array(n), asym = new Float32Array(n);
cloud.forEach(([p, t, s0, s1, s2, c0, jG, sG, A0, A1, A2], k) => {
  const s = p * p + t * t, M = (1 - s) ** 2 + 4 * t * t;
  let a = 0;
  for (let i = 0; i < N; i++) {
    const x = -1 + (i + .5) * dx, re = 1 - p * x, im = -t * x, L = re * re + im * im, m2 = s0 + x * (s1 + s2 * x) + c0 * M / (L * L);
    const f = -2 * Math.atan2(im, re) + A0 * x + A1 * Math.sin(Math.PI * x) + A2 * Math.cos(Math.PI * x);
    S[k * N + i] = m2; C[k * N + i] = Math.cos(f) * dx; I[k * N + i] = Math.sin(f) * dx;
    a += x * m2 * dx;
  }
  asym[k] = a; spinRot[k] = sG * jG;
});
const dots = new Float32Array(n * 6), sorted = new Float32Array(n * 6), order = new Uint32Array(n).map((_, k) => k), far = new Float32Array(n);
// a dot: spin, charge, asymmetry (its place), then its color as shares of the color of the spin and of the asymmetry (the rest is charge), and its visibility
function place(b) {
  for (let k = 0; k < n; k++) {
    let zr = 0, zi = 0, area = 0, least = 9;
    for (let i = k * N, e = i + N; i < e; i++) {
      const m2 = S[i] - b; if (m2 < least) least = m2;
      const m = Math.sqrt(m2 > 0 ? m2 : 0), ur = m * C[i], ui = m * I[i];
      area += zr * ui - zi * ur; zr += ur; zi += ui;
    }
    const j = spinRot[k] + area / 2, c = (zr * zr + zi * zi) / 4, a = asym[k], o = k * 6;
    dots[o] = j; dots[o + 1] = c; dots[o + 2] = a;
    const J = j ** 8, Q = c ** 8, P = a ** 8, all = J + Q + P + 1e-30;      // the largest of the three wins, with a soft border
    dots[o + 3] = J / all; dots[o + 4] = P / all;
    dots[o + 5] = least <= 0 ? 0 : Math.min(1, least / .03);
  }
}

if (!gl) {
  canvas.hidden = true; const still = $('.still'); still.src = 'og.png'; still.hidden = false;
} else start();

function start() {
  const program = (v, f) => {
    const p = gl.createProgram();
    for (const [type, src] of [[gl.VERTEX_SHADER, v], [gl.FRAGMENT_SHADER, f]]) {
      const s = gl.createShader(type); gl.shaderSource(s, '#version 300 es\nprecision highp float;\n' + src); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
      gl.attachShader(p, s);
    }
    gl.linkProgram(p);
    const u = {}; for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const a = gl.getActiveUniform(p, i).name; u[a] = gl.getUniformLocation(p, a); }
    return { p, u };
  };
  const dotP = program(`layout(location=0) in vec3 q; layout(location=1) in vec3 w; uniform mat4 V; uniform float px; out float see, near; out vec2 share;
    void main(){ gl_Position = V*vec4(q,1.); near = clamp(.5-.55*gl_Position.z,0.,1.); share = w.xy; see = w.z; gl_PointSize = px*(.7+.6*near)*(w.z>0.?1.:0.); }`,
    `uniform vec3 J, P, Q, G; in float see, near; in vec2 share; out vec4 o;
    void main(){ float r = length(gl_PointCoord-.5)*2., a = smoothstep(1.,.74,r)*see; if(a<=.003) discard;
      vec3 k = J*share.x + P*share.y + Q*(1.-share.x-share.y); o = vec4(mix(G, k, mix(.5,1.,near)), a); }`);
  const ballP = program(`layout(location=0) in vec3 q; uniform mat4 V; uniform float R, c; out vec3 n; out float h;
    void main(){ n = q; h = c+R*q.y; gl_Position = V*vec4(q.x*R, h, q.z*R, 1.); }`,
    `uniform vec3 K, E; uniform float rim; in vec3 n; in float h; out vec4 o;
    void main(){ if(h<0.) discard; float f = 1.-abs(dot(normalize(n),E)); o = vec4(K, .025+rim*pow(f,3.)); }`);
  const lineP = program('layout(location=0) in vec3 q; uniform mat4 V; void main(){ gl_Position = V*vec4(q,1.); }', 'uniform vec3 K; uniform float a; out vec4 o; void main(){ o = vec4(K,a); }');

  const vao = (data, layout, use) => {
    const v = gl.createVertexArray(), b = gl.createBuffer(); gl.bindVertexArray(v); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, data, use || gl.STATIC_DRAW);
    const stride = layout.reduce((s, x) => s + x, 0) * 4; let at = 0;
    layout.forEach((c, i) => { gl.enableVertexAttribArray(i); gl.vertexAttribPointer(i, c, gl.FLOAT, false, stride, at); at += c * 4; });
    return { v, b };
  };
  const cloudV = vao(sorted, [3, 3], gl.DYNAMIC_DRAW);
  const tri = []; const U = 96, W = 64, P = (i, j) => { const a = i / U * 2 * Math.PI, e = j / W * Math.PI; return [Math.sin(e) * Math.cos(a), Math.cos(e), Math.sin(e) * Math.sin(a)]; };
  for (let i = 0; i < U; i++) for (let j = 0; j < W; j++) tri.push(...P(i, j), ...P(i + 1, j), ...P(i, j + 1), ...P(i + 1, j), ...P(i + 1, j + 1), ...P(i, j + 1));
  const ballV = vao(new Float32Array(tri), [3]), lineV = vao(new Float32Array(3 * 1200), [3], gl.DYNAMIC_DRAW);

  const B1 = +slider.min; let b = 0, shownB = null, yaw = -.62, pitch = .3, drift = !calm.matches, dirty = true, W0 = 0, H0 = 0, dpr = 1;
  const V = new Float32Array(16); let eye = [0, 0, 1], scale = 100;
  const view = () => {
    const r = canvas.getBoundingClientRect(); dpr = Math.min(devicePixelRatio || 1, 2);
    if (r.width !== W0 || r.height !== H0 || canvas.width !== Math.round(r.width * dpr)) { W0 = r.width; H0 = r.height; canvas.width = Math.round(W0 * dpr); canvas.height = Math.round(H0 * dpr); }
    // the largest dome that the slider allows (at its left end) fits with its labels, at any tilt
    const cp = Math.cos(pitch), sp = Math.sin(pitch), R1 = radius(B1), c1 = center(B1), up = Math.max((c1 + R1 + .2) * cp, c1 * cp + R1), down = Math.sqrt((1 - B1) * N0(B1)) * 1.1 * sp;
    const k = scale = Math.min(W0 / 4.05, (H0 - 60) / (up + down)), cx = W0 / 2, cy = (H0 - k * (up + down)) / 2 + k * up;
    const co = Math.cos(yaw), si = Math.sin(yaw), sx = 2 * k / W0, sy = 2 * k / H0, sz = .27;
    eye = [-si * cp, sp, co * cp];                          // direction toward the viewer; the columns are spin, charge (up), asymmetry
    V.set([co * sx, si * sp * sy, -eye[0] * sz, 0, 0, cp * sy, -eye[1] * sz, 0, si * sx, -co * sp * sy, -eye[2] * sz, 0, cx / W0 * 2 - 1, 1 - cy / H0 * 2, 0, 1]);
  };
  const project = (x, y, z) => [(V[0] * x + V[4] * y + V[8] * z + V[12] + 1) / 2 * W0, (1 - (V[1] * x + V[5] * y + V[9] * z + V[13])) / 2 * H0];
  const color = name => { const h = getComputedStyle(root).getPropertyValue(name).trim(); return [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16) / 255); };
  let col; const colors = () => { col = { ground: color('--ground'), ink: color('--ink'), shell: color('--shell'), J: color('--J'), P: color('--P'), Q: color('--Q') }; col.night = col.ground[0] < .5; dirty = true; };
  colors();

  const label = (id, p, dx, dy) => { const [x, y] = project(...p), e = $(id), w = e.offsetWidth; e.style.transform = `translate(${Math.max(4, Math.min(x + dx - w / 2, stage.clientWidth - w - 4))}px, ${y + dy}px)`; e.classList.add('on'); };

  function draw() {
    view();
    if (shownB !== b) { place(b); shownB = b; }
    for (let k = 0; k < n; k++) far[k] = eye[0] * dots[k * 6] + eye[1] * dots[k * 6 + 1] + eye[2] * dots[k * 6 + 2];
    order.sort((x, y) => far[x] - far[y]);                  // the nearest dots are drawn last
    order.forEach((k, i) => { for (let m = 0; m < 6; m++) sorted[i * 6 + m] = dots[k * 6 + m]; });
    gl.bindBuffer(gl.ARRAY_BUFFER, cloudV.b); gl.bufferSubData(gl.ARRAY_BUFFER, 0, sorted);
    gl.viewport(0, 0, canvas.width, canvas.height); gl.clearColor(...col.ground, 1); gl.clear(gl.COLOR_BUFFER_BIT);
    gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
    const R = radius(b), c = center(b), f = Math.sqrt(Math.max(0, (1 - b) * N0(b))), top = c + R;
    const use = ({ p, u }) => { gl.useProgram(p); gl.uniformMatrix4fv(u.V, false, V); return u; };
    // lines: the floor, the three axes in the colors of their quantities, and the extreme black holes
    const L = [], seg = (pts, k, a) => { const at = L.length / 3; pts.forEach(p => L.push(...p)); return [at, pts.length, k, a]; }, turn = [...Array(181).keys()].map(i => i / 180 * 2 * Math.PI);
    const e0 = Math.asin(Math.max(-1, Math.min(1, -c / R)));
    const behind = [seg(turn.map(a => [f * Math.cos(a), 0, f * Math.sin(a)]), col.shell, .8), seg([[-f, 0, 0], [f * 1.1, 0, 0]], col.J, .9), seg([[0, 0, -f], [0, 0, f * 1.1]], col.P, .9), seg([[0, 0, 0], [0, top + .2, 0]], col.Q, .9)];
    const front = [seg([...Array(161).keys()].map(i => { const a = e0 + (Math.PI - 2 * e0) * i / 160; return [R * Math.cos(a), c + R * Math.sin(a), 0]; }), col.ink, .75)];
    gl.bindBuffer(gl.ARRAY_BUFFER, lineV.b); gl.bufferSubData(gl.ARRAY_BUFFER, 0, new Float32Array(L));
    const lines = parts => { const u = use(lineP); gl.bindVertexArray(lineV.v); for (const [at, m, k, a] of parts) { gl.uniform3fv(u.K, k); gl.uniform1f(u.a, a); gl.drawArrays(gl.LINE_STRIP, at, m); } };
    lines(behind);
    let u = use(dotP); gl.uniform3fv(u.J, col.J); gl.uniform3fv(u.P, col.P); gl.uniform3fv(u.Q, col.Q); gl.uniform3fv(u.G, col.ground); gl.uniform1f(u.px, dpr * Math.max(3.2, Math.min(8, scale / 21))); gl.bindVertexArray(cloudV.v); gl.drawArrays(gl.POINTS, 0, n);
    u = use(ballP); gl.uniform3fv(u.K, col.shell); gl.uniform3fv(u.E, eye); gl.uniform1f(u.R, R); gl.uniform1f(u.c, c); gl.uniform1f(u.rim, col.night ? .5 : .22); gl.bindVertexArray(ballV.v); gl.drawArrays(gl.TRIANGLES, 0, U * W * 6);
    lines(front);
    label('#ax-spin', [f * 1.1, 0, 0], 0, 3); label('#ax-asym', [0, 0, f * 1.1], 0, 3); label('#ax-charge', [0, top + .2, 0], 0, -$('#ax-charge').offsetHeight - 1);
  }

  const say = () => { word.textContent = b < -.005 ? 'anti–de Sitter space' : b > .005 ? 'de Sitter space' : 'flat space, close to our universe'; slider.setAttribute('aria-valuetext', `${b.toFixed(2)}, ${word.textContent}`); };
  const set = v => { b = Math.abs(v) < .045 ? 0 : v; say(); dirty = true; };
  let intro = calm.matches ? null : performance.now();
  if (calm.matches) { slider.value = -1; set(-1); }
  slider.addEventListener('input', () => { intro = null; set(+slider.value); });

  let held = null;
  canvas.addEventListener('pointerdown', e => { held = [e.clientX, e.clientY]; drift = false; canvas.setPointerCapture(e.pointerId); });
  canvas.addEventListener('pointermove', e => { if (!held) return; yaw += (e.clientX - held[0]) * .008; pitch = Math.max(.02, Math.min(.8, pitch + (e.clientY - held[1]) * .006 * (e.pointerType === 'touch' ? 0 : 1))); held = [e.clientX, e.clientY]; dirty = true; $('.hint').classList.add('done'); });
  for (const t of ['pointerup', 'pointercancel']) canvas.addEventListener(t, () => { held = null; });
  canvas.addEventListener('keydown', e => { const d = { ArrowLeft: [-.1, 0], ArrowRight: [.1, 0], ArrowUp: [0, .08], ArrowDown: [0, -.08] }[e.key]; if (!d) return; e.preventDefault(); drift = false; yaw += d[0]; pitch = Math.max(.02, Math.min(.8, pitch + d[1])); dirty = true; });

  let seen = true, last = 0;
  new IntersectionObserver(([e]) => { seen = e.isIntersecting; }).observe(canvas);
  new ResizeObserver(() => { dirty = true; }).observe(canvas);
  matchMedia('(prefers-color-scheme: dark)').addEventListener('change', () => { colors(); themeWord(); });
  addEventListener('themechange', colors);
  document.fonts?.ready.then(() => { dirty = true; });

  requestAnimationFrame(function loop(now) {
    const dt = Math.min(50, now - last); last = now;
    if (seen && !document.hidden) {
      if (intro !== null) {                                 // once, on opening: the constant goes from positive to negative
        const t = Math.min(1, Math.max(0, (now - intro - 500) / 5200)), s = t * t * (3 - 2 * t); b = .7 - 1.7 * s; slider.value = b; say(); dirty = true; if (t === 1) intro = null;
      }
      if (drift) { yaw += dt * 5.5e-5; dirty = true; }
      if (dirty) { dirty = false; draw(); }
    }
    requestAnimationFrame(loop);
  });
}

// the second picture is loaded when the reader comes near it
new IntersectionObserver(([e], o) => { if (e.isIntersecting) { o.disconnect(); import('./meissner.js'); } }, { rootMargin: '700px' }).observe($('.field'));

const button = $('#theme');
const isNight = () => root.dataset.theme ? root.dataset.theme === 'night' : matchMedia('(prefers-color-scheme: dark)').matches;
function themeWord() {
  const night = isNight();
  $('.to-day').classList.toggle('on', night); $('.to-night').classList.toggle('on', !night);
  button.title = night ? 'Switch to the day colors' : 'Switch to the night colors'; button.setAttribute('aria-label', button.title);
}
button.addEventListener('click', () => { root.dataset.theme = isNight() ? 'day' : 'night'; try { localStorage.setItem('theme', root.dataset.theme); } catch {} themeWord(); dispatchEvent(new Event('themechange')); });
themeWord();
