// The second picture: a rotating black hole in a magnetic field, drawn by following the light of every pixel back through the curved space.
// The formulas are in field.js. Pass 1 (only if something changed) follows the rays and stores what they meet; pass 2 (every frame) colors it.
import { hole, spacing, innerEdge, WIDTH } from './field.js';

const TRACE = `
uniform vec2 size, middle; uniform float scale, D, inc, az, M, a, rp, Mr, ar, s, flatten, rin, rout, far;
layout(location=0) out vec4 glow; layout(location=1) out vec4 hit1; layout(location=2) out vec4 hit2; layout(location=3) out vec4 sky;
const float PI = 3.14159265;
float label(float r, float u){ float s2 = max(0., 1.-u*u), a2 = a*a, d = r*r-2.*M*r+a2, q = r*r+a2; return sqrt(s2*max(0., (q*q-d*a2*s2-4.*M*a2*r)/(r*r+a2*u*u))); }
vec2 where(vec3 m, float w){                                // r and cos(theta); with straight light the picture is the flat one of the small cut
  float R = 1./w, u = clamp(m.z/length(m), -1., 1.); if (flatten == 0.) return vec2(R, u);
  float z = R*u, k = .5*(R*R-flatten*flatten), r = sqrt(max(1e-6, k+sqrt(k*k+flatten*flatten*z*z))); return vec2(r, clamp(z/r, -1., 1.)); }
float erf1(float x){ return sign(x)*sqrt(1.-exp(-1.2732395*x*x)); }
vec2 turn(vec2 v, float f){ float c = cos(f), q = sin(f); return vec2(v.x*c-v.y*q, v.x*q+v.y*c); }
void main(){
  vec2 px = (gl_FragCoord.xy-middle*size)*scale/size.y;
  vec3 pos = vec3(sin(inc)*cos(az), sin(inc)*sin(az), cos(inc)), rt = vec3(-sin(az), cos(az), 0.), up = cross(pos, rt); // the viewer looks at the center
  vec3 d = normalize(-pos + px.x*rt + px.y*up), n = pos; float dn = dot(d, n); vec3 v = D*(d-dn*n);
  float a2 = ar*ar, L = -(n.x*v.y-n.y*v.x), v2 = dot(v,v), N = v2-a2*n.z*n.z, K = N-2.*ar*L+a2, q = a2-ar*L, w = 1./D;
  #define ACC(w) (2.*q*(w)*(1.+q*(w)*(w))-K*(w)*(1.-3.*Mr*(w)+2.*a2*(w)*(w)))
  #define SPIN(w) (ar*((1.+q*(w)*(w))/(1.-2.*Mr*(w)+a2*(w)*(w))-1.))
  float W = (1.+q*w*w)*(1.+q*w*w)-(1.-2.*Mr*w+a2*w*w)*K*w*w, dw = -sign(dn)*sqrt(max(0.,W)), f2 = 0., wcap = .9985/rp, path = 0., angle = 0., speed = sqrt(v2);
  glow = vec4(0.); hit1 = hit2 = sky = vec4(0.); int hits = 0, meet = 0;
  vec2 X = n.xy*label(D, n.z)/max(1e-6, length(n.xy)), at0 = where(n, w); float w0 = .0085, hold = sqrt(max(0., 1.-pow(a/rp, 2.)));
  for (int i=0; i<230; i++) {
    float r = 1./w, dl = min(.075/sqrt(v2+.05), .045/max(.1,abs(dw))); if (r < 14. || dw > 0.) dl = min(dl, max(.2, (r-6.)*.55)*w*w);
    vec3 n1 = vec3(0.,0.,a2*n.z)-(N+2.*a2*n.z*n.z)*n; float k1 = ACC(w);
    float wm = w+.5*dl*dw+.125*dl*dl*k1; vec3 nm = n+.5*dl*v+.125*dl*dl*n1; float k2 = ACC(wm); vec3 n2 = vec3(0.,0.,a2*nm.z)-(N+2.*a2*nm.z*nm.z)*nm;
    float we = w+dl*dw+.5*dl*dl*k2; vec3 ne = n+dl*v+.5*dl*dl*n2; float k3 = ACC(we); vec3 n3 = vec3(0.,0.,a2*ne.z)-(N+2.*a2*ne.z*ne.z)*ne;
    if (we > wcap) break;
    vec2 at1 = where(ne, max(we, 1e-4)); if (at1.x < rp*1.001) break;
    float f3 = f2-dl/6.*(SPIN(w)+4.*SPIN(wm)+SPIN(we));
    if (n.z*ne.z < 0. && meet++ < 3) {                       // the first and the second meeting with the plane of the gas are stored apart
      float t = n.z/(n.z-ne.z), Rc = 1./mix(w, we, t), rc = sqrt(max(1e-6, Rc*Rc-flatten*flatten));
      if (rc > rin && rc < rout) {
        vec2 p = rc*turn(normalize(mix(n.xy, ne.xy, t)), mix(f2, f3, t)); float x = sqrt(M/(rc*rc*rc)), om = sqrt(M)/(pow(rc,1.5)+a*sqrt(M));
        float g = sqrt(max(0., 1.-3.*M/rc+2.*a*x))/((1.+a*x)*(1.-om*L));
        vec4 h = vec4(p, clamp(g, 0., 3.), 1.); if (meet==1) hit1 = h; else if (hit2.w==0.) hit2 = h; hits++;
      }
    }
    if (we <= 0.) { float t = w/(w-we); vec3 e = mix(n, ne, t); sky = vec4(normalize(vec3(turn(e.xy, mix(f2,f3,t)), e.z)), 1.); break; }
    path += dl/(w*max(we, 1e-4)); angle += speed*dl; vec2 X0 = X, a0 = at0; vec3 m0 = n; float v0 = w;
    for (int half_=0; half_<2; half_++) {                   // the step in two halves, for the threads
      vec3 m1 = half_==0 ? nm : ne; float v1 = half_==0 ? wm : we, f1 = half_==0 ? f2+(f3-f2)*.5 : f3; vec2 a1 = half_==0 ? where(nm, wm) : at1;
      vec2 X1 = turn(m1.xy, f1)/max(1e-6, length(m1.xy))*label(a1.x, a1.y), xv = X1-X0;
      if (min(a0.x, a1.x) < 7.) {
        vec2 id = (floor(dot(.5*(X0+X1), rt.xy)/s)+.5)*s*rt.xy, x0 = X0-id; float q0 = length(id), tt = clamp(-dot(x0, xv)/max(1e-9, dot(xv, xv)), 0., 1.), rm = mix(a0.x, a1.x, tt), um = clamp(mix(a0.y, a1.y, tt), -.99999, .99999);
        float fade = smoothstep(5.6, 3., abs(rm*um))*smoothstep(${WIDTH.toFixed(2)}, ${(WIDTH - .5).toFixed(2)}, q0)*smoothstep(4.6, 3.7, angle);
        if (fade > 0. && q0 > 0.) {
          float s2 = 1.-um*um, S = rm*rm+a*a*um*um, A2 = rm*rm+a*a, De = max(0., A2-2.*M*rm), B2 = A2*A2-De*a*a*s2, red = sqrt(De*S/B2)/max(.05, 1.-2.*M*a*rm/B2*L*step(1e-6, Mr));
          float th = acos(um), e = .02, lo = max(rp, rm-e), lr = (label(rm+e,um)-label(lo,um))/(rm+e-lo), lt = (label(rm,cos(th+e))-label(rm,cos(th-e)))/(2.*e);
          float sr = max(.05, sqrt((lr*lr*A2+lt*lt)/S)), sf = q0/max(.02, sqrt(A2*s2)), len = dl*.5/(v0*max(v1, 1e-4));
          vec2 h = id/q0, e0 = vec2(dot(x0,h)/sr, (h.x*x0.y-h.y*x0.x)/sf), ev = vec2(dot(xv,h)/sr, (h.x*xv.y-h.y*xv.x)/sf);
          float A = max(1e-7, dot(ev,ev)), t = -dot(e0,ev)/A, d2 = dot(e0+t*ev, e0+t*ev), rA = sqrt(A), wd = max(w0, .62*far*path), sum = 0.;
          for (int m=0; m<2; m++) { float ww = m==0 ? wd : .042; sum += (m==0 ? 1. : .05*wd/w0)*exp(-d2/(ww*ww))*(erf1((1.-t)*rA/ww)+erf1(t*rA/ww))*min(8., len/rA)*w0/wd; }
          float in_ = smoothstep(-.09, .09, hold-q0); sum *= 1.5*fade*red*smoothstep(.14, .52, red); vec2 g = sum*vec2(in_, 1.-in_);   // in_: the horizon holds the line
          if (hits==0) glow.xy += g; else glow.zw += g;
        }
      }
      X0 = X1; a0 = a1; m0 = m1; v0 = v1;
    }
    dw += dl/6.*(k1+4.*k2+k3); v += dl/6.*(n1+4.*n2+n3); w = we; n = ne; f2 = f3; X = X0; at0 = at1;
  }
}`;

const SHADE = `
uniform sampler2D T0, T1, T2, T3; uniform vec2 size; uniform float time, rin, rout, M, a, gas, quiet; out vec4 o;
float h1(vec3 p){ p = fract(p*vec3(.1031,.1030,.0973)); p += dot(p, p.yxz+33.33); return fract((p.x+p.y)*p.z); }
float noise(vec3 p){ vec3 i = floor(p), f = fract(p); f = f*f*(3.-2.*f); vec2 e = vec2(0.,1.);
  return mix(mix(mix(h1(i),h1(i+e.yxx),f.x),mix(h1(i+e.xyx),h1(i+e.yyx),f.x),f.y),mix(mix(h1(i+e.xxy),h1(i+e.yxy),f.x),mix(h1(i+e.xyy),h1(i+e.yyy),f.x),f.y),f.z); }
vec3 heat(float t){                                         // color of a glowing body, t = 1 is about 6500 K
  t = clamp(t, 0., 2.2); return t < 1. ? mix(vec3(1., .30, .06), vec3(1., .66, .33), t) : mix(vec3(1., .66, .33), vec3(.95, .97, 1.1), min(1., (t-1.)*1.1)); }
float streaks(float r, float f){ vec2 c = vec2(cos(f), sin(f)); return .5*noise(vec3(c*1.1*r, r*4.))+.3*noise(vec3(c*1.6*r+9., r*13.))+.3*noise(vec3(c*1.2+3., r*38.)); }
vec4 disk(vec4 h){                                          // light and opacity
  if (h.w < .5) return vec4(0.);
  vec2 p = h.xy/h.w; float g = h.z/h.w, r = length(p), f = atan(p.y, p.x), om = sqrt(M)/(pow(r,1.5)+a*sqrt(M)), T = 26.;
  float x = max(0., 1.-sqrt(rin/r)), prof = pow(rin/r, .75)*pow(x, .25)/.488, k = time/T, k1 = fract(k), k2 = fract(k+.5);
  float d = mix(streaks(r, f-om*T*(k1-.5)), streaks(r+7.31, f-om*T*(k2-.5)), abs(1.-2.*k1));
  float body = smoothstep(rout, rout*.42, r)*smoothstep(0., .02, x); d = smoothstep(.15, .95, d);
  float t = prof*g, lum = 2.3*pow(t, 3.2)*(.25+1.1*d);
  return vec4(heat(.95*t)*lum, 1.)*body*vec4(vec3(1.), .8+.17*d); }
vec3 stars(vec3 d){
  vec3 c = vec3(0.); for (float m=0.; m<3.; m++) { float k = 26.+m*31.; vec3 p = d*k, i = floor(p), f = fract(p)-.5; float h = h1(i+m*17.3);
    if (h > .86) { vec3 off = vec3(h1(i+1.7), h1(i+5.1), h1(i+9.4))*.6-.3; float e = length(f-off)/k, b = pow(h1(i+3.3), 7.)*2.6+.12; c += b*exp(-e*e*5.5e5)*mix(vec3(1.,.86,.72), vec3(.8,.88,1.), h1(i+2.2)); } }
  float band = exp(-14.*pow(dot(d, normalize(vec3(.42,.25,.87))),2.)); return c+vec3(.030,.031,.036)*band*(.35+noise(d*5.)*noise(d*13.+4.)*2.6); }
vec3 one(vec2 q){
  vec4 g = texture(T0,q), s = texture(T3,q), d1 = disk(texture(T1,q))*gas, d2 = disk(texture(T2,q))*gas;
  vec3 white = vec3(1.,.985,.95)*1.9, steel = vec3(.40,.48,.57)*1.05;
  vec3 back = s.w > .5 ? stars(normalize(s.xyz)) : vec3(0.);
  return d1.rgb+g.x*white+g.y*steel+(1.-d1.a)*(g.z*white+g.w*steel+d2.rgb+(1.-d2.a)*back); }
void main(){ vec2 e = .25/size, q = gl_FragCoord.xy/size; vec3 c = vec3(0.); for (float i=-1.; i<2.; i+=2.) for (float j=-1.; j<2.; j+=2.) c += min(vec3(6.), one(q+e*vec2(i,j))); o = vec4(c*.25, 1.); }`;

const BLUR = 'uniform sampler2D T; uniform vec2 dir; out vec4 o; in vec2 q; void main(){ vec3 c = vec3(0.); float W = 0.; for (float i=-8.; i<=8.; i++) { float w = exp(-i*i/22.); W += w; c += w*max(vec3(0.), texture(T, q+dir*i).rgb); } o = vec4(c/W, 1.); }';
const LAST = `uniform sampler2D T, G; in vec2 q; out vec4 o; void main(){ vec3 c = texture(T,q).rgb, b = texture(G,q).rgb; c += .20*b; c = 1.-exp(-1.25*c); c = pow(c, vec3(.88));
  float n = fract(sin(dot(gl_FragCoord.xy, vec2(12.9898,78.233)))*43758.5453); o = vec4(c+(n-.5)/255., 1.); }`;

export function mount(canvas, state, changed = () => {}) {
  const gl = canvas.getContext('webgl2', { antialias: false, alpha: false, powerPreference: 'high-performance' });
  if (!gl || !gl.getExtension('EXT_color_buffer_float') && !gl.getExtension('EXT_color_buffer_half_float')) return null;
  const VERT = 'out vec2 q; void main(){ vec2 p = vec2(gl_VertexID==1?3.:-1., gl_VertexID==2?3.:-1.); q = .5*p+.5; gl_Position = vec4(p,0.,1.); }';
  const program = f => {
    const p = gl.createProgram(); for (const [t, src] of [[gl.VERTEX_SHADER, VERT], [gl.FRAGMENT_SHADER, f]]) { const s = gl.createShader(t); gl.shaderSource(s, '#version 300 es\nprecision highp float; precision highp int;\n' + src); gl.compileShader(s); if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); gl.attachShader(p, s); }
    gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    const u = {}; for (let i = 0; i < gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS); i++) { const n = gl.getActiveUniform(p, i).name; u[n] = gl.getUniformLocation(p, n); } return { p, u };
  };
  const P = { trace: program(TRACE), shade: program(SHADE), blur: program(BLUR), last: program(LAST) };
  const buffer = count => ({ count, w: 0, h: 0, t: [], f: gl.createFramebuffer() });
  const fit = (b, w, h) => {
    if (b.w === w && b.h === h) return; b.t.forEach(t => gl.deleteTexture(t)); b.w = w; b.h = h; gl.bindFramebuffer(gl.FRAMEBUFFER, b.f);
    b.t = [...Array(b.count)].map((_, i) => { const t = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, t); gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA16F, w, h); for (const [k, v] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, k, v); gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0 + i, gl.TEXTURE_2D, t, 0); return t; });
    gl.drawBuffers(b.t.map((_, i) => gl.COLOR_ATTACHMENT0 + i));
  };
  const quick = buffer(4), fine = buffer(4), light = buffer(1), g1 = buffer(1), g2 = buffer(1); gl.bindVertexArray(gl.createVertexArray());
  const on = (b, prog) => { gl.bindFramebuffer(gl.FRAMEBUFFER, b ? b.f : null); gl.viewport(0, 0, b ? b.w : canvas.width, b ? b.h : canvas.height); gl.useProgram(prog.p); return prog.u; };
  const tex = (u, list) => list.forEach(([name, t], i) => { gl.activeTexture(gl.TEXTURE0 + i); gl.bindTexture(gl.TEXTURE_2D, t); gl.uniform1i(u[name], i); });
  const draw = () => gl.drawArrays(gl.TRIANGLES, 0, 3);

  const D = 15; let shown = null, dirty = true, row = -1, share = .8, time = 0, H = hole(0), slow = 0, size = [0, 0], blend = 1;
  const cssSize = () => { const r = canvas.getBoundingClientRect(); return [Math.max(2, r.width), Math.max(2, r.height)]; };
  function follow(b, from = 0, to = b.h) {                  // rows from..to of the picture
    const u = on(b, P.trace), v = state.view(size[0], size[1]); H = hole(Math.min(state.j, .9997));
    gl.uniform2f(u.size, b.w, b.h); gl.uniform2f(u.middle, v.x, v.y); gl.uniform1f(u.scale, v.scale / D); gl.uniform1f(u.far, v.scale / D / b.h);
    const c = { D, inc: state.inc, az: state.az, M: H.M, a: H.a, rp: H.rp, Mr: state.bend ? H.M : 0, ar: state.bend ? H.a : 0, s: spacing(state.B), flatten: state.bend ? 0 : H.a, rin: Math.max(H.rp * 1.002, innerEdge(H)), rout: 6 }; for (const k in c) gl.uniform1f(u[k], c[k]);
    gl.enable(gl.SCISSOR_TEST); gl.scissor(0, from, b.w, to - from); draw(); gl.disable(gl.SCISSOR_TEST);
  }
  function shade(from, alpha) {
    if (alpha < 1) { gl.enable(gl.BLEND); gl.blendColor(0, 0, 0, alpha); gl.blendFunc(gl.CONSTANT_ALPHA, gl.ONE_MINUS_CONSTANT_ALPHA); }
    const u = on(light, P.shade); tex(u, from.t.map((t, i) => ['T' + i, t])); gl.uniform2f(u.size, light.w, light.h); gl.uniform1f(u.time, time); gl.uniform1f(u.rin, Math.max(H.rp * 1.002, innerEdge(H))); gl.uniform1f(u.rout, 6); gl.uniform1f(u.M, H.M); gl.uniform1f(u.a, H.a); gl.uniform1f(u.gas, state.gas ? 1 : 0); draw(); gl.disable(gl.BLEND);
  }
  function paint() {
    shade(shown, 1); if (blend < 1) shade(fine, blend * blend * (3 - 2 * blend)); let u;
    u = on(g1, P.blur); tex(u, [['T', light.t[0]]]); gl.uniform2f(u.dir, 1.4 / g1.w, 0); draw(); u = on(g2, P.blur); tex(u, [['T', g1.t[0]]]); gl.uniform2f(u.dir, 0, 1.4 / g1.h); draw();
    u = on(null, P.last); tex(u, [['T', light.t[0]], ['G', g2.t[0]]]); draw();
  }
  function resize() {
    size = cssSize(); const dpr = Math.min(devicePixelRatio || 1, 2), most = 2.1e6, k = Math.min(dpr, Math.sqrt(most / (size[0] * size[1]))), w = Math.round(size[0] * k), h = Math.round(size[1] * k);
    if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; fit(light, w, h); fit(g1, Math.ceil(w / 5), Math.ceil(h / 5)); fit(g2, Math.ceil(w / 5), Math.ceil(h / 5)); dirty = true; }
  }
  const api = {
    H: () => H, share: () => share, stats: { frames: 0 }, change: () => { dirty = true; },
    frame(dt, moving) {                                      // called for every frame while the picture is on the screen
      resize(); if (state.gas && moving) time += dt / 1000;
      if (dirty) {
        slow = slow * .8 + dt * .2; if (slow > 30) share = Math.max(.28, share * .94); else if (slow < 19) share = Math.min(1, share * 1.03);
        const k = share * Math.min(1, Math.sqrt(1.5e6 / (canvas.width * canvas.height))); fit(quick, Math.max(8, Math.round(canvas.width * k / 16) * 16), Math.max(8, Math.round(canvas.height * k / 16) * 16));
        follow(quick); shown = quick; dirty = false; row = 0; blend = 1; canvas.dataset.detail = share.toFixed(2);
      } else if (row >= 0) {                                 // at rest: the same picture with more pixels, a strip in every frame
        const up = Math.min(2, Math.sqrt(3e6 / (canvas.width * canvas.height))); fit(fine, Math.round(canvas.width * up), Math.round(canvas.height * up));
        const rows = Math.max(8, Math.ceil(fine.h / Math.ceil(fine.w * fine.h / 3.2e5 / Math.max(.3, share)))), to = Math.min(fine.h, row + rows); follow(fine, row, to); row = to; if (to === fine.h) { row = -1; blend = 0; }
      } else if (blend < 1) { blend = Math.min(1, blend + dt / 260); if (blend === 1) shown = fine; }
      else if (!(state.gas && moving)) return false;
      paint(); api.stats.frames++; return true;
    },
    done: () => row < 0 && !dirty && blend === 1, pixels: () => { gl.bindFramebuffer(gl.FRAMEBUFFER, null); }
  };
  return api;
}
