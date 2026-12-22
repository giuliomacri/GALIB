/* Librations of the Galilean satellites: browser computations.
   Macrì & Casotto (2026), A&A. Data: doi:10.5281/zenodo.21440076 */
'use strict';

const PI = Math.PI, TWO_PI = 2 * Math.PI, D2R = PI / 180, R2D = 180 / PI;
const J2000_MS = Date.UTC(2000, 0, 1, 12, 0, 0);
const SATS = ['io', 'europa', 'ganymede', 'callisto'];
const NAMES = { io: 'Io', europa: 'Europa', ganymede: 'Ganymede', callisto: 'Callisto' };
const PARAMS = ['rho', 'iotasigma', 'tau'];
const PLABEL = { rho: 'ρ', iotasigma: 'ισ', tau: 'τ' };
const PCOLOR = { rho: '#a2142f', iotasigma: '#0072bd', tau: '#7e2f8e' };
const C_SPIN = '#0072bd', C_ORBIT = '#d95319', C_POLE = '#1d1d1f';
const REDUCED = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;

const $ = (id) => document.getElementById(id);
const state = { sat: 'io', t: 0, playing: !REDUCED, speed: 365.25, win: 7305, parSpec: 'tau', parTab: 'rho',
                sortKey: 'j', sortDir: 1, filter: '', hlTerm: null, camAz: -0.9, camEl: 0.42, unit: 'urad', scale: 'exag' };
// display units of the libration angles; displacements on the surface use the radii of Table 1 of the paper
const UNITS = { urad: { k: 1e6, lab: 'µrad', dec: 2 }, arcsec: { k: 180 / Math.PI * 3600, lab: 'arcsec', dec: 3 } };
const toUnit = (rad) => rad * UNITS[state.unit].k;
const unitLab = () => UNITS[state.unit].lab;
const metres = (rad, sat = state.sat) => rad * DATA.satellites[sat].radius_km * 1e3;
function fmtMetres(m) { const a = Math.abs(m); return fmtNum(m, a >= 100 ? 0 : a >= 10 ? 1 : 2); }
let DATA = null;
const MODEL = {};       // per satellite: prepared series
const ORBIT = {};       // per satellite: {t0, dt, n, xy: Float32Array} or null
const PATHS = {};       // per satellite: precomputed full-span paths
const TEX = {};         // per satellite: surface map {w, h, px} once loaded, 'loading' or null

/* ------------------------------------------------------------------ time */
function tdToDate(td) { return new Date(J2000_MS + td * 86400000); }
function dateToTd(d) { return (d.getTime() - J2000_MS) / 86400000; }
const pad = (n, w = 2) => String(n).padStart(w, '0');
function fmtDate(td, withTime = true) {
  const d = tdToDate(td);
  const s = `${pad(d.getUTCFullYear(), 4)}-${pad(d.getUTCMonth() + 1)}-${pad(d.getUTCDate())}`;
  return withTime ? `${s} ${pad(d.getUTCHours())}:${pad(d.getUTCMinutes())}` : s;
}
function parseDate(str) {
  const m = String(str).trim().match(/^(\d{4})-(\d{1,2})-(\d{1,2})(?:[ T](\d{1,2}):(\d{2}))?$/);
  if (!m) return null;
  const d = new Date(Date.UTC(+m[1], +m[2] - 1, +m[3], m[4] ? +m[4] : 0, m[5] ? +m[5] : 0));
  d.setUTCFullYear(+m[1]);
  return isNaN(d) ? null : dateToTd(d);
}

/* ----------------------------------------------------------------- model */
function prepare(sat) {
  const S = DATA.satellites[sat];
  const M = { S, iota: S.mean.iota_deg * D2R, P: {} };
  for (const p of PARAMS) {
    const P = S.params[p], n = P.terms.length;
    const s = new Float64Array(n), w = new Float64Array(n), ph = new Float64Array(n);
    P.terms.forEach((t, k) => { s[k] = t.s * 1e-6; w[k] = TWO_PI / t.Tr; ph[k] = t.phr; });
    M.P[p] = { s, w, ph, a: P.poly_urad.map((x) => x * 1e-6), n };
  }
  const R = S.R_PI;                // columns: Laplace-frame axes in the ICRF
  M.RPI = R;
  M.span = S.span_days;
  return M;
}

// value of a libration parameter (rad); terms with |w| > wmax go to `fast` (sum of amplitudes)
function paramAt(P, td, wmax = Infinity, out = null) {
  const c = td / 36525;
  let v = P.a[0] + P.a[1] * c + P.a[2] * c * c, fast = 0;
  for (let k = 0; k < P.n; k++) {
    if (P.w[k] > wmax) { fast += P.s[k]; continue; }
    v += P.s[k] * Math.sin(P.w[k] * td + P.ph[k]);
  }
  if (out) out.fast = fast;
  return v;
}

function laplaceEuler(M, td) {
  const m = M.S.mean;
  const rho = paramAt(M.P.rho, td), isg = paramAt(M.P.iotasigma, td), tau = paramAt(M.P.tau, td);
  const sig = isg / M.iota;
  const Ob = (m.Omega0_deg + m.Omegadot_deg_day * td) * D2R;
  const ub = (m.u0_deg + m.udot_deg_day * td) * D2R;
  return { rho, isg, tau, thp: M.iota + rho, fp: Ob + sig, psp: ub + PI - sig + tau };
}

// R(phi, theta, psi) = Rz(psi) Rx(theta) Rz(phi), rows as in Appendix C of the paper
function R313(f, t, p) {
  const cf = Math.cos(f), sf = Math.sin(f), ct = Math.cos(t), st = Math.sin(t), cp = Math.cos(p), sp = Math.sin(p);
  return [[cp * cf - sp * ct * sf, cp * sf + sp * ct * cf, st * sp],
          [-sp * cf - cp * ct * sf, -sp * sf + cp * ct * cf, st * cp],
          [st * sf, -st * cf, ct]];
}
function icrf(M, E) {
  const A = R313(E.fp, E.thp, E.psp), B = M.RPI;   // R^I_B = R^P_B (R^P_I)^T
  const R = [[0, 0, 0], [0, 0, 0], [0, 0, 0]];
  for (let i = 0; i < 3; i++) for (let j = 0; j < 3; j++) R[i][j] = A[i][0] * B[j][0] + A[i][1] * B[j][1] + A[i][2] * B[j][2];
  const phi = Math.atan2(R[2][0], -R[2][1]), theta = Math.acos(Math.max(-1, Math.min(1, R[2][2]))), psi = Math.atan2(R[0][2], R[1][2]);
  const mod = (x) => ((x % TWO_PI) + TWO_PI) % TWO_PI;
  return { ra: mod(phi - PI / 2), dec: PI / 2 - theta, W: mod(psi) };
}

// spin axis in the Laplace frame, as polar coordinates (angle = phi' - 90 deg, radius = theta')
function spinPolar(M, td) {
  const thp = M.iota + paramAt(M.P.rho, td);
  const sig = paramAt(M.P.iotasigma, td) / M.iota;
  const m = M.S.mean;
  const fp = (m.Omega0_deg + m.Omegadot_deg_day * td) * D2R + sig;
  return { ang: fp - PI / 2, r: thp };
}
// orbit normal in the Laplace frame (unit-vector components x, y), linear interpolation
function orbitAt(sat, td) {
  const O = ORBIT[sat];
  if (!O) return null;
  let u = (td - O.t0) / O.dt, k = Math.floor(u);
  if (k < 0) { k = 0; u = 0; } else if (k >= O.n - 1) { k = O.n - 2; u = O.n - 1; }
  const f = u - k, x = O.xy[2 * k] * (1 - f) + O.xy[2 * k + 2] * f, y = O.xy[2 * k + 1] * (1 - f) + O.xy[2 * k + 3] * f;
  const s = Math.hypot(x, y);
  return { ang: Math.atan2(y, x), r: Math.asin(Math.min(1, s)) };
}

/* ------------------------------------------------------------- utilities */
function niceTicks(lo, hi, n = 5) {
  const span = hi - lo || Math.abs(hi) || 1, step0 = span / n, mag = Math.pow(10, Math.floor(Math.log10(step0)));
  const err = step0 / mag, step = (err >= 7.5 ? 10 : err >= 3.5 ? 5 : err >= 1.5 ? 2 : 1) * mag;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + step * 1e-9; v += step) out.push(Math.abs(v) < step * 1e-9 ? 0 : v);
  return { ticks: out, step };
}
function fmtTick(v, step) {
  const d = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
  return v.toFixed(Math.min(d, 6)).replace('-', '−');
}
function fmtNum(v, d) { return v.toFixed(d).replace('-', '−'); }
function svgEl(tag, attrs, parent) {
  const e = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const k in attrs) e.setAttribute(k, attrs[k]);
  if (parent) parent.appendChild(e);
  return e;
}
function setupCanvas(cv, aspect) {
  const w = cv.parentElement.clientWidth, h = Math.round(w * aspect), dpr = window.devicePixelRatio || 1;
  if (cv.width !== Math.round(w * dpr) || cv.height !== Math.round(h * dpr)) {
    cv.width = Math.round(w * dpr); cv.height = Math.round(h * dpr); cv.style.height = h + 'px';
  }
  const ctx = cv.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  return { ctx, w, h };
}
const SYM = { nu: 'ν', Psi: 'Ψ', kappa: 'κ', varpi: 'ϖ', Omega: 'Ω', L: 'L' };
function fmtId(id) {
  if (!id) return '';
  const re = /([+-]?)(\d*)(L_Sun|L_\d|nu|Psi|kappa|varpi_\d|Omega_\d)/g;
  let m, out = '', first = true;
  while ((m = re.exec(id))) {
    const sign = m[1] === '-' ? '−' : '+';
    out += first ? (m[1] === '-' ? '−' : '') : ` ${sign} `;
    first = false;
    if (m[2]) out += `<span class="up">${m[2]}</span>`;
    const [base, sub] = m[3].split('_');
    out += SYM[base] + (sub ? `<sub>${sub === 'Sun' ? '☉' : sub}</sub>` : '');
  }
  return out;
}

/* ------------------------------------------------------------ full paths */
function buildPaths(sat) {
  const M = MODEL[sat], [t0, t1] = M.span, N = 9000;
  const spin = new Float32Array(2 * N);
  let rmax = 0;
  for (let k = 0; k < N; k++) {
    const td = t0 + (t1 - t0) * k / (N - 1), s = spinPolar(M, td);
    spin[2 * k] = s.r * Math.cos(s.ang); spin[2 * k + 1] = s.r * Math.sin(s.ang);
    rmax = Math.max(rmax, s.r);
  }
  let orbit = null;
  const O = ORBIT[sat];
  if (O) {
    // box average over `step` samples: smooths the short-period wobble for the 600-year overview
    const step = Math.max(1, Math.floor(O.n / 6000)), n = Math.floor(O.n / step);
    orbit = new Float32Array(2 * n);
    for (let k = 0; k < n; k++) {
      let x = 0, y = 0;
      for (let q = k * step; q < (k + 1) * step; q++) { x += O.xy[2 * q]; y += O.xy[2 * q + 1]; }
      x /= step; y /= step;
      const s = Math.hypot(x, y), r = Math.asin(Math.min(1, s));
      orbit[2 * k] = x / s * r; orbit[2 * k + 1] = y / s * r;
      rmax = Math.max(rmax, r);
    }
  }
  let rmaxOrbit = 0, epsMax = 0;
  if (O) {
    for (let k = 0; k < N; k += 3) {
      const td = t0 + (t1 - t0) * k / (N - 1), s = spinPolar(M, td), o = orbitAt(sat, td);
      rmaxOrbit = Math.max(rmaxOrbit, o.r);
      epsMax = Math.max(epsMax, Math.hypot(s.r * Math.cos(s.ang) - o.r * Math.cos(o.ang), s.r * Math.sin(s.ang) - o.r * Math.sin(o.ang)));
    }
  }
  PATHS[sat] = { spin, orbit, rmax, rmaxOrbit, epsMax };
}

/* ------------------------------------------------------------- polar plot */
function drawPolar() {
  const { ctx, w, h } = setupCanvas($('polar'), 1);
  const M = MODEL[state.sat], P = PATHS[state.sat];
  const cx = w / 2, cy = h / 2, R = Math.min(w, h) / 2 - 30;
  const rmaxDeg = P.rmax * R2D * 1.04, { ticks, step } = niceTicks(0, rmaxDeg, 4);
  const rTop = ticks[ticks.length - 1] >= rmaxDeg ? ticks[ticks.length - 1] : ticks[ticks.length - 1] + step;
  const sc = R / (rTop * D2R);
  ctx.clearRect(0, 0, w, h);
  // grid
  ctx.lineWidth = 1; ctx.strokeStyle = '#e4e4e9'; ctx.fillStyle = '#86868b'; ctx.font = '11px ' + getComputedStyle(document.body).fontFamily;
  const rings = ticks.filter((v) => v > 0).concat(ticks[ticks.length - 1] < rTop ? [rTop] : []);
  for (const v of rings) {
    ctx.beginPath(); ctx.arc(cx, cy, v * D2R * sc, 0, TWO_PI); ctx.stroke();
  }
  for (let a = 0; a < 360; a += 30) {
    const ar = a * D2R;
    ctx.beginPath(); ctx.moveTo(cx, cy); ctx.lineTo(cx + R * Math.cos(ar), cy - R * Math.sin(ar)); ctx.stroke();
  }
  ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
  for (let a = 0; a < 360; a += 90) {
    const ar = a * D2R;
    ctx.fillText(a + '°', cx + (R + 16) * Math.cos(ar), cy - (R + 14) * Math.sin(ar));
  }
  ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  for (const v of rings) ctx.fillText(fmtTick(v, step) + '°', cx + 4 + v * D2R * sc * Math.cos(PI / 4 + 0.07), cy - v * D2R * sc * Math.sin(PI / 4 + 0.07));
  const X = (x) => cx + x * sc, Y = (y) => cy - y * sc;
  const line = (arr, color, alpha, lw) => {
    ctx.strokeStyle = color; ctx.globalAlpha = alpha; ctx.lineWidth = lw; ctx.lineJoin = 'round';
    ctx.beginPath();
    for (let k = 0; k < arr.length / 2; k++) { const x = X(arr[2 * k]), y = Y(arr[2 * k + 1]); k ? ctx.lineTo(x, y) : ctx.moveTo(x, y); }
    ctx.stroke(); ctx.globalAlpha = 1;
  };
  if (P.orbit) line(P.orbit, C_ORBIT, 0.18, 0.6);
  line(P.spin, C_SPIN, 0.18, 0.6);
  // trailing segment: the last 6 s of animation
  const L = Math.max(state.speed * 6, 2), N = 500, t0 = Math.max(M.span[0], state.t - L), tr = new Float32Array(2 * N), to = new Float32Array(2 * N);
  for (let k = 0; k < N; k++) {
    const td = t0 + (state.t - t0) * k / (N - 1), s = spinPolar(M, td);
    tr[2 * k] = s.r * Math.cos(s.ang); tr[2 * k + 1] = s.r * Math.sin(s.ang);
    const o = orbitAt(state.sat, td);
    if (o) { to[2 * k] = o.r * Math.cos(o.ang); to[2 * k + 1] = o.r * Math.sin(o.ang); }
  }
  if (P.orbit) line(to, C_ORBIT, 1, 1.6);
  line(tr, C_SPIN, 1, 1.6);
  const dot = (x, y, c) => { ctx.beginPath(); ctx.arc(X(x), Y(y), 4.5, 0, TWO_PI); ctx.fillStyle = c; ctx.fill(); ctx.lineWidth = 1.5; ctx.strokeStyle = '#fff'; ctx.stroke(); };
  if (P.orbit) dot(to[2 * N - 2], to[2 * N - 1], C_ORBIT);
  dot(tr[2 * N - 2], tr[2 * N - 1], C_SPIN);
  ctx.beginPath(); ctx.arc(cx, cy, 2.5, 0, TWO_PI); ctx.fillStyle = C_POLE; ctx.fill();
}

/* ---------------------------------------------------------- Cassini state */
// Surface maps (docs/data/textures, from the USGS Voyager-Galileo mosaics): simple cylindrical,
// east longitude 0 to 360 deg from the left edge, latitude +90 to -90 deg from the top.
function loadTexture(sat) {
  if (sat in TEX) return;
  TEX[sat] = 'loading';
  const img = new Image();
  img.onload = () => {
    const c = document.createElement('canvas'); c.width = img.naturalWidth; c.height = img.naturalHeight;
    const g = c.getContext('2d'); g.drawImage(img, 0, 0);
    TEX[sat] = { w: c.width, h: c.height, px: g.getImageData(0, 0, c.width, c.height).data };
    if (state.sat === sat) drawCassini();
  };
  img.onerror = () => { TEX[sat] = null; };
  img.src = `data/textures/${sat}.jpg`;
}
let globeCanvas = null;
// Orthographic globe of radius Rs (CSS px) centred at (cx, cy). B: rows are the body axes in the Laplace frame.
function drawGlobe(ctx, T, B, cx, cy, Rs, az, el) {
  const dpr = window.devicePixelRatio || 1, n = Math.ceil(2 * Rs * dpr) + 2;
  if (!globeCanvas) globeCanvas = document.createElement('canvas');
  if (globeCanvas.width !== n) { globeCanvas.width = n; globeCanvas.height = n; }
  const g = globeCanvas.getContext('2d'), im = g.createImageData(n, n), out = im.data, px = T.px, tw = T.w, th = T.h;
  const ca = Math.cos(az), sa = Math.sin(az), ce = Math.cos(el), se = Math.sin(el);
  const [b0, b1, b2] = B;
  const L = normalize([-0.45, 0.5, 0.74]);                 // light from the upper left, as in the plain sphere
  const half = n / 2, rpx = Rs * dpr;
  for (let j = 0; j < n; j++) {
    const ny = (half - (j + 0.5)) / rpx;
    for (let i = 0; i < n; i++) {
      const nx = ((i + 0.5) - half) / rpx, rr = nx * nx + ny * ny;
      if (rr > 1 + 2 / rpx) continue;
      const cov = Math.max(0, Math.min(1, (1 - Math.sqrt(rr)) * rpx + 0.5));
      if (cov <= 0) continue;
      const nz = Math.sqrt(Math.max(0, 1 - rr));
      // screen (x right, y up, z towards the viewer) to the Laplace frame: inverse of proj() in drawCassini
      const x1 = -nx, v2 = ny * ce + nz * se, y1 = nz * ce - ny * se;
      const v0 = x1 * ca + y1 * sa, v1 = -x1 * sa + y1 * ca;
      const bx = b0[0] * v0 + b0[1] * v1 + b0[2] * v2, by = b1[0] * v0 + b1[1] * v1 + b1[2] * v2, bz = b2[0] * v0 + b2[1] * v1 + b2[2] * v2;
      let u = Math.atan2(by, bx) / TWO_PI; u -= Math.floor(u);
      const v = (0.5 - Math.asin(Math.max(-1, Math.min(1, bz))) / PI) * th - 0.5;
      const x = u * tw - 0.5, x0 = Math.floor(x), fx = x - x0, y0 = Math.max(0, Math.min(th - 2, Math.floor(v))), fy = Math.max(0, Math.min(1, v - y0));
      const xa = ((x0 % tw) + tw) % tw, xb = (xa + 1) % tw;
      const p00 = 4 * (y0 * tw + xa), p01 = 4 * (y0 * tw + xb), p10 = p00 + 4 * tw, p11 = p01 + 4 * tw;
      const w00 = (1 - fx) * (1 - fy), w01 = fx * (1 - fy), w10 = (1 - fx) * fy, w11 = fx * fy;
      const lam = Math.max(0, nx * L[0] + ny * L[1] + nz * L[2]);
      const sh = 0.38 + 0.8 * lam;
      const o = 4 * (j * n + i);
      out[o] = sh * (w00 * px[p00] + w01 * px[p01] + w10 * px[p10] + w11 * px[p11]);
      out[o + 1] = sh * (w00 * px[p00 + 1] + w01 * px[p01 + 1] + w10 * px[p10 + 1] + w11 * px[p11 + 1]);
      out[o + 2] = sh * (w00 * px[p00 + 2] + w01 * px[p01 + 2] + w10 * px[p10 + 2] + w11 * px[p11 + 2]);
      out[o + 3] = 255 * cov;
    }
  }
  g.putImageData(im, 0, 0);
  ctx.drawImage(globeCanvas, cx - n / (2 * dpr), cy - n / (2 * dpr), n / dpr, n / dpr);
}

function drawCassini() {
  const { ctx, w, h } = setupCanvas($('cassini'), 1);
  const M = MODEL[state.sat], P = PATHS[state.sat];
  ctx.clearRect(0, 0, w, h);
  const cx = w / 2, cy = h * 0.56, Rs = Math.min(w, h) * 0.16, Lv = Math.min(w, h) * 0.36;
  const az = state.camAz, el = state.camEl;
  const proj = (v) => {           // world z up; camera azimuth az, elevation el above the Laplace plane
    const x1 = v[0] * Math.cos(az) - v[1] * Math.sin(az), y1 = v[0] * Math.sin(az) + v[1] * Math.cos(az);
    const ys = v[2] * Math.cos(el) - y1 * Math.sin(el), depth = y1 * Math.cos(el) + v[2] * Math.sin(el);
    return [cx - x1, cy - ys, depth];   // depth > 0: towards the viewer; screen x = -x1 keeps the view right-handed
  };
  // True scale by default. The exaggerated view draws the inclination of the orbit normal at up to 22 degrees
  // and the obliquity (spin axis relative to the orbit normal) at up to 10 degrees, as in Fig. 1 of the paper.
  const s = spinPolar(M, state.t), o = orbitAt(state.sat, state.t);
  const xy = (q) => [q.r * Math.cos(q.ang), q.r * Math.sin(q.ang)];
  const sxy = xy(s), oxy = o ? xy(o) : [0, 0];
  const exag = state.scale === 'exag';
  const k1 = exag ? 22 * D2R / (o ? P.rmaxOrbit : P.rmax) : 1, k2 = exag ? (o ? 10 * D2R / P.epsMax : 0) : 1;
  const dxy = !exag ? sxy : o ? [oxy[0] * k1 + (sxy[0] - oxy[0]) * k2, oxy[1] * k1 + (sxy[1] - oxy[1]) * k2] : [sxy[0] * k1, sxy[1] * k1];
  const dir = (q) => { const r = Math.hypot(q[0], q[1]); return r === 0 ? [0, 0, 1] : [Math.sin(r) * q[0] / r, Math.sin(r) * q[1] / r, Math.cos(r)]; };
  const sv = dir(dxy), nv = o ? dir([oxy[0] * k1, oxy[1] * k1]) : null;
  // Laplace plane
  ctx.lineWidth = 1;
  ctx.beginPath();
  for (let a = 0; a <= 64; a++) { const p = proj([Lv * 1.15 * Math.cos(a / 64 * TWO_PI), Lv * 1.15 * Math.sin(a / 64 * TWO_PI), 0]); a ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
  ctx.fillStyle = 'rgba(44,106,165,0.06)'; ctx.fill(); ctx.strokeStyle = 'rgba(44,106,165,0.25)'; ctx.stroke();
  // precession cones (circles traced by the tips)
  const cone = (v0, color) => {
    const r = Math.acos(Math.max(-1, Math.min(1, v0[2])));
    ctx.beginPath();
    for (let a = 0; a <= 96; a++) { const t = a / 96 * TWO_PI, v = [Math.sin(r) * Math.cos(t) * Lv, Math.sin(r) * Math.sin(t) * Lv, Math.cos(r) * Lv], p = proj(v); a ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); }
    ctx.setLineDash([3, 4]); ctx.strokeStyle = color; ctx.globalAlpha = 0.5; ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
  };
  cone(sv, C_SPIN);
  if (nv) cone(nv, C_ORBIT);
  // body: the surface map oriented by the Euler angles of the model, with the displayed spin axis.
  // phi' + psi' is kept when the axis is exaggerated, so that the prime meridian keeps its direction.
  // Faster than one day per second the rotation is sampled once per orbit, at the ascending node (u = 0).
  const T = TEX[state.sat];
  if (T && typeof T === 'object') {
    const E = laplaceEuler(M, state.t), m = M.S.mean;
    const strobe = state.playing && state.speed > 1;
    const psp = strobe ? E.psp - (m.u0_deg + m.udot_deg_day * state.t) * D2R : E.psp;
    const thd = Math.hypot(dxy[0], dxy[1]), fpd = Math.atan2(dxy[1], dxy[0]) + PI / 2;
    drawGlobe(ctx, T, R313(fpd, thd, psp + E.fp - fpd), cx, cy, Rs, az, el);
  } else {
    if (T === undefined) loadTexture(state.sat);
    const g = ctx.createRadialGradient(cx - Rs * 0.35, cy - Rs * 0.4, Rs * 0.1, cx, cy, Rs);
    g.addColorStop(0, '#f3efe6'); g.addColorStop(1, '#b9b2a3');
    ctx.beginPath(); ctx.arc(cx, cy, Rs, 0, TWO_PI); ctx.fillStyle = g; ctx.fill();
  }
  // equator of the body, normal to the spin axis (front half only)
  const e1 = normalize(cross(sv, [0, 0, 1]).every((c) => Math.abs(c) < 1e-12) ? [1, 0, 0] : cross(sv, [0, 0, 1])), e2 = cross(sv, e1);
  ctx.beginPath();
  let pen = false;
  for (let a = 0; a <= 128; a++) {
    const t = a / 128 * TWO_PI, v = [0, 1, 2].map((i) => Rs * (e1[i] * Math.cos(t) + e2[i] * Math.sin(t))), p = proj(v);
    if (p[2] < 0) { pen = false; continue; }
    pen ? ctx.lineTo(p[0], p[1]) : ctx.moveTo(p[0], p[1]); pen = true;
  }
  ctx.strokeStyle = T && typeof T === 'object' ? 'rgba(255,255,255,0.55)' : 'rgba(29,29,31,0.35)'; ctx.stroke();
  // arrows; labels are placed afterwards so that they never overlap
  const labels = [];
  const arrow = (v, color, label, lw) => {
    const a = proj([0, 0, 0]), b = proj(v.map((c) => c * Lv));
    ctx.strokeStyle = color; ctx.fillStyle = color; ctx.lineWidth = lw;
    ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke();
    const ang = Math.atan2(b[1] - a[1], b[0] - a[0]);
    ctx.beginPath(); ctx.moveTo(b[0], b[1]);
    ctx.lineTo(b[0] - 10 * Math.cos(ang - 0.35), b[1] - 10 * Math.sin(ang - 0.35));
    ctx.lineTo(b[0] - 10 * Math.cos(ang + 0.35), b[1] - 10 * Math.sin(ang + 0.35)); ctx.closePath(); ctx.fill();
    labels.push({ x: b[0] + 8 * Math.cos(ang), y: b[1] + 8 * Math.sin(ang) - 4, color, label });
  };
  arrow([0, 0, 1], C_POLE, 'p', 1.8);
  if (nv) arrow(nv, C_ORBIT, 'n', 2.2);
  arrow(sv, C_SPIN, 'ω', 2.2);
  ctx.font = 'italic 18px ' + getComputedStyle(document.documentElement).getPropertyValue('--math');
  ctx.textAlign = 'left';
  const placed = [];
  for (const L of labels.sort((a, b) => a.x - b.x)) {
    let x = L.x - 5, y = L.y;
    while (placed.some((q) => Math.abs(q.x - x) < 14 && Math.abs(q.y - y) < 16)) x += 15;
    placed.push({ x, y });
    ctx.fillStyle = L.color; ctx.fillText(L.label, x, y);
  }
  ctx.font = '12px ' + getComputedStyle(document.body).fontFamily; ctx.fillStyle = '#86868b'; ctx.textAlign = 'left';
  ctx.fillText(!exag ? 'True scale' : o ? `Not to scale: inclination × ${Math.round(k1)}, obliquity × ${Math.round(k2)}` : `Not to scale: angles × ${Math.round(k1)}`, 10, h - 12);
  ctx.textAlign = 'right';
  ctx.fillText(NAMES[state.sat] + ', ' + fmtDate(state.t, false), w - 10, h - 12);
  ctx.textAlign = 'left';
}
function cross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
function normalize(a) { const n = Math.hypot(a[0], a[1], a[2]); return a.map((c) => c / n); }

/* ---------------------------------------------------------- time series */
function buildTs() {
  const box = $('ts');
  box.innerHTML = '';
  for (const p of PARAMS) {
    const row = document.createElement('div');
    row.className = 'ts-row';
    row.innerHTML = `<div class="ts-lab"><span><span class="math">${PLABEL[p]}</span></span><span class="val" id="tsv-${p}"></span></div>`;
    const svg = svgEl('svg', { id: 'ts-' + p, viewBox: '0 0 1000 170', role: 'img', 'aria-label': PLABEL[p] + ' against time' });
    row.appendChild(svg);
    box.appendChild(row);
  }
}
function dateTicks(t0, t1) {
  const span = t1 - t0, out = [];
  if (span > 3 * 365.25) {
    const y0 = tdToDate(t0).getUTCFullYear(), y1 = tdToDate(t1).getUTCFullYear();
    const { step } = niceTicks(y0, y1, 6);
    for (let y = Math.ceil(y0 / step) * step; y <= y1; y += step) {
      const d = new Date(Date.UTC(2000, 0, 1)); d.setUTCFullYear(y);
      const td = dateToTd(d); if (td >= t0 && td <= t1) out.push([td, String(y)]);
    }
  } else if (span > 40) {
    const d = tdToDate(t0); let y = d.getUTCFullYear(), m = d.getUTCMonth() + 1;
    const every = span > 400 ? 3 : span > 150 ? 2 : 1;
    for (let i = 0; i < 60; i++, m++) {
      if (m > 11) { m = 0; y++; }
      const dd = new Date(Date.UTC(2000, m, 1)); dd.setUTCFullYear(y);
      const td = dateToTd(dd);
      if (td > t1) break;
      if (td >= t0 && m % every === 0) out.push([td, `${y}-${pad(m + 1)}`]);
    }
  } else {
    const step = span > 20 ? 5 : span > 8 ? 2 : 1, d = tdToDate(t0);
    const start = Date.UTC(d.getUTCFullYear(), d.getUTCMonth(), d.getUTCDate());
    const first = new Date(start); first.setUTCFullYear(d.getUTCFullYear());
    for (let td = dateToTd(first); td <= t1; td += 1) {
      const dd = tdToDate(td);
      if (td >= t0 && (dd.getUTCDate() - 1) % step === 0) out.push([td, `${pad(dd.getUTCMonth() + 1)}-${pad(dd.getUTCDate())}`]);
    }
  }
  return out;
}
function drawTs() {
  const M = MODEL[state.sat];
  let t0, t1;
  if (state.win === 0) { [t0, t1] = M.span; } else {
    t0 = state.t - state.win / 2; t1 = state.t + state.win / 2;
    if (t0 < M.span[0]) { t1 += M.span[0] - t0; t0 = M.span[0]; }
    if (t1 > M.span[1]) { t0 -= t1 - M.span[1]; t1 = M.span[1]; }
  }
  const N = 800, dt = (t1 - t0) / (N - 1), wmax = TWO_PI / (6 * dt);
  const xt = dateTicks(t0, t1);
  const W = 1000, H = 170, ml = 62, mr = 58, mt = 8, mb = 24, pw = W - ml - mr, ph = H - mt - mb;
  const ku = UNITS[state.unit].k, R = DATA.satellites[state.sat].radius_km * 1e3;
  for (const p of PARAMS) {
    const P = M.P[p], ys = new Float64Array(N), out = { fast: 0 };
    let lo = Infinity, hi = -Infinity, fast = 0;
    for (let k = 0; k < N; k++) {
      ys[k] = paramAt(P, t0 + k * dt, wmax, out) * ku; fast = out.fast * ku;
      lo = Math.min(lo, ys[k] - fast); hi = Math.max(hi, ys[k] + fast);
    }
    const pad_ = (hi - lo) * 0.06 || 1, { ticks, step } = niceTicks(lo - pad_, hi + pad_, 4);
    const y0 = Math.min(lo - pad_, ticks[0]), y1 = Math.max(hi + pad_, ticks[ticks.length - 1]);
    const X = (t) => ml + (t - t0) / (t1 - t0) * pw, Y = (v) => mt + (1 - (v - y0) / (y1 - y0)) * ph;
    const svg = $('ts-' + p);
    svg.innerHTML = '';
    for (const v of ticks) {
      svgEl('line', { x1: ml, x2: W - mr, y1: Y(v), y2: Y(v), stroke: v === 0 ? '#c7c7cc' : '#ececf0', 'stroke-width': 1 }, svg);
      const tx = svgEl('text', { x: ml - 8, y: Y(v) + 4, 'text-anchor': 'end', 'font-size': 12, fill: '#86868b' }, svg);
      tx.textContent = fmtTick(v, step);
    }
    for (const [td, lab] of xt) {
      svgEl('line', { x1: X(td), x2: X(td), y1: mt, y2: mt + ph, stroke: '#f2f2f4', 'stroke-width': 1 }, svg);
      const anchor = X(td) > W - mr - 22 ? 'end' : X(td) < ml + 22 ? 'start' : 'middle';
      const tx = svgEl('text', { x: X(td), y: H - 6, 'text-anchor': anchor, 'font-size': 12, fill: '#86868b' }, svg);
      tx.textContent = lab;
    }
    const tl = svgEl('text', { x: 14, y: mt + ph / 2, 'text-anchor': 'middle', 'font-size': 12, fill: '#86868b', transform: `rotate(-90 14 ${mt + ph / 2})` }, svg);
    tl.textContent = unitLab();
    // second axis: displacement on the surface
    const m0 = y0 / ku * R, m1 = y1 / ku * R, mt_ = niceTicks(m0, m1, 4);
    for (const v of mt_.ticks) {
      if (v < Math.min(m0, m1) || v > Math.max(m0, m1)) continue;
      const yy = Y(v / R * ku);
      svgEl('line', { x1: W - mr, x2: W - mr + 4, y1: yy, y2: yy, stroke: '#c7c7cc' }, svg);
      svgEl('text', { x: W - mr + 7, y: yy + 4, 'text-anchor': 'start', 'font-size': 12, fill: '#86868b' }, svg).textContent = fmtTick(v, mt_.step);
    }
    svgEl('line', { x1: W - mr, x2: W - mr, y1: mt, y2: mt + ph, stroke: '#e4e4e9' }, svg);
    svgEl('text', { x: W - 8, y: mt + ph / 2, 'text-anchor': 'middle', 'font-size': 12, fill: '#86868b', transform: `rotate(90 ${W - 8} ${mt + ph / 2})` }, svg).textContent = 'm';
    if (fast > 0.005 * (hi - lo)) {
      let d = '';
      for (let k = 0; k < N; k++) d += (k ? 'L' : 'M') + X(t0 + k * dt).toFixed(1) + ' ' + Y(ys[k] + fast).toFixed(1);
      for (let k = N - 1; k >= 0; k--) d += 'L' + X(t0 + k * dt).toFixed(1) + ' ' + Y(ys[k] - fast).toFixed(1);
      svgEl('path', { d: d + 'Z', fill: PCOLOR[p], 'fill-opacity': 0.13 }, svg);
    }
    let d = '';
    for (let k = 0; k < N; k++) d += (k ? 'L' : 'M') + X(t0 + k * dt).toFixed(1) + ' ' + Y(ys[k]).toFixed(1);
    svgEl('path', { d, fill: 'none', stroke: PCOLOR[p], 'stroke-width': 1.5, 'stroke-linejoin': 'round' }, svg);
    if (state.t >= t0 && state.t <= t1) {
      svgEl('line', { x1: X(state.t), x2: X(state.t), y1: mt, y2: mt + ph, stroke: '#1d1d1f', 'stroke-width': 1, 'stroke-dasharray': '3 3' }, svg);
    }
    const v = paramAt(P, state.t);
    $('tsv-' + p).textContent = `${fmtNum(toUnit(v), UNITS[state.unit].dec)} ${unitLab()} · ${fmtMetres(metres(v))} m at ${fmtDate(state.t)}`;
  }
}

/* --------------------------------------------------------------- spectrum */
function drawSpectrum() {
  const svg = $('spec'), M = MODEL[state.sat], p = state.parSpec, terms = M.S.params[p].terms;
  const W = 560, H = 330, ml = 56, mr = 52, mt = 12, mb = 42, pw = W - ml - mr, ph = H - mt - mb;
  const ku = UNITS[state.unit].k * 1e-6, R = DATA.satellites[state.sat].radius_km * 1e3;
  const amp = (t) => t.s * ku;          // amplitude in the display unit (t.s is in µrad)
  const Tmin = Math.min(...terms.map((t) => +t.T)), Tmax = Math.max(...terms.map((t) => +t.T)), smax = Math.max(...terms.map(amp));
  const l0 = Math.floor(Math.log10(Tmin)), l1 = Math.ceil(Math.log10(Tmax));
  const { ticks, step } = niceTicks(0, smax * 1.05, 5);
  if (ticks[ticks.length - 1] < smax * 1.02) ticks.push(ticks[ticks.length - 1] + step);
  const y1 = ticks[ticks.length - 1];
  const X = (T) => ml + (Math.log10(T) - l0) / (l1 - l0) * pw, Y = (v) => mt + (1 - v / y1) * ph;
  svg.innerHTML = '';
  for (const v of ticks) {
    svgEl('line', { x1: ml, x2: W - mr, y1: Y(v), y2: Y(v), stroke: '#ececf0' }, svg);
    svgEl('text', { x: ml - 8, y: Y(v) + 4, 'text-anchor': 'end', 'font-size': 11, fill: '#86868b' }, svg).textContent = fmtTick(v, step);
  }
  for (let l = l0; l <= l1; l++) {
    svgEl('line', { x1: X(10 ** l), x2: X(10 ** l), y1: mt, y2: mt + ph, stroke: '#ececf0' }, svg);
    svgEl('text', { x: X(10 ** l), y: H - mb + 16, 'text-anchor': 'middle', 'font-size': 11, fill: '#86868b' }, svg).textContent = l <= 3 ? String(10 ** l) : '10' + String(l).split('').map((c) => '⁰¹²³⁴⁵⁶⁷⁸⁹'[+c]).join('');
    for (let m = 2; m < 10 && l < l1; m++) svgEl('line', { x1: X(m * 10 ** l), x2: X(m * 10 ** l), y1: mt + ph, y2: mt + ph - 4, stroke: '#c7c7cc' }, svg);
  }
  // marks: orbital period, 1 year, Jupiter's period
  const marks = [[TWO_PI / (M.S.mean.udot_deg_day * D2R), 'orbit'], [4332.6, 'Jupiter']];
  for (const [T, lab] of marks) {
    if (T < 10 ** l0 || T > 10 ** l1) continue;
    svgEl('line', { x1: X(T), x2: X(T), y1: mt, y2: mt + ph, stroke: '#c7c7cc', 'stroke-dasharray': '2 3' }, svg);
    svgEl('text', { x: X(T) + 4, y: mt + 11, 'font-size': 10.5, fill: '#86868b' }, svg).textContent = lab;
  }
  svgEl('text', { x: ml + pw / 2, y: H - 6, 'text-anchor': 'middle', 'font-size': 12, fill: '#6e6e73' }, svg).textContent = 'Period (days)';
  svgEl('text', { x: 14, y: mt + ph / 2, 'text-anchor': 'middle', 'font-size': 12, fill: '#6e6e73', transform: `rotate(-90 14 ${mt + ph / 2})` }, svg).textContent = `Amplitude (${unitLab()})`;
  const mTop = y1 / ku * 1e-6 * R, mtk = niceTicks(0, mTop, 5);
  for (const v of mtk.ticks) {
    if (v > mTop) continue;
    const yy = Y(v / R * 1e6 * ku);
    svgEl('line', { x1: W - mr, x2: W - mr + 4, y1: yy, y2: yy, stroke: '#c7c7cc' }, svg);
    svgEl('text', { x: W - mr + 7, y: yy + 4, 'font-size': 11, fill: '#86868b' }, svg).textContent = fmtTick(v, mtk.step);
  }
  svgEl('text', { x: W - 8, y: mt + ph / 2, 'text-anchor': 'middle', 'font-size': 12, fill: '#6e6e73', transform: `rotate(90 ${W - 8} ${mt + ph / 2})` }, svg).textContent = 'On the surface (m)';
  const g = svgEl('g', {}, svg);
  terms.forEach((t, k) => {
    const x = X(+t.T), hl = state.hlTerm === k;
    svgEl('line', { x1: x, x2: x, y1: Y(0), y2: Y(amp(t)), stroke: PCOLOR[p], 'stroke-width': hl ? 3 : 1.6, 'stroke-opacity': t.id ? 1 : 0.5 }, g);
    svgEl('circle', { cx: x, cy: Y(amp(t)), r: hl ? 5 : 3.2, fill: t.id ? PCOLOR[p] : '#fff', stroke: PCOLOR[p], 'stroke-width': 1.4 }, g);
  });
  svg.onmousemove = (ev) => {
    const r = svg.getBoundingClientRect(), sx = (ev.clientX - r.left) / r.width * W, sy = (ev.clientY - r.top) / r.height * H;
    let best = -1, bd = 14;
    terms.forEach((t, k) => { const d = Math.hypot(X(+t.T) - sx, Math.max(0, Math.min(sy, Y(0)) - Y(amp(t))) * 0.15); if (Math.abs(X(+t.T) - sx) < bd && d < bd) { bd = d; best = k; } });
    const tip = $('spec-tip');
    if (best < 0) { tip.style.display = 'none'; svg.style.cursor = ''; return; }
    const t = terms[best];
    tip.innerHTML = `<b>j = ${t.j}</b> &nbsp;${fmtAmp(t.s)} ${unitLab()} · ${fmtMetres(metres(t.s * 1e-6))} m<br>T = ${t.T} days (${(t.T / 365.25).toPrecision(4)} yr)<br>φ = ${t.ph} rad` +
      (t.id ? `<br><span style="font-family:var(--math)">${fmtId(t.id)}</span>` : '<br>not identified');
    tip.style.left = (X(+t.T) / W * r.width) + 'px'; tip.style.top = (Y(amp(t)) / H * r.height) + 'px'; tip.style.display = 'block';
    svg.style.cursor = 'pointer'; svg.dataset.hover = best;
  };
  svg.onmouseleave = () => { $('spec-tip').style.display = 'none'; delete svg.dataset.hover; };
  svg.onclick = () => {
    if (svg.dataset.hover === undefined) return;
    const k = +svg.dataset.hover;
    state.hlTerm = k; state.parTab = p; state.filter = ''; $('filter').value = '';
    setSeg('seg-par-tab', p); drawTable(); drawSpectrum();
    const row = document.querySelector(`#tbody tr[data-k="${k}"]`);
    if (row) row.scrollIntoView({ behavior: REDUCED ? 'auto' : 'smooth', block: 'center' });
  };
}

/* ------------------------------------------------------------------ table */
// amplitudes are published in µrad with two decimals; arcsec get three
function fmtAmp(s_urad) { return state.unit === 'urad' ? s_urad.toFixed(2) : (s_urad * 1e-6 * UNITS.arcsec.k).toFixed(3); }
function drawTable() {
  const M = MODEL[state.sat], terms = M.S.params[state.parTab].terms;
  const f = state.filter.trim().toLowerCase();
  let rows = terms.map((t, k) => ({ k, j: t.j, s: t.s, m: t.s, T: +t.T, Ty: +t.T / 365.25, ph: +t.ph, id: t.id, Ts: t.T, phs: t.ph }));
  if (f) rows = rows.filter((r) => r.id.toLowerCase().includes(f));
  const key = state.sortKey, dir = state.sortDir;
  rows.sort((a, b) => key === 'id' ? dir * a.id.localeCompare(b.id) : dir * (a[key] - b[key]));
  $('th-unit').textContent = unitLab();
  $('tbody').innerHTML = rows.map((r) => `<tr data-k="${r.k}"${state.hlTerm === r.k ? ' class="hl"' : ''}><td>${r.j}</td><td>${fmtAmp(r.s)}</td><td>${fmtMetres(metres(r.s * 1e-6))}</td><td>${r.Ts}</td>` +
    `<td>${r.Ty >= 100 ? r.Ty.toFixed(1) : r.Ty.toPrecision(4)}</td><td>${r.phs}</td>` +
    (r.id ? `<td class="id">${fmtId(r.id)}</td>` : '<td class="none">–</td>') + '</tr>').join('');
  document.querySelectorAll('table.terms th').forEach((th) => th.setAttribute('aria-sort', th.dataset.k === key ? (dir > 0 ? 'ascending' : 'descending') : 'none'));
  const tabNo = { io: 'D.1', europa: 'D.2', ganymede: 'D.3', callisto: 'D.4' }[state.sat];
  $('count').textContent = `Table ${tabNo}, ${NAMES[state.sat]}, ${PLABEL[state.parTab]}: ${rows.length} of ${terms.length} terms.`;
}

/* ---------------------------------------------------------- pole readout */
function drawReadouts() {
  const M = MODEL[state.sat], E = laplaceEuler(M, state.t), I = icrf(M, E);
  $('r-ra').textContent = (I.ra * R2D).toFixed(6);
  $('r-dec').textContent = (I.dec * R2D).toFixed(6);
  $('r-w').textContent = (I.W * R2D).toFixed(6);
  for (const [id, v] of [['r-rho', E.rho], ['r-isig', E.isg], ['r-tau', E.tau]]) {
    $(id).textContent = fmtNum(toUnit(v), UNITS[state.unit].dec);
    $(id + '-u').textContent = `${unitLab()} · ${fmtMetres(metres(v))} m`;
  }
  const s = spinPolar(M, state.t), o = orbitAt(state.sat, state.t);
  $('r-thp').textContent = (s.r * R2D).toFixed(5);
  if (o) {
    const a = [Math.sin(s.r) * Math.cos(s.ang), Math.sin(s.r) * Math.sin(s.ang), Math.cos(s.r)];
    const b = [Math.sin(o.r) * Math.cos(o.ang), Math.sin(o.r) * Math.sin(o.ang), Math.cos(o.r)];
    const eps = Math.atan2(Math.hypot(...cross(a, b)), a[0] * b[0] + a[1] * b[1] + a[2] * b[2]);
    $('r-eps').textContent = (eps * R2D).toFixed(5);
    $('r-inc').textContent = (o.r * R2D).toFixed(5);
  } else { $('r-eps').textContent = '–'; $('r-inc').textContent = '–'; }
  const acc = M.S.accuracy_urad, yrs = Math.abs(state.t) / 365.25;
  const key = yrs <= 1 ? '1yr' : yrs <= 10 ? '10yr' : yrs <= 100 ? '100yr' : 'all';
  const within = { '1yr': 'within 1 year of J2000', '10yr': 'within 10 years of J2000', '100yr': 'within 100 years of J2000', all: 'over 1600–2200' }[key];
  const fa = (u) => fmtNum(toUnit(u * 1e-6), state.unit === 'urad' ? 1 : 2) + ' ' + unitLab() + ` (${fmtMetres(metres(u * 1e-6))} m)`;
  $('pole-acc').textContent = `Accuracy ${within}: ${fa(acc.pole[key])} on the pole direction and ${fa(acc.W[key])} on W (RMS against the integrated Euler angles).`;
}

function drawAccuracy() {
  let h = '<thead><tr><th></th><th>±1 yr</th><th>±10 yr</th><th>±100 yr</th><th>All</th></tr></thead><tbody>';
  for (const sat of SATS) {
    const a = DATA.satellites[sat].accuracy_urad;
    const f = (u) => (u * 1e-6 * UNITS[state.unit].k).toFixed(state.unit === 'urad' ? 1 : 2);
    h += `<tr><td>${NAMES[sat]} pole</td>${['1yr', '10yr', '100yr', 'all'].map((k) => `<td>${f(a.pole[k])}</td>`).join('')}</tr>`;
    h += `<tr><td>${NAMES[sat]} <span class="math">W</span></td>${['1yr', '10yr', '100yr', 'all'].map((k) => `<td>${f(a.W[k])}</td>`).join('')}</tr>`;
  }
  $('acc').innerHTML = h + '</tbody>';
  $('acc-unit').textContent = unitLab();
}

/* --------------------------------------------------------------- controls */
function setSeg(id, v) { document.querySelectorAll(`#${id} button`).forEach((b) => b.setAttribute('aria-pressed', String(b.dataset.v === String(v)))); }
function bindSeg(id, fn) { document.querySelectorAll(`#${id} button`).forEach((b) => b.addEventListener('click', () => { setSeg(id, b.dataset.v); fn(b.dataset.v); })); }
function syncClock() {
  const M = MODEL[state.sat], [t0, t1] = M.span, u = (state.t - t0) / (t1 - t0);
  const sl = $('slider'); sl.value = Math.round(u * 1000); sl.style.setProperty('--p', (u * 100).toFixed(2) + '%');
  if (document.activeElement !== $('date')) $('date').value = fmtDate(state.t);
}
function setPlaying(p) {
  state.playing = p;
  $('play').setAttribute('aria-label', p ? 'Pause' : 'Play');
  $('play-ico').innerHTML = p ? '<path d="M3 1.5h3v11H3zM8 1.5h3v11H8z" fill="currentColor"/>' : '<path d="M3 1.5v11l9-5.5z" fill="currentColor"/>';
  if (p) { last = null; requestAnimationFrame(tick); }
}
let last = null;
function tick(now) {
  if (!state.playing) return;
  if (last !== null) {
    const M = MODEL[state.sat];
    state.t += state.speed * Math.min(0.1, (now - last) / 1000);
    if (state.t > M.span[1]) state.t = M.span[0];
  }
  last = now;
  render(false);
  requestAnimationFrame(tick);
}
function render(full = true) {
  syncClock();
  drawPolar(); drawCassini(); drawTs(); drawReadouts();
  if (full) { drawSpectrum(); drawTable(); }
}

async function loadOrbit(sat) {
  if (sat in ORBIT) return;
  const meta = DATA.satellites[sat].orbit;
  if (!meta) { ORBIT[sat] = null; return; }
  try {
    const r = await fetch(meta.file);
    if (!r.ok) throw new Error(r.status);
    ORBIT[sat] = { t0: meta.t0_days, dt: meta.dt_days, n: meta.n, xy: new Float32Array(await r.arrayBuffer()) };
  } catch (e) { ORBIT[sat] = null; }
}
async function selectSat(sat) {
  state.sat = sat; state.hlTerm = null; setSeg('seg-sat', sat);
  await loadOrbit(sat);
  loadTexture(sat);
  if (!PATHS[sat]) buildPaths(sat);
  const has = !!ORBIT[sat];
  $('orbit-missing').hidden = has; $('lg-orbit').style.display = has ? '' : 'none';
  const M = MODEL[sat]; state.t = Math.min(Math.max(state.t, M.span[0]), M.span[1]);
  render(true);
}

async function main() {
  DATA = await (await fetch('data/librations.json')).json();
  for (const sat of SATS) MODEL[sat] = prepare(sat);
  buildTs(); drawAccuracy();
  state.t = dateToTd(new Date());
  bindSeg('seg-sat', (v) => selectSat(v));
  bindSeg('seg-speed', (v) => { state.speed = +v; if (!state.playing) render(false); });
  bindSeg('seg-win', (v) => { state.win = +v; drawTs(); });
  bindSeg('seg-par-spec', (v) => { state.parSpec = v; state.hlTerm = null; drawSpectrum(); });
  bindSeg('seg-par-tab', (v) => { state.parTab = v; state.hlTerm = null; drawTable(); });
  bindSeg('seg-unit', (v) => { state.unit = v; drawAccuracy(); render(true); });
  bindSeg('seg-scale', (v) => { state.scale = v; drawCassini(); });
  setSeg('seg-sat', state.sat); setSeg('seg-speed', state.speed); setSeg('seg-win', state.win);
  setSeg('seg-par-spec', state.parSpec); setSeg('seg-par-tab', state.parTab);
  setSeg('seg-unit', state.unit); setSeg('seg-scale', state.scale);
  $('play').addEventListener('click', () => setPlaying(!state.playing));
  $('slider').addEventListener('input', (e) => {
    const M = MODEL[state.sat]; state.t = M.span[0] + (M.span[1] - M.span[0]) * e.target.value / 1000; render(false);
  });
  const commitDate = () => {
    const td = parseDate($('date').value), M = MODEL[state.sat];
    if (td === null) { $('date').value = fmtDate(state.t); return; }
    state.t = Math.min(Math.max(td, M.span[0]), M.span[1]); render(false);
  };
  $('date').addEventListener('change', commitDate);
  $('date').addEventListener('keydown', (e) => { if (e.key === 'Enter') { commitDate(); e.target.blur(); } });
  $('filter').addEventListener('input', (e) => { state.filter = e.target.value; drawTable(); });
  document.querySelectorAll('table.terms th').forEach((th) => th.addEventListener('click', () => {
    if (state.sortKey === th.dataset.k) state.sortDir *= -1; else { state.sortKey = th.dataset.k; state.sortDir = (th.dataset.k === 's' || th.dataset.k === 'm') ? -1 : 1; }
    drawTable();
  }));
  // drag to rotate the Cassini view
  const cv = $('cassini'); let drag = null;
  cv.style.cursor = 'grab'; cv.style.touchAction = 'pan-y';
  cv.addEventListener('pointerdown', (e) => { drag = [e.clientX, e.clientY, state.camAz, state.camEl]; cv.setPointerCapture(e.pointerId); cv.style.cursor = 'grabbing'; });
  cv.addEventListener('pointermove', (e) => {
    if (!drag) return;
    state.camAz = drag[2] + (e.clientX - drag[0]) * 0.01;
    state.camEl = Math.max(-0.2, Math.min(1.3, drag[3] + (e.clientY - drag[1]) * 0.01));
    if (!state.playing) drawCassini();
  });
  cv.addEventListener('pointerup', () => { drag = null; cv.style.cursor = 'grab'; });
  window.addEventListener('resize', () => render(true));
  await selectSat(state.sat);
  setPlaying(state.playing);
}
main();
