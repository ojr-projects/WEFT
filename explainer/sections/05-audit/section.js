// Section 05-audit: "Auditing any model's blind spots".
// Toy data rules (T1-T7), seeds and the audit computation follow design/05-audit.md, sections 0.3, 0.4 and each exhibit.
// Real numbers come from data/real.json (each block cites its WEFT source file).
const ID = '05-audit';
let K, E, S;
const BASES = ['A', 'C', 'G', 'T'];
const POS6 = ['−3', '−2', '−1', '+1', '+2', '+3'];
const POS10 = ['−5', '−4', '−3', '−2', '−1', '+1', '+2', '+3', '+4', '+5'];

const sig = (x) => 1 / (1 + Math.exp(-x));
const clamp = (x, a, b) => Math.max(a, Math.min(b, x));
const sum = (v) => { let s = 0; for (const x of v) s += x; return s; };
const range = (n) => Array.from({ length: n }, (_, i) => i);
const q95 = (v) => { if (!v.length) return NaN; const s = Array.from(v).sort((a, b) => a - b); return s[Math.ceil(0.95 * s.length) - 1]; };
const sgn = (x, d = 2) => (Math.abs(x) < 0.5 * Math.pow(10, -d) ? (0).toFixed(d) : (x >= 0 ? '+' : '−') + Math.abs(x).toFixed(d));
const fw = (w) => (w >= 0.01 ? w.toFixed(3) : w.toPrecision(3));
function pairs(P) { const o = []; for (let a = 0; a < P; a++) for (let b = a + 1; b < P; b++) o.push([a, b]); return o; }

// ---------- the audit (design spec section 0.4; transcribed from run_continuous / anova_order1_weighted) ----------
function sortByP(p) { return range(p.length).sort((a, b) => p[a] - p[b] || a - b); }
function equalBands(p, B) {
  const n = p.length, band = new Int32Array(n);
  sortByP(p).forEach((i, k) => { band[i] = Math.min(B - 1, Math.floor(k * B / n)); });
  return band;
}
function prepare(d, band, B, level = true) {
  const { n, P, codes, p, y } = d;
  const w = new Float64Array(n), r = new Float64Array(n), sq = new Float64Array(n);
  for (let i = 0; i < n; i++) { w[i] = p[i] * (1 - p[i]); r[i] = y[i] - p[i]; sq[i] = Math.sqrt(w[i]); }
  const members = range(B).map(() => []);
  for (const i of sortByP(p)) members[band[i]].push(i);
  const mu = new Float64Array(B), u = Float64Array.from(r);
  if (level) members.forEach((idx, b) => {
    let sr = 0, sw = 0; for (const i of idx) { sr += r[i]; sw += w[i]; }
    mu[b] = sw > 0 ? sr / sw : 0; for (const i of idx) u[i] = r[i] - w[i] * mu[b];
  });
  const e = new Float64Array(n); for (let i = 0; i < n; i++) e[i] = u[i] / sq[i];
  const ep = Float64Array.from(e);
  if (level) members.forEach((idx) => { if (!idx.length) return; let m = 0; for (const i of idx) m += e[i]; m /= idx.length; for (const i of idx) ep[i] = e[i] - m; });
  let W = 0; for (let i = 0; i < n; i++) W += w[i];
  const prs = pairs(P);
  const W1 = codes.map((c) => { const a = new Float64Array(4); for (let i = 0; i < n; i++) a[c[i]] += w[i]; return a; });
  const W2 = prs.map(([k1, k2]) => { const a = new Float64Array(16), c1 = codes[k1], c2 = codes[k2]; for (let i = 0; i < n; i++) a[c1[i] * 4 + c2[i]] += w[i]; return a; });
  return { n, P, codes, p, y, w, r, u, sq, e, ep, members, mu, W, W1, W2, prs, band, B, level, all: range(n) };
}
function sums1(c, u) { const s = new Float64Array(4); for (let i = 0; i < u.length; i++) s[c[i]] += u[i]; return s; }
function sums2(c1, c2, u) { const s = new Float64Array(16); for (let i = 0; i < u.length; i++) s[c1[i] * 4 + c2[i]] += u[i]; return s; }
function e2of(u, w) { let t = 0; for (let i = 0; i < u.length; i++) t += u[i] * u[i] / w[i]; return t; }
function o1stat(Sa, Wa, E2, n) {
  let ssw = 0, sS = 0, sW = 0;
  for (let a = 0; a < 4; a++) if (Wa[a] > 0) { ssw += Sa[a] * Sa[a] / Wa[a]; sS += Sa[a]; sW += Wa[a]; }
  return ((ssw - sS * sS / sW) / 3) / ((E2 - ssw) / (n - 4));
}
function o2fit(Sc, Wc) {
  const z = new Float64Array(16), al = new Float64Array(4), be = new Float64Array(4);
  for (let c = 0; c < 16; c++) z[c] = Wc[c] > 0 ? Sc[c] / Wc[c] : 0;
  for (let it = 0; it < 50; it++) {
    for (let a = 0; a < 4; a++) { let nu = 0, de = 0; for (let b = 0; b < 4; b++) { const c = a * 4 + b; nu += Wc[c] * (z[c] - be[b]); de += Wc[c]; } al[a] = de > 0 ? nu / de : 0; }
    for (let b = 0; b < 4; b++) { let nu = 0, de = 0; for (let a = 0; a < 4; a++) { const c = a * 4 + b; nu += Wc[c] * (z[c] - al[a]); de += Wc[c]; } be[b] = de > 0 ? nu / de : 0; }
  }
  let left = 0, ssw = 0;
  for (let c = 0; c < 16; c++) { const dd = z[c] - al[c >> 2] - be[c & 3]; left += Wc[c] * dd * dd; if (Wc[c] > 0) ssw += Sc[c] * Sc[c] / Wc[c]; }
  return { z, al, be, left, ssw };
}
function o2stat(Sc, Wc, E2, n) { const f = o2fit(Sc, Wc); return (f.left / 9) / ((E2 - f.ssw) / (n - 16)); }
function stats(ctx, u, { o1 = true, o2 = true } = {}) {
  const E2 = e2of(u, ctx.w), n = ctx.n;
  const s1 = o1 ? ctx.codes.map((c, k) => o1stat(sums1(c, u), ctx.W1[k], E2, n)) : [];
  const s2 = o2 ? ctx.prs.map(([a, b], j) => o2stat(sums2(ctx.codes[a], ctx.codes[b], u), ctx.W2[j], E2, n)) : [];
  return { s1, s2, E2 };
}
// Permute the re-centred standardised residuals among the sites of each band (or among all sites); u* = sqrt(w) e'.
function shuffleOnce(ctx, R, within = true) {
  const src = new Int32Array(ctx.n), out = new Float64Array(ctx.n);
  for (const idx of (within ? ctx.members : [ctx.all])) {
    const v = idx.slice();
    for (let i = v.length - 1; i > 0; i--) { const j = R.int(i + 1); const t = v[i]; v[i] = v[j]; v[j] = t; }
    for (let k = 0; k < idx.length; k++) { src[idx[k]] = v[k]; out[idx[k]] = ctx.sq[idx[k]] * ctx.ep[v[k]]; }
  }
  return { u: out, src };
}
function nullMax(ctx, R, reps, opts = {}) {
  const m1 = [], m2 = [];
  for (let k = 0; k < reps; k++) {
    const s = stats(ctx, shuffleOnce(ctx, R, opts.within !== false).u, opts);
    if (s.s1.length) m1.push(Math.max(...s.s1));
    if (s.s2.length) m2.push(Math.max(...s.s2));
  }
  return { m1, m2 };
}

// ---------- toy data ----------
function makeT1() { // spec 0.3, seed 505
  const R = K.rng(505), n = 600, P = 6, f = [0, 1.2, 0.4, -0.5], g = [0.3, 0, -0.3, -0.8];
  const codes = range(P).map(() => new Uint8Array(n)), p = new Float64Array(n), y = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    for (let k = 0; k < P; k++) codes[k][i] = R.int(4);
    const m = -0.9 + f[codes[2][i]] + g[codes[3][i]];
    p[i] = sig(m);
    const wc = codes[1][i] + codes[4][i] === 3 ? 1 : 0; // A-T, T-A, C-G, G-C (codes 0..3 = A,C,G,T)
    const t = m - 0.3 + 1.2 * (codes[5][i] === 2 ? 1 : 0) + 1.6 * (wc - 0.25);
    y[i] = R() < sig(t) ? 1 : 0;
  }
  return { n, P, codes, p, y };
}
function makeT2() { // spec exhibit 7; contrast strengthened (see NOTES.md): A/T share 0.75 vs 0.35, event rate 0.37 vs 0.13
  const R = K.rng(707), n = 1200, P = 10, codes = range(P).map(() => new Uint8Array(n)), y = new Uint8Array(n);
  for (let i = 0; i < n; i++) {
    const poor = i < 600, pAT = poor ? 0.75 : 0.35;
    for (let k = 0; k < P; k++) codes[k][i] = R() < pAT ? (R() < 0.5 ? 0 : 3) : (R() < 0.5 ? 1 : 2);
    y[i] = R() < (poor ? 0.37 : 0.13) ? 1 : 0;
  }
  return { n, P, codes, p: new Float64Array(n).fill(0.25), y };
}
const C = {};
const t1 = () => (C.t1 ??= makeT1());
const t1ctx = () => (C.t1ctx ??= prepare(t1(), equalBands(t1().p, 6), 6));
const t1obs = () => (C.t1obs ??= stats(t1ctx(), t1ctx().u));
function t1null() {
  if (C.t1null) return C.t1null;
  const { m1, m2 } = nullMax(t1ctx(), K.rng(606), 200);
  const res = C.t1null = { m1, m2, bar1: q95(m1), bar2: q95(m2) };
  const o = t1obs(), j = t1ctx().prs.findIndex(([a, b]) => a === 1 && b === 4);
  console.info('[05-audit] T1 checks:', {
    totalWeight: +t1ctx().W.toFixed(2), bar1: +res.bar1.toFixed(3), bar2: +res.bar2.toFixed(3),
    check1: o.s1[5] > res.bar1 && o.s1.slice(0, 5).every((v) => v < res.bar1),
    check2: o.s2[j] > res.bar2 && o.s2.filter((v, k) => k !== j && v < res.bar2).length >= 12,
    check3: t1ctx().W >= 100 && t1ctx().W <= 130,
  });
  return res;
}
const t2 = () => (C.t2 ??= makeT2());
function t2res(mode) { // mode 0: one band; mode 1: band by region
  return C['t2r' + mode] ??= (() => {
    const d = t2(), band = mode ? Int32Array.from(range(d.n), (i) => (i < 600 ? 0 : 1)) : new Int32Array(d.n);
    const ctx = prepare(d, band, mode ? 2 : 1), obs = stats(ctx, ctx.u, { o2: false });
    return { ctx, obs, bar: q95(nullMax(ctx, K.rng(708), 200, { o2: false }).m1) };
  })();
}
const t3z = () => (C.t3 ??= (() => { const R = K.rng(808); return Float64Array.from(range(2000), () => R.normal()); })());
const seqOf = (i) => range(6).map((k) => BASES[t1().codes[k][i]]).join('');
let realP = null;
const real = () => (realP ??= K.loadJson(ID, 'data/real.json'));
function binom(R, n, q) {
  if (n * q * (1 - q) > 30) return clamp(Math.round(n * q + Math.sqrt(n * q * (1 - q)) * R.normal()), 0, n);
  let k = 0; for (let i = 0; i < n; i++) if (R() < q) k++; return k;
}
const Q5 = [0.20, 0.30, 0.25, 0.35];
// One T5 experiment: test counts drawn from truth q; the audited model's rates are fixedP, or fitted from a training draw.
function t5exp(R, nTr, nTe, q = Q5, fixedP = null) {
  const mTr = nTr / 4, mTe = nTe / 4;
  const pf = fixedP || q.map((qa) => binom(R, mTr, qa) / mTr);
  const t = q.map((qa) => binom(R, mTe, qa));
  let X = 0; const Sa = [], Wa = [];
  for (let a = 0; a < 4; a++) { Sa[a] = t[a] - mTe * pf[a]; Wa[a] = mTe * pf[a] * (1 - pf[a]); if (Wa[a] > 0) X += Sa[a] * Sa[a] / Wa[a]; }
  return { pf, obsRate: t.map((x) => x / mTe), X: X / 4, Sa, Wa };
}

// ---------- drawing helpers ----------
function fig(w, h) { return S('svg', { viewBox: `0 0 ${w} ${h}`, class: 'fig', role: 'img' }); }
function T(x, y, s, a = {}) { return S('text', { x, y, class: 't', ...a }, s); }
const clear = (n) => n.replaceChildren();
const ctl = (...kids) => E('div', { class: 'ctl' }, ...kids);
const readout = () => E('div', { class: 'readout', 'aria-live': 'polite' });
const cap = (pane, text) => pane.append(E('p', { class: 'kit-caption' }, text));
const badge = (pane, ...extra) => pane.append(E('div', { class: 'badge-row' }, K.toyBadge(), ...extra));
const fail = (host, e) => { console.error(e); host.append(E('p', { class: 'sec-error' }, 'This part failed to draw: ' + e.message)); };
const xOf = (v, vmax, x0, x1) => x0 + clamp(v / vmax, 0, 1) * (x1 - x0);
function setPressed(btns, i) { btns.forEach((b, j) => b.setAttribute('aria-pressed', j === i ? 'true' : 'false')); }
function chooser(labels, onPick, initial = 0) {
  const btns = labels.map((l, i) => K.button(l, () => { setPressed(btns, i); onPick(i); }));
  setPressed(btns, initial); return E('div', { class: 'ctl' }, ...btns);
}
function toggle(label, onChange, on = false) {
  const b = K.button(label, () => { on = !on; b.setAttribute('aria-pressed', String(on)); onChange(on); });
  b.setAttribute('aria-pressed', String(on));
  b.setOn = (v) => { on = v; b.setAttribute('aria-pressed', String(v)); };
  return b;
}
let hatchN = 0;
function hatch(svgEl) {
  const id = `${ID}-h${++hatchN}`;
  svgEl.append(S('defs', {}, S('pattern', { id, width: 8, height: 8, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' },
    S('rect', { width: 8, height: 8, class: 'hatch-bg' }), S('line', { x1: 0, y1: 0, x2: 0, y2: 8, class: 'hatch-ln' }))));
  return `url(#${id})`;
}
function tile(x, y, s, b) {
  return S('g', {}, S('rect', { x, y, width: s, height: s, rx: 3, style: { fill: K.baseColor(b) } }),
    T(x + s / 2, y + s * 0.72, b, { class: 'tile-t', 'text-anchor': 'middle', 'font-size': Math.round(s * 0.6) }));
}
function divCell(g, x, y, s, v, vmax, digits = 2) {
  const op = clamp(Math.abs(v) / (vmax || 1), 0, 1);
  g.append(S('rect', { x, y, width: s, height: s, class: 'cellbox' }),
    S('rect', { x: x + 1, y: y + 1, width: s - 2, height: s - 2, class: v >= 0 ? 'pos' : 'neg', 'fill-opacity': (0.05 + 0.5 * op).toFixed(2) }));
  if (digits >= 0) g.append(T(x + s / 2, y + s / 2 + 5, sgn(v, digits), { class: 'tv', 'text-anchor': 'middle' }));
}
function dotHist(g, vals, { x0, x1, vmax, yBase, hmax = 120, r = 3, cls = 'dot-m' }) {
  const bw = 2 * r + 1, nb = Math.max(1, Math.floor((x1 - x0) / bw)), cnt = new Array(nb).fill(0);
  const bins = Array.from(vals, (v) => clamp(Math.floor(v / vmax * nb), 0, nb - 1));
  for (const b of bins) cnt[b]++;
  const step = Math.min(2 * r, hmax / Math.max(1, ...cnt)), k = new Array(nb).fill(0);
  for (const b of bins) g.append(S('circle', { cx: x0 + (b + 0.5) * bw, cy: yBase - r - step * k[b]++, r, class: cls }));
}
function axisX(g, x0, x1, y, vmax, ticks, label) {
  g.append(S('line', { x1: x0, x2: x1, y1: y, y2: y, class: 'axis' }));
  for (const t of ticks) { const x = xOf(t, vmax, x0, x1); g.append(S('line', { x1: x, x2: x, y1: y, y2: y + 5, class: 'axis' }), T(x, y + 18, String(t), { class: 'ts', 'text-anchor': 'middle' })); }
  if (label) g.append(T((x0 + x1) / 2, y + 34, label, { class: 'ts', 'text-anchor': 'middle' }));
}
function vBar(g, x, y1, y2, label = 'bar') { g.append(S('line', { x1: x, x2: x, y1, y2, class: 'barline' }), T(x + 4, y1 + 11, label, { class: 'barlbl' })); }
function hBar(g, x1, x2, y, label = 'bar') { g.append(S('line', { x1, x2, y1: y, y2: y, class: 'barline' }), T(x2 + 3, y + 4, label, { class: 'barlbl' })); }
function lamps(g, x, y, n, lit, { r = 6, pitch = 15, perRow = 10, cls = 'on' } = {}) {
  for (let i = 0; i < n; i++) g.append(S('circle', { cx: x + (i % perRow) * pitch + r, cy: y + Math.floor(i / perRow) * pitch + r, r, class: 'lamp' + (i < lit ? ' ' + cls : '') }));
}
function legend(g, x, y) {
  g.append(S('circle', { cx: x, cy: y - 4, r: 5, class: 'ev' }), T(x + 9, y, 'event happened (y = 1)', { class: 'ts' }),
    S('circle', { cx: x + 190, cy: y - 4, r: 5, class: 'nev' }), T(x + 199, y, 'did not (y = 0)', { class: 'ts' }));
}
function table(head, rows, num = []) {
  return E('div', { class: 'tbl-wrap' }, E('table', { class: 't' },
    E('thead', {}, E('tr', {}, head.map((h, j) => E('th', { class: num.includes(j) ? 'n' : null }, h)))),
    E('tbody', {}, rows.map((r) => E('tr', {}, r.map((c, j) => E('td', { class: num.includes(j) ? 'n' : null }, c)))))));
}
const srcNote = (html) => E('p', { class: 'src', html });
function withReal(pane, draw) { const box = E('div', {}); pane.append(box); real().then((D) => draw(box, D)).catch((e) => fail(box, e)); }

// ---------- exhibit 1: one site ----------
function pick12() {
  const d = t1(), used = new Set(), out = [];
  for (const t of [0.08, 0.10, 0.15, 0.22, 0.30, 0.35, 0.38, 0.45, 0.50, 0.55, 0.62, 0.70]) {
    let best = -1, bd = Infinity;
    for (let i = 0; i < d.n; i++) { if (used.has(i)) continue; const dd = Math.abs(d.p[i] - t); if (dd < bd - 1e-12) { bd = dd; best = i; } }
    used.add(best); out.push(best);
  }
  return out.sort((a, b) => d.p[a] - d.p[b] || a - b);
}
function ex1A(pane) {
  badge(pane);
  const d = t1(); let ids = pick12();
  if (pane.clientWidth && pane.clientWidth < 520) ids = ids.filter((_, k) => k % 2 === 0);
  const ys = ids.map((i) => d.y[i]); let sel = 0, stage = 0, anim = null;
  const svg = fig(720, 340), g = S('g'); svg.append(g);
  const ro = readout(), yv = (v) => 250 - 200 * v, colX = (k) => 90 + k * (590 / Math.max(1, ids.length - 1));
  function draw(grow = 1) {
    clear(g);
    g.append(S('line', { x1: 50, x2: 50, y1: yv(0), y2: yv(1), class: 'axis' }), T(44, yv(0) + 5, '0', { 'text-anchor': 'end', class: 'ts' }), T(44, yv(1) + 5, '1', { 'text-anchor': 'end', class: 'ts' }),
      T(20, yv(0.5), 'probability', { class: 'ts', 'text-anchor': 'middle', transform: `rotate(-90 20 ${yv(0.5)})` }));
    legend(g, 60, 18);
    ids.forEach((i, k) => {
      const x = colX(k), p = d.p[i], y = ys[k];
      if (k === sel) g.append(S('rect', { x: x - 22, y: yv(1) - 14, width: 44, height: 320 - yv(1), class: 'sel' }));
      if (stage >= 2) g.append(S('line', { x1: x, x2: x, y1: yv(p), y2: yv(p + (y - p) * grow), class: y ? 'up' : 'dn', 'stroke-width': 4 }));
      g.append(S('line', { x1: x - 12, x2: x + 12, y1: yv(p), y2: yv(p), class: 'pred' }));
      if (stage >= 1) g.append(S('circle', { cx: x, cy: yv(y), r: 7, class: y ? 'ev' : 'nev' }));
      [...seqOf(i)].forEach((b, j) => g.append(S('rect', { x: x - 6, y: 268 + j * 8, width: 12, height: 7, style: { fill: K.baseColor(b) }, class: j === 2 || j === 3 ? 'outl-thin' : null })));
      g.append(S('rect', { x: x - 24, y: 30, width: 48, height: 300, class: 'hit-area', onclick: () => { sel = k; draw(); info(); } }));
    });
  }
  function info() {
    const i = ids[sel], p = d.p[i], y = ys[sel];
    ro.replaceChildren(`site ${sel + 1}: prediction ${p.toFixed(2)}, outcome ${y}, residual ${sgn(y - p)}  `, K.seqTiles(seqOf(i), { highlight: [2, 3] }), ' positions −3 … +3; the model reads the outlined −1 and +1');
  }
  const holder = E('div', {}); pane.append(holder);
  const mount = (st) => { if (svg.parentNode !== st) st.append(svg); };
  const set = (st, s, a) => { mount(st); stage = s; anim && anim.cancel(); if (a) anim = K.animate(700, (t) => draw(t)); else draw(); };
  K.stepper(holder, [
    { title: 'Prediction', text: "The model's prediction for each site.", enter: (st) => set(st, 0) },
    { title: 'Outcome', text: 'What happened.', enter: (st) => set(st, 1) },
    { title: 'Residual', text: 'The residual is the gap.', enter: (st) => set(st, 2, true) },
  ]);
  pane.append(ctl(K.button("Flip this site's outcome", () => { ys[sel] = 1 - ys[sel]; draw(); info(); }), E('span', { class: 'kit-caption' }, 'Tap a column to select a site.')), ro);
  cap(pane, "Each column is one site. The tick is the model's prediction; the dot is what happened. The stick between them is the residual. Sticks point up where the event happened and down where it did not, so an up-stick is always in the event colour.");
  info();
}
function ex1B(pane) {
  badge(pane);
  const d = t1(), ids = pick12(); let sel = 0, pOver = null;
  const svg = fig(720, 270), g = S('g'); svg.append(g);
  const sl = K.slider({ label: 'prediction', min: 0.02, max: 0.98, step: 0.01, value: d.p[ids[0]], format: (v) => v.toFixed(2), onInput: (v) => { pOver = v; draw(); } });
  const chips = chooser(ids.map((i, k) => `site ${k + 1}`), (k) => { sel = k; pOver = null; sl.set(d.p[ids[k]]); draw(); });
  function grid(x, y, nFill, cls) { for (let k = 0; k < 100; k++) g.append(S('rect', { x: x + (k % 10) * 20, y: y + (9 - Math.floor(k / 10)) * 20, width: 18, height: 18, class: k < nFill ? cls : 'cellbox' })); }
  function draw() {
    clear(g);
    const i = ids[sel], p = pOver ?? d.p[i], y = d.y[i], nf = Math.round(100 * p), res = 100 * y - nf, m = Math.abs(res), zx = 500, zy = 135;
    grid(20, 40, nf, 'predf'); grid(260, 40, y ? 100 : 0, 'ev');
    g.append(T(120, 24, `model: ${nf} of 100 sites like this`, { 'text-anchor': 'middle', class: 'ts' }), T(360, 24, `what happened: ${y ? 'event (1)' : 'no event (0)'}`, { 'text-anchor': 'middle', class: 'ts' }));
    g.append(S('line', { x1: zx - 6, x2: zx + 116, y1: zy, y2: zy, class: 'axis' }));
    for (let k = 0; k < m; k++) { const c = Math.floor(k / 10), r = k % 10; g.append(S('rect', { x: zx + c * 11, y: res > 0 ? zy - 11 - r * 10 : zy + 2 + r * 10, width: 9, height: 9, class: res > 0 ? 'ev' : 'nev' })); }
    g.append(T(610, zy - 6, 'residual', { class: 'ts' }), T(610, zy + 14, `${res >= 0 ? '+' : '−'}${m} squares`, { class: 'tl' }));
  }
  pane.append(chips, sl.el, svg);
  cap(pane, 'The left grid is the model\'s prediction as a share of 100 sites like this one. The right grid is what happened at this site: all or nothing. The residual is the difference in filled squares. Move the slider to override the prediction and watch the residual change.');
  draw();
}
function ex1C(pane) {
  badge(pane);
  const d = t1(), ids = pick12().filter((_, k) => k % 2 === 1), t = ids.map(() => 0), anims = [];
  const svg = fig(720, 320), g = S('g'); svg.append(g);
  const X = (v) => 100 + v * 520;
  function draw() {
    clear(g);
    ids.forEach((i, k) => {
      const y0 = 40 + k * 48, p = d.p[i], yy = d.y[i], pos = p + (yy - p) * t[k], dir = yy ? 1 : -1;
      g.append(T(8, y0 + 5, `site ${k + 1}`, { class: 'ts' }), S('line', { x1: X(0), x2: X(1), y1: y0, y2: y0, class: 'axis' }),
        T(X(0) - 8, y0 + 5, '0', { class: 'ts', 'text-anchor': 'end' }), T(X(1) + 8, y0 + 5, '1', { class: 'ts' }),
        S('line', { x1: X(p), x2: X(p), y1: y0 - 9, y2: y0 + 9, class: 'pred' }));
      if (t[k] > 0) {
        g.append(S('line', { x1: X(p), x2: X(pos), y1: y0, y2: y0, class: yy ? 'up' : 'dn', 'stroke-width': 4 }));
        if (Math.abs(X(pos) - X(p)) > 14) g.append(S('polygon', { points: `${X(pos) - dir * 9},${y0 - 6} ${X(pos) - dir * 9},${y0 + 6} ${X(pos) - dir * 1},${y0}`, class: yy ? 'ev' : 'nev' }));
      }
      g.append(S('circle', { cx: X(pos), cy: y0, r: 7, class: t[k] >= 1 ? (yy ? 'ev' : 'nev') : 'dot-k' }));
      if (t[k] >= 1) g.append(T((X(p) + X(pos)) / 2, y0 - 12, `residual ${sgn(yy - p)}`, { class: 'ts', 'text-anchor': 'middle' }));
      else g.append(T(X(p), y0 - 13, `p = ${p.toFixed(2)}`, { class: 'ts', 'text-anchor': 'middle' }));
      g.append(T(650, y0 + 5, t[k] >= 1 ? '' : 'reveal ›', { class: 'ts', style: { cursor: 'pointer', fill: 'var(--accent)' }, onclick: () => reveal(k) }));
    });
  }
  const reveal = (k) => { if (t[k] > 0) return; anims[k] = K.animate(600, (tt) => { t[k] = tt; draw(); }); };
  pane.append(ctl(K.button('Reveal all', () => ids.forEach((_, k) => reveal(k))), K.button('Reset', () => { anims.forEach((a) => a && a.cancel()); t.fill(0); draw(); })), svg);
  cap(pane, 'The marker starts at the prediction and jumps to what happened. The arrow is the residual. Tap "reveal" on a row, or reveal all.');
  draw();
}

// ---------- exhibit 2: the weight ----------
function ex2A(pane) {
  const sA = fig(360, 360), sB = fig(360, 360), gA = S('g'), gB = S('g'); sA.append(gA); sB.append(gB);
  const ro = readout(); let p = 0.3;
  const sl = K.slider({ label: 'prediction p', min: 0.001, max: 0.999, step: 0.001, value: p, format: (v) => v.toFixed(3), onInput: (v) => { p = v; draw(); } });
  const snaps = [0.5, 0.9, 0.99, 0.999].map((v) => K.button(String(v), () => { p = v; sl.set(v); draw(); }));
  function draw() {
    clear(gA); clear(gB);
    const w = p * (1 - p), L = 50, B = 320, Z = 270, rw = p * Z, rh = (1 - p) * Z;
    gA.append(S('rect', { x: L, y: B - Z, width: Z, height: Z, class: 'cellbox' }), S('line', { x1: L, y1: B - Z, x2: L + Z, y2: B, class: 'grid' }),
      S('rect', { x: L, y: B - rh, width: rw, height: rh, class: 'wt' }), S('circle', { cx: L + rw, cy: B - rh, r: 4, class: 'inkf' }),
      T(L + rw / 2, B + 20, `p = ${p.toFixed(3)}`, { class: 'ts', 'text-anchor': 'middle' }),
      T(L - 10, B - rh / 2, `1 − p = ${(1 - p).toFixed(3)}`, { class: 'ts', 'text-anchor': 'middle', transform: `rotate(-90 ${L - 10} ${B - rh / 2})` }));
    const inside = rw > 120 && rh > 30;
    gA.append(T(inside ? L + rw / 2 : L + Z / 2, inside ? B - rh / 2 + 5 : B - Z - 10, `weight = ${fw(w)}`, { class: 't', 'text-anchor': 'middle' }));
    const X = (v) => 50 + v * 270, Y = (v) => 320 - v / 0.25 * 250;
    gB.append(S('line', { x1: 50, x2: 50, y1: Y(0), y2: Y(0.25), class: 'axis' }), S('line', { x1: 50, x2: 320, y1: Y(0), y2: Y(0), class: 'axis' }),
      T(44, Y(0) + 4, '0', { class: 'ts', 'text-anchor': 'end' }), T(44, Y(0.25) + 4, '0.25', { class: 'ts', 'text-anchor': 'end' }),
      T(185, 346, 'prediction p (0 to 1)', { class: 'ts', 'text-anchor': 'middle' }),
      S('polyline', { points: range(101).map((k) => `${X(k / 100)},${Y((k / 100) * (1 - k / 100))}`).join(' '), class: 'grid' }),
      S('rect', { x: X(p) - 6, y: Y(w), width: 12, height: Y(0) - Y(w), class: 'wt' }), S('circle', { cx: X(p), cy: Y(w), r: 5, class: 'inkf' }),
      T(X(p) + (p > 0.6 ? -10 : 10), Y(w) - 8, fw(w), { class: 'ts', 'text-anchor': p > 0.6 ? 'end' : 'start' }));
    const N = 0.25 / w;
    ro.textContent = `One site at p = 0.5 carries as much weight as ${N < 10 ? N.toFixed(1) : Math.round(N).toLocaleString('en-GB')} sites at p = ${p.toFixed(3)}.`;
  }
  pane.append(sl.el, ctl(E('span', { class: 'kit-caption' }, 'snap to'), ...snaps), E('div', { class: 'row2' }, sA, sB), ro);
  cap(pane, 'The weight is the area of a rectangle with sides p and 1 − p. It is biggest when the two sides are equal, at p = 0.5. Push the slider towards either end and the rectangle becomes a sliver. Right: the same area as a bar, riding on the arch of all possible weights.');
  draw();
}
function ex2B(pane) {
  badge(pane);
  let p = 0.5, presses = 0, hist = [], coins = null;
  const svg = fig(720, 300), g = S('g'); svg.append(g);
  const ro = readout();
  const sl = K.slider({ label: 'prediction for all 20 sites', min: 0.02, max: 0.98, step: 0.01, value: p, format: (v) => v.toFixed(2), onInput: (v) => { p = v; hist = []; coins = null; draw(); } });
  const run = () => { const R = K.rng(21 + presses++); coins = range(20).map(() => (R() < p ? 1 : 0)); hist.push(sum(coins)); if (hist.length > 10) hist.shift(); };
  function draw() {
    clear(g);
    for (let k = 0; k < 20; k++) g.append(S('circle', { cx: 40 + (k % 10) * 34, cy: 40 + Math.floor(k / 10) * 34, r: 14, class: coins ? (coins[k] ? 'ev' : 'nev') : 'lamp' }));
    g.append(T(400, 46, coins ? `events in this run: ${sum(coins)} of 20` : 'press "Run 20 sites"', { class: 't' }));
    const base = 270, hs = 6;
    g.append(S('line', { x1: 30, x2: 400, y1: base, y2: base, class: 'axis' }), T(30, 120, 'last 10 runs: number of events out of 20', { class: 'ts' }));
    hist.forEach((c, j) => { const x = 40 + j * 34; g.append(S('rect', { x, y: base - c * hs, width: 24, height: c * hs, class: 'okbar' }), T(x + 12, base - c * hs - 4, String(c), { class: 'ts', 'text-anchor': 'middle' })); });
    if (hist.length >= 2) {
      const lo = Math.min(...hist), hi = Math.max(...hist), bx = 40 + hist.length * 34 + 6;
      g.append(S('path', { d: `M${bx},${base - lo * hs} h10 V${base - hi * hs} h-10`, class: 'ink' }), T(bx + 16, base - (lo + hi) / 2 * hs + 4, `spread of these runs: ${lo} to ${hi}`, { class: 'ts' }));
    }
    ro.textContent = `Expected spread (standard deviation: the typical distance from the average) of the count: ${Math.sqrt(20 * p * (1 - p)).toFixed(1)}. Weight per site p × (1 − p) = ${fw(p * (1 - p))}.`;
  }
  pane.append(sl.el, ctl(K.button('Run 20 sites', () => { run(); draw(); }), K.button('Run 10 times', () => { for (let k = 0; k < 10; k++) run(); draw(); }), K.button('Reset', () => { hist = []; coins = null; presses = 0; draw(); })), svg, ro);
  cap(pane, 'Twenty sites with the same prediction. When the prediction is near 0.5 the number of events varies a lot from run to run. Near 0 or 1 it hardly varies. The weight p × (1 − p) is that variability, per site.');
  draw();
}

// ---------- exhibit 3: bands ----------
function ex3A(pane) {
  badge(pane);
  const ctx = t1ctx(), d = t1(), n = d.n, rank = new Int32Array(n);
  sortByP(d.p).forEach((i, k) => { rank[i] = k; });
  const J = K.rng(31), jit = range(n).map(() => (J() * 2 - 1) * 40);
  const svg = fig(720, 390), bgG = S('g'), g = S('g'), segG = S('g'), hitG = S('g'); svg.append(bgG, g, segG, hitG);
  const dots = range(n).map((i) => S('circle', { r: 3, class: d.y[i] ? 'ev' : 'nev' }));
  const sticks = range(n).map((i) => S('line', { class: d.y[i] ? 'up' : 'dn', 'stroke-width': 1 }));
  const rx = (i) => 40 + rank[i] / (n - 1) * 640, Y0 = 190, KS = 150;
  const blockXY = (i) => [65 + (i % 60) * 10, 80 + Math.floor(i / 60) * 10], sortXY = (i) => [rx(i), 150 + jit[i]];
  let state = 0, levelled = false, anim = null;
  const ro = readout(), lvl = K.button('Level the bands', () => setLevel(!levelled));
  const bandMeanR = ctx.members.map((idx) => sum(idx.map((i) => ctx.r[i])) / idx.length);
  const bandX = (b) => [rx(ctx.members[b][0]) - 2, rx(ctx.members[b][ctx.members[b].length - 1]) + 2];
  function place(t) { dots.forEach((c, i) => { const [ax, ay] = blockXY(i), [bx, by] = sortXY(i); c.setAttribute('cx', ax + (bx - ax) * t); c.setAttribute('cy', ay + (by - ay) * t); }); }
  function drawSticks(t) {
    sticks.forEach((l, i) => { const v = ctx.r[i] - t * ctx.w[i] * ctx.mu[ctx.band[i]], x = rx(i); l.setAttribute('x1', x); l.setAttribute('x2', x); l.setAttribute('y1', Y0); l.setAttribute('y2', Y0 - v * KS); });
    clear(segG);
    segG.append(S('line', { x1: 36, x2: 684, y1: Y0, y2: Y0, class: 'axis' }));
    ctx.members.forEach((_, b) => { const [x0, x1] = bandX(b), v = (1 - t) * bandMeanR[b]; segG.append(S('line', { x1: x0, x2: x1, y1: Y0 - v * KS, y2: Y0 - v * KS, class: 'net' })); });
  }
  function drawCuts() {
    ctx.members.forEach((_, b) => {
      const [x0, x1] = bandX(b);
      if (b % 2 === 0) bgG.append(S('rect', { x: x0, y: 40, width: x1 - x0, height: 330, class: 'bandbg' }));
      if (b > 0) bgG.append(S('line', { x1: x0, x2: x0, y1: 40, y2: 370, class: 'barline', style: { stroke: 'var(--muted)' } }));
      bgG.append(T((x0 + x1) / 2, 34, `band ${b + 1}`, { class: 'ts', 'text-anchor': 'middle' }));
      hitG.append(S('rect', { x: x0, y: 40, width: x1 - x0, height: 330, class: 'hit-area', onmouseenter: () => bandInfo(b), onclick: () => bandInfo(b) }));
    });
  }
  function drawPLine() {
    const pts = range(n).map((k) => k); const o = sortByP(d.p);
    bgG.append(S('polyline', { points: pts.filter((k) => k % 5 === 0 || k === n - 1).map((k) => `${40 + k / (n - 1) * 640},${360 - d.p[o[k]] * 140}`).join(' '), class: 'pred', fill: 'none', 'stroke-width': 2 }),
      T(40, 378, 'prediction, low → high (step line)', { class: 'ts' }));
  }
  function bandInfo(b) {
    const idx = ctx.members[b], ps = idx.map((i) => d.p[i]);
    ro.textContent = `band ${b + 1}: ${idx.length} sites, predictions ${Math.min(...ps).toFixed(2)}–${Math.max(...ps).toFixed(2)}, average miss before levelling ${sgn(bandMeanR[b], 3)}`;
  }
  function setState(s) {
    const prev = state; state = s; anim && anim.cancel(); clear(bgG); clear(segG); clear(hitG);
    if (s <= 2) {
      sticks.forEach((l) => l.remove()); dots.forEach((c) => { if (!c.parentNode) g.append(c); });
      if (s === 1 && prev === 0 && pane.clientWidth >= 420) anim = K.animate(900, place); else place(s === 0 ? 0 : 1);
      if (s >= 1) drawPLine();
      if (s >= 2) drawCuts();
      if (s === 0) legend(bgG, 65, 60);
    } else {
      dots.forEach((c) => c.remove()); sticks.forEach((l) => g.append(l));
      drawCuts(); drawSticks(levelled ? 1 : 0);
    }
    lvl.disabled = s !== 3;
  }
  function setLevel(v) { levelled = v; lvl.textContent = v ? 'Undo' : 'Level the bands'; anim && anim.cancel(); anim = K.animate(800, (t) => drawSticks(v ? t : 1 - t)); }
  const holder = E('div', {}); pane.append(holder);
  const enter = (k) => (st) => { if (svg.parentNode !== st) st.append(svg); setState(k); };
  K.stepper(holder, [
    { title: 'Unsorted', text: '600 sites in the order they were collected, coloured by outcome.', enter: enter(0) },
    { title: 'Sorted', text: 'Sites lined up from the lowest prediction to the highest. The step line underneath is the prediction.', enter: enter(1) },
    { title: 'Cut', text: 'Cut into six bands of 100 sites. Hover or tap a band to read it.', enter: enter(2) },
    { title: 'Level', text: 'Each site is now its residual stick. The thick line in each band is its average miss. Press "Level the bands" to remove it.', enter: enter(3) },
  ]);
  pane.append(ctl(lvl), ro);
  cap(pane, 'Sites are lined up from the lowest prediction to the highest, then cut into six bands of 100. Within each band the average miss is removed, so every band balances at zero. What is left is how sites differ from others the model scored the same.');
}
function ex3B(pane) {
  badge(pane);
  const d = t1(), band = t1ctx().band; let levelled = false, wrong = false, ctx = t1ctx(), anim = null, tl = 0;
  const svg = fig(720, 400), g = S('g'); svg.append(g);
  const ro = readout();
  function rebuild() { ctx = wrong ? prepare({ ...d, p: d.p.map((x, i) => (band[i] === 3 ? Math.min(0.999, x + 0.08) : x)) }, band, 6) : t1ctx(); }
  function draw(t) {
    tl = t; clear(g);
    for (let k = 0; k < 6; k++) {
      const b = 5 - k, zy = 38 + k * 61, idx = ctx.members[b]; let sv = 0;
      g.append(T(4, zy - 18, `band ${b + 1}`, { class: 'ts' }), S('line', { x1: 64, x2: 566, y1: zy, y2: zy, class: 'axis' }));
      idx.forEach((i, j) => { const v = ctx.r[i] - t * ctx.w[i] * ctx.mu[b]; sv += v; g.append(S('line', { x1: 66 + j * 5, x2: 66 + j * 5, y1: zy, y2: zy - v * 24, class: v > 0 ? 'up' : 'dn', 'stroke-width': 2.5 })); });
      const ang = clamp(sv / 5, -1, 1) * 15, cx = 630;
      g.append(S('polygon', { points: `${cx},${zy} ${cx - 8},${zy + 16} ${cx + 8},${zy + 16}`, class: 'inkf' }),
        S('line', { x1: cx - 40, x2: cx + 40, y1: zy, y2: zy, class: 'ink', 'stroke-width': 3, transform: `rotate(${ang.toFixed(2)} ${cx} ${zy})` }),
        T(cx + 48, zy + 5, sgn(sv, 1), { class: 'ts' }));
    }
    g.append(T(600, 392, 'sum of the band\'s sticks', { class: 'ts' }));
  }
  const lvl = K.button('Level the bands', () => { levelled = !levelled; lvl.textContent = levelled ? 'Undo' : 'Level the bands'; anim && anim.cancel(); const from = tl, to = levelled ? 1 : 0; anim = K.animate(800, (t) => draw(from + (to - from) * t)); });
  const wr = toggle('Make the model too high in band 4', (v) => {
    wrong = v; rebuild(); draw(levelled ? 1 : 0);
    const b = 3, before = sum(ctx.members[b].map((i) => ctx.r[i])), after = sum(ctx.members[b].map((i) => ctx.u[i]));
    ro.textContent = `band 4: sum of residuals before levelling ${sgn(before, 1)}; after levelling ${sgn(after, 1)}`;
  });
  pane.append(ctl(lvl, wr), svg, ro);
  cap(pane, 'Each shelf is a band. A tilted beam means the model is too high or too low for that whole band. Levelling removes the tilt. Try making the model wrong for one band: levelling absorbs it, so it cannot pass for a sequence effect.');
  draw(0);
}

// ---------- exhibit 4: adding up residuals by base ----------
function worked(host) {
  const rows = [['G', 1], ['G', 1], ['G', 0], ['A', 0], ['A', 0], ['C', 0], ['C', 1], ['T', 0]], p = 0.3, w = p * (1 - p);
  const r = rows.map(([, y]) => y - p), mean = sum(r) / r.length, mu = sum(r) / (w * r.length), u = r.map((x) => x - w * mu);
  const cells = BASES.map((b) => { const ix = range(8).filter((i) => rows[i][0] === b), Sa = sum(ix.map((i) => u[i])), Wa = w * ix.length; return { b, n: ix.length, Sa, Wa, q: Sa * Sa / Wa }; });
  const E2 = sum(u.map((x) => x * x / w)), ssw = sum(cells.map((c) => c.q)), stat = (ssw / 3) / ((E2 - ssw) / 4);
  host.append(E('h4', {}, 'Worked mini example '), K.toyBadge(),
    E('p', {}, 'One band of 8 sites, all with prediction 0.30 (weight 0.21 each). Position +3.'),
    table(['Site', 'Base at +3', 'Outcome', 'Residual', 'Levelled residual'], rows.map(([b, y], i) => [String(i + 1), b, String(y), sgn(r[i]), sgn(u[i], 3)]), [2, 3, 4]),
    E('p', {}, `Band average miss: (3 × 0.70 − 5 × 0.30) / 8 = ${sgn(mean, 3)}, removed from every site.`),
    table(['Cell', 'Sites', 'Sum of levelled residuals', 'Cell weight', 'Sum² ÷ weight'], [...cells.map((c) => [c.b, String(c.n), sgn(c.Sa, 3), c.Wa.toFixed(2), c.q.toFixed(3)]),
      ['all', '8', sgn(sum(cells.map((c) => c.Sa)) + 0, 3).replace('−0.000', '0.000').replace('+0.000', '0.000'), (8 * w).toFixed(2), ssw.toFixed(3)]], [1, 2, 3, 4]),
    E('p', {}, `Statistic = (${ssw.toFixed(3)} ÷ 3) ÷ ((${E2.toFixed(3)} − ${ssw.toFixed(3)}) ÷ 4) = ${(ssw / 3).toFixed(3)} ÷ ${((E2 - ssw) / 4).toFixed(3)} = ${stat.toFixed(2)}, where ${E2.toFixed(3)} is the sum over sites of (levelled residual)² ÷ weight. Eight sites are far too few to say anything; the full toy has 600.`));
}
function statRows(g, vals, labels, bar, { y0, x0 = 110, x1 = 680, rowH = 18, vmax }) {
  vals.forEach((v, k) => {
    const y = y0 + k * rowH, hit = v > bar, xe = xOf(v, vmax, x0, x1);
    g.append(T(x0 - 8, y + rowH - 6, labels[k], { class: 'ts', 'text-anchor': 'end' }),
      S('rect', { x: x0, y: y + 2, width: xe - x0, height: rowH - 5, class: hit ? 'hitbar' : 'okbar' }),
      T(xe + 5, y + rowH - 6, v.toFixed(2) + (hit ? '  hit' : ''), { class: hit ? 'hitlbl' : 'ts' }));
  });
  vBar(g, xOf(bar, vmax, x0, x1), y0 - 14, y0 + vals.length * rowH + 2, `bar ${bar.toFixed(2)}`);
}
function ex4A(pane) {
  badge(pane);
  const ctx = t1ctx(), obs = t1obs(), nul = t1null(), n = ctx.n, P = ctx.codes;
  let pos = 5, nb = 6, anim = null, hover = 2;
  let maxTot = 0;
  for (const c of P) for (let a = 0; a < 4; a++) { let up = 0, dn = 0; for (let i = 0; i < n; i++) if (c[i] === a) { if (ctx.u[i] > 0) up += ctx.u[i]; else dn -= ctx.u[i]; } maxTot = Math.max(maxTot, up, dn); }
  const KS = Math.min(6, 132 / maxTot), Y0 = 176, binX = (a) => 18 + a * 176;
  const svg = fig(720, 480), bg = S('g'), g = S('g'), fg = S('g'); svg.append(bg, g, fg);
  const rects = range(n).map((i) => { const r = S('rect', { class: ctx.u[i] > 0 ? 'upf' : 'dnf', width: 30, x: 346, y: Y0, height: 0 }); g.append(r); return r; });
  const cur = range(n).map(() => ({ x: 346, y: Y0, h: 0 }));
  const ro = readout();
  function targets() {
    const tg = range(n).map(() => ({ x: 346, y: Y0, h: 0 })), up = [0, 0, 0, 0], dn = [0, 0, 0, 0], c = P[pos];
    for (let b = 0; b < nb; b++) for (const i of ctx.members[b]) {
      const a = c[i], h = Math.abs(ctx.u[i]) * KS, x0 = binX(a);
      if (ctx.u[i] > 0) { tg[i] = { x: x0 + 44, y: Y0 - up[a] - h, h }; up[a] += h; } else { tg[i] = { x: x0 + 80, y: Y0 + dn[a], h }; dn[a] += h; }
    }
    return tg;
  }
  function cellInfo() {
    const c = P[pos], Sa = [0, 0, 0, 0], Wa = [0, 0, 0, 0], Na = [0, 0, 0, 0];
    for (let b = 0; b < nb; b++) for (const i of ctx.members[b]) { Sa[c[i]] += ctx.u[i]; Wa[c[i]] += ctx.w[i]; Na[c[i]]++; }
    return { Sa, Wa, Na };
  }
  function apply(t, from, to) {
    rects.forEach((r, i) => { const a = from[i], b = to[i], o = cur[i]; o.x = a.x + (b.x - a.x) * t; o.y = a.y + (b.y - a.y) * t; o.h = a.h + (b.h - a.h) * t; r.setAttribute('x', o.x); r.setAttribute('y', o.y); r.setAttribute('height', Math.max(0, o.h)); });
  }
  function layout(animated) {
    anim && anim.cancel();
    const from = cur.map((o) => ({ ...o })), to = targets();
    if (animated) anim = K.animate(800, (t) => apply(t, from, to)); else apply(1, from, to);
    drawFixed();
  }
  function info(a) {
    hover = a; const { Sa, Wa, Na } = cellInfo();
    ro.textContent = `${BASES[a]} at ${POS6[pos]}: ${Na[a]} sites, sum ${sgn(Sa[a], 1)}, cell weight ${Wa[a].toFixed(1)}, wander ±${(2 * Math.sqrt(Wa[a])).toFixed(1)}` + (nb < 6 ? ` (bands 1–${nb} only)` : '') + `. Scale: a residual of 1 is ${KS.toFixed(1)} px tall.`;
  }
  function drawFixed() {
    clear(bg); clear(fg);
    const { Sa, Wa } = cellInfo();
    for (let a = 0; a < 4; a++) {
      const x0 = binX(a), wd = 2 * Math.sqrt(Wa[a]) * KS, out = Math.abs(Sa[a]) > 2 * Math.sqrt(Wa[a]);
      bg.append(tile(x0 + 62, 4, 28, BASES[a]), S('rect', { x: x0 + 36, y: Y0 - wd, width: 84, height: 2 * wd, class: 'wtband' }), S('line', { x1: x0 + 30, x2: x0 + 126, y1: Y0, y2: Y0, class: 'axis' }));
      fg.append(S('line', { x1: x0 + 30, x2: x0 + 126, y1: Y0 - Sa[a] * KS, y2: Y0 - Sa[a] * KS, class: 'net' }),
        T(x0 + 78, 338, `sum ${sgn(Sa[a], 1)}`, { class: out ? 'hitlbl' : 'ts', 'text-anchor': 'middle' }),
        S('rect', { x: x0 + 20, y: 36, width: 116, height: 310, class: 'hit-area', onmouseenter: () => info(a), onclick: () => info(a) }));
    }
    fg.append(T(4, 360, 'Audit statistic per position (all six bands)', { class: 'ts' }));
    statRows(fg, obs.s1, POS6, nul.bar1, { y0: 372, vmax: Math.max(15, ...obs.s1) * 1.08 });
    fg.append(S('rect', { x: 0, y: 368 + pos * 18, width: 712, height: 18, class: 'sel' }));
    info(hover);
  }
  const posB = chooser(POS6.map((p) => 'position ' + p), (k) => { pos = k; layout(true); }, 5);
  const stepB = K.button('Step through bands', () => { nb = nb >= 6 ? 1 : nb + 1; stepB.textContent = nb >= 6 ? 'Step through bands' : `Add band ${nb + 1}`; layout(true); });
  pane.append(posB, ctl(stepB, K.button('Show all bands', () => { nb = 6; stepB.textContent = 'Step through bands'; layout(true); })), svg, ro);
  cap(pane, 'Every stick is one site\'s levelled residual, dropped into a bin by the base at the chosen position. Up-sticks and down-sticks stack separately; the thick marker is their net, the cell sum. The shaded band is how far a sum wanders by chance. At +3 the G bin sits far outside its band: the model is too low whenever that base is G.');
  layout(true);
}
function ex4B(pane) {
  badge(pane);
  const ctx = t1ctx(), d = t1(); let pos = 5, lev = false;
  const svg = fig(720, 330), g = S('g'); svg.append(g);
  function pile(cx, yb, count, cls) { for (let k = 0; k < count; k++) g.append(S('rect', { x: cx - 25 + (k % 10) * 5, y: yb - 5 - Math.floor(k / 10) * 5, width: 4, height: 4, class: cls })); }
  function draw() {
    clear(g); const c = ctx.codes[pos];
    for (let a = 0; a < 4; a++) {
      let ex = 0, hap = 0, Wa = 0;
      for (let i = 0; i < ctx.n; i++) if (c[i] === a) { ex += d.p[i] + (lev ? ctx.w[i] * ctx.mu[ctx.band[i]] : 0); hap += d.y[i]; Wa += ctx.w[i]; }
      const gap = hap - ex, th = clamp(gap / (2 * Math.sqrt(Wa)), -1, 1) * 20 * Math.PI / 180, cx = 90 + a * 180, py = 130, L = 52;
      const lx = cx - L * Math.cos(th), ly = py - L * Math.sin(th), rxp = cx + L * Math.cos(th), ryp = py + L * Math.sin(th);
      g.append(tile(cx - 14, 4, 28, BASES[a]), S('line', { x1: cx, x2: cx, y1: py, y2: 250, class: 'ink', 'stroke-width': 3 }), S('line', { x1: cx - 30, x2: cx + 30, y1: 250, y2: 250, class: 'ink', 'stroke-width': 3 }),
        S('line', { x1: lx, y1: ly, x2: rxp, y2: ryp, class: 'ink', 'stroke-width': 3 }), S('circle', { cx, cy: py, r: 4, class: 'inkf' }));
      for (const [x, y, cnt, cls, lbl] of [[lx, ly, Math.round(ex), 'predf', 'expected'], [rxp, ryp, hap, 'ev', 'happened']]) {
        g.append(S('line', { x1: x, x2: x, y1: y, y2: y + 26, class: 'grid' }), S('line', { x1: x - 27, x2: x + 27, y1: y + 26, y2: y + 26, class: 'ink', 'stroke-width': 2.5 }), T(x, y + 42, lbl, { class: 'ts', 'text-anchor': 'middle', style: { fontSize: '11px' } }));
        pile(x, y + 25, cnt, cls);
      }
      g.append(T(cx, 274, `expected ${ex.toFixed(1)}`, { class: 'ts', 'text-anchor': 'middle' }), T(cx, 292, `happened ${hap}`, { class: 'ts', 'text-anchor': 'middle' }),
        T(cx, 312, `gap ${sgn(gap, 1)}`, { class: Math.abs(gap) > 2 * Math.sqrt(Wa) ? 'hitlbl' : 't', 'text-anchor': 'middle' }));
    }
  }
  pane.append(chooser(POS6.map((p) => 'position ' + p), (k) => { pos = k; draw(); }, 5), ctl(toggle('show after levelling', (v) => { lev = v; draw(); })), svg);
  cap(pane, 'For each base, the left pan holds the number of events the model expected among those sites (one small square per expected event) and the right pan the number that happened. A level beam means the model is right for that base. The gap between the pans is the cell sum. After levelling, the expected pile includes each band\'s average miss, so the four gaps add to zero.');
  draw();
}
function ex4C(pane) {
  badge(pane);
  const ctx = t1ctx(); let pos = 5;
  const svg = fig(720, 340), g = S('g'); svg.append(g);
  const bandOrder = [].concat(...ctx.members);
  function draw() {
    clear(g); const c = ctx.codes[pos], Y0 = 105, KS = 70, Z = 260;
    const idx = [0, 1, 2, 3].flatMap((a) => bandOrder.filter((i) => c[i] === a));
    let k = 0, cum = 0; const ends = [], pts = [];
    let cmax = 1; { let cc = 0, last = -1; for (const i of idx) { if (c[i] !== last) { cc = 0; last = c[i]; } cc += ctx.u[i]; cmax = Math.max(cmax, Math.abs(cc)); } }
    const CS = 62 / cmax;
    g.append(S('line', { x1: 56, x2: 664, y1: Y0, y2: Y0, class: 'axis' }), S('line', { x1: 56, x2: 664, y1: Z, y2: Z, class: 'axis' }), T(4, Z - 70, 'running total', { class: 'ts' }), T(4, 26, 'levelled residuals', { class: 'ts' }));
    let start = 0;
    for (let a = 0; a < 4; a++) {
      const blk = idx.filter((i) => c[i] === a); cum = 0; const x0 = 60 + start;
      g.append(tile(x0 + blk.length / 2 - 12, 30, 24, BASES[a]), S('line', { x1: x0 - 0.5, x2: x0 - 0.5, y1: 30, y2: 330, class: 'grid' }));
      const line = [`${x0},${Z}`];
      blk.forEach((i, j) => { const x = x0 + j + 0.5; g.append(S('line', { x1: x, x2: x, y1: Y0, y2: Y0 - ctx.u[i] * KS, class: ctx.u[i] > 0 ? 'up' : 'dn' })); cum += ctx.u[i]; line.push(`${x},${Z - cum * CS}`); });
      g.append(S('polyline', { points: line.join(' '), class: 'ink', 'stroke-width': 2 }), S('circle', { cx: x0 + blk.length, cy: Z - cum * CS, r: 4, class: 'inkf' }),
        T(x0 + blk.length / 2, 330, `sum ${sgn(cum, 1)}`, { class: 'ts', 'text-anchor': 'middle' }));
      start += blk.length; ends.push(cum); pts.push(k); k++;
    }
  }
  pane.append(chooser(POS6.map((p) => 'position ' + p), (k) => { pos = k; draw(); }, 5), svg);
  cap(pane, 'A running total of residuals, restarted for each base. The sites are ordered by the base at the chosen position. A line that drifts steadily away from zero means that cell is systematically off; its end point is the cell sum.');
  draw();
}

// ---------- exhibit 5: pairs ----------
function pairSelect(ctx, j0, onPick) {
  return E('label', { class: 'kit-caption' }, 'pair of positions ', E('select', { onchange: (e) => onPick(+e.target.value) },
    ctx.prs.map(([a, b], j) => E('option', { value: j, selected: j === j0 }, `(${POS6[a]}, ${POS6[b]})`))));
}
function pairFit(ctx, j) {
  const [a, b] = ctx.prs[j], f = o2fit(sums2(ctx.codes[a], ctx.codes[b], ctx.u), ctx.W2[j]);
  const m = range(16).map((c) => f.al[c >> 2] + f.be[c & 3]);
  return { ...f, m, left: range(16).map((c) => f.z[c] - m[c]), vmax: Math.max(...Array.from(f.z, Math.abs)) };
}
function ex5A(pane) {
  badge(pane);
  const ctx = t1ctx(), obs = t1obs(), nul = t1null(); let j = ctx.prs.findIndex(([a, b]) => a === 1 && b === 4), step = 0;
  const svgs = [0, 1, 2].map(() => fig(240, 270)), gs = svgs.map((s) => { const g = S('g'); s.append(g); return g; }), stat = fig(720, 64), gst = S('g'); stat.append(gst);
  const titles = ['cell average', '− each position alone', '= left over'];
  function grid(g, vals, vmax, k, f) {
    const [pa, pb] = ctx.prs[j], s = 40, ox = 74, oy = 74;
    BASES.forEach((b, i) => { g.append(tile(4, oy + i * s + 9, 22, b), tile(ox + i * s + 9, 4, 22, b)); });
    g.append(T(120, 262, titles[k], { class: 't', 'text-anchor': 'middle' }), T(2, 66, POS6[pa] + ' ↓', { class: 'ts' }), T(ox, 44, POS6[pb] + ' →', { class: 'ts' }));
    if (!vals) { g.append(S('rect', { x: ox, y: oy, width: 4 * s, height: 4 * s, class: 'cellbox' })); return; }
    vals.forEach((v, c) => divCell(g, ox + (c & 3) * s, oy + (c >> 2) * s, s, v, vmax));
    if (k === 1) for (let i = 0; i < 4; i++) { divCell(g, 30, oy + i * s, s - 4, f.al[i], vmax, -1); divCell(g, ox + i * s, 30, s - 4, f.be[i], vmax, -1); }
    if (k === 2 && j === ctx.prs.findIndex(([a, b]) => a === 1 && b === 4)) range(16).filter((c) => (c >> 2) + (c & 3) === 3).forEach((c) => g.append(S('rect', { x: ox + (c & 3) * s + 2, y: oy + (c >> 2) * s + 2, width: s - 4, height: s - 4, class: 'outl' })));
  }
  function draw() {
    const f = pairFit(ctx, j); gs.forEach(clear); clear(gst);
    grid(gs[0], Array.from(f.z), f.vmax, 0, f); grid(gs[1], step >= 1 ? f.m : null, f.vmax, 1, f); grid(gs[2], step >= 2 ? f.left : null, f.vmax, 2, f);
    if (step >= 3) { const v = obs.s2[j], [a, b] = ctx.prs[j]; statRows(gst, [v], [`(${POS6[a]}, ${POS6[b]})`], nul.bar2, { y0: 22, vmax: Math.max(10, v * 1.1), rowH: 24 }); }
    else gst.append(T(10, 40, 'The statistic for this pair appears at step 4.', { class: 'ts' }));
  }
  pane.append(ctl(pairSelect(ctx, j, (v) => { j = v; draw(); })));
  const holder = E('div', {}); pane.append(holder);
  K.stepper(holder, [
    { title: 'Cell averages', text: 'The average levelled residual in each of the sixteen cells (cell sum ÷ cell weight).', enter: (st) => { mount(st); step = 0; draw(); } },
    { title: 'Each position alone', text: 'The best fit of "row effect + column effect": the four row squares on the left and the four column squares on top.', enter: (st) => { mount(st); step = 1; draw(); } },
    { title: 'Left over', text: 'Subtract the middle grid from the left one.', enter: (st) => { mount(st); step = 2; draw(); } },
    { title: 'Statistic', text: 'The leftover, squared and weighted, becomes the pair statistic, compared with the order-2 bar from shuffling.', enter: (st) => { mount(st); step = 3; draw(); } },
  ]);
  function mount(st) { if (!st.firstChild) st.append(E('div', { class: 'row3' }, ...svgs), stat); }
  cap(pane, 'Left: the average levelled residual in each of the sixteen cells. Middle: the part that the two positions explain one at a time. Right: what remains. A pattern in the right-hand grid is a miss that needs both positions together. Try the pair (−1,+3): its pattern is a whole column, so it peels away completely.');
}
function ex5B(pane) {
  badge(pane);
  const ctx = t1ctx(); let j = ctx.prs.findIndex(([a, b]) => a === 1 && b === 4), fit = false, gaps = false;
  const svg = fig(720, 340), g = S('g'); svg.append(g);
  function draw() {
    clear(g); const f = pairFit(ctx, j), [pa, pb] = ctx.prs[j], X = (b) => 130 + b * 140, KS = 120 / (f.vmax || 1), Y = (v) => 165 - v * KS;
    g.append(S('line', { x1: 90, x2: 600, y1: Y(0), y2: Y(0), class: 'axis' }), T(10, 30, 'cell average residual', { class: 'ts' }), T(345, 332, `base at ${POS6[pb]}`, { class: 'ts', 'text-anchor': 'middle' }));
    BASES.forEach((b, i) => g.append(tile(X(i) - 12, 292, 24, b)));
    for (let a = 0; a < 4; a++) {
      const col = { stroke: K.baseColor(BASES[a]) };
      if (fit) g.append(S('polyline', { points: range(4).map((b) => `${X(b)},${Y(f.m[a * 4 + b])}`).join(' '), fill: 'none', 'stroke-width': 2, 'stroke-dasharray': '6 4', style: col }));
      if (gaps) range(4).forEach((b) => g.append(S('line', { x1: X(b) + (a - 1.5) * 4, x2: X(b) + (a - 1.5) * 4, y1: Y(f.z[a * 4 + b]), y2: Y(f.m[a * 4 + b]), class: 'ink', 'stroke-width': 2 })));
      g.append(S('polyline', { points: range(4).map((b) => `${X(b)},${Y(f.z[a * 4 + b])}`).join(' '), fill: 'none', 'stroke-width': 2.5, style: col }));
      range(4).forEach((b) => g.append(S('circle', { cx: X(b), cy: Y(f.z[a * 4 + b]), r: 4, style: { fill: K.baseColor(BASES[a]) } })));
    }
    // end labels, spread apart so they do not overlap
    const ends = range(4).map((a) => ({ a, y: Y(f.z[a * 4 + 3]) })).sort((p, q) => p.y - q.y);
    for (let k = 1; k < 4; k++) ends[k].y = Math.max(ends[k].y, ends[k - 1].y + 22);
    ends.forEach(({ a, y }) => g.append(S('line', { x1: X(3) + 4, x2: X(3) + 16, y1: Y(f.z[a * 4 + 3]), y2: y, class: 'grid' }), tile(X(3) + 16, y - 10, 20, BASES[a])));
    g.append(T(610, 30, `lines: base at ${POS6[pa]}`, { class: 'ts' }));
  }
  pane.append(ctl(pairSelect(ctx, j, (v) => { j = v; draw(); }), toggle('show parallel fit', (v) => { fit = v; draw(); }), toggle('show gaps', (v) => { gaps = v; draw(); })), svg);
  cap(pane, 'Each line follows one base at the first position across the four bases at the second. If the two positions act separately, the lines are parallel. Lines that cross mean the effect of one base depends on the other. The dashed lines are the best parallel fit; the gaps are what is left over.');
  draw();
}

// ---------- exhibit 6: shuffling within bands ----------
function ex6A(pane) {
  badge(pane);
  const ctx = t1ctx(), obs = t1obs(), n = ctx.n;
  let R = K.rng(606), m1 = [], m2 = [], curU = ctx.u, curS = obs, ord = 1, hl = 5, ticks = false, src = null, anim = null, rain = null;
  const rib = new Int32Array(n); ctx.members.forEach((idx) => idx.forEach((i, j) => { rib[i] = j; }));
  const xs = (i) => 48 + rib[i] * 3.75, zy = (i) => 40 + (5 - ctx.band[i]) * 62;
  const svg = fig(720, 430), gS = S('g'), gB = S('g'); svg.append(gS, gB);
  for (let b = 0; b < 6; b++) gS.append(T(2, 40 + (5 - b) * 62 + 4, `band ${b + 1}`, { class: 'ts', style: { fontSize: '11px' } }));
  const lines = range(n).map(() => { const l = S('line', { 'stroke-width': 2 }); gS.append(l); return l; });
  const strips = range(n).map((i) => { const r = S('rect', { x: xs(i) - 1.5, y: zy(i) + 24, width: 3.2, height: 6 }); gS.append(r); return r; });
  const ro = readout();
  function drawSticks(t = 1) {
    for (let i = 0; i < n; i++) {
      const from = src ? xs(src[i]) : xs(i), x = from + (xs(i) - from) * t, l = lines[i];
      l.setAttribute('x1', x); l.setAttribute('x2', x); l.setAttribute('y1', zy(i)); l.setAttribute('y2', zy(i) - curU[i] * 22); l.setAttribute('class', curU[i] > 0 ? 'up' : 'dn');
    }
  }
  const drawStrips = () => { const c = ctx.codes[hl]; strips.forEach((r, i) => { r.style.fill = K.baseColor(BASES[c[i]]); }); };
  function drawRight(count = Infinity) {
    clear(gB);
    const vals = ord === 1 ? curS.s1 : curS.s2, vmax = ord === 1 ? 15 : 10, ms = (ord === 1 ? m1 : m2).slice(0, count), bar = ms.length >= 20 ? q95(ms) : null;
    const x0 = 450, x1 = 712, base = 190, top = 40, bw = (x1 - x0) / vals.length, yv = (v) => base - clamp(v / vmax, 0, 1) * (base - top), imax = vals.indexOf(Math.max(...vals));
    gB.append(T(x0, 22, src ? 'statistics for this shuffle' : 'statistics for the real data', { class: 'ts' }), S('line', { x1: x0, x2: x1, y1: base, y2: base, class: 'axis' }));
    vals.forEach((v, k) => {
      const lbl = ord === 1 ? POS6[k] : `(${POS6[ctx.prs[k][0]]},${POS6[ctx.prs[k][1]]})`, hit = bar != null && v > bar;
      gB.append(S('rect', { x: x0 + k * bw + 1.5, y: yv(v), width: bw - 3, height: base - yv(v), class: hit ? 'hitbar' : 'okbar', style: { cursor: ord === 1 ? 'pointer' : 'default' }, onclick: () => { if (ord === 1) { hl = k; drawStrips(); drawRight(); } } }, S('title', {}, `${lbl}: ${v.toFixed(2)}`)));
      if (k === imax) gB.append(S('rect', { x: x0 + k * bw + 0.5, y: yv(v) - 1, width: bw - 1, height: base - yv(v) + 1, class: 'outl' }), T(x0 + (k + 0.5) * bw, yv(v) - 5, 'tallest', { class: 'ts', 'text-anchor': 'middle' }));
      if (ord === 1) gB.append(T(x0 + (k + 0.5) * bw, base + 16, lbl, { class: k === hl ? 't' : 'ts', 'text-anchor': 'middle' }));
    });
    if (bar != null) hBar(gB, x0, x1 - 30, yv(bar));
    const hb = 398;
    gB.append(T(x0, 236, 'largest statistic in each shuffle', { class: 'ts' }));
    dotHist(gB, ms, { x0, x1, vmax, yBase: hb, hmax: 130, r: 2.5 });
    axisX(gB, x0, x1, hb + 2, vmax, ord === 1 ? [0, 5, 10, 15] : [0, 5, 10]);
    if (bar != null) vBar(gB, xOf(bar, vmax, x0, x1), 250, hb, 'bar');
    if (ticks) {
      const ov = ord === 1 ? obs.s1 : obs.s2, im = ov.indexOf(Math.max(...ov));
      ov.forEach((v, k) => gB.append(S('line', { x1: xOf(v, vmax, x0, x1), x2: xOf(v, vmax, x0, x1), y1: 244, y2: 258, class: 'ln-bad' })));
      gB.append(T(Math.min(x1 - 50, xOf(ov[im], vmax, x0, x1) - 4), 256, ord === 1 ? `${POS6[im]} real` : 'real pair', { class: 'hitlbl', 'text-anchor': 'end' }));
    }
    const ov = ord === 1 ? obs.s1 : obs.s2, im = ov.indexOf(Math.max(...ov)), name = ord === 1 ? POS6[im] : `(${POS6[ctx.prs[im][0]]},${POS6[ctx.prs[im][1]]})`;
    ro.textContent = `${ms.length} shuffles. ` + (bar != null ? `Bar (95 in 100 shuffles fall below it): ${bar.toFixed(2)}. ` : 'The bar appears after 20 shuffles. ') +
      (ticks ? `Largest real statistic: ${name} at ${ov[im].toFixed(2)}${bar != null ? (ov[im] > bar ? ', above the bar: a hit.' : ', below the bar.') : '.'}` : '');
  }
  function once() { const res = shuffleOnce(ctx, R); src = res.src; curU = res.u; curS = stats(ctx, curU); m1.push(Math.max(...curS.s1)); m2.push(Math.max(...curS.s2)); }
  const stop = () => { anim && anim.cancel(); rain && rain.cancel(); };
  pane.append(chooser(['order 1 (6 positions)', 'order 2 (15 pairs)'], (k) => { ord = k + 1; drawRight(); }),
    ctl(K.button('Shuffle once', () => { stop(); once(); anim = K.animate(800, drawSticks); drawRight(); }),
      K.button('Shuffle 200 times', () => { stop(); const before = m1.length; for (let k = 0; k < 200 && m1.length < 2000; k++) once(); drawSticks(1); const add = m1.length - before; rain = K.animate(1500, (t) => drawRight(before + Math.round(t * add))); }),
      K.button('Show the real data', () => { stop(); src = null; curU = ctx.u; curS = obs; ticks = true; drawSticks(); drawRight(); }),
      K.button('Reset', () => { stop(); R = K.rng(606); m1 = []; m2 = []; src = null; curU = ctx.u; curS = obs; ticks = false; drawSticks(); drawRight(); })), svg, ro);
  cap(pane, 'Residuals are swapped between sites in the same band; the DNA stays put (the coloured strip under each shelf is the base at the highlighted position; tap a bar to change it). Each shuffle gives six statistics, and the largest becomes one dot. After 200 shuffles the dots show how big the largest statistic gets by chance. The dashed line is the bar: 95 in 100 shuffles fall below it. The real statistic for +3 is far to the right of it.');
  drawStrips(); drawSticks(); drawRight();
}
function ex6B(pane) {
  badge(pane, E('span', { class: 'kit-caption' }, 'Going deeper'));
  const d = t1(), band = equalBands(d.p, 3); let distort = false, level = true, ctx, obs, res = null;
  const svg = fig(720, 420), g = S('g'); svg.append(g);
  const ro = readout();
  function build() { const p = distort ? d.p.map((x, i) => (band[i] === 2 ? Math.min(0.999, x + 0.08) : x)) : d.p; ctx = prepare({ ...d, p }, band, 3, level); obs = stats(ctx, ctx.u, { o2: false }); res = null; }
  function half(x0, title, ms) {
    g.append(T(x0 + 10, 18, title, { class: 't' }));
    for (let k = 0; k < 3; k++) {
      const b = 2 - k, zy = 60 + k * 54; g.append(S('line', { x1: x0 + 10, x2: x0 + 340, y1: zy, y2: zy, class: 'axis' }), T(x0 + 10, zy - 22, ['high', 'middle', 'low'][k] + ' predictions', { class: 'ts' }));
      ctx.members[b].forEach((i, j) => g.append(S('line', { x1: x0 + 20 + j * 1.6, x2: x0 + 20 + j * 1.6, y1: zy, y2: zy - ctx.u[i] * 18, class: ctx.u[i] > 0 ? 'up' : 'dn', 'stroke-width': 1.2 })));
    }
    const hb = 370, vmax = 12, X0 = x0 + 15, X1 = x0 + 340;
    g.append(T(x0 + 10, 222, 'largest statistic in each shuffle', { class: 'ts' }));
    if (ms) { dotHist(g, ms, { x0: X0, x1: X1, vmax, yBase: hb, hmax: 110, r: 2.5 }); vBar(g, xOf(q95(ms), vmax, X0, X1), 236, hb, `bar ${q95(ms).toFixed(2)}`); }
    axisX(g, X0, X1, hb + 2, vmax, [0, 4, 8, 12]);
    obs.s1.forEach((v, k) => g.append(S('line', { x1: xOf(v, vmax, X0, X1), x2: xOf(v, vmax, X0, X1), y1: 228, y2: 240, class: 'ln-bad' })));
    g.append(T(xOf(obs.s1[5], vmax, X0, X1) - 3, 236, '+3', { class: 'hitlbl', 'text-anchor': 'end' }));
  }
  function draw() {
    clear(g); half(0, 'shuffle within bands', res && res.w); half(370, 'shuffle anywhere', res && res.a);
    if (!res) { ro.textContent = 'Press "Shuffle 200 times". The short red ticks are the real statistics for the six positions.'; return; }
    const say = (ms) => { const b = q95(ms), hits = POS6.filter((_, k) => obs.s1[k] > b); return `bar ${b.toFixed(2)}; positions above it: ${hits.length ? hits.join(', ') : 'none'}`; };
    ro.textContent = `Within bands: ${say(res.w)}. Anywhere: ${say(res.a)}.`;
  }
  const lv = toggle('level the bands', (v) => { level = v; build(); draw(); }, true);
  const ds = toggle('make the model too high at high predictions', (v) => { distort = v; if (v) { level = false; lv.setOn(false); } build(); draw(); });
  pane.append(ctl(K.button('Shuffle 200 times', () => { res = { w: nullMax(ctx, K.rng(616), 200, { o2: false }).m1, a: nullMax(ctx, K.rng(617), 200, { o2: false, within: false }).m1 }; draw(); }), ds, lv), svg, ro);
  cap(pane, 'Left: residuals swapped only within a band. Right: swapped anywhere. Turn levelling off and make the model wrong for the top band: the bar climbs, and a real miss can hide under it. Levelling each band first keeps the bar where it should be.');
  build(); draw();
}

// ---------- exhibit 7: what a hit can mean ----------
function regionSplit(ctx, k) {
  const c = ctx.codes[k], Sp = [0, 0, 0, 0], Sr = [0, 0, 0, 0], Wa = [0, 0, 0, 0];
  for (let i = 0; i < ctx.n; i++) { (i < 600 ? Sp : Sr)[c[i]] += ctx.u[i]; Wa[c[i]] += ctx.w[i]; }
  return { Sp, Sr, Wa, Sa: Sp.map((x, a) => x + Sr[a]) };
}
function ex7A(pane) {
  badge(pane);
  const svg = fig(720, 470), H = hatch(svg), g = S('g'); svg.append(g); let st = 0;
  const r0 = t2res(0);
  let maxv = 1; for (let k = 0; k < 10; k++) { const q = regionSplit(r0.ctx, k); for (let a = 0; a < 4; a++) maxv = Math.max(maxv, Math.abs(q.Sa[a]), Math.abs(q.Sp[a]), 2 * Math.sqrt(q.Wa[a])); }
  const KS = 64 / maxv, Y0 = 196, ORD = [0, 3, 1, 2];
  const blockSites = (k) => { const run = Math.floor(k / 3), poor = run % 2 === 0, rb = Math.floor(run / 2) * 3 + (k % 3); return { poor, s0: (poor ? 0 : 600) + rb * 50 }; };
  function draw() {
    clear(g); const res = t2res(st >= 2 ? 1 : 0), ctx = res.ctx, d = t2();
    g.append(T(14, 22, 'a chromosome in 24 stretches (toy); fill = average residual', { class: 'ts' }));
    for (let k = 0; k < 24; k++) {
      const { poor, s0 } = blockSites(k); let m = 0; for (let i = s0; i < s0 + 50; i++) m += d.y[i] - d.p[i]; m /= 50;
      const x = 14 + k * 29; g.append(S('rect', { x, y: 32, width: 26, height: 30, rx: 5, class: m >= 0 ? 'pos' : 'neg', 'fill-opacity': (0.1 + 0.8 * clamp(Math.abs(m) / 0.2, 0, 1)).toFixed(2) }), S('rect', { x, y: 32, width: 26, height: 30, rx: 5, class: 'cellbox' }));
      if (st >= 1 && poor) g.append(S('rect', { x, y: 32, width: 26, height: 30, rx: 5, fill: H }));
    }
    if (st >= 1) g.append(S('rect', { x: 470, y: 70, width: 16, height: 12, fill: H }), T(492, 81, 'hatched: GC-poor stretches', { class: 'ts' }));
    for (let k = 0; k < 10; k++) {
      const x = 12 + k * 70, q = regionSplit(ctx, k);
      g.append(S('line', { x1: x, x2: x + 64, y1: Y0, y2: Y0, class: 'axis' }), T(x + 32, 290, POS10[k], { class: 'ts', 'text-anchor': 'middle' }));
      ORD.forEach((a, j) => {
        const bx = x + 2 + j * 16, wd = 2 * Math.sqrt(q.Wa[a]) * KS;
        g.append(S('rect', { x: bx, y: Y0 - wd, width: 13, height: 2 * wd, class: 'wtband' }), S('rect', { x: bx, y: 272, width: 13, height: 8, style: { fill: K.baseColor(BASES[a]) } }));
        if (st === 1) {
          const yp = Y0 - q.Sp[a] * KS, yt = yp - q.Sr[a] * KS;
          g.append(S('rect', { x: bx + 2, y: Math.min(Y0, yp), width: 9, height: Math.abs(Y0 - yp), fill: H, stroke: 'var(--ink)', 'stroke-width': 0.5 }), S('rect', { x: bx + 2, y: Math.min(yp, yt), width: 9, height: Math.abs(yp - yt), class: q.Sr[a] >= 0 ? 'pos' : 'neg' }));
        }
        g.append(S('line', { x1: bx - 1, x2: bx + 14, y1: Y0 - q.Sa[a] * KS, y2: Y0 - q.Sa[a] * KS, class: 'net', 'stroke-width': 2.5 }));
      });
    }
    g.append(T(12, 96, 'bins per position: A, T, C, G (shaded: how far a sum wanders by chance; thick line: cell sum)', { class: 'ts' }));
    const base = 450, hs = 130 / 10, bar = res.bar;
    res.obs.s1.forEach((v, k) => {
      const x = 12 + k * 70 + 17, h = clamp(v, 0, 10) * hs, hit = v > bar;
      g.append(S('rect', { x, y: base - h, width: 30, height: h, class: hit ? 'hitbar' : 'okbar' }), T(x + 15, base - h - 4, hit ? 'hit' : v.toFixed(1), { class: hit ? 'hitlbl' : 'ts', 'text-anchor': 'middle' }));
    });
    const yb = base - clamp(bar, 0, 10) * hs;
    g.append(S('line', { x1: 8, x2: 712, y1: base, y2: base, class: 'axis' }), S('line', { x1: 8, x2: 712, y1: yb, y2: yb, class: 'barline' }), T(8, yb - 4, `bar ${bar.toFixed(1)}`, { class: 'barlbl' }));
  }
  const r1 = t2res(0), h0 = r1.obs.s1.filter((v) => v > r1.bar).length;
  const lean = range(10).filter((k) => { const q = regionSplit(r1.ctx, k); return q.Sa[0] + q.Sa[3] > 0; }).length, h1 = t2res(1).obs.s1.filter((v) => v > t2res(1).bar).length;
  const holder = E('div', {}); pane.append(holder);
  const go = (k) => (stage) => { if (svg.parentNode !== stage) stage.append(svg); st = k; draw(); };
  K.stepper(holder, [
    { title: 'Run the audit', text: `Hits at ${h0} of the 10 positions, all leaning the same way: at ${lean} of 10 positions the A and T cells add up above zero, so the model is too low at A and T.`, enter: go(0) },
    { title: 'Colour the sites by where they are', text: 'Hatched stretches are GC-poor. In each bin the cell sum is split into the part from GC-poor sites (hatched) and the part from GC-rich sites: the positive sums at A and T come mostly from GC-poor sites.', enter: go(1) },
    { title: 'Compare within a region only', text: `Now each region is its own band, so levelling removes each region's average miss. Hits left: ${h1} of 10.`, enter: go(2) },
    { title: 'What that tells you', text: 'The hit was real; its cause was not the base.', enter: go(3) },
  ]);
  cap(pane, 'The model reads only sequence, and in this toy the sequence does nothing. Events are simply more common in one kind of region, and that region happens to be rich in A and T. The audit correctly reports that the model is off in a way that lines up with A and T. Comparing sites only within the same region makes every hit disappear. The hit was real; its cause was not the base.');
}
function ex7B(pane) {
  badge(pane);
  let byRegion = false, shown = false;
  const svg = fig(720, 270), g = S('g'); svg.append(g);
  const ORD = [0, 3, 1, 2], t1c = t1ctx();
  const grid = (ctx, P, labels, x0, vmax) => {
    for (let k = 0; k < P; k++) {
      const c = ctx.codes[k], Sa = [0, 0, 0, 0]; for (let i = 0; i < ctx.n; i++) Sa[c[i]] += ctx.u[i];
      g.append(T(x0 + k * 34 + 17, 52, labels[k], { class: 'ts', 'text-anchor': 'middle' }));
      ORD.forEach((a, r) => divCell(g, x0 + k * 34, 60 + r * 34, 34, Sa[a] / Math.sqrt(ctx.W1[k][a]), vmax, 1));
    }
    ORD.forEach((a, r) => g.append(tile(x0 - 28, 65 + r * 34, 24, BASES[a])));
  };
  function draw() {
    clear(g); const L = t2res(byRegion ? 1 : 0).ctx;
    grid(L, 10, POS10, 44, 4); grid(t1c, 6, POS6, 474, 4);
    g.append(T(44 + 170, 22, shown ? 'a regional cause' : 'Audit 1', { class: 'tl', 'text-anchor': 'middle' }), T(474 + 102, 22, shown ? 'a sequence cause' : 'Audit 2', { class: 'tl', 'text-anchor': 'middle' }),
      T(44, 222, 'number in each square: cell sum ÷ √(cell weight)', { class: 'ts' }), T(44, 242, byRegion ? 'Audit 1 is now banded by region.' : '', { class: 'ts' }));
  }
  pane.append(ctl(toggle('band by region (Audit 1)', (v) => { byRegion = v; draw(); }), K.button('Which is which?', () => { shown = true; draw(); })), svg);
  cap(pane, 'Two audits with hits. On the left, every position leans the same way: A and T up, C and G down. That uniform lean across the whole window is what a regional cause looks like. On the right, one cell at one position stands out, which is what a sequence effect looks like. A pattern is a clue, not proof.');
  draw();
}
function real7(host, D) {
  const R = D.chr18_region, rows = R.rows;
  host.append(E('h4', {}, 'Real data: chromosome 18, A>C mutations, 9-mer sequence model'));
  const svg = fig(720, 300), g = S('g'); svg.append(g);
  g.append(T(140, 14, 'total weight', { class: 'ts' }), T(250, 14, 'order-1 hits (of 20)', { class: 'ts' }), T(470, 14, 'order-2 hits (of 190)', { class: 'ts' }), T(616, 14, 'variant share', { class: 'ts' }));
  rows.slice(0, 3).forEach((r, k) => {
    const y = 26 + k * 92, side = 86 * Math.sqrt(r.W / rows[0].W);
    g.append(T(0, y + 30, r.group, { class: 't' }), T(0, y + 50, `${r.n_mb} stretches`, { class: 'ts' }),
      S('rect', { x: 140, y: y + 86 - side, width: side, height: side, class: 'wt' }), T(144 + side, y + 84, K.fmt.int(r.W), { class: 'ts' }));
    for (let t = 0; t < 20; t++) g.append(S('rect', { x: 250 + t * 10, y: y + 30, width: 8, height: 14, class: t < r.o1 ? 'hitbar' : 'cellbox' }));
    g.append(T(250, y + 62, `${r.o1} of 20`, { class: 'ts' }));
    for (let t = 0; t < 190; t++) g.append(S('rect', { x: 470 + (t % 19) * 7, y: y + 8 + Math.floor(t / 19) * 7, width: 6, height: 6, class: t < r.o2 ? 'hitbar' : 'cellbox' }));
    g.append(T(470, y + 88, `${r.o2} of 190`, { class: 'ts' }));
    const bw = r.variant_share / 0.3 * 90;
    g.append(S('rect', { x: 616, y: y + 30, width: bw, height: 16, class: 'okbar' }), S('line', { x1: 616 + 0.25 / 0.3 * 90, x2: 616 + 0.25 / 0.3 * 90, y1: y + 24, y2: y + 52, class: 'barline' }), T(616, y + 66, K.fmt.pct(r.variant_share), { class: 'ts' }));
  });
  g.append(T(616, 296, 'dashed tick: model average 25%', { class: 'ts' }));
  host.append(svg, E('p', { class: 'kit-caption' }, 'Chromosome 18, A>C mutations, audited in three groups of million-base stretches. The GC-poor group has more variants than the model\'s 25% and most of the hits. The GC-rich group has almost none. The squares show total weight, because groups with more weight can detect smaller misses. The grouping was chosen after seeing the data.'),
    table(['Megabase stretches', 'Number of stretches', 'Sites', 'Total weight', 'Variant share (model average: 25%)', 'Order-1 hits (of 20 positions)', 'Order-2 hits (of 190 pairs)'],
      rows.map((r) => [r.group, String(r.n_mb), K.fmt.int(r.n), K.fmt.int(r.W), r.variant_share == null ? '—' : K.fmt.pct(r.variant_share), String(r.o1), String(r.o2)]), [1, 2, 3, 4, 5, 6]),
    E('p', {}, `Also: the correlation between a megabase's GC content and its average residual is ${R.corr_mb_gc_vs_resid.toFixed(2).replace('-', '−')} (38 megabases). At ${R.positions_with_negative_gc_minus_at} of 20 positions the residual is lower where the base is G or C than where it is A or T.`),
    srcNote('Source: <code>benchmarks/results/a3_germline/a3_chr18_diagnostic.json</code>, key <code>chr18_A&gt;C</code> (<code>gc_domain_split</code>, <code>baseline_distal</code>, <code>corr_mb_gc_vs_resid</code>, <code>per_pos_gc_minus_at_logit</code>); middle row also in <code>A3_GERMLINE_RESULTS.md</code> §3.1. "25%" is the design ratio of one variant to three controls (same file, §3). The three rows have different total weights, so their hit counts are not directly comparable; the weights are shown for that reason. A repeat of the all-together run with a different random seed gave 12 order-2 hits instead of 15. Differences of a few hits are noise (<code>docs/interim_audit.md</code>, sixth pass).'));
}

// ---------- exhibit 8: power ----------
const t3p = (s) => Float64Array.from(t3z(), (z) => clamp(sig(s * z), 0.001, 0.999));
function ex8A(pane) {
  badge(pane);
  const z = t3z(), J = K.rng(81), jit = Array.from(z, () => J()); let s = 0;
  const top = fig(720, 230), gT = S('g'), gA = S('g'); top.append(gA, gT);
  axisX(gA, 40, 680, 206, 1, [0, 0.25, 0.5, 0.75, 1]); gA.append(T(690, 210, 'prediction', { class: 'ts', 'text-anchor': 'end', dy: 30 }));
  const dots = Array.from(z, () => { const c = S('circle', { class: 'dot-a' }); gT.append(c); return c; });
  const bl = fig(360, 230), br = fig(360, 230), gL = S('g'), gR = S('g'); bl.append(gL); br.append(gR);
  const ro = readout();
  const sl = K.slider({ label: 'how sharp is the model?', min: 0, max: 10, step: 0.1, value: 0, format: (v) => (+v).toFixed(1), onInput: (v) => { s = v; draw(); } });
  const snap = (lbl, v) => K.button(lbl, () => { s = v; sl.set(v); draw(); });
  function draw() {
    const p = t3p(s); let W = 0;
    p.forEach((pi, i) => { const w = pi * (1 - pi); W += w; const c = dots[i]; c.setAttribute('cx', 40 + pi * 640); c.setAttribute('cy', 14 + jit[i] * 180); c.setAttribute('r', (1 + 3 * Math.sqrt(w / 0.25)).toFixed(2)); c.setAttribute('fill-opacity', (0.12 + 0.88 * w / 0.25).toFixed(2)); });
    clear(gL); clear(gR);
    const side = 160 * Math.sqrt(W / 500);
    gL.append(S('rect', { x: 40, y: 200 - 160, width: 160, height: 160, class: 'ghost' }), S('rect', { x: 40, y: 200 - side, width: side, height: side, class: 'wt' }),
      T(210, 60, 'dashed: the model', { class: 'ts' }), T(210, 76, 'that knows nothing', { class: 'ts' }),
      T(10, 222, `total weight ${W.toFixed(0)} = about ${K.fmt.int(4 * W)} coin flips`, { class: 'ts' }));
    const stat = 1 + 0.0225 * W, Y = (v) => 200 - clamp(v, 0, 14) / 14 * 170, found = stat > 4, dmin = Math.sqrt(48 / W);
    gR.append(S('line', { x1: 30, x2: 100, y1: 200, y2: 200, class: 'axis' }), S('rect', { x: 45, y: Y(stat), width: 36, height: 200 - Y(stat), class: found ? 'hitbar' : 'okbar' }),
      T(63, Y(stat) - 6, stat.toFixed(1), { class: 'ts', 'text-anchor': 'middle' }), T(10, 222, 'expected statistic (approximation)', { class: 'ts' }),
      T(110, 30, found ? 'found' : 'missed, although', { class: found ? 'hitlbl' : 't' }), T(110, 46, found ? '' : 'it is still there', { class: 't' }));
    hBar(gR, 30, 100, Y(4), 'bar 4');
    const X = (v) => 150 + clamp(v, 0, 1.2) / 1.2 * 190;
    gR.append(T(150, 80, 'smallest miss the audit can see', { class: 'ts' }), S('line', { x1: X(0), x2: X(1.2), y1: 130, y2: 130, class: 'axis' }),
      S('rect', { x: X(0), y: 122, width: X(dmin) - X(0), height: 16, fill: 'none' }), S('rect', { x: X(dmin), y: 122, width: X(1.2) - X(dmin), height: 16, class: 'ruled' }),
      S('line', { x1: X(0.6), x2: X(0.6), y1: 114, y2: 146, class: 'ln-bad' }), T(X(0.6), 162, 'hidden miss 0.6', { class: 'hitlbl', 'text-anchor': 'middle' }),
      S('polygon', { points: `${X(dmin)},120 ${X(dmin) - 6},110 ${X(dmin) + 6},110`, class: 'inkf' }), T(X(dmin), 104, dmin > 1.2 ? '> 1.2' : dmin.toFixed(2), { class: 'ts', 'text-anchor': 'middle' }),
      T(150, 190, 'shaded: sizes it can see (log-odds)', { class: 'ts' }));
    ro.textContent = `sharpness ${s.toFixed(1)}: total weight ${W.toFixed(1)}; expected statistic for the hidden miss ${stat.toFixed(2)} against a bar of 4.0; smallest visible miss ${dmin.toFixed(2)} in log-odds.`;
  }
  pane.append(sl.el, ctl(snap('knows nothing', 0), snap('decent', 2), snap('nearly perfect', 8)), top, E('div', { class: 'row2' }, bl, br), ro,
    E('p', { class: 'must' }, 'A sharp model is a good model. It is just hard to audit this way.'));
  cap(pane, 'Each dot is a site, placed at the model\'s prediction and drawn larger the more weight it carries (the up-and-down spread is only to keep dots apart). Make the model sharper and the dots crowd to the ends and fade. The square is the total weight. The hidden miss in the data never changes, but the audit\'s statistic for it shrinks with the square, and at some point drops under the bar.');
  draw();
}
function ex8B(pane) {
  withReal(pane, (box, D) => {
    const rows = D.power_chr9_5ss.rows, W0 = rows[0].total_weight; let coins = false, cells = false;
    const svg = fig(720, 360), g = S('g'); svg.append(g);
    const xs = [20, 300, 470];
    function draw() {
      clear(g);
      rows.forEach((r, k) => {
        const side = 220 * Math.sqrt(r.total_weight / W0), x = xs[k], yb = 240, flips = 4 * r.total_weight;
        if (!coins) g.append(S('rect', { x, y: yb - side, width: side, height: side, class: 'wt' }));
        else { const nd = Math.round(flips / 10), cols = Math.ceil(Math.sqrt(nd)), pitch = side / cols; for (let i = 0; i < nd; i++) g.append(S('circle', { cx: x + (i % cols + 0.5) * pitch, cy: yb - (Math.floor(i / cols) + 0.5) * pitch, r: pitch * 0.36, class: 'dot-a' })); }
        if (cells) { for (let q = 1; q < 4; q++) g.append(S('line', { x1: x + q * side / 4, x2: x + q * side / 4, y1: yb - side, y2: yb, class: 'ink' }), S('line', { x1: x, x2: x + side, y1: yb - q * side / 4, y2: yb - q * side / 4, class: 'ink' })); g.append(T(x, yb - side - 8, `about ${K.fmt.int(flips / 16)} per cell`, { class: 'ts' })); }
        g.append(T(x, yb + 20, r.model, { class: 't' }), T(x, yb + 38, `weight ${K.fmt.int(r.total_weight)}`, { class: 'ts' }), T(x, yb + 56, `≈ ${K.fmt.int(flips)} coin flips`, { class: 'ts' }),
          T(x, yb + 74, `hits ${r.o1}/${r.o1_of} · ${r.o2}/${r.o2_of}`, { class: 'ts' }));
      });
      if (coins) g.append(T(20, 16, 'one dot = 10 coin flips', { class: 'ts' }));
      if (cells) g.append(T(20, 34, 'one pair of positions splits these among 16 cells', { class: 'ts' }));
    }
    box.append(ctl(toggle('show as coin flips', (v) => { coins = v; draw(); }), toggle('per cell', (v) => { cells = v; draw(); })), svg);
    box.append(E('p', { class: 'kit-caption' }, 'Total weight for three models audited on the same 29,044 sites. Area is weight. The most accurate model leaves a square about one thirty-third the area of the constant model\'s. Its zero hits come from that small square.'));
    draw();
  });
}
function ex8C(pane) {
  badge(pane);
  const row = E('div', { class: 'row2' }), sets = [6, 1].map((s) => { const p = Array.from(t3p(s)).sort((a, b) => a - b), n = p.length; const bw = range(64).map((b) => { let t = 0; for (let i = Math.floor(b * n / 64); i < Math.floor((b + 1) * n / 64); i++) t += p[i] * (1 - p[i]); return t; }); return { s, bw }; });
  const top = Math.max(...sets.flatMap((x) => x.bw)); const notes = [];
  sets.forEach(({ s, bw }) => {
    const svg = fig(360, 260), g = S('g'); svg.append(g); const tot = sum(bw);
    const ord = range(64).sort((a, b) => bw[b] - bw[a]); let acc = 0, k = 0; while (acc < 0.8 * tot) acc += bw[ord[k++]];
    const set = ord.slice(0, k), lo = Math.min(...set), hi = Math.max(...set), two = (bw[ord[0]] + bw[ord[1]]) / tot;
    bw.forEach((v, b) => g.append(S('rect', { x: 20 + b * 5, y: 210 - v / top * 160, width: 4, height: v / top * 160, class: 'wt' })));
    g.append(S('line', { x1: 18, x2: 342, y1: 210, y2: 210, class: 'axis' }), S('path', { d: `M${20 + lo * 5},222 v8 H${24 + hi * 5} v-8`, class: 'ink' }),
      T(20, 248, `${k} of 64 bands hold 80% of the weight`, { class: 'ts' }), T(20, 24, `sharpness ${s}: total weight ${tot.toFixed(0)}`, { class: 't' }), T(20, 42, `largest two bands: ${K.fmt.pct(two, 0)}`, { class: 'ts' }));
    row.append(svg); notes.push({ s, k, two });
  });
  pane.append(row);
  cap(pane, `Total weight split across the 64 bands. For the sharp toy model (sharpness 6) the weight sits in the middle bands where the model is unsure: ${notes[0].k} of 64 bands hold 80% of it and the bands at either end are stubs, so the audit is really a test on those sites. For the gentler model (sharpness 1) it takes ${notes[1].k} bands. In the real SpliceAI audits, two bands held 76–83% of the weight.`);
}
function real8(host, D) {
  const P = D.power_chr9_5ss;
  host.append(E('h4', {}, `Real data: 5′ splice sites on chromosome 9, real sites against random decoys (${K.fmt.int(P.n_sites)} sites)`),
    table(['Model', 'How well it separates real sites from decoys (AUROC; 0.5 = guessing, 1 = perfect)', 'Total weight', 'Coin-flip equivalent (4 × weight)', 'Sites with prediction between 0.05 and 0.95', 'Order-1 hits (of 38)', 'Order-2 hits (of 703)'],
      P.rows.map((r) => [r.model === 'Constant' ? 'Constant (same prediction everywhere)' : r.model, r.auroc === 0.5 ? '0.500' : r.model === 'SpliceAI' ? r.auroc.toFixed(4) : r.auroc.toFixed(3), K.fmt.int(r.total_weight), K.fmt.int(4 * r.total_weight), r.mid_sites === P.n_sites ? `all ${K.fmt.int(r.mid_sites)}` : K.fmt.int(r.mid_sites), String(r.o1), String(r.o2)]), [1, 2, 3, 4, 5, 6]),
    E('p', { class: 'must' }, 'The SpliceAI row is not a failed audit and not a clean bill of health. With 166 units of weight, zero hits is what almost any model would get.'),
    E('ul', {}, E('li', {}, '43 of its 64 bands sit entirely at the minimum weight.'), E('li', {}, 'Two bands hold 76–83% of the total weight (the range covers the 5′ and 3′ audits).'), E('li', {}, 'Ten sites carry 76–90% of the squared residuals.')),
    srcNote('Source: weights, AUROC and hit counts from <code>benchmarks/results/b2_spliceai/B2_SPLICEAI_RESULTS.md</code> §3A (rows <code>Null_Const</code>, <code>MaxEntScan</code>, <code>SpliceAI-10k</code>, 5′SS); the 0.05–0.95 counts, the 43-of-64 bands, the two-band share and the ten-site share from <code>docs/interim_audit.md</code> steer 11. The coin-flip column is 4 × weight (the audit rounds it to "about 500–650" across 5′ and 3′ sites). AUROC is the chance that a randomly chosen real site gets a higher prediction than a randomly chosen decoy.'));
}

// ---------- exhibit 9: planted effects ----------
function ex9A(pane) {
  badge(pane);
  const z = t3z(), n = z.length, Rb = K.rng(909), codes = range(6).map(() => new Uint8Array(n));
  for (let i = 0; i < n; i++) for (let k = 0; k < 6; k++) codes[k][i] = Rb.int(4);
  const wc = Uint8Array.from(range(n), (i) => (codes[1][i] + codes[4][i] === 3 ? 1 : 0)), JP = pairs(6).findIndex(([a, b]) => a === 1 && b === 4);
  let OR = 3.3, s = 3.5, running = false, timer = null, lit = [], last = null; const series = new Map();
  const top = fig(720, 190), gT = S('g'); top.append(gT);
  const cur = fig(720, 300), H = hatch(cur), gC = S('g'); cur.append(gC);
  const prog = E('span', { class: 'kit-caption' }, ''), ro = readout();
  function runAudit(run, beta) {
    const R = K.rng(910 + run), p = new Float64Array(n), y = new Uint8Array(n);
    for (let i = 0; i < n; i++) { p[i] = clamp(sig(s * z[i]), 0.001, 0.999); y[i] = R() < sig(s * z[i] + beta * (wc[i] - 0.25)) ? 1 : 0; }
    const ctx = prepare({ n, P: 6, codes, p, y }, equalBands(p, 16), 16), obs = stats(ctx, ctx.u, { o1: false });
    const bar = q95(nullMax(ctx, K.rng(5000 + run), 100, { o1: false }).m2), f = o2fit(sums2(codes[1], codes[4], ctx.u), ctx.W2[JP]);
    return { found: obs.s2[JP] > bar, stat: obs.s2[JP], bar, left: range(16).map((c) => f.z[c] - f.al[c >> 2] - f.be[c & 3]), W: ctx.W };
  }
  function drawTop() {
    clear(gT); const s0 = 33, ox = 60, oy = 52;
    gT.append(T(10, 14, 'left over at (−2, +2), latest audit', { class: 'ts' }));
    BASES.forEach((b, i) => gT.append(tile(ox - 28, oy + i * s0 + 6, 20, b), tile(ox + i * s0 + 7, oy - 26, 20, b)));
    if (last) { const vmax = Math.max(0.05, ...last.left.map(Math.abs)); last.left.forEach((v, c) => divCell(gT, ox + (c & 3) * s0, oy + (c >> 2) * s0, s0, v, vmax, 1)); }
    else gT.append(S('rect', { x: ox, y: oy, width: 4 * s0, height: 4 * s0, class: 'cellbox' }));
    range(16).filter((c) => (c >> 2) + (c & 3) === 3).forEach((c) => gT.append(S('rect', { x: ox + (c & 3) * s0 + 2, y: oy + (c >> 2) * s0 + 2, width: s0 - 4, height: s0 - 4, class: 'outl' })));
    gT.append(T(250, 18, 'each lamp is one full audit; lit = planted pair found', { class: 'ts' }));
    for (let k = 0; k < 20; k++) gT.append(S('circle', { cx: 262 + (k % 10) * 26, cy: 50 + Math.floor(k / 10) * 28, r: 10, class: 'lamp' + (lit[k] ? ' on' : '') }));
    gT.append(T(250, 120, lit.length ? `found in ${lit.filter(Boolean).length} of ${lit.length}` : '', { class: 't' }));
    if (last) gT.append(T(250, 142, `latest: statistic ${last.stat.toFixed(2)}, bar ${last.bar.toFixed(2)}, total weight ${last.W.toFixed(0)}`, { class: 'ts' }));
  }
  const X = (o) => 70 + (o - 1) / 3 * 600, Y = (f) => 240 - f / 20 * 210, MK = ['ev', 'dot-a', 'warnf', 'hitbar', 'inkf'];
  function drawCurve() {
    clear(gC);
    gC.append(S('line', { x1: X(1), x2: X(4), y1: Y(0), y2: Y(0), class: 'axis' }), S('line', { x1: X(1), x2: X(1), y1: Y(0), y2: Y(20), class: 'axis' }), T(X(2.5), 296, 'planted odds ratio', { class: 'ts', 'text-anchor': 'middle' }), T(8, 20, 'found in how many of 20', { class: 'ts' }));
    [1, 1.5, 2, 3, 4].forEach((o) => gC.append(T(X(o), 276, String(o), { class: 'ts', 'text-anchor': 'middle' })));
    [0, 5, 10, 15, 20].forEach((f) => gC.append(T(X(1) - 8, Y(f) + 4, String(f), { class: 'ts', 'text-anchor': 'end' }), S('line', { x1: X(1), x2: X(4), y1: Y(f), y2: Y(f), class: 'grid', 'stroke-opacity': 0.5 })));
    const key = s.toFixed(1), mine = series.get(key) || [], ok = mine.filter((q) => q.found >= 19).map((q) => q.or), minOR = ok.length ? Math.min(...ok) : null;
    gC.append(S('rect', { x: X(1), y: 248, width: (minOR ? X(minOR) : X(4)) - X(1), height: 14, fill: H }));
    if (minOR) gC.append(S('rect', { x: X(minOR), y: 248, width: X(4) - X(minOR), height: 14, class: 'ruled' }), T(X(4), 244, 'ruled out by a clean audit', { class: 'ruledlbl', 'text-anchor': 'end' }));
    gC.append(T(X(1) + 4, 259, 'cannot say', { class: 'ts' }));
    [...series.entries()].forEach(([k, pts], si) => {
      const sorted = pts.slice().sort((a, b) => a.or - b.or), cls = MK[si % MK.length];
      if (sorted.length > 1) gC.append(S('polyline', { points: sorted.map((q) => `${X(q.or)},${Y(q.found)}`).join(' '), class: 'grid', 'stroke-width': 1.5 }));
      sorted.forEach((q) => gC.append(S('circle', { cx: X(q.or), cy: Y(q.found), r: 6, class: cls })));
      const lp = sorted[sorted.length - 1]; gC.append(T(Math.min(X(lp.or) + 9, 600), Y(lp.found) + 18, `sharpness ${k}`, { class: 'ts' }));
      const one = sorted.find((q) => q.or <= 1.0001); if (one) gC.append(T(X(1) + 10, Y(one.found) - 10, 'nothing planted: nothing should be found', { class: 'ts' }));
    });
  }
  function runBatch() {
    if (running) return; running = true; runBtn.disabled = true; lit = []; const beta = Math.log(OR), key = s.toFixed(1), orNow = OR; let k = 0;
    const step = () => {
      if (!running) return;
      try { last = runAudit(k, beta); } catch (e) { running = false; runBtn.disabled = false; fail(pane, e); return; }
      lit.push(last.found); k++; prog.textContent = `audit ${k} of 20`; drawTop();
      if (k < 20) timer = setTimeout(step, K.reducedMotion() ? 0 : 80);
      else { running = false; runBtn.disabled = false; const arr = series.get(key) || []; arr.push({ or: orNow, found: lit.filter(Boolean).length }); series.set(key, arr); drawCurve(); }
    };
    timer = setTimeout(step, 0);
  }
  const runBtn = K.button('Run 20 audits', runBatch);
  const slO = K.slider({ label: 'planted odds ratio', min: 1, max: 4, step: 0.05, value: OR, format: (v) => (+v).toFixed(2), onInput: (v) => { OR = v; } });
  const slS = K.slider({ label: 'how sharp is the model?', min: 0, max: 8, step: 0.5, value: s, format: (v) => (+v).toFixed(1), onInput: (v) => { s = v; drawCurve(); ro.textContent = `total weight at this sharpness: ${sum(Array.from(t3p(s), (p) => p * (1 - p))).toFixed(0)}`; } });
  pane.append(slO.el, slS.el, ctl(runBtn, K.button('Clear curve', () => { running = false; clearTimeout(timer); runBtn.disabled = false; series.clear(); lit = []; last = null; prog.textContent = ''; drawTop(); drawCurve(); }), prog), top, cur, ro);
  cap(pane, 'You choose the size of a miss and plant it in made-up outcomes. Each lamp is one full audit; it lights if the planted pair was found. Small planted effects are rarely found, large ones nearly always. The green zone is what a clean audit can rule out. Everything to its left could be present without the audit noticing.');
  cap(pane, 'Each audit: 2,000 sites, 16 bands, all 15 pairs, 100 shuffles. The planted pattern is "the bases at −2 and +2 can pair". Runs at the same settings repeat exactly (fixed seeds).');
  drawTop(); drawCurve();
}
function ex9B(pane) {
  withReal(pane, (box, D) => {
    const P = D.planted; let showR = false;
    const svg = fig(720, 340), H = hatch(svg), g = S('g'); svg.append(g);
    const cols = [1, ...P.odds_ratios], cx = (c) => 216 + c * 128;
    function draw() {
      clear(g);
      cols.forEach((o, c) => {
        g.append(T(cx(c), 16, c === 0 ? 'nothing planted' : `odds ratio ${o}`, { class: 't' }), T(cx(c), 32, c === 0 ? 'lit = a false alarm' : 'lit = found', { class: 'ts' }));
        g.append(S('rect', { x: cx(c) + 110, y: 34 - 6, width: 5, height: 6, class: 'okbar' }), S('rect', { x: cx(c) + 117, y: 34 - 6 * Math.min(o, 4), width: 5, height: 6 * Math.min(o, 4), class: 'okbar' }, S('title', {}, `odds before and after: 1 and ${o}`)));
      });
      P.rows.forEach((r, k) => {
        const y = 62 + k * 90, side = 220 * Math.sqrt(r.total_weight / 5446), parts = r.label.split(', ');
        g.append(T(0, y + 10, parts[0], { class: 't' }), T(0, y + 28, parts.slice(1).join(', '), { class: 'ts' }), S('rect', { x: 150, y: y + 58 - side, width: side, height: side, class: 'wt' }), T(150, y + 74, `weight ${r.total_weight}`, { class: 'ts' }));
        const vals = [r.null_any_o2, ...r.found];
        vals.forEach((v, c) => { lamps(g, cx(c), y, 20, v, { r: 5, pitch: 11.5, cls: c === 0 ? 'fa' : 'on' }); g.append(T(cx(c), y + 40, `${v} of 20`, { class: 'ts' })); });
        if (showR) {
          const ruled = vals.map((v, c) => c > 0 && v >= 19);
          vals.forEach((v, c) => { if (c > 0) g.append(S('rect', { x: cx(c) - 3, y: y - 3, width: 120, height: 30, ...(ruled[c] ? { class: 'ruled' } : { fill: H, 'fill-opacity': 0.35 }) })); });
          g.append(T(cx(1), y + 62, ruled.some(Boolean) ? `ruled out: odds ratio ${cols[ruled.indexOf(true)]} and above; smaller sizes: cannot say` : `nothing ruled out at 95%; odds ratio ${cols[3]} found ${r.found[2]} times in 20`, { class: ruled.some(Boolean) ? 'ruledlbl' : 'ts' }));
        }
      });
    }
    box.append(ctl(toggle('show what is ruled out', (v) => { showR = v; draw(); })), svg,
      E('p', { class: 'kit-caption' }, 'Each lamp is one audit of SpliceAI with a pair effect planted in made-up outcomes. With an odds ratio of 3.3 planted, the pair was found in 19 of 20 runs at 5′ sites and 12 of 20 at 3′ sites (hard decoys). With 2.2 it was found in 3 and 0. So the clean real audit rules out a single-pair miss of about 3.3 at 5′ sites, and nothing smaller.'));
    draw();
  });
}
function ex9C(pane) {
  withReal(pane, (box, D) => {
    const P = D.planted, svg = fig(720, 290), H = hatch(svg), g = S('g'); svg.append(g);
    const X = (o) => 230 + Math.log(o) / Math.log(4) * 470;
    P.rows.forEach((r, k) => {
      const y = 40 + k * 80, ok = P.odds_ratios.filter((o, j) => r.found[j] >= 19), minOR = ok.length ? Math.min(...ok) : null;
      g.append(T(0, y + 4, r.label.split(', ')[0], { class: 't' }), T(0, y + 22, r.label.split(', ').slice(1).join(', '), { class: 'ts' }));
      g.append(S('rect', { x: X(1), y: y - 10, width: (minOR ? X(minOR) : X(4)) - X(1), height: 20, fill: H }));
      if (minOR) g.append(S('rect', { x: X(minOR), y: y - 10, width: X(4) - X(minOR), height: 20, class: 'ruled' }), T(X(4), y - 14, 'ruled out', { class: 'ruledlbl', 'text-anchor': 'end' }));
      g.append(T(X(1) + 4, y - 14, 'not ruled out', { class: 'ts' }), S('line', { x1: X(1), x2: X(4), y1: y + 10, y2: y + 10, class: 'axis' }));
      [1, 1.5, 2, 3, 4].forEach((o) => g.append(S('line', { x1: X(o), x2: X(o), y1: y + 10, y2: y + 15, class: 'axis' }), T(X(o), y + 28, String(o), { class: 'ts', 'text-anchor': 'middle' })));
      P.odds_ratios.forEach((o, j) => { for (let t = 0; t < 20; t++) g.append(S('rect', { x: X(o) - 30 + t * 3, y: y + 32, width: 2.4, height: 8, class: t < r.found[j] ? 'goodf' : 'cellbox' })); g.append(T(X(o), y + 52, `${r.found[j]}/20`, { class: 'ts', 'text-anchor': 'middle' })); });
    });
    g.append(T(230, 282, 'odds ratio (log scale). Only three sizes were tested; shading starts at the smallest size found in at least 19 of 20 runs.', { class: 'ts' }));
    box.append(svg, E('p', { class: 'kit-caption' }, 'What a clean SpliceAI audit does and does not exclude, on a ruler of effect size.'));
  });
}
function real9(host, D) {
  const P = D.planted;
  host.append(E('h4', {}, 'Real data: SpliceAI, planted pattern "the bases at −4 and +6 can pair with each other"'),
    table(['Benchmark', 'Total weight', 'Planted odds ratio 1 (nothing planted): runs with any false order-2 hit', ...P.odds_ratios.map(String)],
      P.rows.map((r) => [r.label, String(r.total_weight), `${r.null_any_o2} of 20`, ...r.found.map((f, j) => (j === 0 ? `found ${f} of 20` : `${f} of 20`))]), [1, 2, 3, 4, 5]),
    E('p', {}, '"Hard decoys" are non-sites that look like splice sites to a simpler model; see Applications: auditing published models. The reading the audit endorses: clean at orders 1 and 2, which rules out a single-pair odds ratio of about 3.3 (95% power at 5′ sites, 60% at 3′ sites, hard-decoy benchmark) and nothing smaller.'),
    srcNote('Source: <code>benchmarks/results/b2_spliceai/b2_hard_decoy_5chrom.json</code> (<code>target_pair_hits</code>, <code>any_o2</code> at β = 0, <code>total_weight_true</code>); 3′ row and weight 213.0 from <code>B2_SPLICEAI_RESULTS.md</code> §2. Odds ratios are exp(β) for β = 0.5, 0.8, 1.2. Reading from <code>docs/interim_audit.md</code>, fourth pass, steer 11 row.'));
}

// ---------- exhibit 10: fitting noise ----------
function logSlider(label, n, onN) {
  const toV = (x) => Math.log(x / 200) / Math.log(40), toN = (v) => Math.max(4, Math.round(200 * Math.pow(40, v) / 4) * 4);
  const sl = K.slider({ label, min: 0, max: 1, step: 0.01, value: toV(n), format: (v) => K.fmt.int(toN(+v)), onInput: (v) => onN(toN(v)) });
  return { el: sl.el, set: (x) => sl.set(toV(x)) };
}
function ex10A(pane) {
  badge(pane);
  let nTr = 2000, nTe = 2000, R = K.rng(1010), Xs = [], ghosts = [], curE = null, prevE = null, truth = false, anim = null;
  const svg = fig(720, 420), g = S('g'); svg.append(g);
  const ro = readout(), Y = (r) => 200 - (clamp(r, 0.1, 0.45) - 0.1) / 0.35 * 160;
  function draw(t = 1) {
    clear(g);
    g.append(T(8, 24, 'event rate per cell (fitted tick, audit dot)', { class: 'ts' }));
    [0.1, 0.2, 0.3, 0.4].forEach((v) => g.append(T(60, Y(v) + 4, v.toFixed(1), { class: 'ts', 'text-anchor': 'end' }), S('line', { x1: 64, x2: 700, y1: Y(v), y2: Y(v), class: 'grid', 'stroke-opacity': 0.4 })));
    for (let a = 0; a < 4; a++) {
      const cx = 140 + a * 150;
      g.append(tile(cx - 12, 206, 24, BASES[a]), S('line', { x1: cx, x2: cx, y1: Y(0.1), y2: Y(0.45), class: 'grid' }));
      if (truth) g.append(S('line', { x1: cx - 34, x2: cx + 34, y1: Y(Q5[a]), y2: Y(Q5[a]), class: 'axis', 'stroke-width': 5 }), T(cx + 38, Y(Q5[a]) + 4, 'truth', { class: 'ts' }));
      ghosts.forEach((e) => g.append(S('line', { x1: cx - 18, x2: cx - 4, y1: Y(e.pf[a]), y2: Y(e.pf[a]), class: 'pred', 'stroke-opacity': 0.18 }), S('circle', { cx: cx + 11, cy: Y(e.obsRate[a]), r: 4, class: 'ev', 'fill-opacity': 0.18 })));
      if (curE) {
        const lerp = (k) => (prevE ? prevE[k][a] + (curE[k][a] - prevE[k][a]) * t : curE[k][a]), pf = lerp('pf'), ob = lerp('obsRate');
        g.append(S('line', { x1: cx, x2: cx, y1: Y(pf), y2: Y(ob), class: ob >= pf ? 'up' : 'dn', 'stroke-width': 3 }), S('line', { x1: cx - 20, x2: cx + 20, y1: Y(pf), y2: Y(pf), class: 'pred' }), S('circle', { cx, cy: Y(ob), r: 6, class: 'ev' }));
      }
    }
    const pred = 1 + nTe / nTr, x0 = 40, x1 = 680, vmax = 8, hb = 380;
    g.append(T(8, 250, 'audit statistic in each run', { class: 'ts' }));
    dotHist(g, Xs, { x0, x1, vmax, yBase: hb, hmax: 110, r: 3 });
    axisX(g, x0, x1, hb + 2, vmax, [0, 1, 2, 3, 4, 5, 6, 7, 8]);
    g.append(S('line', { x1: xOf(1, vmax, x0, x1), x2: xOf(1, vmax, x0, x1), y1: 258, y2: hb, class: 'ln-muted' }), T(xOf(1, vmax, x0, x1) + 4, 268, 'what the shuffle expects: 1', { class: 'ts' }),
      S('line', { x1: xOf(pred, vmax, x0, x1), x2: xOf(pred, vmax, x0, x1), y1: 276, y2: hb, class: 'ln-warn' }), T(xOf(pred, vmax, x0, x1) + 4, 286, `1 + audit ÷ train = ${pred.toFixed(2)}`, { class: 'barlbl' }));
    if (Xs.length) { const m = sum(Xs) / Xs.length, xm = xOf(m, vmax, x0, x1); g.append(S('polygon', { points: `${xm},${hb + 4} ${xm - 6},${hb + 14} ${xm + 6},${hb + 14}`, class: 'inkf' })); ro.textContent = `mean statistic so far ${m.toFixed(2)} over ${Xs.length} runs; predicted ${pred.toFixed(2)}`; }
    else ro.textContent = `predicted mean statistic: 1 + ${K.fmt.int(nTe)} ÷ ${K.fmt.int(nTr)} = ${pred.toFixed(2)}`;
  }
  const one = () => { const e = t5exp(R, nTr, nTe); Xs.push(e.X); if (curE) { ghosts.push(curE); if (ghosts.length > 20) ghosts.shift(); } prevE = curE; curE = e; };
  const reset = () => { anim && anim.cancel(); R = K.rng(1010); Xs = []; ghosts = []; curE = prevE = null; draw(); };
  const slT = logSlider('training sites', nTr, (v) => { nTr = v; reset(); }), slA = logSlider('audit sites', nTe, (v) => { nTe = v; reset(); });
  const preset = (lbl, a, b) => K.button(lbl, () => { nTr = a; nTe = b; slT.set(a); slA.set(b); reset(); });
  pane.append(slT.el, slA.el, ctl(preset('50 : 50', 2000, 2000), preset('90 : 10', 3600, 400), preset('published model', 8000, 200)),
    ctl(K.button('Run once', () => { anim && anim.cancel(); one(); anim = K.animate(600, draw); }), K.button('Run 200 times', () => { anim && anim.cancel(); for (let k = 0; k < 200; k++) one(); prevE = null; draw(); }), K.button('Reset', reset), toggle('show truth', (v) => { truth = v; draw(); })), svg, ro);
  cap(pane, 'The tick is the rate the model learned from its training sites; the dot is the rate in the audit sites. Both wobble around the truth. The audit measures the gap between them, so it picks up both wobbles, but the shuffle only knows about the dot\'s. With equal halves the gap is twice as variable as the shuffle assumes. Give the model far more training data and the tick stops moving.');
  draw();
}
function ex10B(pane) {
  let f = 0.5; const svg = fig(720, 380), g = S('g'), gR = S('g'); svg.append(g, gR);
  const U = 80, X0 = 60, X = (v) => X0 + v * U;
  function draw() {
    clear(g);
    const ntr = Math.round(40 * f), slab = (1 - f) / f, tot = 1 + slab;
    g.append(T(0, 20, 'training sites', { class: 'ts' }), T(0, 44, 'audit sites', { class: 'ts' }));
    for (let k = 0; k < 40; k++) { const tr = k < ntr, j = tr ? k : k - ntr; g.append(S('rect', { x: 100 + j * 12, y: tr ? 10 : 34, width: 10, height: 10, class: tr ? 'okbar' : 'ev' })); }
    g.append(T(600, 30, 'one square = 100 sites', { class: 'ts' }));
    g.append(S('rect', { x: X(0), y: 70, width: U, height: U, class: 'wt' }), T(X(0) + 4, 165, 'noise in the audit data: 1', { class: 'ts' }));
    const w2 = Math.min(slab * U, X(8) - X(1));
    g.append(S('rect', { x: X(1), y: 70, width: w2, height: U, class: 'warnf' }), T(X(1) + 4, 182, `the model's fitting noise: audit ÷ train = ${slab.toFixed(2)}`, { class: 'barlbl' }));
    if (slab > 7) g.append(T(X(8) - 4, 115, `continues to ${tot.toFixed(1)} →`, { class: 'ts', 'text-anchor': 'end' }));
    g.append(T(Math.min(X(tot), X(8)) + 6, 100, `expected statistic ${tot.toFixed(2)}`, { class: 't' }));
    axisX(g, X(0), X(8), 196, 8, [0, 1, 2, 3, 4, 5, 6, 7, 8]);
  }
  const sl = K.slider({ label: 'share of the data used for training', min: 0.1, max: 0.95, step: 0.05, value: f, format: (v) => Math.round(v * 100) + '%', onInput: (v) => { f = v; draw(); } });
  pane.append(sl.el, ctl(...[0.5, 0.8, 0.9].map((v) => K.button(Math.round(v * 100) + '%', () => { f = v; sl.set(v); draw(); }))), svg);
  cap(pane, 'The statistic a correct model should give is 1. Fitting noise adds a slab whose width is the audit set size divided by the training set size. The range bars underneath are measured values from forty random splits of real tumour data; they sit where the slab predicts.');
  draw();
  real().then((D) => {
    const rows = D.fitting_noise.rows; let y = 250;
    gR.append(T(0, 238, 'real: measured range over 40 splits (statistic for terms inside the model)', { class: 'ts' }));
    rows.forEach((r) => { ['SBS17b', 'SBS2', 'SBS7a'].forEach((sg) => { const [lo, hi] = r[sg]; gR.append(T(X(3) + 12, y + 9, `${r.split.replace(':', ' : ')} ${sg}: ${lo}–${hi}`, { class: 'ts' }), S('rect', { x: X(lo), y, width: Math.max(2, X(hi) - X(lo)), height: 10, class: 'okbar' }), S('line', { x1: X(r.theory), x2: X(r.theory), y1: y - 2, y2: y + 12, class: 'ln-warn' })); y += 19; }); y += 4; });
    gR.append(T(X(5) + 20, 262, 'ticks: 1 + audit ÷ train', { class: 'barlbl' }));
  }).catch((e) => fail(pane, e));
}
function real10(host, D) {
  const rows = D.fitting_noise.rows, rg = (v) => `${v[0]}–${v[1]}`;
  host.append(E('h4', {}, 'Real data: the audit\'s own check, 40 random splits of a tumour cohort'),
    E('p', {}, 'A model with one free rate per 5-base context was fitted on part of a tumour cohort, and the statistic was computed on the rest for terms inside the model.'),
    table(['Split (train : audit)', 'SBS17b', 'SBS2', 'SBS7a', 'Predicted by 1 + audit ÷ train'], rows.map((r) => [r.split.replace(':', ' : '), rg(r.SBS17b), rg(r.SBS2), rg(r.SBS7a), r.theory.toFixed(2)]), [1, 2, 3, 4]),
    srcNote('Source: <code>docs/interim_audit.md</code>, steer 12 table. Worked examples from the same steer: 24,405 training and 6,078 audit sites give 1 + 6,078 ÷ 24,405 = 1.25; the current comparator runs use about 195,000 and 21,600, giving 1.11 (<code>A4_COMPARATORS_RESULTS.md</code> §1). SBS names are tumour mutational signatures; see <em>Applications: mutational processes in tumours</em>.'));
}

// ---------- exhibit 11: refit null ----------
function refitWorlds(seed) {
  const st = { R: K.rng(seed), nTr: 2000, nTe: 2000, fit: null };
  st.init = (a, b) => { st.nTr = a; st.nTe = b; st.R = K.rng(seed); st.fit = range(6).map(() => Q5.map((q) => binom(st.R, a / 4, q) / (a / 4))); };
  st.world = (refit) => { let mx = 0, first = null; for (let k = 0; k < 6; k++) { const p0 = st.fit[k], pm = refit ? p0.map((pa) => binom(st.R, st.nTr / 4, pa) / (st.nTr / 4)) : p0, e = t5exp(st.R, st.nTr, st.nTe, p0, pm); if (k === 0) first = { ...e, p0 }; mx = Math.max(mx, e.X); } return { mx, first }; };
  st.init(2000, 2000);
  return st;
}
function ex11A(pane) {
  badge(pane);
  const W = refitWorlds(1111); let fixedN = [], refitN = [], obs = null;
  const svg = fig(720, 380), g = S('g'); svg.append(g);
  const ro = readout(), x0 = 40, x1 = 690, vmax = 10;
  function draw() {
    clear(g);
    [[fixedN, 160, 'model kept fixed (plain shuffle)', 'dot-m'], [refitN, 330, 'model refitted every time', 'dot-a']].forEach(([ms, hb, lbl, cls]) => {
      g.append(T(x0, hb - 120, lbl, { class: 't' }), S('line', { x1: x0, x2: x1, y1: hb + 1, y2: hb + 1, class: 'axis' }));
      dotHist(g, ms, { x0, x1, vmax, yBase: hb, hmax: 100, r: 3, cls });
      if (ms.length >= 20) vBar(g, xOf(q95(ms), vmax, x0, x1), hb - 110, hb, `bar ${q95(ms).toFixed(2)}`);
    });
    axisX(g, x0, x1, 332, vmax, [0, 2, 4, 6, 8, 10], 'largest statistic over 6 positions');
    if (obs != null) {
      const x = xOf(obs, vmax, x0, x1); g.append(S('line', { x1: x, x2: x, y1: 30, y2: 332, class: 'ln-bad' }), T(x + 4, 24, `your model's largest statistic ${obs.toFixed(2)}`, { class: 'hitlbl' }));
      if (fixedN.length >= 20) g.append(T(x + 4, 150, obs > q95(fixedN) ? 'hit' : 'below this bar', { class: obs > q95(fixedN) ? 'hitlbl' : 'ts' }));
      if (refitN.length >= 20) g.append(T(x + 4, 320, obs < q95(refitN) ? 'inside the noise' : 'above this bar too', { class: 'ts' }));
    }
    ro.textContent = `split ${K.fmt.int(W.nTr)} training : ${K.fmt.int(W.nTe)} audit sites; ${fixedN.length} + ${refitN.length} worlds.` + (obs != null ? ' The red line is one more refit world: a model that truly misses nothing.' : '');
  }
  const build = () => { fixedN = range(200).map(() => W.world(false).mx); refitN = range(200).map(() => W.world(true).mx); if (obs == null) obs = W.world(true).mx; draw(); };
  const preset = (lbl, a, b) => K.button(lbl, () => { W.init(a, b); fixedN = []; refitN = []; obs = null; draw(); });
  pane.append(ctl(preset('50 : 50', 2000, 2000), preset('90 : 10', 3600, 400)), ctl(K.button('Build both nulls (200 each)', build), K.button('New observed value', () => { obs = W.world(true).mx; draw(); }), K.button('Reset', () => { W.init(W.nTr, W.nTe); fixedN = []; refitN = []; obs = null; draw(); })), svg, ro);
  cap(pane, 'Both histograms show the largest statistic when the model misses nothing. In the top one the model is held fixed, as the plain shuffle assumes. In the bottom one the model is refitted each time, so its wobble is included. The line is a model that truly misses nothing. Against the top bar it often looks like a hit. Against the bottom bar it does not. On a 90 : 10 split the two bars nearly agree.');
  draw();
}
function ex11B(pane) {
  badge(pane);
  const W = refitWorlds(1112); let laps = [], last = null, obs = null, hiSt = 0;
  const svg = fig(720, 440), g = S('g'); svg.append(g);
  const ro = readout();
  const boxes = [[10, 10], [410, 10], [410, 290], [10, 290]], names = ['1. The fitted model', '2. Make up outcomes', '3. Fit again', '4. Audit'];
  const ry = (r, y0) => y0 + 120 - (clamp(r, 0.1, 0.45) - 0.1) / 0.35 * 90;
  function lap() {
    const R = W.R, p0 = W.fit[0], m = W.nTr / 4, mt = W.nTe / 4, tr = [], te = [];
    const kTr = p0.map((pa) => { let k = 0; for (let i = 0; i < m; i++) { const yv = R() < pa ? 1 : 0; k += yv; if (tr.length < 100 && i < 25) tr.push(yv); } return k; });
    const kTe = p0.map((pa) => { let k = 0; for (let i = 0; i < mt; i++) { const yv = R() < pa ? 1 : 0; k += yv; if (te.length < 100 && i < 25) te.push(yv); } return k; });
    const pm = kTr.map((k) => k / m), Sa = kTe.map((t, a) => t - mt * pm[a]), Wa = pm.map((p) => mt * p * (1 - p)), X0 = sum(Sa.map((s, a) => (Wa[a] > 0 ? s * s / Wa[a] : 0))) / 4;
    let mx = X0; for (let k = 1; k < 6; k++) mx = Math.max(mx, t5exp(R, W.nTr, W.nTe, W.fit[k], W.fit[k].map((pa) => binom(R, m, pa) / m)).X);
    return { tr, te, pm, Sa, Wa, X0, mx };
  }
  function draw() {
    clear(g);
    boxes.forEach(([x, y], k) => g.append(S('rect', { x, y, width: 300, height: 140, rx: 12, class: 'station' + (k === hiSt ? ' on' : '') }), T(x + 10, y + 20, names[k], { class: 't' })));
    g.append(T(350, 80, '→', { class: 'tl' }), T(650, 226, '↓', { class: 'tl' }), T(350, 365, '←', { class: 'tl' }), T(60, 226, '↑', { class: 'tl' }));
    const p0 = W.fit[0];
    p0.forEach((p, a) => { const x = 60 + a * 60; g.append(tile(x - 10, 128, 20, BASES[a]), S('line', { x1: x - 14, x2: x + 14, y1: ry(p, 0), y2: ry(p, 0), class: 'pred' })); });
    if (last) {
      [[last.tr, 430, 'training (first 100 of ' + K.fmt.int(W.nTr) + ')'], [last.te, 570, 'audit (first 100 of ' + K.fmt.int(W.nTe) + ')']].forEach(([arr, x, lbl]) => { arr.forEach((v, i) => g.append(S('circle', { cx: x + (i % 10) * 12 + 6, cy: 44 + Math.floor(i / 10) * 9, r: 3.5, class: v ? 'ev' : 'nev' }))); g.append(T(x, 142, lbl, { class: 'ts', style: { fontSize: '10px' } })); });
      p0.forEach((p, a) => { const x = 460 + a * 60; g.append(tile(x - 10, 408, 20, BASES[a]), S('line', { x1: x - 18, x2: x - 2, y1: ry(p, 280), y2: ry(p, 280), class: 'pred', 'stroke-opacity': 0.35 }), S('line', { x1: x + 2, x2: x + 18, y1: ry(last.pm[a], 280), y2: ry(last.pm[a], 280), class: 'pred' })); });
      g.append(T(700, 310, 'faint: before; dark: refitted', { class: 'ts', 'text-anchor': 'end', style: { fontSize: '10px' } }));
      const ks = 40 / Math.max(1, ...last.Wa.map((w) => 2 * Math.sqrt(w)), ...last.Sa.map(Math.abs));
      last.Sa.forEach((s, a) => { const x = 40 + a * 40, y0 = 370, wd = 2 * Math.sqrt(last.Wa[a]) * ks; g.append(S('rect', { x, y: y0 - wd, width: 26, height: 2 * wd, class: 'wtband' }), S('line', { x1: x - 2, x2: x + 28, y1: y0 - s * ks, y2: y0 - s * ks, class: 'net' }), tile(x + 3, 414, 20, BASES[a])); });
      const h = clamp(last.mx, 0, 10) / 10 * 100; g.append(S('rect', { x: 240, y: 416 - h, width: 30, height: h, class: 'okbar' }), T(255, 416 - h - 4, last.mx.toFixed(2), { class: 'ts', 'text-anchor': 'middle' }), T(255, 428, 'largest of 6', { class: 'ts', 'text-anchor': 'middle', style: { fontSize: '10px' } }));
    }
    drawCentre(120, 600, 268);
  }
  function drawCentre(hx0, hx1, hb) {
    const c = S('g'); g.append(c);
    c.append(S('rect', { x: hx0, y: 156, width: hx1 - hx0, height: 128, rx: 8, class: 'station' }), T(hx0 + 8, 172, `pile of largest statistics: ${laps.length} laps`, { class: 'ts' }));
    dotHist(c, laps, { x0: hx0 + 10, x1: hx1 - 10, vmax: 10, yBase: hb, hmax: 84, r: 2.5, cls: 'dot-a' });
    c.append(S('line', { x1: hx0 + 10, x2: hx1 - 10, y1: hb + 1, y2: hb + 1, class: 'axis' }));
    [0, 5, 10].forEach((v) => c.append(T(xOf(v, 10, hx0 + 10, hx1 - 10), hb + 13, String(v), { class: 'ts', 'text-anchor': 'middle', style: { fontSize: '10px' } })));
    if (laps.length >= 20) vBar(c, xOf(q95(laps), 10, hx0 + 10, hx1 - 10), 176, hb, `bar ${q95(laps).toFixed(2)}`);
    if (obs != null) { const x = xOf(obs, 10, hx0 + 10, hx1 - 10); c.append(S('line', { x1: x, x2: x, y1: 176, y2: hb, class: 'ln-bad' }), T(x - 4, 214, `a correct model: ${obs.toFixed(2)}`, { class: 'hitlbl', 'text-anchor': 'end' })); }
    ro.textContent = laps.length ? `${laps.length} laps; latest largest statistic ${laps[laps.length - 1].toFixed(2)}` + (laps.length >= 20 ? `; bar (95th percentile of the pile) ${q95(laps).toFixed(2)}` : '') + '.' : 'Press "Go round once".';
  }
  const once = () => { last = lap(); laps.push(last.mx); };
  const holder = E('div', {}); pane.append(holder);
  const go = (k) => (st) => { if (svg.parentNode !== st) st.append(svg); hiSt = k; draw(); };
  K.stepper(holder, [
    { title: 'The fitted model', text: 'Pretend the rates your model learned are the truth (one position shown; the toy has six).', enter: go(0) },
    { title: 'Make up outcomes', text: 'Use those rates to make up an outcome for every training and audit site.', enter: go(1) },
    { title: 'Fit again', text: 'Fit the model again from scratch on the made-up training outcomes.', enter: go(2) },
    { title: 'Audit', text: 'Audit the refitted model on the made-up audit outcomes and keep the largest statistic. It drops into the pile in the middle.', enter: go(3) },
  ]);
  pane.append(ctl(K.button('Go round once', () => { once(); draw(); }), K.button('Go round 200 times', () => { for (let k = 0; k < 200; k++) once(); if (obs == null) obs = W.world(true).mx; draw(); }), K.button('Reset', () => { W.init(2000, 2000); laps = []; last = null; obs = null; draw(); })), ro);
  cap(pane, 'One lap: pretend the fitted model is the truth, make up outcomes, fit again, audit. Each lap adds one dot. The pile of dots is what a correct, refitted model looks like to the audit. After 200 laps the red line marks one more such world, standing in for your model. Split: 2,000 training and 2,000 audit sites.');
}
function real11(host, D) {
  const rows = D.refit_null.rows, svg = fig(720, 260), g = S('g'); svg.append(g);
  const X = (v) => 170 + v / 6 * 400; let k = 0;
  rows.forEach((r) => [0, 1].forEach((o) => {
    const y = 34 + k * 52; k++;
    g.append(T(0, y + 5, `${r.sig}, order ${o + 1}`, { class: 't' }), S('line', { x1: X(0), x2: X(6), y1: y, y2: y, class: 'axis' }),
      S('rect', { x: X(0), y: y - 8, width: X(r.boot_q95[o]) - X(0), height: 16, class: 'wtband' }), S('line', { x1: X(r.boot_q80[o]), x2: X(r.boot_q80[o]), y1: y - 10, y2: y + 10, class: 'ink', 'stroke-width': 2 }),
      T(X(r.boot_q80[o]), y - 13, '80th pct', { class: 'ts', 'text-anchor': 'middle', style: { fontSize: '10px' } }), S('circle', { cx: X(r.obs[o]), cy: y, r: 6, class: 'inkf' }),
      T(X(6) + 10, y + 5, `${r.p_refit[o].toFixed(2)} of refits were larger`, { class: 'ts' }));
  }));
  [0, 2, 4, 6].forEach((v) => g.append(T(X(v), 248, String(v), { class: 'ts', 'text-anchor': 'middle' })));
  g.append(T(X(3), 232, 'shaded: where 95% of refit worlds fall; dot: observed largest statistic', { class: 'ts', 'text-anchor': 'middle' }));
  host.append(E('h4', {}, `Real data: the project's own sparse model with selected pairs, 90 : 10 split, ${D.refit_null.n_reps} refits, pair selection repeated inside every refit`), svg,
    E('p', { class: 'kit-caption' }, 'Real results. Each marker is the largest statistic for the project\'s own fitted model; the shaded span is where 95% of refit worlds fall. All four markers are inside the span.'),
    table(['Tumour signature', 'Largest observed statistic, order 1 / order 2', '95th percentile of the refit null, order 1 / order 2', 'Share of refits with a larger maximum, order 1 / order 2', 'Refit worlds in which the plain shuffle raised a false alarm, order 1 / order 2'],
      rows.map((r) => [r.sig, `${r.obs[0].toFixed(2)} / ${r.obs[1].toFixed(2)}`, `${r.boot_q95[0].toFixed(2)} / ${r.boot_q95[1].toFixed(2)}`, `${r.p_refit[0].toFixed(2)} / ${r.p_refit[1].toFixed(2)}`, `${r.fixed_perm_false_alarms[0]} of 40 / ${r.fixed_perm_false_alarms[1]} of 40`]), [1, 2, 3, 4]),
    E('p', {}, 'For SBS17b the plain shuffle called one hit at each order on the real data; against the refit null neither stands out. Only 40 refits were run.'),
    srcNote('Source: <code>benchmarks/results/p6_skyscraper_layers/nested_skyscraper_summary.json</code>, key <code>refit_bootstrap_null</code> (<code>obs_weft_max_f1/f2</code>, <code>boot_max_o1/o2_q80</code>, <code>boot_max_o1/o2_q95</code>, <code>p_refit_o1/o2</code>, <code>fixed_perm_fwer_o1/o2</code>, <code>n_reps</code> 40, <code>pair_selection_in_loop</code> true). The "one hit at each order" statement: <code>docs/FOURTH_PASS_AUDIT_RESPONSE.md</code>, steer 17 table (accepted by the audit\'s fifth pass).'));
}

// ---------- exhibit 12: counts and sample size ----------
const D7 = range(40).map((j) => 0.4 * Math.exp(-j / 8));
const eps7 = (seed) => { const R = K.rng(seed); return range(40).map(() => 0.8 * R.normal()); };
const stat7 = (W, eps) => D7.map((d, j) => Math.max(0, 1 + W * d * d / 16 + eps[j]));
const wSlider = (label, W, on) => { const toV = (w) => Math.log(w / 500) / Math.log(40), toW = (v) => 500 * Math.pow(40, v); const sl = K.slider({ label, min: 0, max: 1, step: 0.005, value: toV(W), format: (v) => K.fmt.int(toW(+v)), onInput: (v) => on(toW(v)) }); return { el: sl.el, set: (w) => sl.set(toV(w)) }; };
function ex12A(pane) {
  badge(pane);
  let W = 5000, presses = 0, eps = eps7(1212);
  const svg = fig(720, 410), g = S('g'); svg.append(g);
  const H = (v) => Math.sqrt(clamp(v, 0, 40)) / Math.sqrt(40) * 230, base = 300;
  function draw() {
    clear(g); const st = stat7(W, eps), hits = st.filter((v) => v > 4).length, dmin = Math.sqrt(48 / W);
    g.append(T(50, 34, `hits: ${hits}`, { class: 'tl', style: { fontSize: '28px' } }));
    const side = 60 * Math.sqrt(W / 20000); g.append(S('rect', { x: 640, y: 66 - side, width: side, height: side, class: 'wt' }), T(632, 60, `total weight ${K.fmt.int(W)}`, { class: 'ts', 'text-anchor': 'end' }));
    [1, 4, 10, 20, 40].forEach((t) => g.append(S('line', { x1: 44, x2: 690, y1: base - H(t), y2: base - H(t), class: 'grid', 'stroke-opacity': 0.5 }), T(40, base - H(t) + 4, String(t), { class: 'ts', 'text-anchor': 'end' })));
    g.append(T(260, 34, 'bars: audit statistic (square-root scale)', { class: 'ts' }));
    st.forEach((v, j) => {
      const x = 50 + j * 16, hit = v > 4;
      g.append(S('rect', { x, y: base - H(v), width: 13, height: H(v), class: hit ? 'hitbar' : 'okbar' }));
      if (v > 40) g.append(T(x + 6.5, base - H(40) - 4, '▲', { class: 'ts', 'text-anchor': 'middle' }));
      const s = 13 * D7[j] / 0.4; g.append(S('rect', { x: x + (13 - s) / 2, y: base + 8, width: Math.max(0.8, s), height: Math.max(0.8, s), class: 'inkf' }));
    });
    hBar(g, 44, 690, base - H(4));
    const lastSeen = D7.filter((d) => d >= dmin).length;
    if (lastSeen) g.append(S('path', { d: `M50,${base + 30} v6 H${50 + lastSeen * 16 - 3} v-6`, class: 'ink' }), T(50, base + 52, `misses large enough to see at this weight (miss size ≥ ${dmin.toFixed(3)})`, { class: 'ts' }));
    g.append(T(50, base + 72, 'squares: the size of each shape\'s real miss (fixed)', { class: 'ts' }));
  }
  const sl = wSlider('total weight', W, (v) => { W = v; draw(); });
  pane.append(sl.el, ctl(K.button('×4 the data', () => { W = Math.min(20000, W * 4); sl.set(W); draw(); }), K.button('÷4 the data', () => { W = Math.max(500, W / 4); sl.set(W); draw(); }), K.button('Reshuffle chance', () => { eps = eps7(1212 + ++presses); draw(); })), svg);
  cap(pane, 'Forty shapes, each with a real miss of fixed size (the squares underneath). The bars are the audit statistics. Add data and every bar with a real miss grows, so more of them clear the dashed line. The squares never change: the model is exactly as wrong as it was. Only the count moved. "Reshuffle chance" redraws the chance part of each statistic; the count moves by a few.');
  draw();
}
function ex12B(pane) {
  badge(pane);
  let W = 5000, cmp = false, fair = false; const eps = eps7(1212), J = K.rng(1213), jit = range(40).map(() => J());
  const svg = fig(720, 320), H = hatch(svg), g = S('g'); svg.append(g);
  const X = (d) => 40 + d / 0.45 * 640;
  function strip(y0, Wv, label) {
    const dmin = Math.sqrt(48 / Wv), st = stat7(Wv, eps), hits = st.filter((v) => v > 4).length, vis = D7.filter((d) => d >= dmin), big = vis.filter((d) => d > 0.10).length;
    g.append(S('rect', { x: X(0), y: y0, width: X(Math.min(dmin, 0.45)) - X(0), height: 70, fill: H }), S('line', { x1: X(dmin), x2: X(dmin), y1: y0 - 4, y2: y0 + 74, class: 'ink', 'stroke-width': 2.5 }),
      T(X(0) + 4, y0 + 84, 'too small to see at this weight', { class: 'ts' }), T(X(Math.min(dmin, 0.4)) + 6, y0 + 12, 'visible to the audit →', { class: 'ts' }), T(712, y0 - 6, `${label}: hits ${hits}`, { class: 't', 'text-anchor': 'end' }));
    D7.forEach((d, j) => g.append(S('circle', { cx: X(d), cy: y0 + 12 + jit[j] * 50, r: st[j] > 4 ? 5 : 4, class: st[j] > 4 ? 'badring' : 'dot-m' })));
    if (fair) { g.append(S('line', { x1: X(0.1), x2: X(0.1), y1: y0, y2: y0 + 70, class: 'barline' }), T(712, y0 + 100, `sum of squared miss sizes, visible misses: ${sum(vis.map((d) => d * d)).toFixed(3)}; misses larger than 0.10 it can see: ${big}`, { class: 'ts', 'text-anchor': 'end' })); }
  }
  function draw() {
    clear(g);
    if (cmp) { strip(28, 20000, 'W = 20,000'); strip(178, 5000, 'W = 5,000 (same misses)'); } else strip(28, W, `W = ${K.fmt.int(W)}`);
    g.append(T(360, 316, 'size of the miss (log-odds) →', { class: 'ts', 'text-anchor': 'middle' }));
    [0, 0.1, 0.2, 0.3, 0.4].forEach((d) => g.append(T(X(d), 300, String(d), { class: 'ts', 'text-anchor': 'middle' })));
  }
  const sl = wSlider('total weight', W, (v) => { W = v; draw(); });
  const fb = K.button('now compare fairly', () => { fair = !fair; fb.setAttribute('aria-pressed', String(fair)); draw(); }); fb.disabled = true;
  pane.append(sl.el, ctl(toggle('compare two audits', (v) => { cmp = v; fb.disabled = !v; if (!v) fair = false; fb.setAttribute('aria-pressed', String(fair)); draw(); }), fb), svg);
  cap(pane, 'Every dot is a miss, placed by its size; ringed dots are hits. The curtain marks the smallest size the audit can see; it moves left only as fast as the square root of the weight. Two audits of the same model with different amounts of data report different counts. Counting only misses above an agreed size gives the same answer for both. (Log-odds: the logarithm of the chance of the event divided by the chance of no event.)');
  draw();
}
function real12(host, D) {
  const P = D.sample_size, svg = fig(720, 270), g = S('g'); svg.append(g);
  const n0 = P.rows[0].n_audit, hs = 3, base = 210;
  g.append(S('rect', { x: 420, y: 10, width: 12, height: 12, class: 'okbar' }), T(438, 21, '±2-base model', { class: 'ts' }), S('rect', { x: 560, y: 10, width: 12, height: 12, class: 'wt' }), T(578, 21, 'independent-position model', { class: 'ts' }));
  P.rows.forEach((r, k) => {
    const bw = 200 * r.n_audit / n0, x = 60 + k * 300, b = (bw - 8) / 2;
    g.append(S('rect', { x, y: base, width: bw, height: 14, class: 'inkf', 'fill-opacity': 0.3 }), T(x, base + 32, `${K.fmt.int(r.n_audit)} sites${k ? ' (about)' : ''}`, { class: 'ts' }));
    [[r.pm2bp_model, 'okbar'], [r.independent_position_model, 'wt']].forEach(([v, cls], j) => { const bx = x + 2 + j * (b + 4); g.append(S('rect', { x: bx, y: base - v * hs, width: b, height: v * hs, class: cls }), T(bx + b / 2, base - v * hs - 5, String(v), { class: 'ts', 'text-anchor': 'middle' })); });
  });
  g.append(T(60, 262, 'block width = sites audited; bar height = order-2 hits (SBS17b); same model classes', { class: 'ts' }));
  host.append(E('h4', {}, 'Real data: the same two model classes on a larger and a smaller audit set'), svg,
    E('p', { class: 'kit-caption' }, 'Real audits of the same two model classes on a larger and a smaller audit set. The counts fell by roughly 70–75% when the audit set shrank by 73%. Nothing about the models changed.'),
    table(['What changed', 'Sites audited', 'Order-2 hits, ±2-base model (SBS17b)', 'Order-2 hits, independent-position model (SBS17b)'], [['Larger audit set', K.fmt.int(P.rows[0].n_audit), String(P.rows[0].pm2bp_model), String(P.rows[0].independent_position_model)], ['Smaller audit set, same model classes', 'about ' + K.fmt.int(P.rows[1].n_audit), String(P.rows[1].pm2bp_model), String(P.rows[1].independent_position_model)]], [1, 2, 3]),
    E('p', {}, `The same data audited with two different random seeds gave ${P.seed_noise.same_data_two_seeds_o2_hits[0]} and ${P.seed_noise.same_data_two_seeds_o2_hits[1]} hits.`),
    srcNote('Source: <code>docs/interim_audit.md</code>, steer 17 ("Counts depend on sample size"); the 21,600-site figures match <code>A4_COMPARATORS_RESULTS.md</code> §1 (SBS17b: 13/434 and 16/434; total weight at this size about 4,360–5,296 across signatures). The total weight of the 80,000-site run is not recorded in the files read, so this panel shows sites, not weight. Seed noise: <code>docs/interim_audit.md</code>, sixth pass. The "±2-base model" and "independent-position model" are model classes built in the repository, not runs of published tools.'));
}

// ---------- exhibit 13: reading a result ----------
function icon(kind) {
  const s = S('svg', { viewBox: '0 0 40 28', width: 40, height: 28 });
  if (kind === 'lamp') [0, 1, 2].forEach((k) => s.append(S('circle', { cx: 8 + k * 12, cy: 14, r: 5, class: 'lamp' })));
  if (kind === 'square') s.append(S('rect', { x: 10, y: 4, width: 20, height: 20, class: 'wt' }));
  if (kind === 'ruler') s.append(S('rect', { x: 22, y: 8, width: 16, height: 12, class: 'ruled' }), S('line', { x1: 2, x2: 38, y1: 20, y2: 20, class: 'ink', 'stroke-width': 2 }), ...[2, 14, 26, 38].map((x) => S('line', { x1: x, x2: x, y1: 16, y2: 24, class: 'ink' })));
  if (kind === 'hist') [[6, 8], [12, 14], [18, 10], [26, 6], [32, 12]].forEach(([x, h], k) => s.append(S('rect', { x, y: 26 - h, width: 5, height: h, class: k < 3 ? 'okbar' : 'wt' })));
  if (kind === 'q') s.append(S('circle', { cx: 20, cy: 14, r: 11, class: 'station' }), T(20, 19, '?', { 'text-anchor': 'middle', class: 't' }));
  return s;
}
function ex13A(pane) {
  withReal(pane, (box, D) => {
    const rc = D.report_card_hard5ss, pl = D.planted.rows[1];
    const SC = [
      { chip: 'Sharp published model, no hits', name: 'SpliceAI, hard decoys, 5′ sites', hits: `${rc.spliceai.o1} of ${rc.spliceai.o1_of} positions, ${rc.spliceai.o2} of ${rc.spliceai.o2_of} pairs`, w: `${rc.spliceai.W_all} (${rc.spliceai.W_boundary} among sites with prediction between 0.01 and 0.99)`, miss: `single-pair odds ratio about 3.3, found ${pl.found[2]} of 20`, cmp: 'shuffle; model trained on far more data', can: 'A single-pair miss with odds ratio around 3.3 or more is unlikely.', cannot: 'The model has no blind spots.' },
      { chip: 'Published model, many hits', name: 'MaxEntScan, same sites', hits: `${rc.maxentscan.o1} of ${rc.maxentscan.o1_of}, ${rc.maxentscan.o2} of ${rc.maxentscan.o2_of}`, w: K.fmt.int(rc.maxentscan.W), miss: 'not run for this row', cmp: 'shuffle', can: 'The model is systematically off at many shapes on this benchmark.', cannot: 'Each hit is a splicing signal. Most decoys lie in introns, so some hits reflect exon-against-intron differences.' },
      { chip: 'Your own model, equal split, a few hits just over the bar', name: 'toy', hits: 'toy', w: 'toy', miss: '—', cmp: 'shuffle', can: 'This is what fitting noise alone would give.', cannot: 'The model is missing these terms. Use a refit null or a 90 : 10 split first.' },
      { chip: 'Same model class, two data sizes', name: 'SBS17b, ±2-base model', hits: '53, then 13', w: '80,000 sites, then about 21,600 (weight of the larger run not recorded)', miss: '—', cmp: 'shuffle', can: 'The larger audit saw smaller misses.', cannot: 'The model improved.' },
    ];
    const card = E('div', { class: 'card' }), can = E('div', { class: 'say can' }), cannot = E('div', { class: 'say cannot' });
    const show = (i) => {
      const s = SC[i]; card.replaceChildren(E('strong', {}, s.name),
        ...[['lamp', 'Hits', s.hits], ['square', 'Total weight', s.w], ['ruler', 'Smallest miss shown to be caught', s.miss], ['hist', 'Comparison', s.cmp]].map(([ic, k, v]) => E('div', { class: 'card-row' }, icon(ic), E('div', {}, E('b', {}, k), v))));
      can.replaceChildren(E('b', {}, 'What you can say: '), `"${s.can}"`); cannot.replaceChildren(E('b', {}, 'What you cannot say: '), `"${s.cannot.split('. ')[0].replace(/\.$/, '')}."`, s.cannot.includes('. ') ? ' ' + s.cannot.split('. ').slice(1).join('. ') : '');
    };
    box.append(chooser(SC.map((s) => s.chip), show), card, can, cannot, E('p', { class: 'kit-caption' }, 'Pick a situation. The card shows the four things to look for and the sentence they support.'),
      srcNote('Rows 1–2: <code>B2_SPLICEAI_RESULTS.md</code> §3B (Hard 5′SS: SpliceAI-10k W 266.2, boundary subset 255.4, 0/38 and 0/703; MaxEntScan W 2,457.6, 34/38, 120/703) and §2 (19 of 20 at β = 1.2). Row 4 from exhibit 12.'));
    show(0);
  });
}
function ex13B(pane) {
  const N = {
    q1: { q: 'Did you fit the model yourself?', ic: 'q', a: [['Yes', 'q1b'], ['No', 'q2']] },
    q1b: { q: 'Is the training set at least about ten times the audit set, or did you use a refit null?', ic: 'hist', a: [['Yes', 'q2'], ['No', 'e1']] },
    q2: { q: 'Any hits?', ic: 'lamp', a: [['No', 'q2b'], ['Yes', 'q3']] },
    q2b: { q: 'What was the total weight, and what planted miss was caught?', ic: 'square', a: [['I know both', 'e2'], ['Not known', 'e5']] },
    q3: { q: 'Do hits spread across the window in one direction?', ic: 'ruler', a: [['Yes', 'e3'], ['No', 'e4']] },
    e1: { end: 'Fix that first; hits near the bar are not evidence.' },
    e2: { end: 'Clean down to that size, and no further.' },
    e3: { end: 'Suspect a stand-in for something that is not sequence (region, composition). Test it.' },
    e4: { end: 'The model is systematically off at these shapes. Report each with its size and the total weight.' },
    e5: { end: 'Without them a count of hits, including a count of zero, cannot be interpreted.' },
  };
  let path = [];
  const box = E('div', { class: 'path' });
  function draw() {
    box.replaceChildren();
    let id = 'q1';
    path.forEach(([nid, ans]) => { box.append(E('div', { class: 'node done' }, E('div', { class: 'ctl' }, icon(N[nid].ic), N[nid].q)), E('div', { class: 'ans' }, '→ ' + N[nid].a.find((x) => x[1] === ans)[0]), E('div', { class: 'arrow' }, '↓')); id = ans; });
    const nd = N[id];
    if (nd.end) box.append(E('div', { class: 'node end' }, nd.end));
    else box.append(E('div', { class: 'node' }, E('div', { class: 'ctl' }, icon(nd.ic), nd.q), E('div', { class: 'ctl' }, ...nd.a.map(([lbl, to]) => K.button(lbl, () => { path.push([id, to]); draw(); })))));
  }
  pane.append(ctl(K.button('Start again', () => { path = []; draw(); }), E('span', { class: 'kit-caption' }, 'A guide, not a rule.')), box);
  cap(pane, 'A route through the questions this section raised.');
  draw();
}

// ---------- wiring ----------
const EX = {
  1: [[ex1A, 'Option A: sticks on a probability axis'], [ex1B, 'Option B: two piles per site'], [ex1C, 'Option C: number line with a jump']],
  2: [[ex2A, 'Option A: the rectangle under the diagonal'], [ex2B, 'Option B: twenty repeats']],
  3: [[ex3A, 'Option A: sort, cut, level'], [ex3B, 'Option B: shelves']],
  4: [[ex4A, 'Option A: four bins of sticks'], [ex4B, 'Option B: scales'], [ex4C, 'Option C: sorted ribbon']],
  5: [[ex5A, 'Option A: peel the grid'], [ex5B, 'Option B: do the lines stay parallel?']],
  6: [[ex6A, 'Option A: shuffle and watch the tallest bar'], [ex6B, 'Option B: why only within bands?']],
  7: [[ex7A, 'Option A: the signpost'], [ex7B, 'Option B: same direction everywhere']],
  8: [[ex8A, 'Option A: sharpen the model'], [ex8B, 'Option B: three squares (real data)'], [ex8C, 'Option C: where the weight lives']],
  9: [[ex9A, 'Option A: plant it yourself'], [ex9B, 'Option B: lamps (real data)'], [ex9C, 'Option C: the ruler (real data)']],
  10: [[ex10A, 'Option A: two wobbles'], [ex10B, 'Option B: the extra slab']],
  11: [[ex11A, 'Option A: two nulls, one observation'], [ex11B, 'Option B: the loop']],
  12: [[ex12A, 'Option A: the rising tide'], [ex12B, 'Option B: the detection curtain']],
  13: [[ex13A, 'Option A: the report card'], [ex13B, 'Option B: follow the path']],
};
const REAL = { 7: real7, 8: real8, 9: real9, 10: real10, 11: real11, 12: real12 };

export function init(root, kit) {
  K = kit; E = kit.el; S = kit.svg;
  if (!root || !kit) return;
  // Collapsed steps: "Open all / Close all", and #05-audit/ex<N> opens one step
  const steps = [...root.querySelectorAll('details.step')];
  root.querySelectorAll('[data-steps]').forEach((b) => b.addEventListener('click', () => { steps.forEach((d) => { d.open = b.dataset.steps === 'open'; }); }));
  const fromHash = () => {
    const m = location.hash.match(/^#05-audit[\/-](ex\d+|limits)$/);
    const d = m && steps.find((x) => x.dataset.step === m[1]);
    if (d) { d.open = true; d.scrollIntoView({ block: 'start' }); }
  };
  addEventListener('hashchange', fromHash); fromHash();
  root.querySelectorAll('[data-ex]').forEach((host) => {
    const list = EX[host.dataset.ex]; if (!list) return;
    K.onVisible(host, () => { try { K.optionTabs(host, list.map(([render, label]) => ({ label, render }))); } catch (e) { fail(host, e); } });
  });
  root.querySelectorAll('[data-real]').forEach((host) => {
    const f = REAL[host.dataset.real]; if (!f) return;
    K.onVisible(host, () => real().then((D) => f(host, D)).catch((e) => fail(host, e)));
  });
  const wk = root.querySelector('[data-worked]');
  if (wk) { try { worked(wk); } catch (e) { fail(wk, e); } }
}
