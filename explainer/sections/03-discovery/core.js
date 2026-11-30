// Section 03-discovery: shared code for every stage (see DEV.md).
// Everything used by more than one stage, or by the self-test, lives here and is exported by name.
// The fitting code is a port of WEFT rust/src/ipf.rs as described in design/03-discovery.md §3 (check values in §4.2; run with ?selftest).
// Real numbers: WEFT benchmarks/results/second_pass_closure/steer8_wgs/*.tsv|summary.json and
// benchmarks/results/a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.* (see data/scan.json for the full pair scans).
import kit from '../../shared/kit.js';

/** The shared kit (same module instance index.html uses). */
export const K = kit;
export const ID = '03-discovery';

export const S = (...a) => K.svg(...a);
export const E = (...a) => K.el(...a);
export const B4 = ['A', 'C', 'G', 'T'];
export const COMP = { A: 'T', C: 'G', G: 'C', T: 'A' };
export const SAME = [0, 5, 10, 15], PART = [3, 6, 9, 12];
export const OFF12 = [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6];
export const range = (n) => Array.from({ length: n }, (_, i) => i);
export const sum = (a) => a.reduce((s, x) => s + x, 0);
export const clamp = (x, lo, hi) => Math.max(lo, Math.min(hi, x));
export const lerp = (a, b, t) => a + (b - a) * t;
export const ease = (t) => t * t * (3 - 2 * t);
export const ln = Math.log;
export const fG = (g) => (Math.abs(g) < 0.05 ? 0 : g).toLocaleString('en-GB', { minimumFractionDigits: 1, maximumFractionDigits: 1 });
export const f1 = (x) => (Math.abs(x) < 0.05 ? 0 : x).toFixed(1);
export const fI = (x) => K.fmt.int(x);
export const fX = (v) => '×' + Math.exp(v).toFixed(2);
export const pairLab = (i) => B4[i >> 2] + B4[i & 3];
export const offLab = (o) => (o === 0 ? '0' : o > 0 ? '+' + o : '−' + Math.abs(o));
export const full = (w) => [...w.slice(0, 6), 'C', ...w.slice(6)]; // 13 letters, offsets −6…+6, anchor C
export const drawBase = (r) => { const u = r(); return u < 0.3 ? 'A' : u < 0.5 ? 'C' : u < 0.7 ? 'G' : 'T'; };
export const DASH = { fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1.5, 'stroke-dasharray': '4 3' };

// ---------- toy and real tables (design §4) ----------
export const BG = [24, 12, 12, 12, 12, 24, 12, 12, 12, 12, 24, 12, 12, 12, 12, 24];
export const EV_SINGLE = [12, 6, 12, 12, 12, 24, 24, 24, 6, 6, 24, 12, 12, 12, 24, 48];
export const EV_PAIR = [12, 12, 12, 24, 12, 12, 24, 12, 12, 24, 12, 12, 24, 12, 12, 12];
export const EV_BOTH = [4, 6, 12, 20, 12, 16, 32, 24, 6, 14, 16, 12, 20, 12, 24, 40];
export const SCEN = [
  { label: 'Single positions only', desc: 'Events like C and T at −4, and G and T at +2. No teamwork.', ev: EV_SINGLE },
  { label: 'Pairing only', desc: 'Each position on its own looks exactly like background. But events favour partner letters: A with T, C with G.', ev: EV_PAIR },
  { label: 'Both at once', desc: 'The single-position preferences and the partner-letter preference together.', ev: EV_BOTH },
];
export const T_SINGLE = { ev: [30, 50, 20, 60], bg: [48, 36, 36, 40] };
// steer8_wgs/SBS2.order1.tsv, offsets −2 and +1, columns cA_* (events) and cB_* (background)
export const R1 = { '-2': { ev: [19523, 30470, 9995, 38295], bg: [66633, 75654, 48774, 103788] }, '1': { ev: [60285, 7979, 1595, 28424], bg: [180855, 23937, 4785, 85272] } };
// lor_16 from steer8_wgs/<sig>.order2.tsv (rows = letter at first offset, columns = second; natural log)
export const PAT = {
  'SBS2 -4 2': [0.013, -0.116, -0.065, 0.168, -0.061, -0.200, 0.326, -0.066, -0.075, 0.377, -0.209, -0.093, 0.122, -0.061, -0.053, -0.009],
  'SBS2 -3 1': [-0.016, -0.055, -0.083, 0.154, -0.126, -0.200, 0.459, -0.134, -0.012, 0.355, -0.299, -0.045, 0.154, -0.100, -0.078, 0.024],
  'SBS2 2 3': [0.024, -0.041, -0.073, 0.091, 0.031, -0.094, 0.109, -0.047, -0.065, 0.037, -0.065, 0.093, 0.010, 0.098, 0.029, -0.138],
  'SBS5_C -4 2': [0.026, -0.010, -0.031, 0.015, -0.016, -0.012, 0.041, -0.013, 0.009, -0.009, -0.006, 0.006, -0.020, 0.032, -0.003, -0.009],
  'SBS13 -4 2': [0.027, -0.084, -0.071, 0.128, -0.057, -0.178, 0.322, -0.087, -0.077, 0.334, -0.200, -0.057, 0.107, -0.071, -0.051, 0.016],
  'SBS13 2 3': [0.073, -0.032, 0.087, -0.128, -0.004, -0.095, 0.002, 0.097, 0.006, 0.137, 0.023, -0.166, -0.076, -0.011, -0.111, 0.198],
};
export const PATG = { 'SBS2 -4 2': 1764.8, 'SBS2 -3 1': 611.7, 'SBS2 2 3': 383.5, 'SBS5_C -4 2': 25.8, 'SBS13 -4 2': 1261.3, 'SBS13 2 3': 782.9 };

export const SRC_STEER = 'benchmarks/results/second_pass_closure/steer8_wgs/';

// ---------- shared computations (design §3) ----------
export function g2Of(obs, fit) { let g = 0; obs.forEach((t, k) => t.forEach((o, i) => { if (o > 0) g += o * ln(o / fit[k][i]); })); return 2 * g; }
// Generic iterative proportional fitting. obs: list of tables (flat arrays). margins: list of half-steps; each half-step is a
// list of groups of [table, cell]; every group is rescaled so its fitted total equals its observed total.
export function ipf(obs, margins, { sweeps = 40, tol = 1e-10, init = null, snaps = false } = {}) {
  const fit = init ? init.map((a) => a.slice()) : obs.map((a) => a.map(() => 1));
  const tg = margins.map((m) => m.map((g) => g.reduce((s, [t, i]) => s + obs[t][i], 0)));
  const cur = (g) => g.reduce((s, [t, i]) => s + fit[t][i], 0);
  const mis = () => { let m = 0; margins.forEach((M, k) => M.forEach((g, j) => { m = Math.max(m, Math.abs(cur(g) - tg[k][j])); })); return m; };
  const shots = snaps ? [{ kind: -1, sweep: 0, fit: fit.map((a) => a.slice()), mis: mis() }] : null;
  let n = 0;
  while (n < sweeps) {
    margins.forEach((M, k) => {
      M.forEach((g, j) => { const c = cur(g); if (c > 0) { const f = tg[k][j] / c; g.forEach(([t, i]) => { fit[t][i] *= f; }); } });
      if (shots) shots.push({ kind: k, sweep: n + 1, fit: fit.map((a) => a.slice()), mis: mis() });
    });
    n++;
    if (tol > 0 && mis() < tol) break;
  }
  return { fit, shots, sweeps: n };
}
export const rowsM = (T) => range(T).flatMap((t) => range(4).map((a) => range(4).map((b) => [t, 4 * a + b])));
export const colsM = (T) => range(T).flatMap((t) => range(4).map((b) => range(4).map((a) => [t, 4 * a + b])));
export const linkM = (pairs, L) => pairs.flatMap(([p, q]) => range(L).map((i) => [[p, i], [q, i]]));
export function g2Single(ev, bg) { // §3.1
  const nE = sum(ev), nB = sum(bg), N = nE + nB;
  const expE = ev.map((x, i) => (nE * (x + bg[i])) / N), expB = bg.map((x, i) => (nB * (ev[i] + x)) / N);
  return { expE, expB, g2: g2Of([ev, bg], [expE, expB]) };
}
export function fitPair(ev, bg, snaps = false) { // §3.2
  const r = ipf([ev, bg], [rowsM(2), colsM(2), linkM([[0, 1]], 16)], { snaps });
  return { ...r, fitE: r.fit[0], fitB: r.fit[1], g2: g2Of([ev, bg], r.fit) };
}
export const piece = (o, f) => 2 * ((o > 0 ? o * ln(o / f) : 0) - (o - f)); // §3.3

export function pattern(ev, bg, ps = 0.5) { // §3.4
  const raw = ev.map((x, i) => ln(x + ps) - ln(bg[i] + ps)), ac = raw.slice();
  range(4).forEach((b) => { const m = (ac[b] + ac[4 + b] + ac[8 + b] + ac[12 + b]) / 4; range(4).forEach((a) => { ac[4 * a + b] -= m; }); });
  const ar = ac.slice();
  range(4).forEach((a) => { const m = (ar[4 * a] + ar[4 * a + 1] + ar[4 * a + 2] + ar[4 * a + 3]) / 4; range(4).forEach((b) => { ar[4 * a + b] -= m; }); });
  return { raw, ac, ar };
}
export function tripleMargins(n) { // §3.5, n letters per position; index n²a + nb + c
  const ix = (a, b, c) => n * n * a + n * b + c, R = range(n), out = [[], [], []];
  range(2).forEach((t) => R.forEach((p) => R.forEach((q) => {
    out[0].push(R.map((c) => [t, ix(p, q, c)]));
    out[1].push(R.map((b) => [t, ix(p, b, q)]));
    out[2].push(R.map((a) => [t, ix(a, p, q)]));
  })));
  return [...out, linkM([[0, 1]], n ** 3)];
}
export function fitTriple(ev, bg, n = 4, snaps = false) { const r = ipf([ev, bg], tripleMargins(n), { snaps }); return { ...r, g2: g2Of([ev, bg], r.fit) }; }
export function fitContrastPair(a1, b1, a2, b2) { // §3.6; tables 0..3 = process1 events, process1 bg, process2 events, process2 bg
  const o = [a1, b1, a2, b2];
  const r = ipf(o, [rowsM(4), colsM(4), linkM([[0, 1], [2, 3]], 16), linkM([[0, 2], [1, 3]], 16)], { sweeps: 50, tol: 0 });
  return { fit: r.fit, g2: g2Of(o, r.fit) };
}
export const ddSingleMargins = (off = 0) => [range(4).map((t) => range(4).map((x) => [off + t, x])), linkM([[off, off + 1], [off + 2, off + 3]], 4), linkM([[off, off + 2], [off + 1, off + 3]], 4)];
export function fitContrastSingle(tabs) { const r = ipf(tabs, ddSingleMargins(), { sweeps: 200, tol: 1e-12 }); return { fit: r.fit, g2: g2Of(tabs, r.fit) }; }
export function fitContrastGrouped(groups) { // §3.7
  const Sn = groups.length, obs = groups.flat();
  const fit0 = groups.flatMap((g) => fitContrastSingle(g).fit);
  const shared = range(4).flatMap((t) => range(4).map((x) => range(Sn).map((s) => [4 * s + t, x])));
  const per = range(Sn).map((s) => ddSingleMargins(4 * s));
  const fit1 = ipf(obs, [shared, ...range(3).map((k) => per.flatMap((m) => m[k]))], { sweeps: 200, tol: 0, init: fit0 }).fit;
  let g = 0; fit1.forEach((t, k) => t.forEach((v, i) => { if (v > 0) g += v * ln(v / fit0[k][i]); }));
  return { g2: 2 * g, fit0, fit1 };
}

export function makeToy() { // §4.1, exact draw order
  const r = K.rng(303), at = (o) => OFF12.indexOf(o);
  const bg = range(48).map(() => range(12).map(() => drawBase(r)));
  const ev = range(48).map(() => {
    const w = range(12).map(() => drawBase(r));
    if (r() < 0.6) w[at(2)] = COMP[w[at(-4)]];
    if (r() < 0.5) w[at(-1)] = 'T';
    return w;
  });
  const r2 = K.rng(304), strip = range(400).map(() => drawBase(r2)), starts = [20, 85, 150, 215, 280, 345];
  starts.forEach((s, k) => full(ev[k]).forEach((b, j) => { strip[s + j] = b; }));
  return { ev, bg, strip, anchors: starts.map((s) => s + 6) };
}

// ---------- drawing helpers ----------
export function box(w, h, label) { return S('svg', { viewBox: `0 0 ${w} ${h}`, class: 'd3-svg', role: 'img', 'aria-label': label || null, 'font-size': 11 }); }
export const R = (x, y, w, h, a = {}, ...kids) => S('rect', { x, y, width: Math.max(0, w), height: Math.max(0, h), ...a }, ...kids);
export function txt(x, y, s, o = {}) {
  return S('text', { x, y, 'text-anchor': o.anchor || null, class: o.cls || null, 'font-size': o.fs || null, 'font-weight': o.fw || null, style: o.color ? { fill: o.color } : null }, String(s));
}
export const line = (x1, y1, x2, y2, a = {}) => S('line', { x1, y1, x2, y2, stroke: 'var(--line)', ...a });
export const caption = (t) => E('p', { class: 'kit-caption' }, t);
export const small = (t) => E('p', { class: 'd3-small-print' }, t);
export const realBadge = () => E('span', { class: 'kit-toy d3-real' }, 'real data');
export const badges = (...b) => E('div', { class: 'd3-badges' }, ...b);
export const source = (...t) => E('p', { class: 'd3-source' }, 'Source: ', ...t);
export const cell = (node, narrow) => E('div', { class: 'd3-cell' + (narrow ? ' d3-narrow' : '') }, node);
export const divFill = (v, max) => ({ fill: v >= 0 ? 'var(--accent)' : 'var(--accent-2)', 'fill-opacity': Math.min(1, Math.abs(v) / max) });
export function seg(labels, onPick, initial = 0) {
  const btns = labels.map((l, i) => K.button(l, () => { set(i); onPick(i); }));
  function set(i) { btns.forEach((b, j) => b.setAttribute('aria-pressed', j === i ? 'true' : 'false')); }
  set(initial);
  return { el: E('div', { class: 'kit-row d3-seg', role: 'group' }, btns), set };
}
export function check(label, onChange, on = false) {
  const i = E('input', { type: 'checkbox' }); i.checked = on;
  i.addEventListener('change', () => onChange(i.checked));
  return { el: E('label', { class: 'd3-check' }, i, label), get on() { return i.checked; } };
}
export const row = (...kids) => E('div', { class: 'kit-row' }, ...kids);

export function tilesG(letters, tw, th, o = {}) {
  const g = S('g', o.attrs || {});
  letters.forEach((b, j) => {
    g.append(R(j * tw, 0, tw - (tw > 4 ? 1 : 0), th, { fill: K.baseColor(b), opacity: o.dim && o.dim(j) ? 0.3 : 1 }));
    if (o.letters && tw >= 14 && th >= 12) g.append(txt(j * tw + tw / 2, th / 2 + 4, b, { anchor: 'middle', cls: 'd3-num', fs: 11 }));
  });
  return g;
}
// 4×4 grid: rows = letter at the first offset, columns = letter at the second (design §0).
export function grid4(x, y, vals, o = {}) {
  const cw = o.cw || 40, ch = o.ch || 30, g = S('g', { transform: `translate(${x},${y})` });
  vals.forEach((v, i) => {
    const cx = (i & 3) * cw, cy = (i >> 2) * ch, c = S('g', {});
    c.append(R(cx, cy, cw, ch, { fill: 'var(--surface)', stroke: 'var(--line)' }));
    if (o.fill) c.append(R(cx, cy, cw, ch, o.fill(v, i)));
    if (o.extra) o.extra(c, v, i, cx, cy, cw, ch);
    const lab = o.label ? o.label(v, i) : '';
    if (lab !== '') c.append(txt(cx + cw / 2, cy + ch / 2 + (o.sub ? 0 : 4), lab, { anchor: 'middle', cls: 'd3-num', fs: o.fs || 11 }));
    if (o.sub) c.append(txt(cx + cw / 2, cy + ch / 2 + 12, o.sub(v, i), { anchor: 'middle', cls: 'd3-mut', fs: 9 }));
    if (o.outline && o.outline(v, i)) c.append(R(cx + 1, cy + 1, cw - 2, ch - 2, { fill: 'none', stroke: o.outlineColor || 'var(--ink)', 'stroke-width': 2 }));
    if (o.title) c.append(S('title', {}, o.title(v, i)));
    if (o.onPick) { c.setAttribute('class', 'd3-hot'); c.addEventListener('click', () => o.onPick(i)); c.addEventListener('pointerenter', () => o.onPick(i)); }
    g.append(c);
  });
  if (o.labels !== false) B4.forEach((L, k) => {
    g.append(txt(-4, k * ch + ch / 2 + 4, L, { anchor: 'end', fs: 10, fw: 700, color: K.baseColor(L) }));
    g.append(txt(k * cw + cw / 2, -4, L, { anchor: 'middle', fs: 10, fw: 700, color: K.baseColor(L) }));
  });
  if (o.head) g.append(txt(0, -18, o.head, { fw: 600 }));
  return g;
}

// Pieces laid end to end. o.scale px per unit of G²; o.band = [upper, tick] rule-of-thumb band; o.thr = shuffled threshold.
export function tapeG(x, y, vals, o = {}) {
  const sc = o.scale || 14, w = o.w || 600, prog = o.prog == null ? 1 : o.prog, g = S('g', { transform: `translate(${x},${y})` });
  if (o.band) {
    g.append(R(0, -8, Math.min(w, o.band[0] * sc), 34, { fill: 'var(--muted)', opacity: 0.13 }), txt(2, -12, 'typical if nothing is going on (rule of thumb)', { cls: 'd3-mut', fs: 9 }));
    if (o.band[1]) g.append(line(o.band[1] * sc, -8, o.band[1] * sc, 26, { stroke: 'var(--muted)', 'stroke-dasharray': '2 2' }));
  }
  g.append(R(0, 0, w, 18, { fill: 'none', stroke: 'var(--line)' }));
  const total = sum(vals), lim = total * prog; let u = 0;
  vals.forEach((v, k) => {
    const a = u, b = Math.min(u + v, lim); u += v;
    const x1 = a * sc, x2 = Math.min(b * sc, w);
    if (x2 <= x1) return;
    const hi = o.hi === k;
    g.append(R(x1, 2, x2 - x1, 14, { fill: 'var(--warn)', 'fill-opacity': hi ? 1 : 0.7, stroke: hi ? 'var(--ink)' : 'var(--surface)', 'stroke-width': hi ? 1.5 : 0.5 }));
  });
  if (total * sc > w && prog >= 1) g.append(txt(w + 3, 14, '→'));
  if (o.thr) { const tx = Math.min(w, o.thr * sc); g.append(line(tx, -8, tx, 26, { stroke: 'var(--warn)', 'stroke-width': 1.5 }), txt(tx, -12, `threshold from shuffling ${fG(o.thr)}`, { anchor: 'middle', fs: 9 })); }
  g.append(txt(0, 40, o.label || `G² = ${fG(lim)}`, { fw: 600 }));
  return g;
}

// ---------- exhibits 6–7: shared scenario selector ----------
export function makeScen() { let v = 2; const subs = new Set(); return { get v() { return v; }, set(i) { v = i; subs.forEach((f) => { try { f(i); } catch (e) { console.error(e); } }); }, sub(f) { subs.add(f); } }; }
export function scenPicker(scen, onChange) {
  const s = seg(SCEN.map((x) => x.label), (i) => scen.set(i), scen.v), d = E('p', { class: 'kit-caption' }, SCEN[scen.v].desc);
  scen.sub((i) => { s.set(i); d.textContent = SCEN[i].desc; onChange(i); });
  return E('div', {}, s.el, d);
}
export const rowTot = (t) => range(4).map((a) => t[4 * a] + t[4 * a + 1] + t[4 * a + 2] + t[4 * a + 3]);
export const colTot = (t) => range(4).map((b) => t[b] + t[4 + b] + t[8 + b] + t[12 + b]);

// ---------- exhibit 9: order3 ----------
export const TRI = { ev: range(64).map((i) => (((i >> 4) + ((i >> 2) & 3) + (i & 3)) % 4 === 0 ? 10 : 2)), bg: range(64).map(() => 4) };

// ---------- exhibit 10: groups ----------
export const P1 = range(16).map((i) => (SAME.includes(i) ? 36 : 8)), P2 = range(16).map((i) => (PART.includes(i) ? 36 : 8));

// ---------- exhibit 11: dd ----------
export function ddToy(k) {
  const A1 = EV_PAIR.map((x) => 2 * x), B = BG.map((x) => 2 * x), A2 = BG.map((x, i) => 2 * (x + (PART.includes(i) ? k : SAME.includes(i) ? -k : 0)));
  const p1 = pattern(A1, B).ar, p2 = pattern(A2, B).ar;
  return { toy: true, A1, B1: B, A2, B2: B, p1, p2, diff: p2.map((v, i) => v - p1[i]), g1: fitPair(A1, B).g2, g2: fitPair(A2, B).g2, gdd: fitContrastPair(A1, B, A2, B).g2, pos: [-4, 2], max: 0.7 };
}

// ---------- exhibit 12: dd-groups ----------
export const G12 = [
  { lab: 'Different mix, no real difference', g: [[[80, 40, 40, 20], [60, 60, 60, 60], [16, 8, 8, 4], [12, 12, 12, 12]], [[4, 8, 8, 16], [12, 12, 12, 12], [20, 40, 40, 80], [60, 60, 60, 60]]] },
  { lab: 'A real shared difference', g: [[[80, 40, 40, 20], [60, 60, 60, 60], [16, 32, 8, 4], [12, 12, 12, 12]], [[4, 8, 8, 16], [12, 12, 12, 12], [20, 160, 40, 80], [60, 60, 60, 60]]] },
];
export const mergeG = (gs) => range(4).map((t) => range(4).map((x) => sum(gs.map((g) => g[t][x]))));
export const centred = (c) => { const m = sum(c) / 4; return c.map((v) => v - m); };
export const contrastOf = (tb) => centred(range(4).map((x) => ln(tb[2][x] / tb[3][x]) - ln(tb[0][x] / tb[1][x])));
export function g12Data(pi) {
  const gs = G12[pi].g, pooled = mergeG(gs), G = fitContrastGrouped(gs);
  return { gs, pooled, gIn: gs.map((g) => fitContrastSingle(g).g2), gPool: fitContrastSingle(pooled).g2, gShared: G.g2, cIn: gs.map(contrastOf), cPool: contrastOf(pooled) };
}

// ---------- self-test (console only, ?selftest) ----------
export function selfTest() {
  const near = (a, b) => Math.abs(a - b) < 0.006;
  const mix = (k) => { const s = k / 8, e = P1.map((v, i) => 2 * s * v + 2 * (1 - s) * P2[i]), b = P1.map((v, i) => v + P2[i]); return fitPair(e, b).g2; };
  const checks = [
    ['T-single', g2Single(T_SINGLE.ev, T_SINGLE.bg).g2, 15.14], ['pair single', fitPair(EV_SINGLE, BG).g2, 0], ['pair pair', fitPair(EV_PAIR, BG).g2, 32.62], ['pair both', fitPair(EV_BOTH, BG).g2, 17.9],
    ['triple', fitTriple(TRI.ev, TRI.bg).g2, 75.13], ['mix 6/8', mix(6), 18.37], ['dd k=0', ddToy(0).gdd, 31.57], ['dd k=6', ddToy(6).gdd, 8.16],
    ['grouped merged', g12Data(0).gPool, 21.94], ['grouped shared', g12Data(0).gShared, 0], ['grouped2 merged', g12Data(1).gPool, 47.99], ['grouped2 shared', g12Data(1).gShared, 14.67],
    ['real −2', g2Single(R1['-2'].ev, R1['-2'].bg).g2, 3474.71],
  ];
  checks.forEach(([n, got, want]) => console[near(got, want) || Math.abs(got - want) / Math.max(1, want) < 1e-4 ? 'log' : 'error'](`[03-discovery selftest] ${n}: ${got.toFixed(3)} (want ${want})`));
}
