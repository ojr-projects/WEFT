// Section 04-calibration ("Significance testing and calibration"): shared code for every stage (see DEV.md).
// Every toy picture is computed from seeded toy data with the repository's arithmetic (see design/04-calibration.md section 4).
// Real numbers come from data/real.json, which names the repository file each was read from.
// Moved here unchanged from the old one-file section.js; only `export` was added. Stage files import what they need by name.
import kit from '../../shared/kit.js';

export const ID = '04-calibration';
export const POS6 = ['−3', '−2', '−1', '+1', '+2', '+3'];
export const POS8 = ['−4', '−3', '−2', '−1', '+1', '+2', '+3', '+4'];
export const BASES = ['A', 'C', 'G', 'T'];
export const RS = [19, 99, 199, 499, 999];
/** The shared kit (same module instance index.html uses). Live binding: setKit() replaces it (testing only). */
export let KIT = kit;
export { KIT as K };
export function setKit(k) { KIT = k; }

/* ------------------------------------------------------------------ engine */

export function drawBase(r, p) { const u = r(); let c = 0; for (let k = 0; k < 4; k++) { c += p[k]; if (u < c) return k; } return 3; }

export function pack(rows, L, pos, nS) {
  const n = rows.length, seq = new Uint8Array(n * L), label = new Uint8Array(n), strat = new Uint8Array(n);
  const strata = Array.from({ length: nS }, () => []);
  rows.forEach((o, i) => { o.w.forEach((b, p) => { seq[i * L + p] = b; }); label[i] = o.ev ? 1 : 0; strat[i] = o.s; strata[o.s].push(i); });
  return { L, pos, n, seq, label, strat, strata, all: [Array.from({ length: n }, (_, i) => i)] };
}

export function worldS() {
  const r = KIT.rng(404), rows = [];
  for (let s = 0; s < 2; s++) {
    const probs = s === 0 ? [0.4, 0.1, 0.1, 0.4] : [0.1, 0.4, 0.4, 0.1];
    for (let i = 0; i < 12; i++) {
      const w = []; for (let p = 0; p < 6; p++) w.push(drawBase(r, probs));
      const ev = i < 4;
      if (ev && r() < 0.85) w[1] = 3;
      rows.push({ w, s, ev });
    }
  }
  return pack(rows, 6, POS6, 2);
}

export function worldF(seed) {
  const r = KIT.rng(seed), rows = [], U = [0.25, 0.25, 0.25, 0.25];
  for (const [s, nE, nB] of [[0, 20, 100], [1, 60, 60]]) {
    const loud = s === 0 ? [0.4, 0.1, 0.1, 0.4] : [0.1, 0.4, 0.4, 0.1];
    for (let i = 0; i < nE + nB; i++) {
      const w = [drawBase(r, loud), drawBase(r, loud)];
      for (let k = 0; k < 4; k++) w.push(drawBase(r, U));
      const ev = i < nE;
      if (ev && r() < 0.35) w[4] = 2;
      rows.push({ w, s, ev });
    }
  }
  return pack(rows, 6, POS6, 2);
}

export function worldM(seed, planted) {
  const P = [[0.25, 0.25, 0.25, 0.25], [0.35, 0.15, 0.15, 0.35], [0.15, 0.35, 0.35, 0.15]];
  const r = KIT.rng(seed), rows = [];
  for (let s = 0; s < 3; s++) {
    for (let i = 0; i < 300; i++) {
      const w = []; for (let p = 0; p < 8; p++) w.push(drawBase(r, P[s]));
      const ev = i < 100;
      if (ev && planted && r() < 0.3) w[5] = 3 - w[1];
      rows.push({ w, s, ev });
    }
  }
  return pack(rows, 8, POS8, 3);
}

// The repository's scheme (perm.rs): inside each stratum, draw k event windows without replacement.
export function shuffleLabels(r, W, strata) {
  const lab = new Uint8Array(W.n);
  for (const grp of strata) {
    let k = 0; for (const i of grp) k += W.label[i];
    const arr = grp.slice(), n = arr.length;
    for (let i = 0; i < k; i++) { const j = i + Math.floor(r() * (n - i)); const t = arr[i]; arr[i] = arr[j]; arr[j] = t; }
    for (let i = 0; i < k; i++) lab[arr[i]] = 1;
  }
  return lab;
}

// g2_order1_twosample
export function scoreOne(e, b) {
  let nE = 0, nB = 0; for (let k = 0; k < 4; k++) { nE += e[k]; nB += b[k]; }
  const n = nE + nB; if (nE === 0 || nB === 0) return 0;
  let G = 0;
  for (let k = 0; k < 4; k++) {
    const col = e[k] + b[k];
    if (e[k] > 0) G += e[k] * Math.log(e[k] / (nE * col / n));
    if (b[k] > 0) G += b[k] * Math.log(b[k] / (nB * col / n));
  }
  return Math.max(0, 2 * G);
}

// ipf_twosample_order2 (20 passes, tolerance 1e-7). Cell = 4*baseAtFirst + baseAtSecond.
export function scorePair(E, B) {
  const T = [E, B], mu = [new Float64Array(16), new Float64Array(16)];
  const rowT = [new Float64Array(4), new Float64Array(4)], colT = [new Float64Array(4), new Float64Array(4)], cellT = new Float64Array(16);
  for (let g = 0; g < 2; g++) for (let c = 0; c < 16; c++) { rowT[g][c >> 2] += T[g][c]; colT[g][c & 3] += T[g][c]; }
  for (let c = 0; c < 16; c++) cellT[c] = E[c] + B[c];
  for (let g = 0; g < 2; g++) for (let c = 0; c < 16; c++) mu[g][c] = (cellT[c] > 0 && rowT[g][c >> 2] > 0 && colT[g][c & 3] > 0) ? 1 : 0;
  for (let it = 0; it < 20; it++) {
    for (let g = 0; g < 2; g++) {
      const M = mu[g];
      for (let a = 0; a < 4; a++) { let s = 0; for (let b = 0; b < 4; b++) s += M[4 * a + b]; if (s > 0) { const f = rowT[g][a] / s; for (let b = 0; b < 4; b++) M[4 * a + b] *= f; } }
      for (let b = 0; b < 4; b++) { let s = 0; for (let a = 0; a < 4; a++) s += M[4 * a + b]; if (s > 0) { const f = colT[g][b] / s; for (let a = 0; a < 4; a++) M[4 * a + b] *= f; } }
    }
    let maxCh = 0;
    for (let c = 0; c < 16; c++) {
      const s = mu[0][c] + mu[1][c];
      if (s > 0) { maxCh = Math.max(maxCh, Math.abs(s - cellT[c])); const f = cellT[c] / s; mu[0][c] *= f; mu[1][c] *= f; }
    }
    if (maxCh < 1e-7) break;
  }
  let G = 0;
  for (let g = 0; g < 2; g++) for (let c = 0; c < 16; c++) if (T[g][c] > 0 && mu[g][c] > 0) G += T[g][c] * Math.log(T[g][c] / mu[g][c]);
  return Math.max(0, 2 * G);
}

// Turns a label array into one score per shape. Pair cells are precomputed per window (design section 4.7).
export function makeScorer(W, order) {
  const L = W.L, n = W.n, shapes = [];
  if (order === 1) for (let p = 0; p < L; p++) shapes.push([p]);
  else for (let i = 0; i < L; i++) for (let j = i + 1; j < L; j++) shapes.push([i, j]);
  const m = shapes.length, K = order === 1 ? 4 : 16, cell = new Uint8Array(m * n), tot = new Float64Array(m * K);
  shapes.forEach((sh, k) => {
    for (let w = 0; w < n; w++) {
      const c = order === 1 ? W.seq[w * L + sh[0]] : 4 * W.seq[w * L + sh[0]] + W.seq[w * L + sh[1]];
      cell[k * n + w] = c; tot[k * K + c]++;
    }
  });
  const E = new Float64Array(K), B = new Float64Array(K);
  function score(lab) {
    const ev = []; for (let w = 0; w < n; w++) if (lab[w]) ev.push(w);
    const out = new Float64Array(m);
    for (let k = 0; k < m; k++) {
      E.fill(0); const off = k * n;
      for (const w of ev) E[cell[off + w]]++;
      for (let c = 0; c < K; c++) B[c] = tot[k * K + c] - E[c];
      out[k] = order === 1 ? scoreOne(E, B) : scorePair(E, B);
    }
    return out;
  }
  return { m, shapes, score, names: shapes.map((sh) => sh.map((p) => W.pos[p]).join(',')) };
}

export function score1(W, lab, p) {
  const e = [0, 0, 0, 0], b = [0, 0, 0, 0];
  for (let w = 0; w < W.n; w++) { const x = W.seq[w * W.L + p]; if (lab[w]) e[x]++; else b[x]++; }
  return scoreOne(e, b);
}

export function maxOf(a) { let m = -Infinity; for (const v of a) if (v > m) m = v; return m; }
export function argMax(a) { let k = 0; for (let i = 1; i < a.length; i++) if (a[i] > a[k]) k = i; return k; }

// R shuffles; rows[r] = scores of every shape under shuffle r; maxima[r] = the largest of them.
export function makeRunner(W, sc, strata, seed) {
  const r = KIT.rng(seed), rows = [], labs = [], maxima = [];
  const obs = sc.score(W.label);
  function step() { const lab = shuffleLabels(r, W, strata); const s = sc.score(lab); labs.push(lab); rows.push(s); maxima.push(maxOf(s)); }
  function ensure(n) { while (rows.length < n) step(); }
  function ensureAsync(n, onProg) {
    return new Promise((res) => {
      const tick = () => {
        const stop = Math.min(n, rows.length + 50);
        while (rows.length < stop) step();
        if (onProg) onProg(Math.min(1, rows.length / n));
        if (rows.length < n) setTimeout(tick, 0); else res();
      };
      if (rows.length >= n) res(); else setTimeout(tick, 0);
    });
  }
  return { W, sc, obs, rows, labs, maxima, ensure, ensureAsync };
}

export function cntGE(a, R, v) { let c = 0; for (let i = 0; i < R; i++) if (a[i] >= v) c++; return c; }
export function pAdjMax(maxima, R, v) { return (cntGE(maxima, R, v) + 1) / (R + 1); }
export function barOf(maxima, R) { const k = Math.floor(0.05 * (R + 1)); if (k < 1 || R < 1) return null; return Array.from(maxima).slice(0, R).sort((a, b) => b - a)[k - 1]; }
export function quantile(v, q) { const s = Array.from(v).sort((a, b) => a - b); return s[Math.round(q * (s.length - 1))]; }

// compute_minp_and_shape_stats
export function minP(rows, R, obs) {
  const m = obs.length, cols = [];
  for (let j = 0; j < m; j++) { const c = new Float64Array(R); for (let r = 0; r < R; r++) c[r] = rows[r][j]; c.sort(); cols.push(c); }
  const pOwn = (j, v) => { const c = cols[j]; let lo = 0, hi = R; while (lo < hi) { const mid = (lo + hi) >> 1; if (c[mid] < v) lo = mid + 1; else hi = mid; } return (R - lo + 1) / (R + 1); };
  const pShape = Array.from(obs, (v, j) => pOwn(j, v));
  const minp = new Float64Array(R);
  for (let r = 0; r < R; r++) { let mn = 1; for (let j = 0; j < m; j++) mn = Math.min(mn, pOwn(j, rows[r][j])); minp[r] = mn; }
  const pAdj = pShape.map((p) => { let c = 0; for (let r = 0; r < R; r++) if (minp[r] <= p) c++; return (c + 1) / (R + 1); });
  return { pOwn, pShape, minp, pAdj };
}

// gpd_tail_p with shape 0 (exponential), as in the real runs quoted on the page.
export function fitTail(maxima, R) {
  if (R < 200) return null;
  const s = Array.from(maxima).slice(0, R).sort((a, b) => a - b), k = Math.min(250, Math.floor(R / 4));
  const thr = (s[R - k - 1] + s[R - k]) / 2;
  let sum = 0; for (let i = R - k; i < R; i++) sum += s[i] - thr;
  const sigma = sum / k;
  return { k, thr, sigma, R, top: s[R - 1], p: (x) => (k / R) * Math.exp(-(x - thr) / sigma) };
}
export function pReported(maxima, R, fit, v) {
  const c = cntGE(maxima, R, v);
  if (fit && c < 10) return { p: fit.p(v), rule: 'from the curve', c };
  return { p: (c + 1) / (R + 1), rule: 'counted', c };
}

/* ---------------------------------------------------------------- toy worlds, cached */

export let cacheM = null, cacheF = null, cacheS = null, nullP = null, cacheBlind = null;
export function getS() { return cacheS || (cacheS = worldS()); }
export function getM() {
  if (!cacheM) { const W = worldM(2024, true), sc = makeScorer(W, 2); cacheM = { W, sc, run: makeRunner(W, sc, W.strata, 7), planted: sc.names.indexOf('−3,+2') }; }
  return cacheM;
}
// World F: the first seed in 31..40 that passes the design's three acceptance checks.
export function getF() {
  if (cacheF) return cacheF;
  for (let seed = 31; seed <= 40; seed++) {
    const W = worldF(seed), sc = makeScorer(W, 1);
    const free = makeRunner(W, sc, W.all, 5), fen = makeRunner(W, sc, W.strata, 5);
    free.ensure(499); fen.ensure(499);
    const pf = Array.from(free.obs, (v) => pAdjMax(free.maxima, 499, v));
    const pc = Array.from(fen.obs, (v) => pAdjMax(fen.maxima, 499, v));
    const mp = minP(fen.rows, 499, fen.obs);
    const ok = pf[0] <= 0.05 && pf[1] <= 0.05 && pc.every((p) => p > 0.05) && mp.pAdj.every((p, j) => (j === 4) === (p <= 0.05));
    cacheF = { W, sc, seed, ok, free, fen, mp };
    if (ok) break;
  }
  return cacheF;
}
export function getNull() {
  if (nullP) return nullP;
  nullP = new Promise((res) => {
    const out = { obs: [], maxObs: [] };
    let w = 0;
    const tick = () => {
      const stop = Math.min(100, w + 10);
      for (; w < stop; w++) {
        const W = worldM(1000 + w, false), sc = makeScorer(W, 2), o = sc.score(W.label);
        out.obs.push(o); out.maxObs.push(maxOf(o));
        if (w === 0) { out.ref = { W, sc }; out.names = sc.names; }
      }
      if (w < 100) { setTimeout(tick, 0); return; }
      const run = makeRunner(out.ref.W, out.ref.sc, out.ref.W.strata, 11);
      run.ensureAsync(299).then(() => {
        const all = []; run.rows.forEach((r) => r.forEach((v) => all.push(v)));
        out.singleBar = quantile(all, 0.95); out.maxBar = quantile(run.maxima, 0.95);
        res(out);
      });
    };
    setTimeout(tick, 0);
  });
  return nullP;
}

/* ---------------------------------------------------------------- drawing helpers */

export const S = (t, a, ...c) => KIT.svg(t, a, ...c);
export const el = (t, a, ...c) => KIT.el(t, a, ...c);
export const btn = (label, fn) => KIT.button(label, fn);
export const f1 = (v) => KIT.fmt(v, 1);
export const ease = (t) => (t < 0.5 ? 2 * t * t : 1 - 2 * (1 - t) * (1 - t));
export const anim = (ms, draw, done) => KIT.animate(ms, (t) => draw(ease(t)), done);
export const jit = (i) => (((i + 1) * 2654435761) >>> 0) / 4294967296;
export const SUP = { '-': '⁻', 0: '⁰', 1: '¹', 2: '²', 3: '³', 4: '⁴', 5: '⁵', 6: '⁶', 7: '⁷', 8: '⁸', 9: '⁹' };
export const sup = (n) => String(n).split('').map((c) => SUP[c] || c).join('');
export function fmtP(p) {
  if (!(p > 0)) return '0';
  if (p >= 0.001) return String(Number(p.toPrecision(2)));
  let e = Math.floor(Math.log10(p)), m = p / Math.pow(10, e);
  if (Math.round(m * 10) / 10 >= 10) { m /= 10; e += 1; }
  return m.toFixed(1) + ' × 10' + sup(e);
}
export function box(w, h, label) { return S('svg', { viewBox: `0 0 ${w} ${h}`, class: 'c04-svg', role: 'img', 'aria-label': label || '' }); }
// Text. A 'font-size' in extra becomes an inline style, because the section's CSS would override the attribute.
export function T(x, y, s, cls, extra) {
  const a = { x, y, class: cls || null, ...(extra || {}) };
  if (a['font-size'] != null) { a.style = { fontSize: a['font-size'] + 'px' }; delete a['font-size']; }
  return S('text', a, s);
}
export function Ln(x1, y1, x2, y2, cls, extra) { return S('line', { x1, y1, x2, y2, class: cls || null, ...(extra || {}) }); }
export function clear(n) { if (n) n.replaceChildren(); }
export function cap(t) { return el('p', { class: 'kit-caption' }, t); }
export function badgeRow(text) { return el('div', { class: 'c04-badgeRow' }, KIT.toyBadge(), text ? el('span', { class: 'kit-caption' }, text) : null); }
export function tile(x, y, s, b) { return S('g', {}, S('rect', { x, y, width: s, height: s, rx: 2, style: { fill: KIT.baseColor(BASES[b]) } }), T(x + s / 2, y + s * 0.74, BASES[b], 't-tile', { 'text-anchor': 'middle' })); }
export function diamond(x, y, r, cls, extra) { return S('path', { d: `M${x} ${y - r}L${x + r} ${y}L${x} ${y + r}L${x - r} ${y}Z`, class: cls, ...(extra || {}) }); }
export function axis(g, x0, x1, y, lo, hi, step, label) {
  const sx = (v) => x0 + (v - lo) / (hi - lo) * (x1 - x0);
  g.append(Ln(x0, y, x1, y, 'c04-axis'));
  for (let v = lo; v <= hi + 1e-9; v += step) g.append(Ln(sx(v), y, sx(v), y + 4, 'c04-axis'), T(sx(v), y + 15, String(Math.round(v * 100) / 100), 't-s t-mut', { 'text-anchor': 'middle' }));
  if (label) g.append(T((x0 + x1) / 2, y + 28, label, 't-s t-mut', { 'text-anchor': 'middle' }));
  return sx;
}
// A row of mutually exclusive buttons.
export function tog(labels, onChange, initial = 0, prefix) {
  const row = el('div', { class: 'kit-row', role: 'group' }, prefix ? el('label', {}, prefix) : null);
  let cur = initial;
  const bs = labels.map((l, i) => btn(l, () => { set(i); onChange(i); }));
  function set(i) { cur = i; bs.forEach((b, j) => b.setAttribute('aria-pressed', j === i ? 'true' : 'false')); }
  set(initial); row.append(...bs);
  return { el: row, set, get value() { return cur; } };
}
export let hatchN = 0;
export function hatch(sv) {
  const id = `${ID}-hatch-${++hatchN}`;
  sv.append(S('defs', {}, S('pattern', { id, width: 6, height: 6, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' }, Ln(0, 0, 0, 6, 'c04-hatch-line'))));
  return `url(#${id})`;
}
export function binom(n, k, p) { let c = 1; for (let i = 0; i < k; i++) c = c * (n - i) / (i + 1); return c * Math.pow(p, k) * Math.pow(1 - p, n - k); }
export function binomTail(n, k, p) { let s = 0; for (let i = 0; i < k; i++) s += binom(n, i, p); return Math.max(0, 1 - s); }
export const pairName = (h) => `(${h.off1 > 0 ? '+' : '−'}${Math.abs(h.off1)},${h.off2 > 0 ? '+' : '−'}${Math.abs(h.off2)})`;

export function progressInto(panel, run, n, then) {
  const pr = el('p', { class: 'c04-progress' }, 'Running shuffles…');
  panel.append(pr);
  run.ensureAsync(n, (f) => { pr.textContent = `Running ${n} shuffles of the toy data: ${Math.round(f * 100)}%`; }).then(() => { pr.remove(); then(); });
}

export function blindWorld(seed) {
  const r = KIT.rng(seed), U = [0.25, 0.25, 0.25, 0.25], cand = [];
  for (let c = 0; c < 400; c++) { const b = drawBase(r, U), keep = r() < (b === 2 ? 0.9 : 0.5); cand.push({ b, keep }); }
  const events = cand.filter((c) => c.keep).slice(0, 100).map((c) => c.b);
  const c1 = [], c2 = []; for (let i = 0; i < 100; i++) c1.push(drawBase(r, U)); for (let i = 0; i < 100; i++) c2.push(drawBase(r, U));
  const mk = (a, b) => pack([...a.map((x) => ({ w: [x], s: 0, ev: true })), ...b.map((x) => ({ w: [x], s: 0, ev: false }))], 1, ['x'], 1);
  const gate = mk(c1, c2), scan = mk(events, [...c1, ...c2]);
  const run = (W, s) => { const sc = makeScorer(W, 1), rn = makeRunner(W, sc, W.strata, s); rn.ensure(199); return { rn, p: pAdjMax(rn.maxima, 199, rn.obs[0]), bar: barOf(rn.maxima, 199) }; };
  return { seed, cand, events, c1, c2, gate: run(gate, seed + 1), scan: run(scan, seed + 2) };
}
export function getBlind() {
  if (cacheBlind) return cacheBlind;
  for (let s = 77; s <= 86; s++) { cacheBlind = blindWorld(s); if (cacheBlind.gate.p > 0.05 && cacheBlind.scan.p <= 0.05) { cacheBlind.ok = true; break; } }
  return cacheBlind;
}

/* ---------------------------------------------------------------- shared by the stage loaders */

let realP = null;
/** data/real.json, fetched once for the whole section (promise). */
export function getReal() { return realP || (realP = KIT.loadJson(ID, 'data/real.json').catch((e) => { realP = null; throw e; })); }
/** Load the real numbers, then fn(node, real). A failure is shown inside node (as before the split). */
export function withReal(node, fn) { return getReal().then((real) => fn(node, real)).catch((e) => { console.error(e); node.append(el('p', { class: 'sec-error' }, 'Real numbers could not be loaded: ' + e.message)); }); }
/** Run fn(node); a thrown error is shown inside node instead of breaking the rest of the stage (the old guard()). */
export function guard(node, fn) { try { return fn(node); } catch (e) { console.error(e); node.append(el('p', { class: 'sec-error' }, 'This exhibit failed to draw: ' + e.message)); return null; } }
/** Mark a stage's .c04-mount as holding option tabs (drops the mount's own frame; kit.optionTabs draws its panel). */
export function tabbed(mountEl) { mountEl.classList.add('c04-has-tabs'); return mountEl; }

// Exposed for the section's own checks (NOTES.md); not used by the page. Re-exported by section.js.
export const _engine = { worldS, worldF, worldM, shuffleLabels, scoreOne, scorePair, makeScorer, makeRunner, pAdjMax, barOf, quantile, minP, fitTail, getF, getM, getNull, getBlind, setKit };
