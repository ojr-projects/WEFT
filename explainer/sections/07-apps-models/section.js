// Section 07-apps-models: "Applications: auditing published models".
// Real numbers come from data/*.json; each file names its WEFT source in a "source" field.
// Toy data are generated in the browser with kit.rng from the rules in design/07-apps-models.md.
const ID = '07-apps-models';
const LBL = {
  'A>G': 'A to G', 'C>T_nonCpG': 'C to T (not at CpG)', 'C>T_CpG': 'C to T at CpG', 'C>A': 'C to A',
  'C>G': 'C to G', 'A>T': 'A to T', 'A>C': 'A to C', 'C>T_all': 'C to T, all',
};
const SEVEN = ['A>G', 'C>T_nonCpG', 'C>T_CpG', 'C>A', 'C>G', 'A>T', 'A>C'];
const EIGHT = ['C>T_all', 'C>T_nonCpG', 'C>T_CpG', 'A>G', 'C>A', 'C>G', 'A>T', 'A>C'];
const MNAME = ['constant', '3 letters', '5 letters', '7 letters', '9 letters', 'Roulette'];
const WIN = [null, [-1, 1], [-2, 2], [-3, 3], [-4, 4]];
// Drawn noise lines for exhibit 4: a3_summary.json q80_o1 spans 3.45-3.79 and q80_o2 2.96-3.18 (spec, exhibit 4).
const NOISE1 = 3.65, NOISE2 = 3.07;
const off = (v) => (v > 0 ? '+' + v : v < 0 ? '−' + -v : '0');
const logistic = (x) => 1 / (1 + Math.exp(-x));
const range = (a, b) => { const o = []; for (let i = a; i <= b; i++) o.push(i); return o; };

export async function init(root, kit) {
  if (!root) return;
  const { el, fmt } = kit;
  const S = kit.svg;
  const V = (n) => `var(--${n})`;
  let uid = 0;
  let D;
  try {
    const [g22, gcf, mb, sp, fd] = await Promise.all(['germline_chr22', 'germline_confirm', 'chr18_mb', 'splicing', 'findings'].map((f) => kit.loadJson(ID, `data/${f}.json`)));
    D = { g22, gcf, mb, sp, fd };
  } catch (e) {
    root.prepend(el('p', { class: 'sec-error' }, 'The data for this section could not be loaded: ' + e.message));
    return;
  }

  // ---------- small helpers ----------
  function T(x, y, s, a = {}) {
    const { fill, weight, ...rest } = a;
    const st = {}; if (fill) st.fill = fill; if (weight) st.fontWeight = weight;
    return S('text', { x, y, 'font-size': 11, ...rest, style: st, text: String(s) });
  }
  const R = (x, y, w, h, a = {}) => S('rect', { x, y, width: Math.max(0, w), height: Math.max(0, h), ...a });
  const L = (x1, y1, x2, y2, a = {}) => S('line', { x1, y1, x2, y2, stroke: V('line'), ...a });
  const fig = (w, h, title) => S('svg', { viewBox: `0 0 ${w} ${h}`, class: 's7-fig', role: 'img', 'aria-label': title }, S('title', { text: title }));
  const cap = (t) => el('p', { class: 's7-cap' }, t);
  const line = (t) => el('p', { class: 's7-line' }, t);
  const wfmt = (w) => (w >= 1000 ? fmt.int(w) : fmt(w, 1));
  function tabs(host, list) { return kit.optionTabs(host, list.map(([name, render], i) => ({ label: name, render }))); }
  function choice(label, items, initial, onChange) {
    let cur = initial;
    const btns = items.map(([v, l]) => kit.button(l, () => set(v), { 'aria-pressed': String(v === cur) }));
    function set(v, silent) { cur = v; btns.forEach((b, i) => b.setAttribute('aria-pressed', String(items[i][0] === v))); if (!silent) onChange(v); }
    const node = el('div', { class: 's7-group', role: 'group', 'aria-label': label || 'choice' }, label ? el('span', { class: 's7-glabel' }, label) : null, btns);
    return { el: node, btns, get value() { return cur; }, set };
  }
  function check(label, onChange, checked = false) {
    const inp = el('input', { type: 'checkbox' }); inp.checked = checked;
    inp.addEventListener('change', () => onChange(inp.checked));
    return { el: el('label', { class: 's7-check' }, inp, label), input: inp };
  }
  function table(head, rows) {
    return el('table', { class: 's7-t' }, el('thead', {}, el('tr', {}, head.map((h) => el('th', {}, h)))),
      el('tbody', {}, rows.map((r) => el('tr', {}, r.map((c) => el('td', {}, c))))));
  }
  function numbers(head, rows, source) {
    return el('details', { class: 's7-nums' }, el('summary', {}, 'Show the numbers'), el('div', { class: 's7-tw' }, table(head, rows)), el('p', { class: 's7-src' }, 'Source: ' + source));
  }
  function hatch(svgNode, color) {
    const id = `${ID}-hatch-${++uid}`;
    svgNode.append(S('defs', {}, S('pattern', { id, width: 6, height: 6, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' },
      S('line', { x1: 0, y1: 0, x2: 0, y2: 6, stroke: color, 'stroke-width': 2, 'stroke-opacity': 0.55 }))));
    return `url(#${id})`;
  }
  function cssColor(name, fallback) {
    try { return getComputedStyle(root).getPropertyValue('--' + name).trim() || fallback; } catch (e) { return fallback; }
  }

  // P3: unit-square pile. count may be fractional (the last square is drawn part-height).
  function pile(g, o) {
    const { x = 0, y = 0, count = 0, total = 0, perRow = 10, size = 6, gap = 1, fill = V('accent'), up = false, stroke = V('line'), opacity = 1 } = o;
    const n = Math.max(Math.ceil(count), total);
    for (let i = 0; i < n; i++) {
      const r = Math.floor(i / perRow), c = i % perRow;
      const top = up ? y - (r + 1) * (size + gap) : y + r * (size + gap);
      const part = Math.min(1, count - i), xx = x + c * (size + gap);
      if (part > 0) { const h = size * part; g.append(R(xx, up ? top + size - h : top, size, h, { fill, 'fill-opacity': opacity })); }
      else g.append(R(xx + 0.5, top + 0.5, size - 1, size - 1, { fill: 'none', stroke, 'stroke-width': 1 }));
    }
    return Math.ceil(n / perRow) * (size + gap);
  }
  function pileSvg(count, total, perRow, size, gap, fill) {
    const n = Math.max(Math.ceil(count), total, 1), rows = Math.ceil(n / perRow);
    const w = perRow * (size + gap), h = rows * (size + gap);
    const s = S('svg', { viewBox: `0 0 ${w} ${h}`, width: w, height: h, 'aria-hidden': 'true' });
    pile(s, { count, total, perRow, size, gap, fill });
    return s;
  }

  // P1: audit card (HTML).
  function card(o) {
    const co = (k) => (o.callouts ? el('span', { class: 's7-co' }, '①②③④'[k - 1]) : null);
    const row = (k, label, val, body) => el('div', { class: 's7-cr', 'data-row': k },
      el('div', { class: 's7-cl' }, el('span', {}, co(k), label), el('span', { class: 's7-num' }, val)), body);
    const kids = [el('div', { class: 's7-ct' }, o.title)];
    const [h1, N1] = o.o1;
    kids.push(row(1, 'Single positions over the bar', `${h1} of ${N1}`, pileSvg(h1, N1, N1 <= 20 ? N1 : Math.ceil(N1 / 2), 10, 2, V('accent'))));
    if (o.o2) {
      const [h2, M] = o.o2, big = M > 300;
      kids.push(row(2, 'Pairs over the bar', `${h2} of ${M}`, pileSvg(h2, M, big ? 37 : Math.min(M, 38), big ? 3 : 5, 1, V('accent'))));
    }
    if (o.weight != null) {
      const bw = Math.max(1, (200 * o.weight) / (o.wmax || o.weight));
      kids.push(row(3, 'Information (total weight)', wfmt(o.weight), S('svg', { viewBox: '0 0 202 10', width: 202, height: 10, 'aria-hidden': 'true' },
        R(0.5, 1, 201, 8, { fill: 'none', stroke: V('line') }), R(0.5, 1, bw, 8, { fill: V('muted') }))));
    } else if (o.n != null) {
      kids.push(row(3, 'Information', `${fmt.int(o.n)} sites`, el('div', { class: 's7-cl' }, 'weight not stored for this run')));
    }
    if (o.fit != null) kids.push(row(4, 'Ranking score', fmt(o.fit, o.fit > 0.99 ? 3 : 2), null));
    if (o.foot) kids.push(el('div', { class: 's7-cl' }, o.foot));
    return el('div', { class: 's7-card' }, kids);
  }

  // P2: position strip (SVG). Returns an api with draw(state).
  function strip(o) {
    const tiles = o.tiles, n = tiles.length, LM = 50, W = 720 - LM - 40;
    const gap = n > 24 ? 3 : 4, tw = Math.min(o.tileW || 40, (W - gap * (n - 1)) / n);
    const span = n * tw + (n - 1) * gap, x0 = LM + (W - span) / 2;
    const top = o.top ?? 16, barMax = o.barMax ?? 100, per = o.perDecade ?? 50;
    const base = top + barMax, ty = base + 4, th = o.tileH || 22, labY = ty + th + 12;
    const arcY = labY + 20, arcH = o.arcH ?? 0, H = arcY + arcH + 6;
    const svg = fig(720, H, o.title || 'Position strip');
    const xOf = new Map(); tiles.forEach((t, i) => xOf.set(t.pos, x0 + i * (tw + gap) + tw / 2));
    const g = {}; ['zone', 'br', 'axis', 'bars', 'tiles', 'arcs', 'top'].forEach((k) => { g[k] = S('g'); svg.append(g[k]); });
    if (o.label) g.axis.append(T(LM - 40, 11, o.label, { 'font-size': 11, weight: 650 }));
    if (!o.noAxis) {
      g.axis.append(L(x0 - 4, base, x0 + span + 4, base, { stroke: V('muted'), 'stroke-dasharray': '4 3' }));
      g.axis.append(T(x0 + span + 6, base + 3, 'noise', { 'font-size': 9, fill: V('muted') }));
      [[0, '1×'], [1, '10×'], [2, '100×']].forEach(([k, s]) => {
        if (k * per > barMax) return;
        const y = base - k * per;
        g.axis.append(L(LM - 3, y, x0 - 5, y), T(LM - 5, y + 3, s, { 'text-anchor': 'end', 'font-size': 9, fill: V('muted') }));
      });
      const my = base - Math.min(barMax, 2 * per) / 2;
      g.axis.append(T(10, my, 'score ÷ noise line', { 'font-size': 8, fill: V('muted'), 'text-anchor': 'middle', transform: `rotate(-90 10 ${my})` }));
    }
    (o.zones || []).forEach((z) => {
      const xa = xOf.get(z.lo) - tw / 2 - 1, xb = xOf.get(z.hi) + tw / 2 + 1;
      const fill = z.hatch ? hatch(svg, z.color || V('warn')) : z.color || V('warn');
      g.zone.append(R(xa, top - 2, xb - xa, base - top + 2, { fill, 'fill-opacity': z.hatch ? 1 : 0.14 }));
      if (z.label) g.zone.append(T((xa + xb) / 2, top - 5, z.label, { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }));
    });
    tiles.forEach((t) => {
      const x = xOf.get(t.pos) - tw / 2, anchor = t.pos === 0 && o.anchor !== false;
      const r = R(x, ty, tw, th, { rx: 3, fill: t.lock ? V('surface-2') : V('surface'), stroke: anchor ? V('ink') : V('line'), 'stroke-width': anchor ? 2 : 1, 'stroke-dasharray': t.lock ? '3 2' : null });
      if (t.lock) r.append(S('title', { text: 'fixed, not tested' }));
      g.tiles.append(r);
      if (t.letter) g.tiles.append(T(x + tw / 2, ty + th / 2 + 4, t.letter, { 'text-anchor': 'middle', 'font-size': Math.min(13, tw * 0.75), fill: kit.baseColor(t.letter), weight: 700 }));
      const show = n <= 21 || t.pos % 5 === 0 || Math.abs(t.pos) === 1;
      if (show) g.tiles.append(T(x + tw / 2, labY, off(t.pos), { 'text-anchor': 'middle', 'font-size': n > 24 ? 8 : 10, fill: V('muted') }));
    });
    const bh = (s, nz) => Math.max(0, Math.min(barMax, per * Math.log10(s / nz)));
    let prev = new Map(), anim = null;
    function draw(st) {
      if (anim) anim.cancel();
      g.br.replaceChildren(); g.bars.replaceChildren(); g.arcs.replaceChildren(); g.top.replaceChildren();
      if (st.win) {
        const xs = tiles.filter((t) => t.pos >= st.win[0] && t.pos <= st.win[1]).map((t) => xOf.get(t.pos));
        if (xs.length) {
          const xa = Math.min(...xs) - tw / 2 - 3, xb = Math.max(...xs) + tw / 2 + 3;
          g.br.append(R(xa, ty - 3, xb - xa, labY - ty + 6, { rx: 6, fill: V('accent-2'), 'fill-opacity': 0.12, stroke: V('accent-2'), 'stroke-width': 1.5 }),
            T((xa + xb) / 2, labY + 14, st.winLabel || 'the model sees these', { 'text-anchor': 'middle', 'font-size': 10, fill: V('accent-2') }));
        }
      } else if (st.noWinLabel) g.br.append(T(x0 + span / 2, labY + 14, st.noWinLabel, { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
      const bw = Math.max(3, tw * 0.6), next = new Map();
      let big = null;
      for (const b of st.bars || []) {
        const x = xOf.get(b.pos); if (x == null) continue;
        const nz = b.noise || st.noise, under = b.score < nz;
        if (under && !st.stubs) continue;
        const target = under ? 3 : Math.max(3, bh(b.score, nz)), h0 = st.animate ? prev.get(b.pos) || 0 : target;
        const r = R(x - bw / 2, base - h0, bw, h0, { fill: b.hit ? V('accent') : V('muted'), 'fill-opacity': b.hit ? 1 : 0.5 });
        r.append(S('title', { text: `${off(b.pos)}: residual score ${fmt(b.score, 1)}${b.hit ? ', a hit' : under ? ', under the noise line' : ', not a hit'}` }));
        g.bars.append(r); next.set(b.pos, [r, h0, target]);
        if (!under && (!big || b.score / nz > big.score / (big.noise || st.noise))) big = b;
      }
      if (st.largest && big) g.top.append(T(xOf.get(big.pos), base - next.get(big.pos)[2] - 4, `largest: ${off(big.pos)}`, { 'text-anchor': 'middle', 'font-size': 9 }));
      if (st.animate) anim = kit.animate(st.ms || 400, (t) => next.forEach(([r, a, b]) => { const h = a + (b - a) * t; r.setAttribute('y', base - h); r.setAttribute('height', h); }));
      prev = new Map([...next].map(([p, v]) => [p, v[2]]));
      for (const a of st.arcs || []) {
        const xa = xOf.get(a.a), xb = xOf.get(a.b); if (xa == null || xb == null) continue;
        const hgt = Math.max(3, Math.min(arcH - 2, 4 + Math.abs(xb - xa) * 0.22));
        const sw = a.width ?? Math.max(1, Math.min(5, 1 + 2 * Math.log10(a.score / (a.noise || NOISE2))));
        const p = S('path', { d: `M${xa} ${arcY} Q${(xa + xb) / 2} ${arcY + 2 * hgt} ${xb} ${arcY}`, fill: 'none', stroke: a.color || V('accent'), 'stroke-width': sw, 'stroke-dasharray': a.dotted ? '2 3' : null });
        if (a.score != null) p.append(S('title', { text: `pair (${off(a.a)}, ${off(a.b)}): residual score ${fmt(a.score, 1)}` }));
        g.arcs.append(p);
      }
      if (st.extra) st.extra(g.top);
    }
    return { svg, xOf, base, ty, th, labY, arcY, tw, x0, span, top, H, g, draw };
  }
  const germTiles = () => range(-10, 10).map((pos) => ({ pos }));

  // ---------- toy engines ----------
  function fitConst(m, y, N) {
    let c = 0; const p = new Float64Array(N);
    for (let it = 0; it < 30; it++) {
      let g = 0, h = 0;
      for (let i = 0; i < N; i++) { const pi = logistic(m[i] + c); g += y[i] - pi; h += pi * (1 - pi); }
      if (h > 0) c += g / h;
    }
    for (let i = 0; i < N; i++) p[i] = logistic(m[i] + c);
    return p;
  }
  // The toy audit of exhibit 3: band by prediction, centre residuals per band, cell sums S^2/V, shuffle (r,w) within bands.
  function toyAudit({ X, P, N, y, p, group = null, nBands = 8, pairs = false, nShuf = 100, seed = 5 }) {
    const band = new Int32Array(N), nG = group ? 2 : 1, all = range(0, N - 1);
    for (let gk = 0; gk < nG; gk++) {
      const mem = group ? all.filter((i) => group[i] === gk) : all.slice();
      mem.sort((a, b) => p[a] - p[b]);
      mem.forEach((i, rk) => { band[i] = gk * nBands + Math.floor((rk * nBands) / mem.length); });
    }
    const nb = nBands * nG, res = new Float64Array(N), w = new Float64Array(N), sum = new Float64Array(nb), cnt = new Float64Array(nb);
    for (let i = 0; i < N; i++) { res[i] = y[i] - p[i]; sum[band[i]] += res[i]; cnt[band[i]]++; w[i] = p[i] * (1 - p[i]); }
    for (let i = 0; i < N; i++) res[i] -= sum[band[i]] / cnt[band[i]];
    const members = Array.from({ length: nb }, () => []); for (let i = 0; i < N; i++) members[band[i]].push(i);
    const PP = []; if (pairs) for (let a = 0; a < P; a++) for (let b = a + 1; b < P; b++) PP.push([a, b]);
    const nq = PP.length, PA = Int32Array.from(PP.map((q) => q[0])), PB = Int32Array.from(PP.map((q) => q[1]));
    const S1 = new Float64Array(P * 4), V1 = new Float64Array(P * 4), S2 = new Float64Array(nq * 16), V2 = new Float64Array(nq * 16);
    function score(rv, wv) {
      S1.fill(0); V1.fill(0); S2.fill(0); V2.fill(0);
      for (let i = 0; i < N; i++) {
        const ri = rv[i], wi = wv[i], o = i * P;
        for (let j = 0; j < P; j++) { const c = j * 4 + X[o + j]; S1[c] += ri; V1[c] += wi; }
        for (let q = 0; q < nq; q++) { const c = q * 16 + X[o + PA[q]] * 4 + X[o + PB[q]]; S2[c] += ri; V2[c] += wi; }
      }
      const o1 = new Float64Array(P), o2 = new Float64Array(nq);
      for (let c = 0; c < P * 4; c++) if (V1[c] > 0) o1[c >> 2] += (S1[c] * S1[c]) / V1[c];
      for (let q = 0; q < nq; q++) {
        let s = 0; for (let c = q * 16; c < q * 16 + 16; c++) if (V2[c] > 0) s += (S2[c] * S2[c]) / V2[c];
        o2[q] = s - o1[PA[q]] - o1[PB[q]];
      }
      return { o1, o2 };
    }
    const obs = score(res, w), r = kit.rng(seed), m1 = [], m2 = [], rv = new Float64Array(N), wv = new Float64Array(N);
    for (let s = 0; s < nShuf; s++) {
      for (const mem of members) { const sh = r.shuffle(mem); for (let t = 0; t < mem.length; t++) { rv[mem[t]] = res[sh[t]]; wv[mem[t]] = w[sh[t]]; } }
      const sc = score(rv, wv); m1.push(Math.max(...sc.o1)); if (nq) m2.push(Math.max(...sc.o2));
    }
    const q95 = (a) => { const s = a.slice().sort((u, v) => u - v); return s[Math.min(s.length - 1, Math.ceil(0.95 * s.length) - 1)]; };
    let W = 0; for (let i = 0; i < N; i++) W += w[i];
    return { o1: obs.o1, o2: obs.o2, PP, bar1: q95(m1), bar2: nq ? q95(m2) : null, W };
  }

  let T3 = null;
  function toy3Data() {
    if (T3) return T3;
    const OFF = [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6], P = 12, N = 4000;
    const E = { '-1': [0.6, -0.2, -0.6, 0.2], 1: [-0.5, 0.5, 0.3, -0.3], '-2': [0.35, -0.35, 0, 0], 2: [0, 0.3, -0.3, 0],
      '-3': [-0.25, 0, 0.25, 0], 3: [0.3, -0.3, 0, 0], 4: [0, 0, 0.2, -0.2], '-5': [0.2, 0, -0.2, 0] };
    const r = kit.rng(7), X = new Uint8Array(N * P), U = new Float64Array(N);
    for (let i = 0; i < N; i++) { for (let j = 0; j < P; j++) X[i * P + j] = Math.floor(r() * 4); U[i] = r(); }
    const ja = OFF.indexOf(-4), jb = OFF.indexOf(2);
    const eff = (i, k) => { let s = 0; for (let j = 0; j < P; j++) { const e = E[OFF[j]]; if (e && Math.abs(OFF[j]) <= k) s += e[X[i * P + j]]; } return s; };
    const pairE = (i) => (X[i * P + ja] + X[i * P + jb] === 3 ? 0.45 : -0.15); // A.T, T.A, C.G, G.C
    const y = new Uint8Array(N); for (let i = 0; i < N; i++) y[i] = U[i] < logistic(-1.1 + eff(i, 99) + pairE(i)) ? 1 : 0;
    T3 = { OFF, P, N, X, y, E, ja, jb, eff, pairE, fits: [], res: [], promise: null };
    return T3;
  }
  function toy3Fit(k) {
    const d = toy3Data();
    if (!d.fits[k]) { const m = new Float64Array(d.N); for (let i = 0; i < d.N; i++) m[i] = d.eff(i, k) + (k >= 4 ? d.pairE(i) : 0); d.fits[k] = fitConst(m, d.y, d.N); }
    return d.fits[k];
  }
  function toy3All() {
    const d = toy3Data();
    if (d.promise) return d.promise;
    d.promise = new Promise((resolve) => {
      let k = 0;
      const stepFn = () => {
        try { d.res[k] = toyAudit({ X: d.X, P: d.P, N: d.N, y: d.y, p: toy3Fit(k), pairs: true, nShuf: 100, seed: 5 }); } catch (e) { console.error(e); }
        k++;
        if (k <= 4) setTimeout(stepFn, 0); else resolve(d);
      };
      setTimeout(stepFn, 30);
    });
    return d.promise;
  }

  let T8 = null;
  function toy8Data() {
    if (T8) return T8;
    const OFF = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5], P = 10, N = 8000, r = kit.rng(11);
    const X = new Uint8Array(N * P), G = new Uint8Array(N), U = new Float64Array(N);
    const cum = [[0.15, 0.5, 0.85, 1], [0.4, 0.5, 0.6, 1]]; // region 1 (GC-rich), region 2 (AT-rich)
    for (let i = 0; i < N; i++) {
      G[i] = r() < 0.5 ? 1 : 0; // 1 = region 2, AT-rich
      for (let j = 0; j < P; j++) { const x = r(), c = cum[G[i]]; X[i * P + j] = x < c[0] ? 0 : x < c[1] ? 1 : x < c[2] ? 2 : 3; }
      U[i] = r();
    }
    const em1 = [0.6, -0.2, -0.6, 0.2], ep1 = [-0.5, 0.5, 0.3, -0.3], Lt = new Float64Array(N);
    for (let i = 0; i < N; i++) Lt[i] = em1[X[i * P + 4]] + ep1[X[i * P + 5]];
    T8 = { OFF, P, N, X, G, U, Lt, cache: new Map(), fits: new Map() };
    return T8;
  }
  function toy8Fit(delta, model) {
    const d = toy8Data(), key = `${delta.toFixed(2)}|${model}`;
    if (!d.fits.has(key)) {
      const y = new Uint8Array(d.N), m = new Float64Array(d.N);
      for (let i = 0; i < d.N; i++) { y[i] = d.U[i] < logistic(-1.1 + d.Lt[i] + delta * d.G[i]) ? 1 : 0; m[i] = d.Lt[i] + (model === 'R' ? delta * d.G[i] : 0); }
      d.fits.set(key, { y, p: fitConst(m, y, d.N) });
    }
    return d.fits.get(key);
  }
  function toy8Audit(delta, model, mode) {
    const d = toy8Data(), key = `${delta.toFixed(2)}|${model}|${mode}`;
    if (!d.cache.has(key)) {
      const { y, p } = toy8Fit(delta, model);
      d.cache.set(key, toyAudit({ X: d.X, P: d.P, N: d.N, y, p, group: mode === 'within' ? d.G : null, pairs: false, nShuf: 100, seed: 13 }));
    }
    return d.cache.get(key);
  }

  // ---------- exhibit 1: card ----------
  function exCard(host) {
    const c = D.g22.classes['A>C'], nul = c.models[0], b9 = c.models[4];
    tabs(host, [
      ['two cards side by side', (p) => {
        const mk = (title, m) => card({ title, o1: [m.sig_o1, 20], o2: [m.sig_o2, 190], n: c.n_audit, fit: m.auroc, callouts: true });
        const c1 = mk('A model that predicts the same rate everywhere · A to C · chr22', nul), c2 = mk('Baymer 9-mer · A to C · chr22', b9);
        const items = [
          [el('strong', {}, 'Positions tested one at a time. '), '20 squares, one per position from 10 before the mutated base to 10 after. A filled square is a position where the residuals differed between A, C, G and T by more than shuffling explains.'],
          [el('strong', {}, 'Pairs tested. '), '190 squares, one per pair of positions. A filled square is a pair that carries something beyond its two positions taken singly.'],
          [el('strong', {}, 'Information. '), `How much the test had to work with. Here both cards use the same ${fmt.int(c.n_audit)} sites.`],
          [el('strong', {}, 'Ranking score. '), 'Pick one site that is a variant and one that is not. The ranking score is the chance the model gives the variant the higher rate. 0.5 is guessing; 1 is perfect. (This is the AUROC.)'],
        ];
        const legend = el('ol', { class: 's7-legend' }, items.map((t, i) => {
          const li = el('li', { tabindex: 0 }, el('span', { class: 's7-co' }, '①②③④'[i]), ...t);
          const on = (v) => { li.classList.toggle('is-hi', v); [c1, c2].forEach((cc) => cc.querySelectorAll(`[data-row="${i + 1}"]`).forEach((r) => r.classList.toggle('is-hi', v))); };
          li.addEventListener('mouseenter', () => on(true)); li.addEventListener('mouseleave', () => on(false));
          li.addEventListener('focus', () => on(true)); li.addEventListener('blur', () => on(false));
          li.addEventListener('click', () => on(!li.classList.contains('is-hi')));
          return li;
        }));
        p.append(el('div', { class: 's7-cards' }, c1, c2, legend),
          cap(`Two audits of the same held-out sites for A-to-C mutations on chromosome 22. A model that knows nothing leaves ${nul.sig_o1} positions and ${nul.sig_o2} pairs over the bar. The 9-letter model leaves ${b9.sig_o1} and ${b9.sig_o2}. Squares are counts; they do not show which positions.`));
      }],
      ['from sites to card', (p) => {
        const r = kit.rng(3);
        const rows = range(0, 7).map(() => {
          const s = range(0, 8).map(() => 'ACGT'[r.int(4)]); s[4] = 'A';
          const pr = 0.15 + 0.45 * r(), y = r() < pr ? 1 : 0;
          return { seq: s.join(''), p: pr, y, res: y - pr };
        });
        const J = 6; // the highlighted column: position +2
        const tag = (y) => el('span', { class: 's7-tag ' + (y ? 'is-ev' : 'is-no') }, y ? 'variant' : 'not');
        const bar = (v, color, signed) => el('span', { style: { display: 'inline-block', width: `${Math.abs(v) * 60}px`, height: '8px', background: color, opacity: signed && v < 0 ? 0.5 : 1 } });
        const st1 = el('div', { class: 's7-station' }, el('h4', {}, '1 · held-out sites'), rows.map((q) => el('div', { class: 's7-srow' }, kit.seqTiles(q.seq, { highlight: [4] }), tag(q.y))));
        const st2 = el('div', { class: 's7-station' }, el('h4', {}, '2 · prediction and residual'), rows.map((q) => el('div', { class: 's7-srow' },
          el('span', { title: 'model rate' }, bar(q.p, 'var(--muted)')), el('span', { style: { fontFamily: 'var(--mono)' } }, (q.res >= 0 ? '+' : '−') + fmt(Math.abs(q.res), 2)), bar(q.res, q.res >= 0 ? 'var(--accent)' : 'var(--muted)', true))));
        const bins = kit.BASES.map((b) => {
          const mem = rows.filter((q) => q.seq[J] === b), sum = mem.reduce((a, q) => a + q.res, 0);
          return el('div', { class: 's7-srow', style: { flexWrap: 'wrap' } }, el('strong', { style: { color: kit.baseColor(b), minWidth: '1.2em' } }, b),
            el('span', {}, `${mem.length} site${mem.length === 1 ? '' : 's'}, sum ${(sum >= 0 ? '+' : '−') + fmt(Math.abs(sum), 2)}`), bar(sum / 2, sum >= 0 ? 'var(--accent)' : 'var(--muted)', true));
        });
        const st3 = el('div', { class: 's7-station' }, el('h4', {}, '3 · sort by the letter at +2, add up'), rows.map((q) => el('div', { class: 's7-srow' }, kit.seqTiles(q.seq, { highlight: [J], dim: range(0, 8).filter((i) => i !== J) }))), bins);
        const st4 = el('div', { class: 's7-station' }, el('h4', {}, '4 · the card (real numbers)'), card({ title: 'Baymer 9-mer · A to C · chr22', o1: [b9.sig_o1, 20], o2: [b9.sig_o2, 190], n: c.n_audit, fit: b9.auroc }));
        const stations = [st1, st2, st3, st4];
        const grid = el('div', { class: 's7-stations' }, stations);
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), el('span', { class: 's7-small' }, 'Stations 1 to 3 use toy data; the card is real.')));
        const texts = ['Held-out sites: some are variants, some are not.', 'The model gives each a rate. The residual is what happened minus that rate.',
          'For one position, sort the sites by the letter there and add up the residuals in each bin. If the model has missed nothing at this position, the four sums are near zero.',
          'Do that for all 20 positions and all 190 pairs. The card counts how many came out over the bar.'];
        kit.stepper(p, texts.map((text, i) => ({ title: `Station ${i + 1}`, text, enter(stage, k) { if (!grid.parentNode) stage.append(grid); stations.forEach((s, j) => s.classList.toggle('is-off', j > k)); } })));
        p.append(cap('How a pile of held-out sites becomes one audit card. Stations 1 to 3 use toy data; the card is real. The mechanism is set out in full in Auditing any model’s blind spots.'));
      }],
    ]);
    host.append(numbers(['Model', 'single positions (of 20)', 'pairs (of 190)', 'ranking score', 'sites'],
      [['constant', nul.sig_o1, nul.sig_o2, fmt(nul.auroc, 3), fmt.int(c.n_audit)], ['Baymer 9-mer', b9.sig_o1, b9.sig_o2, fmt(b9.auroc, 3), fmt.int(c.n_audit)]], D.g22.source));
  }

  // ---------- exhibit 2: held out ----------
  const SITES = { chr22: [406936, 804977], chr20: [619229, 1857687], chr18: [816437, 2449311] }; // A3_GERMLINE_RESULTS.md header and section 3
  function exHeldout(host) {
    const sq = (n) => Math.round(n / 20000);
    function piles(g, x, y, chr, label, pr = 10, sz = 5) {
      const [v, c] = SITES[chr];
      g.append(T(x, y - 6, label, { 'font-size': 10, weight: 650 }));
      const h1 = pile(g, { x, y, count: sq(v), perRow: pr, size: sz, gap: 1, fill: V('accent') });
      const h2 = pile(g, { x: x + pr * (sz + 1) + 6, y, count: sq(c), perRow: pr, size: sz, gap: 1, fill: V('muted') });
      g.append(T(x, y + Math.max(h1, h2) + 11, `${sq(v)} + ${sq(c)} squares`, { 'font-size': 9, fill: V('muted') }));
    }
    tabs(host, [
      ['chromosome tiles', (p) => {
        const mq = window.matchMedia ? window.matchMedia('(max-width: 520px)') : null;
        const holder = el('div');
        let step = 0;
        function draw() {
          const narrow = !!(mq && mq.matches), cols = narrow ? 11 : 22, tw = narrow ? 52 : 26, gap = narrow ? 10 : 6, th = 40, rowH = 62;
          const x0 = (720 - (cols * tw + (cols - 1) * gap)) / 2, rows = 22 / cols, ty0 = 34;
          const pileY = ty0 + rows * rowH + 30, H = pileY + 110;
          const s = fig(720, H, 'Chromosomes 1 to 22 as equal tiles: odd ones built the model; 22 was the test bed; 20 and 18 were opened once.');
          const hf = hatch(s, V('muted'));
          for (let c = 1; c <= 22; c++) {
            const i = c - 1, x = x0 + (i % cols) * (tw + gap), lift = (c === 22 && step >= 1) || ((c === 20 || c === 18) && step >= 2) ? 8 : 0;
            const y = ty0 + Math.floor(i / cols) * rowH - lift, odd = c % 2 === 1;
            const stroke = c === 22 ? V('accent-2') : c === 20 || c === 18 ? V('accent') : V('line');
            s.append(R(x, y, tw, th, { rx: 5, fill: odd ? V('muted') : V('surface'), 'fill-opacity': odd ? 0.35 : 1, stroke, 'stroke-width': c >= 18 && !odd ? 2 : 1 }));
            if (odd) s.append(R(x, y, tw, th, { rx: 5, fill: hf }));
            s.append(T(x + tw / 2, y + th / 2 + 4, c, { 'text-anchor': 'middle', 'font-size': 11, weight: 650 }));
            if (c === 20 || c === 18) { // envelope glyph, opened at step 3
              const ex = x + tw / 2 - 6, ey = y - 12;
              s.append(R(ex, ey, 12, 8, { fill: V('surface'), stroke: V('accent') }), S('polyline', { points: step >= 2 ? `${ex},${ey} ${ex + 6},${ey - 5} ${ex + 12},${ey}` : `${ex},${ey} ${ex + 6},${ey + 5} ${ex + 12},${ey}`, fill: 'none', stroke: V('accent') }));
            }
          }
          s.append(T(x0, 14, step === 0 ? 'Baymer was built from the shaded chromosomes' : 'chr22: used while developing the audit (teal) · chr20, chr18: opened once, at the end (purple)', { 'font-size': 11, fill: V('muted') }));
          const g = S('g'); s.append(g);
          if (step >= 1) piles(g, 20, pileY, 'chr22', 'chr22 sites');
          if (step >= 2) { piles(g, 260, pileY, 'chr20', 'chr20 sites'); piles(g, 500, pileY, 'chr18', 'chr18 sites'); }
          if (step >= 1) g.append(T(20, H - 4, '1 square = 20,000 sites · purple = rare variants · grey = controls · tiles are not to scale', { 'font-size': 9, fill: V('muted') }));
          holder.replaceChildren(s);
        }
        if (mq && mq.addEventListener) mq.addEventListener('change', draw);
        kit.stepper(p, [
          { title: 'Built from', text: 'Baymer was built from the shaded (odd-numbered) chromosomes.', enter(stage) { step = 0; if (!holder.parentNode) stage.append(holder); draw(); } },
          { title: 'Test bed', text: 'Chromosome 22 was used while the audit was developed.', enter(stage) { step = 1; if (!holder.parentNode) stage.append(holder); draw(); } },
          { title: 'Opened once', text: 'Chromosomes 20 and 18 were opened once, after the method was fixed.', enter(stage) { step = 2; if (!holder.parentNode) stage.append(holder); draw(); } },
        ]);
        p.append(cap('Shaded chromosomes built the model. Chromosome 22 was the test bed. Chromosomes 20 and 18 were opened once, after the method was fixed, to see whether the result happens again. Tiles are not to scale.'));
      }],
      ['three boxes on a timeline', (p) => {
        const s = fig(720, 250, 'A timeline: build the model, develop the audit on chr22, freeze the method, confirm once on chr20 and chr18.');
        s.append(L(20, 40, 700, 40, { stroke: V('muted'), 'stroke-width': 2 }));
        const boxes = [[20, 'Build the model (odd chromosomes)'], [250, 'Develop the audit (chr22)'], [490, 'Confirm once (chr20, chr18)']];
        boxes.forEach(([x, t]) => s.append(R(x, 22, 210, 36, { rx: 6, fill: V('surface'), stroke: V('line') }), T(x + 105, 44, t, { 'text-anchor': 'middle', 'font-size': 11, weight: 650 })));
        range(0, 10).forEach((i) => s.append(R(28 + (i % 6) * 32, 76 + Math.floor(i / 6) * 32, 26, 26, { rx: 4, fill: V('muted'), 'fill-opacity': 0.35 }), T(41 + (i % 6) * 32, 93 + Math.floor(i / 6) * 32, 2 * i + 1, { 'text-anchor': 'middle', 'font-size': 10 })));
        piles(s, 258, 86, 'chr22', 'chr22 sites');
        piles(s, 494, 86, 'chr20', 'chr20', 8, 4); piles(s, 600, 86, 'chr18', 'chr18', 8, 4);
        const lock = S('g', { tabindex: 0, class: 's7-hot' }, S('title', { text: 'After this point nothing in the method was changed.' }),
          R(467, 30, 16, 13, { rx: 2, fill: V('accent'), stroke: V('accent') }), S('path', { d: 'M470 30 v-4 a5 5 0 0 1 10 0 v4', fill: 'none', stroke: V('accent'), 'stroke-width': 2 }));
        s.append(lock, T(475, 72, 'method frozen here', { 'text-anchor': 'middle', 'font-size': 9, fill: V('accent') }));
        s.append(T(20, 244, '1 square = 20,000 sites · purple = rare variants · grey = controls', { 'font-size': 9, fill: V('muted') }));
        p.append(s, cap('Shaded chromosomes built the model. Chromosome 22 was the test bed. Chromosomes 20 and 18 were opened once, after the method was fixed, to see whether the result happens again. Hover the lock for what it means.'));
      }],
    ]);
    host.append(numbers(['Chromosome', 'role', 'rare variants', 'controls', 'total sites'],
      [['odd chromosomes', 'built Baymer', '—', '—', '—'], ...['chr22', 'chr20', 'chr18'].map((c) => [c, c === 'chr22' ? 'test bed' : 'opened once', fmt.int(SITES[c][0]), fmt.int(SITES[c][1]), fmt.int(SITES[c][0] + SITES[c][1])])],
      'A3_GERMLINE_RESULTS.md, header and section 3'));
  }

  // ---------- exhibit 3: window toy ----------
  function exWindowToy(host) {
    const d = toy3Data();
    const KL = ['constant', '3 letters', '5 letters', '7 letters', '9 letters'];
    const widthSlider = (onInput) => kit.slider({ label: 'How many letters the model reads', min: 0, max: 4, step: 1, value: 1, format: (v) => ['none', '3', '5', '7', '9'][v], onInput });
    tabs(host, [
      ['slide the window', (p) => {
        const status = el('p', { class: 's7-status' }, 'Computing the toy audit: 100 shuffles at each of five widths…');
        const st = strip({ tiles: [...d.OFF.slice(0, 6), 0, ...d.OFF.slice(6)].map((pos) => ({ pos })), tileW: 40, tileH: 24, arcH: 30, title: 'Toy data: residual score at each position for a model of the chosen width' });
        const cardHost = el('div');
        let k = 1, truth = false;
        function redraw(anim) {
          const a = d.res[k]; if (!a) return;
          const bars = d.OFF.map((pos, j) => ({ pos, score: a.o1[j], hit: a.o1[j] > a.bar1 }));
          const qi = a.PP.findIndex(([x, y]) => x === d.ja && y === d.jb), pairHit = a.o2[qi] > a.bar2;
          const arcs = [{ a: -4, b: 2, width: pairHit ? 3 : 1, color: pairHit ? V('accent') : V('line'), score: a.o2[qi] }];
          if (truth) arcs.push({ a: -4, b: 2, width: 1.5, dotted: true, color: V('ink') });
          st.draw({ noise: a.bar1, bars, stubs: true, win: k ? [-k, k] : null, noWinLabel: 'the model reads no letters', arcs, animate: anim, ms: 300, largest: true,
            extra: truth ? (g) => Object.keys(d.E).forEach((ps) => g.append(S('circle', { cx: st.xOf.get(+ps), cy: st.ty + st.th - 5, r: 3, fill: V('ink') }, S('title', { text: 'a true effect' })))) : null });
          cardHost.replaceChildren(card({ title: `Toy model · ${KL[k]}`, o1: [a.o1.filter((s) => s > a.bar1).length, 12], o2: [a.o2.filter((s) => s > a.bar2).length, 66], weight: a.W }));
        }
        const sl = widthSlider((v) => { k = v; redraw(true); });
        const tr = check('Show the truth', (v) => { truth = v; redraw(false); });
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), sl.el, tr.el), status, el('div', { class: 's7-row' }, el('div', { class: 's7-grow' }, st.svg), cardHost),
          cap('Toy data. The bracket is what the model reads. Bars are the leftover at each position; the dashed line is the bar from 100 shuffles. Widen the bracket: the leftover inside it drops under the noise line, and the largest bar is always just outside. The arc is a pair effect; it stays until both of its positions are inside. Tick “Show the truth” to see one real effect at −5 that never gets over the line: it is too small for 4,000 sites.'));
        toy3All().then(() => { status.textContent = ''; redraw(false); });
      }],
      ['observed and predicted piles', (p) => {
        let k = 1, j = d.OFF.indexOf(3);
        const holder = el('div');
        const pos = choice('Position', d.OFF.map((o, i) => [i, off(o)]), j, (v) => { j = v; draw(); });
        const sl = widthSlider((v) => { k = v; draw(); });
        function draw() {
          const pr = toy3Fit(k), s = fig(720, 300, 'Toy data: events seen and events predicted, by the letter at one position');
          const base = 240;
          kit.BASES.forEach((b, bi) => {
            let obs = 0, pred = 0;
            for (let i = 0; i < d.N; i++) if (d.X[i * d.P + j] === bi) { obs += d.y[i]; pred += pr[i]; }
            const x = 40 + bi * 172;
            const h1 = pile(s, { x, y: base, count: obs / 5, perRow: 8, size: 6, gap: 1, fill: V('accent'), up: true });
            const h2 = pile(s, { x: x + 62, y: base, count: pred / 5, perRow: 8, size: 6, gap: 1, fill: V('muted'), up: true });
            const ya = base - h1, yb = base - h2, gx = x + 128;
            s.append(L(gx, ya, gx, yb, { stroke: V('ink') }), L(gx - 4, ya, gx + 4, ya, { stroke: V('ink') }), L(gx - 4, yb, gx + 4, yb, { stroke: V('ink') }));
            s.append(T(gx + 6, (ya + yb) / 2 + 4, `${obs - pred >= 0 ? '+' : '−'}${fmt(Math.abs(obs - pred), 0)}`, { 'font-size': 11, weight: 650 }));
            s.append(R(x + 44, base + 8, 22, 22, { rx: 3, fill: kit.baseColor(b) }), T(x + 55, base + 24, b, { 'text-anchor': 'middle', 'font-size': 13, weight: 700, fill: '#fff' }));
            s.append(T(x, base + 46, `seen ${fmt.int(obs)} · expected ${fmt.int(pred)}`, { 'font-size': 10, fill: V('muted') }));
          });
          s.append(T(40, 16, `Letter at position ${off(d.OFF[j])}; model: ${KL[k]}. 1 square = 5 events. Colour: seen. Grey: what the model expected.`, { 'font-size': 11 }));
          holder.replaceChildren(s);
        }
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), sl.el), pos.el, holder,
          cap('Toy data. For one position, the events the model expected (grey) against the events that happened (colour), split by the letter there. If the model reads this position, the piles match. If it does not, they differ, and that difference is the leftover. This simple view skips the banding step the real audit uses.'));
        draw();
      }],
      ['sequence wall', (p) => {
        let k = 1, sorted = true;
        const pick = kit.rng(9).shuffle(range(0, d.N - 1)).slice(0, 200);
        const cv = el('canvas', { class: 's7-wall', width: 400, height: 820, role: 'img', 'aria-label': 'Toy data: 200 sites as rows of coloured letters, sorted by residual' });
        function draw() {
          const ctx = cv.getContext('2d'); if (!ctx) return;
          const pr = toy3Fit(k), col = kit.BASES.map((b) => cssColor('base-' + b, '#888')), ink = cssColor('ink', '#222');
          const rows = sorted ? pick.slice().sort((a, b) => (d.y[b] - pr[b]) - (d.y[a] - pr[a])) : pick;
          ctx.clearRect(0, 0, 400, 820);
          ctx.fillStyle = ink; ctx.font = '11px sans-serif'; ctx.textAlign = 'center';
          const cx = (jj) => 10 + jj * 31 + (jj >= 6 ? 8 : 0);
          d.OFF.forEach((o, jj) => ctx.fillText(off(o), cx(jj) + 15, 13));
          rows.forEach((i, ri) => d.OFF.forEach((o, jj) => {
            ctx.globalAlpha = Math.abs(o) <= k ? 0.25 : 1; ctx.fillStyle = col[d.X[i * d.P + jj]]; ctx.fillRect(cx(jj), 20 + ri * 4, 30, 4);
          }));
          ctx.globalAlpha = 1;
        }
        const sl = widthSlider((v) => { k = v; draw(); });
        const ord = choice('', [[true, 'sorted by residual'], [false, 'unsorted']], true, (v) => { sorted = v; draw(); });
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), sl.el, ord.el), cv,
          cap('Toy data. Each row is a site, sorted so the sites the model most under-predicted are at the top. In a column the model cannot see, one colour gathers at the top. In a column it can see (dimmed), the colours are mixed. With effects this small the gradient is faint: look at +1 and −1 with no letters read.'));
        draw();
      }],
    ]);
    host.append(el('p', { class: 's7-small' }, 'Toy rule: 4,000 sites, 12 positions, true effects at −5, −3, −2, −1, +1, +2, +3, +4 and a pair effect at (−4, +2). The bar is the 95th percentile of the largest score over 100 within-band shuffles. All values are computed in your browser.'));
  }

  // ---------- exhibit 4: ladder ----------
  function ladderStrip(m, k, label) {
    const st = strip({ tiles: germTiles(), barMax: 79, perDecade: 30, arcH: 34, label, title: `Real data, chr22: largest residual scores for ${label}` });
    const n1 = Math.min(m.top_o1.length, m.sig_o1), n2 = Math.min(m.top_o2.length, m.sig_o2);
    return { st, state: { noise: NOISE1, win: WIN[k] || null, noWinLabel: k === 0 ? 'the model reads no letters' : null, largest: true,
      bars: m.top_o1.slice(0, n1).map(([pos, s]) => ({ pos, score: s, hit: true })),
      arcs: m.top_o2.slice(0, n2).map(([a, b, s]) => ({ a, b, score: s, noise: NOISE2 })) }, n1 };
  }
  function miniCount(m) {
    const r = (a, b) => el('div', { class: 's7-cl' }, el('span', {}, a), el('span', { class: 's7-num' }, b));
    return el('div', { class: 's7-card', style: { maxWidth: '180px' } }, r('positions', `${m.sig_o1}/20`), pileSvg(m.sig_o1, 20, 10, 6, 1, V('accent')),
      r('pairs', `${m.sig_o2}/190`), pileSvg(m.sig_o2, 0, 20, 4, 1, V('accent')), r('ranking score', fmt(m.auroc, 3)));
  }
  function exLadder(host) {
    tabs(host, [
      ['staircase of strips', (p) => {
        let cls = 'A>G', stepper = null;
        const pick = choice('Mutation', [['A>G', 'A to G'], ['C>T_nonCpG', 'C to T (not at CpG)'], ['A>C', 'A to C']], cls, (v) => { cls = v; if (stepper) stepper.go(stepper.index); });
        const box = el('div');
        function render(stage, i) {
          if (!box.parentNode) stage.append(box);
          const c = D.g22.classes[cls];
          box.replaceChildren(...range(0, i).map((k) => {
            const m = c.models[k], { st, state, n1 } = ladderStrip(m, k, MNAME[k]);
            st.draw({ ...state, animate: k === i });
            return el('div', { class: 's7-row', style: { marginBottom: '8px' } }, el('div', { class: 's7-grow' }, st.svg,
              line(`${n1} largest residual score${n1 === 1 ? '' : 's'} drawn; ${m.sig_o1} of 20 positions were over the bar in total.`)), miniCount(m));
          }));
        }
        p.append(pick.el, el('div', { class: 's7-row' }, kit.button('Show all', () => stepper && stepper.go(4))));
        stepper = kit.stepper(p, MNAME.slice(0, 5).map((nm, i) => ({ title: `Add letters: ${nm}`, text: i === 0 ? 'A model that predicts the same rate everywhere.' : `Baymer reads ${nm}, centred on the base.`, enter: render })));
        p.append(cap('Real data: held-out chromosome 22. Each row is one Baymer model; the bracket is what it reads. Bars are the largest leftovers by position; arcs are the largest leftover pairs. Reading down, the bracket widens and the largest bar steps outward. Only the largest few scores are stored, so empty tiles are not proof of nothing there.'));
      }],
      ['shrinking piles', (p) => {
        let mode = 'both', mark = false;
        const info = el('p', { class: 's7-status' }, 'Hover a row for its number of sites.');
        const holder = el('div', { class: 's7-tw' });
        function draw() {
          const rows = SEVEN.map((cls) => {
            const c = D.g22.classes[cls], warnRow = mark && (cls === 'C>A' || cls === 'C>G');
            const tr = el('tr', {}, el('td', {}, LBL[cls]), c.models.slice(0, 5).map((m) => el('td', { style: { textAlign: 'left', outline: warnRow && mode !== 'o2' ? '2px solid var(--warn)' : 'none', outlineOffset: '-2px' } },
              mode !== 'o2' ? pileSvg(m.sig_o1, 20, 10, 6, 1, V('accent')) : null, mode === 'both' ? el('br') : null,
              mode !== 'o1' ? pileSvg(m.sig_o2, 0, 10, 4, 1, V('accent')) : null, el('div', { class: 's7-src' }, fmt(m.auroc, 3)))));
            tr.addEventListener('mouseenter', () => { info.textContent = `${LBL[cls]}: ${fmt.int(c.n_audit)} sites, ${fmt.int(c.n_fg)} variants.`; });
            return tr;
          });
          holder.replaceChildren(el('table', { class: 's7-t' }, el('thead', {}, el('tr', {}, el('th', {}, 'Mutation'), MNAME.slice(0, 5).map((m) => el('th', {}, m)))), el('tbody', {}, rows)));
        }
        const tg = choice('Show', [['o1', 'Single positions'], ['o2', 'Pairs'], ['both', 'Both']], mode, (v) => { mode = v; draw(); });
        const ck = check('Mark rows that do not fall', (v) => { mark = v; note.style.display = v ? '' : 'none'; draw(); });
        const note = el('p', { class: 'kit-note', style: { display: 'none' } }, 'C to A and C to G: one large leftover at +1 is present from the 5-letter model upward (score about 250–350).');
        p.append(el('div', { class: 's7-row' }, tg.el, ck.el), note, info, holder,
          cap('Real data: chromosome 22. One square is one hit; upper piles (out of 20) are single positions, lower piles are pairs, and the number is the ranking score. Left to right the model reads more letters. Pair hits end lower in every row. Single-position hits shrink in most rows; C-to-A keeps its own and C-to-G falls only a little. Rows have different numbers of sites, so compare along a row, not between rows.'));
        draw();
      }],
      ['fit climbs, leftover falls', (p) => {
        let cls = 'A>G';
        const holder = el('div');
        function draw() {
          const ms = D.g22.classes[cls].models.slice(0, 5), s = fig(720, 330, `Real data, chr22, ${LBL[cls]}: ranking score and hit counts against model width`);
          const x = (i) => 90 + i * 140, yT = (v) => 130 - ((v - 0.5) / 0.2) * 110, mx = Math.max(...ms.map((m) => Math.max(m.sig_o1, m.sig_o2)), 1), yB = (v) => 300 - (v / mx) * 120;
          s.append(T(20, 16, 'ranking score', { 'font-size': 10, fill: V('muted') }), T(20, 172, 'hits', { 'font-size': 10, fill: V('muted') }), L(70, 130, 680, 130), L(70, 300, 680, 300));
          s.append(S('polyline', { points: ms.map((m, i) => `${x(i)},${yT(m.auroc)}`).join(' '), fill: 'none', stroke: V('muted') }));
          ['sig_o2', 'sig_o1'].forEach((key) => s.append(S('polyline', { points: ms.map((m, i) => `${x(i)},${yB(m[key])}`).join(' '), fill: 'none', stroke: V('accent'), 'stroke-dasharray': key === 'sig_o1' ? '3 3' : null })));
          ms.forEach((m, i) => {
            s.append(S('circle', { cx: x(i), cy: yT(m.auroc), r: 4, fill: V('ink') }), T(x(i), yT(m.auroc) - 8, fmt(m.auroc, 3), { 'text-anchor': 'middle', 'font-size': 10 }));
            s.append(S('circle', { cx: x(i), cy: yB(m.sig_o2), r: 5, fill: V('accent') }), T(x(i) + 8, yB(m.sig_o2) - 4, m.sig_o2, { 'font-size': 10, fill: V('accent') }));
            s.append(S('circle', { cx: x(i), cy: yB(m.sig_o1), r: 5, fill: V('surface'), stroke: V('accent'), 'stroke-width': 2 }), T(x(i) - 8, yB(m.sig_o1) - 4, m.sig_o1, { 'font-size': 10, 'text-anchor': 'end' }));
            s.append(T(x(i), 322, MNAME[i], { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
          });
          s.append(T(680, 172, 'filled: pairs · open: single positions', { 'font-size': 10, 'text-anchor': 'end', fill: V('muted') }));
          holder.replaceChildren(s);
        }
        p.append(choice('Mutation', SEVEN.map((c) => [c, LBL[c]]), cls, (v) => { cls = v; draw(); }).el, holder,
          cap('Real data: chromosome 22. As the model reads more letters its ranking score rises (top) and the number of leftover hits falls (bottom).'));
        draw();
      }],
    ]);
    host.append(numbers(['Mutation', 'sites / variants', ...MNAME.map((m) => m + ': positions, pairs, ranking')],
      SEVEN.map((c) => { const x = D.g22.classes[c]; return [LBL[c], `${fmt.int(x.n_audit)} / ${fmt.int(x.n_fg)}`, ...x.models.map((m) => `${m.sig_o1}, ${m.sig_o2}, ${fmt(m.auroc, 3)}`)]; }), D.g22.source));
  }

  // ---------- exhibit 5: confirm ----------
  const FLAG = { 'chr18|C>T_all|o1': 'stays flat', 'chr18|C>T_nonCpG|o1': 'stays flat', 'chr18|A>C|o1': 'stays flat', 'chr20|C>T_nonCpG|o1': 'barely moves', 'chr18|A>C|o2': 'outlier: 12 pairs left', 'chr18|C>T_CpG|o2': 'ticks up once' };
  const CHRS = ['chr22', 'chr20', 'chr18'];
  const WMAX9 = 90417.4;
  function ladderOf(chr, cls) {
    if (chr === 'chr22') { const c = D.g22.classes[cls]; return { n: c.n_audit, ms: c.models.slice(0, 5), W9: null }; }
    const c = D.gcf.chroms[chr][cls]; return { n: c.n_audit, ms: c.models, W9: c.models[4].total_weight };
  }
  function confirmSentences() {
    let up = 0, fall = 0;
    ['chr20', 'chr18'].forEach((ch) => EIGHT.forEach((cls) => {
      const ms = ladderOf(ch, cls).ms;
      if (ms.every((m, i) => i === 0 || m.auroc > ms[i - 1].auroc)) up++;
      if (ms[4].sig_o2 < ms[1].sig_o2) fall++;
    }));
    return {
      auroc: `Rises at every step in ${up} of 16 unopened ladders.`,
      o2: `Falls from 3 letters to 9 letters in ${fall} of 16; one ticks up once on the way. Chromosome 18 A-to-C still has 12 left.`,
      o1: 'Falls on chromosome 20 for most groupings. Does not fall on chromosome 18 for three of them.',
    };
  }
  function ladderCell(lad, measure) {
    const s = S('svg', { viewBox: '0 0 200 84', class: 's7-fig', 'aria-hidden': 'true' }), cx = (i) => 24 + i * 38, ms = lad.ms;
    if (measure === 'auroc') {
      const y = (v) => 62 - ((v - 0.5) / 0.25) * 54;
      s.append(S('polyline', { points: ms.map((m, i) => `${cx(i)},${y(m.auroc)}`).join(' '), fill: 'none', stroke: V('accent') }));
      ms.forEach((m, i) => s.append(S('circle', { cx: cx(i), cy: y(m.auroc), r: 3, fill: V('accent') })));
      s.append(T(cx(0), y(ms[0].auroc) - 5, fmt(ms[0].auroc, 2), { 'font-size': 9, 'text-anchor': 'middle' }), T(cx(4), y(ms[4].auroc) - 6, fmt(ms[4].auroc, 3), { 'font-size': 9, 'text-anchor': 'middle' }));
    } else {
      const key = measure === 'o2' ? 'sig_o2' : 'sig_o1', per = measure === 'o2' ? 5 : 4, size = measure === 'o2' ? 3 : 4;
      ms.forEach((m, i) => {
        const h = pile(s, { x: cx(i) - (per * (size + 1)) / 2, y: 66, count: m[key], perRow: per, size, gap: 1, up: true, fill: V('accent') });
        if (i === 0 || i === 4) s.append(T(cx(i), 66 - h - 3, m[key], { 'font-size': 9, 'text-anchor': 'middle' }));
      });
    }
    s.append(L(4, 67, 196, 67));
    if (lad.W9 != null) s.append(R(10, 74, 180, 5, { fill: 'none', stroke: V('line') }), R(10, 74, (180 * lad.W9) / WMAX9, 5, { fill: V('muted') }));
    else s.append(T(100, 80, `n = ${fmt.int(lad.n)}`, { 'font-size': 9, 'text-anchor': 'middle', fill: V('muted') }));
    return s;
  }
  function ladderDetail(chr, cls) {
    const lad = ladderOf(chr, cls), ms = lad.ms;
    const txt = `${chr} · ${LBL[cls]} · ranking score ${ms.map((m) => fmt(m.auroc, 3)).join(', ')} · single positions ${ms.map((m) => m.sig_o1).join(', ')} · pairs ${ms.map((m) => m.sig_o2).join(', ')} (constant, 3, 5, 7, 9 letters)`;
    return el('div', { class: 's7-row' }, el('p', { class: 's7-small', style: { flex: '1 1 300px' } }, txt),
      card({ title: `Baymer 9-mer · ${LBL[cls]} · ${chr}`, o1: [ms[4].sig_o1, 20], o2: [ms[4].sig_o2, 190], weight: lad.W9 ?? undefined, wmax: WMAX9, n: lad.W9 == null ? lad.n : undefined, fit: ms[4].auroc }));
  }
  function exConfirm(host) {
    const SENT = confirmSentences();
    tabs(host, [
      ['sixteen small ladders', (p) => {
        let measure = 'o2', col = 2;
        const sum = el('p', { class: 's7-summary' }), grid = el('div', { class: 's7-cgrid' }), detail = el('div', { class: 's7-detail' });
        function draw() {
          sum.textContent = SENT[measure];
          const kids = [el('div', {})];
          CHRS.forEach((ch, ci) => kids.push(el('div', { class: 's7-ch' + (ci !== col ? ' is-hidecol' : '') }, ch, el('small', {}, ci === 0 ? 'test bed' : 'unopened'))));
          EIGHT.forEach((cls) => {
            kids.push(el('div', { class: 's7-rl' }, LBL[cls]));
            CHRS.forEach((ch, ci) => {
              const flag = FLAG[`${ch}|${cls}|${measure}`];
              const cell = el('div', { class: 's7-cell' + (flag ? ' is-warn' : '') + (ci !== col ? ' is-hidecol' : ''), tabindex: 0, role: 'button', 'aria-label': `${ch} ${LBL[cls]}: show numbers` },
                ladderCell(ladderOf(ch, cls), measure), flag ? el('div', { class: 's7-src', style: { color: 'var(--warn)' } }, flag) : null);
              const open = () => detail.replaceChildren(ladderDetail(ch, cls));
              cell.addEventListener('click', open); cell.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); open(); } });
              kids.push(cell);
            });
          });
          grid.replaceChildren(...kids);
        }
        const tg = choice('Measure', [['auroc', 'Ranking score'], ['o2', 'Pair hits'], ['o1', 'Single-position hits']], measure, (v) => { measure = v; draw(); });
        const cp = choice('Chromosome', CHRS.map((c, i) => [i, c]), col, (v) => { col = v; draw(); });
        cp.el.classList.add('s7-chrpick');
        p.append(el('div', { class: 's7-row' }, tg.el, cp.el), sum, grid, el('p', { class: 's7-small' }, 'Under each panel: the 9-letter model’s information (total weight) on a shared scale; chromosome 22 shows its number of sites instead, because its weight is not stored. Click a panel for its numbers.'), detail,
          cap('Real data. Each small panel is one ladder: left to right the model reads more letters (constant, 3, 5, 7, 9). Columns are chromosomes; rows are mutation groupings. Switch the measure to see what repeated and what did not. The unopened chromosomes have several times more sites than chromosome 22, so their piles are taller throughout.'));
        draw();
      }],
      ['one grouping, three chromosomes', (p) => {
        let ci = EIGHT.indexOf('A>C');
        const holder = el('div');
        function draw() {
          const cls = EIGHT[ci], s = fig(720, 250, `Real data: ${LBL[cls]} ladders on chr22, chr20 and chr18`);
          CHRS.forEach((ch, k) => {
            const lad = ladderOf(ch, cls), x0 = 10 + k * 240;
            s.append(T(x0 + 110, 14, `${ch}${k ? ' (unopened)' : ' (test bed)'}`, { 'text-anchor': 'middle', 'font-size': 11, weight: 650 }), L(x0, 186, x0 + 220, 186));
            lad.ms.forEach((m, i) => {
              const cx = x0 + 6 + i * 44;
              pile(s, { x: cx, y: 186, count: m.sig_o1, perRow: 2, size: 8, gap: 1, up: true, fill: V('accent') });
              pile(s, { x: cx + 20, y: 186, count: m.sig_o2, perRow: 3, size: 5, gap: 1, up: true, fill: V('accent'), opacity: 0.55 });
              s.append(T(cx + 18, 198, ['0', '3', '5', '7', '9'][i], { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }), T(cx + 18, 210, fmt(m.auroc, 2), { 'text-anchor': 'middle', 'font-size': 8, fill: V('muted') }));
            });
            if (lad.W9 != null) s.append(R(x0, 222, 220, 6, { fill: 'none', stroke: V('line') }), R(x0, 222, (220 * lad.W9) / WMAX9, 6, { fill: V('muted') }), T(x0, 242, `information ${fmt.int(lad.W9)}`, { 'font-size': 9, fill: V('muted') }));
            else s.append(T(x0, 232, `n = ${fmt.int(lad.n)} sites (weight not stored)`, { 'font-size': 9, fill: V('muted') }));
          });
          holder.replaceChildren(s, el('p', { class: 's7-small' }, 'Solid squares: single positions (2 per row). Paler squares: pairs (3 per row). Numbers under the columns: letters read, then ranking score.'));
        }
        const pk = choice('Mutation', EIGHT.map((c, i) => [i, LBL[c]]), ci, (v) => { ci = v; draw(); });
        p.append(el('ul', { class: 's7-small' }, el('li', {}, 'Ranking score: ' + SENT.auroc), el('li', {}, 'Pair hits: ' + SENT.o2), el('li', {}, 'Single-position hits: ' + SENT.o1)),
          pk.el, el('div', { class: 's7-row' }, kit.button('Next grouping', () => pk.set((ci + 1) % EIGHT.length))), holder,
          cap('Real data. One mutation grouping on three chromosomes. For A-to-C, chromosomes 22 and 20 empty out as the model widens. Chromosome 18 does not.'));
        draw();
      }],
      ['tick sheet', (p) => {
        let sortKey = null;
        const holder = el('div', { class: 's7-tw' });
        const spark = (vals) => { const mx = Math.max(...vals), mn = Math.min(...vals), s = S('svg', { viewBox: '0 0 50 14', width: 50, height: 14, 'aria-hidden': 'true' }); s.append(S('polyline', { points: vals.map((v, i) => `${2 + i * 11.5},${12 - (mx > mn ? ((v - mn) / (mx - mn)) * 10 : 5)}`).join(' '), fill: 'none', stroke: V('accent') })); return s; };
        function draw() {
          let rows = [];
          ['chr20', 'chr18'].forEach((ch) => EIGHT.forEach((cls) => rows.push({ ch, cls, ms: ladderOf(ch, cls).ms })));
          if (sortKey) rows = rows.slice().sort((a, b) => (sortKey === 'fit' ? (b.ms[4].auroc - b.ms[1].auroc) - (a.ms[4].auroc - a.ms[1].auroc) : b.ms[4][sortKey] - a.ms[4][sortKey]));
          const th = (t, k) => { const h = el('th', { class: k ? 'is-sort' : '' }, t); if (k) h.addEventListener('click', () => { sortKey = k; draw(); }); return h; };
          const cell = (txt, vals, flag) => el('td', { class: flag ? 'is-warn' : '' }, txt, ' ', spark(vals));
          holder.replaceChildren(el('table', { class: 's7-t' }, el('thead', {}, el('tr', {}, th('Ladder'), th('Ranking score (3 → 9)', 'fit'), th('Pairs (3 → 9)', 'sig_o2'), th('Single positions (3 → 9)', 'sig_o1'))),
            el('tbody', {}, rows.map(({ ch, cls, ms }) => el('tr', {}, el('td', {}, `${ch} · ${LBL[cls]}`),
              cell(`${fmt(ms[1].auroc, 3)} → ${fmt(ms[4].auroc, 3)}`, ms.slice(1).map((m) => m.auroc), false),
              cell(`${ms[1].sig_o2} → ${ms[4].sig_o2}`, ms.slice(1).map((m) => m.sig_o2), !!FLAG[`${ch}|${cls}|o2`]),
              cell(`${ms[1].sig_o1} → ${ms[4].sig_o1}`, ms.slice(1).map((m) => m.sig_o1), !!FLAG[`${ch}|${cls}|o1`]))))));
        }
        p.append(el('p', { class: 's7-small' }, 'Click a column heading to sort. Flagged cells are in the warning colour.'), holder, cap('Real data: every unopened ladder on one sheet.'));
        draw();
      }],
    ]);
    host.append(numbers(['Ladder', 'sites', '9-letter weight', 'ranking 3→5→7→9', 'positions 0→3→5→7→9', 'pairs 0→3→5→7→9'],
      ['chr20', 'chr18'].flatMap((ch) => EIGHT.map((cls) => { const l = ladderOf(ch, cls); return [`${ch} ${LBL[cls]}`, fmt.int(l.n), wfmt(l.W9), l.ms.slice(1).map((m) => fmt(m.auroc, 3)).join(', '), l.ms.map((m) => m.sig_o1).join(', '), l.ms.map((m) => m.sig_o2).join(', ')]; })),
      D.gcf.source + '; chr22 values from ' + D.g22.source));
  }

  // ---------- exhibit 6: CpG ----------
  function exCpg(host) {
    const c = D.g22.classes['C>T_CpG'], b9 = c.models[4], rl = c.models[5];
    const cpgTiles = () => range(-10, 10).map((pos) => ({ pos, letter: pos === 0 ? 'C' : pos === 1 ? 'G' : null }));
    const cards = () => el('div', { class: 's7-cards' },
      card({ title: 'Baymer 9-mer · C to T at CpG · chr22', o1: [b9.sig_o1, 20], o2: [b9.sig_o2, 190], n: c.n_audit, fit: b9.auroc }),
      card({ title: 'Roulette · C to T at CpG · chr22', o1: [rl.sig_o1, 20], o2: [rl.sig_o2, 190], n: c.n_audit, fit: rl.auroc }));
    tabs(host, [
      ['before and after strips', (p) => {
        const n1 = Math.min(b9.top_o1.length, b9.sig_o1);
        const a = strip({ tiles: cpgTiles(), barMax: 60, perDecade: 50, arcH: 34, label: '9-letter sequence model', title: 'Real data: leftovers for the 9-letter model at CpG sites' });
        a.draw({ noise: b9.q80_o1, win: [-4, 4], bars: b9.top_o1.slice(0, n1).map(([pos, s]) => ({ pos, score: s, hit: true })),
          arcs: b9.top_o2.slice(0, Math.min(b9.top_o2.length, b9.sig_o2)).map(([x, y, s]) => ({ a: x, b: y, score: s, noise: b9.q80_o2 })) });
        const b = strip({ tiles: cpgTiles(), barMax: 60, perDecade: 50, arcH: 10, label: 'Roulette (7 letters plus methylation and other features)', title: 'Real data: no leftovers over the bar for Roulette at CpG sites' });
        b.draw({ noise: rl.q80_o1, win: [-3, 3], bars: [], extra: (g) => {
          const y = b.base + 0; // marker for the largest score, which sits under the noise line
          g.append(L(b.x0, y + 2, b.x0 + b.span, y + 2, { stroke: V('accent-2'), 'stroke-width': 2, 'stroke-dasharray': '1 3' }),
            T(b.x0 + b.span / 2, b.top + 26, `largest score ${fmt(rl.max_F1, 2)}: under the line (${fmt(rl.q80_o1, 2)})`, { 'text-anchor': 'middle', 'font-size': 10, fill: V('accent-2') }));
          g.append(R(590, 2, 24, 18, { rx: 3, fill: V('surface'), stroke: V('accent-2') }), T(602, 15, 'm', { 'text-anchor': 'middle', 'font-size': 12, weight: 700, fill: V('accent-2') }), T(618, 15, '+ methylation', { 'font-size': 10, fill: V('accent-2') }));
        } });
        const wa = el('div', {}, a.svg, line(`${n1} largest of ${b9.sig_o1} single-position hits drawn; ${b9.sig_o2} of 190 pairs over the bar.`));
        const wb = el('div', {}, b.svg, line('0 of 20 positions and 0 of 190 pairs over the bar.'));
        [wa, wb].forEach((w) => { w.style.transition = 'opacity 0.4s'; });
        const view = choice('View', [['both', 'Both strips'], ['seq', 'Sequence only'], ['meth', 'Sequence + methylation']], 'both', (v) => {
          const show = (w, on) => { if (kit.reducedMotion()) { w.style.display = on ? '' : 'none'; return; } if (on) { w.style.display = ''; requestAnimationFrame(() => { w.style.opacity = 1; }); } else { w.style.opacity = 0; setTimeout(() => { if (w.style.opacity === '0') w.style.display = 'none'; }, 400); } };
          show(wa, v !== 'meth'); show(wb, v !== 'seq');
        });
        p.append(view.el, el('div', { class: 's7-row' }, el('div', { class: 's7-grow' }, wa, wb), cards()),
          cap(`Real data: C-to-T at CpG sites, chromosome 22. With sequence alone, leftovers remain far from the mutated base. Given methylation, none remain and the ranking score rises from ${fmt(b9.auroc, 2)} to ${fmt(rl.auroc, 2)}. Noise lines here are each audit’s own (${fmt(b9.q80_o1, 2)} and ${fmt(rl.q80_o1, 2)}).`));
      }],
      ['the hidden tag', (p) => {
        const r = kit.rng(21), meth = r.shuffle([...Array(16).fill(true), ...Array(8).fill(false)]);
        const rows = meth.map((m, i) => {
          const pGC = m ? 0.4 : 0.7;
          const s = range(0, 10).map((j) => (j === 5 ? 'C' : j === 6 ? 'G' : r() < pGC ? (r() < 0.5 ? 'C' : 'G') : (r() < 0.5 ? 'A' : 'T'))).join('');
          return { i, m, s, y: r() < (m ? 0.6 : 0.15) };
        });
        const list = el('div'), msg = el('p', { class: 's7-small' });
        let shown = false;
        function draw() {
          const ord = shown ? [...rows.filter((q) => q.m), ...rows.filter((q) => !q.m)] : rows;
          const kids = [];
          ord.forEach((q, k) => {
            if (shown && (k === 0 || k === 16)) kids.push(el('div', { class: 's7-src' }, k === 0 ? 'methylated' : 'not methylated'));
            kids.push(el('div', { class: 's7-srow' }, el('span', { style: { width: '1.2em', color: 'var(--accent-2)' }, title: q.m ? 'methylated' : 'not methylated' }, shown ? (q.m ? '⚑' : '⚐') : ''),
              kit.seqTiles(q.s, { highlight: [5, 6] }), el('span', { style: { color: 'var(--accent)' }, title: q.y ? 'mutated' : '' }, q.y ? '●' : '')));
          });
          list.replaceChildren(...kids);
          msg.textContent = shown ? `Mutated rows: ${rows.filter((q) => q.m && q.y).length} of 16 methylated, ${rows.filter((q) => !q.m && q.y).length} of 8 not.` : 'A sequence-only model sees the letters. One explanation for where the real leftovers sit is that GC-rich flanks hint that a site is unmethylated, so far-away letters carry leftover.';
        }
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), kit.button('Reveal methylation', () => { shown = true; draw(); }), kit.button('Hide', () => { shown = false; draw(); })),
          el('div', { class: 's7-row' }, el('div', { class: 's7-grow' }, list, msg), cards()),
          cap('Toy rows on the left show the idea: the thing that matters is a tag the letters only hint at. Real audit cards on the right show the result. A dot marks a row that mutated.'));
        draw();
      }],
    ]);
    host.append(numbers(['Model', 'positions (of 20)', 'pairs (of 190)', 'ranking score', 'largest position score', 'largest pair score'],
      [['Baymer 9-mer', b9.sig_o1, b9.sig_o2, fmt(b9.auroc, 3), fmt(b9.max_F1, 2), fmt(b9.max_F2, 2)], ['Roulette', rl.sig_o1, rl.sig_o2, fmt(rl.auroc, 3), fmt(rl.max_F1, 2), fmt(rl.max_F2, 2)]], D.g22.source + ' (C>T_CpG, n_audit 44,077, 38,928 variants)'));
  }

  // ---------- exhibit 7: rounding ----------
  const TICKS = range(0, 5).map((k) => 1.1 ** k);
  const nearestTick = (v) => TICKS.reduce((a, t) => (Math.abs(Math.log(v / t)) < Math.abs(Math.log(v / a)) ? t : a), 1);
  function dragX(svgNode, onX) {
    const toX = (e) => { const pt = svgNode.createSVGPoint(); pt.x = e.clientX; pt.y = e.clientY; const m = svgNode.getScreenCTM(); return m ? pt.matrixTransform(m.inverse()).x : null; };
    let down = false;
    svgNode.addEventListener('pointerdown', (e) => { down = true; try { svgNode.setPointerCapture(e.pointerId); } catch (er) { /* ignore */ } const x = toX(e); if (x != null) onX(x); });
    svgNode.addEventListener('pointermove', (e) => { if (!down && e.pointerType !== 'mouse') return; if (!down && !svgNode.dataset.hover) return; const x = toX(e); if (x != null) onX(x); });
    svgNode.addEventListener('pointerup', () => { down = false; });
    svgNode.addEventListener('pointercancel', () => { down = false; });
  }
  function exRounding(host) {
    tabs(host, [
      ['the ruler', (p) => {
        let v = 1.14;
        const s = fig(720, 180, 'A ruler of relative rate from 1.00 to 1.50, with Roulette’s rate values about 10% apart');
        s.style.touchAction = 'none';
        const X = (r) => 60 + ((r - 1) / 0.5) * 620, inv = (x) => Math.max(1, Math.min(1.5, 1 + ((x - 60) / 620) * 0.5));
        s.append(L(60, 90, 680, 90, { stroke: V('ink'), 'stroke-width': 2 }));
        TICKS.forEach((t) => s.append(L(X(t), 60, X(t), 90, { stroke: V('ink'), 'stroke-width': 2 }), T(X(t), 54, fmt(t, 2) + '×', { 'text-anchor': 'middle', 'font-size': 10 })));
        s.append(T(60, 30, 'Roulette’s rate values: about 10% apart', { 'font-size': 11, weight: 650 }));
        range(0, 59).forEach((i) => s.append(L(X(1 + (i * 0.5) / 59), 90, X(1 + (i * 0.5) / 59), 102, { stroke: V('muted'), 'stroke-width': 0.6 })));
        s.append(T(60, 118, 'Baymer 9-letter: about 54,000 values (texture, not a count)', { 'font-size': 10, fill: V('muted') }));
        s.append(L(X(1), 140, X(1.05), 140, { stroke: V('warn'), 'stroke-width': 6, 'stroke-opacity': 0.4 }), L(X(1), 140, X(1.02), 140, { stroke: V('warn'), 'stroke-width': 6 }),
          T(X(1.055), 144, 'size of the leftovers: 2–5%', { 'font-size': 10, fill: V('warn') }));
        const dyn = S('g'); s.append(dyn);
        const out = el('p', { class: 's7-summary', 'aria-live': 'polite' });
        function draw() {
          const t = nearestTick(v), err = Math.abs(v / t - 1);
          dyn.replaceChildren(S('path', { d: `M${X(v)} 72 L${X(v) - 7} 62 L${X(v) + 7} 62 Z`, fill: V('accent') }), L(X(v), 66, X(v), 104, { stroke: V('accent'), 'stroke-width': 2 }),
            T(X(v), 172, `true rate ${fmt(v, 3)}×`, { 'text-anchor': 'middle', 'font-size': 10, fill: V('accent') }),
            S('path', { d: `M${X(v)} 80 V76 H${X(t)} V80`, fill: 'none', stroke: V('accent-2'), 'stroke-width': 2 }));
          out.textContent = `Nearest published value: ${fmt(t, 2)}×. Rounding error: ${fmt.pct(err)}.`;
        }
        const sl = kit.slider({ label: 'True rate', min: 1, max: 1.5, step: 0.005, value: v, format: (x) => fmt(x, 3) + '×', onInput: (x) => { v = x; draw(); } });
        dragX(s, (x) => { v = Math.round(inv(x) / 0.005) * 0.005; sl.set(v); draw(); });
        p.append(sl.el, out, s, cap(`Drag the marker or slide the true rate. Rounding to the nearest published value moves it by up to about 5 per cent (the largest possible is ${fmt.pct(Math.sqrt(1.1) - 1)}). The leftovers in question are 2 to 5 per cent. They cannot be told apart from rounding.`));
        draw();
      }],
      ['staircase', (p) => {
        let v = 1.14;
        const s = fig(720, 330, 'Published rate against true rate: a staircase with the rounding gap shaded');
        s.style.touchAction = 'none';
        const X = (r) => 80 + ((r - 1) / 0.5) * 560, Y = (r) => 290 - ((r - 1) / 0.5) * 260, inv = (x) => Math.max(1, Math.min(1.5, 1 + ((x - 80) / 560) * 0.5));
        s.append(L(80, 290, 640, 290, { stroke: V('ink') }), L(80, 290, 80, 20, { stroke: V('ink') }), T(360, 320, 'true rate', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }), T(20, 24, 'published rate', { 'font-size': 10, fill: V('muted') }));
        [1, 1.1, 1.2, 1.3, 1.4, 1.5].forEach((r) => s.append(T(X(r), 304, fmt(r, 1) + '×', { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }), T(74, Y(r) + 3, fmt(r, 1) + '×', { 'text-anchor': 'end', 'font-size': 9, fill: V('muted') })));
        const pts = range(0, 200).map((i) => 1 + (i * 0.5) / 200);
        s.append(S('path', { d: `M${pts.map((r) => `${X(r)},${Y(nearestTick(r))}`).join(' L')} L${pts.slice().reverse().map((r) => `${X(r)},${Y(r)}`).join(' L')} Z`, fill: V('warn'), 'fill-opacity': 0.3 }));
        s.append(S('polyline', { points: pts.map((r) => `${X(r)},${Y(r)}`).join(' '), fill: 'none', stroke: V('muted'), 'stroke-dasharray': '4 3' }));
        s.append(S('polyline', { points: pts.map((r) => `${X(r)},${Y(nearestTick(r))}`).join(' '), fill: 'none', stroke: V('ink'), 'stroke-width': 2 }));
        s.append(R(560, Y(1.1) - (Y(1.0) - Y(1.05)), 10, Y(1.0) - Y(1.05), { fill: V('accent-2'), 'fill-opacity': 0.5 }), T(574, Y(1.1) - 6, '5%', { 'font-size': 10, fill: V('accent-2') }));
        const dyn = S('g'); s.append(dyn);
        const out = el('p', { class: 's7-summary', 'aria-live': 'polite' });
        function draw() {
          const t = nearestTick(v);
          dyn.replaceChildren(L(X(v), 290, X(v), Math.min(Y(v), Y(t)), { stroke: V('accent'), 'stroke-dasharray': '2 2' }), L(X(v), Y(v), X(v), Y(t), { stroke: V('accent'), 'stroke-width': 3 }), S('circle', { cx: X(v), cy: Y(t), r: 4, fill: V('accent') }));
          out.textContent = `True ${fmt(v, 3)}× is published as ${fmt(t, 2)}×: a gap of ${fmt.pct(Math.abs(v / t - 1))}.`;
        }
        dragX(s, (x) => { v = inv(x); draw(); });
        s.dataset.hover = '1';
        p.append(out, s, cap('A rounded rate is a staircase. The shaded gap is error the model adds by rounding. It is as large as the leftovers the audit finds. Hover or drag along the chart to read off the gap.'));
        draw();
      }],
    ]);
  }

  // ---------- exhibit 8: stand-in toy ----------
  function exStandin(host) {
    const d = toy8Data();
    const sliderFor = (get, set, onDone) => {
      let tmr = null;
      return kit.slider({ label: 'Extra rate in the AT-rich region', min: 0, max: 0.8, step: 0.05, value: get(), format: (x) => fmt(x, 2), onInput: (x) => { set(Math.round(x * 20) / 20); clearTimeout(tmr); tmr = setTimeout(onDone, 150); } });
    };
    tabs(host, [
      ['two regions, one strip', (p) => {
        let delta = 0.5, model = 'S', mode = 'all';
        const ribbon = fig(720, 96, 'Toy genome: a GC-rich half and an AT-rich half with a higher rate');
        const band = S('g'); ribbon.append(band);
        range(0, 39).forEach((i) => ribbon.append(R(2 + i * 18, 60, 16, 22, { rx: 2, fill: kit.baseColor(i < 20 ? (i % 2 ? 'G' : 'C') : (i % 2 ? 'T' : 'A')), 'fill-opacity': 0.25 })));
        ribbon.append(T(180, 94, 'GC-rich region', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }), T(540, 94, 'AT-rich region', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
        const sample = (gk) => range(0, d.N - 1).filter((i) => d.G[i] === gk).slice(0, 12).map((i) => el('div', { class: 's7-srow' }, kit.seqTiles(range(0, 9).map((j) => 'ACGT'[d.X[i * d.P + j]]).join(''))));
        const rows = el('div', { class: 's7-row' }, el('div', {}, el('div', { class: 's7-src' }, 'GC-rich region: 12 sites'), sample(0)), el('div', {}, el('div', { class: 's7-src' }, 'AT-rich region: 12 sites'), sample(1)));
        const st = strip({ tiles: [-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5].map((pos) => ({ pos })), tileW: 40, arcH: 0, title: 'Toy data: residual score at each position' });
        const cardHost = el('div'), status = el('p', { class: 's7-status' });
        function draw(anim) {
          band.replaceChildren(R(362, 56 - (44 * delta) / 0.8, 358, (44 * delta) / 0.8, { fill: V('accent'), 'fill-opacity': 0.3 }), T(540, 52 - (44 * delta) / 0.8, delta > 0 ? 'higher rate here (not caused by the letters)' : 'no extra rate', { 'text-anchor': 'middle', 'font-size': 10 }));
          status.textContent = 'Computing 100 shuffles…';
          setTimeout(() => {
            const a = toy8Audit(delta, model, mode);
            status.textContent = '';
            st.draw({ noise: a.bar1, stubs: true, win: [-1, 1], animate: anim, ms: 300, bars: d.OFF.map((pos, j) => ({ pos, score: a.o1[j], hit: a.o1[j] > a.bar1 })) });
            cardHost.replaceChildren(card({ title: `Toy · ${model === 'S' ? 'letters only' : 'letters + region'} · ${mode === 'all' ? 'all sites together' : 'within each region'}`, o1: [a.o1.filter((s) => s > a.bar1).length, 10], weight: a.W }));
          }, 20);
        }
        const sl = sliderFor(() => delta, (x) => { delta = x; }, () => draw(true));
        const mc = choice('Model knows', [['S', 'letters only'], ['R', 'letters + region']], model, (v) => { model = v; draw(true); });
        const ac = choice('Audit', [['all', 'all sites together'], ['within', 'within each region separately']], mode, (v) => { mode = v; draw(true); });
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), sl.el), mc.el, ac.el, ribbon, rows, status, el('div', { class: 's7-row' }, el('div', { class: 's7-grow' }, st.svg), cardHost),
          cap('Toy data. Nothing in this toy makes the letters at −5 or +4 matter. Yet every position shows a leftover, because the letters are a clue to the region and the region is what matters. Tell the model the region, or audit within regions, and the leftovers go.'));
        draw(false);
      }],
      ['sorting bins', (p) => {
        let delta = 0.5, model = 'S', j = d.OFF.indexOf(4), colour = true;
        const holder = el('div');
        function draw() {
          const { y, p: pr } = toy8Fit(delta, model), s = fig(720, 250, `Toy data: sites sorted by the letter at ${off(d.OFF[j])}`);
          kit.BASES.forEach((b, bi) => {
            const mem = []; for (let i = 0; i < d.N; i++) if (d.X[i * d.P + j] === bi) mem.push(i);
            const x0 = 18 + bi * 176;
            mem.slice(0, 400).forEach((i, k) => s.append(S('circle', { cx: x0 + 4 + (k % 20) * 7.5, cy: 30 + Math.floor(k / 20) * 7.5, r: 2.6,
              fill: colour && d.G[i] ? V('accent-2') : V('muted'), 'fill-opacity': colour && d.G[i] ? 0.9 : 0.45, stroke: y[i] ? V('accent') : 'none', 'stroke-width': 1.3 })));
            let at = 0, seen = 0, pred = 0; mem.forEach((i) => { at += d.G[i]; seen += y[i]; pred += pr[i]; });
            s.append(R(x0 + 64, 2, 20, 20, { rx: 3, fill: kit.baseColor(b) }), T(x0 + 74, 17, b, { 'text-anchor': 'middle', 'font-size': 12, weight: 700, fill: '#fff' }));
            s.append(T(x0, 196, `AT-rich share ${fmt.pct(at / mem.length, 0)}`, { 'font-size': 10 }), T(x0, 212, `events seen ${fmt.int(seen)}`, { 'font-size': 10, fill: V('accent') }), T(x0, 228, `predicted ${fmt.int(pred)}`, { 'font-size': 10, fill: V('muted') }));
          });
          s.append(T(18, 246, 'Dots: the first 400 sites in each bin. Ring: the site mutated. Numbers: all sites in the bin.', { 'font-size': 9, fill: V('muted') }));
          holder.replaceChildren(s);
        }
        const sl = sliderFor(() => delta, (x) => { delta = x; }, draw);
        const pos = choice('Position', d.OFF.map((o, i) => [i, off(o)]), j, (v) => { j = v; draw(); });
        const mc = choice('Model knows', [['S', 'letters only'], ['R', 'letters + region']], model, (v) => { model = v; draw(); });
        const cc = choice('', [[true, 'Colour by region'], [false, 'Hide region']], colour, (v) => { colour = v; draw(); });
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), sl.el), pos.el, mc.el, cc.el, holder,
          cap('Toy data. Sort the sites by the letter at one position. The A and T bins hold more sites from the AT-rich region (teal), so they hold more mutations than the letters-only model expects. Hide the region colours and all you see is a leftover that lines up with the letter.'));
        draw();
      }],
    ]);
    host.append(el('p', { class: 's7-small' }, 'Toy rule: 8,000 sites in two regions with different letter make-up; only −1 and +1 have letter effects; the AT-rich region has an extra rate set by the slider. Shuffle bars are the 95th percentile of the largest score over 100 within-band shuffles (seed 13). Computed in your browser.'));
  }

  // ---------- exhibit 9: chromosome 18 ----------
  const SUBS = [['all', 'All megabases'], ['high', 'GC-rich only'], ['mid', 'Middle'], ['low', 'GC-poor only'], ['drop', 'Drop the most extreme'], ['strat', 'Audit within each megabase']];
  const WMB = 25998.8; // shared weight scale: chr18 all megabases (a3_chr18_diagnostic.json baseline_distal.W)
  function inSub(row, key, cd) {
    const gc = row[3];
    if (key === 'high') return gc >= 0.41; if (key === 'mid') return gc >= 0.36 && gc < 0.41; if (key === 'low') return gc < 0.36;
    if (key === 'drop') return !cd.subsets.drop.dropped_mbs.includes(row[0]);
    return true;
  }
  function subCard(chr, key) {
    const cd = D.mb[chr], s = cd.subsets[key], lbl = SUBS.find((x) => x[0] === key)[1];
    const nm = s.n_mbs ?? (key === 'drop' ? cd.n_mbs - s.dropped_mbs.length : cd.n_mbs);
    const foot = `${nm} megabases · ${fmt.int(s.n)} sites${s.fg_rate ? ' · variant fraction ' + fmt.pct(s.fg_rate) : ''}${key === 'strat' ? ' · compared within each megabase' : ''}${key === 'drop' ? ` · dropped ${s.dropped_mbs.join(', ')}` : ''}`;
    return card({ title: `${chr} · A to C · 9 letters · ${lbl}`, o1: [s.sig_o1, 20], o2: [s.sig_o2, 190], weight: s.W, wmax: WMB, foot });
  }
  function refCard() { const c = D.g22.classes['A>C'], m = c.models[4]; return card({ title: 'chromosome 22, all sites (reference)', o1: [m.sig_o1, 20], o2: [m.sig_o2, 190], n: c.n_audit }); }
  function mbTip(r) { return `Megabase ${r[0]}: ${fmt.int(r[1])} sites. Variants seen ${fmt.int(r[2])}; predicted ${fmt.int(Math.round(r[1] * r[5]))}. GC ${fmt.pct(r[3], 0)}.`; }
  function mbControls(p, draw) {
    const state = { chr: 'chr18', sub: 'all' };
    const sc = choice('Audit', SUBS.map(([k, l]) => [k, l]), 'all', (v) => { state.sub = v; draw(); });
    const cc = choice('Chromosome', [['chr18', 'chr18'], ['chr20', 'chr20']], 'chr18', (v) => { state.chr = v; draw(); });
    const cards = el('div', { class: 's7-cards' }), tip = el('p', { class: 's7-status', 'aria-live': 'polite' }, 'Hover or focus a megabase for its numbers.');
    p.append(cc.el, sc.el);
    return { state, cards, tip, sc, setCards() { cards.replaceChildren(subCard(state.chr, state.sub), refCard()); } };
  }
  function exChr18(host) {
    tabs(host, [
      ['megabase ribbon with subset buttons', (p) => {
        const holder = el('div');
        const ctl = mbControls(p, draw);
        function draw() {
          const cd = D.mb[ctl.state.chr], rows = cd.mbs, s = fig(720, 300, `Real data: A-to-C variants along ${ctl.state.chr}, one tile per megabase`);
          const y1 = (gc) => 110 - ((gc - 0.28) / 0.32) * 80;
          s.append(T(10, 20, 'GC content (dashed: 0.36, GC-poor below; 0.41, GC-rich above)', { 'font-size': 10, weight: 650 }), T(10, 132, 'variants against prediction (standard errors)', { 'font-size': 10, weight: 650 }));
          [[0.36, '0.36'], [0.41, '0.41']].forEach(([g, t]) => s.append(L(14, y1(g), 666, y1(g), { stroke: V('muted'), 'stroke-dasharray': '3 3' }), T(670, y1(g) + 3, t, { 'font-size': 9, fill: V('muted') })));
          s.append(L(14, 220, 666, 220, { stroke: V('ink') }));
          rows.forEach((r, i) => {
            const x = 18 + i * 17, inS = inSub(r, ctl.state.sub, cd);
            const g = S('g', { opacity: inS ? 1 : 0.2, tabindex: 0, class: 's7-hot' }, S('title', { text: mbTip(r) }));
            g.append(R(x, 30, 15, 230, { fill: 'transparent' }), R(x, y1(r[3]), 15, 110 - y1(r[3]), { fill: V('muted') }));
            const h = 5 * Math.abs(r[6]);
            g.append(R(x, r[6] >= 0 ? 220 - h : 220, 15, h, { fill: r[6] >= 0 ? V('accent') : V('accent-2') }));
            if (r[0] % 5 === 0) g.append(T(x + 7.5, 272, r[0], { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }));
            const showTip = () => { ctl.tip.textContent = mbTip(r); };
            g.addEventListener('mouseenter', showTip); g.addEventListener('focus', showTip);
            s.append(g);
          });
          if (ctl.state.chr === 'chr18') {
            const xs = (mbn) => 18 + rows.findIndex((r) => r[0] === mbn) * 17;
            [[65, 67], [71, 71]].forEach(([a, b]) => s.append(S('path', { d: `M${xs(a)} 146 V140 H${xs(b) + 15} V146`, fill: 'none', stroke: V('ink') })));
            s.append(T(xs(65) - 4, 136, '30–34% variants, 25% predicted', { 'text-anchor': 'end', 'font-size': 9 }));
          }
          s.append(T(360, 292, `position along ${ctl.state.chr === 'chr18' ? 'chromosome 18' : 'chromosome 20'}, millions of bases`, { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
          holder.replaceChildren(s);
          ctl.setCards();
        }
        p.append(ctl.tip, holder, ctl.cards, cap('Real data: A-to-C variants on the far half of chromosome 18, one tile per million bases. Top: how GC-rich each megabase is. Bottom: how far the variant count is from the 9-letter model’s prediction (up: more variants than predicted). Where GC is low the bars tend to point up. Choose a subset to audit only those megabases. The card shows its hits and how much information that subset holds; a smaller subset has less information, so some drop in hits is expected from that alone.'));
        draw();
      }],
      ['seen and predicted piles', (p) => {
        let order = 'pos';
        const holder = el('div');
        const ctl = mbControls(p, draw);
        const oc = choice('Order', [['pos', 'along the chromosome'], ['gc', 'from GC-poor to GC-rich']], order, (v) => { order = v; draw(); });
        function draw() {
          const cd = D.mb[ctl.state.chr], rows = order === 'gc' ? cd.mbs.slice().sort((a, b) => a[3] - b[3]) : cd.mbs;
          const s = fig(720, 250, `Real data: variants predicted and seen per megabase on ${ctl.state.chr}`);
          rows.forEach((r, i) => {
            const x = 18 + i * 18, g = S('g', { opacity: inSub(r, ctl.state.sub, cd) ? 1 : 0.2, tabindex: 0, class: 's7-hot' }, S('title', { text: mbTip(r) }));
            pile(g, { x, y: 200, count: (r[1] * r[5]) / 100, perRow: 1, size: 7, gap: 1, up: true, fill: V('muted') });
            pile(g, { x: x + 8, y: 200, count: r[2] / 100, perRow: 1, size: 7, gap: 1, up: true, fill: V('accent') });
            if (i % 5 === 0) g.append(T(x + 8, 214, order === 'gc' ? fmt.pct(r[3], 0) : r[0], { 'text-anchor': 'middle', 'font-size': 8, fill: V('muted') }));
            const showTip = () => { ctl.tip.textContent = mbTip(r); };
            g.addEventListener('mouseenter', showTip); g.addEventListener('focus', showTip);
            s.append(g);
          });
          s.append(L(14, 201, 712, 201, { stroke: V('ink') }), T(360, 232, order === 'gc' ? 'megabases from GC-poor (left) to GC-rich (right); labels are GC content' : 'megabase position (millions of bases)', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }),
            T(14, 14, '1 square = 100 variants · grey: predicted · colour: seen', { 'font-size': 10, fill: V('muted') }));
          holder.replaceChildren(s);
          ctl.setCards();
        }
        p.append(oc.el, ctl.tip, holder, ctl.cards, cap('Real data. For each megabase, variants the model predicted (grey) and variants seen (colour). Reorder from GC-poor to GC-rich: the megabases with more variants than predicted gather at the GC-poor end, with exceptions.'));
        draw();
      }],
      ['scatter', (p) => {
        let overlay = false, sub = 'all';
        const holder = el('div'), cards = el('div', { class: 's7-cards' });
        const X = (g) => 60 + ((g - 0.28) / 0.32) * 640, Y = (z) => 260 - ((z + 8) / 23) * 240;
        function draw() {
          const s = fig(720, 300, 'Real data: each chr18 megabase as a dot, GC content against variants relative to prediction');
          [[0.28, 0.36, 'low'], [0.36, 0.41, 'mid'], [0.41, 0.6, 'high']].forEach(([a, b, k]) => {
            const rct = R(X(a), 20, X(b) - X(a), 240, { fill: k === sub ? V('accent-2') : V('surface-2'), 'fill-opacity': k === sub ? 0.18 : 0.6, class: 's7-hot', tabindex: 0 });
            rct.append(S('title', { text: 'Audit only these megabases (click again for all)' }));
            const go = () => { sub = sub === k ? 'all' : k; draw(); };
            rct.addEventListener('click', go); rct.addEventListener('keydown', (e) => { if (e.key === 'Enter') go(); });
            s.append(rct, T((X(a) + X(b)) / 2, 34, k === 'low' ? 'GC-poor' : k === 'mid' ? 'middle' : 'GC-rich', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
          });
          s.append(L(60, Y(0), 700, Y(0), { stroke: V('ink') }), T(380, 292, 'GC content of the megabase', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }), T(14, 14, 'up: more variants than predicted (standard errors)', { 'font-size': 10, fill: V('muted') }));
          [0.3, 0.4, 0.5, 0.6].forEach((g) => s.append(T(X(g), 274, fmt(g, 1), { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') })));
          [-5, 0, 5, 10, 15].forEach((z) => s.append(T(54, Y(z) + 3, z, { 'text-anchor': 'end', 'font-size': 9, fill: V('muted') })));
          if (overlay) D.mb.chr20.mbs.forEach((r) => s.append(S('circle', { cx: X(r[3]), cy: Y(r[6]), r: 4, fill: 'none', stroke: V('muted') }, S('title', { text: 'chr20 ' + mbTip(r) }))));
          D.mb.chr18.mbs.forEach((r) => s.append(S('circle', { cx: X(r[3]), cy: Y(r[6]), r: 4.5, fill: V('accent') }, S('title', { text: 'chr18 ' + mbTip(r) }))));
          holder.replaceChildren(s);
          cards.replaceChildren(subCard('chr18', sub), refCard());
        }
        const ck = check('Show chromosome 20 (open circles)', (v) => { overlay = v; draw(); });
        p.append(ck.el, holder, cards, cap(`Real data. Each dot is one megabase of chromosome 18. Left is GC-poor. Up is more variants than predicted. The cloud slopes down (correlation ${fmt(D.mb.chr18.corr, 2)}; −1 would be a perfect downward line, 0 no relation; chromosome 20: ${fmt(D.mb.chr20.corr, 2)}). Click a band to audit only those megabases.`));
        draw();
      }],
    ]);
    // Follow-on panel: where the leftover showed up in the audit (chr18 A>C, all megabases).
    const cd = D.mb.chr18, st = strip({ tiles: germTiles(), barMax: 60, perDecade: 50, arcH: 30, label: 'chr18 · A to C · 9 letters · all megabases', title: 'Real data: chr18 A-to-C leftovers by position' });
    // noise lines: a3_chr18_diagnostic.json chr18_A>C baseline_distal q80_o1 3.57, q80_o2 3.07
    st.draw({ noise: 3.57, win: [-4, 4], bars: cd.top_o1.map(([pos, s]) => ({ pos, score: s, hit: true })), arcs: cd.top_o2.slice(0, 4).map(([a, b, s]) => ({ a, b, score: s, noise: 3.07 })),
      extra: (g) => Object.entries(cd.gc_minus_at).forEach(([k, v]) => { const x = st.xOf.get(+k); if (x == null) return; const y = st.ty + st.th - 6;
        g.append(S('path', { d: v < 0 ? `M${x - 4} ${y - 4} L${x + 4} ${y - 4} L${x} ${y + 2} Z` : `M${x - 4} ${y + 2} L${x + 4} ${y + 2} L${x} ${y - 4} Z`, fill: v < 0 ? V('accent-2') : V('accent') }, S('title', { text: `${off(+k)}: G or C minus A or T, ${fmt(v, 3)} on the log-odds scale` }))); }) });
    host.append(el('h4', {}, 'Where the leftover showed up in the audit'), st.svg, line(`${cd.top_o1.length} largest residual scores drawn; ${cd.subsets.all.sig_o1} of 20 positions were over the bar in total. Triangles: down (teal) where sites with G or C there have fewer variants than predicted.`),
      cap('Where the leftover showed up in the audit: at nearly every position, largest right next to the mutated base and inside the model’s window. At 18 of 20 positions the sign is the same: sites with G or C there have fewer variants than predicted. That sameness across positions is what pointed to a region.'));
    host.append(numbers(['Subset (chr18 A to C)', 'megabases', 'sites', 'weight', 'variant fraction', 'positions /20', 'pairs /190'],
      SUBS.map(([k, l]) => { const s = cd.subsets[k]; return [l, s.n_mbs ?? (k === 'drop' ? cd.n_mbs - s.dropped_mbs.length : cd.n_mbs), fmt.int(s.n), wfmt(s.W), s.fg_rate ? fmt.pct(s.fg_rate) : '—', s.sig_o1, s.sig_o2]; }), D.mb.source));
  }

  // ---------- exhibit 10: MaxEntScan ----------
  function exMaxent(host) {
    const sp = D.sp;
    tabs(host, [
      ['gene strip with the window', (p) => {
        let bench = 'hard', site = '3', model = 'MaxEntScan';
        const holder = el('div', { class: 's7-scroll' }), side = el('div'), txt = el('div'), capEl = cap('');
        function data() {
          if (site === '5') { const a = sp.hard['5ss'].audits[model]; return { top: a.top_o1.map(([pos, s], i) => ({ pos, score: s, hit: i < a.sig_o1 })), arcs: [], noise: a.q80_o1, s1: a.sig_o1, s2: a.sig_o2, W: a.total_weight, auroc: a.auroc }; }
          if (bench === 'hard') { const a = sp.hard['3ss'].audits[model]; return { top: a.top_o1.map(([pos, s], i) => ({ pos, score: s, hit: i < a.sig_o1 })), arcs: a.top_o2.filter((q, i) => i < a.sig_o2).map(([x, y, s]) => ({ a: x, b: y, score: s, noise: a.q80_o2 })), noise: a.q80_o1, s1: a.sig_o1, s2: a.sig_o2, W: a.total_weight, auroc: a.auroc }; }
          const a = sp.chr9_3ss[model];
          return { top: a.top_o1.map(([pos, s, pa]) => ({ pos, score: s, hit: pa < 0.05 })), arcs: a.top_o2.filter((q) => q[3] < 0.05).map(([x, y, s]) => ({ a: x, b: y, score: s, noise: a.q80_o2 })), noise: a.q80_o1, s1: a.sig_o1, s2: a.sig_o2, W: sp.chr9_3ss.weight[model], auroc: a.auroc };
        }
        function draw() {
          const three = site === '3', dd = data();
          const tiles = three ? [...range(-35, -1), ...range(1, 5)].map((pos) => ({ pos, letter: pos === -2 ? 'A' : pos === -1 ? 'G' : null, lock: pos === -2 || pos === -1 }))
            : [...range(-20, -1), ...range(1, 20)].map((pos) => ({ pos, letter: pos === 1 ? 'G' : pos === 2 ? 'T' : null, lock: pos === 1 || pos === 2 }));
          const zones = three ? [{ lo: -25, hi: -21, label: 'branchpoint region' }] : [{ lo: -20, hi: -1, hatch: true, label: 'exon here in real sites, mostly intron in decoys' }];
          const st = strip({ tiles, zones, top: 36, barMax: 90, perDecade: 35, arcH: 30, anchor: false, title: `Real data: residual scores at ${three ? '3′' : '5′'} sites` });
          const xa = (pos, side2) => st.xOf.get(pos) + (side2 * st.tw) / 2;
          const intr = three ? [-35, -1] : [1, 20], exn = three ? [1, 5] : [-20, -1];
          st.svg.append(L(xa(intr[0], -1), 9, xa(intr[1], 1), 9, { stroke: V('muted'), 'stroke-width': 2 }), R(xa(exn[0], -1), 5, xa(exn[1], 1) - xa(exn[0], -1), 8, { fill: V('ink') }),
            T((xa(intr[0], -1) + xa(intr[1], 1)) / 2, 22, 'intron', { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }), T((xa(exn[0], -1) + xa(exn[1], 1)) / 2, 22, 'exon', { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }));
          st.draw({ noise: dd.noise, bars: dd.top, arcs: dd.arcs, win: three ? [-20, 3] : [-3, 6], winLabel: three ? 'MaxEntScan reads these 23 letters' : 'MaxEntScan reads these 9 letters' });
          holder.replaceChildren(st.svg);
          holder.scrollLeft = 0;
          const bl = three && bench === 'chr9' ? 'random decoys, chr9' : 'hard decoys, chr 3, 5, 7, 9';
          side.replaceChildren(card({ title: `${model === 'Null_Const' ? 'constant' : 'MaxEntScan'} · ${three ? '3′' : '5′'} site · ${bl}`, o1: [dd.s1, 38], o2: [dd.s2, 703], weight: dd.W, wmax: 5482, fit: dd.auroc }));
          txt.replaceChildren(line(`${dd.top.length} largest residual scores drawn; ${dd.s1} of 38 positions were over the bar in total. Noise line ${fmt(dd.noise, 2)}.`),
            el('p', { class: 's7-small' }, 'The noise line differs between the two benchmarks; bars are drawn relative to each one’s own line, never on a shared scale.'));
          let c = three ? 'Real data. The bracket is the 23 letters MaxEntScan reads at a 3′ splice site. The largest leftovers are the four bars just to its left, in the stretch where the branchpoint lies. They appear with both kinds of decoy.'
            : 'Real data. At 5′ sites many leftovers lie upstream, but there real sites have exon and most decoys have intron. These hits may reflect that difference, so they are not interpreted. (5′ sites are shown for the hard decoys only.)';
          if (model === 'Null_Const') c += bench === 'hard' || !three ? ' Constant model shown: on the hard decoys MaxEntScan removes almost nothing, because the decoys were chosen to have the same MaxEntScan score range as real sites.' : ' Constant model shown: compare with MaxEntScan to see what its window removes.';
          capEl.textContent = c;
          bc.btns.forEach((b) => { b.disabled = !three; });
        }
        const bc = choice('Decoys', [['hard', 'Hard decoys (chromosomes 3, 5, 7, 9)'], ['chr9', 'Random decoys (chromosome 9)']], bench, (v) => { bench = v; draw(); });
        const sc = choice('Site', [['3', '3′ site'], ['5', '5′ site']], site, (v) => { site = v; draw(); });
        const mc = choice('Model', [['Null_Const', 'constant'], ['MaxEntScan', 'MaxEntScan']], model, (v) => { model = v; draw(); });
        p.append(bc.el, sc.el, mc.el, el('div', { class: 's7-row' }, el('div', { class: 's7-grow' }, holder, txt), side), capEl);
        draw();
      }],
      ['what is being compared', (p) => {
        const s = fig(720, 300, 'What is compared: upstream of a 3′ site both real sites and decoys are intron; upstream of a 5′ site they are not');
        const layers = [S('g'), S('g'), S('g')]; s.append(...layers);
        const u = 8;
        function seqRow(g, x, y, segs, label) { // segs: [[from, to, kind]] in units of the 40-unit row
          g.append(T(x, y - 4, label, { 'font-size': 10, fill: V('muted') }));
          segs.forEach(([a, b, k]) => {
            if (k === 'exon') g.append(R(x + a * u, y, (b - a) * u, 14, { fill: V('ink'), rx: 2 }));
            else if (k === 'intron') g.append(L(x + a * u, y + 7, x + b * u, y + 7, { stroke: V('muted'), 'stroke-width': 2 }));
            else g.append(T(x + a * u + ((b - a) * u) / 2, y + 11, k, { 'text-anchor': 'middle', 'font-size': 10, weight: 700 }));
          });
        }
        s.append(T(10, 18, '3′ site', { 'font-size': 12, weight: 650 }), T(370, 18, '5′ site', { 'font-size': 12, weight: 650 }));
        seqRow(layers[0], 10, 44, [[0, 33, 'intron'], [33, 35, 'AG'], [35, 40, 'exon']], 'real site');
        seqRow(layers[1], 10, 92, [[0, 33, 'intron'], [33, 35, 'AG'], [35, 40, 'intron']], 'decoy');
        seqRow(layers[0], 370, 44, [[0, 20, 'exon'], [20, 22, 'GT'], [22, 40, 'intron']], 'real site');
        seqRow(layers[1], 370, 92, [[0, 20, 'intron'], [20, 22, 'GT'], [22, 40, 'intron']], 'decoy');
        const bx3 = 10 + 10 * u, bx5 = 370;
        layers[2].append(R(bx3 - 2, 36, 5 * u + 4, 76, { fill: 'none', stroke: V('good'), 'stroke-width': 2, rx: 4 }), T(bx3 + 2.5 * u, 132, '=', { 'text-anchor': 'middle', 'font-size': 18, weight: 700, fill: V('good') }),
          T(bx3 + 2.5 * u, 150, 'intron against intron: a fair comparison', { 'text-anchor': 'middle', 'font-size': 10 }));
        layers[2].append(R(bx5 - 2, 36, 20 * u + 4, 76, { fill: 'none', stroke: V('warn'), 'stroke-width': 2, rx: 4 }), T(bx5 + 10 * u, 132, '≠', { 'text-anchor': 'middle', 'font-size': 18, weight: 700, fill: V('warn') }),
          T(bx5 + 10 * u, 150, 'exon against intron: letters differ for other reasons', { 'text-anchor': 'middle', 'font-size': 10 }));
        [['3ss', 10], ['5ss', 370]].forEach(([k, x]) => {
          const a = sp.hard[k].audits.MaxEntScan;
          s.append(T(x, 180, 'largest MaxEntScan leftovers (hard decoys)', { 'font-size': 10, fill: V('muted') }));
          a.top_o1.slice(0, 4).forEach(([pos, sc], i) => { const w = 60 * Math.log10(sc / a.q80_o1); s.append(T(x + 30, 200 + i * 22 + 4, off(pos), { 'text-anchor': 'end', 'font-size': 10 }), R(x + 36, 192 + i * 22, w, 12, { fill: V('accent') }), T(x + 42 + w, 202 + i * 22, `${fmt(sc, 1)} (${fmt(sc / a.q80_o1, 1)}× noise)`, { 'font-size': 9, fill: V('muted') })); });
        });
        kit.stepper(p, [
          { title: 'Real sites', text: 'Upstream of a real 3′ site is intron; upstream of a real 5′ site is exon.', enter(stage) { if (!s.parentNode) stage.append(s); layers[1].style.display = 'none'; layers[2].style.display = 'none'; } },
          { title: 'Add decoys', text: 'Most decoys sit inside introns, so their upstream sequence is intron at both kinds of site.', enter(stage) { if (!s.parentNode) stage.append(s); layers[1].style.display = ''; layers[2].style.display = 'none'; } },
          { title: 'Compare', text: 'At the 3′ site the comparison is intron against intron. At the 5′ site it is exon against intron.', enter(stage) { if (!s.parentNode) stage.append(s); layers[1].style.display = ''; layers[2].style.display = ''; } },
        ]);
        p.append(cap('A hit means real sites and decoys differ at a position after the model has had its say. What that tells you depends on what else differs between them. Upstream of a 3′ site both are intron. Upstream of a 5′ site they are not. (90% of in-gene decoys are intronic.)'));
      }],
    ]);
    const a3 = sp.hard['3ss'].audits, a5 = sp.hard['5ss'].audits;
    host.append(numbers(['Audit', 'sites', 'weight', 'ranking', 'positions /38', 'pairs /703', 'noise line', 'largest positions'],
      [['3′ hard, constant', fmt.int(a3.Null_Const.n_mid_005_095), wfmt(a3.Null_Const.total_weight), fmt(a3.Null_Const.auroc, 3), a3.Null_Const.sig_o1, a3.Null_Const.sig_o2, a3.Null_Const.q80_o1, a3.Null_Const.top_o1.map(([q, v]) => `${off(q)} ${v}`).join(', ')],
        ['3′ hard, MaxEntScan', fmt.int(a3.MaxEntScan.n_mid_005_095), wfmt(a3.MaxEntScan.total_weight), fmt(a3.MaxEntScan.auroc, 3), a3.MaxEntScan.sig_o1, a3.MaxEntScan.sig_o2, a3.MaxEntScan.q80_o1, a3.MaxEntScan.top_o1.map(([q, v]) => `${off(q)} ${v}`).join(', ')],
        ['5′ hard, MaxEntScan', fmt.int(a5.MaxEntScan.n_mid_005_095), wfmt(a5.MaxEntScan.total_weight), fmt(a5.MaxEntScan.auroc, 3), a5.MaxEntScan.sig_o1, a5.MaxEntScan.sig_o2, a5.MaxEntScan.q80_o1, a5.MaxEntScan.top_o1.map(([q, v]) => `${off(q)} ${v}`).join(', ')],
        ['3′ chr9 random, MaxEntScan', fmt.int(sp.chr9_3ss.n), wfmt(sp.chr9_3ss.weight.MaxEntScan), fmt(sp.chr9_3ss.MaxEntScan.auroc, 3), sp.chr9_3ss.MaxEntScan.sig_o1, sp.chr9_3ss.MaxEntScan.sig_o2, sp.chr9_3ss.MaxEntScan.q80_o1, sp.chr9_3ss.MaxEntScan.top_o1.map(([q, v]) => `${off(q)} ${v}`).join(', ')]],
      'b2_hard_decoy_5chrom.json (shared_domain_3ss / 5ss audits); b2_summary.json benchmark_1b_chr9_3ss; chr9 weights from B2_SPLICEAI_RESULTS.md section 3A'));
  }

  // ---------- exhibit 11: weight ----------
  function exWeight(host) {
    const sp = D.sp, cw = sp.chr9_weight;
    tabs(host, [
      ['squares of information', (p) => {
        let bench = 'chr9', site = '5';
        const holder = el('div'), out = el('p', { class: 's7-summary' });
        function draw() {
          const hard = bench === 'hard', k = site + 'ss';
          const ms = ['Null_Const', 'MaxEntScan', 'SpliceAI_10k'].map((m) => hard ? { w: sp.hard[k].audits[m].total_weight, n: sp.hard[k].audits[m].n_mid_005_095, a: sp.hard[k].audits[m].auroc }
            : { w: cw[k][m][0], n: cw[k][m][1], a: m === 'Null_Const' ? 0.5 : m === 'MaxEntScan' ? cw.auroc[k + '_maxent'] : cw.auroc[k] });
          const s = fig(720, 250, 'Real data: information left for the audit, one square per 10 units of weight');
          ['constant', 'MaxEntScan', 'SpliceAI'].forEach((nm, i) => {
            const x = 20 + i * 140, nsq = Math.round(ms[i].w / 10);
            pile(s, { x, y: 196, count: nsq, perRow: 20, size: 4, gap: 1, up: true, fill: i === 2 ? V('accent') : V('muted') });
            s.append(T(x, 212, nm, { 'font-size': 11, weight: 650 }), T(x, 226, `weight ${wfmt(ms[i].w)} (${nsq} squares)`, { 'font-size': 9, fill: V('muted') }), T(x, 240, `ranking ${fmt(ms[i].a, hard || i < 2 ? 3 : 5)} · ${fmt.int(ms[i].n)} mid-range sites`, { 'font-size': 9, fill: V('muted') }));
          });
          const nS = Math.round(ms[2].w / 10), x4 = 470;
          s.append(R(x4 - 10, 40, 260, 180, { rx: 8, fill: 'none', stroke: V('line') }));
          if (!hard) {
            const warn = Math.round(nS * 0.795);
            s.append(T(x4, 60, `where SpliceAI’s ${nS} squares sit`, { 'font-size': 11, weight: 650 }));
            range(0, nS - 1).forEach((i) => s.append(R(x4 + (i % 10) * 12, 80 + Math.floor(i / 10) * 12, 10, 10, { fill: i < warn ? V('warn') : V('muted') })));
            s.append(T(x4, 130, 'in 2 of the 64 bands: 76–83%', { 'font-size': 10, fill: V('warn') }), T(x4, 146, 'ten sites carry 76–90% of the', { 'font-size': 10, fill: V('muted') }), T(x4, 160, 'squared residuals', { 'font-size': 10, fill: V('muted') }));
          } else {
            s.append(T(x4, 60, `${site === '5' ? 316 : 356} sites with a large residual`, { 'font-size': 11, weight: 650 }));
            range(0, nS - 1).forEach((i) => s.append(R(x4 + (i % 10) * 12, 80 + Math.floor(i / 10) * 12, 10, 10, { fill: i === 0 ? V('warn') : V('muted') })));
            s.append(T(x4, 130, 'the ten largest hold 4%', { 'font-size': 10, fill: V('warn') }));
          }
          holder.replaceChildren(s);
          out.textContent = `SpliceAI leaves ${fmt.pct(ms[2].w / ms[0].w)} of the information a know-nothing model leaves (${wfmt(ms[2].w)} of ${wfmt(ms[0].w)}).`;
        }
        const bc = choice('Decoys', [['chr9', 'Ordinary decoys (chr 9)'], ['hard', 'Hard decoys (chr 3, 5, 7, 9)']], bench, (v) => { bench = v; draw(); });
        const sc = choice('Site', [['5', '5′'], ['3', '3′']], site, (v) => { site = v; draw(); });
        p.append(bc.el, sc.el, out, holder, cap('Real data. Each square is ten units of information for the audit. A model that knows nothing leaves all of it. SpliceAI, because it is nearly always sure, leaves a sliver. Switch to the hard decoys: the sliver is a little larger, and no longer sits in a few sites.'));
        draw();
      }],
      ['the sure and the unsure', (p) => {
        const r = kit.rng(31), cls = range(0, 299).map((i) => i < 150), nz = cls.map(() => r.normal());
        const info = (s) => cls.reduce((a, c, i) => { const q = logistic(s * (c ? 1 : -1) + 0.8 * s * nz[i]); return a + q * (1 - q); }, 0);
        const solve = (ratio) => { let lo = 0, hi = 200; for (let it = 0; it < 60; it++) { const mid = (lo + hi) / 2; if (info(mid) / 75 > ratio) lo = mid; else hi = mid; } return (lo + hi) / 2; };
        const sME = solve(1262 / 5446), sSA = solve(166 / 5446), smax = Math.max(6, Math.ceil(sSA));
        let sv = 0, anim = null;
        const s = fig(720, 270, 'Toy sites placed at the model’s prediction, with stick height p(1−p)');
        const X = (q) => 40 + q * 480, base = 230, Hh = 180;
        s.append(L(40, base, 520, base, { stroke: V('ink') }), S('path', { d: 'M' + range(0, 100).map((i) => `${X(i / 100)},${base - 4 * (i / 100) * (1 - i / 100) * Hh}`).join(' L'), fill: 'none', stroke: V('muted'), 'stroke-dasharray': '4 3' }));
        [0, 0.5, 1].forEach((q) => s.append(T(X(q), base + 14, q, { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') })));
        s.append(T(280, base + 30, 'the model’s prediction for the site', { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
        const tot = [5446, 1262, 166];
        s.append(T(560, 30, 'real totals, chr 9, 5′', { 'font-size': 10, weight: 650 }));
        ['constant', 'MaxEntScan', 'SpliceAI'].forEach((nm, i) => s.append(R(560, 44 + i * 40, (140 * tot[i]) / 5446, 14, { fill: V('muted') }), T(560, 72 + i * 40, `${nm}: ${fmt.int(tot[i])}`, { 'font-size': 9, fill: V('muted') })));
        const sticks = S('g'); s.append(sticks);
        const out = el('p', { class: 's7-summary', 'aria-live': 'polite' });
        function draw() {
          sticks.replaceChildren();
          let t = 0;
          cls.forEach((c, i) => { const q = logistic(sv * (c ? 1 : -1) + 0.8 * sv * nz[i]), w = q * (1 - q); t += w; sticks.append(L(X(q), base, X(q), base - 4 * w * Hh, { stroke: c ? V('accent') : V('accent-2'), 'stroke-opacity': 0.5 })); });
          out.textContent = `Information from these 300 toy sites: ${fmt(t, 1)} of a possible 75 (${fmt.pct(t / 75)}).`;
        }
        const sl = kit.slider({ label: 'How sharp is the model', min: 0, max: smax, step: 0.1, value: 0, format: (x) => fmt(x, 1), onInput: (x) => { if (anim) anim.cancel(); sv = x; draw(); } });
        const goTo = (target) => { if (anim) anim.cancel(); const from = sv; anim = kit.animate(600, (t) => { sv = from + (target - from) * t; sl.set(Math.round(sv * 10) / 10); draw(); }); };
        p.append(el('div', { class: 's7-row' }, kit.toyBadge(), sl.el), el('div', { class: 's7-row' }, kit.button('like a know-nothing model', () => goTo(0)), kit.button('like MaxEntScan on chr 9', () => goTo(sME)), kit.button('like SpliceAI on chr 9', () => goTo(sSA))), out, s,
          cap('Toy sites, real totals. Each stick is one site, placed at the model’s prediction (purple: real sites, teal: decoys). Its height is how much the audit can learn from it. Sharpen the model: sticks run to the edges and flatten. The preset buttons match the share of information the real models left.'));
        draw();
      }],
    ]);
    host.append(numbers(['Benchmark, site', 'constant weight', 'MaxEntScan weight', 'SpliceAI weight', 'SpliceAI mid-range sites', 'SpliceAI ranking'],
      [['chr9 random, 5′', ...['Null_Const', 'MaxEntScan', 'SpliceAI_10k'].map((m) => fmt.int(cw['5ss'][m][0])), fmt.int(cw['5ss'].SpliceAI_10k[1]), fmt(cw.auroc['5ss'], 5)],
        ['chr9 random, 3′', ...['Null_Const', 'MaxEntScan', 'SpliceAI_10k'].map((m) => fmt.int(cw['3ss'][m][0])), fmt.int(cw['3ss'].SpliceAI_10k[1]), fmt(cw.auroc['3ss'], 5)],
        ...['5ss', '3ss'].map((k) => [`hard, ${k[0]}′`, ...['Null_Const', 'MaxEntScan', 'SpliceAI_10k'].map((m) => wfmt(sp.hard[k].audits[m].total_weight)), fmt.int(sp.hard[k].audits.SpliceAI_10k.n_mid_005_095), fmt(sp.hard[k].audits.SpliceAI_10k.auroc, 5)])],
      'B2_SPLICEAI_RESULTS.md section 3A and docs/interim_audit.md steer 11 (chr9); b2_hard_decoy_5chrom.json (hard decoys); b2_summary.json (chr9 AUROC)'));
  }

  // ---------- exhibit 12: planted ----------
  const BETAS = ['beta_0.0', 'beta_0.5', 'beta_0.8', 'beta_1.2'];
  function exPlanted(host) {
    const sp = D.sp, found = (site) => BETAS.map((b) => (site === '9' ? sp.chr9_power_5ss : sp.hard[site + 'ss'].power).curves[b].target_pair_hits);
    const OR = BETAS.map((b) => Math.exp(parseFloat(b.slice(5))));
    tabs(host, [
      ['twenty tries per size', (p) => {
        let site = '5', sel = 3, chr9 = false, anim = null, prog = 0;
        const order = kit.rng(12).shuffle(range(0, 19)); // which circle fills is arbitrary; only the count is real
        const holder = el('div'), ruler = el('div'), mini = el('div', { class: 's7-scroll' }), cardHost = el('div');
        function drawMini() {
          const pw = sp.hard[site + 'ss'].power, [ta, tb] = pw.target_pair;
          const tiles = site === '5' ? [...range(-20, -1), ...range(1, 20)] : [...range(-35, -1), ...range(1, 5)];
          const st = strip({ tiles: tiles.map((pos) => ({ pos })), barMax: 0, top: 4, arcH: 50, noAxis: true, anchor: false, title: `The planted pair at (${off(ta)}, ${off(tb)})` });
          st.draw({ arcs: [{ a: ta, b: tb, width: sel === 0 ? 1 : 1 + 2 * parseFloat(BETAS[sel].slice(5)) * 1.4, dotted: sel === 0, color: V('good') }],
            extra: (g) => g.append(T((st.xOf.get(ta) + st.xOf.get(tb)) / 2, st.arcY + 52, 'planted here', { 'text-anchor': 'middle', 'font-size': 10, fill: V('good') })) });
          mini.replaceChildren(st.svg);
          const b = sp.hard[site + 'ss'].boundary;
          cardHost.replaceChildren(card({ title: `SpliceAI · hard decoys · ${site}′ · uncertain sites`, o1: [b.sig_o1, 38], o2: [b.sig_o2, 703], weight: b.total_weight, foot: `${fmt.int(b.n_boundary)} sites with prediction between 1% and 99%` }));
        }
        function draw() {
          const f = found(site), f9 = found('9'), two = chr9 && site === '5', H = two ? 290 : 180;
          const s = fig(720, H, 'Real results: twenty tries at each planted size; filled circles are tries where the planted pair was found');
          BETAS.forEach((b, c) => {
            const x0 = 40 + c * 170, colT = Math.max(0, Math.min(1, prog * 4 - c)), shown = Math.floor(colT * 20 + 1e-9);
            const head = c === 0 ? 'nothing planted' : `odds × ${fmt(OR[c], 2)}`;
            const hdr = T(x0 + 36, 16, head, { 'text-anchor': 'middle', 'font-size': 11, weight: c === sel ? 700 : 400, class: 's7-hot', tabindex: 0 });
            const pick = () => { sel = c; drawMini(); draw(); };
            hdr.addEventListener('click', pick); hdr.addEventListener('keydown', (e) => { if (e.key === 'Enter') pick(); });
            s.append(hdr);
            const grid = (y0, k, faint) => order.forEach((q, cell) => {
              const filled = q < shown && q < k;
              s.append(S('circle', { cx: x0 + 7 + (cell % 4) * 20, cy: y0 + 7 + Math.floor(cell / 4) * 20, r: 7, fill: filled ? V('good') : 'none', stroke: filled ? V('good') : V('line'), opacity: faint ? 0.5 : 1 }));
            });
            grid(28, f[c], false);
            if (colT >= 1) s.append(T(x0 + 36, 140, `found ${f[c]} of 20`, { 'text-anchor': 'middle', 'font-size': 11 }));
            if (two) { grid(156, f9[c], true); if (colT >= 1) s.append(T(x0 + 36, 270, `chr 9: ${f9[c]} of 20`, { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') })); }
          });
          holder.replaceChildren(s);
          const r = fig(720, 74, 'Odds-ratio ruler: sizes of miss the clean result rules out'), X = (o) => 40 + (Math.log(o) / Math.log(4)) * 640;
          const hf = hatch(r, V('warn')), three = f[3] >= 19;
          r.append(R(X(1), 20, X(3.32) - X(1), 18, { fill: hf }), R(X(3.32), 20, X(4) - X(3.32), 18, { fill: V('good'), 'fill-opacity': three ? 0.85 : 0.3 }));
          r.append(T(X(1.8), 14, 'could be there and missed', { 'text-anchor': 'middle', 'font-size': 10, fill: V('warn') }), T(X(3.6), 14, three ? `would have been caught, ${f[3]} in 20` : `caught ${f[3]} in 20 even at 3.3`, { 'text-anchor': 'middle', 'font-size': 10, fill: V('good') }));
          [1, 1.65, 2.23, 3.32, 4].forEach((o) => r.append(L(X(o), 38, X(o), 44, { stroke: V('ink') }), T(X(o), 56, fmt(o, 2) + '×', { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') })));
          r.append(T(360, 70, 'odds ratio of the planted pair effect (log scale)', { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') }));
          ruler.replaceChildren(r);
        }
        const run = () => { if (anim) anim.cancel(); prog = 0; anim = kit.animate(6000, (t) => { prog = t; draw(); }); };
        const reset = () => { if (anim) anim.cancel(); prog = 0; draw(); };
        const sc = choice('Site', [['5', '5′ site'], ['3', '3′ site']], site, (v) => { site = v; ck.el.style.display = v === '5' ? '' : 'none'; drawMini(); draw(); });
        const ck = check('Show the first benchmark too (chr 9, 5′)', (v) => { chr9 = v; draw(); });
        const fa = (k) => { const c = sp.hard[k].power.curves['beta_0.0']; return `${c.any_o1} and ${c.any_o2}`; };
        p.append(sc.el, el('div', { class: 's7-row' }, kit.button('Run the tries', run), kit.button('Reset', reset), ck.el),
          el('p', { class: 's7-small' }, 'The count in each column is real. Which circles fill is not data: the order is a fixed shuffle. Click a column heading to set the planted size drawn on the strip.'),
          el('div', { class: 's7-row' }, el('div', { class: 's7-grow' }, mini, holder, ruler), cardHost),
          el('p', { class: 's7-small' }, `False alarms with nothing planted (any single position, any pair) in 20 tries: 5′ ${fa('5ss')}; 3′ ${fa('3ss')}.`),
          cap('Real results. Each circle is one try with a fault planted on purpose. Filled means the audit caught it. Only the largest fault is caught reliably, and only at 5′ sites. That is the size of miss the clean result rules out.'));
        drawMini(); prog = 1; draw();
      }],
      ['detection staircase', (p) => {
        let with9 = false;
        const holder = el('div');
        function draw() {
          const s = fig(720, 290, 'Real results: tries in which the planted pair was found, by planted odds ratio');
          const series = [['5', V('accent'), '5′ hard'], ['3', V('accent-2'), '3′ hard']]; if (with9) series.push(['9', V('muted'), '5′ chr 9']);
          const X = (c) => 90 + c * 160, base = 250, sz = 9;
          s.append(L(60, base, 700, base, { stroke: V('ink') }), L(60, base - 19 * (sz + 1), 700, base - 19 * (sz + 1), { stroke: V('muted'), 'stroke-dasharray': '4 3' }), T(700, base - 19 * (sz + 1) - 4, 'caught nearly every time (19 of 20)', { 'text-anchor': 'end', 'font-size': 10, fill: V('muted') }));
          BETAS.forEach((b, c) => {
            series.forEach(([k, col], j) => {
              const f = found(k)[c], x = X(c) + j * (sz + 4), g = S('g', {}, S('title', { text: `${k === '9' ? 'chr 9, 5′' : k + '′ hard decoys'}: found ${f} of 20 at odds × ${fmt(OR[c], 2)}; target pair (${(k === '9' ? sp.chr9_power_5ss : sp.hard[k + 'ss'].power).target_pair.map(off).join(', ')})` }));
              pile(g, { x, y: base, count: f, perRow: 1, size: sz, gap: 1, up: true, fill: col });
              g.append(R(x, base - 20 * (sz + 1), sz, 20 * (sz + 1), { fill: 'transparent' }));
              s.append(g);
            });
            s.append(T(X(c) + 12, base + 16, c === 0 ? 'nothing' : `× ${fmt(OR[c], 2)}`, { 'text-anchor': 'middle', 'font-size': 10, fill: V('muted') }));
          });
          series.forEach(([, col, lbl], j) => s.append(R(60 + j * 120, 270, 10, 10, { fill: col }), T(74 + j * 120, 279, lbl, { 'font-size': 10 })));
          holder.replaceChildren(s);
        }
        p.append(check('Add the chr 9 series', (v) => { with9 = v; draw(); }).el, holder, cap('Real results. How often a planted pair effect was found, by its size. One square is one try in which it was found. The stack reaches the top only at about 3.3-fold, and only for 5′ sites. Hover a stack for the exact count.'));
        draw();
      }],
    ]);
    host.append(numbers(['planted size (log-odds)', 'odds ratio', 'hard 5′ found', 'hard 3′ found', 'chr 9 5′ found'],
      BETAS.map((b, c) => [b.slice(5), fmt(OR[c], 2), `${found('5')[c]} / 20`, `${found('3')[c]} / 20`, `${found('9')[c]} / 20`]), 'b2_hard_decoy_5chrom.json, shared_domain_5ss / 3ss power_gate.curves and old_chr9_random_power_diagnostic.curves (target_pair_hits of n_reps = 20)'));
  }

  // ---------- exhibit 13: assay ----------
  function assayStrip(p) {
    let model = 'sa';
    const holder = el('div'), info = el('div');
    function draw() {
      const a = D.sp.assay[model === 'sa' ? 'gt_spliceai_prob_ge' : 'gt_maxent_ge'];
      const tiles = [-3, -2, -1, 1, 2, 3, 4, 5, 6].map((pos) => ({ pos, letter: pos === 1 ? 'G' : pos === 2 ? 'T' : null, lock: pos === 1 || pos === 2 }));
      const st = strip({ tiles, tileW: 60, barMax: 70, perDecade: 50, anchor: false, label: 'Where SpliceAI and the assay disagree on single letters', title: 'Real data: single-position residual scores, BRCA2 exon 17 assay, GT versions' });
      st.draw({ noise: a.q80_o1, stubs: true, bars: a.top_o1.map(([pos, s, pa]) => ({ pos, score: s, hit: pa < 0.05 })) });
      holder.replaceChildren(st.svg);
      info.replaceChildren(line(`${model === 'sa' ? 'SpliceAI' : 'MaxEntScan'} (after fitting one curve from score to measurement): ${a.sig_o1} of ${a.n_o1} positions over the bar; noise line ${fmt(a.q80_o1, 2)}. Grey stubs: under the noise line.`));
    }
    p.append(choice('Model', [['sa', 'SpliceAI'], ['me', 'MaxEntScan']], model, (v) => { model = v; draw(); }).el, holder, info);
    draw();
  }
  function exAssay(host) {
    const A = D.sp.assay, Au = D.sp.assay_auditor, Wg = D.fd.wong;
    const gtM = A.gt_maxent_ge.r2, gtS = A.gt_spliceai_prob_ge.r2, gcS = A.gc_spliceai_prob_ge.r2;
    tabs(host, [
      ['squares of spread', (p) => {
        let sized = false, side = 120, anim = null;
        const holder = el('div'), prompt = el('p', { class: 's7-summary' });
        function draw() {
          const s = fig(720, 300, 'Real data: squares whose area is the spread in measured splicing; the filled part is the share a predictor accounts for');
          const base = 250, F = 120, hf = hatch(s, V('muted'));
          s.append(T(20, 22, `GT versions (n = ${fmt.int(A.gt_spliceai_prob_ge.n)})`, { 'font-size': 11, weight: 650 }), T(450, 22, `GC versions (n = ${fmt.int(A.gc_spliceai_prob_ge.n)})`, { 'font-size': 11, weight: 650 }));
          const sq = (x, sd, r2, fill, label, dashed, band) => {
            const g = S('g', {}, S('title', { text: `${label}: R² ${band ? `${band[0]}–${band[1]}` : fmt(r2, 3)}` }));
            g.append(R(x, base - sd, sd, sd, { fill: 'none', stroke: V('ink'), 'stroke-dasharray': dashed ? '5 3' : null }));
            if (band) g.append(R(x, base - sd * band[1], sd, sd * (band[1] - band[0]), { fill: hf }));
            else g.append(R(x, base - sd * r2, sd, sd * r2, { fill, 'fill-opacity': 0.85 }));
            g.append(T(x + sd / 2, base - sd - 6, band ? `${fmt.pct(band[0], 0)}–${fmt.pct(band[1], 0)}` : fmt.pct(r2, 1), { 'text-anchor': 'middle', 'font-size': 11, weight: 650 }));
            g.append(T(x, base + 14, label, { 'font-size': 9, fill: V('muted') }));
            s.append(g);
          };
          sq(20, F, gtM, V('muted'), 'MaxEntScan', false); sq(160, F, gtS, V('accent'), 'SpliceAI', false); sq(300, F, Wg.GT.R2_GE_Pairwise, V('muted'), 'trained on the assay (pairs)*', true);
          sq(450, side, gcS, V('accent'), 'SpliceAI', false); sq(450 + side + 16, side, Wg.GC.R2_GE_Pairwise, V('muted'), 'trained on the assay*', true);
          s.append(T(20, 290, `* the repository's pair model fitted to the assay; an independent quick fit by the auditor reached ${Au.gt_pair_r2} (GT) and ${Au.gc_pair_r2[0]}–${Au.gc_pair_r2[1]} (GC)`, { 'font-size': 9, fill: V('muted') }));
          holder.replaceChildren(s);
          prompt.textContent = sized ? `Sized by spread: the GC square has ${fmt.pct(Au.var_gc / Au.var_gt, 0)} of the GT square’s area (outcome variance ${Au.var_gc} against ${Au.var_gt}).` : 'Now size the squares by how much spread there is.';
        }
        const target = () => (sized ? 120 * Math.sqrt(Au.var_gc / Au.var_gt) : 120);
        const tg = choice('Squares', [[false, 'Equal-size squares'], [true, 'Sized by spread']], sized, (v) => { sized = v; if (anim) anim.cancel(); const from = side, to = target(); anim = kit.animate(500, (t) => { side = from + (to - from) * t; draw(); }); });
        p.append(tg.el, prompt, holder,
          cap('Real data. Each square is the spread in measured splicing across versions; the filled part is what a predictor accounts for. On GT versions SpliceAI, never trained on the assay, fills nearly as much as a model trained on it. On GC versions nobody fills much, and the square itself is small. Below: the single positions where SpliceAI’s residuals are over the bar.'));
        draw();
        assayStrip(p);
      }],
      ['scoreboard bars with a floor', (p) => {
        const s = fig(720, 270, 'Real data: share of spread accounted for, GT and GC versions');
        const X = (v) => 170 + v * 500, layers = [S('g'), S('g'), S('g')];
        s.append(L(X(0), 20, X(0), 180, { stroke: V('ink') }));
        [0, 0.25, 0.5, 0.75, 1].forEach((v) => s.append(T(X(v), 194, fmt(v, 2), { 'text-anchor': 'middle', 'font-size': 9, fill: V('muted') })));
        const bar = (g, y, v, label, fill, dashed) => g.append(T(160, y + 12, label, { 'text-anchor': 'end', 'font-size': 10 }), R(X(0), y, X(v) - X(0), 16, { fill: dashed ? 'none' : fill, stroke: dashed ? V('ink') : 'none', 'stroke-dasharray': dashed ? '5 3' : null }), T(X(v) + 6, y + 12, fmt(v, 3), { 'font-size': 10 }));
        s.append(T(10, 16, 'GT versions', { 'font-size': 11, weight: 650 }));
        bar(layers[0], 24, gtM, 'MaxEntScan', V('muted')); bar(layers[0], 46, gtS, 'SpliceAI', V('accent')); bar(layers[0], 68, Wg.GT.R2_GE_Pairwise, 'trained on assay*', null, true);
        layers[1].append(T(10, 112, 'GC versions', { 'font-size': 11, weight: 650 }));
        bar(layers[1], 120, gcS, 'SpliceAI', V('accent'));
        const hf = hatch(s, V('muted'));
        bar(layers[2], 142, Wg.GC.R2_GE_Pairwise, 'trained on assay*', null, true);
        layers[2].append(T(160, 176, 'auditor’s quick fit', { 'text-anchor': 'end', 'font-size': 10 }), R(X(Au.gc_pair_r2[0]), 164, X(Au.gc_pair_r2[1]) - X(Au.gc_pair_r2[0]), 16, { fill: hf, stroke: V('ink'), 'stroke-dasharray': '5 3' }), T(X(Au.gc_pair_r2[1]) + 6, 176, `${Au.gc_pair_r2[0]}–${Au.gc_pair_r2[1]}`, { 'font-size': 10 }));
        const k = Math.round(Au.gc_frac_over_10pct * 1000);
        layers[2].append(T(170, 206, `${k} in 1,000 GC versions are spliced in more than a tenth of the time`, { 'font-size': 10 }));
        range(0, 999).forEach((i) => layers[2].append(R(170 + (i % 100) * 3, 214 + Math.floor(i / 100) * 3, 2, 2, { fill: i < k ? V('accent') : V('line') })));
        s.append(...layers, T(10, 266, '* the repository’s pair model fitted to the assay (splicing_exports_summary.json); hatched: the auditor’s quick fit (docs/interim_audit.md steer 14)', { 'font-size': 9, fill: V('muted') }));
        kit.stepper(p, [
          { title: 'GT versions', text: 'SpliceAI, never trained on the assay, is close to level with a model trained on it.', enter(stage) { if (!s.parentNode) stage.append(s); layers[1].style.display = 'none'; layers[2].style.display = 'none'; } },
          { title: 'GC versions', text: 'SpliceAI accounts for little of the spread on GC versions.', enter(stage) { if (!s.parentNode) stage.append(s); layers[1].style.display = ''; layers[2].style.display = 'none'; } },
          { title: 'How much is there to explain?', text: 'A model trained on the assay reaches 22%, an independent quick fit 5–13%, and almost no GC versions are spliced at all. There is little to explain, and how much more is possible is uncertain.', enter(stage) { if (!s.parentNode) stage.append(s); layers[1].style.display = ''; layers[2].style.display = ''; } },
        ]);
        p.append(cap('Real data. Share of spread accounted for. Step through: the low GC bar has to be read against how little spread there is, and against what a model trained on the assay itself manages.'));
        assayStrip(p);
      }],
    ]);
    host.append(numbers(['Subset', 'versions', 'R²', 'positions over the bar', 'pairs over the bar'],
      [['GT, MaxEntScan', 'gt_maxent_ge'], ['GT, SpliceAI', 'gt_spliceai_prob_ge'], ['GC, SpliceAI', 'gc_spliceai_prob_ge'], ['All, MaxEntScan', 'all_maxent_ge'], ['All, SpliceAI', 'all_spliceai_prob_ge']]
        .map(([l, k]) => [l, fmt.int(A[k].n), fmt(A[k].r2, 3), `${A[k].sig_o1} / ${A[k].n_o1}`, `${A[k].sig_o2} / ${A[k].n_o2}`]).concat([['All, assay-trained pairwise (repository)', '6,078', fmt(D.sp.assay_repo_pair_r2_all, 3), '—', '—'],
          ['GT, assay-trained pairwise (repository)', fmt.int(Wg.GT.n), fmt(Wg.GT.R2_GE_Pairwise, 3), '—', '—'], ['GC, assay-trained pairwise (repository)', fmt.int(Wg.GC.n), fmt(Wg.GC.R2_GE_Pairwise, 3), '—', '—'],
          ['GC, MaxEntScan', fmt.int(Wg.GC.n), fmt(Wg.GC.R2_MaxEntScan_GE_subsetfit, 3), '—', '—']]),
      'b2_wong_deepdive.json; p7_splicing_audit_summary.json variance_spectrum.ge_o2; repository GT/GC pairwise and GC MaxEntScan from paper_assets/splicing_exports/splicing_exports_summary.json; auditor quick fits from docs/interim_audit.md steer 14'));
  }

  // ---------- exhibit 14: gains ----------
  const GAINS = [
    ['ladder', 'Baymer ladder', 'See exactly when widening a k-mer table stops paying—and where remaining error sits—before using expected rates to test genes for constraint.', 'Remaining 9-mer leftovers are a few percent of the rate and could mix mutation with variant calling.'],
    ['cpg', 'Roulette on CpG', 'Verify directly that adding methylation clears a known blind spot at matched audit power, confirming you added the right covariate.', 'Non-CpG residuals sit inside Roulette’s ~10% rate rounding, and Roulette was not held out on chr22.'],
    ['chr18', 'Chromosome 18', 'Flag megabase stretches where sequence-only rates break down, setting up direct tests against replication timing, mappability, or an independent call set.', 'Biology vs. variant calling remains open; GC cut-offs were chosen post hoc.'],
    ['maxent', 'MaxEntScan', 'Warn users scoring 3′ variants that positions −25 to −21 carry splicing signal MaxEntScan ignores—and test adding a branchpoint term.', 'Hits reflect real-vs.-decoy sequence divergence rather than direct branchpoint assays; 5′ upstream hits mix exon and intron.'],
    ['planted', 'SpliceAI on hard cases', 'Attach a quantitative guarantee to a clean check: no single-pair blind spot ≥3.3× at 5′ sites—and size future benchmarks to push that floor lower.', 'Does not rule out smaller effects or effects diffused across many positions.'],
    ['assay', 'Assay comparison', 'Pinpoint the exact positions where a genome-trained predictor diverges from a wet-lab splicing assay before using it to rank variants.', 'Disagreements include context specific to one gene fragment and assay; nonlinear calibration leaks single-site offsets into pairs.'],
  ];
  function thumb(kind) {
    const s = S('svg', { viewBox: '0 0 120 40', width: '100%', height: 40, 'aria-hidden': 'true' });
    if (kind === 'ladder') range(0, 3).forEach((i) => s.append(R(54 - i * 9, 4 + i * 9, 12 + i * 18, 7, { rx: 2, fill: 'none', stroke: V('accent-2') })));
    if (kind === 'cpg') { range(0, 8).forEach((i) => s.append(R(4 + i * 10, 20, 8, 10, { fill: 'none', stroke: V('line') }))); s.append(R(96, 14, 18, 16, { rx: 2, fill: 'none', stroke: V('accent-2') }), T(105, 26, 'm', { 'text-anchor': 'middle', 'font-size': 11, fill: V('accent-2') })); }
    if (kind === 'chr18') D.mb.chr18.mbs.forEach((r, i) => { const h = Math.abs(r[6]) * 1.3; s.append(R(2 + i * 3, r[6] >= 0 ? 22 - h : 22, 2, h, { fill: r[6] >= 0 ? V('accent') : V('accent-2') })); });
    if (kind === 'maxent') { s.append(R(30, 4, 20, 30, { fill: V('warn'), 'fill-opacity': 0.25 }), R(52, 24, 60, 12, { rx: 3, fill: 'none', stroke: V('accent-2') })); [34, 40, 46].forEach((x) => s.append(R(x, 10, 3, 14, { fill: V('accent') }))); }
    if (kind === 'planted') range(0, 19).forEach((i) => s.append(S('circle', { cx: 8 + (i % 10) * 11, cy: 10 + Math.floor(i / 10) * 14, r: 4.5, fill: i < 19 ? V('good') : 'none', stroke: V('good') })));
    if (kind === 'assay') { s.append(R(20, 4, 32, 32, { fill: 'none', stroke: V('ink') }), R(20, 11, 32, 25, { fill: V('accent') }), R(70, 22, 14, 14, { fill: 'none', stroke: V('ink') }), R(70, 35, 14, 1, { fill: V('accent') })); }
    return s;
  }
  function exGains(host) {
    const goTo = (k) => openStep(k, true);
    tabs(host, [
      ['six cards with a hinge', (p) => {
        const limits = [];
        const cards = GAINS.map(([k, name, can, lim], i) => {
          const lp = el('div', { class: 's7-limit', id: `${ID}-limit-${i}` }, lim); lp.hidden = i !== 0;
          const hinge = el('button', { type: 'button', class: 's7-hinge', 'aria-expanded': String(i === 0), 'aria-controls': `${ID}-limit-${i}` }, i === 0 ? 'Limit ▾' : 'Limit ▸');
          const set = (v) => { lp.hidden = !v; hinge.setAttribute('aria-expanded', String(v)); hinge.textContent = v ? 'Limit ▾' : 'Limit ▸'; };
          hinge.addEventListener('click', () => set(lp.hidden));
          limits.push(set);
          return el('div', { class: 's7-gcard' }, el('button', { type: 'button', class: 's7-thumb', title: `Open step ${stepNum(k)}`, 'aria-label': `Open step ${stepNum(k)}`, onclick: () => goTo(k) }, thumb(k)), el('h4', {}, name, el('span', { class: 's7-stepref' }, ` · step ${stepNum(k)}`)), el('p', {}, can), hinge, lp);
        });
        p.append(el('div', { class: 's7-row' }, el('span', {}, 'Expand Limit on any card to see its scope.'), kit.button('Show all limits', () => limits.forEach((f) => f(true)))), el('div', { class: 's7-gcards' }, cards));
      }],
      ['two-column ledger', (p) => {
        p.append(el('table', { class: 's7-ledger' }, el('thead', {}, el('tr', {}, el('th', {}, 'Becomes possible or testable'), el('th', {}, 'Stops here'))),
          el('tbody', {}, GAINS.map(([k, name, can, lim]) => el('tr', {}, el('td', { class: 's7-lg' }, el('strong', {}, `${name} (step ${stepNum(k)}). `), can), el('td', { class: 's7-ll' }, lim))))));
      }],
    ]);
  }

  // ---------- findings: small plots for the cards at the top (all numbers from data/*.json) ----------
  // Each plot takes (host, say): host is the card's .finding-plot, say(text) writes the card's readout line.
  function hov(node, text, say) {
    const on = () => say(text);
    node.setAttribute('tabindex', 0);
    node.addEventListener('pointerenter', on); node.addEventListener('focus', on); node.addEventListener('click', on);
    node.append(S('title', { text }));
    return node;
  }
  const FT = (x, y, s, a = {}) => T(x, y, s, { 'font-size': 12, ...a });

  // Card 1: pair leftovers along the Baymer ladder, one line per mutation type, three chromosomes.
  function fLadder(host, say) {
    const W = 548, H = 236, top = 34, bot = 186, pw = 138, gap = 22, x0 = 52, ymax = 50;
    const s = fig(W, H, 'Real data: pairs over the bar for seven mutation types as Baymer widens from 3 to 9 letters, on chromosomes 22, 20 and 18');
    const Y = (v) => bot - (v / ymax) * (bot - top);
    const panels = [['chr22', 'chromosome 22', 'test bed'], ['chr20', 'chromosome 20', 'unopened'], ['chr18', 'chromosome 18', 'unopened']];
    const series = (ch, c) => {
      const ms = ch === 'chr22' ? D.g22.classes[c].models.slice(1, 5) : D.gcf.chroms[ch][c].models.slice(1, 5);
      return { o2: ms.map((m) => m.sig_o2), auc: ms.map((m) => m.auroc) };
    };
    s.append(T(14, (top + bot) / 2, 'pairs over the bar (of 190)', { 'font-size': 11, fill: V('muted'), 'text-anchor': 'middle', transform: `rotate(-90 14 ${(top + bot) / 2})` }));
    panels.forEach(([ch, name, tag], pi) => {
      const px = x0 + pi * (pw + gap), X = (k) => px + 8 + (k * (pw - 16)) / 3;
      s.append(FT(px, 14, name, { weight: 650 }), T(px, 27, tag, { 'font-size': 11, fill: pi ? V('accent') : V('muted') }));
      [0, 25, 50].forEach((v) => { s.append(L(px, Y(v), px + pw, Y(v), { 'stroke-dasharray': v ? '2 3' : null, stroke: v ? V('line') : V('muted') })); if (!pi) s.append(T(px - 5, Y(v) + 4, v, { 'font-size': 11, 'text-anchor': 'end', fill: V('muted') })); });
      [3, 5, 7, 9].forEach((k, i) => s.append(T(X(i), bot + 15, k, { 'font-size': 11, 'text-anchor': 'middle', fill: V('muted') })));
      SEVEN.forEach((c) => {
        const d = series(ch, c), pts = d.o2.map((v, i) => `${X(i)},${Y(v)}`).join(' ');
        const odd = ch === 'chr18' && c === 'A>C';
        const g = S('g', { class: 's7-fline' });
        g.append(S('polyline', { points: pts, fill: 'none', stroke: odd ? V('warn') : V('accent'), 'stroke-width': 2, 'stroke-opacity': odd ? 0.95 : 0.6, 'stroke-linejoin': 'round', class: 's7-fl-vis' }),
          S('circle', { cx: X(3), cy: Y(d.o2[3]), r: 2.6, fill: odd ? V('warn') : V('accent') }),
          S('polyline', { points: pts, fill: 'none', stroke: 'transparent', 'stroke-width': 10, 'pointer-events': 'stroke' }));
        hov(g, `${name} · ${LBL[c]}: pairs over the bar ${d.o2.join(' → ')} from 3 to 9 letters; ranking score ${fmt(d.auc[0], 3)} → ${fmt(d.auc[3], 3)}`, say);
        s.append(g);
      });
      if (ch === 'chr18') { const v = series(ch, 'A>C').o2[3]; s.append(T(X(3) + 6, Y(v) + 4, 'A to C', { 'font-size': 10, fill: V('warn') })); }
    });
    s.append(T(x0 + (3 * pw + 2 * gap) / 2, H - 8, 'letters the model reads', { 'font-size': 11, 'text-anchor': 'middle', fill: V('muted') }));
    host.append(s, el('p', { class: 's7-fcap' }, 'Each line is one mutation type. Every line ends lower than it starts.'));
  }

  // Card 2: chromosome 18 megabases, GC content against the A-to-C excess; then the GC-split audits as mini cards.
  function fChr18(host, say) {
    const rows = D.mb.chr18.mbs, W = 380, H = 214, l = 40, r = 12, t = 22, b = 176;
    const gx = rows.map((q) => q[3] * 100), zy = rows.map((q) => q[6]);
    const xlo = 30, xhi = 50, ylo = -8, yhi = 15;
    const X = (v) => l + ((v - xlo) / (xhi - xlo)) * (W - l - r), Y = (v) => b - ((v - ylo) / (yhi - ylo)) * (b - t);
    const n = rows.length, mx = gx.reduce((a, v) => a + v, 0) / n, my = zy.reduce((a, v) => a + v, 0) / n;
    let sxy = 0, sxx = 0, syy = 0; gx.forEach((v, i) => { sxy += (v - mx) * (zy[i] - my); sxx += (v - mx) ** 2; syy += (zy[i] - my) ** 2; });
    const slope = sxy / sxx, rr = sxy / Math.sqrt(sxx * syy);
    const s = fig(W, H, `Real data: 38 megabases of chromosome 18, GC content against the A-to-C excess; r = ${fmt(rr, 2)}`);
    s.append(R(X(xlo), t, X(36) - X(xlo), b - t, { fill: V('accent'), 'fill-opacity': 0.07 }), R(X(41), t, X(xhi) - X(41), b - t, { fill: V('accent-2'), 'fill-opacity': 0.07 }),
      T(X(33), b - 6, 'GC-poor', { 'font-size': 11, 'text-anchor': 'middle', fill: V('accent') }), T(X(45.5), b - 6, 'GC-rich', { 'font-size': 11, 'text-anchor': 'middle', fill: V('accent-2') }));
    [-5, 0, 5, 10, 15].forEach((v) => { if (v > yhi) return; s.append(L(l, Y(v), W - r, Y(v), { stroke: v ? V('line') : V('muted'), 'stroke-dasharray': v ? '2 3' : null }), T(l - 5, Y(v) + 4, (v > 0 ? '+' : v < 0 ? '−' : '') + Math.abs(v), { 'font-size': 11, 'text-anchor': 'end', fill: V('muted') })); });
    [30, 35, 40, 45, 50].forEach((v) => s.append(T(X(v), b + 15, v + '%', { 'font-size': 11, 'text-anchor': 'middle', fill: V('muted') })));
    s.append(L(X(31), Y(my + slope * (31 - mx)), X(49), Y(my + slope * (49 - mx)), { stroke: V('ink'), 'stroke-dasharray': '5 4', 'stroke-width': 1.2 }));
    rows.forEach((q, i) => {
      const g = q[3] < 0.36 ? V('accent') : q[3] >= 0.41 ? V('accent-2') : V('muted');
      hov(s.appendChild(S('circle', { cx: X(gx[i]), cy: Y(zy[i]), r: 4.2, fill: g, 'fill-opacity': 0.85, stroke: V('surface'), 'stroke-width': 0.8, class: 's7-fdot' })),
        `Megabase ${q[0]}: GC ${fmt(gx[i], 1)}%, ${fmt.pct(q[4], 1)} variants against ${fmt.pct(q[5], 1)} predicted (z ${q[6] > 0 ? '+' : ''}${fmt(q[6], 1)})`, say);
    });
    s.append(FT(W - r, t + 13, `r = ${fmt(rr, 2).replace('-', '−')}`, { 'text-anchor': 'end', weight: 700 }),
      T(W / 2 + l / 2, H - 6, 'GC content of the megabase', { 'font-size': 11, 'text-anchor': 'middle', fill: V('muted') }),
      T(11, (t + b) / 2, 'A-to-C excess (z)', { 'font-size': 11, fill: V('muted'), 'text-anchor': 'middle', transform: `rotate(-90 11 ${(t + b) / 2})` }));
    const sub = D.mb.chr18.subsets;
    const mini = (lbl, k, col) => { const q = sub[k]; return el('div', { class: 's7-mini' }, el('span', { class: 's7-mini-l' }, `${lbl} (${q.n_mbs})`), pileSvg(q.sig_o1, 20, 20, 8, 2, col),
      el('span', { class: 's7-mini-v' }, `${q.sig_o1}/20 · ${q.sig_o2}/190 pairs · W ${fmt.int(q.W)}`)); };
    host.append(s, el('div', { class: 's7-minis', role: 'group', 'aria-label': 'Audits split by megabase GC content' },
      el('div', { class: 's7-mini-h' }, 'Audit split by megabase GC (positions over the bar):'),
      mini('GC-poor', 'low', V('accent')), mini('middle', 'mid', V('muted')), mini('GC-rich', 'high', V('accent-2'))));
  }

  // Card 3: two compact audit cards, Baymer 9-letter against Roulette, CpG C-to-T on chromosome 22.
  function fCpg(host) {
    const c = D.g22.classes['C>T_CpG'], b9 = c.models[4], ro = c.models[5], w = D.fd.cpg_weight;
    host.append(el('div', { class: 's7-pair' },
      card({ title: 'Baymer, 9 letters', o1: [b9.sig_o1, 20], o2: [b9.sig_o2, 190], weight: w.Baymer_9mer, wmax: w.Baymer_9mer, fit: b9.auroc }),
      card({ title: 'Roulette', o1: [ro.sig_o1, 20], o2: [ro.sig_o2, 190], weight: w['Roulette_v5.2'], wmax: w.Baymer_9mer, fit: ro.auroc })),
    el('p', { class: 's7-fcap' }, `C to T at CpG sites, held-out chromosome 22, ${fmt.int(c.n_audit)} sites. Filled squares are leftovers over the bar.`));
  }

  // Card 4a: SpliceAI's audit card on the hard benchmark, 5' sites (manuscript and splicing_exports_summary.json counts).
  function fSpliceCard(host) {
    const h = D.fd.spliceai_hard['5ss'], cst = D.sp.hard['5ss'].audits.Null_Const;
    host.append(card({ title: 'SpliceAI · 5′ sites · hard decoys', o1: [h.sig_o1, h.n_tested_o1], o2: [h.sig_o2, h.n_tested_o2], weight: h.total_weight, wmax: cst.total_weight,
      fit: D.sp.hard['5ss'].audits.SpliceAI_10k.auroc, foot: `bar: against ${fmt.int(cst.total_weight)} for a model that knows nothing` }));
  }

  // Card 4b: planted-effect power, tries (of 20) in which a planted pair was found.
  function fPower(host, say) {
    const W = 360, H = 214, l = 34, b = 168, t = 26, P = D.fd.power;
    const Y = (v) => b - (v / 20) * (b - t);
    const s = fig(W, H, 'Real results: in how many of 20 tries the audit found a planted pair effect, by size, at 5′ and 3′ sites');
    [0, 10, 20].forEach((v) => s.append(L(l, Y(v), W - 6, Y(v), { stroke: v ? V('line') : V('muted'), 'stroke-dasharray': v ? '2 3' : null }), T(l - 5, Y(v) + 4, v, { 'font-size': 11, 'text-anchor': 'end', fill: V('muted') })));
    s.append(T(10, (t + b) / 2, 'tries caught (of 20)', { 'font-size': 11, fill: V('muted'), 'text-anchor': 'middle', transform: `rotate(-90 10 ${(t + b) / 2})` }));
    const gw = (W - l - 10) / 4, bw = 20;
    P['5ss'].rows.forEach((row, ci) => {
      const cx = l + gw * ci + gw / 2, none = ci === 0;
      [['5ss', V('accent'), '5′'], ['3ss', V('accent-2'), '3′']].forEach(([k, col, nm], j) => {
        const rw = P[k].rows[ci], v = none ? rw[3] : rw[2], x = cx - bw - 2 + j * (bw + 4);
        const g = S('g');
        g.append(R(x, Y(v) - (v ? 0 : 1.5), bw, Math.max(1.5, b - Y(v)), { fill: none ? V('muted') : col, 'fill-opacity': none ? 0.6 : 0.9 }), R(x, t, bw, b - t, { fill: 'transparent' }),
          T(x + bw / 2, Y(v) - 4, v, { 'font-size': 11, 'text-anchor': 'middle', fill: V('ink') }));
        hov(g, none ? `${nm} sites, nothing planted: a false pair hit in ${v} of 20 tries` : `${nm} sites, planted pair multiplying the odds ${fmt(rw[1], 2)}-fold: found in ${v} of 20 tries`, say);
        s.append(g);
      });
      s.append(T(cx, b + 16, none ? 'nothing' : `${fmt(row[1], 1)}×`, { 'font-size': 12, 'text-anchor': 'middle', weight: ci === 3 ? 700 : 400 }),
        T(cx, b + 29, none ? '(false alarms)' : '', { 'font-size': 10, 'text-anchor': 'middle', fill: V('muted') }));
    });
    s.append(T(l + 2, 14, 'planted pair, change in odds:', { 'font-size': 11, fill: V('muted') }),
      R(W - 118, 6, 10, 10, { fill: V('accent') }), T(W - 104, 15, '5′ sites', { 'font-size': 11 }), R(W - 58, 6, 10, 10, { fill: V('accent-2') }), T(W - 44, 15, '3′ sites', { 'font-size': 11 }));
    host.append(s, el('p', { class: 's7-fcap' }, `Real results: SpliceAI's predictions taken as the truth, one missed pair effect added, outcomes simulated, the audit re-run. Information: W ${fmt.int(P['5ss'].W)} at 5′ sites, ${fmt.int(P['3ss'].W)} at 3′.`));
  }

  // Card 5: MaxEntScan order-1 leftovers at 3' sites, hard decoys up, random chr9 decoys down, each scaled to its own largest.
  function fMaxent(host, say) {
    const hd = D.fd.maxent3.hard, c9 = D.fd.maxent3.chr9, W = 380, H = 214, l = 12, r = 8, mid = 112, up = 70, dn = 58;
    const slots = [...range(-35, -1), ...range(1, 5)], sw = (W - l - r) / slots.length, Xs = (pos) => l + slots.indexOf(pos) * sw;
    const s = fig(W, H, 'Real data: MaxEntScan leftovers at each position around 3′ sites, two benchmarks; the largest sit at −25 to −21, outside its 23-letter window');
    s.append(R(Xs(-20), 20, Xs(3) + sw - Xs(-20), H - 50, { fill: V('accent-2'), 'fill-opacity': 0.09, stroke: V('accent-2'), 'stroke-opacity': 0.5 }),
      T((Xs(-20) + Xs(3) + sw) / 2, 14, 'MaxEntScan reads these 23', { 'font-size': 11, 'text-anchor': 'middle', fill: V('accent-2') }),
      T((Xs(-25) + Xs(-21) + sw) / 2, 14, '−25 to −21', { 'font-size': 11, 'text-anchor': 'middle', fill: V('accent'), weight: 700 }));
    const m1 = Math.max(...hd.o1.map((q) => q[1])), m2 = Math.max(...c9.o1.map((q) => q[1]));
    const f9 = new Map(c9.o1.map((q) => [q[0], q]));
    hd.o1.forEach(([pos, f, pa]) => {
      const q9 = f9.get(pos), x = Xs(pos) + 1, bw = sw - 2, bp = pos >= -25 && pos <= -21, col = bp ? V('accent') : V('muted');
      const h1 = (f / m1) * up, h2 = q9 ? (q9[1] / m2) * dn : 0, g = S('g');
      g.append(R(x, mid - h1, bw, h1, { fill: col, 'fill-opacity': pa < 0.05 ? (bp ? 1 : 0.7) : 0.3 }), R(x, mid + 2, bw, h2, { fill: col, 'fill-opacity': q9 && q9[2] < 0.05 ? (bp ? 0.85 : 0.55) : 0.25 }),
        R(x, mid - up, bw, up + dn + 2, { fill: 'transparent' }));
      hov(g, `Position ${off(pos)}: score ${fmt(f, 1)} on hard decoys${pa < 0.05 ? ' (over the bar)' : ''}; ${q9 ? fmt(q9[1], 1) : '–'} on random decoys${q9 && q9[2] < 0.05 ? ' (over the bar)' : ''}`, say);
      s.append(g);
    });
    s.append(R(Xs(-2) + 1, mid - 8, sw * 2 - 2, 18, { rx: 2, fill: V('surface-2'), stroke: V('line') }), T(Xs(-1), mid + 5, 'AG', { 'font-size': 10, 'text-anchor': 'middle', weight: 700 }));
    s.append(L(l, mid + 1, W - r, mid + 1, { stroke: V('muted') }),
      T(l + 2, mid - up - 4 + 18, 'hard decoys', { 'font-size': 11, fill: V('muted') }), T(l + 2, mid + dn - 2, 'random decoys', { 'font-size': 11, fill: V('muted') }));
    [-35, -30, -25, -20, -15, -10, -5, 1, 5].forEach((p) => s.append(T(Xs(p) + sw / 2, H - 14, off(p), { 'font-size': 10, 'text-anchor': 'middle', fill: V('muted') })));
    s.append(T(W / 2, H - 2, 'position relative to the intron–exon junction', { 'font-size': 10, 'text-anchor': 'middle', fill: V('muted') }));
    host.append(s, el('p', { class: 's7-fcap' }, `Bar height is the leftover score, scaled to the largest on each benchmark; faint bars are under the bar. Hard decoys: W ${fmt.int(hd.W)}; random decoys: W ${fmt.int(c9.W)}.`));
  }

  // Card 6: BRCA2 assay, share of spread accounted for (R²) on GT and GC donors.
  function fAssay(host) {
    const w = D.fd.wong, W = 380, H = 212, x0 = 128, x1 = 330, X = (v) => x0 + Math.max(0, v) * (x1 - x0);
    const s = fig(W, H, 'Real data: share of the measured spread accounted for, GT and GC donor versions of the BRCA2 exon 17 assay');
    [0, 0.5, 1].forEach((v) => s.append(L(X(v), 46, X(v), H - 30, { stroke: v ? V('line') : V('muted'), 'stroke-dasharray': v ? '2 3' : null }), T(X(v), H - 17, v ? fmt(v, 1) : '0', { 'font-size': 11, 'text-anchor': 'middle', fill: V('muted') })));
    const groups = [['GT donors', `${fmt.int(w.GT.n)} versions, spread ${fmt(w.GT.var_y, 2)}`, [['SpliceAI', w.GT.R2_SpliceAI_GE_subsetfit], ['MaxEntScan', w.GT.R2_MaxEntScan_GE_subsetfit], ['trained on assay', w.GT.R2_GE_Pairwise]]],
      ['GC donors', `${fmt.int(w.GC.n)} versions, spread ${fmt(w.GC.var_y, 2)}`, [['SpliceAI', w.GC.R2_SpliceAI_GE_subsetfit], ['MaxEntScan', w.GC.R2_MaxEntScan_GE_subsetfit], ['trained on assay', w.GC.R2_GE_Pairwise]]]];
    groups.forEach(([name, sub, bars], gi) => {
      const y0 = 22 + gi * 80;
      s.append(FT(4, y0 + 10, name, { weight: 650 }), T(4, y0 + 24, sub, { 'font-size': 9.5, fill: V('muted') }));
      bars.forEach(([lbl, v], j) => {
        const yy = y0 + 28 + j * 16;
        const dashed = j === 2, col = j === 0 ? V('accent') : V('muted');
        s.append(T(x0 - 6, yy + 11, lbl, { 'font-size': 10.5, 'text-anchor': 'end', fill: j === 0 ? V('accent') : V('ink') }),
          R(X(0), yy + 2, Math.max(1.5, X(v) - X(0)), 12, dashed ? { fill: 'none', stroke: V('ink'), 'stroke-dasharray': '4 3' } : { fill: col }),
          T(X(v) + 5, yy + 12, v < 0.005 ? '0.00' : fmt(v, 2), { 'font-size': 11, weight: j === 0 ? 700 : 400 }));
      });
    });
    s.append(T((x0 + x1) / 2, H - 3, 'R²: share of the spread accounted for', { 'font-size': 10, 'text-anchor': 'middle', fill: V('muted') }));
    host.append(s);
  }

  const FIND = { ladder: fLadder, chr18: fChr18, cpg: fCpg, 'spliceai-card': fSpliceCard, power: fPower, maxent: fMaxent, assay: fAssay };
  root.querySelectorAll('.finding-plot[data-plot]').forEach((host) => {
    const fn = FIND[host.dataset.plot], cardEl = host.closest('.finding');
    const ro = cardEl && cardEl.querySelector('.s7-readout'), def = ro ? ro.textContent : '';
    const say = (t) => { if (ro) ro.textContent = t || def; };
    if (!fn) return;
    try { fn(host, say); } catch (e) { console.error(ID, 'finding', host.dataset.plot, e); host.append(el('p', { class: 'sec-error' }, 'This plot failed to draw: ' + e.message)); }
  });

  // ---------- steps: each step's interactive draws the first time the step is opened ----------
  const BUILD = { card: exCard, heldout: exHeldout, 'window-toy': exWindowToy, ladder: exLadder, confirm: exConfirm, cpg: exCpg, rounding: exRounding,
    'standin-toy': exStandin, chr18: exChr18, maxent: exMaxent, weight: exWeight, planted: exPlanted, assay: exAssay, gains: exGains };
  const steps = () => [...root.querySelectorAll('details.step[data-step]')];
  const drawn = new Set();
  function drawStep(det) {
    const key = det.dataset.step;
    if (drawn.has(key)) return;
    drawn.add(key);
    const body = det.querySelector('.ex-body'), fn = BUILD[key];
    if (!body || !fn) return;
    body.replaceChildren();
    try { fn(body); } catch (e) { console.error(ID, key, e); body.append(el('p', { class: 'sec-error' }, 'This step failed to draw: ' + e.message)); }
  }
  steps().forEach((det) => det.addEventListener('toggle', () => { if (det.open) drawStep(det); }));
  steps().forEach((det) => { if (det.open) drawStep(det); }); // opened before init ran (the page's "Open all")
  root.querySelectorAll('[data-s7-all]').forEach((b) => b.addEventListener('click', () => {
    const open = b.getAttribute('data-s7-all') === 'open';
    steps().forEach((d) => { d.open = open; if (open) drawStep(d); });
  }));

  function openStep(key, smooth) {
    const det = root.querySelector(`details.step[data-step="${key}"]`);
    if (!det) return false;
    const panel = root.closest('details');
    if (panel && !panel.open) panel.open = true;
    det.open = true;
    drawStep(det);
    setTimeout(() => det.scrollIntoView({ block: 'start', behavior: smooth && !kit.reducedMotion() ? 'smooth' : 'instant' }), 0);
    return true;
  }
  function stepNum(key) { const d = root.querySelector(`details.step[data-step="${key}"] .step-num`); return d ? d.textContent : ''; }
  // Breadcrumbs in the finding cards: open and scroll to the step without a hashchange (which would scroll to the panel top first).
  root.querySelectorAll('a[data-go]').forEach((a) => a.addEventListener('click', (e) => {
    if (e.button !== 0 || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey) return;
    if (!openStep(a.dataset.go, true)) return;
    e.preventDefault();
    try { history.replaceState(null, '', `#${ID}/${a.dataset.go}`); } catch (err) { /* file:// or sandboxed */ }
  }));
  // Deep links: #07-apps-models/<key>, and the older element ids #07-apps-models-<key>.
  const HASH = /^#07-apps-models[/-]([\w-]+)$/;
  function openFromHash() { const mm = HASH.exec(location.hash); if (mm) openStep(mm[1], false); }
  addEventListener('hashchange', openFromHash);
  openFromHash();
}
