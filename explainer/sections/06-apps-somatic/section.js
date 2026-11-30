// Section 06-apps-somatic: Applications: mutational processes in tumours.
// Real numbers come from data/*.json (extracted from the WEFT repository; each file names its source)
// or from the source-cited constants below (design/06-apps-somatic.md). Toy demonstrations use kit.rng seeds.

const ID = '06-apps-somatic';
let K = null;
const BASES = ['A', 'C', 'G', 'T'];
const CODE = { A: 0, C: 1, G: 2, T: 3 };
const PARTNER = { A: 'T', C: 'G', G: 'C', T: 'A' };
const PARTNER_CELLS = [3, 6, 9, 12];
const cache = {};

// ---------- small helpers ----------
const E = (...a) => K.el(...a);
const S = (...a) => K.svg(...a);
function box(w, h, cls = '') { return S('svg', { viewBox: `0 0 ${w} ${h}`, class: ('fig ' + cls).trim() }); }
function T(x, y, s, a = {}) {
  const { fill, ...rest } = a;
  const n = S('text', { x, y, ...rest }, s);
  if (fill) n.style.fill = fill;
  return n;
}
function clear(n) { while (n && n.firstChild) n.removeChild(n.firstChild); }
const mn = (s) => String(s).replace(/-/g, '−');
function sg(v, d = 3) { const r = Number(v).toFixed(d); if (Number(r) === 0) return (0).toFixed(d); return (v > 0 ? '+' : '') + mn(r); }
function P(x) { return x > 0 ? '+' + x : x < 0 ? '−' + (-x) : '0'; }
const pl = (a, b) => `(${P(a)},${P(b)})`;
const fi = (x) => K.fmt.int(x);
const fx = (x, d = 2) => K.fmt(x, d);
const f1c = (x) => Number(x).toLocaleString('en-GB', { minimumFractionDigits: 1, maximumFractionDigits: 1 });
function lin(d0, d1, r0, r1) { return (v) => r0 + ((v - d0) / (d1 - d0)) * (r1 - r0); }
function logs(d0, d1, r0, r1) { const a = Math.log10(d0), b = Math.log10(d1); return (v) => r0 + ((Math.log10(Math.max(v, 1e-12)) - a) / (b - a)) * (r1 - r0); }
function pearson(a, b) {
  const n = a.length, ma = a.reduce((s, v) => s + v, 0) / n, mb = b.reduce((s, v) => s + v, 0) / n;
  let sab = 0, saa = 0, sbb = 0;
  for (let i = 0; i < n; i++) { sab += (a[i] - ma) * (b[i] - mb); saa += (a[i] - ma) ** 2; sbb += (b[i] - mb) ** 2; }
  return sab / Math.sqrt(saa * sbb);
}
function loadData(name) { if (!cache[name]) cache[name] = K.loadJson(ID, 'data/' + name); return cache[name]; }
function tagRow(panel, t) {
  const note = E('span', { class: 'ex-tagnote' }, t.text || '');
  panel.append(E('div', { class: 'ex-tagrow' }, t.toy ? K.toyBadge() : E('span', { class: 'ex-real' }, 'real data'), note));
  return note;
}
function cap(panel, s) { const p = E('p', { class: 'kit-caption' }, s); panel.append(p); return p; }
function small(s) { return E('p', { class: 'ex-small' }, s); }
function seg(labels, onPick, initial = 0, aria = 'choose') {
  let cur = initial;
  const btns = labels.map((l, i) => K.button(l, () => set(i, true)));
  const wrap = E('div', { class: 'kit-row ex-seg', role: 'group', 'aria-label': aria }, ...btns);
  function set(i, fire) { cur = i; btns.forEach((b, j) => b.setAttribute('aria-pressed', j === i ? 'true' : 'false')); if (fire) onPick(i); }
  set(initial, false);
  return { el: wrap, set, get index() { return cur; } };
}
function check(label, onChange, checked = false) {
  const input = E('input', { type: 'checkbox', checked });
  input.addEventListener('change', () => onChange(input.checked));
  return { el: E('label', { class: 'ex-check' }, input, ' ' + label), input };
}
function row(...kids) { return E('div', { class: 'kit-row' }, ...kids); }
function scroller(fig, cls = '') { return E('div', { class: ('scrollx ' + cls).trim() }, fig); }

function tile(parent, x, y, s, b, o = {}) {
  const known = CODE[b] !== undefined;
  const g = S('g', { transform: `translate(${x},${y})`, class: (o.cls || '') + (o.onclick ? ' clickable' : '') || null });
  g.append(S('rect', { width: s, height: s, rx: Math.min(3, s / 5), fill: known ? K.baseColor(b) : 'var(--surface-2)', stroke: o.stroke || (known ? 'none' : 'var(--line)'), 'stroke-width': o.sw || 1, opacity: o.op == null ? 1 : o.op }));
  if (s >= 10) g.append(T(s / 2, s / 2 + s * 0.23, b, { 'text-anchor': 'middle', 'font-size': (s * 0.62).toFixed(1), 'font-weight': 700, class: known ? 'tile-t' : 'tile-u' }));
  if (o.title) g.append(S('title', {}, o.title));
  if (o.onclick) g.addEventListener('click', o.onclick);
  parent.append(g);
  return g;
}
function cross(parent, cx, cy, r, color = 'var(--bad)', w = 2.5) {
  parent.append(S('path', { d: `M${cx - r},${cy - r}L${cx + r},${cy + r}M${cx + r},${cy - r}L${cx - r},${cy + r}`, stroke: color, 'stroke-width': w, 'stroke-linecap': 'round' }));
}
// A 4x4 grid of 16-cell log-odds values. Positive cells --accent, negative --muted; opacity follows |value| / scale.
function heat(parent, x, y, size, cells, o = {}) {
  const c = size / 4, g = S('g', { transform: `translate(${x},${y})` }), scale = o.scale || 0.46, out = [];
  if (o.title) g.append(T(size / 2, -24, o.title, { 'text-anchor': 'middle', 'font-size': 13, 'font-weight': 600 }));
  BASES.forEach((b, i) => {
    g.append(T(-7, i * c + c / 2 + 4, b, { 'text-anchor': 'end', 'font-size': 12, 'font-weight': 700, fill: K.baseColor(b) }));
    g.append(T(i * c + c / 2, -7, b, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, fill: K.baseColor(b) }));
  });
  for (let r = 0; r < 4; r++) for (let k = 0; k < 4; k++) {
    const i = 4 * r + k, v = cells ? cells[i] : null;
    const cell = S('g', { transform: `translate(${k * c},${r * c})`, class: 'hcell' });
    cell.append(S('rect', { x: 1, y: 1, width: c - 2, height: c - 2, rx: 3, fill: v == null ? 'var(--surface-2)' : v >= 0 ? 'var(--accent)' : 'var(--muted)', 'fill-opacity': v == null ? 1 : (0.05 + 0.85 * Math.min(1, Math.abs(v) / scale)).toFixed(3) }));
    if (v != null) cell.append(T(c / 2, c / 2 + 4, sg(v, 3), { 'text-anchor': 'middle', 'font-size': Math.max(9, Math.min(12, c * 0.27)).toFixed(1), class: 'halo' }));
    if (o.partner && PARTNER_CELLS.includes(i)) cell.append(S('rect', { x: 2, y: 2, width: c - 4, height: c - 4, rx: 3, fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2.2 }));
    if (o.onCell) { cell.classList.add('clickable'); cell.addEventListener('mouseenter', () => o.onCell(i)); cell.addEventListener('click', () => o.onCell(i)); }
    g.append(cell); out.push(cell);
  }
  if (o.axes) g.append(T(size / 2, size + 15, `rows: base at ${mn(o.axes[0])} · columns: base at ${mn(o.axes[1])}`, { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
  parent.append(g);
  return out;
}
function ruler(parent, x0, y, w, o = {}) {
  const lo = o.lo ?? -15, hi = o.hi ?? 15, xOf = lin(lo, hi, x0, x0 + w), g = S('g', {}), st = w / (hi - lo);
  if (o.matched !== false) g.append(S('rect', { x: xOf(-1) - st / 2, y: y - 7, width: st * 3, height: 14, rx: 3, fill: 'var(--muted)', 'fill-opacity': 0.22 }));
  g.append(S('line', { x1: x0, x2: x0 + w, y1: y, y2: y, stroke: 'var(--line)', 'stroke-width': 1.5 }));
  for (let p = lo; p <= hi; p++) {
    const big = p === 0 || p % 5 === 0;
    g.append(S('line', { x1: xOf(p), x2: xOf(p), y1: y - (big ? 5 : 3), y2: y + (big ? 5 : 3), stroke: 'var(--muted)' }));
    if (big && o.labels !== false) g.append(T(xOf(p), y + 17, P(p), { 'text-anchor': 'middle', 'font-size': o.fs || 10, class: 'muted-t' }));
  }
  g.append(S('circle', { cx: xOf(0), cy: y, r: 3.5, fill: 'var(--accent)' }));
  parent.append(g);
  return xOf;
}
function arc(parent, xOf, a, b, y, o = {}) {
  const xa = xOf(a), xb = xOf(b), h = (o.h0 ?? 6) + Math.abs(xb - xa) * (o.k ?? 0.42);
  const p = S('path', { d: `M${xa},${y} Q${(xa + xb) / 2},${y - 2 * h} ${xb},${y}`, fill: 'none', stroke: o.color || 'var(--accent)', 'stroke-width': o.w || 2, 'stroke-dasharray': o.dash || null, opacity: o.op ?? 1, 'stroke-linecap': 'round' });
  if (o.title) p.append(S('title', {}, o.title));
  parent.append(p);
  return p;
}
function hairGlyph(parent, cx, y, k, sc = 1) {
  const dx = 7 * sc, st = 6 * sc, g = S('g', { stroke: 'var(--ink)', fill: 'none', 'stroke-width': 1.4, opacity: 0.8 });
  const len = 8 * sc + Math.max(k, 1) * st + 3 * sc;
  g.append(S('path', { d: `M${cx - dx},${y + 8 * sc} A${dx},${8 * sc} 0 0 1 ${cx + dx},${y + 8 * sc}` }));
  g.append(S('line', { x1: cx - dx, y1: y + 8 * sc, x2: cx - dx, y2: y + len }));
  g.append(S('line', { x1: cx + dx, y1: y + 8 * sc, x2: cx + dx, y2: y + len }));
  for (let i = 0; i < k; i++) g.append(S('line', { x1: cx - dx, x2: cx + dx, y1: y + 8 * sc + (i + 0.7) * st, y2: y + 8 * sc + (i + 0.7) * st, stroke: 'var(--good)', 'stroke-width': 2 }));
  parent.append(g);
}
// Grid A, grid B and a 16-point scatter, with cell <-> point highlight; Pearson r computed here.
function compare16(fig, A, B, o = {}) {
  const sz = 160, ga = [], gb = [];
  const hl = (i) => { [ga, gb, pts].forEach((arr) => arr.forEach((n, j) => n.classList.toggle('hl', j === i))); if (o.onHl) o.onHl(i); };
  const pts = [];
  ga.push(...heat(fig, 40, 60, sz, A.cells, { title: A.title, partner: o.partner, scale: o.scale, axes: o.axes, onCell: hl }));
  gb.push(...heat(fig, 270, 60, sz, B.cells, { title: B.title, partner: o.partner, scale: o.scale, axes: o.axes, onCell: hl }));
  (A.sub || []).forEach((s, j) => fig.append(T(40 + sz / 2, 60 + sz + 34 + j * 15, s, { 'text-anchor': 'middle', 'font-size': 11 })));
  (B.sub || []).forEach((s, j) => fig.append(T(270 + sz / 2, 60 + sz + 34 + j * 15, s, { 'text-anchor': 'middle', 'font-size': 11 })));
  const m = Math.max(...A.cells.map(Math.abs), ...B.cells.map(Math.abs)) * 1.1, X0 = 500, Y0 = 60, W = 170;
  const sx = lin(-m, m, X0, X0 + W), sy = lin(-m, m, Y0 + W, Y0);
  fig.append(S('rect', { x: X0, y: Y0, width: W, height: W, fill: 'none', stroke: 'var(--line)' }));
  fig.append(S('line', { x1: sx(-m), y1: sy(-m), x2: sx(m), y2: sy(m), stroke: 'var(--muted)', 'stroke-dasharray': '4 3' }));
  fig.append(S('line', { x1: sx(0), y1: Y0, x2: sx(0), y2: Y0 + W, stroke: 'var(--line)' }));
  fig.append(S('line', { x1: X0, y1: sy(0), x2: X0 + W, y2: sy(0), stroke: 'var(--line)' }));
  A.cells.forEach((v, i) => {
    const c = S('circle', { cx: sx(v), cy: sy(B.cells[i]), r: 4.5, fill: PARTNER_CELLS.includes(i) ? 'var(--accent)' : 'var(--muted)', class: 'hpt clickable' }, S('title', {}, `${BASES[i >> 2]}·${BASES[i & 3]}: ${sg(v)} and ${sg(B.cells[i])}`));
    c.addEventListener('mouseenter', () => hl(i)); c.addEventListener('click', () => hl(i));
    fig.append(c); pts.push(c);
  });
  fig.append(T(X0 + W / 2, Y0 + W + 16, 'x: ' + (o.xLab || 'left grid'), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
  fig.append(T(X0 + W / 2, Y0 + W + 30, 'y: ' + (o.yLab || 'right grid'), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
  const r = pearson(A.cells, B.cells);
  fig.append(T(X0 + W / 2, Y0 - 12, `agreement of the 16 cells: r = ${fx(r, 3)}`, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 600 }));
  return r;
}

// ---------- E1: what is being compared (toy) ----------
const E1_EXCL = 20, E1_HALF = 5;
function e1Genome(seed) {
  const r = K.rng(seed), starts = [7, 22, 41, 59, 83, 104];
  const g = Array.from({ length: 121 }, () => BASES[r.int(4)]);
  for (const s of starts) { g[s] = 'T'; g[s + 1] = 'C'; g[s + 2] = 'A'; }
  for (let i = 0; i < 119; i++) if (!starts.includes(i) && g[i] === 'T' && g[i + 1] === 'C' && g[i + 2] === 'A') g[i + 2] = 'G';
  const cands = starts.filter((s) => s !== 59).map((s) => s + 1);
  const eligible = cands.filter((c) => Math.abs(c - 60) > E1_EXCL);
  const chosen = r.shuffle(eligible).slice(0, 3).sort((a, b) => a - b);
  return { g, cands, eligible, chosen };
}
const winOf = (g, c) => g.slice(c - E1_HALF, c + E1_HALF + 1);
function rowTiles(parent, x, y, s, bases, o = {}) {
  const g = S('g', { transform: `translate(${x},${y})` });
  bases.forEach((b, j) => tile(g, j * (s + 2), 0, s, b));
  if (o.label) g.append(T(-6, s * 0.75, o.label, { 'text-anchor': 'end', 'font-size': Math.min(12, s * 0.6), class: 'muted-t' }));
  parent.append(g);
  return g;
}
function e1A(panel) {
  tagRow(panel, { toy: true, text: 'toy data; real windows are ±15 bp, the search range is ±500 bp and the exclusion zone is ±32 bp (here ±5, ±60 and ±20)' });
  let seed = 601, clicks = 0, extra = [], anims = [];
  const fig = box(1000, 470, 'wide'), wrap = scroller(fig);
  const holder = E('div');
  panel.append(row(K.button('New mutation', () => { clicks++; seed = 601 + clicks; extra = []; st.go(st.index); }), K.button('Repeat ×12', () => { extra = Array.from({ length: 12 }, (_, k) => e1Genome(seed + 1000 + k)); st.go(3); })), holder);
  const st = K.stepper(holder, [
    { title: 'Cut', text: 'Cut a window around the mutation.', enter: (s) => draw(1, s) },
    { title: 'Stack', text: 'Copy the window into the mutated pile, numbering positions from the mutated base.', enter: (s) => draw(2, s) },
    { title: 'Find controls', text: 'Find the other sites with the same centre, TCA. Sites inside the exclusion zone are crossed out; three of the rest are picked at random.', enter: (s) => draw(3, s) },
    { title: 'Stack controls', text: 'Cut the same window around each control and stack them, aligned on the centre.', enter: (s) => draw(4, s) },
  ]);
  cap(panel, 'One mutated window and its three controls. The centre three bases are the same in all four rows, so any difference the method finds must come from the other positions, or from how the other positions combine with these. "Repeat ×12" runs 12 more toy mutations and leaves a stack of 13 mutated and 39 control rows.');
  function fly(g, fromX, fromY, fromS, toX, toY) {
    g.setAttribute('transform', `translate(${fromX},${fromY}) scale(${fromS})`);
    anims.push(K.animate(650, (t) => { const e = t * (2 - t), s = fromS + (1 - fromS) * e; g.setAttribute('transform', `translate(${fromX + (toX - fromX) * e},${fromY + (toY - fromY) * e}) scale(${s})`); }));
  }
  function draw(step, stage) {
    if (stage && !stage.contains(wrap)) stage.append(wrap);
    anims.forEach((a) => a.cancel()); anims = [];
    clear(fig);
    const d = e1Genome(seed), tw = 8, x0 = 16, yR = 34, rx = (i) => x0 + i * tw;
    fig.append(T(x0, 16, 'A stretch of genome: 121 bases, positions counted from the mutated base', { 'font-size': 12, class: 'muted-t' }));
    if (step >= 3) {
      fig.append(S('rect', { x: rx(60 - E1_EXCL) - 1, y: yR - 6, width: (2 * E1_EXCL + 1) * tw + 2, height: tw + 12, fill: 'var(--bad)', 'fill-opacity': 0.1, rx: 3 }));
      fig.append(T(rx(60), yR + 34, 'exclusion zone', { 'text-anchor': 'middle', 'font-size': 10, fill: 'var(--bad)' }));
    }
    d.g.forEach((b, i) => tile(fig, rx(i), yR, tw - 1, b));
    for (let i = 0; i <= 120; i += 20) fig.append(T(rx(i) + 3.5, yR + 22, P(i - 60), { 'text-anchor': 'middle', 'font-size': 9, class: 'muted-t' }));
    fig.append(S('rect', { x: rx(60) - 1.5, y: yR - 1.5, width: tw + 2, height: tw + 2, fill: 'none', stroke: 'var(--accent)', 'stroke-width': 2.5 }));
    fig.append(T(rx(60) + 3.5, yR - 5, '★', { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--accent)' }));
    d.cands.forEach((c) => {
      const chosen = step >= 3 && d.chosen.includes(c), out = Math.abs(c - 60) <= E1_EXCL;
      fig.append(S('rect', { x: rx(c) - 1.5, y: yR - 1.5, width: tw + 2, height: tw + 2, fill: 'none', stroke: chosen ? 'var(--ink)' : 'var(--muted)', 'stroke-width': chosen ? 2.5 : 1.5, class: step === 3 && !out ? 'pulse' : null }));
      if (step >= 3 && out) cross(fig, rx(c) + 3.5, yR + 3.5, 6);
      if (chosen) fig.append(T(rx(c) + 3.5, yR - 5, 'control ' + (d.chosen.indexOf(c) + 1), { 'text-anchor': 'middle', 'font-size': 9 }));
    });
    fig.append(S('rect', { x: rx(60 - E1_HALF) - 2, y: yR - 3, width: 11 * tw + 3, height: tw + 6, fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1.5, rx: 2 }));
    if (step >= 4) d.chosen.forEach((c) => fig.append(S('rect', { x: rx(c - E1_HALF) - 2, y: yR - 3, width: 11 * tw + 3, height: tw + 6, fill: 'none', stroke: 'var(--muted)', 'stroke-width': 1.5, rx: 2 })));
    if (step < 2) return;
    const many = step === 4 && extra.length > 0, ts = many ? 11 : 22, pitch = ts + 2, yS = 140;
    const colMut = 70, colCtl = many ? [250, 410, 570] : [430, 430, 430];
    const rowY = (j, k) => yS + (many ? j * (ts + 3) : k * (ts + 6));
    fig.append(T(colMut, yS - 34, many ? `mutated (${extra.length + 1})` : 'mutated', { 'font-size': 13, 'font-weight': 600, fill: 'var(--accent)' }));
    if (step >= 4) fig.append(T(colCtl[0], yS - 34, many ? `controls (${3 * (extra.length + 1)})` : 'controls', { 'font-size': 13, 'font-weight': 600, fill: 'var(--muted)' }));
    const posLabels = (x) => { for (let j = 0; j < 11; j++) fig.append(T(x + j * pitch + ts / 2, yS - 8, P(j - 5), { 'text-anchor': 'middle', 'font-size': many ? 8 : 10, class: 'muted-t' })); };
    posLabels(colMut);
    if (step >= 4) { (many ? colCtl : [colCtl[0]]).forEach(posLabels); }
    const nRows = many ? extra.length + 1 : 1, bandH = many ? nRows * (ts + 3) : 3 * (ts + 6);
    if (step >= 4) {
      const band = (x, h) => fig.append(S('rect', { x: x + 4 * pitch - 2, y: yS - 3, width: 3 * pitch + 2, height: h + 2, fill: 'var(--muted)', 'fill-opacity': 0.25, rx: 3 }));
      band(colMut, many ? bandH : ts + 2);
      (many ? colCtl : [colCtl[0]]).forEach((x) => band(x, bandH));
      fig.append(T(colCtl[0] + 5.5 * pitch, yS + bandH + 22, 'matched: identical by construction', { 'text-anchor': 'middle', 'font-size': 11 }));
    }
    const g0 = rowTiles(fig, colMut, rowY(0, 0), ts, winOf(d.g, 60));
    if (step === 2) fly(g0, rx(55), yR, tw / pitch, colMut, rowY(0, 0));
    if (step < 4) return;
    d.chosen.forEach((c, k) => {
      const g = rowTiles(fig, many ? colCtl[k] : colCtl[0], rowY(0, k), ts, winOf(d.g, c), { label: many ? null : 'control ' + (k + 1) });
      if (!many) fly(g, rx(c - 5), yR, tw / pitch, colCtl[0], rowY(0, k));
    });
    extra.forEach((x, j) => {
      rowTiles(fig, colMut, rowY(j + 1, 0), ts, winOf(x.g, 60));
      x.chosen.forEach((c, k) => rowTiles(fig, colCtl[k], rowY(j + 1, 0), ts, winOf(x.g, c)));
    });
  }
}
function e1B(panel) {
  tagRow(panel, { toy: true, text: 'toy data; positions of candidate sites are random' });
  let n = 0, picked = false, anim = null;
  const fig = box(1000, 360);
  panel.append(row(K.button('Pick controls', () => { picked = true; draw(true); }), K.button('Another mutation', () => { n++; picked = false; draw(false); })), scroller(fig));
  cap(panel, 'Controls are drawn from the same 1,000-base neighbourhood as the mutation and share its three-base centre.');
  function model() {
    const r = K.rng(602 + n), ticks = [];
    while (ticks.length < 14) { const p = r.int(1001) - 500; if (p !== 0 && !ticks.includes(p)) ticks.push(p); }
    ticks.sort((a, b) => a - b);
    const chosen = r.shuffle(ticks.filter((p) => Math.abs(p) > 32)).slice(0, 3).sort((a, b) => a - b);
    const rows = [0, 1, 2, 3].map(() => { const w = Array.from({ length: 11 }, () => BASES[r.int(4)]); w[4] = 'T'; w[5] = 'C'; w[6] = 'A'; return w; });
    return { ticks, chosen, rows };
  }
  function draw(animate) {
    if (anim) anim.cancel();
    clear(fig);
    const m = model(), xOf = lin(-500, 500, 60, 940), yL = 90;
    fig.append(S('rect', { x: xOf(-32), y: yL - 14, width: xOf(32) - xOf(-32), height: 28, fill: 'var(--bad)', 'fill-opacity': 0.12 }));
    fig.append(T(xOf(0), yL + 30, 'exclusion zone ±32', { 'text-anchor': 'middle', 'font-size': 10, fill: 'var(--bad)' }));
    fig.append(S('line', { x1: 60, x2: 940, y1: yL, y2: yL, stroke: 'var(--line)', 'stroke-width': 4, 'stroke-linecap': 'round' }));
    [-500, -250, 0, 250, 500].forEach((p) => fig.append(T(xOf(p), yL + 46, P(p), { 'text-anchor': 'middle', 'font-size': 11, class: 'muted-t' })));
    fig.append(T(500, 20, 'The 1,001 bases around one mutation (the line), with every other site whose centre is also TCA (ticks)', { 'text-anchor': 'middle', 'font-size': 12, class: 'muted-t' }));
    m.ticks.forEach((p) => fig.append(S('line', { x1: xOf(p), x2: xOf(p), y1: yL - 10, y2: yL + 10, stroke: 'var(--muted)', 'stroke-width': 2, opacity: Math.abs(p) <= 32 ? 0.3 : 1 })));
    fig.append(S('line', { x1: xOf(0), x2: xOf(0), y1: yL, y2: yL - 42, stroke: 'var(--accent)', 'stroke-width': 2 }));
    fig.append(S('circle', { cx: xOf(0), cy: yL - 46, r: 7, fill: 'var(--accent)' }));
    const pins = [];
    if (picked) m.chosen.forEach((p, k) => {
      const g = S('g', {});
      g.append(S('line', { x1: xOf(p), x2: xOf(p), y1: yL, y2: yL - 36, stroke: 'var(--ink)', 'stroke-width': 1.5 }));
      g.append(S('circle', { cx: xOf(p), cy: yL - 40, r: 6, fill: 'var(--muted)', stroke: 'var(--ink)' }));
      g.append(T(xOf(p), yL - 52, 'c' + (k + 1), { 'text-anchor': 'middle', 'font-size': 11 }));
      fig.append(g); pins.push(g);
    });
    const labels = ['mutated (0)', ...m.chosen.map((p, k) => `control ${k + 1} at ${P(p)}`)];
    m.rows.forEach((w, k) => {
      if (k > 0 && !picked) return;
      const y = 170 + k * 40;
      rowTiles(fig, 330, y, 26, w, { label: labels[k] });
      if (k === 0) fig.append(S('rect', { x: 330 + 4 * 28 - 2, y: 168, width: 3 * 28 + 2, height: (picked ? 4 : 1) * 40 - 10, fill: 'none', stroke: 'var(--muted)', 'stroke-dasharray': '4 3', rx: 3 }));
    });
    if (!picked) fig.append(T(500, 245, 'Press "Pick controls" to choose three sites outside the exclusion zone.', { 'text-anchor': 'middle', 'font-size': 12, class: 'muted-t' }));
    else fig.append(T(330 + 5.5 * 28, 340, 'centre TCA matched in all four rows', { 'text-anchor': 'middle', 'font-size': 11 }));
    if (animate && pins.length) anim = K.animate(500, (t) => pins.forEach((g) => g.setAttribute('transform', `translate(0,${(1 - t) * 40})`)));
  }
  draw(false);
}
function e1C(panel) {
  tagRow(panel, { toy: true, text: 'toy data; toy effect: extra G at +2 in mutated windows' });
  const r = K.rng(603);
  const mk = (mut) => { const w = Array.from({ length: 11 }, () => BASES[r.int(4)]); w[4] = 'T'; w[5] = 'C'; w[6] = 'A'; if (mut) w[7] = r() < 0.5 ? 'G' : ['A', 'C', 'T'][r.int(3)]; return w; };
  const mut = Array.from({ length: 20 }, () => mk(true)), ctl = Array.from({ length: 60 }, () => mk(false));
  let col = 7, sorted = false;
  const fig = box(900, 480);
  const posSeg = seg(Array.from({ length: 11 }, (_, j) => P(j - 5)), (i) => { col = i; draw(); }, 7, 'position');
  const ck = check('sort rows by this column', (v) => { sorted = v; draw(); });
  panel.append(row(E('span', { class: 'ex-small' }, 'Position:')), posSeg.el, ck.el, scroller(fig));
  cap(panel, 'The whole analysis is a comparison of these two walls, column by column and then pair of columns by pair of columns. Here the mutated wall has extra G at +2 (toy effect). Tap a column or a position button.');
  function wall(rows, x, y, name, color) {
    const s = 6, p = 7;
    const order = sorted ? rows.slice().sort((a, b) => CODE[a[col]] - CODE[b[col]]) : rows;
    fig.append(T(x, y - 22, `${name} (${rows.length} rows)`, { 'font-size': 12, 'font-weight': 600, fill: color }));
    for (let j = 0; j < 11; j++) fig.append(T(x + j * p + s / 2, y - 6, P(j - 5), { 'text-anchor': 'middle', 'font-size': 6.5, class: 'muted-t' }));
    order.forEach((w, i) => w.forEach((b, j) => fig.append(S('rect', { x: x + j * p, y: y + i * p, width: s, height: s, fill: K.baseColor(b) }))));
    fig.append(S('rect', { x: x + col * p - 1.5, y: y - 1.5, width: p + 2, height: rows.length * p + 2, fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2 }));
    for (let j = 0; j < 11; j++) {
      const hit = S('rect', { x: x + j * p, y, width: p, height: rows.length * p, fill: 'transparent', class: 'clickable' });
      hit.addEventListener('click', () => { col = j; posSeg.set(j, false); draw(); });
      fig.append(hit);
    }
  }
  function bars(rows, y, name) {
    const n = rows.length, x0 = 440, W = 420, cnt = BASES.map((b) => rows.filter((w) => w[col] === b).length);
    fig.append(T(x0, y - 8, `${name}: bases at ${P(col - 5)}`, { 'font-size': 12 }));
    let x = x0;
    cnt.forEach((c, i) => {
      const w = (W * c) / n;
      if (c) { fig.append(S('rect', { x, y, width: w, height: 30, fill: K.baseColor(BASES[i]) })); if (w > 26) fig.append(T(x + w / 2, y + 20, `${BASES[i]} ${c}`, { 'text-anchor': 'middle', 'font-size': 11, class: 'tile-t' })); }
      x += w;
    });
    fig.append(T(x0, y + 48, BASES.map((b, i) => `${b} ${fx((100 * cnt[i]) / n, 0)}%`).join('   '), { 'font-size': 11, class: 'muted-t' }));
  }
  function draw() {
    clear(fig);
    wall(mut, 60, 40, 'mutated', 'var(--accent)');
    wall(ctl, 220, 40, 'controls', 'var(--muted)');
    bars(mut, 90, 'mutated');
    bars(ctl, 200, 'controls');
    if (col >= 4 && col <= 6) fig.append(T(440, 300, 'This position is matched: both walls are identical here by construction.', { 'font-size': 12 }));
  }
  draw();
}

// ---------- E2: the generic floor (real) ----------
const E2_ORDER = [['SBS5_C', 'flat, age-related', 96459, true], ['SBS1', 'flat, age-related', 58720, true], ['SBS4', 'tobacco smoke', 94681, false], ['SBS2', 'APOBEC', 98283, false], ['SBS13', 'APOBEC', 98453, false], ['SBS7a', 'ultraviolet light', 94180, false], ['SBS17b', 'unknown cause', 99280, false]];
const E2_THR = 33.17;
// second_pass_closure.json -> steer8.scan.<cohort>.top6[0]
const E2_TOP = { SBS2: [-4, 2, 1764.8], SBS13: [1, 2, 1833.6], SBS7a: [-2, 1, 2649.6], SBS17b: [-2, -1, 3869.8], SBS4: [-2, -1, 1436.9], SBS1: [-2, -1, 573.2], SBS5_C: [-2, -1, 280.2] };
const FLOOR_PAIRS = [['m3m2', -3, -2, 'var(--accent)'], ['p2p3', 2, 3, 'var(--accent-2)']];
function e2A(panel, floor) {
  tagRow(panel, { text: 'nonPCAWG whole genomes, 7 cohorts; mutation counts under each name' });
  let mode = 0, N = 100000;
  const fig = box(1000, 420), out = E('p', { class: 'ex-readout', 'aria-live': 'polite' });
  const sl = K.slider({ label: 'Shrink every cohort to N mutations', min: 5000, max: 100000, step: 100, value: 100000, format: fi, onInput: (v) => { N = v; draw(); } });
  const modeSeg = seg(['statistic (G²)', 'effect size (pair information per window)'], (i) => { mode = i; const inp = sl.el.querySelector('input'); if (inp) inp.disabled = i === 1; draw(); });
  panel.append(modeSeg.el, sl.el, row(K.button('Set N to 9,393', () => { N = 9393; sl.set(9393); draw(); }), E('span', { class: 'ex-small' }, 'SBS5_C within one triplet (9,393 mutations): 0 hits in the real run.')), scroller(fig, 'wide-wrap'), out,
    small('Approximate: assumes the same effect size at a smaller sample. Rule used: shrunk G² = 9 + (G² − 9) × N ÷ cohort size, where 9 (the degrees of freedom of one pair test) is the value expected with no effect.'));
  cap(panel, 'Two neighbouring pairs are hits in every cohort shown, including the two flat signatures (band). Slide the sample size down: the flat cohorts\' bars sink under the threshold while the effect size has not changed. A hit count depends on how many mutations you have.');
  function draw() {
    clear(fig);
    const L = 90, R = 985, top = 34, bot = 320, g2 = mode === 0;
    const y = g2 ? logs(10, 5000, bot, top) : logs(1e-4, 0.05, bot, top);
    (g2 ? [10, 100, 1000] : [1e-4, 1e-3, 1e-2]).forEach((v) => { fig.append(S('line', { x1: L, x2: R, y1: y(v), y2: y(v), stroke: 'var(--line)' })); fig.append(T(L - 6, y(v) + 4, g2 ? fi(v) : String(v), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' })); });
    fig.append(T(L, 18, g2 ? 'pair G² (log scale: each gridline is ×10)' : 'pair information per window, nats (log scale: each gridline is ×10)', { 'font-size': 12, class: 'muted-t' }));
    const flatMax = Math.max(...E2_ORDER.filter((c) => c[3]).flatMap((c) => FLOOR_PAIRS.map(([k]) => (g2 ? floor.rows[c[0]][k].g2 : floor.rows[c[0]][k].kl_2))));
    fig.append(S('rect', { x: L, y: y(flatMax), width: R - L, height: bot - y(flatMax), fill: 'var(--warn)', 'fill-opacity': 0.16 }));
    fig.append(T(R - 4, y(flatMax) - 5, 'generic floor: reached by flat signatures', { 'text-anchor': 'end', 'font-size': 11, fill: 'var(--warn)' }));
    if (g2) { fig.append(S('line', { x1: L, x2: R, y1: y(E2_THR), y2: y(E2_THR), stroke: 'var(--ink)', 'stroke-dasharray': '6 4' })); fig.append(T(L + 4, y(E2_THR) - 5, 'threshold, about 33', { 'font-size': 11 })); }
    else fig.append(T(L + 4, top + 12, 'No threshold applies to effect size.', { 'font-size': 11 }));
    const gw = (R - L) / 7;
    let hits = 0;
    E2_ORDER.forEach(([c, kind, n, flat], i) => {
      const gx = L + i * gw + gw / 2;
      FLOOR_PAIRS.forEach(([k, , , col], side) => {
        const p = floor.rows[c][k];
        let v = g2 ? p.g2 : p.kl_2;
        if (g2) v = 9 + (v - 9) * Math.min(1, N / n);
        const hit = p.p_adj <= 0.05 && (!g2 || v >= E2_THR);
        if (hit && g2) hits++;
        const yv = y(Math.max(v, g2 ? 10.2 : 1.02e-4)), bx = gx - 34 + side * 36;
        fig.append(S('rect', { x: bx, y: yv, width: 30, height: bot - yv, fill: hit ? col : 'none', 'fill-opacity': 0.85, stroke: col, 'stroke-width': 2 }, S('title', {}, `${c} ${k === 'm3m2' ? '(−3,−2)' : '(+2,+3)'}: G² ${fx(p.g2, 1)}, information ${p.kl_2.toFixed(5)}, adjusted p ${p.p_adj.toPrecision(2)}`)));
        fig.append(T(bx + 15, yv - 4, g2 ? fx(v, v < 100 ? 1 : 0) : v.toFixed(4), { 'text-anchor': 'middle', 'font-size': 9 }));
        if (p.p_adj > 0.05 && g2) fig.append(T(bx + 15, yv - 15, 'not a hit', { 'text-anchor': 'middle', 'font-size': 8, class: 'muted-t' }));
      });
      fig.append(T(gx, bot + 18, c, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 600 }));
      fig.append(T(gx, bot + 33, kind, { 'text-anchor': 'middle', 'font-size': 9.5, class: 'muted-t' }));
      fig.append(T(gx, bot + 47, fi(n) + ' mutations', { 'text-anchor': 'middle', 'font-size': 9.5, class: 'muted-t' }));
      if (flat) fig.append(T(gx, bot + 62, 'flat', { 'text-anchor': 'middle', 'font-size': 10, fill: 'var(--warn)', 'font-weight': 700 }));
    });
    FLOOR_PAIRS.forEach(([, a, b, col], j) => { fig.append(S('rect', { x: 700 + j * 120, y: 8, width: 12, height: 12, fill: col })); fig.append(T(716 + j * 120, 18, pl(a, b), { 'font-size': 11 })); });
    out.textContent = g2 ? `At N = ${fi(N)} per cohort: ${hits} of these 14 bars are hits (filled). Hollow bars are under the threshold, or were not hits in the real run.` : 'Effect size does not depend on how many mutations there are, so the slider does not apply in this view.';
  }
  draw();
}
function e2B(panel, floor) {
  tagRow(panel, { text: 'nonPCAWG whole genomes, 7 cohorts' });
  const grid = E('div', { class: 'ex-grid7' });
  const ck = check('also show each cohort\'s own strongest pair', () => draw());
  panel.append(ck.el, grid, small('Arcs are statistical associations, not physical contacts. Thickness follows the square root of pair information per window (SBS17b (−3,−2) = 6 px). Solid green = hit; dashed grey = not a hit. Grey block = matched positions −1, 0, +1.'));
  cap(panel, 'The same two short arcs appear on every ruler. With the checkbox on, note that the strongest pair in most cohorts also sits right beside the matched centre. The APOBEC cohort SBS2 is the exception: its strongest pair reaches across the mutated base from −4 to +2.');
  const kmax = floor.rows.SBS17b.m3m2.kl_2;
  function draw() {
    clear(grid);
    E2_ORDER.forEach(([c, kind, n]) => {
      const f = box(280, 160), yR = 82, xOf = ruler(f, 16, yR, 248, { fs: 9 });
      FLOOR_PAIRS.forEach(([k, a, b]) => { const p = floor.rows[c][k], hit = p.p_adj <= 0.05; arc(f, xOf, a, b, yR, { w: Math.max(1, 6 * Math.sqrt(p.kl_2 / kmax)), color: hit ? 'var(--good)' : 'var(--muted)', dash: hit ? null : '3 3', h0: 9, k: 0.9, title: `${pl(a, b)} G² ${fx(p.g2, 1)}` }); });
      if (ck.input.checked) { const [a, b, g] = E2_TOP[c]; arc(f, xOf, a, b, yR, { w: 2.5, color: 'var(--accent)', h0: 9, k: 0.9, title: `strongest pair ${pl(a, b)}: G² ${fx(g, 1)}` }); f.append(T(264, 16, `strongest ${pl(a, b)} ${fi(g)}`, { 'text-anchor': 'end', 'font-size': 9.5, fill: 'var(--accent)' })); }
      f.append(T(16, 16, c, { 'font-size': 13, 'font-weight': 600 }));
      f.append(T(16, 122, `${kind} · ${fi(n)} mutations`, { 'font-size': 10, class: 'muted-t' }));
      f.append(T(16, 140, `G²: (−3,−2) ${fx(floor.rows[c].m3m2.g2, 1)} · (+2,+3) ${fx(floor.rows[c].p2p3.g2, 1)}`, { 'font-size': 10 }));
      grid.append(f);
    });
  }
  draw();
}
function e2C(panel, floor) {
  tagRow(panel, { text: 'nonPCAWG whole genomes, 7 cohorts' });
  const fig = box(1000, 380);
  panel.append(scroller(fig, 'wide-wrap'));
  cap(panel, 'How much of each cohort\'s strongest signal is at floor height. Each tank is as tall as the cohort\'s largest pair G² (log scale); the water rises to the larger of its two floor pairs; the dashed line is the threshold. Caution: the strongest pair in most cohorts is itself next to the matched centre and may belong to the same unexplained floor, so this picture can overstate how specific the tall tanks are.');
  const y = logs(10, 5000, 330, 30), gw = 900 / 7;
  [10, 100, 1000].forEach((v) => { fig.append(S('line', { x1: 60, x2: 980, y1: y(v), y2: y(v), stroke: 'var(--line)' })); fig.append(T(54, y(v) + 4, fi(v), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' })); });
  E2_ORDER.forEach(([c], i) => {
    const x = 80 + i * gw + gw / 2 - 30, topG = E2_TOP[c][2], water = Math.max(floor.rows[c].m3m2.g2, floor.rows[c].p2p3.g2);
    fig.append(S('rect', { x, y: y(water), width: 60, height: 330 - y(water), fill: 'var(--warn)', 'fill-opacity': 0.45 }));
    fig.append(S('rect', { x, y: y(topG), width: 60, height: 330 - y(topG), fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1.5 }));
    fig.append(S('line', { x1: x - 4, x2: x + 64, y1: y(E2_THR), y2: y(E2_THR), stroke: 'var(--ink)', 'stroke-dasharray': '4 3' }));
    fig.append(T(x + 30, y(topG) - 6, 'top ' + fi(topG), { 'text-anchor': 'middle', 'font-size': 10 }));
    fig.append(T(x + 30, y(water) + 14, 'floor ' + fi(water), { 'text-anchor': 'middle', 'font-size': 10 }));
    fig.append(T(x + 30, 350, c, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 600 }));
  });
}

// ---------- E3: hairpin stem from sequence (toy) ----------
function e3Start() {
  const r = K.rng(611), s = new Array(15), at = (p) => p + 8;
  s[at(-2)] = 'T'; s[at(-1)] = 'T'; s[at(0)] = 'C';
  for (let p = 1; p <= 5; p++) s[at(p)] = BASES[r.int(4)];
  for (let k = 0; k < 3; k++) s[at(-3 - k)] = PARTNER[s[at(1 + k)]];
  const non = BASES.filter((b) => b !== PARTNER[s[at(4)]]);
  s[at(-6)] = non[r.int(3)];
  s[at(-7)] = BASES[r.int(4)]; s[at(-8)] = BASES[r.int(4)]; s[at(6)] = BASES[r.int(4)];
  return s;
}
function stemLen(get) { let L = 0; for (let k = 0; k < 5; k++) { if (CODE[get(-3 - k)] + CODE[get(1 + k)] === 3) L++; else break; } return L; }
function e3Model() {
  const start = e3Start();
  const m = { seq: start.slice(), start, subs: [], get: (p) => m.seq[p + 8], set(s) { m.seq = s; m.subs.forEach((f) => f()); }, cycle(p) { if (p === 0) return; const n = m.seq.slice(); n[p + 8] = BASES[(CODE[n[p + 8]] + 1) % 4]; m.set(n); } };
  return m;
}
function flatRow(parent, m, y, hl = []) {
  const s = 34, x0 = 15, xs = (p) => x0 + (p + 8) * 38;
  for (let p = -8; p <= 6; p++) {
    tile(parent, xs(p), y, s, m.get(p), { stroke: hl.includes(p) ? 'var(--ink)' : null, sw: 3, title: p === 0 ? 'the mutated C (fixed)' : 'click to change this base', onclick: p === 0 ? null : () => m.cycle(p) });
    parent.append(T(xs(p) + s / 2, y + s + 14, P(p), { 'text-anchor': 'middle', 'font-size': 11, class: 'muted-t' }));
  }
  parent.append(T(xs(0) + s / 2, y - 5, '★', { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--accent)' }));
}
function e3Buttons(m) {
  const rr = K.rng(613);
  return row(
    K.button('Random sequence', () => { const n = Array.from({ length: 15 }, () => BASES[rr.int(4)]); n[8] = 'C'; m.set(n); }),
    K.button('Make a 5-pair stem', () => { const n = m.seq.slice(); for (let k = 0; k < 5; k++) n[8 - 3 - k] = PARTNER[n[8 + 1 + k]]; m.set(n); }),
    K.button('Reset', () => m.set(m.start.slice())));
}
function e3A(panel, _d, m) {
  tagRow(panel, { toy: true, text: 'toy data: click a tile to change its base' });
  let focus = -1;
  const fig = box(600, 560), status = E('p', { class: 'ex-readout', 'aria-live': 'polite' }), holder = E('div');
  panel.append(e3Buttons(m), E('div', { class: 'ex-narrow' }, fig), holder);
  K.stepper(holder, [
    { title: 'Whole stem', text: 'Press Next to check the pairs one at a time, from (−3,+1) outwards.', enter: () => { focus = -1; draw(); } },
    ...[0, 1, 2, 3, 4].map((k) => ({ title: `Pair ${k + 1}: ${pl(-3 - k, 1 + k)}`, text: '', enter: () => { focus = k; draw(); } })),
  ]);
  holder.append(status);
  cap(panel, 'Stem length is a count, read from the sequence alone: how many pairs in a row could form, starting from (−3,+1) and moving outward. Nothing here measures whether the DNA really folded.');
  m.subs.push(draw);
  function draw() {
    clear(fig);
    const L = stemLen(m.get), hlP = focus >= 0 ? [-3 - focus, 1 + focus] : [];
    flatRow(fig, m, 22, hlP);
    const s = 30, xL = 235, xR = 335, y0 = 230, dy = 42, XY = {};
    XY[-2] = [250, 180]; XY[-1] = [285, 142]; XY[0] = [320, 180];
    for (let j = 0; j <= 5; j++) { XY[-3 - j] = [xL, y0 + j * dy]; XY[1 + j] = [xR, y0 + j * dy]; }
    fig.append(T(300, 118, 'possible hairpin (from sequence)', { 'text-anchor': 'middle', 'font-size': 12, class: 'muted-t' }));
    let d = '';
    for (let p = -8; p <= 6; p++) d += (p === -8 ? 'M' : 'L') + (XY[p][0] + s / 2) + ',' + (XY[p][1] + s / 2);
    fig.append(S('path', { d, fill: 'none', stroke: 'var(--line)', 'stroke-width': 3 }));
    for (let k = 0; k < 5; k++) {
      const yy = y0 + k * dy + s / 2, x1 = xL + s + 4, x2 = xR - 4, partners = CODE[m.get(-3 - k)] + CODE[m.get(1 + k)] === 3;
      if (partners && k < L) fig.append(S('rect', { x: x1, y: yy - 3, width: x2 - x1, height: 6, rx: 3, fill: 'var(--good)' }));
      else if (partners) fig.append(S('line', { x1, x2, y1: yy, y2: yy, stroke: 'var(--muted)', 'stroke-width': 2, 'stroke-dasharray': '4 4' }));
      else cross(fig, (x1 + x2) / 2, yy, 8);
    }
    fig.append(T(300, y0 + 5 * dy + s / 2 + 4, 'not counted', { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
    for (let p = -8; p <= 6; p++) {
      const [x, y] = XY[p];
      tile(fig, x, y, s, m.get(p), { stroke: hlP.includes(p) ? 'var(--ink)' : null, sw: 3, cls: hlP.includes(p) ? 'pulse' : null, onclick: p === 0 ? null : () => m.cycle(p) });
      const left = p < -2, right = p > 0;
      if (left || right) fig.append(T(left ? x - 6 : x + s + 6, y + s / 2 + 4, P(p), { 'text-anchor': left ? 'end' : 'start', 'font-size': 10, class: 'muted-t' }));
    }
    fig.append(T(300, 210, '0 = mutated C', { 'text-anchor': 'middle', 'font-size': 9, class: 'muted-t' }));
    fig.append(T(500, 270, 'stem length', { 'text-anchor': 'middle', 'font-size': 13, class: 'muted-t' }));
    fig.append(T(500, 310, `L = ${L}`, { 'text-anchor': 'middle', 'font-size': 30, 'font-weight': 700 }));
    if (L === 5) fig.append(T(500, 332, '(five or more)', { 'text-anchor': 'middle', 'font-size': 11, class: 'muted-t' }));
    fig.append(S('rect', { x: 430, y: 380, width: 14, height: 6, rx: 3, fill: 'var(--good)' })); fig.append(T(450, 387, 'pair, counted', { 'font-size': 10 }));
    fig.append(S('line', { x1: 430, x2: 444, y1: 405, y2: 405, stroke: 'var(--muted)', 'stroke-width': 2, 'stroke-dasharray': '4 4' })); fig.append(T(450, 409, 'pair, but stem already broken', { 'font-size': 10 }));
    cross(fig, 437, 427, 5); fig.append(T(450, 431, 'not partners', { 'font-size': 10 }));
    if (focus < 0) { status.textContent = `Stem length L = ${L}.`; return; }
    const a = m.get(-3 - focus), b = m.get(1 + focus), ok = CODE[a] + CODE[b] === 3;
    if (focus > L) status.textContent = `Already stopped at pair ${L + 1}; ${a} with ${b} is not counted whatever it is.`;
    else status.textContent = ok ? `${a} with ${b}: partners. Stem length so far: ${focus + 1}.` : `${a} with ${b}: not partners, stop. Stem length L = ${focus}.`;
  }
}
function e3B(panel, _d, m) {
  tagRow(panel, { toy: true, text: 'toy data: click a tile to change its base' });
  let zipK = 0, timer = null;
  const fig = box(600, 340), status = E('p', { class: 'ex-readout', 'aria-live': 'polite' });
  const stop = () => { if (timer) clearTimeout(timer); timer = null; };
  panel.append(e3Buttons(m), row(K.button('Zip', () => zip()), K.button('Unzip', () => { stop(); zipK = 0; draw(); })), E('div', { class: 'ex-narrow' }, fig), status);
  cap(panel, 'Line the right flank up under the left flank, backwards. Count matching partners from the inside out.');
  m.subs.push(() => { stop(); zipK = 0; draw(); });
  function zip() {
    stop();
    const L = stemLen(m.get), end = Math.min(5, L + 1);
    if (K.reducedMotion()) { zipK = end; draw(); return; }
    zipK = 0;
    const tick = () => { zipK++; draw(); if (zipK < end) timer = setTimeout(tick, 380); else timer = null; };
    tick();
  }
  function draw() {
    clear(fig);
    flatRow(fig, m, 22);
    const L = stemLen(m.get), s = 40;
    fig.append(T(20, 120, 'left flank, reading outwards', { 'font-size': 11, class: 'muted-t' }));
    fig.append(T(20, 300, 'right flank, reversed underneath', { 'font-size': 11, class: 'muted-t' }));
    for (let k = 0; k < 5; k++) {
      const x = 90 + k * 95, a = m.get(-3 - k), b = m.get(1 + k), ok = CODE[a] + CODE[b] === 3, done = k < zipK;
      tile(fig, x, 132, s, a, { onclick: () => m.cycle(-3 - k) });
      tile(fig, x, 232, s, b, { onclick: () => m.cycle(1 + k) });
      fig.append(T(x + s / 2, 128, P(-3 - k), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
      fig.append(T(x + s / 2, 286, P(1 + k), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
      if (done && ok && k < L) fig.append(S('rect', { x: x + 8, y: 174, width: s - 16, height: 56, rx: 4, fill: 'var(--good)' }));
      else if (done) cross(fig, x + s / 2, 202, 10);
      else { fig.append(S('line', { x1: x + s / 2, x2: x + s / 2, y1: 174, y2: 188, stroke: 'var(--muted)', 'stroke-width': 3 })); fig.append(S('line', { x1: x + s / 2, x2: x + s / 2, y1: 216, y2: 230, stroke: 'var(--muted)', 'stroke-width': 3 })); }
    }
    const fin = zipK >= Math.min(5, L + 1);
    status.textContent = zipK === 0 ? 'Press Zip to close the teeth from the inside out.' : fin ? `Zip stopped. Stem length L = ${L}${L === 5 ? ' (five or more)' : ''}.` : `Checking pair ${zipK}…`;
  }
  draw();
}
function e3C(panel) {
  tagRow(panel, { toy: true, text: 'toy data: random sequences, each base equally likely' });
  const r = K.rng(612), counts = [0, 0, 0, 0, 0, 0];
  let total = 0, sample = [];
  const EXP = [0.75, 0.1875, 0.046875, 0.01171875, 0.0029296875, 0.0009765625];
  const fig = box(800, 420), btn = K.button('Deal 200 more', () => deal());
  panel.append(row(btn, E('span', { class: 'ex-small' }, 'up to 1,000 sequences')), scroller(fig));
  cap(panel, 'In random sequence most windows have no possible stem and long stems are rare. That is why the long-stem bins in step 4 hold few windows. Dashed lines: the share expected when each pair matches with probability 1/4.');
  function deal() {
    sample = [];
    for (let i = 0; i < 200; i++) {
      const left = Array.from({ length: 5 }, () => BASES[r.int(4)]), right = Array.from({ length: 5 }, () => BASES[r.int(4)]);
      const L = stemLen((p) => (p < 0 ? left[-3 - p] : right[p - 1]));
      counts[L]++; total++;
      if (sample.length < 6) sample.push({ left, right, L });
    }
    btn.disabled = total >= 1000;
    draw();
  }
  function draw() {
    clear(fig);
    const ts = 5, per = 15, base = 400, bw = 105;
    ['no pair', '1 pair', '2', '3', '4', '5 or more'].forEach((lab, k) => {
      const x0 = 30 + k * 125;
      for (let j = 0; j < counts[k]; j++) fig.append(S('rect', { x: x0 + (j % per) * (ts + 1), y: base - 20 - (Math.floor(j / per) + 1) * (ts + 1), width: ts, height: ts, fill: 'var(--accent)', 'fill-opacity': 0.8 }));
      const ye = base - 20 - ((EXP[k] * total) / per) * (ts + 1);
      if (total) fig.append(S('line', { x1: x0 - 3, x2: x0 + bw - 10, y1: ye, y2: ye, stroke: 'var(--ink)', 'stroke-dasharray': '4 3' }));
      fig.append(T(x0 + bw / 2 - 6, base, lab, { 'text-anchor': 'middle', 'font-size': 12 }));
      fig.append(T(x0 + bw / 2 - 6, base + 14, total ? `${counts[k]} (${fx((100 * counts[k]) / total, 1)}%) · expected ${fx(100 * EXP[k], k > 2 ? 2 : 1)}%` : '', { 'text-anchor': 'middle', 'font-size': 8.5, class: 'muted-t' }));
    });
    fig.append(T(30, 18, `${total} random sequences, one square each. A few examples (left flank −3…−7 above its right partner +1…+5):`, { 'font-size': 11, class: 'muted-t' }));
    sample.forEach((q, i) => {
      const x = 30 + i * 128;
      q.left.forEach((b, k) => tile(fig, x + k * 14, 28, 12, b));
      q.right.forEach((b, k) => tile(fig, x + k * 14, 42, 12, b));
      fig.append(T(x + 35, 70, 'L = ' + q.L, { 'text-anchor': 'middle', 'font-size': 10 }));
    });
  }
  deal();
}

// ---------- E4: stem-length series (real) ----------
// second_pass_closure.json -> steer8.true_stem_titration.<cohort>.loop3_from_m3_p1[] (fg, or, ci95)
const STEMS = [
  { key: 'nonPCAWG SBS2', kind: 'APOBEC, C>T', fg: [65556, 20171, 8173, 2717, 981, 685], or: [1, 0.987, 1.548, 1.885, 2.449, 4.131], ci: [[1, 1], [0.969, 1.005], [1.505, 1.591], [1.797, 1.979], [2.253, 2.664], [3.686, 4.630]], col: 'var(--accent)' },
  { key: 'nonPCAWG SBS13', kind: 'APOBEC, C>G/C>A', fg: [67392, 19214, 7630, 2706, 948, 563], or: [1, 0.987, 1.504, 1.953, 2.577, 3.572], ci: [[1, 1], [0.969, 1.005], [1.462, 1.548], [1.860, 2.050], [2.364, 2.809], [3.165, 4.031]], col: 'var(--accent-2)' },
  { key: 'PCAWG SBS2', kind: 'APOBEC, C>T', fg: [30683, 9568, 3757, 1264, 497, 344], or: [1, 0.981, 1.490, 1.861, 2.563, 4.231], ci: [[1, 1], [0.956, 1.007], [1.430, 1.552], [1.734, 1.997], [2.275, 2.887], [3.598, 4.976]], col: 'var(--accent)', dash: '6 4' },
  { key: 'PCAWG SBS13', kind: 'APOBEC, C>G/C>A', fg: [28798, 8643, 3448, 1218, 421, 292], or: [1, 0.999, 1.552, 2.004, 2.418, 4.040], ci: [[1, 1], [0.972, 1.027], [1.487, 1.620], [1.863, 2.155], [2.129, 2.747], [3.397, 4.804]], col: 'var(--accent-2)', dash: '6 4' },
  { key: 'nonPCAWG SBS5_C', kind: 'flat control cohort', fg: [71018, 18423, 4983, 1449, 408, 178], or: [1, 1.009, 1.019, 1.052, 1.061, 1.170], ci: [[1, 1], [0.991, 1.028], [0.986, 1.054], [0.990, 1.118], [0.948, 1.188], [0.984, 1.391]], col: 'var(--muted)' },
];
const BIN_LAB = ['no pair', '1 pair', '2 pairs', '3 pairs', '4 pairs', '5 or more'];
function stemBg(c) {
  const nbg = 3 * c.fg.reduce((a, b) => a + b, 0);
  let s = 1;
  for (let k = 1; k < 6; k++) s += c.fg[k] / (c.fg[0] * c.or[k]);
  const bg0 = nbg / s;
  return c.fg.map((f, k) => Math.round(k === 0 ? bg0 : (f * (bg0 / c.fg[0])) / c.or[k]));
}
const orLive = (fg, bg, k) => ((fg[k] + 0.5) * (bg[0] + 0.5)) / ((bg[k] + 0.5) * (fg[0] + 0.5));
function e4A(panel) {
  const tag = tagRow(panel, {});
  let ci = 0, step = 0, trueSize = false, sel = 5, anim = null;
  const fig = box(1000, 400), info = E('p', { class: 'ex-readout', 'aria-live': 'polite' }), holder = E('div'), wrap = scroller(fig, 'wide-wrap');
  const cs = seg(STEMS.map((c) => c.key), (i) => { ci = i; draw(false); }, 0, 'cohort');
  const ck = check('show true sizes (one scale for all bins)', (v) => { trueSize = v; draw(false); });
  panel.append(cs.el, ck.el, holder);
  K.stepper(holder, [
    { title: 'One heap', text: 'All windows, mutated and control, in one heap.', enter: (s) => { if (!s.contains(wrap)) s.append(wrap, info); step = 0; draw(true); } },
    { title: 'Sort by stem length', text: 'Count the possible stem in every window and move it into one of six bins.', enter: () => { step = 1; draw(true); } },
    { title: 'Mutated or control', text: 'Inside each bin, separate mutated windows (purple) from controls (grey). Each square is 1% of the windows in that bin.', enter: () => { step = 2; draw(true); } },
    { title: 'Reference line', text: 'The line is the mutated share in the no-pair bin, carried across every bin.', enter: () => { step = 3; draw(true); } },
    { title: 'Odds ratios', text: 'Each pill is the bin\'s mutated-to-control ratio divided by the no-pair bin\'s, computed from the two piles. Tap a bin for the arithmetic.', enter: () => { step = 4; draw(true); } },
  ]);
  panel.append(small('Control counts reconstructed from the stored odds ratios and the 3-controls-per-mutation total; accurate to about 1%. Mutated counts and odds ratios are stored values.'));
  cap(panel, 'Each bin holds windows with the same possible stem length. The line is the mutated share where no stem can form. With one possible pair the share does not move (0.99×). From two pairs up it rises step by step, to about 4× at five or more. Switch to SBS5_C, a flat signature: every bin stays on the line.');
  function draw(animate) {
    if (anim) anim.cancel();
    clear(fig);
    const c = STEMS[ci], fg = c.fg, bg = stemBg(c), tot = fg.map((f, k) => f + bg[k]), all = tot.reduce((a, b) => a + b, 0);
    tag.textContent = `${c.key} (${c.kind}) · ${fi(fg.reduce((a, b) => a + b, 0))} mutated windows, ${fi(bg.reduce((a, b) => a + b, 0))} controls`;
    const bx = (k) => 60 + k * 155, yB = 330, H = 200, share0 = fg[0] / tot[0];
    if (step === 0) {
      for (let j = 0; j < 200; j++) fig.append(S('rect', { x: 400 + (j % 20) * 10, y: yB - (Math.floor(j / 20) + 1) * 10, width: 9, height: 9, fill: 'var(--line)' }));
      fig.append(T(500, yB + 22, `all ${fi(all)} windows`, { 'text-anchor': 'middle', 'font-size': 13 }));
      info.textContent = '';
      return;
    }
    const groups = [];
    for (let k = 0; k < 6; k++) {
      const g = S('g', { class: 'clickable' }), x = bx(k);
      g.addEventListener('click', () => { sel = k; draw(false); });
      hairGlyph(g, x + 25, 22, k, 1);
      if (!trueSize) {
        const nm = Math.round((100 * fg[k]) / tot[k]);
        for (let j = 0; j < 100; j++) g.append(S('rect', { x: x + (j % 5) * 10, y: yB - (Math.floor(j / 5) + 1) * 10, width: 9, height: 9, fill: step < 2 ? 'var(--line)' : j < nm ? 'var(--accent)' : 'var(--muted)', 'fill-opacity': step < 2 || j < nm ? 1 : 0.55 }));
        if (step >= 3) g.append(S('line', { x1: x - 6, x2: x + 56, y1: yB - H * share0, y2: yB - H * share0, stroke: 'var(--ink)', 'stroke-width': 1.5 }));
      } else {
        const h = Math.max(0.6, (H * tot[k]) / tot[0]), hm = (h * fg[k]) / tot[k];
        g.append(S('rect', { x, y: yB - h, width: 49, height: h - hm, fill: step < 2 ? 'var(--line)' : 'var(--muted)', 'fill-opacity': step < 2 ? 1 : 0.55 }));
        g.append(S('rect', { x, y: yB - hm, width: 49, height: hm, fill: step < 2 ? 'var(--line)' : 'var(--accent)' }));
        if (step >= 3) g.append(S('line', { x1: x - 6, x2: x + 56, y1: yB - h * share0, y2: yB - h * share0, stroke: 'var(--ink)', 'stroke-width': 1.5 }));
      }
      if (step >= 4) {
        const o = orLive(fg, bg, k), lab = k === 0 ? 'reference' : fx(o) + '×';
        g.append(S('rect', { x: x - 8, y: 92, width: 66, height: 22, rx: 11, fill: k === 0 ? 'var(--surface-2)' : 'var(--accent)', 'fill-opacity': k === 0 ? 1 : Math.min(1, 0.25 + (o - 1) / 3.5) }));
        g.append(T(x + 25, 107, lab, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700, class: k === 0 ? null : 'halo' }));
      }
      g.append(T(x + 25, yB + 18, BIN_LAB[k], { 'text-anchor': 'middle', 'font-size': 12 }));
      g.append(T(x + 25, yB + 33, fi(tot[k]) + ' windows', { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
      if (sel === k && step >= 4) g.append(S('rect', { x: x - 10, y: 88, width: 70, height: yB + 40 - 88, fill: 'none', stroke: 'var(--accent-2)', 'stroke-width': 1.5, rx: 6 }));
      fig.append(g); groups.push(g);
    }
    if (step >= 3 && !trueSize) fig.append(T(bx(5) + 64, yB - H * share0 + 4, fx(100 * share0, 1) + '%', { 'font-size': 10 }));
    if (animate && step === 1) anim = K.animate(700, (t) => { const e = t * (2 - t); groups.forEach((g, k) => g.setAttribute('transform', `translate(${(1 - e) * (475 - bx(k))},0)`)); });
    say();
    function say() {
      if (step < 4) { info.textContent = step >= 2 ? `Mutated share in the no-pair bin: ${fi(fg[0])} of ${fi(tot[0])} = ${fx(100 * share0, 1)}%.` : ''; return; }
      const k = sel, rk = fg[k] / bg[k], r0 = fg[0] / bg[0];
      info.textContent = k === 0 ? `No-pair bin: ${fi(fg[0])} mutated to ${fi(bg[0])} controls = ${fx(r0, 3)} to 1. This is the reference.` : `${BIN_LAB[k]}: ${fi(fg[k])} mutated to ${fi(bg[k])} controls = ${fx(rk, 2)} to 1. No-pair bin: ${fi(fg[0])} to ${fi(bg[0])} = ${fx(r0, 3)} to 1. ${fx(rk, 2)} ÷ ${fx(r0, 3)} = ${fx(orLive(fg, bg, k))}× (stored: ${fx(c.or[k], 3)}×).`;
    }
  }
}
function e4B(panel) {
  tagRow(panel, { text: 'four APOBEC cohorts from two sources, and one flat cohort' });
  const on = STEMS.map(() => true), fig = box(1000, 440), info = E('p', { class: 'ex-readout', 'aria-live': 'polite' });
  const chips = STEMS.map((c, i) => { const b = K.button(c.key, () => { on[i] = !on[i]; b.setAttribute('aria-pressed', on[i] ? 'true' : 'false'); draw(); }); b.setAttribute('aria-pressed', 'true'); return b; });
  panel.append(row(...chips), scroller(fig, 'wide-wrap'), info);
  cap(panel, 'Four APOBEC cohorts from two independent sources trace the same staircase. The flat signature does not climb. Points shrink to the right because long stems are rare; the bars show the resulting uncertainty (95% intervals). Solid lines: external (nonPCAWG); dashed: PCAWG. Log scale.');
  function draw() {
    clear(fig);
    const xOf = (k) => 110 + k * 160, y = logs(0.8, 5, 390, 30);
    [1, 2, 4].forEach((v) => { fig.append(S('line', { x1: 70, x2: 980, y1: y(v), y2: y(v), stroke: v === 1 ? 'var(--ink)' : 'var(--line)', 'stroke-dasharray': v === 1 ? '6 4' : null })); fig.append(T(64, y(v) + 4, v + '×', { 'text-anchor': 'end', 'font-size': 11 })); });
    fig.append(T(980, y(1) - 6, 'no difference', { 'text-anchor': 'end', 'font-size': 11 }));
    fig.append(T(70, 18, 'odds ratio against the no-pair bin (log scale)', { 'font-size': 11, class: 'muted-t' }));
    BIN_LAB.forEach((l, k) => fig.append(T(xOf(k), 420, l, { 'text-anchor': 'middle', 'font-size': 12 })));
    STEMS.forEach((c, i) => {
      if (!on[i]) return;
      const off = (i - 2) * 9, pts = c.or.map((o, k) => [xOf(k) + off, y(o)]);
      fig.append(S('polyline', { points: pts.map((p) => p.join(',')).join(' '), fill: 'none', stroke: c.col, 'stroke-width': 2, 'stroke-dasharray': c.dash || null }));
      c.or.forEach((o, k) => {
        if (k > 0) fig.append(S('line', { x1: pts[k][0], x2: pts[k][0], y1: y(c.ci[k][0]), y2: y(c.ci[k][1]), stroke: c.col, 'stroke-width': 1.5 }));
        const pt = S('circle', { cx: pts[k][0], cy: pts[k][1], r: Math.max(3, 12 * Math.sqrt(c.fg[k] / 71018)), fill: c.dash ? 'var(--bg)' : c.col, stroke: c.col, 'stroke-width': 2, 'fill-opacity': 0.85, class: 'clickable' }, S('title', {}, `${c.key}, ${BIN_LAB[k]}: ${fx(o, 3)}×`));
        const say = () => { info.textContent = `${c.key}, ${BIN_LAB[k]}: odds ratio ${fx(o, 3)}×${k ? ` (95% interval ${fx(c.ci[k][0], 3)}–${fx(c.ci[k][1], 3)})` : ''}, ${fi(c.fg[k])} mutated windows.`; };
        pt.addEventListener('mouseenter', say); pt.addEventListener('click', say);
        fig.append(pt);
      });
    });
  }
  draw();
}
function e4C(panel) {
  const tag = tagRow(panel, {});
  let ci = 0;
  const fig = box(1000, 260);
  panel.append(seg(STEMS.map((c) => c.key), (i) => { ci = i; draw(); }, 0, 'cohort').el, scroller(fig, 'wide-wrap'));
  cap(panel, 'Area of the filled disc is the odds ratio for that stem length; the ring is 1×.');
  function draw() {
    clear(fig);
    const c = STEMS[ci];
    tag.textContent = `${c.key} (${c.kind}) · ${fi(c.fg.reduce((a, b) => a + b, 0))} mutated windows`;
    c.or.forEach((o, k) => {
      const x = 90 + k * 165;
      hairGlyph(fig, x, 20, k, 1.6);
      fig.append(S('circle', { cx: x, cy: 170, r: Math.sqrt(400 * o / Math.PI), fill: k === 0 ? 'var(--muted)' : c.col, 'fill-opacity': 0.75 }));
      fig.append(S('circle', { cx: x, cy: 170, r: Math.sqrt(400 / Math.PI), fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1.2 }));
      fig.append(T(x, 222, BIN_LAB[k], { 'text-anchor': 'middle', 'font-size': 12 }));
      fig.append(T(x, 240, fx(o) + '×', { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700 }));
    });
  }
  draw();
}

// ---------- E5: the triple that was two pairs (real) ----------
// docs/interim_audit.md, steer 8 table: odds ratio of each base at -3 among windows where (-4,+2) can pair, nonPCAWG SBS2
const E5_TRIP = [{ t: 'TCA', or: [0.65, 1.03, 0.67, 1.65] }, { t: 'TCC', or: [0.60, 0.98, 2.10, 0.73] }, { t: 'TCG', or: [0.39, 4.80, 0.27, 0.56] }, { t: 'TCT', or: [1.14, 1.03, 0.64, 1.09] }];
function e5A(panel, D) {
  tagRow(panel, { text: 'nonPCAWG SBS2 · 98,283 mutations' });
  let ti = 0, view = 0;
  const fig = box(1000, 440);
  panel.append(seg(E5_TRIP.map((x) => x.t), (i) => { ti = i; draw(); }, 0, 'centre triplet').el, seg(['what the first scan could see', 'with ±1 legs allowed'], (i) => { view = i; draw(); }, 0, 'scan').el, scroller(fig, 'wide-wrap'),
    small('Same audit check: pairing at (−4,+2) has odds ratio 1.72 when (−3,+1) is also paired and 1.15 when it is not.'));
  cap(panel, 'Change the base at +1 and the preferred base at −3 changes with it, always to the partner. A three-position hit that looked like a new kind of effect is two neighbouring base pairs, one of which the scan had been told not to look at.');
  function draw() {
    clear(fig);
    const tr = E5_TRIP[ti], p1 = tr.t[2], s = 40, XY = { '-2': [170, 135], '-1': [220, 90], 0: [270, 135], '-3': [150, 205], 1: [290, 205], '-4': [150, 285], 2: [290, 285] };
    const B = { '-2': 'N', '-1': 'T', 0: 'C', '-3': '?', 1: p1, '-4': 'N', 2: 'N' };
    fig.append(T(220, 30, 'possible hairpin (from sequence)', { 'text-anchor': 'middle', 'font-size': 12, class: 'muted-t' }));
    const ord = ['-4', '-3', '-2', '-1', '0', '1', '2'];
    fig.append(S('path', { d: ord.map((p, i) => (i ? 'L' : 'M') + (XY[p][0] + s / 2) + ',' + (XY[p][1] + s / 2)).join(''), fill: 'none', stroke: 'var(--line)', 'stroke-width': 3 }));
    fig.append(S('rect', { x: 194, y: 300, width: 92, height: 8, rx: 4, fill: 'var(--good)' }));
    fig.append(T(220, 345, '(−4,+2) can pair: the windows in this table', { 'text-anchor': 'middle', 'font-size': 11 }));
    if (view === 0) { fig.append(S('line', { x1: 194, x2: 286, y1: 225, y2: 225, stroke: 'var(--muted)', 'stroke-width': 2, 'stroke-dasharray': '4 4' })); fig.append(T(240, 220, '?', { 'text-anchor': 'middle', 'font-size': 14, 'font-weight': 700 })); }
    else fig.append(S('rect', { x: 194, y: 221, width: 92, height: 8, rx: 4, fill: 'var(--good)' }));
    ord.forEach((p) => tile(fig, XY[p][0], XY[p][1], s, B[p]));
    ord.forEach((p) => { const n = Number(p); if (n <= -3 || n >= 1) fig.append(T(n < 0 ? XY[p][0] - 6 : XY[p][0] + s + 6, XY[p][1] + 25, P(n), { 'text-anchor': n < 0 ? 'end' : 'start', 'font-size': 11, class: 'muted-t' })); });
    if (view === 0) {
      ['-1', '1'].forEach((p) => fig.append(S('rect', { x: XY[p][0] - 3, y: XY[p][1] - 3, width: s + 6, height: s + 6, rx: 4, fill: 'var(--muted)', 'fill-opacity': 0.6 })));
      fig.append(T(390, 175, 'matched,', { 'font-size': 10, class: 'muted-t' })); fig.append(T(390, 188, 'not scanned alone', { 'font-size': 10, class: 'muted-t' }));
      ['-4', '-3', '2'].forEach((p) => fig.append(S('rect', { x: XY[p][0] - 5, y: XY[p][1] - 5, width: s + 10, height: s + 10, rx: 6, fill: 'none', stroke: 'var(--accent)', 'stroke-width': 2.5, 'stroke-dasharray': '6 3' })));
      fig.append(T(220, 375, 'three-position hit (−4,−3,+2)', { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--accent)', 'font-weight': 600 }));
    } else {
      fig.append(T(220, 375, `(−3,+1): G² ${fx(D.grids.SBS2_m3p1.g2, 1)}, 2nd strongest`, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 600 }));
      fig.append(T(220, 393, `(−4,+2): G² ${f1c(D.grids.SBS2_m4p2.g2)}, strongest`, { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 600 }));
    }
    const y = logs(0.25, 5, 380, 70), X0 = 540;
    fig.append(T(X0, 30, `Odds ratio for each base at −3, centre ${tr.t} (+1 = ${p1})`, { 'font-size': 13, 'font-weight': 600 }));
    fig.append(T(X0, 48, 'log scale; 1 = no preference', { 'font-size': 10, class: 'muted-t' }));
    [0.25, 0.5, 1, 2, 4].forEach((v) => { fig.append(S('line', { x1: X0 + 30, x2: 980, y1: y(v), y2: y(v), stroke: v === 1 ? 'var(--ink)' : 'var(--line)' })); fig.append(T(X0 + 24, y(v) + 4, String(v), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' })); });
    tr.or.forEach((v, i) => {
      const x = X0 + 60 + i * 100, partner = BASES[i] === PARTNER[p1], y1 = y(1), yv = y(v);
      fig.append(S('rect', { x, y: Math.min(y1, yv), width: 60, height: Math.abs(yv - y1), fill: K.baseColor(BASES[i]), stroke: partner ? 'var(--good)' : 'none', 'stroke-width': partner ? 4 : 0 }));
      fig.append(T(x + 30, v >= 1 ? yv - 6 : yv + 14, fx(v), { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700 }));
      fig.append(T(x + 30, 405, BASES[i], { 'text-anchor': 'middle', 'font-size': 14, 'font-weight': 700, fill: K.baseColor(BASES[i]) }));
      if (partner) fig.append(T(x + 30, 422, 'partner of +1', { 'text-anchor': 'middle', 'font-size': 11, fill: 'var(--good)', 'font-weight': 700 }));
    });
    if (tr.t === 'TCT') fig.append(T(X0 + 30, 438, 'Weak here: A is only slightly preferred.', { 'font-size': 11, fill: 'var(--warn)' }));
  }
  draw();
}
function e5B(panel, D) {
  tagRow(panel, { text: 'nonPCAWG SBS2 (98,283 mutations) and SBS5_C (96,459), pairs with ±1 legs allowed' });
  let partner = true, same = true;
  const fig = box(620, 640), warn = small('');
  panel.append(row(check('highlight partner cells', (v) => { partner = v; draw(); }, true).el, check('same colour scale for all four', (v) => { same = v; draw(); }, true).el), E('div', { class: 'ex-narrow2' }, fig), warn);
  cap(panel, 'In the APOBEC cohort the four cells where the two bases are partners stand out for both pairs. In the flat cohort the same grids are close to blank. A pattern that follows base-pairing rules is harder to explain by a general artefact than a hit alone. Outlined = Watson–Crick partners.');
  const items = [['SBS2_m3p1', 'SBS2 (−3,+1)', ['-3', '+1']], ['SBS2_m4p2', 'SBS2 (−4,+2)', ['-4', '+2']], ['SBS5C_m3p1', 'SBS5_C (−3,+1)', ['-3', '+1']], ['SBS5C_m4p2', 'SBS5_C (−4,+2)', ['-4', '+2']]];
  function draw() {
    clear(fig);
    items.forEach(([k, title, axes], i) => {
      const g = D.grids[k], x = 60 + (i % 2) * 300, y = 50 + Math.floor(i / 2) * 310;
      const sc = same ? 0.46 : Math.max(...g.cells.map(Math.abs));
      heat(fig, x, y, 200, g.cells, { title, partner, scale: sc, axes });
      const pm = PARTNER_CELLS.reduce((s, j) => s + g.cells[j], 0) / 4;
      fig.append(T(x + 100, y + 238, `G² ${fx(g.g2, 1)}${g.p_adj > 0.05 ? ' (not a hit)' : ''} · partner-cell mean ${sg(pm, 3)}`, { 'text-anchor': 'middle', 'font-size': 11 }));
    });
    warn.textContent = same ? 'Colour: purple = more common in mutated windows, grey = less; strength scaled to 0.46 for all four grids.' : 'Own-scale view exaggerates noise: each grid is stretched to its own largest cell, which makes the flat cohort look patterned.';
    warn.classList.toggle('ex-warn', !same);
  }
  draw();
}
function e5C(panel) {
  tagRow(panel, { toy: true, text: 'toy data: 400 windows, positions −4, −3, +1, +2' });
  let vary = false;
  const fig = box(940, 400);
  panel.append(check('let +1 vary', (v) => { vary = v; draw(); }).el, scroller(fig));
  cap(panel, 'With +1 held fixed, "paired at (−4,+2)" and "T at −3" look like a special three-way link. Let +1 vary and it is plainly a second pair.');
  function make() {
    const r = K.rng(651);
    return Array.from({ length: 400 }, () => {
      const paired = r() < 0.4, m4 = BASES[r.int(4)];
      const p2 = paired ? PARTNER[m4] : BASES.filter((b) => b !== PARTNER[m4])[r.int(3)];
      const p1 = vary ? BASES[r.int(4)] : 'A', want = PARTNER[p1];
      const m3 = r() < (paired ? 0.5 : 0.25) ? want : BASES.filter((b) => b !== want)[r.int(3)];
      return { paired, m4, p2, p1, m3 };
    });
  }
  function table(rows, x0, title, feat) {
    fig.append(T(x0, 24, title, { 'font-size': 13, 'font-weight': 600 }));
    const cw = 160, chh = 140;
    ['yes', 'no'].forEach((c, j) => fig.append(T(x0 + 90 + j * cw + cw / 2, 46, c, { 'text-anchor': 'middle', 'font-size': 11 })));
    [true, false].forEach((pr, i) => {
      const y0 = 56 + i * chh;
      fig.append(T(x0 + 80, y0 + chh / 2, pr ? '(−4,+2) paired' : 'not paired', { 'text-anchor': 'end', 'font-size': 11 }));
      const sub = rows.filter((w) => w.paired === pr), yes = sub.filter(feat).length;
      [true, false].forEach((f, j) => {
        const n = f ? yes : sub.length - yes, cx = x0 + 90 + j * cw;
        fig.append(S('rect', { x: cx, y: y0, width: cw - 6, height: chh - 6, fill: 'none', stroke: 'var(--line)', rx: 4 }));
        for (let q = 0; q < n; q++) fig.append(S('circle', { cx: cx + 6 + (q % 25) * 6, cy: y0 + 8 + Math.floor(q / 25) * 6, r: 2.3, fill: f ? 'var(--accent)' : 'var(--muted)' }));
        fig.append(T(cx + cw / 2 - 3, y0 + chh - 14, String(n), { 'text-anchor': 'middle', 'font-size': 13, 'font-weight': 700 }));
      });
      fig.append(T(x0 + 90 + 2 * cw + 4, y0 + chh / 2, `${fx((100 * yes) / Math.max(1, sub.length), 0)}%`, { 'font-size': 12 }));
    });
  }
  function draw() {
    clear(fig);
    const rows = make();
    table(rows, 10, vary ? 'T at −3?' : 'T at −3? (+1 fixed to A)', (w) => w.m3 === 'T');
    if (vary) table(rows, 460, '−3 is the partner of +1?', (w) => w.m3 === PARTNER[w.p1]);
    else fig.append(T(470, 160, 'Paired windows have T at −3 about twice as often.', { 'font-size': 12 }));
  }
  draw();
}

// ---------- E6: SBS2 against SBS13 (real) ----------
const E6_THR = 29.24;
function e6A(panel, D) {
  tagRow(panel, { text: 'nonPCAWG · SBS2 98,283 and SBS13 98,453 mutations' });
  let pair = 0, filled = 0, anim = null, timer = null, pick = -1;
  const fig = box(1000, 470), info = E('p', { class: 'ex-readout', 'aria-live': 'polite' });
  const stop = () => { if (anim) anim.cancel(); if (timer) clearTimeout(timer); anim = null; timer = null; };
  panel.append(seg(['(+2,+3) downstream', '(−4,+2) hairpin pair'], (i) => { stop(); pair = i; filled = 0; pick = -1; draw(); }, 0, 'pair').el,
    row(K.button('Subtract', () => run()), K.button('Reset', () => { stop(); filled = 0; pick = -1; draw(); })), scroller(fig, 'wide-wrap'), info);
  const maxCell = Math.max(...D.grids.DD_p2p3.cells.map(Math.abs));
  panel.append(small(`Single cells are small effects (at most about ${fx(maxCell, 2)} on the log-odds scale, a ratio of about ${fx(Math.exp(maxCell), 2)}). The difference grid is the stored contrast, computed within each centre triplet and then averaged; tap a cell to compare it with a simple subtraction.`));
  cap(panel, 'Each of the first two grids is one process against its own controls. The third is their difference. For the hairpin pair the two grids are alike and the difference is blank. For the two bases just downstream they are not: for example, T·T is favoured in SBS13 and disfavoured in SBS2.');
  const keys = () => (pair === 0 ? ['SBS13_p2p3', 'SBS2_p2p3', 'DD_p2p3', ['+2', '+3']] : ['SBS13_m4p2', 'SBS2_m4p2', 'DD_m4p2', ['-4', '+2']]);
  const GX = [70, 400, 730], GY = 120, SZ = 170, C = SZ / 4;
  function run() {
    stop(); filled = 0; pick = -1;
    if (K.reducedMotion()) { filled = 16; draw(); return; }
    const step = () => {
      if (filled >= 16) return;
      const i = filled, r = i >> 2, c = i & 3;
      draw();
      const ghost = S('rect', { x: GX[1] + c * C + 1, y: GY + r * C + 1, width: C - 2, height: C - 2, rx: 3, fill: 'var(--accent-2)', 'fill-opacity': 0.5 });
      fig.append(ghost);
      anim = K.animate(60, (t) => ghost.setAttribute('transform', `translate(${(GX[0] - GX[1]) * t},0)`), () => { ghost.remove(); filled = i + 1; draw(); timer = setTimeout(step, 10); });
    };
    step();
  }
  function draw() {
    clear(fig);
    const [ka, kb, kd, axes] = keys(), A = D.grids[ka], B = D.grids[kb], Dd = D.grids[kd];
    [[GX[0], 'var(--accent-2)'], [GX[1], 'var(--accent)']].forEach(([x, col]) => {
      for (let j = 0; j < 3; j++) fig.append(S('rect', { x: x + 30 + j * 11, y: 30, width: 9, height: 9, fill: col }));
      fig.append(T(x + 78, 39, '÷', { 'font-size': 13 }));
      for (let j = 0; j < 3; j++) fig.append(S('rect', { x: x + 90 + j * 11, y: 30, width: 9, height: 9, fill: 'var(--muted)' }));
      fig.append(T(x + 85, 56, 'mutated ÷ own controls', { 'text-anchor': 'middle', 'font-size': 9, class: 'muted-t' }));
    });
    heat(fig, GX[0], GY, SZ, A.cells, { title: 'SBS13 vs its controls', scale: 0.38, axes });
    heat(fig, GX[1], GY, SZ, B.cells, { title: 'SBS2 vs its controls', scale: 0.38, axes });
    const shown = Dd.cells.map((v, i) => (i < filled ? v : null));
    heat(fig, GX[2], GY, SZ, shown, { title: 'difference (stored)', scale: 0.38, axes, onCell: (i) => { if (i < filled) { pick = i; say(); } } });
    fig.append(T(GX[0] + SZ + 80, GY + SZ / 2 + 10, '−', { 'text-anchor': 'middle', 'font-size': 40 }));
    fig.append(T(GX[1] + SZ + 80, GY + SZ / 2 + 10, '=', { 'text-anchor': 'middle', 'font-size': 40 }));
    const x = logs(1, 1000, 300, 960), yb = 380;
    fig.append(T(300, yb - 14, 'contrast G² for this pair (log scale)', { 'font-size': 11, class: 'muted-t' }));
    fig.append(S('line', { x1: 300, x2: 960, y1: yb + 20, y2: yb + 20, stroke: 'var(--line)' }));
    [1, 10, 100, 1000].forEach((v) => fig.append(T(x(v), yb + 36, fi(v), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' })));
    if (filled >= 16) {
      const hit = Dd.g2 > E6_THR;
      fig.append(S('rect', { x: 300, y: yb, width: x(Dd.g2) - 300, height: 18, fill: hit ? 'var(--good)' : 'var(--muted)' }));
      fig.append(T(x(Dd.g2) + 6, yb + 14, `${fx(Dd.g2, 1)}${hit ? '' : ' (no difference: both processes share this pair)'}`, { 'font-size': 12, 'font-weight': 600 }));
    }
    fig.append(S('line', { x1: x(E6_THR), x2: x(E6_THR), y1: yb - 6, y2: yb + 24, stroke: 'var(--ink)', 'stroke-width': 2 }));
    fig.append(T(x(E6_THR), yb + 52, 'threshold 29.2', { 'text-anchor': 'middle', 'font-size': 10 }));
    say();
    function say() {
      if (pick < 0) { info.textContent = filled < 16 ? 'Press Subtract to take the SBS2 grid away from the SBS13 grid, cell by cell.' : ''; return; }
      const i = pick, nm = `${BASES[i >> 2]} at ${mn(axes[0])}, ${BASES[i & 3]} at ${mn(axes[1])}`;
      info.textContent = `${nm}: simple subtraction ${sg(A.cells[i])} − (${sg(B.cells[i])}) = ${sg(A.cells[i] - B.cells[i])}; stored contrast (within each centre triplet, averaged) ${sg(Dd.cells[i])}.`;
    }
  }
  draw();
}
// steer8.scan.<cohort>.top6 and the replication table of A1_NONPCAWG_RESULTS.md section 3
const E6_SBS2 = [[-4, 2, 1764.8], [-3, 1, 611.7], [2, 3, 383.5], [-3, -2, 337.1], [-5, 2, 316.2], [3, 4, 272.7]];
const E6_SBS13 = [[1, 2, 1833.6], [-4, 2, 1261.3], [1, 3, 969.2], [2, 3, 782.9], [-3, -2, 368.9], [-3, 1, 322.3]];
const E6_DD = [[2, 3, 465.9, 838.5, 0.956], [2, 4, 72.3, 177.2, 0.942], [-3, -2, 63.4, 149.4, 0.909], [3, 4, 71.9, 134.7, 0.946], [6, 7, 87.5, 111.8, 0.878], [5, 6, 54.0, 96.5, 0.752], [4, 7, 43.6, 46.7, 0.719]];
function e6B(panel) {
  tagRow(panel, { text: 'nonPCAWG · SBS2 98,283 and SBS13 98,453 mutations' });
  let t = 0, anim = null;
  const fig = box(1000, 520);
  panel.append(row(K.button('Overlay and cancel', () => { if (anim) anim.cancel(); anim = K.animate(900, (v) => { t = v; draw(); }); }), K.button('Reset', () => { if (anim) anim.cancel(); t = 0; draw(); })), scroller(fig, 'wide-wrap'),
    small('Arcs are statistical associations, not physical contacts. The fade is an illustration of cancelling (it fades pairs that are strong in both cohorts and absent from the contrast list); the real test is the grid subtraction in Demonstration 1. Hover an arc for its G².'));
  cap(panel, 'Both processes show the hairpin pairs spanning the mutated base. In the direct comparison those cancel, and what is left lies almost entirely downstream, from +2 to +7.');
  const inDD = (a, b) => E6_DD.some((d) => d[0] === a && d[1] === b);
  const inBoth = (a, b) => E6_SBS2.some((d) => d[0] === a && d[1] === b) && E6_SBS13.some((d) => d[0] === a && d[1] === b);
  function draw() {
    clear(fig);
    const w = (g) => 1 + 7 * Math.sqrt(g / 1833.6), y1 = 130, y2 = 270 + (130 - 270) * Math.min(1, t * 1.6), fade = Math.max(0, (t - 0.6) / 0.4);
    [[E6_SBS2, y1, 'var(--accent)', 'SBS2 against its controls (strongest 6 pairs)'], [E6_SBS13, y2, 'var(--accent-2)', 'SBS13 against its controls (strongest 6 pairs)']].forEach(([list, y, col, lab], j) => {
      const xOf = ruler(fig, 60, y, 880, { labels: j === 0 || t < 0.5 });
      fig.append(T(60, j === 0 ? 24 : y + 38, lab, { 'font-size': 12, 'font-weight': 600, fill: col }));
      list.forEach(([a, b, g]) => arc(fig, xOf, a, b, y, { w: w(g), color: col, op: inBoth(a, b) && !inDD(a, b) ? 1 - 0.88 * fade : 0.85, k: 0.42, title: `${pl(a, b)} G² ${fx(g, 1)}` }));
    });
    const y3 = 450, x3 = ruler(fig, 60, y3, 880);
    fig.append(T(60, 330, 'the contrast: SBS2 against SBS13 directly (pairs above threshold, nonPCAWG G²)', { 'font-size': 12, 'font-weight': 600, fill: 'var(--good)' }));
    E6_DD.forEach(([a, b, gp, gn, r]) => arc(fig, x3, a, b, y3, { w: w(gn), color: 'var(--good)', op: fade, k: 0.42, title: `${pl(a, b)} contrast G² ${fx(gn, 1)} (PCAWG ${fx(gp, 1)}; 16-cell agreement |r| ${r})` }));
    if (fade < 0.05) fig.append(T(500, 400, 'Press "Overlay and cancel".', { 'text-anchor': 'middle', 'font-size': 12, class: 'muted-t' }));
  }
  draw();
}
function e6C(panel) {
  tagRow(panel, { toy: true, text: 'toy data: shares chosen to reproduce the direction only' });
  const sh = { s2m: 0.056, s2c: 0.062, s13m: 0.074, s13c: 0.062 }, holder = E('div'), fig = box(800, 330);
  panel.append(holder, small('For one cell, T at +2 with T at +3: each 10 × 10 square shows the share of windows with T·T. The stored data hold only centred log-odds, not these shares, so the numbers here are toy.'));
  const pile = (x, y, v, col, lab) => {
    for (let j = 0; j < 100; j++) { const f = Math.max(0, Math.min(1, v * 100 - j)); const rx = x + (j % 10) * 11, ry = y + Math.floor(j / 10) * 11; fig.append(S('rect', { x: rx, y: ry, width: 10, height: 10, fill: 'var(--surface-2)' })); if (f > 0) fig.append(S('rect', { x: rx, y: ry, width: 10 * f, height: 10, fill: col })); }
    fig.append(T(x + 55, y + 126, `${lab}: ${fx(100 * v, 1)}%`, { 'text-anchor': 'middle', 'font-size': 11 }));
  };
  const say = (lines) => lines.forEach((l, i) => fig.append(T(560, 60 + i * 22, l, { 'font-size': 12 })));
  const base = () => { clear(fig); pile(20, 20, sh.s2m, 'var(--accent)', 'SBS2 mutated'); pile(160, 20, sh.s2c, 'var(--muted)', 'SBS2 controls'); pile(20, 180, sh.s13m, 'var(--accent-2)', 'SBS13 mutated'); pile(160, 180, sh.s13c, 'var(--muted)', 'SBS13 controls'); };
  const r2 = sh.s2m / sh.s2c, r13 = sh.s13m / sh.s13c;
  const wrap = scroller(fig);
  K.stepper(holder, [
    { title: 'Four piles', text: 'Each process against its own controls.', enter: (s) => { if (!s.contains(wrap)) s.append(wrap); base(); } },
    { title: 'Ratio within SBS2', text: 'Mutated share divided by control share.', enter: () => { base(); say([`SBS2: ${fx(100 * sh.s2m, 1)}% ÷ ${fx(100 * sh.s2c, 1)}% = ${fx(r2, 3)}`]); } },
    { title: 'Ratio within SBS13', text: 'The same for the other process.', enter: () => { base(); say([`SBS2: ${fx(r2, 3)}`, `SBS13: ${fx(100 * sh.s13m, 1)}% ÷ ${fx(100 * sh.s13c, 1)}% = ${fx(r13, 3)}`]); } },
    { title: 'Ratio of ratios', text: 'The difference of differences: one ratio divided by the other.', enter: () => { base(); say([`SBS2: ${fx(r2, 3)}`, `SBS13: ${fx(r13, 3)}`, `SBS13 ÷ SBS2 = ${fx(r13 / r2, 2)}`, `log of that: ${sg(Math.log(r13 / r2), 3)}`]); } },
  ]);
}

// ---------- E7: confounder controls (real) ----------
// step 0: a1_summary.json wgs_dd[SBS2_vs_SBS13]; steps 1-3: second_pass_closure.json steer10_p95_hyper
const E7 = [
  { lab: 'all windows; assignment probability ≥ 0.70', sieve: null, n2: 98283, n13: 98453, q80: 29.24, nsig: 16, g23: 838.5, g67: 111.8 },
  { lab: 'probability ≥ 0.95, only the 49 tumours with heavy APOBEC mutation', sieve: 'possible contamination', n2: 85064, n13: 123377, q80: 29.32, nsig: 19, g23: 1010.0, g67: 117.7 },
  { lab: 'stage 1, and no possible stem', sieve: 'hairpins', n2: 39124, n13: 60129, q80: 29.02, nsig: 9, g23: 458.6, g67: 62.4 },
  { lab: 'stage 2, and centre triplet TCA only', sieve: 'triplet mix', n2: 24163, n13: 22555, q80: 29.17, nsig: 7, g23: 161.9, g67: 49.4 },
];
const per1k = (s, g = s.g23) => (1000 * g) / (s.n2 + s.n13);
function e7A(panel) {
  tagRow(panel, { text: 'SBS2 against SBS13, nonPCAWG; 1 dot = 1,000 mutations' });
  let anim = null;
  const fig = box(1000, 600), holder = E('div'), wrap = scroller(fig, 'wide-wrap');
  panel.append(holder, small('"Per 1,000 mutations" is derived here as 1000 × G² ÷ (SBS2 + SBS13 mutations): a rough size measure that does not grow with sample size.'));
  K.stepper(holder, E7.map((s, i) => ({ title: i === 0 ? 'Start' : 'Sieve: ' + s.sieve, text: i === 0 ? 'The full contrast.' : i === 1 ? 'Re-extracted with a stricter rule: keep only mutations assigned with probability ≥ 0.95 in heavily mutated tumours.' : i === 2 ? 'Keep only windows with no possible stem.' : 'Keep only windows whose centre is TCA.', enter: (st) => { if (!st.contains(wrap)) st.append(wrap); draw(i); } })));
  cap(panel, 'Each sieve strips out a competing confounder. Raw G² drops as windows are removed, yet (+2,+3) stays far above the threshold (tick) and steady per 1,000 mutations—ruling out contamination, hairpins, and triplet mix.');
  function dots(g, x, y, n, col) { for (let j = 0; j < n; j++) g.append(S('circle', { cx: x + (j % 20) * 9, cy: y + Math.floor(j / 20) * 9, r: 3, fill: col })); }
  function draw(step) {
    if (anim) anim.cancel();
    clear(fig);
    const gx = lin(0, 1050, 560, 900), px = lin(0, 6, 560, 900);
    fig.append(T(560, 14, '(+2,+3) contrast G²', { 'font-size': 11, class: 'muted-t' }));
    for (let i = 0; i <= step; i++) {
      const s = E7[i], y = 30 + i * 145, a2 = Math.round(s.n2 / 1000), a13 = Math.round(s.n13 / 1000);
      if (i > 0) { fig.append(S('line', { x1: 10, x2: 990, y1: y - 12, y2: y - 12, stroke: 'var(--muted)', 'stroke-dasharray': '2 5', 'stroke-width': 2 })); fig.append(T(10, y - 17, 'sieve: ' + s.sieve + (i === 1 ? ' (re-extracted with a stricter rule)' : ''), { 'font-size': 11, fill: 'var(--warn)', 'font-weight': 600 })); }
      fig.append(T(10, y + 8, `${i}. ${s.lab}`, { 'font-size': 11 }));
      const g = S('g', {});
      dots(g, 20, y + 24, a2, 'var(--accent)'); dots(g, 220, y + 24, a13, 'var(--accent-2)');
      g.append(T(20, y + 112, `SBS2 ${fi(s.n2)}`, { 'font-size': 10, fill: 'var(--accent)' })); g.append(T(220, y + 112, `SBS13 ${fi(s.n13)}`, { 'font-size': 10, fill: 'var(--accent-2)' }));
      fig.append(g);
      if (i === step && i >= 2) {
        const p = E7[i - 1], f2 = Math.max(0, Math.round(p.n2 / 1000) - a2), f13 = Math.max(0, Math.round(p.n13 / 1000) - a13);
        const fall = S('g', {});
        for (let j = 0; j < f2; j++) { const q = a2 + j; fall.append(S('circle', { cx: 20 + (q % 20) * 9, cy: y + 24 + Math.floor(q / 20) * 9, r: 3, fill: 'var(--accent)' })); }
        for (let j = 0; j < f13; j++) { const q = a13 + j; fall.append(S('circle', { cx: 220 + (q % 20) * 9, cy: y + 24 + Math.floor(q / 20) * 9, r: 3, fill: 'var(--accent-2)' })); }
        fig.append(fall);
        anim = K.animate(800, (t) => { fall.setAttribute('transform', `translate(${t * 30},${t * 25})`); fall.setAttribute('opacity', String(1 - 0.85 * t)); });
        fig.append(T(420, y + 100, `${f2 + f13} dots fall out`, { 'font-size': 10, class: 'muted-t' }));
      }
      if (i === step && i === 1) { g.setAttribute('opacity', '0'); anim = K.animate(600, (t) => g.setAttribute('opacity', String(t))); }
      fig.append(S('rect', { x: 560, y: y + 18, width: gx(s.g23) - 560, height: 18, fill: 'var(--good)' }));
      fig.append(T(gx(s.g23) + 6, y + 32, fx(s.g23, 1), { 'font-size': 12, 'font-weight': 700 }));
      fig.append(S('line', { x1: gx(s.q80), x2: gx(s.q80), y1: y + 12, y2: y + 42, stroke: 'var(--ink)', 'stroke-width': 2 }));
      fig.append(T(gx(s.q80) + 3, y + 52, 'threshold ' + fx(s.q80, 1), { 'font-size': 9, class: 'muted-t' }));
      fig.append(S('rect', { x: 560, y: y + 62, width: px(per1k(s)) - 560, height: 8, fill: 'var(--accent-2)' }));
      fig.append(T(px(per1k(s)) + 6, y + 70, `${fx(per1k(s), 2)} per 1,000 mutations (derived)`, { 'font-size': 10 }));
      fig.append(T(560, y + 94, `pairs above threshold: ${s.nsig}`, { 'font-size': 11 }));
      for (let j = 0; j < s.nsig; j++) fig.append(S('circle', { cx: 700 + j * 8, cy: y + 90, r: 3, fill: 'var(--good)' }));
    }
  }
}
function e7B(panel) {
  tagRow(panel, { text: 'SBS2 against SBS13, nonPCAWG' });
  let mode = 0;
  const fig = box(1000, 420);
  panel.append(seg(['G²', 'per 1,000 mutations (derived)'], (i) => { mode = i; draw(); }, 0, 'measure').el, scroller(fig, 'wide-wrap'));
  cap(panel, 'All four states side by side. The (+2,+3) difference stays far above the threshold at every stage; per 1,000 mutations it stays in the same range. Lower row: the (+6,+7) pair.');
  function draw() {
    clear(fig);
    const y = mode === 0 ? logs(10, 2000, 280, 40) : lin(0, 6, 280, 40);
    (mode === 0 ? [10, 100, 1000] : [0, 2, 4, 6]).forEach((v) => { fig.append(S('line', { x1: 50, x2: 990, y1: y(v), y2: y(v), stroke: 'var(--line)' })); fig.append(T(44, y(v) + 4, fi(v), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' })); });
    fig.append(T(50, 20, mode === 0 ? '(+2,+3) contrast G², log scale (each gridline ×10)' : '(+2,+3) G² per 1,000 mutations (derived)', { 'font-size': 11, class: 'muted-t' }));
    E7.forEach((s, i) => {
      const x = 90 + i * 230, v = mode === 0 ? s.g23 : per1k(s);
      fig.append(S('rect', { x, y: y(v), width: 70, height: 280 - y(v), fill: 'var(--good)' }));
      fig.append(T(x + 35, y(v) - 6, fx(v, mode ? 2 : 1), { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700 }));
      if (mode === 0) { fig.append(S('line', { x1: x - 10, x2: x + 80, y1: y(s.q80), y2: y(s.q80), stroke: 'var(--ink)', 'stroke-dasharray': '4 3' })); fig.append(T(x + 84, y(s.q80) + 4, 'threshold', { 'font-size': 9 })); }
      fig.append(T(x + 100, 70, `SBS2 ${fi(s.n2)}`, { 'font-size': 10, fill: 'var(--accent)' }));
      fig.append(T(x + 100, 84, `SBS13 ${fi(s.n13)}`, { 'font-size': 10, fill: 'var(--accent-2)' }));
      fig.append(T(x - 10, 300, `stage ${i}${s.sieve ? ': ' + s.sieve : ''}`, { 'font-size': 11, 'font-weight': 600 }));
      for (let j = 0; j < s.nsig; j++) fig.append(S('circle', { cx: x + (j % 10) * 9, cy: 316 + Math.floor(j / 10) * 9, r: 3, fill: 'var(--good)' }));
      fig.append(T(x + 96, 320, `${s.nsig} pairs above threshold`, { 'font-size': 9.5, class: 'muted-t' }));
      const v67 = mode === 0 ? s.g67 : per1k(s, s.g67), w67 = mode === 0 ? (Math.log10(v67) - 1) * 60 : v67 * 60;
      fig.append(S('rect', { x, y: 350, width: w67, height: 10, fill: 'var(--accent-2)' }));
      fig.append(T(x + w67 + 4, 359, `(+6,+7) ${fx(v67, mode ? 2 : 1)}`, { 'font-size': 10 }));
    });
  }
  draw();
}
function e7C(panel, D) {
  tagRow(panel, { text: 'SBS2 against SBS13, (+2,+3), step 0 and step 1' });
  const fig = box(720, 300);
  panel.append(E('div', { class: 'ex-narrow3' }, fig));
  compare16(fig, { title: 'stage 0 (probability ≥ 0.70)', cells: D.grids.DD_p2p3.cells, sub: ['G² ' + fx(D.grids.DD_p2p3.g2, 1)] }, { title: 'stage 1 (≥ 0.95, heavy APOBEC)', cells: D.grids.DDp95_p2p3.cells, sub: ['G² ' + fx(D.grids.DDp95_p2p3.g2, 1)] }, { scale: 0.38, axes: ['+2', '+3'], xLab: 'stage 0 cell', yLab: 'stage 1 cell' });
  cap(panel, 'Tightening the assignment rule leaves the 16-cell pattern almost unchanged. Contamination would be expected to weaken it. Hover a cell to find its point. This view covers only the first of the three controls.');
}

// ---------- E8: SBS17 period (real) ----------
const WAVE_COH = [['SBS17b', 'SBS17b'], ['SBS17a', 'SBS17a'], ['SBS28', 'SBS28'], ['SBS3_T', 'SBS3_T (control)']];
function wavePts(arr, far) { const o = []; arr.forEach((v, i) => { const x = i < 75 ? i - 75 : i - 74; if (Math.abs(x) <= 1) return; if (!far || Math.abs(x) >= 16) o.push([x, v]); }); return o; }
function solve3(A, b) {
  const M = A.map((r, i) => [...r, b[i]]);
  for (let c = 0; c < 3; c++) {
    let p = c; for (let r = c + 1; r < 3; r++) if (Math.abs(M[r][c]) > Math.abs(M[p][c])) p = r;
    [M[c], M[p]] = [M[p], M[c]];
    for (let r = 0; r < 3; r++) if (r !== c) { const f = M[r][c] / M[c][c]; for (let k = 0; k < 4; k++) M[r][k] -= f * M[c][k]; }
  }
  return [0, 1, 2].map((i) => M[i][3] / M[i][i]);
}
function fitWave(pts, P) {
  const w = (2 * Math.PI) / P, A = [[0, 0, 0], [0, 0, 0], [0, 0, 0]], b = [0, 0, 0];
  for (const [x, y] of pts) { const f = [1, Math.cos(w * x), Math.sin(w * x)]; for (let i = 0; i < 3; i++) { b[i] += f[i] * y; for (let j = 0; j < 3; j++) A[i][j] += f[i] * f[j]; } }
  const be = solve3(A, b), m = pts.reduce((s, p) => s + p[1], 0) / pts.length;
  let ss = 0, st = 0;
  for (const [x, y] of pts) { ss += (y - (be[0] + be[1] * Math.cos(w * x) + be[2] * Math.sin(w * x))) ** 2; st += (y - m) ** 2; }
  return { r2: 1 - ss / st, b: be, amp: Math.hypot(be[1], be[2]), f: (x) => be[0] + be[1] * Math.cos(w * x) + be[2] * Math.sin(w * x) };
}
function scanWave(pts) { const o = []; for (let k = 0; k <= 450; k++) { const P = 8.5 + k / 100; o.push([P, fitWave(pts, P).r2]); } return o; }
function waveCtl(panel, W, onChange) {
  // shared controls: cohort selector, period slider, find-best; returns state
  const st = { ci: 0, P: 12, scans: {}, anim: null };
  const scan = () => { const k = WAVE_COH[st.ci][0]; if (!st.scans[k]) st.scans[k] = scanWave(wavePts(W.cohorts[k].at_lor_150, true)); return st.scans[k]; };
  st.scan = scan;
  const msg = E('span', { class: 'ex-small', 'aria-live': 'polite' });
  const sl = K.slider({ label: 'Repeat length (bp)', min: 8.5, max: 13, step: 0.01, value: 12, format: (v) => fx(v, 2), onInput: (v) => { if (st.anim) st.anim.cancel(); st.P = v; msg.textContent = ''; onChange(); } });
  const best = () => {
    if (st.anim) st.anim.cancel();
    const sc = scan(), top = sc.reduce((a, b) => (b[1] > a[1] ? b : a));
    const done = () => { st.P = top[0]; sl.set(top[0]); msg.textContent = `best repeat length ${fx(top[0], 2)} bp, R² ${fx(top[1], 2)}`; onChange(); };
    st.anim = K.animate(1800, (t) => { st.P = Math.round((8.5 + 4.5 * t) * 100) / 100; sl.set(st.P); onChange(); }, done);
  };
  panel.append(seg(WAVE_COH.map((c) => c[1]), (i) => { st.ci = i; msg.textContent = ''; onChange(); }, 0, 'cohort').el, sl.el, row(K.button('Find the best', best), msg));
  return st;
}
function e8A(panel, W) {
  const tag = tagRow(panel, {});
  let zoom = false;
  const fig = box(1000, 330), strip = box(1000, 120), out = E('p', { class: 'ex-readout' });
  const st = waveCtl(panel, W, () => draw());
  panel.append(check('zoom to far region', (v) => { zoom = v; draw(); }).el, scroller(fig, 'wide-wrap'), out, scroller(strip, 'wide-wrap'));
  cap(panel, 'Each dot is one position: above zero means A or T is more common there in mutated windows than in controls. Drag the repeat length until the curve sits on the dots. The fit peaks sharply at 10.29 bp for both SBS17 signatures, and the control signature shows no wave. Close to the mutation the pattern is stronger and less regular, so the fit uses only positions 16 to 75 on each side.');
  function draw() {
    const key = WAVE_COH[st.ci][0], C = W.cohorts[key], all = wavePts(C.at_lor_150, false), far = wavePts(C.at_lor_150, true), fit = fitWave(far, st.P);
    tag.textContent = `${WAVE_COH[st.ci][1]} · ${fi(C.n_fg)} mutated sites`;
    clear(fig);
    const [y0, y1] = zoom ? [-0.3, 0.3] : [-0.5, 1.0], PW = 790, PH = 270, x = lin(-75, 75, 0, PW), y = lin(y0, y1, PH, 0);
    const plot = S('svg', { x: 50, y: 20, width: PW, height: PH, overflow: 'hidden' });
    plot.append(S('rect', { x: x(-15), y: 0, width: x(15) - x(-15), height: PH, fill: 'var(--muted)', 'fill-opacity': 0.14 }));
    plot.append(S('line', { x1: 0, x2: PW, y1: y(0), y2: y(0), stroke: 'var(--line)' }));
    [all.filter((p) => p[0] < 0), all.filter((p) => p[0] > 0)].forEach((side) => plot.append(S('polyline', { points: side.map(([a, b]) => `${x(a)},${y(b)}`).join(' '), fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1, opacity: 0.5 })));
    all.forEach(([a, b]) => plot.append(S('circle', { cx: x(a), cy: y(b), r: 2.6, fill: 'var(--accent)', opacity: Math.abs(a) >= 16 ? 1 : 0.45 })));
    const curve = (lo, hi) => { let d = ''; for (let q = lo; q <= hi; q += 0.5) d += (q === lo ? 'M' : 'L') + x(q).toFixed(1) + ',' + y(fit.f(q)).toFixed(1); return d; };
    [[-75, -16], [16, 75]].forEach(([lo, hi]) => plot.append(S('path', { d: curve(lo, hi), fill: 'none', stroke: 'var(--accent-2)', 'stroke-width': 2 })));
    plot.append(S('path', { d: curve(-16, 16), fill: 'none', stroke: 'var(--accent-2)', 'stroke-width': 1.5, 'stroke-dasharray': '4 4' }));
    fig.append(plot);
    fig.append(T(50 + x(0), 16, 'near the mutation: not used in the fit', { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' }));
    [-75, -50, -25, 0, 25, 50, 75].forEach((p) => fig.append(T(50 + x(p), 20 + PH + 16, P(p), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' })));
    (zoom ? [-0.3, 0, 0.3] : [-0.5, 0, 0.5, 1]).forEach((v) => fig.append(T(44, 20 + y(v) + 4, sg(v, 1), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' })));
    fig.append(T(50, 326, 'A/T log-odds, mutated against controls, by position', { 'font-size': 10, class: 'muted-t' }));
    const mh = 230, my = 50, r2 = Math.max(0, fit.r2);
    fig.append(S('rect', { x: 900, y: my, width: 30, height: mh, fill: 'none', stroke: 'var(--line)' }));
    fig.append(S('rect', { x: 900, y: my + mh * (1 - r2), width: 30, height: mh * r2, fill: 'var(--accent-2)' }));
    fig.append(T(915, my - 22, 'R²', { 'text-anchor': 'middle', 'font-size': 13, 'font-weight': 700 }));
    fig.append(T(915, my - 8, fx(fit.r2, 3), { 'text-anchor': 'middle', 'font-size': 12 }));
    fig.append(T(940, my + 4, '1', { 'font-size': 10 })); fig.append(T(940, my + mh, '0', { 'font-size': 10 }));
    out.textContent = `Repeat length ${fx(st.P, 2)} bp. R² (share of the up-and-down that the wave accounts for) = ${fx(fit.r2, 3)}. Amplitude ${fx(fit.amp, 3)} log-odds.`;
    clear(strip);
    const sc = st.scan(), sx = lin(8.5, 13, 50, 840), sy = lin(0, 1, 100, 10);
    strip.append(S('polyline', { points: sc.map(([p, r]) => `${sx(p).toFixed(1)},${sy(Math.max(0, r)).toFixed(1)}`).join(' '), fill: 'none', stroke: 'var(--accent-2)', 'stroke-width': 1.5 }));
    strip.append(S('line', { x1: sx(st.P), x2: sx(st.P), y1: 6, y2: 102, stroke: 'var(--ink)', 'stroke-width': 1.5 }));
    [9, 10, 11, 12, 13].forEach((p) => strip.append(T(sx(p), 116, p + ' bp', { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' })));
    strip.append(T(860, 30, 'R² against', { 'font-size': 10, class: 'muted-t' })); strip.append(T(860, 44, 'repeat length', { 'font-size': 10, class: 'muted-t' }));
    strip.append(T(44, sy(1) + 4, '1', { 'text-anchor': 'end', 'font-size': 9 })); strip.append(T(44, sy(0) + 4, '0', { 'text-anchor': 'end', 'font-size': 9 }));
  }
  draw();
}
function e8B(panel, W) {
  const tag = tagRow(panel, {});
  const fig = box(1000, 340), out = E('p', { class: 'ex-readout' });
  const st = waveCtl(panel, W, () => draw());
  panel.append(scroller(fig, 'wide-wrap'), out);
  cap(panel, 'Cut the profile into pieces one repeat long and stack them. At the right repeat length the pieces agree and the cloud collapses into a single curve. Left: far positions only, with guide lines one repeat apart. Right: every far position replotted at its place within one repeat. Press "Find the best" to watch the cloud pull together as the length sweeps.');
  function draw() {
    const key = WAVE_COH[st.ci][0], C = W.cohorts[key], far = wavePts(C.at_lor_150, true), fit = fitWave(far, st.P), Pp = st.P;
    tag.textContent = `${WAVE_COH[st.ci][1]} · ${fi(C.n_fg)} mutated sites`;
    clear(fig);
    const LW = 520, PH = 260, x = lin(-75, 75, 0, LW), y = lin(-0.3, 0.3, PH, 0);
    const left = S('svg', { x: 40, y: 30, width: LW, height: PH, overflow: 'hidden' });
    left.append(S('rect', { x: x(-15.5), y: 0, width: x(15.5) - x(-15.5), height: PH, fill: 'var(--muted)', 'fill-opacity': 0.14 }));
    left.append(S('line', { x1: 0, x2: LW, y1: y(0), y2: y(0), stroke: 'var(--line)' }));
    for (let g = -Math.floor(75 / Pp); g <= Math.floor(75 / Pp); g++) left.append(S('line', { x1: x(g * Pp), x2: x(g * Pp), y1: 0, y2: PH, stroke: 'var(--accent-2)', 'stroke-opacity': 0.35 }));
    far.forEach(([a, b]) => left.append(S('circle', { cx: x(a), cy: y(b), r: 2.6, fill: 'var(--accent)' })));
    fig.append(left);
    [-75, -50, -25, 0, 25, 50, 75].forEach((p) => fig.append(T(40 + x(p), 30 + PH + 16, P(p), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' })));
    fig.append(T(40, 18, 'far positions (16 to 75 each side)', { 'font-size': 11, class: 'muted-t' }));
    const RW = 360, fxp = lin(0, Pp, 0, RW);
    const right = S('svg', { x: 610, y: 30, width: RW, height: PH, overflow: 'hidden' });
    right.append(S('rect', { x: 0, y: 0, width: RW, height: PH, fill: 'none', stroke: 'var(--line)' }));
    right.append(S('line', { x1: 0, x2: RW, y1: y(0), y2: y(0), stroke: 'var(--line)' }));
    const bins = Array.from({ length: 10 }, () => [0, 0]);
    far.forEach(([a, b]) => { const ph = ((a % Pp) + Pp) % Pp, bi = Math.min(9, Math.floor((ph / Pp) * 10)); bins[bi][0] += b; bins[bi][1]++; right.append(S('circle', { cx: fxp(ph), cy: y(b), r: 2.6, fill: 'var(--accent)', 'fill-opacity': 0.8 })); });
    right.append(S('polyline', { points: bins.map(([s, n], i) => `${(((i + 0.5) / 10) * RW).toFixed(1)},${y(n ? s / n : 0).toFixed(1)}`).join(' '), fill: 'none', stroke: 'var(--accent-2)', 'stroke-width': 2.5 }));
    fig.append(right);
    fig.append(T(610, 18, `all 120 far positions stacked into one repeat of ${fx(Pp, 2)} bp`, { 'font-size': 11, class: 'muted-t' }));
    fig.append(T(610, 30 + PH + 16, '0', { 'font-size': 10, class: 'muted-t' })); fig.append(T(610 + RW, 30 + PH + 16, fx(Pp, 2) + ' bp', { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' }));
    out.textContent = `Repeat length ${fx(Pp, 2)} bp. R² of the wave fit = ${fx(fit.r2, 3)}. Line on the right: average of the dots in each tenth of the repeat.`;
  }
  draw();
}
function e8C(panel, W) {
  const tag = tagRow(panel, {});
  let ci = 0, shown = false;
  const fig = box(1000, 320), out = E('p', { class: 'ex-readout' });
  panel.append(seg(WAVE_COH.map((c) => c[1]), (i) => { ci = i; shown = false; draw(); }, 0, 'cohort').el, row(K.button('Measure', () => { shown = true; draw(); })), scroller(fig, 'wide-wrap'), out);
  cap(panel, 'Rough check: the crudest estimate is to count the bases between peaks. Positions +16 to +75 only, smoothed by averaging each point with its two neighbours; flags mark points higher than both neighbours. Peak-picking on noisy data is fragile, so expect some gaps of 9 or 11.');
  function draw() {
    const key = WAVE_COH[ci][0], C = W.cohorts[key];
    tag.textContent = `${WAVE_COH[ci][1]} · ${fi(C.n_fg)} mutated sites`;
    const v = {}; wavePts(C.at_lor_150, true).forEach(([a, b]) => { if (a > 0) v[a] = b; });
    const sm = {}; for (let p = 17; p <= 74; p++) sm[p] = (v[p - 1] + v[p] + v[p + 1]) / 3;
    const peaks = []; for (let p = 18; p <= 73; p++) if (sm[p] > sm[p - 1] && sm[p] > sm[p + 1]) peaks.push(p);
    clear(fig);
    const x = lin(16, 75, 50, 970), y = lin(-0.3, 0.3, 250, 30);
    fig.append(S('line', { x1: 50, x2: 970, y1: y(0), y2: y(0), stroke: 'var(--line)' }));
    for (let p = 16; p <= 75; p++) { fig.append(S('circle', { cx: x(p), cy: y(Math.max(-0.3, Math.min(0.3, v[p]))), r: 2, fill: 'var(--muted)' })); fig.append(S('line', { x1: x(p), x2: x(p), y1: 262, y2: p % 5 === 0 ? 272 : 266, stroke: 'var(--muted)' })); if (p % 10 === 0) fig.append(T(x(p), 286, '+' + p, { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' })); }
    fig.append(S('polyline', { points: Object.keys(sm).map((p) => `${x(+p)},${y(sm[p])}`).join(' '), fill: 'none', stroke: 'var(--accent)', 'stroke-width': 2 }));
    peaks.forEach((p) => { fig.append(S('line', { x1: x(p), x2: x(p), y1: y(sm[p]), y2: y(sm[p]) - 18, stroke: 'var(--ink)' })); fig.append(S('path', { d: `M${x(p)},${y(sm[p]) - 18} l9,4 l-9,4z`, fill: 'var(--warn)' })); });
    const gaps = peaks.slice(1).map((p, i) => p - peaks[i]);
    if (shown && gaps.length) {
      gaps.forEach((g, i) => { const a = x(peaks[i]), b = x(peaks[i + 1]); fig.append(S('path', { d: `M${a},300 L${a},306 L${b},306 L${b},300`, fill: 'none', stroke: 'var(--accent-2)', 'stroke-width': 1.5 })); fig.append(T((a + b) / 2, 318, String(g), { 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 700 })); });
      out.textContent = `${peaks.length} peaks; spacings ${gaps.join(', ')} bases; mean ${fx(gaps.reduce((s, g) => s + g, 0) / gaps.length, 1)} bases.`;
    } else out.textContent = shown ? 'Fewer than two peaks: nothing to measure.' : `${peaks.length} peaks flagged. Press Measure to bracket the gaps between them.`;
  }
  draw();
}

// ---------- E9: external replication (real) ----------
// a1_summary.json wgs_scan[].pcawg_rep; dagger values from A1_NONPCAWG_RESULTS.md section 3
const E9 = [['SBS17b', 99280, 87, 80, 0.95, true], ['SBS17a', 50078, 79, 70, 0.91, true], ['SBS7a', 94180, 35, 32, 0.94], ['SBS13', 98453, 14, 14, 0.92], ['MMR_MSI_T', 64437, 13, 13, 0.82], ['SBS2', 98283, 10, 10, 0.97], ['SBS18', 62718, 10, 10, 0.89], ['SBS1', 58720, 7, 6, 0.93], ['SBS22', 61648, 6, 4, 0.55], ['SBS3_C', 97358, 3, 3, 0.90], ['SBS3_T', 98745, 3, 3, 0.63], ['SBS5_C', 96459, 3, 3, 0.69], ['SBS9', 7374, 3, 2, 0.94], ['MMR_MSI_C', 87279, 2, 2, 0.92]];
const LEDGER = [['Patients and tumours', 'PCAWG donors', '29 other studies, overlaps removed', true], ['Mutation-calling software', 'one consortium\'s pipeline', 'other callers', true], ['Assignment of mutations to signatures', 'same method', 'same method', false], ['Reference genome and repeat mask', 'same', 'same', false], ['How control windows are chosen', 'same', 'same', false]];
function linkGlyph(ind) {
  const f = box(60, 20, 'ex-link');
  if (ind) { f.append(S('path', { d: 'M4,10 h16 M40,10 h16', stroke: 'var(--good)', 'stroke-width': 3 })); f.append(S('path', { d: 'M24,4 l4,12 M32,4 l4,12', stroke: 'var(--good)', 'stroke-width': 2 })); }
  else { [8, 22, 36].forEach((x) => f.append(S('rect', { x, y: 5, width: 16, height: 10, rx: 5, fill: 'none', stroke: 'var(--warn)', 'stroke-width': 2.5 }))); }
  return f;
}
function e9A(panel) {
  tagRow(panel, { text: 'pairs from PCAWG, checked in 1,529 external tumours' });
  let shown = 0, ring = false, anim = null;
  const total = E9.reduce((s, c) => s + c[2], 0), rep = E9.reduce((s, c) => s + c[3], 0);
  const fig = box(600, 520), counter = E('p', { class: 'ex-readout', 'aria-live': 'polite' }), sentence = E('p', { class: 'ex-readout' });
  const ledger = E('div', { class: 'ex-ledger' }, E('div', { class: 'ex-ledger-h' }, E('span', {}, 'ingredient'), E('span', {}, 'first data set'), E('span', {}, ''), E('span', {}, 'external data set'), E('span', {}, '')));
  LEDGER.forEach(([name, a, b, ind], i) => {
    const r = E('div', { class: 'ex-ledger-r', tabindex: 0, role: 'button' }, E('span', { class: 'ex-ledger-n' }, name), E('span', {}, a), linkGlyph(ind), E('span', {}, b), E('span', { class: ind ? 'ex-chip-good' : 'ex-chip-warn' }, ind ? 'independent' : 'shared'));
    const on = () => { sentence.textContent = ind ? 'A pattern caused by this would not be expected to reappear.' : 'A pattern caused by this would reappear in both. Replication cannot rule it out.'; ring = i === 4; draw(); };
    r.addEventListener('mouseenter', on); r.addEventListener('focus', on); r.addEventListener('click', on);
    ledger.append(r);
  });
  panel.append(row(K.button('Run the external check', () => { if (anim) anim.cancel(); anim = K.animate(1500, (t) => { shown = Math.round(t * total); draw(); }); }), K.button('Reset', () => { if (anim) anim.cancel(); shown = 0; draw(); })), counter,
    E('div', { class: 'ex-two' }, E('div', {}, fig), E('div', {}, ledger, sentence)));
  cap(panel, '252 of 275 pairs reappear in tumours from other studies, called with other software. That rules out chance and anything peculiar to the first consortium. It does not rule out anything built into the steps both analyses share, which is why the generic floor replicates as well as the real findings. Which dots in a group failed is not shown by the data; crosses are placed at the end of each group.');
  function draw() {
    clear(fig);
    let y = 14, idx = 0, filled = 0;
    if (ring) fig.append(T(130, 10, 'rings: the generic floor pairs replicate too (illustrative placement)', { 'font-size': 10, fill: 'var(--warn)' }));
    E9.forEach(([c, , n, k, r, dag]) => {
      y += 10;
      fig.append(T(0, y + 4, c, { 'font-size': 11, 'font-weight': 600 }));
      fig.append(T(118, y + 4, `${k}/${n}`, { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' }));
      for (let j = 0; j < n; j++) {
        const cx = 132 + (j % 25) * 18, cy = y + Math.floor(j / 25) * 17, done = idx < shown;
        fig.append(S('circle', { cx, cy, r: 6, fill: done && j < k ? 'var(--good)' : 'none', stroke: done && j < k ? 'var(--good)' : 'var(--muted)', 'stroke-width': 1.5 }));
        if (done && j >= k) cross(fig, cx, cy, 4, 'var(--bad)', 2);
        if (ring && j < 2) fig.append(S('circle', { cx, cy, r: 9, fill: 'none', stroke: 'var(--warn)', 'stroke-width': 2 }));
        if (done && j < k) filled++;
        idx++;
      }
      y += Math.ceil(n / 25) * 17;
    });
    fig.setAttribute('viewBox', `0 0 600 ${y + 10}`);
    counter.textContent = shown === 0 ? `${total} pairs found in PCAWG (hollow). Press the button to check each in the external tumours.` : `${filled} of ${total} replicated${shown >= total ? ` (${fx((100 * rep) / total, 1)}%)` : ''}.`;
  }
  draw();
}
function e9B(panel, D) {
  tagRow(panel, { text: 'SBS2 pair (−4,+2): PCAWG validation half and external cohort' });
  let mode = 0;
  const A = D.grids.P5val_SBS2_m4p2, B = D.grids.SBS2_m4p2, nA = 46113, nB = 98283;
  const fig = box(720, 310), bars = box(720, 90);
  panel.append(E('div', { class: 'ex-narrow3' }, fig), seg(['show raw G²', 'per 1,000 mutations'], (i) => { mode = i; drawBars(); }, 0, 'measure').el, E('div', { class: 'ex-narrow3' }, bars));
  compare16(fig, { title: 'first data set (PCAWG)', cells: A.cells, sub: [`${fi(nA)} mutations, G² ${fx(A.g2, 1)}`] }, { title: 'external data set', cells: B.cells, sub: [`${fi(nB)} mutations, G² ${f1c(B.g2)}`] }, { partner: true, scale: 0.38, axes: ['-4', '+2'], xLab: 'first data set cell', yLab: 'external cell' });
  const tbl = E('table', { class: 'ex-table ex-ledger-t' }, E('thead', {}, E('tr', {}, ...['Ingredient', 'First data set', 'External data set', 'Status'].map((h) => E('th', {}, h)))), E('tbody', {}, ...LEDGER.map(([n, a, b, ind]) => E('tr', {}, E('td', { 'data-label': 'Ingredient' }, n), E('td', { 'data-label': 'First data set' }, a), E('td', { 'data-label': 'External data set' }, b), E('td', { 'data-label': 'Status' }, ind ? 'independent' : 'shared')))));
  panel.append(E('div', { class: 'ex-tablewrap' }, tbl));
  cap(panel, 'Replication is more than a second significant p-value. The same 16-cell pattern comes back cell for cell. The statistic is twice as large in the external cohort only because that cohort is twice as large. One example; 252 pairs were checked this way.');
  function drawBars() {
    clear(bars);
    const vals = [[A.g2, nA, 'first'], [B.g2, nB, 'external']], max = mode === 0 ? 1900 : 20;
    vals.forEach(([g, n, lab], i) => {
      const v = mode === 0 ? g : (1000 * g) / n, w = (560 * v) / max;
      bars.append(T(0, 22 + i * 36, lab, { 'font-size': 11 }));
      bars.append(S('rect', { x: 70, y: 10 + i * 36, width: w, height: 18, fill: i ? 'var(--accent-2)' : 'var(--accent)' }));
      bars.append(T(76 + w, 24 + i * 36, mode === 0 ? fx(v, 1) : fx(v, 1) + ' per 1,000 (derived)', { 'font-size': 11 }));
    });
  }
  drawBars();
}
function e9C(panel) {
  tagRow(panel, { text: 'pairs from PCAWG, checked in 1,529 external tumours' });
  let by = 0;
  const fig = box(1000, 470);
  panel.append(seg(['sort by count', 'sort by agreement r'], (i) => { by = i; draw(); }, 0, 'sort').el, scroller(fig, 'wide-wrap'),
    small('† median r for SBS17b and SBS17a is from the results document; the summary file holds no value for them.'));
  cap(panel, 'Filled: replicated; hollow: carried over but not replicated. Bar end: median agreement of the 16-cell patterns. Start: external mutation count.');
  function draw() {
    clear(fig);
    const rows = E9.slice().sort((a, b) => (by === 0 ? b[2] - a[2] : b[4] - a[4])), x = lin(0, 90, 260, 900);
    rows.forEach(([c, n, carried, k, r, dag], i) => {
      const y = 16 + i * 31;
      fig.append(T(10, y + 14, c, { 'font-size': 12, 'font-weight': 600 }));
      fig.append(T(250, y + 14, fi(n), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' }));
      fig.append(S('rect', { x: 260, y, width: x(k) - 260, height: 20, fill: 'var(--good)' }));
      fig.append(S('rect', { x: x(k), y, width: x(carried) - x(k), height: 20, fill: 'none', stroke: 'var(--muted)' }));
      fig.append(T(x(carried) + 6, y + 14, `${k}/${carried} · r ${fx(r, 2)}${dag ? ' †' : ''}`, { 'font-size': 11 }));
    });
  }
  draw();
}

// ---------- E10: nested ladder (real) ----------
const RUNG_LAB = ['3-mer', '5-mer', '7-mer', '9-mer', '11-mer', 'Sparse single + pair model'];
const LAD_COH = ['SBS2', 'SBS7a', 'SBS17b'];
const LAD_KIND = { SBS2: 'APOBEC', SBS7a: 'ultraviolet light', SBS17b: 'unknown cause' };
function ladTag(tag, L, c) { const rows = L.cohorts[c]; tag.textContent = `${c} (${LAD_KIND[c]}) · ${fi(rows[0].eff_n)} audited windows (90:10 split)`; }
function e10A(panel, L) {
  const tag = tagRow(panel, {});
  let ci = 0, step = 5, trueScale = false;
  const fig = box(1000, 560), holder = E('div'), wrap = scroller(fig, 'wide-wrap');
  panel.append(seg(LAD_COH, (i) => { ci = i; draw(); }, 0, 'cohort').el, check('show model size on a true scale', (v) => { trueScale = v; draw(); }).el, holder);
  K.stepper(holder, RUNG_LAB.map((r, i) => ({ title: 'Climb: ' + r, text: i < 5 ? `The table can use positions ${P(-(i + 1))} to ${P(i + 1)} (shaded).` : 'A small model with a term for every single position and for selected pairs across the whole window.', enter: (s) => { if (!s.contains(wrap)) s.append(wrap); step = i; draw(); } })), { initial: 5 });
  cap(panel, 'Each row is one model. The shaded block is the sequence a table of that width can use. Orange arcs are pairs where the model\'s errors still depend on sequence (the three strongest are drawn; badges give the full counts). For SBS2 the pair (−4,+2) stays until the table is wide enough to contain it. For SBS17b the leftover pairs sit at −9 to −7 and +5, +6, outside even the 11-mer. The top row is a small model with terms across the whole window: it predicts best and leaves no more hits than its own fitting noise would. Arcs are statistical associations, not physical contacts.');
  function draw() {
    const c = LAD_COH[ci], rows = L.cohorts[c];
    ladTag(tag, L, c);
    clear(fig);
    const RH = 86, base = 540, gx = lin(0, 0.12, 600, 790);
    fig.append(T(600, 14, 'gain over 3-mer (nats per window)', { 'font-size': 10, class: 'muted-t' }));
    fig.append(T(830, 14, trueScale ? 'model size (area to scale)' : 'model size (side ∝ log10)', { 'font-size': 10, class: 'muted-t' }));
    const union = [];
    rows.slice(0, 5).forEach((r) => r.hits_o2.slice(0, 3).forEach(([a, b]) => { if (!union.some((u) => u[0] === a && u[1] === b)) union.push([a, b]); }));
    rows.forEach((r, i) => {
      if (i > step) return;
      const y = base - (i + 1) * RH, yR = y + 62;
      fig.append(T(20, y + 14, RUNG_LAB[i], { 'font-size': 12, 'font-weight': 600 }));
      const xOf = lin(-15, 15, 30, 550), tk = 520 / 30;
      if (i < 5) fig.append(S('rect', { x: xOf(-(i + 1)) - tk / 2, y: yR - 8, width: (2 * i + 3) * tk, height: 16, fill: 'var(--accent)', 'fill-opacity': 0.35, rx: 3 }));
      ruler(fig, 30, yR, 520, { labels: i === 0, matched: false });
      if (i === 5) {
        for (let p = -15; p <= 15; p++) if (Math.abs(p) > 1) fig.append(S('circle', { cx: xOf(p), cy: yR, r: 2.5, fill: 'var(--accent)' }));
        union.forEach(([a, b]) => arc(fig, xOf, a, b, yR, { w: 1.2, color: 'var(--accent)', h0: 6, k: 0.12, op: 0.7 }));
        fig.append(T(550, y + 14, '+ more pairs (not all listed in the summary)', { 'text-anchor': 'end', 'font-size': 9.5, fill: 'var(--accent)' }));
      }
      r.hits_o2.slice(0, 3).forEach(([a, b, f]) => arc(fig, xOf, a, b, yR, { w: 2.5, color: 'var(--warn)', h0: 8, k: 0.12, title: `${pl(a, b)} residual statistic ${f}` }));
      fig.append(T(30, y + 30, `pair hits: ${r.sig_o2} of 378 · single-position hits: ${r.sig_o1} of 28`, { 'font-size': 10, fill: 'var(--warn)' }));
      const refit = L.refit_bootstrap_null && L.refit_bootstrap_null[c];
      if (i === 5 && refit) fig.append(T(30, y + 44, `within fitting noise: refit p = ${fx(refit.p_refit_o1, 2)} (single), ${fx(refit.p_refit_o2, 2)} (pairs)`, { 'font-size': 9.5, class: 'muted-t' }));
      fig.append(S('line', { x1: 600, x2: 790, y1: y + 54, y2: y + 54, stroke: 'var(--line)' }));
      fig.append(S('rect', { x: 600, y: y + 40, width: Math.max(0.5, gx(r.gain) - 600), height: 14, fill: i === 5 ? 'var(--accent)' : 'var(--accent-2)' }));
      fig.append(T(gx(r.gain) + 5, y + 52, fx(r.gain, 4), { 'font-size': 11 }));
      const side = trueScale ? Math.max(0.6, 70 * Math.sqrt(r.n_states / 1048576)) : 10 * Math.log10(r.n_states);
      fig.append(S('rect', { x: 830, y: y + 75 - side, width: side, height: side, fill: 'var(--muted)', 'fill-opacity': 0.6, stroke: 'var(--ink)', 'stroke-width': 0.8 }));
      fig.append(T(908, y + 48, fi(r.n_states) + ' numbers', { 'font-size': 10.5 }));
      fig.append(T(908, y + 64, 'weight ' + fi(r.total_weight), { 'font-size': 10, class: 'muted-t' }));
    });
  }
}
function e10B(panel, L) {
  const tag = tagRow(panel, {});
  let ci = 0, asDots = true;
  const fig = box(1000, 460), info = E('p', { class: 'ex-readout', 'aria-live': 'polite' });
  panel.append(seg(LAD_COH, (i) => { ci = i; draw(); }, 0, 'cohort').el, check('show hits as dots (off: as numbers)', (v) => { asDots = v; draw(); }, true).el, scroller(fig, 'wide-wrap'), info);
  cap(panel, 'Moving right, tables get bigger by a factor of 16 per rung. Predictive gain levels off after the 7-mer or 9-mer and can dip, because million-entry tables are starved of data. The diamond is the small model: fewer numbers than the 7-mer, more gain than the 11-mer. Under each point: single-position hits (orange) and pair hits (grey) as dots, and the total weight.');
  function draw() {
    const c = LAD_COH[ci], rows = L.cohorts[c];
    ladTag(tag, L, c);
    clear(fig);
    const x = logs(10, 2e6, 70, 960), y = lin(0, 0.12, 300, 30);
    [10, 100, 1e3, 1e4, 1e5, 1e6].forEach((v) => { fig.append(S('line', { x1: x(v), x2: x(v), y1: 30, y2: 300, stroke: 'var(--line)' })); fig.append(T(x(v), 316, fi(v), { 'text-anchor': 'middle', 'font-size': 10, class: 'muted-t' })); });
    [0, 0.04, 0.08, 0.12].forEach((v) => { fig.append(S('line', { x1: 70, x2: 960, y1: y(v), y2: y(v), stroke: 'var(--line)' })); fig.append(T(64, y(v) + 4, fx(v, 2), { 'text-anchor': 'end', 'font-size': 10, class: 'muted-t' })); });
    fig.append(T(70, 18, 'gain over the 3-mer (nats per window) against numbers in the model (log scale: each gridline ×10)', { 'font-size': 11, class: 'muted-t' }));
    fig.append(S('polyline', { points: rows.slice(0, 5).map((r) => `${x(r.n_states)},${y(r.gain)}`).join(' '), fill: 'none', stroke: 'var(--muted)', 'stroke-width': 2 }));
    rows.forEach((r, i) => {
      const px = x(r.n_states), py = y(r.gain), sp = i === 5;
      const mark = sp ? S('path', { d: `M${px},${py - 9} l9,9 l-9,9 l-9,-9z`, fill: 'var(--accent)', class: 'clickable' }) : S('circle', { cx: px, cy: py, r: 6, fill: 'var(--muted)', class: 'clickable' });
      const say = () => { info.textContent = `${RUNG_LAB[i]}: ${fi(r.n_states)} numbers, gain ${fx(r.gain, 4)}, total weight ${fi(r.total_weight)}, ${r.sig_o1} single-position hits of 28, ${r.sig_o2} pair hits of 378.`; };
      mark.addEventListener('mouseenter', say); mark.addEventListener('click', say);
      fig.append(mark);
      fig.append(T(px + (sp ? 12 : 0), py - (sp ? -4 : 12), sp ? 'sparse' : RUNG_LAB[i].replace('-mer', ''), { 'text-anchor': sp ? 'start' : 'middle', 'font-size': 11, 'font-weight': 600 }));
      // pips: table rungs in the upper lane, the sparse model in a lower lane (its x can sit on top of the 5-mer's)
      const ox = Math.min(px - 18, 920), oy = sp ? 398 : 332;
      if (asDots) {
        for (let j = 0; j < r.sig_o1; j++) fig.append(S('circle', { cx: ox + (j % 10) * 4, cy: oy + Math.floor(j / 10) * 4, r: 1.5, fill: 'var(--warn)' }));
        const off = oy + Math.ceil(r.sig_o1 / 10) * 4 + 4;
        for (let j = 0; j < r.sig_o2; j++) fig.append(S('circle', { cx: ox + (j % 10) * 4, cy: off + Math.floor(j / 10) * 4, r: 1.5, fill: 'var(--muted)' }));
        if (r.sig_o1 + r.sig_o2 === 0) fig.append(T(ox, oy + 4, 'no hits', { 'font-size': 9 }));
      } else fig.append(T(ox, oy + 8, `${r.sig_o1} single · ${r.sig_o2} pair`, { 'font-size': 9.5 }));
      fig.append(T(ox + (sp ? 46 : 0), sp ? oy + 4 : 388, 'w ' + fi(r.total_weight), { 'font-size': 9, class: 'muted-t' }));
    });
  }
  draw();
}
function e10C(panel, L) {
  const tag = tagRow(panel, {});
  let ci = 0;
  const grid = E('div', { class: 'ex-grid6' });
  panel.append(seg(LAD_COH, (i) => { ci = i; draw(); }, 0, 'cohort').el, grid);
  cap(panel, 'Every residual hit at its true position. Strip: the 28 single positions (−15 to +15 without the matched −1, 0, +1). Triangle: all 378 pairs; the cell in row b, column a is the pair (a,b). Filled cells are hits.');
  const POS = []; for (let p = -15; p <= 15; p++) if (Math.abs(p) > 1) POS.push(p);
  function draw() {
    const c = LAD_COH[ci], rows = L.cohorts[c];
    ladTag(tag, L, c);
    clear(grid);
    rows.forEach((r, i) => {
      const f = box(200, 260), cs = 6, x0 = 18, y0 = 44;
      f.append(T(100, 14, RUNG_LAB[i] === 'Sparse single + pair model' ? 'sparse model' : RUNG_LAB[i], { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 600 }));
      const h1 = new Set(r.hits_o1.map((h) => h[0]));
      POS.forEach((p, j) => f.append(S('rect', { x: x0 + j * cs, y: 24, width: cs - 1, height: cs - 1, fill: h1.has(p) ? 'var(--warn)' : 'var(--surface-2)' }, S('title', {}, P(p)))));
      const h2 = new Set(r.hits_o2.map((h) => h[0] + ',' + h[1]));
      for (let bi = 1; bi < POS.length; bi++) for (let ai = 0; ai < bi; ai++) {
        const hit = h2.has(POS[ai] + ',' + POS[bi]);
        f.append(S('rect', { x: x0 + ai * cs, y: y0 + (bi - 1) * cs, width: cs - 1, height: cs - 1, fill: hit ? 'var(--warn)' : 'var(--surface-2)' }, hit ? S('title', {}, pl(POS[ai], POS[bi])) : null));
      }
      f.append(T(x0, 222, `pairs ${r.sig_o2}/378 · singles ${r.sig_o1}/28`, { 'font-size': 9.5, fill: 'var(--warn)' }));
      f.append(T(x0, 236, `gain ${fx(r.gain, 4)} · weight ${fi(r.total_weight)}`, { 'font-size': 9.5 }));
      f.append(T(x0, 250, `${fi(r.n_states)} numbers`, { 'font-size': 9.5, class: 'muted-t' }));
      grid.append(f);
    });
  }
  draw();
}

// ---------- wiring ----------
const EXHIBITS = {
  e1: { options: [['Option A: Cut and stack', e1A], ['Option B: Neighbourhood map', e1B], ['Option C: Two piles', e1C]] },
  e2: { data: 'floor.json', options: [['Option A: Tide line', e2A], ['Option B: Same two arcs everywhere', e2B], ['Option C: Water level', e2C]] },
  e3: { shared: () => e3Model(), options: [['Option A: Fold it yourself', e3A], ['Option B: Zip', e3B], ['Option C: Chance of a stem', e3C]] },
  e4: { options: [['Option A: Six bins, two piles each', e4A], ['Option B: Staircase with error bars', e4B], ['Option C: Hairpin gallery', e4C]] },
  e5: { data: 'grids.json', options: [['Option A: The hidden rung', e5A], ['Option B: Diagonal fingerprint', e5B], ['Option C: Two pairs make a triple', e5C]] },
  e6: { data: 'grids.json', options: [['Option A: Subtract the grids', e6A], ['Option B: Two rulers and what is left', e6B], ['Option C: Four piles', e6C]] },
  e7: { data: 'grids.json', options: [['Option A: Sieve stack', e7A], ['Option B: Four bars with a floor', e7B], ['Option C: Does the pattern keep its shape?', e7C]] },
  e8: { data: 'sbs17_wave.json', options: [['Option A: Slide the wave', e8A], ['Option B: Fold the ruler', e8B], ['Option C: Count the peaks', e8C]] },
  e9: { data: 'grids.json', options: [['Option A: 275 dots and a ledger', e9A], ['Option B: Same fingerprint twice', e9B], ['Option C: Replication bars', e9C]] },
  e10: { data: 'ladder_hits.json', options: [['Option A: What each rung can see', e10A], ['Option B: Size against gain', e10B], ['Option C: Leftover dots', e10C]] },
};
async function mount(m, spec) {
  try {
    const data = spec.data ? await loadData(spec.data) : null;
    const shared = spec.shared ? spec.shared(data) : null;
    K.optionTabs(m, spec.options.map(([label, fn]) => ({ label, render: (panel) => fn(panel, data, shared) })));
  } catch (e) {
    console.error(ID, e);
    m.append(E('p', { class: 'sec-error' }, 'This step could not load its data (' + e.message + ').'));
  }
}

// Steps: every <details class="step"> starts closed; its demonstrations are built the first time it opens
// (no IntersectionObserver, so "Open all", deep links and breadcrumbs all render them).
const HASH = /^#06-apps-somatic\/([\w-]+)$/;
function wireSteps(root) {
  const steps = [...root.querySelectorAll('details.step[data-step]')];
  const built = new WeakSet();
  const build = (det) => {
    if (built.has(det)) return;
    built.add(det);
    det.querySelectorAll('[data-mount]').forEach((m) => { const spec = EXHIBITS[m.getAttribute('data-mount')]; if (spec) mount(m, spec); });
  };
  steps.forEach((d) => { d.addEventListener('toggle', () => { if (d.open) build(d); }); if (d.open) build(d); });
  root.querySelectorAll('[data-steps]').forEach((b) => b.addEventListener('click', () => {
    const open = b.getAttribute('data-steps') === 'open';
    steps.forEach((d) => { d.open = open; });
  }));
  const go = (key) => {
    const d = root.querySelector(`details.step[data-step="${key}"]`);
    if (!d) return false;
    const panel = root.closest('details');
    if (panel && !panel.open) panel.open = true;
    d.open = true;
    build(d);
    setTimeout(() => d.scrollIntoView({ block: 'start', behavior: 'instant' }), 0);
    return true;
  };
  root.querySelectorAll('a[data-goto]').forEach((a) => a.addEventListener('click', (ev) => {
    ev.preventDefault();
    const key = a.getAttribute('data-goto');
    if (go(key)) { try { history.replaceState(null, '', `#${ID}/${key}`); } catch { /* file:// or sandbox */ } }
  }));
  const fromHash = () => { const mm = HASH.exec(location.hash); if (mm) go(mm[1]); };
  addEventListener('hashchange', fromHash);
  fromHash();
}

// ---------- findings cards (data/findings.json; sources inside the file and in NOTES.md) ----------
// Arc style follows shared/hero-fig.js: ruler, dark anchor box, grey matched boxes at ±1, half-ellipse arcs.
function fRuler(g, X, y, lo, hi, letter, o = {}) {
  g.append(S('line', { x1: X(lo - 0.3), y1: y, x2: X(hi + 0.3), y2: y, stroke: 'var(--ink)', 'stroke-width': 1.1 }));
  const u = X(1) - X(0);
  for (let p = lo; p <= hi; p++) {
    if (p === 0) {
      const b = Math.max(12, Math.min(18, u * 1.1));
      g.append(S('rect', { x: X(0) - b / 2, y: y - b / 2, width: b, height: b, rx: 2.5, fill: 'var(--ink)' }),
        T(X(0), y + b * 0.3, letter, { 'text-anchor': 'middle', 'font-size': (b * 0.7).toFixed(1), 'font-weight': 700, fill: 'var(--bg)' }));
    } else if (p === 1 || p === -1) {
      const b = Math.max(6, Math.min(14, u * 0.62));
      g.append(S('rect', { x: X(p) - b / 2, y: y - b * 0.4, width: b, height: b * 0.8, rx: 1.5, fill: 'var(--surface-2)', stroke: 'var(--muted)', 'stroke-width': 0.8 }));
    } else if (o.every || p % 5 === 0) {
      g.append(S('line', { x1: X(p), y1: y - 3.5, x2: X(p), y2: y + 3.5, stroke: 'var(--ink)', 'stroke-width': 0.9 }));
    }
  }
  (o.labels || []).forEach((p) => g.append(T(X(p), y + (o.ly || 17), P(p), { 'text-anchor': 'middle', 'font-size': o.fs || 11, fill: o.lfill || 'var(--muted)', 'font-weight': o.lw || null })));
}
function fArc(g, xa, xb, y, h, up, attrs, title, onHover) {
  const p = S('path', { d: `M${xa.toFixed(1)} ${y} A ${((xb - xa) / 2).toFixed(1)} ${h.toFixed(1)} 0 0 ${up ? 1 : 0} ${xb.toFixed(1)} ${y}`,
    fill: 'none', 'stroke-linecap': 'round', class: 'hero-arc', ...attrs }, S('title', {}, title));
  if (onHover) ['pointerenter', 'focus', 'click'].forEach((ev) => p.addEventListener(ev, onHover));
  g.append(p);
  return p;
}
function fSvg(w, h, cls, label) { return S('svg', { viewBox: `0 0 ${w} ${h}`, class: 'f6-svg ' + cls, role: 'img', 'aria-label': label }); }
function fReadout(text) { return E('p', { class: 'f6-readout', 'aria-live': 'polite' }, text); }
const g2s = (g) => (g >= 1000 ? f1c(g) : fx(g, 1));

// The atlas (Fig. 4a): one row per contrast, common log-G² scale as in python/paper_figs/fig4_atlas.py.
const ATLAS_LOG = [1.45, 3.45];
const atlasFrac = (g) => Math.min(1, Math.max(0.08, (Math.log10(Math.max(g, 28)) - ATLAS_LOG[0]) / (ATLAS_LOG[1] - ATLAS_LOG[0])));
function plotAtlas(host, F) {
  const W = 1000, ROW = 78, TOP = 6, HMAX = 54, PER = 6, legY = TOP + PER * ROW + 22, H = legY + 58;
  const root = fSvg(W, H, 'f6-atlas', 'Arc maps of linked position pairs for eleven mutational processes, each compared with a baseline process, and an empty row for two clock-like processes compared directly');
  const readout = fReadout('Hover or tap an arc to see the pair and its score.');
  const hOf = (g) => ((0.14 + 0.95 * atlasFrac(g)) / 1.09) * HMAX;
  F.atlas.forEach((c, i) => {
    const col = Math.floor(i / PER), r = i % PER, x0 = col * 508, y0 = TOP + r * ROW, ctl = c.key === 'SBS1';
    const L = x0 + 172, Rx = x0 + 474, X = (o) => L + ((o + 15) * (Rx - L)) / 30, Y = y0 + ROW - 14;
    const g = S('g', {});
    if (ctl) g.append(S('rect', { x: x0, y: y0 + 4, width: 492, height: ROW - 2, rx: 6, fill: 'var(--surface-2)' }));
    g.append(T(x0 + 8, y0 + 30, ctl ? 'SBS1 vs SBS5' : c.key, { 'font-size': 15, 'font-weight': 700, fill: ctl ? 'var(--ink)' : 'var(--accent)' }));
    g.append(T(x0 + 8, y0 + 47, ctl ? 'two clock-like processes' : c.what, { 'font-size': 12, fill: 'var(--ink)' }));
    g.append(T(x0 + 8, y0 + 63, ctl ? '0 pairs: nothing differs' : `${c.n_sig} pair${c.n_sig === 1 ? '' : 's'} · against ${c.baseline}`, { 'font-size': 12, fill: 'var(--muted)' }));
    const say = (a, b, v) => () => { readout.textContent = `${c.key}${c.assay === 'WES' ? ' (exomes)' : ''} against ${c.baseline}: positions ${P(a)} and ${P(b)}, contrast G² = ${g2s(v)} (${fi(c.n_a)} mutations)`; };
    for (const [a, b, v] of c.pairs) {
      const f = atlasFrac(v);
      fArc(g, X(a), X(b), Y - 5, hOf(v), true, { stroke: 'var(--accent)', 'stroke-width': (0.7 + 2.1 * f).toFixed(2), opacity: (0.35 + 0.6 * f).toFixed(2) },
        `${c.key} ${pl(a, b)}: G² ${g2s(v)}`, say(a, b, v));
    }
    fRuler(g, X, Y, -15, 15, c.mut, { labels: r === PER - 1 ? [-15, -10, -5, 5, 10, 15] : [], ly: 18 });
    root.append(g);
  });
  // legend: shared arc-height scale and how to read the ruler
  root.append(T(8, legY + 22, 'Dark box: the mutated base (C or T). Grey boxes at −1 and +1 are matched to the controls, so not scanned.', { 'font-size': 12, fill: 'var(--muted)' }));
  root.append(T(8, legY + 40, 'Positions −15 to +15. Rows: tumours outside PCAWG; POLE from exomes, the rest from whole genomes.', { 'font-size': 12, fill: 'var(--muted)' }));
  const LX = (o) => 760 + o * 10.6;
  root.append(T(W - 4, legY + 2, 'arc height: contrast G², one scale for all rows', { 'text-anchor': 'end', 'font-size': 12, fill: 'var(--muted)' }));
  [[50, 0], [200, 7], [800, 14]].forEach(([v, c]) => {
    fArc(root, LX(c - 2), LX(c + 2), legY + 50, hOf(v), true, { stroke: 'var(--muted)', 'stroke-width': (0.7 + 2.1 * atlasFrac(v)).toFixed(2) }, `G² ${v}`);
    root.append(T(LX(c + 2) + 5, legY + 50, String(v), { 'font-size': 12, fill: 'var(--muted)' }));
  });
  host.append(E('div', { class: 'f6-scroll' }, root), readout);
}

// SBS2 against SBS13 (Fig. 3e,f): contrast arcs above, the cancelled hairpin pair below, the persistence ladder underneath.
function plotContrast(host, F) {
  const C = F.contrast, W = 480, H = 350, Y = 136, X = (o) => 240 + o * 24;
  const root = fSvg(W, H, 'f6-small', 'Pairs that differ between SBS2 and SBS13 lie downstream of the mutation; the shared hairpin pair cancels; the strongest difference survives the removal of hairpins');
  const readout = fReadout('Hover or tap an arc.');
  const max = Math.max(...C.pairs.map((p) => p[2]));
  const hOf = (g) => 16 + (104 * (Math.log10(Math.max(g, 25)) - 1.4)) / (Math.log10(max) - 1.4);
  for (const [a, b, g] of C.pairs) {
    if (Math.abs(a) > 9 || Math.abs(b) > 9) continue;
    const down = a >= 2, f = Math.pow(g / max, 0.45);
    fArc(root, X(a), X(b), Y - 6, hOf(g), true, { stroke: down ? 'var(--accent)' : 'var(--muted)', 'stroke-width': (1 + 3 * f).toFixed(2), opacity: down ? 0.9 : 0.7 },
      `${pl(a, b)}: contrast G² ${g2s(g)}`, () => { readout.textContent = `SBS2 against SBS13: positions ${P(a)} and ${P(b)}, contrast G² = ${g2s(g)}${down ? ' (downstream)' : ''}`; });
  }
  fArc(root, X(-4), X(2), Y + 6, 26, false, { stroke: 'var(--muted)', 'stroke-width': 1.6, 'stroke-dasharray': '4 3' }, `(−4,+2): contrast G² ${fx(C.m4p2_g2, 1)}`,
    () => { readout.textContent = `(−4,+2), the hairpin pair: strong in both signatures, so it cancels (contrast G² = ${fx(C.m4p2_g2, 1)})`; });
  fRuler(root, X, Y, -9, 9, 'C', { every: true, labels: [-8, -4, 2, 4, 8], ly: 50, fs: 12 });
  root.append(T(X(3) + 8, Y - 6 - hOf(max) + 12, `(+2,+3)  G² ${g2s(max)}`, { 'font-size': 13, 'font-weight': 700, fill: 'var(--accent)' }));
  root.append(T(X(-9), 18, 'SBS2 against SBS13, compared directly', { 'font-size': 12.5, 'font-weight': 700, fill: 'var(--ink)' }));
  root.append(T(X(-9), 34, `${C.pairs.length} pairs differ`, { 'font-size': 12, fill: 'var(--muted)' }));
  root.append(T(X(-1), Y + 68, `shared hairpin pair (−4,+2) cancels: G² ${fx(C.m4p2_g2, 0)}`, { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--muted)' }));
  const by = 226, bx = 186, bw = (v) => (v / 1100) * 220;
  root.append(T(0, by - 4, '(+2,+3) signal across confounder sieves', { 'font-size': 12.5, 'font-weight': 700, fill: 'var(--ink)' }));
  const labs = ['all mutations', 'strict APOBEC tumours', '… and no possible hairpin', '… and TCA sites only'];
  C.ladder.forEach((s, i) => {
    const y = by + 10 + i * 22;
    root.append(T(bx - 8, y + 12, labs[i], { 'text-anchor': 'end', 'font-size': 12, fill: 'var(--ink)' }));
    root.append(S('rect', { x: bx, y, width: bw(s.g2), height: 15, rx: 2, fill: 'var(--accent)', 'fill-opacity': i ? 0.75 : 1 }));
    root.append(T(bx + bw(s.g2) + 6, y + 12, g2s(s.g2), { 'font-size': 12, fill: 'var(--ink)' }));
  });
  root.append(T(bx - 8, by + 10 + 4 * 22 + 12, 'SBS1 vs SBS5 (control)', { 'text-anchor': 'end', 'font-size': 12, fill: 'var(--muted)' }));
  root.append(T(bx, by + 10 + 4 * 22 + 12, `${C.sbs1_vs_sbs5_nsig} pairs`, { 'font-size': 12, fill: 'var(--muted)' }));
  host.append(root, readout);
}

// SBS17 wave (Fig. 4d): three small multiples on one y scale, with the stored best-fit sinusoid (|offset| 4-75).
function plotWave(host, F) {
  const Wv = F.wave.cohorts, W = 480, STEP = 84, TOP = 14, H = TOP + 3 * STEP + 30, LIM = 0.3, HALF = 28;
  const root = fSvg(W, H, 'f6-small', 'A/T preference around SBS17b and SBS28 mutations rises and falls about every 10.3 bases out to 75 bases; the SBS3 control is flat');
  const X = (o) => 14 + ((o + 75) * 452) / 150;
  const rows = [['SBS17b', 'SBS17b', 'var(--accent)'], ['SBS28', 'SBS28', 'var(--accent)'], ['SBS3_T', 'SBS3 (control)', 'var(--muted)']];
  rows.forEach(([k, lab, col], i) => {
    const c = Wv[k], b = c.best, y0 = TOP + i * STEP + 34, Yv = (v) => y0 - (Math.max(-LIM, Math.min(LIM, v)) / LIM) * HALF;
    const fitTxt = k === 'SBS3_T' ? `no clear repeat (best fit R² ${fx(b.r2, 2)})` : `repeat ${fx(b.period_bp, 2)} bp, fit R² ${fx(b.r2, 2)}`;
    root.append(T(14, y0 - HALF - 6, lab, { 'font-size': 13, 'font-weight': 700, fill: col === 'var(--muted)' ? 'var(--ink)' : col }),
      T(14 + (k === 'SBS3_T' ? 112 : 62), y0 - HALF - 6, fitTxt, { 'font-size': 12, fill: 'var(--muted)' }));
    root.append(S('line', { x1: X(-75), x2: X(75), y1: y0, y2: y0, stroke: 'var(--line)' }));
    [c.pts.filter((p) => p[0] < 0), c.pts.filter((p) => p[0] > 0)].forEach((side) => root.append(S('polyline', { points: side.map(([x, v]) => `${X(x).toFixed(1)},${Yv(v).toFixed(1)}`).join(' '), fill: 'none', stroke: col, 'stroke-width': 1.4, 'stroke-linejoin': 'round' })));
    if (k !== 'SBS3_T') {
      const w = (2 * Math.PI) / b.period_bp, f = (x) => b.beta[0] + b.beta[1] * Math.cos(w * x) + b.beta[2] * Math.sin(w * x);
      [[-75, -4], [4, 75]].forEach(([lo, hi]) => { let d = ''; for (let x = lo; x <= hi; x += 0.5) d += (x === lo ? 'M' : 'L') + X(x).toFixed(1) + ',' + Yv(f(x)).toFixed(1); root.append(S('path', { d, fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1.1, 'stroke-dasharray': '3 3', opacity: 0.8 })); });
    }
    root.append(S('rect', { x: X(-3.5), y: y0 - 6, width: X(3.5) - X(-3.5), height: 12, rx: 2, fill: 'var(--ink)' }));
  });
  const yb = TOP + 3 * STEP + 2;
  [-75, -50, -25, 0, 25, 50, 75].forEach((p) => root.append(T(X(p), yb, p === 0 ? 'mutated T' : P(p), { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--muted)' })));
  root.append(T(W / 2, yb + 18, 'solid: A/T excess, mutated against controls · dashed: fitted wave · clipped at ±0.3', { 'text-anchor': 'middle', 'font-size': 11, fill: 'var(--muted)' }));
  host.append(root);
}

// Stem series (Fig. 3c): odds ratio against stem length, log scale, 95% intervals.
function plotStems(host, F) {
  const S5 = F.stems, W = 480, H = 270, x = (k) => 66 + k * 58, y = logs(0.8, 5, 222, 22);
  const root = fSvg(W, H, 'f6-small', 'Mutation odds rise with possible stem length for SBS2 and SBS13 and stay flat for SBS5');
  const readout = fReadout('Hover or tap a point.');
  [1, 2, 4].forEach((v) => { root.append(S('line', { x1: 50, x2: 362, y1: y(v), y2: y(v), stroke: v === 1 ? 'var(--muted)' : 'var(--line)', 'stroke-dasharray': v === 1 ? '5 4' : null })); root.append(T(44, y(v) + 4, v + '×', { 'text-anchor': 'end', 'font-size': 12, fill: 'var(--muted)' })); });
  ['none', '1', '2', '3', '4', '5+'].forEach((l, k) => root.append(T(x(k), 242, l, { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--ink)' })));
  root.append(T(x(2.5), 262, 'possible stem pairs, counted outwards from (−3,+1)', { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--muted)' }));
  root.append(T(50, 12, 'mutation odds against no stem', { 'font-size': 12, fill: 'var(--muted)' }));
  const series = [['nonPCAWG_SBS5C', 'SBS5 (control)', 'var(--muted)', 6, '5 4'], ['nonPCAWG_SBS13', 'SBS13', 'var(--accent-2)', 0, null], ['nonPCAWG_SBS2', 'SBS2', 'var(--accent)', -6, null]];
  series.forEach(([k, lab, col, dx, dash]) => {
    const rows = S5[k], pts = rows.map((r) => [x(r.L) + dx, y(r.or)]);
    root.append(S('polyline', { points: pts.map((p) => p.map((v) => v.toFixed(1)).join(',')).join(' '), fill: 'none', stroke: col, 'stroke-width': 2.2, 'stroke-dasharray': dash }));
    rows.forEach((r, i) => {
      if (r.L > 0) root.append(S('line', { x1: pts[i][0], x2: pts[i][0], y1: y(r.ci95[0]), y2: y(r.ci95[1]), stroke: col, 'stroke-width': 1.5 }));
      const say = () => { readout.textContent = `${lab}, ${r.L === 5 ? '5 or more' : r.L} stem pair${r.L === 1 ? '' : 's'}: ${fx(r.or, 2)}×${r.L ? ` (95% interval ${fx(r.ci95[0], 2)}–${fx(r.ci95[1], 2)})` : ' (reference)'}, ${fi(r.fg)} mutated windows`; };
      const c = S('circle', { cx: pts[i][0], cy: pts[i][1], r: 4.2, fill: col, class: 'clickable' }, S('title', {}, `${lab}: ${fx(r.or, 2)}×`));
      ['pointerenter', 'click'].forEach((ev) => c.addEventListener(ev, say));
      root.append(c);
    });
    const last = rows[rows.length - 1];
    root.append(T(370, y(last.or) + (k === 'nonPCAWG_SBS2' ? -2 : k === 'nonPCAWG_SBS13' ? 12 : 4), `${lab} ${fx(last.or, 2)}×`, { 'font-size': 12.5, 'font-weight': k === 'nonPCAWG_SBS5C' ? 400 : 700, fill: col }));
  });
  host.append(root, readout);
}

// Shared baseline (Fig. 1h, lower half): SBS5 against background, then SBS1 against SBS5 directly.
function plotBaseline(host, F) {
  const B = F.baseline_sbs5, W = 480, H = 222, X = (o) => 240 + o * 13.6, Y1 = 104, Y2 = 186;
  const root = fSvg(W, H, 'f6-small', 'Six weak linked pairs around clock-like SBS5 mutations, and none when SBS1 is compared directly with SBS5');
  const readout = fReadout('Hover or tap an arc.');
  const max = Math.max(...B.map((p) => p[2]));
  root.append(T(X(-15.3), 16, `SBS5 against matched background: ${B.length} pairs`, { 'font-size': 12.5, 'font-weight': 700, fill: 'var(--ink)' }));
  for (const [a, b, g] of B) {
    fArc(root, X(a), X(b), Y1 - 6, 14 + 52 * (g / max), true, { stroke: 'var(--muted)', 'stroke-width': 2.2, opacity: 0.9 }, `${pl(a, b)}: G² ${fx(g, 1)}`,
      () => { readout.textContent = `SBS5 against background: positions ${P(a)} and ${P(b)}, G² = ${fx(g, 1)}`; });
  }
  fRuler(root, X, Y1, -15, 15, 'C', {});
  root.append(T(X(-15.3), Y2 - 32, 'SBS1 against SBS5, compared directly: 0 pairs', { 'font-size': 12.5, 'font-weight': 700, fill: 'var(--ink)' }));
  fRuler(root, X, Y2, -15, 15, 'C', { labels: [-15, -10, -5, 5, 10, 15], ly: 20, fs: 12 });
  host.append(root, readout);
}
const FPLOTS = { atlas: plotAtlas, contrast: plotContrast, wave: plotWave, stems: plotStems, baseline: plotBaseline };
async function drawFindings(root) {
  const hosts = [...root.querySelectorAll('[data-fplot]')];
  if (!hosts.length) return;
  let F;
  try { F = await loadData('findings.json'); } catch (e) {
    console.error(ID, e);
    hosts.forEach((h) => h.append(E('p', { class: 'sec-error' }, 'The data for this plot could not be loaded (' + e.message + ').')));
    return;
  }
  hosts.forEach((h) => {
    try { FPLOTS[h.getAttribute('data-fplot')](h, F); } catch (e) {
      console.error(ID, e);
      h.append(E('p', { class: 'sec-error' }, 'This plot could not be drawn (' + e.message + ').'));
    }
  });
}

export function init(root, kit) {
  K = kit;
  if (!root || !kit) return;
  wireSteps(root);
  return drawFindings(root);
}
