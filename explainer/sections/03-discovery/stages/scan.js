// Section 03-discovery, stage "scan". See ../DEV.md for the contract.
import { E, ID, K, PAT, R, S, SRC_STEER, badges, box, caption, cell, check, divFill, fG, fI, fX, grid4, line, ln, offLab, pattern, range, realBadge, row, seg, source, txt } from '../core.js';

// ---------- exhibit 13: scan (real data) ----------
let SY = null; // ctx.sym, set in mount()
let scanP = null;
const loadScan = () => (scanP = scanP || K.loadJson(ID, 'data/scan.json').catch((e) => { scanP = null; throw e; }));
const SCAN_LAB = ['SBS2 (APOBEC-type)', 'SBS5 (slow background process)'], SCAN_KEY = ['SBS2', 'SBS5_C'];
function withScan(pane, build) {
  const wait = E('p', { class: 'sec-loading' }, 'Loading the scan results…');
  pane.append(wait);
  loadScan().then((D) => { wait.remove(); build(pane, D); }).catch((e) => { wait.replaceWith(E('p', { class: 'sec-error' }, 'Could not load the scan results: ' + e.message)); console.error(e); });
}
function scanFoot(key) {
  return [badges(realBadge()), source(`${SRC_STEER}SBS2.order2.tsv, SBS5_C.order2.tsv, and the matching summary.json (thresholds perm_max_o2_q95; hits p_adj ≤ 0.05). External cohort; exploratory analysis.`)];
}
function scanCounter(D, key) {
  const d = D[key], tested = d.pairs.filter((p) => !p[4]).length;
  return `${tested} pairs tested · ${d.n_hits} above the threshold (${fG(d.threshold)}) · from ${fI(d.n_events)} event windows and ${fI(d.n_background)} background windows`;
}
function scanCard(card, key, p, root) {
  if (!p) { card.replaceChildren(E('span', { class: 'd3-check' }, 'Hover or tap a cell to see its pair.')); return; }
  const [o1, o2, g, hit, ex] = p, pk = `${key} ${o1} ${o2}`;
  card.replaceChildren(E('div', {}, E('strong', {}, `Pair (${offLab(o1)}, ${offLab(o2)})`), ` · G² ${fG(g)} · ${ex ? 'not tested (fixed by matching)' : hit ? 'hit' : 'not a hit'}`));
  if (PAT[pk]) {
    const s = box(220, 170, 'Pattern for this pair'); s.append(grid4(24, 24, PAT[pk], { cw: 46, ch: 34, fill: (v) => divFill(v, 0.4), label: (v) => fX(v), fs: 9 }));
    const link = E('button', { class: 'd3-linkbtn', type: 'button', onclick: () => { const f = root.querySelector('details.d3-stage[data-stage="pattern"]'); if (f) { f.open = true; f.scrollIntoView({ block: 'start', behavior: 'smooth' }); } } }, 'see step 8, Looking inside a hit');
    card.append(s, link);
  }
}
function ex13A(pane, D, root) {
  const O30 = D.offsets, CS = 18, X0 = 58, Y0 = 62, gap = 6, idx = (o) => O30.indexOf(o);
  const cx = (j) => X0 + (j - 1) * CS + (j >= 15 ? gap : 0), cy = (i) => Y0 + i * CS + (i >= 15 ? gap : 0), lg = (g) => Math.min(1, ln(1 + g) / ln(1 + 1800));
  let ki = 0, thr = 0, reveal = Infinity, flash = null, sel = null, anim = null, cells = [], tiles = [];
  const svg = box(640, 620, 'Triangle of G² for every pair of positions; a statistical association, not a contact map'), card = E('div', { class: 'd3-card' }), cnt = E('p', { class: 'd3-readout' }), foot = E('div');
  function build() {
    const key = SCAN_KEY[ki], d = D[key];
    svg.replaceChildren(); cells = []; tiles = [];
    O30.forEach((o, j) => { const t = R(cx(j) + 1, 26, CS - 2, 16, { rx: 2, fill: 'var(--surface)', stroke: 'var(--line)' }); tiles.push(t); svg.append(t); if ([-15, -10, -5, -1, 1, 5, 10, 15].includes(o)) svg.append(txt(cx(j) + CS / 2, 20, offLab(o), { anchor: 'middle', fs: 8 })); });
    svg.append(txt(cx(15) - 3, 54, 'second position →', { anchor: 'middle', fs: 9, cls: 'd3-mut' }));
    SY.tag(svg, cx(15) + 44, 54, 'j', { fs: 11 });
    SY.tag(svg, 6, 72, 'i', { after: ' ↓', fs: 11 });
    SY.tag(svg, 70, 398, ['each cell: ', { k: 'G2', sub: ['i', 'j'] }, ' for one pair, ', { k: 'i' }, ' < ', { k: 'j' }], { fs: 11 });
    d.pairs.forEach((p, k) => {
      const i = idx(p[0]), j = idx(p[1]), x = cx(j), y = cy(i), g = S('g', { 'data-k': k, class: 'd3-hot' });
      if (p[4]) g.append(R(x, y, CS - 1, CS - 1, { fill: 'var(--surface)', stroke: 'var(--muted)', 'data-k': k }), line(x, y + CS - 1, x + CS - 1, y, { stroke: 'var(--muted)' }), line(x, y + 8, x + 8, y, { stroke: 'var(--muted)' }));
      else g.append(R(x, y, CS - 1, CS - 1, { fill: 'var(--accent)', 'fill-opacity': lg(p[2]), 'data-k': k }));
      if (p[3]) g.append(R(x + 1, y + 1, CS - 3, CS - 3, { fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2, 'data-k': k }));
      cells.push(g); svg.append(g);
    });
    d.order1.forEach(([o, g, ex]) => {
      const k = idx(o), h = (16 * ln(1 + g)) / ln(1 + 3500), x = cx(k), y = cy(k);
      svg.append(txt(x - 2, y + 12, offLab(o), { anchor: 'end', fs: 7, cls: 'd3-mut' }));
      svg.append(ex ? R(x + 4, y + 2, 10, 15, { fill: 'none', stroke: 'var(--muted)', 'stroke-dasharray': '2 2' }) : R(x + 4, y + 17 - h, 10, h, { fill: 'var(--ink)', opacity: 0.6 }, S('title', {}, `single position ${offLab(o)}: G² ${fG(g)}`)));
    });
    const LX = 70, LY = 470;
    svg.append(txt(LX, LY - 30, 'Small grey bars on the diagonal: single-position G².', { fs: 9, cls: 'd3-mut' }), SY.mark(txt(LX, LY - 8, 'G² (log scale)', { fs: 10, fw: 600 }), 'G2'));
    const ramp = S('g', {}); range(40).forEach((q) => ramp.append(R(LX + q * 5, LY, 5.2, 14, { fill: 'var(--accent)', 'fill-opacity': q / 39 }))); svg.append(SY.mark(ramp, 'G2'));
    [10, 33, 100, 1000].forEach((g) => { const x = LX + lg(g) * 200, w = g === 33; svg.append(line(x, LY - 2, x, LY + 18, { stroke: w ? 'var(--warn)' : 'var(--ink)', 'stroke-width': w ? 2 : 1 }), txt(x, w ? LY + 42 : LY + 29, w ? `threshold from shuffling ${fG(d.threshold)}` : fI(g), { anchor: w ? 'start' : 'middle', fs: 9, color: w ? 'var(--warn)' : null })); });
    svg.append(R(LX, LY + 54, 12, 12, { fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2 }), txt(LX + 18, LY + 64, 'outlined: hit', { fs: 9 }), R(LX + 100, LY + 54, 12, 12, { fill: 'none', stroke: 'var(--muted)' }), line(LX + 100, LY + 66, LX + 112, LY + 54, { stroke: 'var(--muted)' }), txt(LX + 118, LY + 64, 'fixed by matching', { fs: 9 }));
    cnt.textContent = scanCounter(D, key); foot.replaceChildren(...scanFoot(key));
    update();
  }
  function update() {
    const d = D[SCAN_KEY[ki]];
    cells.forEach((g, k) => { const p = d.pairs[k]; g.style.display = k < reveal ? '' : 'none'; g.setAttribute('opacity', p[2] < thr && !p[4] ? 0.08 : 1); });
    const on = flash || sel; tiles.forEach((t, j) => t.setAttribute('fill', on && (idx(on[0]) === j || idx(on[1]) === j) ? 'var(--accent)' : 'var(--surface)'));
  }
  const pick = (ev) => { const k = ev.target && ev.target.getAttribute && ev.target.getAttribute('data-k'); if (k == null) return; sel = D[SCAN_KEY[ki]].pairs[+k]; scanCard(card, SCAN_KEY[ki], sel, root); update(); };
  svg.addEventListener('pointerover', pick); svg.addEventListener('click', pick);
  const stop = () => { if (anim) anim.cancel(); anim = null; reveal = Infinity; flash = null; update(); };
  function runScan() {
    if (anim) anim.cancel(); const pairs = D[SCAN_KEY[ki]].pairs;
    anim = K.animate(3000, (t) => { reveal = Math.floor(t * pairs.length); flash = pairs[Math.min(reveal, pairs.length - 1)]; update(); }, () => { anim = null; reveal = Infinity; flash = null; update(); });
  }
  const sl = K.slider({ label: 'Show only pairs with G² above', min: 0, max: 100, step: 1, value: 0, format: (v) => String(v), onInput: (v) => { thr = v; update(); } });
  pane.append(seg(SCAN_LAB, (i) => { if (anim) anim.cancel(); anim = null; reveal = Infinity; flash = null; ki = i; sel = null; scanCard(card, SCAN_KEY[ki], null, root); build(); }).el,
    row(K.button('Run the scan', runScan), K.button('Skip', stop), sl.el), cnt,
    E('div', { class: 'd3-flex' }, cell(svg), cell(card, true)), foot,
    caption('Real results for all pairs of positions around two kinds of mutation (external cohort; exploratory analysis). Each cell is one stencil; darker means a larger G²; outlined cells pass the threshold. For the APOBEC-type process the strongest cells are (−4,+2) and (−3,+1), away from the diagonal: these pairs are not neighbours, and the letters between them are skipped. For the slow process a few cells near the mutated site still pass. That floor appears for nearly every process and is unexplained. A dark cell is a statistical association between two positions across many mutations. It is not a map of what touches what.'));
  scanCard(card, SCAN_KEY[ki], null, root); build();
}

function ex13B(pane, D, root) {
  const O30 = D.offsets, TW = 22, X0 = 20, RY = 290, idx = (o) => O30.indexOf(o), tx = (j) => X0 + j * TW + (j >= 15 ? TW : 0) + TW / 2;
  let ki = 0, minG = 33, hair = false, reveal = Infinity, flash = null, sel = null, anim = null;
  const svg = box(720, 360, 'Arcs joining pairs of positions; association strength, not contacts'), card = E('div', { class: 'd3-card' }), cnt = E('p', { class: 'd3-readout' }), foot = E('div');
  function draw() {
    const key = SCAN_KEY[ki], d = D[key], on = flash || sel;
    let maxRy = 40;
    d.pairs.forEach((p) => { if (!p[4] && ((p[3] && p[2] >= minG) || hair)) maxRy = Math.max(maxRy, Math.min(((tx(idx(p[1])) - tx(idx(p[0]))) / 2) * 0.9, 270)); });
    const top = Math.max(0, Math.floor(RY - maxRy - 34));
    svg.setAttribute('viewBox', `0 ${top} 720 ${360 - top}`);
    svg.replaceChildren(txt(0, top + 14, 'association strength (G²): thicker arc = larger G²', { fs: 10, cls: 'd3-mut' }),
      txt(720, top + 14, `arcs: hits only (above the threshold from shuffling, ${fG(d.threshold)})`, { fs: 10, cls: 'd3-mut', anchor: 'end' }));
    SY.tag(svg, 0, top + 29, ['each arc joins a first position ', { k: 'i' }, ' to a second ', { k: 'j' }, '; thicker = larger ', { k: 'G2', sub: ['i', 'j'] }], { fs: 10 });
    d.pairs.forEach((p, k) => {
      if (k >= reveal || p[4]) return;
      const show = p[3] && p[2] >= minG; if (!show && !hair) return;
      const x1 = tx(idx(p[0])), x2 = tx(idx(p[1])), rx = (x2 - x1) / 2, ry = Math.min(rx * 0.9, 270), dd = `M${x1},${RY} A${rx},${ry} 0 0 1 ${x2},${RY}`;
      svg.append(S('path', { d: dd, fill: 'none', stroke: show ? 'var(--accent)' : 'var(--muted)', 'stroke-width': show ? Math.max(0.6, 1 + 2.2 * ln(p[2] / 33)) : 0.5, 'stroke-opacity': show ? 0.7 : 0.15 }));
      if (show) svg.append(S('path', { d: dd, fill: 'none', stroke: 'transparent', 'stroke-width': 8, 'data-k': k, class: 'd3-hot' }));
    });
    O30.forEach((o, j) => { const hl = on && (on[0] === o || on[1] === o); svg.append(R(tx(j) - TW / 2 + 1, RY, TW - 2, 18, { rx: 2, fill: hl ? 'var(--accent)' : 'var(--surface)', stroke: 'var(--line)' }), txt(tx(j), RY + 13, offLab(o), { anchor: 'middle', fs: 8, color: hl ? 'var(--bg)' : null })); });
    const ax = X0 + 15 * TW; svg.append(R(ax + 1, RY, TW - 2, 18, { rx: 2, fill: K.baseColor('C') }), txt(ax + TW / 2, RY + 13, '0', { anchor: 'middle', fs: 9, cls: 'd3-num', fw: 700 }));
    d.order1.forEach(([o, g, ex]) => { const j = idx(o), h = (36 * ln(1 + g)) / ln(1 + 3500); svg.append(ex ? R(tx(j) - 5, RY + 22, 10, 36, { fill: 'none', stroke: 'var(--muted)', 'stroke-dasharray': '2 2' }) : R(tx(j) - 5, RY + 22, 10, h, { fill: 'var(--ink)', opacity: 0.6 }, S('title', {}, `single position ${offLab(o)}: G² ${fG(g)}`))); });
    svg.append(txt(0, RY + 40, 'single', { fs: 8, cls: 'd3-mut' }), txt(0, RY + 50, 'positions', { fs: 8, cls: 'd3-mut' }));
    const shown = d.pairs.filter((p) => p[3] && p[2] >= minG).length;
    cnt.textContent = scanCounter(D, key) + ` · arcs drawn: ${shown}`;
    foot.replaceChildren(...scanFoot(key));
  }
  const pick = (ev) => { const k = ev.target && ev.target.getAttribute && ev.target.getAttribute('data-k'); if (k == null) return; const p = D[SCAN_KEY[ki]].pairs[+k]; if (p === sel) return; sel = p; scanCard(card, SCAN_KEY[ki], sel, root); draw(); };
  svg.addEventListener('pointerover', pick); svg.addEventListener('click', pick);
  function play() {
    if (anim) anim.cancel(); const pairs = D[SCAN_KEY[ki]].pairs;
    anim = K.animate(3000, (t) => { reveal = Math.floor(t * pairs.length); flash = pairs[Math.min(reveal, pairs.length - 1)]; draw(); }, () => { anim = null; reveal = Infinity; flash = null; draw(); });
  }
  const sl = K.slider({ label: 'minimum G²', min: 33, max: 500, step: 1, value: 33, format: (v) => String(v), onInput: (v) => { minG = v; draw(); } });
  pane.append(seg(SCAN_LAB, (i) => { if (anim) anim.cancel(); anim = null; reveal = Infinity; flash = null; ki = i; sel = null; scanCard(card, SCAN_KEY[ki], null, root); draw(); }).el,
    row(K.button('Play the scan', play), K.button('Skip', () => { if (anim) anim.cancel(); anim = null; reveal = Infinity; flash = null; draw(); }), sl.el, check(' show non-hits as hairlines', (v) => { hair = v; draw(); }).el), cnt,
    E('div', { class: 'd3-flex' }, cell(E('div', { class: 'd3-scroll' }, svg)), cell(card, true)), foot,
    caption('The same results drawn over the window itself. Each arc joins two positions whose letters, taken together, mark out mutated sites better than the two positions do separately. Tall arcs are long-range. Arcs are statistical links across many mutations, not physical contacts.'));
  scanCard(card, SCAN_KEY[ki], null, root); draw();
}

function ex13C(pane, D) {
  let ki = 0, overlay = true;
  const svg = box(720, 300, 'All tested pairs sorted by G²'), out = E('p', { class: 'd3-readout' }), foot = E('div');
  const H = (g) => 260 - (ln(1 + g) / ln(1 + 1800)) * 230;
  function draw() {
    const key = SCAN_KEY[ki], d = D[key], ps = d.pairs.filter((p) => !p[4]).sort((a, b) => b[2] - a[2]), bw = 680 / ps.length;
    svg.replaceChildren(line(30, 260, 712, 260, { stroke: 'var(--ink)' }));
    [1, 10, 100, 1000].forEach((g) => svg.append(txt(26, H(g) + 3, fI(g), { anchor: 'end', fs: 8, cls: 'd3-mut' }), line(30, H(g), 712, H(g), { 'stroke-dasharray': '2 4' })));
    ps.forEach((p, k) => svg.append(R(30 + k * bw, H(p[2]), Math.max(0.6, bw - 0.3), 260 - H(p[2]), { fill: p[3] ? 'var(--accent)' : 'var(--muted)', opacity: p[3] ? 0.9 : 0.5, 'data-k': `${p[0]},${p[1]},${p[2]}` })));
    if (overlay) { const o = D[SCAN_KEY[1 - ki]].pairs.filter((p) => !p[4]).sort((a, b) => b[2] - a[2]); svg.append(S('polyline', { points: o.map((p, k) => `${30 + k * bw},${H(p[2])} ${30 + (k + 1) * bw},${H(p[2])}`).join(' '), fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1 })); }
    svg.append(line(30, H(d.threshold), 712, H(d.threshold), { stroke: 'var(--warn)', 'stroke-width': 1.5 }), txt(712, H(d.threshold) - 4, `threshold from shuffling ${fG(d.threshold)}`, { anchor: 'end', fs: 9, color: 'var(--warn)' }));
    svg.append(txt(30, 280, `${ps.length} pairs, largest G² on the left` + (overlay ? ` · black outline: ${SCAN_LAB[1 - ki]}` : ''), { fs: 9, cls: 'd3-mut' }));
    SY.tag(svg, 40, 20, ['bar height: ', { k: 'G2', sub: ['i', 'j'] }, ' of one pair (', { k: 'i' }, ' < ', { k: 'j' }, ')'], { fs: 11 });
    out.textContent = scanCounter(D, key); foot.replaceChildren(...scanFoot(key));
  }
  svg.addEventListener('pointerover', (ev) => { const k = ev.target && ev.target.getAttribute && ev.target.getAttribute('data-k'); if (!k) return; const [a, b, g] = k.split(',').map(Number); out.textContent = `Pair (${offLab(a)}, ${offLab(b)}) · G² ${fG(g)}`; });
  pane.append(seg(SCAN_LAB, (i) => { ki = i; draw(); }).el, check(' overlay the other process', (v) => { overlay = v; draw(); }, true).el, svg, out, foot,
    caption('All tested pairs sorted from the largest G² to the smallest, on a log scale (external cohort; exploratory analysis). The orange line is the threshold from shuffling; bars left of where they cross it are the hits. Most pairs sit low and a few stand far out. The two processes have similar numbers of event windows, which is the only reason they may be shown side by side.'));
  draw();
}

// ---------- the expression block (shared by the three demonstrations) ----------
function scanBlock(m, D) {
  const L = () => m.i('L'), words = (s) => m.text(s), i = () => m.i('i', 'i'), j = () => m.i('j', 'j');
  const calib = E('a', { href: '#04-calibration' }, E('em', {}, 'Significance testing and calibration'));
  const lead = E('span', {}, 'The scan runs the pair test of the earlier steps once for every pair of positions in the window and keeps one number per pair. A pair counts as a hit if its G² passes the threshold from shuffling: the level that the largest G² among all pairs reaches by chance (see ', calib, ').');
  const steps = [{ note: 'Each pair is counted once, with the first position to the left of the second (i < j). Single positions and triples are scanned the same way; the pictures here show pairs.' }];
  if (D) {
    const t = (k) => D[k].pairs.filter((p) => !p[4]).length;
    steps.push({ note: `In the real scans one pair, (−1, +1), is not tested: both of its positions are fixed by matching the background, so it cannot differ (the crossed cell in the triangle). That leaves ${t('SBS2')} of the 435 pairs. Above the threshold: ${D.SBS2.n_hits} for ${SCAN_LAB[0]} (threshold ${fG(D.SBS2.threshold)}) and ${D.SBS5_C.n_hits} for ${SCAN_LAB[1]} (threshold ${fG(D.SBS5_C.threshold)}).` });
  }
  return {
    lead,
    math: [
      m.math(m.sym('G2', { sub: ['i', 'j'] }), m.space(0.6), words('for every pair'), m.space(0.6), i(), m.o('<'), j(), m.o(','), m.space(1), i(), m.o(','), j(), m.o('∈'),
        m.set(m.n('−15'), m.o(','), m.o('…'), m.o(','), m.n('−1'), m.o(','), m.n('+1'), m.o(','), m.o('…'), m.o(','), m.n('+15'))),
      m.math(L(), m.o('='), m.n('30'), m.space(0.4), words('positions,'), m.space(1),
        m.frac(m.row(L(), m.paren(L(), m.o('−'), m.n('1'))), m.n('2')), m.o('='), m.n('435'), m.space(0.4), words('pairs,'), m.space(1),
        m.frac(m.row(L(), m.paren(L(), m.o('−'), m.n('1')), m.paren(L(), m.o('−'), m.n('2'))), m.n('6')), m.o('='), m.n('4,060'), m.space(0.4), words('triples')),
    ],
    source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL" (all pairs i < j of a scan); L is the number of positions in the window, 30 for ±15 letters',
    legend: [
      { key: 'G2', sub: ['i', 'j'], means: 'the pair test\'s G² for the pair of positions i and j', where: 'a cell\'s shade in the triangle (Demonstration 1), an arc\'s thickness (2), a bar\'s height (3).' },
      { key: 'i', where: 'the rows of the triangle (Demonstration 1); the left end of an arc (2).' },
      { key: 'j', where: 'the columns of the triangle (Demonstration 1); the right end of an arc (2).' },
    ],
    expanded: steps,
  };
}

/** Called once, the first time this stage is opened. Scan keeps its three alternative drawings as tabs. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const host = body.querySelector('.d3-mount'), root = ctx.root;
  const block = SY.formula(body.querySelector('.d3-symbols'), scanBlock(SY.m, null));
  loadScan().then((D) => block.set(scanBlock(SY.m, D))).catch(() => {});
  host.classList.add('d3-has-tabs');
  K.optionTabs(host, [
    { label: 'Option A: The triangle', render: (p) => withScan(p, (q, D) => ex13A(q, D, root)) },
    { label: 'Option B: Arcs over the window', render: (p) => withScan(p, (q, D) => ex13B(q, D, root)) },
    { label: 'Option C: Sorted skyline', render: (p) => withScan(p, (q, D) => ex13C(q, D)) },
  ]);
}
