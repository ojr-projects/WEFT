// Section 01-gaps: "The gap this fills". Built from design/01-gaps.md.
// Every toy figure is computed from data generated with kit.rng; every real number comes from data/real.json.

const ID = '01-gaps';
const BL = ['A', 'C', 'G', 'T'];
const COMP = [3, 2, 1, 0]; // A<->T, C<->G (indices into BL)
const MINUS = '−';
const pl = (p) => (p === 0 ? '0' : p < 0 ? MINUS + -p : '+' + p);
const FL12 = [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6];
const fi = (p) => (p < 0 ? p + 6 : p + 5); // flank index in a 12-flank window
const P30 = [];
for (let p = -15; p <= 15; p++) if (p) P30.push(p);
const X2_LINE = 16.92; // chi-square, 9 df, 5%
const ease = (t) => (t < 0.5 ? 2 * t * t : 1 - Math.pow(-2 * t + 2, 2) / 2);
const LABEL_POS = new Set([-15, -10, -5, -1, 1, 5, 10, 15]);

// ---------- model classes and capabilities (spec 3.1, 3.2) ----------
const CLASSES = [
  { key: 'indep', name: 'Independent-position models', desc: 'Scores each position on its own and adds the scores up.', ex: 'position weight matrices; the pmsignature class', reads: () => true },
  { key: 'kmer', name: 'Contiguous k-mer rate tables', desc: 'One rate for every possible run of k neighbouring bases around the site.', ex: '3-mer and 5-mer mutation catalogues (SBS96, SBS1536); 7-mer tables; the Baymer class (up to 9-mers)', reads: (p) => Math.abs(p) <= 4 },
  { key: 'pm2', name: '±2 bp log-linear models', desc: 'Tests single positions and their combinations, inside the two bases either side of the site.', ex: 'the mutation_motif class', reads: (p) => Math.abs(p) <= 2 },
  { key: 'vc', name: 'Variance-component models', desc: 'Says what share of the variation is due to single positions, pairs, triples and so on, in total.', ex: 'the vcregression class, on designed libraries of every 9-base variant', reads: (p) => p >= -3 && p <= 6 },
  { key: 'deep', name: 'Deep networks', desc: 'A flexible predictor trained on long stretches of sequence.', ex: 'SpliceAI; MuRaL', reads: () => true },
  { key: 'fold', name: 'Structure-first scans', desc: 'Looks for one kind of structure chosen in advance, such as a hairpin.', ex: 'hairpin scans around APOBEC sites', reads: (p) => [-5, -4, -3, 1, 2, 3].includes(p) },
  { key: 'weft', name: 'This method (WEFT)', desc: 'Tests every choice of one, two or three positions in the window, gaps allowed.', ex: '', reads: () => true },
];
const WEFT_LIMITS = 'Needs sequences lined up on a known site. Tests one, two or three positions at a time, no more. A hit is a statistical association across many sites, not a physical contact and not by itself a mechanism. It is a test, not a predictor.';
const STEMS = [[-3, 1], [-4, 2], [-5, 3]];
const REQS = [
  { key: 'reach', short: 'Reach', text: 'Looks further than five bases from the site' },
  { key: 'gaps', short: 'Gaps', text: 'Can link two bases that are not neighbours, without a table for everything in between' },
  { key: 'combos', short: 'Combinations', text: 'Tests combinations of positions, not only single positions' },
  { key: 'named', short: 'Names positions', text: 'Tells me which positions are involved' },
  { key: 'calibrated', short: 'One false-alarm rate', text: 'Gives one false-alarm rate across every test it ran' },
  { key: 'nohyp', short: 'No hypothesis needed', text: 'Does not need to be told what structure to look for' },
  { key: 'audit', short: 'Audits other models', text: "Can be pointed at another model's predictions to find what that model misses" },
];
const CAP = {
  indep: ['yes', 'no', 'no', 'yes', 'partly', 'yes', 'no'],
  kmer: ['no', 'no', 'partly', 'no', 'no', 'yes', 'no'],
  pm2: ['no', 'partly', 'yes', 'yes', 'partly', 'yes', 'no'],
  vc: ['no', 'yes', 'yes', 'no', 'no', 'yes', 'no'],
  deep: ['yes', 'yes', 'partly', 'no', 'no', 'yes', 'no'],
  fold: ['yes', 'yes', 'yes', 'yes', 'partly', 'no', 'no'],
  weft: ['yes', 'yes', 'yes', 'yes', 'yes', 'yes', 'yes'],
};
const NOAUD = 'Not built to examine another model.';
const REASON = {
  indep: { reach: 'Can cover the whole window.', gaps: 'Has one term per position and no term for any pair.', combos: 'Has one term per position and no term for any pair.', named: 'Reports a preference at each position.', calibrated: 'A test per position is possible; there is no pair test to calibrate.', audit: NOAUD },
  kmer: { reach: 'Published tables stop at 7 to 9 bases (three or four either side); longer tables run out of data (exhibit 3).', gaps: 'Must include every base between two positions.', combos: 'Combinations are inside the table but mixed with single-position effects; the table does not separate them.', named: 'Gives a rate per k-mer, not a list of positions that matter together.', calibrated: 'It is a rate estimate, not a set of tests.', audit: NOAUD },
  pm2: { reach: 'Limited to two bases either side, because it fits one joint table for the whole window.', gaps: 'Only gaps that fit inside ±2, such as (−2,+1).', combos: 'Yes, up to four positions together.', named: 'Yes.', calibrated: 'A p-value per test from a chi-square-type formula; no single bar across all tests.', audit: NOAUD },
  vc: { reach: 'Works on a designed library of every variant of a short site.', gaps: 'Yes, within that short site.', combos: 'Yes, all orders.', named: 'Reports the total share due to pairs, triples and so on, not which positions.', calibrated: 'It estimates shares; it does not test named combinations.', audit: NOAUD },
  deep: { reach: 'The input is thousands of bases; any pattern in it can in principle be used.', gaps: 'The input is thousands of bases; any pattern in it can in principle be used.', combos: 'It may use combinations internally. It does not list them.', named: 'The prediction is a number per site. Separate explanation tools describe what a network learned, usually one site at a time.', calibrated: 'No list of tested combinations, so no false-alarm rate for one.', audit: 'A network cannot report what it failed to learn, and explanation tools describe what it did learn.' },
  fold: { nohyp: 'The structure (for example a hairpin) is chosen before looking.', calibrated: 'Tests are on the structures it predicted; other combinations are never tested.', audit: NOAUD },
  weft: { reach: 'Windows up to 64 bases.', gaps: 'Any two or three positions; distance does not change the table size.', combos: 'Singles, pairs and triples. Nothing above three.', named: 'Every hit is a named set of positions.', calibrated: 'By shuffling; see Significance testing and calibration.', nohyp: 'Every choice of positions is tested.', audit: "See exhibit 5 and Auditing any model's blind spots." },
};
const reasonOf = (k, rk) => (REASON[k] && REASON[k][rk]) || '';
const SOURCE_NOTE = "Source: the project's own literature review (docs/THEORY_AND_PLAN.md, section 1). The table describes classes of model by their structure. The published tools were not run for this site, and the comparisons in exhibit 6 use in-house models of the same structure.";

function verdict(key, probe) {
  const m = probe.length;
  if (!m) return null;
  let far = probe[0];
  for (const p of probe) if (Math.abs(p) > Math.abs(far)) far = p;
  const r = Math.abs(far);
  const out = `Outside its window (needs position ${pl(far)}).`;
  switch (key) {
    case 'indep': return m === 1 ? ['yes', 'Sees it.'] : ['no', 'Sees each position alone, not the combination.'];
    case 'pm2': return r <= 2 ? ['yes', 'Sees it and names it.'] : ['no', out];
    case 'kmer': return r <= 4 ? ['partly', 'Inside its table, mixed with everything else in the block.'] : ['no', out];
    case 'vc': return ['partly', 'Reports the total share due to singles / pairs / triples, not this one. Needs a designed library.'];
    case 'deep': return ['partly', 'May use it. Does not report it.'];
    case 'fold': {
      const s = probe.slice().sort((a, b) => a - b);
      const stem = m === 2 && STEMS.some(([a, b]) => a === s[0] && b === s[1]);
      return stem ? ['partly', 'Only if told to look for this structure.'] : ['no', 'Not what it was told to look for.'];
    }
    case 'weft': return m <= 3 && r <= 15 ? ['yes', 'Tests it by name.'] : ['no', 'More than three positions.'];
    default: return null;
  }
}

// ---------- toy generators ----------
function genT1(kit, seed, nEv, nBg, q, rule) {
  const r = kit.rng(seed);
  const W = [];
  const mk = (y) => { const b = new Uint8Array(12); for (let i = 0; i < 12; i++) b[i] = r.int(4); return { y, b }; };
  for (let i = 0; i < nEv; i++) {
    const w = mk(1);
    if (r() < q) w.b[fi(1)] = COMP[w.b[fi(-3)]];
    if (rule) { const u = r(); w.b[fi(-1)] = u < 0.55 ? 3 : u < 0.7 ? 0 : u < 0.85 ? 1 : 2; }
    W.push(w);
  }
  for (let i = 0; i < nBg; i++) W.push(mk(0));
  return W;
}
function posCounts(W) {
  const c = FL12.map(() => [0, 0, 0, 0]);
  for (const w of W) for (let i = 0; i < 12; i++) c[i][w.b[i]]++;
  return c;
}
function pairChi(W, p1, p2) {
  const n = new Array(16).fill(0), i1 = fi(p1), i2 = fi(p2);
  for (const w of W) n[w.b[i1] * 4 + w.b[i2]]++;
  const N = W.length, row = [0, 0, 0, 0], col = [0, 0, 0, 0];
  for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) { row[a] += n[a * 4 + b]; col[b] += n[a * 4 + b]; }
  const exp = new Array(16);
  let X = 0;
  for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) {
    const e = N ? (row[a] * col[b]) / N : 0;
    exp[a * 4 + b] = e;
    if (e > 0) X += ((n[a * 4 + b] - e) ** 2) / e;
  }
  return { n, exp, X };
}
function allPairs12() {
  const out = [];
  for (let i = 0; i < 12; i++) for (let j = i + 1; j < 12; j++) out.push([FL12[i], FL12[j]]);
  return out;
}
function genT2(kit) {
  const r = kit.rng(101), N = 2000;
  const B = new Uint8Array(N * 31), U = new Float32Array(N), V = new Float32Array(N);
  for (let i = 0; i < N; i++) {
    for (let s = 0; s < 31; s++) {
      if (s === 15) { B[i * 31 + s] = 1; continue; }
      const x = r();
      B[i * 31 + s] = x < 0.3 ? 0 : x < 0.5 ? 1 : x < 0.7 ? 2 : 3;
    }
    U[i] = 0.08 + 0.84 * r();
    V[i] = 0.08 + 0.84 * r();
  }
  return { N, B, U, V, base: (i, p) => B[i * 31 + p + 15] };
}

// ---------- entry ----------
export async function init(root, kit) {
  if (!root || !kit) return;
  const E = kit.el, S = kit.svg;
  const tok = (n, fb = '#888888') => { try { return getComputedStyle(root).getPropertyValue(n).trim() || fb; } catch (e) { return fb; } };
  const hooks = new Set();
  const fire = () => requestAnimationFrame(() => hooks.forEach((f) => { try { f(); } catch (e) { console.error(e); } }));
  try { new MutationObserver(fire).observe(document.documentElement, { attributes: true, attributeFilter: ['data-theme'] }); } catch (e) { /* ignore */ }
  try { const mq = window.matchMedia('(prefers-color-scheme: dark)'); if (mq.addEventListener) mq.addEventListener('change', fire); } catch (e) { /* ignore */ }
  const C = { kit, E, S, tok, onTheme: (f) => hooks.add(f), real: null };
  try { C.real = await kit.loadJson(ID, 'data/real.json'); } catch (e) { console.error(ID, e); }
  const builders = { 1: ex1, 2: ex2, 3: ex3, '3b': ex3b, 4: ex4, 5: ex5, 6: ex6 };
  root.querySelectorAll('.g-ex[data-ex]').forEach((m) => {
    const f = builders[m.dataset.ex];
    if (!f) return;
    kit.onVisible(m, () => {
      try { f(m, C); } catch (e) { console.error(e); m.append(E('p', { class: 'sec-error' }, 'This exhibit failed to draw: ' + e.message)); }
    });
  });
}

// ---------- small helpers ----------
function box(C, w, h, cls) { return C.S('svg', { viewBox: `0 0 ${w} ${h}`, class: cls || '', role: 'img' }); }
function txt(C, x, y, s, a = {}) {
  const { fill, ...rest } = a;
  return C.S('text', { x, y, 'font-size': 11, ...rest, style: { fill: fill || 'var(--ink)' } }, s);
}
const cap = (C, t) => C.E('p', { class: 'kit-caption' }, t);
const head = (C, ...xs) => C.E('div', { class: 'kit-row g-head' }, ...xs);
function glyph(C, st, size = 14) {
  const col = st === 'yes' ? 'var(--good)' : st === 'partly' ? 'var(--warn)' : 'var(--bad)';
  const r = size / 2 - 1.5, c = size / 2;
  const g = C.S('svg', { viewBox: `0 0 ${size} ${size}`, width: size, height: size, class: 'g-glyph', 'aria-hidden': 'true' });
  g.append(C.S('circle', { cx: c, cy: c, r, style: { fill: st === 'yes' ? col : 'none', stroke: col, strokeWidth: 1.6 } }));
  if (st === 'partly') g.append(C.S('path', { d: `M${c},${c - r} A${r},${r} 0 0 0 ${c},${c + r} Z`, style: { fill: col } }));
  return g;
}
function verdictEl(C, v) {
  if (!v) return C.E('span', { class: 'g-muted' }, 'Choose a pattern.');
  return C.E('span', { class: 'g-verdict g-v-' + v[0] }, glyph(C, v[0]), C.E('b', {}, ' ' + v[0] + ': '), v[1]);
}
function setPressed(btn, on) { if (btn) btn.setAttribute('aria-pressed', on ? 'true' : 'false'); }
function arcPath(x1, x2, y, hMax) {
  const h = Math.min(hMax, 6 + Math.abs(x2 - x1) * 0.35);
  return `M${x1},${y} C${x1},${y - h * 1.33} ${x2},${y - h * 1.33} ${x2},${y}`;
}
function sizeCanvas(cv, w, h) {
  const d = Math.max(1, Math.min(3, window.devicePixelRatio || 1));
  cv.width = Math.round(w * d); cv.height = Math.round(h * d);
  const g = cv.getContext('2d');
  if (g) g.setTransform(d, 0, 0, d, 0, 0);
  return g;
}
function needReal(C, m) {
  if (C.real) return true;
  m.append(C.E('p', { class: 'sec-error' }, 'The real numbers (data/real.json) could not be loaded, so this figure is not drawn.'));
  return false;
}

// 13-cell ruler (-6..+6) with stacked base bars; used by exhibits 1A, 1C.
function ruler13(C, { onPick } = {}) {
  const { S, kit } = C;
  const cw = 34, x0 = 4, yc = 40, by0 = 84, bh = 60;
  const svg = box(C, 13 * cw + 8, 172, 'g-r13');
  const arcG = S('g'), cellG = S('g'), barG = S('g');
  svg.append(arcG, cellG, barG);
  const cx = (p) => x0 + (p + 6) * cw + cw / 2;
  const cells = new Map();
  for (let p = -6; p <= 6; p++) {
    const x = x0 + (p + 6) * cw;
    if (p === 0) {
      cellG.append(S('rect', { x: x + 1, y: yc, width: cw - 2, height: cw - 2, rx: 3, style: { fill: kit.baseColor('C') } }),
        txt(C, x + cw / 2, yc + 21, 'C', { 'text-anchor': 'middle', 'font-weight': 700, 'font-size': 14, fill: 'var(--bg)' }));
      continue;
    }
    const r = S('rect', { x: x + 1, y: yc, width: cw - 2, height: cw - 2, rx: 3, class: 'g-cell', tabindex: 0, role: 'button', 'aria-label': 'position ' + pl(p) });
    if (onPick) {
      r.addEventListener('click', () => onPick(p));
      r.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onPick(p); } });
    }
    cells.set(p, r);
    cellG.append(r, txt(C, x + cw / 2, yc + 21, pl(p), { 'text-anchor': 'middle', 'pointer-events': 'none' }));
  }
  function setCounts(evC, bgC, nE, nB) {
    barG.textContent = '';
    FL12.forEach((p, i) => {
      const x = cx(p);
      let y1 = by0 + bh, y2 = by0 + bh;
      for (let b = 0; b < 4; b++) {
        const h1 = (evC[i][b] / nE) * bh, h2 = (bgC[i][b] / nB) * bh;
        y1 -= h1; y2 -= h2;
        barG.append(S('rect', { x: x - 11, y: y1, width: 13, height: h1, style: { fill: kit.baseColor(BL[b]) } }));
        barG.append(S('rect', { x: x + 4, y: y2, width: 7, height: h2, style: { fill: kit.baseColor(BL[b]), opacity: 0.5 } }));
      }
    });
    barG.append(S('line', { x1: x0, x2: x0 + 13 * cw, y1: by0 + bh * 0.75, y2: by0 + bh * 0.75, style: { stroke: 'var(--ink)', strokeDasharray: '3 3', strokeWidth: 0.8 } }));
    barG.append(txt(C, x0, by0 + bh + 14, 'wide bar: events; thin bar: background; dashed line: 25%', { fill: 'var(--muted)', 'font-size': 10 }));
    barG.append(txt(C, x0, by0 + bh + 26, 'stacked from the bottom: A, C, G, T', { fill: 'var(--muted)', 'font-size': 10 }));
  }
  function setSel(sel) {
    cells.forEach((r, p) => r.classList.toggle('is-sel', sel.includes(p)));
    if (sel.length === 2) {
      arcG.textContent = '';
      arcG.append(S('path', { d: arcPath(cx(sel[0]), cx(sel[1]), yc, 34), style: { fill: 'none', stroke: 'var(--accent)', strokeWidth: 2.5 } }));
    } else if (!svg.dataset.keepArcs) arcG.textContent = '';
  }
  return { svg, setCounts, setSel, arcG, cx, yc };
}

// ======================= Exhibit 1 =======================
function ex1(m, C) {
  C.kit.optionTabs(m, [
    { label: 'Option A: Find the hidden pair', render: (p) => ex1A(p, C) },
    { label: 'Option B: Sort the stack', render: (p) => ex1B(p, C) },
    { label: 'Option C: Flat logo, one arc', render: (p) => ex1C(p, C) },
  ]);
}

function ex1A(panel, C) {
  const { kit, E, S } = C;
  let seed = 11, ev = [], bg = [], sel = [], tried = new Map(), timer = null, anim = null, swept = false;
  const ruler = ruler13(C, { onPick: pick });
  const GX = 40, GY = 10, CS = 62, SP = 4.2, PAD = 4;
  const grid = box(C, 300, 312, 'g-pairgrid');
  const cellsG = S('g'), boxG = S('g'), dotG = S('g'), labG = S('g');
  grid.append(cellsG, boxG, dotG, labG);
  for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) cellsG.append(S('rect', { x: GX + b * CS, y: GY + a * CS, width: CS, height: CS, style: { fill: 'var(--surface)', stroke: 'var(--line)' } }));
  for (let a = 0; a < 4; a++) {
    labG.append(S('rect', { x: 20, y: GY + a * CS + CS / 2 - 8, width: 16, height: 16, rx: 3, style: { fill: kit.baseColor(BL[a]) } }), txt(C, 28, GY + a * CS + CS / 2 + 4, BL[a], { 'text-anchor': 'middle', fill: 'var(--bg)', 'font-weight': 700 }));
    labG.append(S('rect', { x: GX + a * CS + CS / 2 - 8, y: GY + 4 * CS + 4, width: 16, height: 16, rx: 3, style: { fill: kit.baseColor(BL[a]) } }), txt(C, GX + a * CS + CS / 2, GY + 4 * CS + 16, BL[a], { 'text-anchor': 'middle', fill: 'var(--bg)', 'font-weight': 700 }));
  }
  const axX = txt(C, GX + 2 * CS, 306, 'base at second position', { 'text-anchor': 'middle', fill: 'var(--muted)' });
  const axY = txt(C, 10, GY + 2 * CS, 'base at first position', { 'text-anchor': 'middle', fill: 'var(--muted)', transform: `rotate(-90 10 ${GY + 2 * CS})` });
  const prompt = txt(C, GX + 2 * CS, GY + 2 * CS, 'Pick two positions on the ruler.', { 'text-anchor': 'middle', 'font-size': 14 });
  labG.append(axX, axY, prompt);
  let dots = [], cur = [];
  const cloudR = kit.rng(511);
  function cloud(n) { const out = []; for (let i = 0; i < n; i++) out.push([GX + 6 + cloudR() * (4 * CS - 12), GY + 6 + cloudR() * (4 * CS - 12)]); return out; }

  const rdPos = E('div', { class: 'g-read-big' }, 'Positions chosen: none');
  const rdX = E('div', {}, 'Mismatch score X² = –');
  const meter = box(C, 300, 46, 'g-meter');
  const mBar = S('rect', { x: 10, y: 8, width: 0, height: 14, style: { fill: 'var(--accent)' } });
  const mx = (v) => 10 + (Math.min(v, 200) / 200) * 280;
  meter.append(S('rect', { x: 10, y: 8, width: 280, height: 14, style: { fill: 'var(--surface-2)', stroke: 'var(--line)' } }), mBar,
    S('line', { x1: mx(X2_LINE), x2: mx(X2_LINE), y1: 4, y2: 26, style: { stroke: 'var(--ink)', strokeWidth: 1.5 } }),
    txt(C, mx(X2_LINE) + 3, 38, 'single-test 5% line (16.92)', { 'font-size': 10, fill: 'var(--muted)' }),
    txt(C, 290, 38, '200', { 'font-size': 10, fill: 'var(--muted)', 'text-anchor': 'end' }));
  const tally = box(C, 290, 44, 'g-tally');
  const tallyNote = E('div', { class: 'g-muted g-small' }, 'Pairs tried: 0 of 66');
  const cap2 = E('p', { class: 'kit-caption g-hidden' });
  const btnAll = kit.button('Try every pair for me', tryAll);
  const btnReset = kit.button('Reset', reset);
  const btnNew = kit.button('New sample', () => { seed += 1; stopTimer(); data(); tried.clear(); drawTally(); if (sel.length === 2) choose(sel[0], sel[1], 600); updateCap2(); });
  const seedLab = E('span', { class: 'g-muted g-small' });

  panel.append(
    head(C, kit.toyBadge(), btnAll, btnReset, btnNew, seedLab),
    E('div', { class: 'g-fig g-r13wrap' }, ruler.svg),
    E('div', { class: 'g-two' },
      E('div', { class: 'g-fig' }, grid, E('div', { class: 'g-muted g-small' }, 'dots = seen, box = expected if the two positions ignored each other')),
      E('div', { class: 'g-readout' }, rdPos, rdX, meter, E('div', { class: 'g-small' }, 'One square per pair tried; amber = above the single-test line; ringed = largest so far.'), tally, tallyNote)),
    cap(C, 'Toy data: 600 windows around an event and 600 background windows. The bars show how often each base occurs at each position. They are level everywhere: no single position tells events from background. Now pick two positions. The dots are the event windows sorted by the two bases; the outlined boxes show where they would fall if the two positions ignored each other. One pair overflows its boxes. Find it.'),
    cap2,
    E('p', { class: 'g-small g-muted' }, 'Small print: X² here is the chi-square computed within the event windows only. The real method uses a related score and also compares events with background; see The discovery engine, step by step. The pair is a statistical link across windows, not a picture of bases touching.'));

  function data() {
    const W = genT1(kit, seed, 600, 600, 0.3, false);
    ev = W.filter((w) => w.y === 1); bg = W.filter((w) => w.y === 0);
    ruler.setCounts(posCounts(ev), posCounts(bg), ev.length, bg.length);
    seedLab.textContent = 'sample ' + (seed - 10);
    if (!dots.length) {
      cur = cloud(ev.length);
      dots = cur.map(([x, y]) => { const c = S('circle', { cx: x, cy: y, r: 1.7, style: { fill: 'var(--accent)' } }); dotG.append(c); return c; });
    }
  }
  function moveDots(targets, ms) {
    if (anim) anim.cancel();
    const from = cur.map((q) => q.slice());
    anim = kit.animate(ms, (t) => {
      const k = ease(t);
      for (let i = 0; i < dots.length; i++) {
        const x = from[i][0] + (targets[i][0] - from[i][0]) * k, y = from[i][1] + (targets[i][1] - from[i][1]) * k;
        cur[i][0] = x; cur[i][1] = y;
        dots[i].setAttribute('cx', x.toFixed(1)); dots[i].setAttribute('cy', y.toFixed(1));
      }
    });
  }
  function choose(a, b, ms) {
    sel = [a, b];
    ruler.setSel(sel);
    const res = pairChi(ev, a, b);
    tried.set(a + ',' + b, res.X);
    const i1 = fi(a), i2 = fi(b), fill = new Array(16).fill(0);
    const targets = ev.map((w) => {
      const c = w.b[i1] * 4 + w.b[i2], ra = c >> 2, cb = c & 3;
      const wdt = Math.max(1, Math.ceil(Math.sqrt(res.exp[c])));
      const k = fill[c]++;
      const x = GX + cb * CS + PAD + SP / 2 + (k % wdt) * SP;
      let y = GY + ra * CS + CS - PAD - SP / 2 - Math.floor(k / wdt) * SP;
      y = Math.max(y, GY + ra * CS + 2);
      return [x, y];
    });
    boxG.textContent = '';
    for (let c = 0; c < 16; c++) {
      const e = res.exp[c], wdt = Math.max(1, Math.ceil(Math.sqrt(e))), w = wdt * SP, h = (e / wdt) * SP;
      boxG.append(S('rect', { x: GX + (c & 3) * CS + PAD, y: GY + (c >> 2) * CS + CS - PAD - h, width: w, height: h, style: { fill: 'none', stroke: 'var(--muted)', strokeWidth: 1.2 } }));
    }
    prompt.style.display = 'none';
    axX.textContent = 'base at ' + pl(b); axY.textContent = 'base at ' + pl(a);
    moveDots(targets, ms);
    rdPos.textContent = `Positions chosen: ${pl(a)} and ${pl(b)}`;
    rdX.textContent = `Mismatch score X² = ${kit.fmt(res.X, 1)}` + (res.X > X2_LINE ? ' (above the single-test line)' : ' (below the single-test line)');
    mBar.setAttribute('width', (mx(res.X) - 10).toFixed(1));
    drawTally();
    updateCap2();
  }
  function pick(p) {
    stopTimer();
    if (sel.length >= 2) sel = [p];
    else if (sel.includes(p)) sel = sel.filter((q) => q !== p);
    else sel = [...sel, p];
    if (sel.length === 2) { const [a, b] = sel.slice().sort((x, y) => x - y); choose(a, b, 600); }
    else ruler.setSel(sel);
  }
  function drawTally() {
    tally.textContent = '';
    let best = null;
    tried.forEach((v, k) => { if (!best || v > best[1]) best = [k, v]; });
    let i = 0;
    tried.forEach((v, k) => {
      const x = 2 + (i % 22) * 13, y = 2 + Math.floor(i / 22) * 13;
      const r = S('rect', { x, y, width: 11, height: 11, rx: 2, style: { fill: v > X2_LINE ? 'var(--warn)' : 'var(--muted)', stroke: best && best[0] === k ? 'var(--ink)' : 'none', strokeWidth: 2 } });
      const [a, b] = k.split(',').map(Number);
      r.append(S('title', {}, `${pl(a)} and ${pl(b)}: X² = ${kit.fmt(v, 1)}`));
      tally.append(r);
      i++;
    });
    tallyNote.textContent = `Pairs tried: ${tried.size} of 66` + (best ? `; largest so far: ${best[0].split(',').map(Number).map(pl).join(' and ')} (X² = ${kit.fmt(best[1], 1)})` : '');
  }
  function updateCap2() {
    if (!(tried.size > 20 || swept)) { cap2.classList.add('g-hidden'); return; }
    let other = 0;
    tried.forEach((v, k) => { if (k !== '-3,1' && v > X2_LINE) other++; });
    cap2.textContent = other > 0
      ? 'A few other pairs cross the single-test line by chance. With 66 questions asked, that is expected. The line has to be set for the whole set of questions; see Significance testing and calibration.'
      : 'In this sample no other pair crossed the line. Press New sample: in most samples a few do.';
    cap2.classList.remove('g-hidden');
  }
  function stopTimer() { if (timer) { clearTimeout(timer); timer = null; } }
  function tryAll() {
    stopTimer();
    const pairs = allPairs12();
    const finish = () => {
      let best = null;
      tried.forEach((v, k) => { if (!best || v > best[1]) best = [k, v]; });
      swept = true;
      if (best) { const [a, b] = best[0].split(',').map(Number); choose(a, b, 600); }
    };
    if (kit.reducedMotion()) { pairs.forEach(([a, b]) => tried.set(a + ',' + b, pairChi(ev, a, b).X)); finish(); return; }
    let i = 0;
    const step = () => {
      if (i >= pairs.length) { timer = null; finish(); return; }
      const [a, b] = pairs[i++];
      choose(a, b, 0);
      timer = setTimeout(step, 80);
    };
    step();
  }
  function reset() {
    stopTimer();
    sel = []; tried.clear(); swept = false;
    ruler.setSel(sel);
    boxG.textContent = '';
    prompt.style.display = '';
    axX.textContent = 'base at second position'; axY.textContent = 'base at first position';
    moveDots(cloud(ev.length), 400);
    rdPos.textContent = 'Positions chosen: none';
    rdX.textContent = 'Mismatch score X² = –';
    mBar.setAttribute('width', 0);
    drawTally(); updateCap2();
  }
  data();
  drawTally();
}

function ex1B(panel, C) {
  const { kit, E, S } = C;
  const W = genT1(kit, 11, 600, 600, 0.3, false);
  const ev = W.filter((w) => w.y === 1), bg = W.filter((w) => w.y === 0);
  const r2 = kit.rng(1011);
  const idx = [...Array(600).keys()];
  const showE = r2.shuffle(idx).slice(0, 120), showB = r2.shuffle(idx).slice(0, 120);
  const ROWS = 120, TH = 3.5, TW = 12, X0 = 18, Y0 = 22;
  let sortP = null, lookP = null, anims = [];
  const COLS = [-6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6];
  const colX = (j) => X0 + j * (TW + 1);
  const baseAt = (w, p) => (p === 0 ? 1 : w.b[fi(p)]);
  function mk(set, shown, title) {
    const svg = box(C, X0 + 13 * (TW + 1) + 4, Y0 + ROWS * TH + 6, 'g-stack');
    const hdr = S('g'), brG = S('g'), body = S('g');
    svg.append(hdr, brG, body);
    COLS.forEach((p, j) => {
      const t = txt(C, colX(j) + TW / 2, 14, p === 0 ? '0' : pl(p), { 'text-anchor': 'middle', 'font-size': 7.5, class: p ? 'g-click' : '' });
      if (p) t.addEventListener('click', () => setSort(p));
      hdr.append(t);
    });
    const rows = shown.map((wi, k) => {
      const w = set[wi];
      const g = S('g', { transform: `translate(0 ${Y0 + k * TH})` });
      const tiles = COLS.map((p, j) => { const r = S('rect', { x: colX(j), y: 0, width: TW, height: TH - 0.4, style: { fill: kit.baseColor(BL[baseAt(w, p)]) } }); g.append(r); return r; });
      body.append(g);
      return { w, g, tiles, y: Y0 + k * TH };
    });
    const note = E('div', { class: 'g-small' });
    return { svg, rows, brG, note, set, title };
  }
  const mats = [mk(ev, showE, 'Event windows'), mk(bg, showB, 'Background windows')];
  const sortRow = E('div', { class: 'kit-row' }, E('label', {}, 'Sort rows by position:'));
  const lookRow = E('div', { class: 'kit-row' }, E('label', {}, 'Look at position:'));
  const sortBtns = new Map(), lookBtns = new Map();
  FL12.forEach((p) => {
    const b1 = kit.button(pl(p), () => setSort(p)); sortBtns.set(p, b1); sortRow.append(b1);
    const b2 = kit.button(pl(p), () => setLook(p)); lookBtns.set(p, b2); lookRow.append(b2);
  });
  const bAll = kit.button('all columns', () => setLook(null)); lookRow.append(bAll);
  const bReset = kit.button('Reset', () => { setLook(null); setSort(null); });
  panel.append(head(C, kit.toyBadge(), bReset), sortRow, lookRow,
    E('div', { class: 'g-two g-two-even' },
      ...mats.map((mt) => E('div', { class: 'g-fig' }, E('strong', {}, mt.title + ' (120 of 600 shown)'), mt.svg, mt.note))),
    cap(C, 'Each row is one window. Click a position to sort the rows by the base found there. Sort by −3 and look at +1. In the events, the colour at +1 follows the colour at −3. In the background it does not. Neither column on its own looks unusual.'),
    cap(C, 'Toy data. Tip: the column numbers above each stack can also be clicked to sort.'));
  function setSort(p) {
    sortP = p;
    sortBtns.forEach((b, q) => setPressed(b, q === p));
    anims.forEach((a) => a.cancel()); anims = [];
    mats.forEach((mt) => {
      const order = mt.rows.map((r, k) => k);
      if (p != null) order.sort((a, b) => (baseAt(mt.rows[a].w, p) - baseAt(mt.rows[b].w, p)) || a - b);
      const from = mt.rows.map((r) => r.y);
      const to = new Array(mt.rows.length);
      order.forEach((k, pos) => { to[k] = Y0 + pos * TH; });
      anims.push(kit.animate(500, (t) => {
        const e = ease(t);
        mt.rows.forEach((r, k) => { r.y = from[k] + (to[k] - from[k]) * e; r.g.setAttribute('transform', `translate(0 ${r.y.toFixed(2)})`); });
      }));
      mt.brG.textContent = '';
      if (p != null) {
        let start = 0;
        for (let b = 0; b < 4; b++) {
          const n = mt.rows.filter((r) => baseAt(r.w, p) === b).length;
          if (n) {
            mt.brG.append(S('rect', { x: 2, y: Y0 + start * TH, width: 8, height: n * TH - 1, style: { fill: kit.baseColor(BL[b]) } }));
            if (n * TH > 12) mt.brG.append(txt(C, 6, Y0 + (start + n / 2) * TH + 3, BL[b], { 'text-anchor': 'middle', 'font-size': 8, fill: 'var(--bg)', 'font-weight': 700 }));
          }
          start += n;
        }
      }
    });
    fade(); counts();
  }
  function setLook(p) { lookP = p; lookBtns.forEach((b, q) => setPressed(b, q === p)); setPressed(bAll, p == null); fade(); counts(); }
  function fade() {
    mats.forEach((mt) => mt.rows.forEach((r) => r.tiles.forEach((t, j) => {
      const p = COLS[j];
      t.style.opacity = lookP == null || p === sortP || p === lookP ? 1 : 0.15;
    })));
  }
  function counts() {
    mats.forEach((mt) => {
      if (sortP == null || lookP == null || sortP === lookP) { mt.note.textContent = 'Choose a sort position and a different look-at position to count matching rows.'; return; }
      const isC = (w) => COMP[w.b[fi(sortP)]] === w.b[fi(lookP)];
      const k = mt.rows.filter((r) => isC(r.w)).length, K = mt.set.filter(isC).length;
      mt.note.textContent = `Rows where ${pl(lookP)} is the pairing partner of ${pl(sortP)} (A–T, C–G): ${k} of 120 shown, ${K} of 600 in all. If the two positions ignored each other, about 1 row in 4 would be (30 of 120, 150 of 600).`;
    });
  }
  setLook(null);
  counts();
}

function ex1C(panel, C) {
  const { kit, E, S } = C;
  const W = genT1(kit, 11, 600, 600, 0.3, false);
  const ev = W.filter((w) => w.y === 1), bg = W.filter((w) => w.y === 0);
  const ruler = ruler13(C, {});
  ruler.svg.dataset.keepArcs = '1';
  ruler.setCounts(posCounts(ev), posCounts(bg), ev.length, bg.length);
  const res = allPairs12().map(([a, b]) => ({ a, b, ...pairChi(ev, a, b) }));
  const info = E('div', { class: 'g-readout' }, E('p', { class: 'g-muted' }, 'Point at an arc to see its 4 × 4 table.'));
  const arcs = [];
  res.forEach((q) => {
    const d = arcPath(ruler.cx(q.a), ruler.cx(q.b), ruler.yc, 36);
    const above = q.X > X2_LINE;
    const vis = S('path', { d, style: { fill: 'none', stroke: above ? 'var(--accent)' : 'var(--muted)', strokeWidth: Math.max(0.6, Math.min(8, q.X / 20)), opacity: above ? 1 : 0.15 } });
    const hit = S('path', { d, tabindex: 0, class: 'g-arc-hit', style: { fill: 'none', stroke: 'transparent', strokeWidth: 7 } });
    const show = () => showInfo(q);
    hit.addEventListener('mouseenter', show); hit.addEventListener('focus', show); hit.addEventListener('click', show);
    arcs.push(vis, hit);
  });
  const arcG = ruler.arcG;
  function mode(two) { arcG.textContent = ''; if (two) arcs.forEach((a) => arcG.append(a)); setPressed(b1, !two); setPressed(b2, two); }
  const b1 = kit.button('Positions one at a time', () => mode(false));
  const b2 = kit.button('Positions two at a time', () => mode(true));
  function showInfo(q) {
    const g = box(C, 150, 150, 'g-mini');
    const cs = 34;
    for (let c = 0; c < 16; c++) {
      const x = 12 + (c & 3) * cs, y = 4 + (c >> 2) * cs;
      g.append(S('rect', { x, y, width: cs, height: cs, style: { fill: 'var(--surface)', stroke: 'var(--line)' } }));
      const sn = Math.sqrt(q.n[c]) * 3, se = Math.sqrt(q.exp[c]) * 3;
      g.append(S('rect', { x: x + (cs - sn) / 2, y: y + (cs - sn) / 2, width: sn, height: sn, style: { fill: 'var(--accent)', opacity: 0.8 } }));
      g.append(S('rect', { x: x + (cs - se) / 2, y: y + (cs - se) / 2, width: se, height: se, style: { fill: 'none', stroke: 'var(--muted)' } }));
    }
    info.textContent = '';
    info.append(E('div', { class: 'g-read-big' }, `${pl(q.a)} and ${pl(q.b)}`), E('div', {}, `X² = ${kit.fmt(q.X, 1)}` + (q.X > X2_LINE ? ' (above the single-test line)' : '')), g,
      E('div', { class: 'g-small g-muted' }, 'Rows: base at ' + pl(q.a) + ' (A, C, G, T top to bottom). Columns: base at ' + pl(q.b) + '. Filled square: windows seen; outline: expected if the positions ignored each other.'));
  }
  mode(false);
  panel.append(head(C, kit.toyBadge(), b1, b2), E('div', { class: 'g-two' }, E('div', { class: 'g-fig' }, ruler.svg), info),
    cap(C, 'Toy data. Below: each position alone. Above: each pair of positions. Almost all of the signal in this toy data set is in one arc. Arc thickness follows the mismatch score X²; faint arcs are below the single-test 5% line.'));
}

// ======================= Exhibit 2 =======================
const CHIPS = [
  ['One position near the site', [2]], ['One position far away', [-10]], ['Two neighbours', [-2, -1]],
  ['Two with a short gap', [-3, 1]], ['Two far apart', [-8, 6]], ['Three together', [-4, -3, 2]],
];
function ex2(m, C) {
  C.kit.optionTabs(m, [
    { label: 'Option A: Footprint rows', render: (p) => ex2A(p, C) },
    { label: 'Option B: The triangle of pairs', render: (p) => ex2B(p, C) },
    { label: 'Option C: Lens cards', render: (p) => ex2C(p, C) },
  ]);
}
function probeControls(C, onChange, initial) {
  const { kit, E } = C;
  let probe = initial.slice();
  const chipBtns = CHIPS.map(([lab, ps]) => kit.button(lab, () => set(ps)));
  const row = E('div', { class: 'kit-row g-chips' }, ...chipBtns, kit.button('Clear', () => set([])));
  function set(ps) {
    probe = ps.slice().sort((a, b) => a - b);
    chipBtns.forEach((b, i) => setPressed(b, CHIPS[i][1].length === probe.length && CHIPS[i][1].every((p) => probe.includes(p))));
    onChange(probe);
  }
  function toggle(p) {
    if (probe.length >= 3) set([p]);
    else if (probe.includes(p)) set(probe.filter((q) => q !== p));
    else set([...probe, p]);
  }
  return { row, set, toggle, get probe() { return probe; } };
}
const SLOT = 16;
const sx = (p) => 4 + (p + 15) * SLOT; // left edge of a slot on a +/-15 ruler
function ruler31(C, g, y, { fillFor, onPick, labels = true, onHover } = {}) {
  const { S } = C;
  const rects = new Map();
  for (let p = -15; p <= 15; p++) {
    const x = sx(p);
    if (p === 0) { g.append(S('rect', { x: x + 1, y, width: SLOT - 2, height: SLOT - 2, rx: 2, style: { fill: 'var(--ink)' } })); continue; }
    const r = S('rect', { x: x + 1, y, width: SLOT - 2, height: SLOT - 2, rx: 2, style: fillFor ? fillFor(p) : { fill: 'var(--surface-2)', stroke: 'var(--line)' } });
    if (onPick) { r.classList.add('g-cell'); r.setAttribute('tabindex', 0); r.setAttribute('role', 'button'); r.setAttribute('aria-label', 'position ' + pl(p)); r.addEventListener('click', () => onPick(p)); r.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); onPick(p); } }); }
    if (onHover) { r.addEventListener('mouseenter', () => onHover(p)); }
    rects.set(p, r);
    g.append(r);
    if (labels && LABEL_POS.has(p)) g.append(txt(C, x + SLOT / 2, y + SLOT + 10, pl(p), { 'text-anchor': 'middle', 'font-size': 8.5, fill: 'var(--muted)' }));
  }
  if (labels) g.append(txt(C, sx(0) + SLOT / 2, y + SLOT + 10, '0', { 'text-anchor': 'middle', 'font-size': 8.5, fill: 'var(--muted)' }));
  return rects;
}

function ex2A(panel, C) {
  const { kit, E, S } = C;
  const W = 4 + 31 * SLOT + 44;
  const cardBox = E('div', { class: 'g-card-text' }, E('span', { class: 'g-muted' }, 'Point at or focus a class name to read what it is.'));
  const probeSvg = box(C, W, 34, 'g-probe');
  const probeG = S('g'); probeSvg.append(probeG);
  let probeRects;
  const ctl = probeControls(C, update, [-8, 6]);
  probeRects = ruler31(C, probeG, 4, { onPick: (p) => ctl.toggle(p) });
  const rowsHost = E('div', { class: 'g-fprows' });
  const rows = CLASSES.map((cl) => {
    const svg = box(C, W, 64, 'g-fprow');
    const base = S('g'), arcG = S('g'), mk = S('g');
    svg.append(base, arcG, mk);
    const Y = 30;
    const shade = (p) => (cl.reads(p) ? { fill: 'var(--accent-2)', fillOpacity: 0.35, stroke: 'var(--line)' } : { fill: 'var(--surface-2)', stroke: 'var(--line)' });
    const rects = ruler31(C, base, Y, { fillFor: shade, onHover: cl.key === 'weft' ? (p) => drawWeft(p) : null });
    const mid = (p) => sx(p) + SLOT / 2;
    if (cl.key === 'indep') rects.forEach((r) => { r.style.stroke = 'var(--ink)'; r.style.strokeWidth = 1; });
    if (cl.key === 'kmer') {
      base.append(S('rect', { x: sx(-4), y: Y - 2, width: sx(5) - sx(-4), height: SLOT + 2, style: { fill: 'none', stroke: 'var(--ink)', strokeWidth: 2 } }));
      base.append(S('rect', { x: sx(-5), y: Y - 5, width: sx(6) - sx(-5), height: SLOT + 8, style: { fill: 'none', stroke: 'var(--muted)', strokeDasharray: '3 3' } }));
      base.append(txt(C, sx(6) + 4, Y - 8, 'dashed: 11-mer', { 'font-size': 9, fill: 'var(--muted)' }));
    }
    if (cl.key === 'pm2') {
      base.append(S('rect', { x: sx(-2), y: Y - 2, width: sx(3) - sx(-2), height: SLOT + 2, style: { fill: 'none', stroke: 'var(--ink)', strokeWidth: 1.5 } }));
      const ps = [-2, -1, 1, 2];
      for (let i = 0; i < 4; i++) for (let j = i + 1; j < 4; j++) arcG.append(S('path', { d: arcPath(mid(ps[i]), mid(ps[j]), Y - 2, 22), style: { fill: 'none', stroke: 'var(--good)', strokeWidth: 1.4 } }));
    }
    if (cl.key === 'vc') {
      base.append(S('rect', { x: sx(-3), y: Y - 2, width: sx(7) - sx(-3), height: SLOT + 2, style: { fill: 'none', stroke: 'var(--ink)', strokeWidth: 1.5 } }));
      base.append(txt(C, sx(-3), Y - 6, 'a designed 9-base library, not a genome window', { 'font-size': 9, fill: 'var(--muted)' }));
      const bx = 4 + 31 * SLOT + 10, parts = [0.5, 0.3, 0.2];
      let yy = Y - 14;
      ['var(--accent-2)', 'var(--warn)', 'var(--accent)'].forEach((c, i) => { const h = parts[i] * 34; base.append(S('rect', { x: bx, y: yy, width: 14, height: h, style: { fill: c, opacity: 0.7 } })); yy += h; });
      base.append(txt(C, bx + 7, Y + 30, 'share by order', { 'font-size': 7, 'text-anchor': 'middle', fill: 'var(--muted)' }));
    }
    if (cl.key === 'deep') {
      base.append(S('rect', { x: 0, y: Y - 4, width: 4 + 31 * SLOT + 4, height: SLOT + 6, rx: 6, style: { fill: 'var(--muted)', opacity: 0.35 } }));
      base.append(txt(C, 2, Y - 8, '← thousands of bases', { 'font-size': 9, fill: 'var(--muted)' }));
      base.append(txt(C, 4 + 31 * SLOT, Y - 8, 'thousands of bases →', { 'font-size': 9, 'text-anchor': 'end', fill: 'var(--muted)' }));
      base.append(S('circle', { cx: 4 + 31 * SLOT + 22, cy: Y + 7, r: 10, style: { fill: 'var(--surface)', stroke: 'var(--muted)' } }), txt(C, 4 + 31 * SLOT + 22, Y + 11, '?', { 'text-anchor': 'middle', 'font-size': 12, 'font-weight': 700 }));
      base.append(txt(C, sx(-15), Y + 30, 'used inside, not reported', { 'font-size': 9, fill: 'var(--muted)' }));
    }
    if (cl.key === 'fold') {
      STEMS.forEach(([a, b]) => arcG.append(S('path', { d: arcPath(mid(a), mid(b), Y - 2, 24), style: { fill: 'none', stroke: 'var(--accent-2)', strokeWidth: 1.5, strokeDasharray: '4 3' } })));
      base.append(txt(C, sx(5), Y - 8, 'only what it was told to look for', { 'font-size': 9, fill: 'var(--muted)' }));
    }
    function drawWeft(f) {
      if (cl.key !== 'weft') return;
      arcG.textContent = '';
      P30.forEach((p) => { if (p !== f) arcG.append(S('path', { d: arcPath(mid(f), mid(p), Y - 2, 26), style: { fill: 'none', stroke: 'var(--accent)', strokeWidth: 0.7, opacity: 0.55 } })); });
    }
    const nameBtn = E('button', { type: 'button', class: 'g-fpname' }, cl.name);
    const showCard = () => {
      cardBox.textContent = '';
      cardBox.append(E('strong', {}, cl.name), E('p', {}, cl.desc), cl.ex ? E('p', { class: 'g-small g-muted' }, 'Examples: ' + cl.ex) : null, cl.key === 'weft' ? E('p', { class: 'g-small' }, 'Limits: ' + WEFT_LIMITS) : null);
    };
    nameBtn.addEventListener('mouseenter', showCard); nameBtn.addEventListener('focus', showCard); nameBtn.addEventListener('click', showCard);
    const vslot = E('div', { class: 'g-fpverdict' });
    const rowEl = E('div', { class: 'g-fprow-wrap' }, nameBtn, E('div', { class: 'g-fig' }, svg), vslot);
    rowsHost.append(rowEl);
    return { cl, mk, vslot, drawWeft, Y, mid };
  });
  let anims = [], timers = [];
  function update(probe) {
    anims.forEach((a) => a.cancel()); timers.forEach(clearTimeout); anims = []; timers = [];
    probeRects.forEach((r, p) => { const on = probe.includes(p); r.style.fill = on ? 'var(--accent)' : 'var(--surface-2)'; });
    rows.forEach((row, i) => {
      row.mk.textContent = '';
      row.vslot.textContent = '';
      if (row.cl.key === 'weft') row.drawWeft(probe.length ? probe[0] : -3);
      const ms = probe.map((p) => {
        const solid = row.cl.reads(p);
        const d = C.S('path', { d: 'M0,-5 L5,0 L0,5 L-5,0 Z', transform: `translate(${row.mid(p)} 0)`, style: { fill: solid ? 'var(--accent)' : 'var(--surface)', stroke: 'var(--accent)', strokeWidth: 1.6 } });
        row.mk.append(d);
        return [d, row.mid(p)];
      });
      const land = () => row.vslot.append(verdictEl(C, verdict(row.cl.key, probe)));
      const go = () => anims.push(kit.animate(400, (t) => { const y = 2 + (row.Y + 7 - 2) * ease(t); ms.forEach(([d, x]) => d.setAttribute('transform', `translate(${x} ${y.toFixed(1)})`)); }, land));
      if (kit.reducedMotion()) go(); else timers.push(setTimeout(go, i * 40));
    });
  }
  panel.append(
    E('div', { class: 'g-small g-muted' }, 'Probe: click a chip, or click up to three cells on the probe ruler (a fourth click starts again).'),
    ctl.row, E('div', { class: 'g-fig' }, probeSvg), rowsHost, cardBox,
    cap(C, 'Each row is one kind of model. Shaded cells are the positions it reads; the outline or arcs show how it combines them. Choose a pattern at the top and watch where it lands. A hollow marker has fallen on a position the model never reads.'),
    E('p', { class: 'g-small g-muted' }, 'In the WEFT row, point at any cell to see the pairs it can be tested with. ' + SOURCE_NOTE));
  ctl.set([-8, 6]);
}

function ex2B(panel, C) {
  const { kit, E, S } = C;
  const N = 30, CS = 12, OX = 44, OY = 54;
  const svg = box(C, OX + N * CS + 12, OY + N * CS + 30, 'g-tri');
  const defs = S('defs');
  const pat = S('pattern', { id: '01-gaps-tri-hatch', width: 5, height: 5, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' });
  pat.append(S('rect', { x: 0, y: 0, width: 2.2, height: 5, style: { fill: 'var(--warn)' } }));
  defs.append(pat); svg.append(defs);
  const baseG = S('g'), layers = {}, guideG = S('g'), hiG = S('g'), mini = S('g');
  svg.append(baseG);
  const cellXY = (i, j) => [OX + j * CS, OY + i * CS];
  for (let i = 0; i < N; i++) for (let j = 0; j <= i; j++) {
    const [x, y] = cellXY(i, j);
    const r = S('rect', { x: x + (i === j ? 1 : 0.3), y: y + (i === j ? 1 : 0.3), width: CS - (i === j ? 2 : 0.6), height: CS - (i === j ? 2 : 0.6), style: { fill: 'var(--surface-2)', stroke: 'var(--line)', strokeWidth: 0.4 } });
    r.addEventListener('mouseenter', () => hover(i, j));
    baseG.append(r);
  }
  for (let i = 0; i < N; i += 1) if (LABEL_POS.has(P30[i])) {
    baseG.append(txt(C, OX - 4, OY + i * CS + 9, pl(P30[i]), { 'text-anchor': 'end', 'font-size': 8, fill: 'var(--muted)' }));
    baseG.append(txt(C, OX + i * CS + 6, OY + N * CS + 12, pl(P30[i]), { 'text-anchor': 'middle', 'font-size': 8, fill: 'var(--muted)' }));
  }
  const inK = (p, k) => Math.abs(p) <= k;
  let stretch = false;
  const keys = ['pm2', 'kmer', 'indep', 'vc', 'deep', 'fold', 'weft'];
  keys.forEach((k) => { layers[k] = S('g', { 'pointer-events': 'none' }); svg.append(layers[k]); });
  svg.append(guideG, hiG, mini);
  [2, 4, 5].forEach((k) => {
    const a = 15 - k, b = 15 + k;
    guideG.append(S('rect', { x: OX + a * CS, y: OY + a * CS, width: (b - a) * CS, height: (b - a) * CS, 'pointer-events': 'none', style: { fill: 'none', stroke: 'var(--muted)', strokeDasharray: '2 3', strokeWidth: 0.8 } }));
  });
  function fillLayer(k) {
    const g = layers[k]; g.textContent = '';
    const add = (i, j, st) => { const [x, y] = cellXY(i, j); g.append(S('rect', { x: x + 0.5, y: y + 0.5, width: CS - 1, height: CS - 1, style: st })); };
    for (let i = 0; i < N; i++) for (let j = 0; j < i; j++) {
      const a = P30[i], b = P30[j];
      if (k === 'pm2' && inK(a, 2) && inK(b, 2)) add(i, j, { fill: 'var(--good)' });
      if (k === 'kmer' && inK(a, stretch ? 5 : 4) && inK(b, stretch ? 5 : 4)) add(i, j, { fill: 'url(#01-gaps-tri-hatch)', stroke: 'var(--warn)', strokeWidth: 0.6 });
      if (k === 'fold' && STEMS.some(([s, t]) => (s === a && t === b) || (s === b && t === a))) add(i, j, { fill: 'none', stroke: 'var(--accent-2)', strokeWidth: 1.6, strokeDasharray: '2 1.5' });
      if (k === 'weft') add(i, j, { fill: 'none', stroke: 'var(--accent)', strokeWidth: 1 });
    }
    if (k === 'indep' || k === 'weft') for (let i = 0; i < N; i++) add(i, i, k === 'indep' ? { fill: 'var(--good)' } : { fill: 'none', stroke: 'var(--accent)', strokeWidth: 1 });
    if (k === 'deep') {
      g.append(S('path', { d: `M${OX},${OY} L${OX + CS},${OY} L${OX + N * CS},${OY + (N - 1) * CS} L${OX + N * CS},${OY + N * CS} L${OX},${OY + N * CS} Z`, style: { fill: 'var(--muted)', opacity: 0.3 } }));
      g.append(txt(C, OX + 9 * CS, OY + 22 * CS, '?', { 'font-size': 40, 'text-anchor': 'middle', fill: 'var(--muted)' }));
      g.append(txt(C, OX + 9 * CS, OY + 25 * CS, 'may be used inside; none reported', { 'font-size': 10, 'text-anchor': 'middle', fill: 'var(--ink)' }));
    }
  }
  const ticks = {};
  const checks = E('div', { class: 'g-checks' });
  keys.forEach((k) => {
    const cl = CLASSES.find((c) => c.key === k);
    const cb = E('input', { type: 'checkbox' });
    cb.checked = k === 'pm2';
    cb.addEventListener('change', redraw);
    ticks[k] = cb;
    checks.append(E('label', { class: 'g-check' }, cb, ' ' + cl.name));
  });
  const stretchCb = E('input', { type: 'checkbox' });
  stretchCb.addEventListener('change', () => { stretch = stretchCb.checked; redraw(); });
  const counter = E('div', { class: 'g-counter' });
  const vcNote = E('div', { class: 'g-small g-muted' });
  function redraw() {
    keys.forEach((k) => { layers[k].textContent = ''; if (ticks[k].checked) fillLayer(k); });
    let named = 0, lumped = 0, fold = 0, any = 0;
    for (let i = 0; i < N; i++) for (let j = 0; j < i; j++) {
      const a = P30[i], b = P30[j];
      const n = ticks.pm2.checked && inK(a, 2) && inK(b, 2);
      const l = ticks.kmer.checked && inK(a, stretch ? 5 : 4) && inK(b, stretch ? 5 : 4);
      const f = ticks.fold.checked && STEMS.some(([s, t]) => (s === a && t === b) || (s === b && t === a));
      if (n) named++;
      if (l) lumped++;
      if (f) fold++;
      if (n || l) any++;
    }
    counter.textContent = '';
    counter.append(E('div', {}, `Pairs that at least one ticked table-based model can test by name: ${named} of 435`),
      E('div', {}, `Inside some lumped table: ${lumped} of 435`),
      E('div', {}, `Not reachable by any ticked table: ${435 - any} of 435`),
      ticks.fold.checked ? E('div', {}, `Tested only if chosen in advance (structure-first scan): ${fold} of 435`) : null,
      ticks.weft.checked ? E('div', {}, 'Tested by name by this method: 435 of 435, plus the 30 single positions') : null);
    vcNote.textContent = ticks.vc.checked ? 'Variance-component models: no cells on this window. They work on a designed 9-base library and report totals, not named pairs.' : '';
  }
  const ruler = box(C, 4 + 31 * SLOT + 4, 30, 'g-tri-ruler');
  const rg = S('g'); ruler.append(rg);
  const rRects = ruler31(C, rg, 2, {});
  const hoverLab = E('div', { class: 'g-small' }, 'Point at a square to see its two positions.');
  function hover(i, j) {
    const a = P30[i], b = P30[j];
    rRects.forEach((r, p) => { r.style.fill = p === a || p === b ? 'var(--accent)' : 'var(--surface-2)'; });
    hiG.textContent = '';
    const [x, y] = cellXY(i, j);
    hiG.append(S('rect', { x, y, width: CS, height: CS, 'pointer-events': 'none', style: { fill: 'none', stroke: 'var(--ink)', strokeWidth: 2 } }));
    hoverLab.textContent = i === j ? `Single position ${pl(a)}` : `Pair: ${pl(b)} and ${pl(a)} (${Math.abs(a - b)} apart)`;
  }
  svg.append(txt(C, OX, 14, 'Every square is one pair of positions; the diagonal squares are single positions.', { 'font-size': 10, fill: 'var(--muted)' }));
  svg.append(txt(C, OX, 28, 'Dashed squares: the ±2, ±4 and ±5 blocks.', { 'font-size': 10, fill: 'var(--muted)' }));
  panel.append(
    E('div', { class: 'g-two' },
      E('div', { class: 'g-fig' }, hoverLab, ruler, svg),
      E('div', {}, E('strong', {}, 'Tick a kind of model'), checks, E('label', { class: 'g-check' }, stretchCb, ' stretch the k-mer table to an 11-mer (±5)'), counter, vcNote)),
    cap(C, 'Every small square is one pair of positions in a ±15 window: 435 pairs. Tick a model to shade the pairs it can test. The corner near the site fills. The rest of the triangle stays empty until the last box is ticked.'),
    E('p', { class: 'g-small g-muted' }, 'Legend: solid green = tested by name; amber hatching = inside one lumped table; dashed teal = only if chosen in advance; fog = may be used inside, not reported; purple outline = tested by name by this method.'));
  redraw();
  // Sweep three example squares once, so the square-to-ruler link is seen.
  const ex = [[-8, 6], [-3, 1], [-2, -1]].map(([b, a]) => [P30.indexOf(a), P30.indexOf(b)]);
  kit.onVisible(svg, () => {
    if (kit.reducedMotion()) { hover(...ex[ex.length - 1]); return; }
    ex.forEach((c, k) => setTimeout(() => hover(...c), 300 + k * 900));
  });
}

function ex2C(panel, C) {
  const { kit, E, S } = C;
  const r = kit.rng(5);
  const seq = Array.from({ length: 31 }, (_, i) => (i === 15 ? 'C' : r.pick(BL))).join('');
  const slot = (p) => p + 15;
  const host = E('div', { class: 'g-lens-grid' });
  const cards = CLASSES.map((cl) => {
    const body = E('div', { class: 'g-lens-seq' });
    const foot = E('div', { class: 'g-small' });
    const card = E('div', { class: 'g-lens g-lens-' + cl.key }, E('strong', {}, cl.name), E('div', { class: 'g-small g-muted' }, cl.desc), body, foot,
      cl.key === 'weft' ? E('div', { class: 'g-small g-muted' }, 'Limits: ' + WEFT_LIMITS) : null);
    host.append(card);
    return { cl, body, foot };
  });
  function render(probe) {
    cards.forEach(({ cl, body, foot }) => {
      body.textContent = '';
      const dim = [];
      for (let p = -15; p <= 15; p++) if (p && !cl.reads(p)) dim.push(slot(p));
      const tiles = kit.seqTiles(seq, { dim, highlight: probe.map(slot) });
      const kids = [...tiles.children];
      const wrap = (a, b, cls) => { const w = E('span', { class: cls }); kids[slot(a)].before(w); for (let s = slot(a); s <= slot(b); s++) w.append(kids[s]); };
      if (cl.key === 'kmer') wrap(-4, 4, 'g-lens-block');
      if (cl.key === 'pm2') wrap(-2, 2, 'g-lens-block');
      if (cl.key === 'vc') wrap(-3, 6, 'g-lens-block');
      if (cl.key === 'indep') kids.forEach((k, i) => { if (i !== 15) k.classList.add('g-lens-own'); });
      const arcSvg = cl.key === 'weft' ? S('svg', { class: 'g-lens-arcs', 'aria-hidden': 'true' }) : null;
      body.append(E('div', { class: 'g-lens-inner' }, arcSvg, tiles));
      if (arcSvg) kids.forEach((k, i) => {
        if (i === 15) return;
        k.addEventListener('mouseenter', () => {
          const ref = tiles.getBoundingClientRect();
          const cx = (n) => { const b = n.getBoundingClientRect(); return b.left - ref.left + b.width / 2; };
          arcSvg.setAttribute('viewBox', `0 0 ${Math.max(1, ref.width)} 26`);
          arcSvg.textContent = '';
          const x0 = cx(k);
          kids.forEach((o, j) => { if (j !== i && j !== 15) arcSvg.append(S('path', { d: arcPath(x0, cx(o), 26, 24), style: { fill: 'none', stroke: 'var(--accent)', strokeWidth: 0.8, opacity: 0.6 } })); });
        });
      });
      foot.textContent = '';
      foot.append(verdictEl(C, verdict(cl.key, probe)));
    });
  }
  const ctl = probeControls(C, render, [-8, 6]);
  panel.append(head(C, kit.toyBadge()), ctl.row, host,
    cap(C, 'The same stretch of DNA, as each kind of model reads it. Dim letters are not read at all. Boxes show positions lumped into one table; separate boxes show positions read one at a time; the frosted card keeps what it uses to itself. In the WEFT card, point at a letter to see the pairs it can be tested with. Outlined letters are the chosen pattern.'));
  ctl.set([-8, 6]);
}

// ======================= Exhibit 3 =======================
function ex3(m, C) {
  C.kit.optionTabs(m, [
    { label: 'Option A: Split the square', render: (p) => ex3A(p, C) },
    { label: 'Option B: Deal the cards', render: (p) => ex3B(p, C) },
    { label: 'Option C: The branching tree', render: (p) => ex3C(p, C) },
  ]);
}
function ex3A(panel, C) {
  const { kit, E, S, tok } = C;
  const T = genT2(kit), SZ = 384, GAPS = [1, 2, 3, 6, 10, 15], DLAB = ['no context', '3-mer', '5-mer', '7-mer'];
  const counts = [0, 1, 2, 3].map((d) => {
    const mp = new Map();
    for (let i = 0; i < T.N; i++) { let k = 0; for (let h = 1; h <= d; h++) k = k * 16 + T.base(i, -h) * 4 + T.base(i, h); mp.set(k, (mp.get(k) || 0) + 1); }
    return mp;
  });
  const posAt = (i, d) => { let x = 0, y = 0, s = SZ; for (let h = 1; h <= d; h++) { s /= 4; y += T.base(i, -h) * s; x += T.base(i, h) * s; } return [x + T.U[i] * s, y + T.V[i] * s]; };
  const posGap = (i, g) => [T.base(i, g) * 96 + T.U[i] * 96, T.base(i, -g) * 96 + T.V[i] * 96];
  const keyXY = (key, d) => { let x = 0, y = 0, s = SZ; for (let h = 1; h <= d; h++) { const dg = Math.floor(key / 16 ** (d - h)) % 16; s /= 4; y += (dg >> 2) * s; x += (dg & 3) * s; } return [x, y, s]; };
  let depth = 0, gap = 1, borrow = false, curL = [], curR = [], animL = null, animR = null;
  for (let i = 0; i < T.N; i++) { curL.push(posAt(i, 0)); curR.push(posGap(i, 1)); }
  const cvL = E('canvas', { class: 'g-canvas', 'aria-label': 'dots sorted by neighbouring bases' });
  const cvR = E('canvas', { class: 'g-canvas', 'aria-label': 'dots sorted by two positions' });
  const gL = sizeCanvas(cvL, SZ, SZ), gR = sizeCanvas(cvR, SZ, SZ);
  const rdL = E('div', { class: 'g-small' }), rdR = E('div', { class: 'g-small' });
  function drawL(gridD) {
    if (!gL) return;
    const g = gL, d = gridD, surf = tok('--surface'), s2 = tok('--surface-2'), line = tok('--line'), warn = tok('--warn'), acc = tok('--accent'), acc2 = tok('--accent-2');
    g.fillStyle = surf; g.fillRect(0, 0, SZ, SZ);
    let used = 0;
    if (!borrow || d === 0) {
      const cells = 16 ** d;
      for (let k = 0; k < cells; k++) {
        const c = counts[d].get(k) || 0;
        if (c >= 5) continue;
        const [x, y, s] = keyXY(k, d);
        g.globalAlpha = c === 0 ? 1 : 0.25; g.fillStyle = c === 0 ? s2 : warn; g.fillRect(x, y, s, s);
      }
      g.globalAlpha = 1; g.strokeStyle = line;
      for (let l = 1; l <= d; l++) {
        const n = 4 ** l, st = SZ / n; g.lineWidth = l === 1 ? 1.2 : l === 2 ? 0.7 : 0.35; g.beginPath();
        for (let q = 1; q < n; q++) { g.moveTo(q * st, 0); g.lineTo(q * st, SZ); g.moveTo(0, q * st); g.lineTo(SZ, q * st); }
        g.stroke();
      }
      used = 16 ** d;
    } else {
      const merged = [];
      let kept = 0;
      g.strokeStyle = line; g.lineWidth = 0.5;
      const walk = (h, key, x, y, s) => {
        if (h === d) { kept++; g.strokeRect(x, y, s, s); return; }
        const cs = s / 4; let thin = false;
        for (let c = 0; c < 16; c++) { const ck = key * 16 + c; const n = counts[h + 1].get(ck) || 0; if (n >= 5) walk(h + 1, ck, x + (c & 3) * cs, y + (c >> 2) * cs, cs); else thin = true; }
        if (thin) merged.push([x, y, s]);
      };
      walk(0, 0, 0, 0, SZ);
      g.strokeStyle = acc2; g.lineWidth = 1.4;
      merged.forEach(([x, y, s]) => g.strokeRect(x + 0.7, y + 0.7, s - 1.4, s - 1.4));
      used = kept + merged.length;
    }
    g.fillStyle = acc;
    for (const [x, y] of curL) { g.beginPath(); g.arc(x, y, 1.3, 0, 6.2832); g.fill(); }
    return used;
  }
  function readL(used) {
    const cells = 16 ** depth, mp = counts[depth];
    let ge5 = 0; mp.forEach((v) => { if (v >= 5) ge5++; });
    const avg = T.N / cells, avgS = avg >= 100 ? kit.fmt.int(avg) : kit.fmt(avg, avg >= 10 ? 1 : 2);
    rdL.textContent = `${DLAB[depth]}: ${kit.fmt.int(cells)} cells; average ${avgS} windows per cell; ${kit.fmt.int(cells - ge5)} cells with fewer than 5; ${kit.fmt.int(cells - mp.size)} empty.` + (borrow && depth > 0 ? ` Distinct cells actually in use: ${kit.fmt.int(used)}.` : '');
  }
  function drawR() {
    if (!gR) return;
    const g = gR;
    g.fillStyle = tok('--surface'); g.fillRect(0, 0, SZ, SZ);
    const cnt = new Array(16).fill(0);
    for (let i = 0; i < T.N; i++) cnt[T.base(i, -gap) * 4 + T.base(i, gap)]++;
    for (let c = 0; c < 16; c++) if (cnt[c] < 5) { g.globalAlpha = cnt[c] ? 0.25 : 1; g.fillStyle = cnt[c] ? tok('--warn') : tok('--surface-2'); g.fillRect((c & 3) * 96, (c >> 2) * 96, 96, 96); }
    g.globalAlpha = 1; g.strokeStyle = tok('--line'); g.lineWidth = 1.2; g.beginPath();
    for (let q = 1; q < 4; q++) { g.moveTo(q * 96, 0); g.lineTo(q * 96, SZ); g.moveTo(0, q * 96); g.lineTo(SZ, q * 96); }
    g.stroke();
    g.fillStyle = tok('--accent');
    for (const [x, y] of curR) { g.beginPath(); g.arc(x, y, 1.3, 0, 6.2832); g.fill(); }
    const lo = cnt.filter((v) => v < 5).length, mn = Math.min(...cnt), mx = Math.max(...cnt);
    rdR.textContent = `Positions ${pl(-gap)} and ${pl(gap)}: 16 cells; average ${kit.fmt(T.N / 16, 1)} windows per cell (smallest ${mn}, largest ${mx}); ${lo} cells with fewer than 5; ${cnt.filter((v) => v === 0).length} empty.`;
  }
  function setDepth(d) {
    const old = depth; depth = d;
    if (animL) animL.cancel();
    const from = curL.map((q) => q.slice()), to = [];
    for (let i = 0; i < T.N; i++) to.push(posAt(i, d));
    animL = kit.animate(old === d ? 0 : 700, (t) => {
      const k = ease(t);
      for (let i = 0; i < T.N; i++) { curL[i][0] = from[i][0] + (to[i][0] - from[i][0]) * k; curL[i][1] = from[i][1] + (to[i][1] - from[i][1]) * k; }
      if (t < 1) drawL(old);
    }, () => readL(drawL(d)));
  }
  function setGap(g) {
    gap = g;
    if (animR) animR.cancel();
    const from = curR.map((q) => q.slice()), to = [];
    for (let i = 0; i < T.N; i++) to.push(posGap(i, g));
    animR = kit.animate(600, (t) => { const k = ease(t); for (let i = 0; i < T.N; i++) { curR[i][0] = from[i][0] + (to[i][0] - from[i][0]) * k; curR[i][1] = from[i][1] + (to[i][1] - from[i][1]) * k; } drawR(); });
  }
  const sD = kit.slider({ label: 'Bases either side', min: 0, max: 3, step: 1, value: 0, format: (v) => `${v} (${DLAB[v]})`, onInput: (v) => setDepth(v) });
  const sG = kit.slider({ label: 'Distance of the two positions from the site', min: 0, max: 5, step: 1, value: 0, format: (v) => '±' + GAPS[v], onInput: (v) => setGap(GAPS[v]) });
  const bCb = E('input', { type: 'checkbox' });
  const bCap = cap(C, 'Real k-mer models cope by letting a thin cell borrow the rate of the shorter k-mer it belongs to. The table is longer on paper, but in the thin cells it is the shorter model that speaks. Teal outlines mark a cell whose thin parts have been merged back into it.');
  bCap.classList.add('g-hidden');
  bCb.addEventListener('change', () => { borrow = bCb.checked; bCap.classList.toggle('g-hidden', !borrow); readL(drawL(depth)); });
  const reset = kit.button('Reset', () => { sD.set(0); sG.set(0); bCb.checked = false; borrow = false; bCap.classList.add('g-hidden'); setDepth(0); setGap(1); });
  panel.append(head(C, kit.toyBadge(), reset),
    E('div', { class: 'g-two g-two-even' },
      E('div', { class: 'g-fig' }, E('strong', {}, 'One table for all neighbours'), sD.el, E('label', { class: 'g-check' }, bCb, ' Borrow from the shorter context when a cell is too thin'), cvL, rdL,
        E('div', { class: 'g-small g-muted' }, 'Inside each cell: rows are the base at −h (A, C, G, T top to bottom), columns the base at +h. Tinted: fewer than 5 windows (a common rule of thumb); grey: empty.'),
        cap(C, 'Toy data: 2,000 windows, one dot each. Each step reads one more base on each side of the site and splits every cell into 16. After three steps there are 4,096 cells and most are empty or nearly so. Tinted cells hold fewer than five windows, too few to estimate a rate.'), bCap),
      E('div', { class: 'g-fig' }, E('strong', {}, 'One table for two positions'), sG.el, cvR, rdR,
        E('div', { class: 'g-small g-muted' }, 'Rows: base at −distance; columns: base at +distance. Bases between are not used.'),
        cap(C, 'The same 2,000 windows sorted by just two positions. Slide the positions apart. There are always 16 cells and every cell stays full.'))));
  if (C.real) panel.append(realStrip(C));
  readL(drawL(0)); drawR();
  C.onTheme(() => { readL(drawL(depth)); drawR(); });
}
function realStrip(C) {
  const { kit, E, S } = C;
  const K = C.real.kmer_cells, N = K.n_train_90;
  const items = K.contexts.map((c) => ({ lab: c.label, cells: c.cells })).concat([{ lab: 'any two positions', cells: K.pair_cells, any: true }]);
  const svg = box(C, items.length * 96, 140, 'g-strip');
  items.forEach((it, k) => {
    const x = k * 96 + 10, y = 26, avg = N / it.cells;
    svg.append(txt(C, x + 36, 14, it.lab, { 'text-anchor': 'middle', 'font-weight': 600 }));
    svg.append(S('rect', { x, y, width: 72, height: 72, style: { fill: 'var(--surface)', stroke: 'var(--line)' } }));
    if (avg > 100) {
      svg.append(S('rect', { x: x + 2, y: y + 2, width: 68, height: 68, style: { fill: 'var(--accent)' } }));
      svg.append(txt(C, x + 36, y + 41, kit.fmt.int(avg), { 'text-anchor': 'middle', 'font-weight': 700, 'font-size': 13, fill: 'var(--bg)' }));
    } else if (avg >= 1) {
      const n = Math.round(avg), cols = Math.ceil(Math.sqrt(n)), sp = 64 / cols;
      for (let i = 0; i < n; i++) svg.append(S('circle', { cx: x + 4 + sp / 2 + (i % cols) * sp, cy: y + 4 + sp / 2 + Math.floor(i / cols) * sp, r: Math.min(4, sp / 3), style: { fill: 'var(--accent)' } }));
    } else {
      const nb = Math.round(1 / avg), w = 72 / nb;
      for (let i = 0; i < nb; i++) svg.append(S('rect', { x: x + i * w + 1, y: y + 24, width: w - 2, height: w - 2, style: { fill: 'none', stroke: 'var(--muted)' } }));
      svg.append(S('circle', { cx: x + w / 2, cy: y + 24 + (w - 2) / 2, r: 2.5, style: { fill: 'var(--accent)' } }));
    }
    const sub = avg >= 1 ? `${avg >= 100 ? kit.fmt.int(avg) : kit.fmt(avg, avg < 10 ? 1 : 0)} per cell` : `about one window for every ${Math.round(1 / avg)} cells`;
    svg.append(txt(C, x + 36, y + 88, it.any ? `${kit.fmt.int(avg)}, at any distance` : sub, { 'text-anchor': 'middle', 'font-size': 9.5 }));
    svg.append(txt(C, x + 36, y + 102, kit.fmt.int(it.cells) + ' cells', { 'text-anchor': 'middle', 'font-size': 9, fill: 'var(--muted)' }));
  });
  return E('div', { class: 'g-fig g-realstrip' }, E('strong', {}, 'Real numbers: a typical cell for each table'), svg,
    cap(C, `The same arithmetic with the ${kit.fmt.int(N)} windows used to fit models for one tumour signature in this project. A 9-mer table leaves about three windows per cell on average; an 11-mer table has more cells than windows. Averages are plain division; real cells are uneven. Source: a4_summary.json, nested_skyscraper_summary.json.`));
}
function ex3B(panel, C) {
  if (!needReal(C, panel)) return;
  const { kit, E, S } = C;
  const K = C.real.kmer_cells;
  const STOPS = [1000, 5000, K.n_audit_10, 50000, K.n_train_90, 1000000, 3000000000];
  const STOPLAB = { [K.n_audit_10]: 'test set in this project', [K.n_train_90]: 'training set in this project', 3000000000: 'every base in a human genome, about 3 billion' };
  const shelvesBase = K.contexts.map((c) => ({ lab: c.label, cells: c.cells, sub: `4^${c.flanks} = ${kit.fmt.int(c.cells)} piles` })).concat([{ lab: 'two positions', cells: K.pair_cells, sub: '16 piles, any distance' }]);
  const svgHost = E('div', { class: 'g-fig' });
  const stopNote = E('div', { class: 'g-small' });
  function draw(N) {
    const shelves = shelvesBase.slice();
    if (N === 3000000000) shelves.splice(5, 0, { lab: '21-mer', cells: 4 ** 20, sub: '4^20 ≈ 1.1 × 10^12 piles' });
    const RH = 70;
    const svg = box(C, 660, shelves.length * RH + 10, 'g-shelves');
    shelves.forEach((sh, k) => {
      const y = k * RH + 8, avg = N / sh.cells, bx = 112, bw = 300;
      svg.append(txt(C, 0, y + 14, sh.lab, { 'font-weight': 600 }), txt(C, 0, y + 28, sh.sub, { 'font-size': 9, fill: 'var(--muted)' }));
      svg.append(S('rect', { x: bx, y, width: bw, height: 20, style: { fill: 'var(--accent)', opacity: 0.55 } }));
      if (sh.cells <= 256) {
        const st = bw / sh.cells;
        const p = []; for (let q = 1; q < sh.cells; q++) p.push(`M${(bx + q * st).toFixed(2)},${y}v20`);
        svg.append(S('path', { d: p.join(''), style: { stroke: 'var(--surface)', strokeWidth: sh.cells > 64 ? 0.4 : 1 } }));
      } else {
        const R = 22, cx = bx + bw / 2, cy = y + 10, st = (bw * 40) / sh.cells;
        svg.append(S('circle', { cx, cy, r: R, style: { fill: 'var(--surface)', stroke: 'var(--ink)', strokeWidth: 1.5 } }));
        if (st >= 2) {
          const p = [];
          for (let dx = -R + (st / 2); dx < R; dx += st) { const hh = Math.sqrt(R * R - dx * dx); p.push(`M${(cx + dx).toFixed(2)},${(cy - hh).toFixed(2)}V${(cy + hh).toFixed(2)}`); }
          svg.append(S('circle', { cx, cy, r: R - 1, style: { fill: 'var(--accent)', opacity: 0.55 } }), S('path', { d: p.join(''), style: { stroke: 'var(--surface)', strokeWidth: 0.6 } }));
        } else svg.append(txt(C, cx, cy + 3, 'too fine', { 'text-anchor': 'middle', 'font-size': 8 }));
        svg.append(txt(C, cx + R + 4, y + 30, '40× zoom', { 'font-size': 8, fill: 'var(--muted)' }));
      }
      const px = 430, py = y;
      svg.append(S('rect', { x: px, y: py, width: 48, height: 48, style: { fill: 'var(--surface)', stroke: 'var(--line)' } }));
      if (avg >= 100) {
        svg.append(S('rect', { x: px + 2, y: py + 2, width: 44, height: 44, style: { fill: 'var(--accent)' } }));
      } else if (avg >= 1) {
        const n = Math.round(avg), cols = Math.ceil(Math.sqrt(n)), sp = 42 / cols;
        for (let i = 0; i < n; i++) svg.append(S('circle', { cx: px + 3 + sp / 2 + (i % cols) * sp, cy: py + 3 + sp / 2 + Math.floor(i / cols) * sp, r: Math.min(3.5, sp / 3), style: { fill: 'var(--accent)' } }));
      } else {
        const nb = Math.round(1 / avg);
        if (nb <= 8) { const w = 48 / nb; for (let i = 0; i < nb; i++) svg.append(S('rect', { x: px + i * w + 0.5, y: py + 18, width: w - 1, height: w - 1, style: { fill: 'none', stroke: 'var(--muted)' } })); svg.append(S('circle', { cx: px + w / 2, cy: py + 18 + w / 2, r: 2, style: { fill: 'var(--accent)' } })); }
        else svg.append(txt(C, px + 24, py + 28, '…', { 'text-anchor': 'middle', 'font-size': 16 }));
      }
      const num = (v) => (v < 10 ? kit.fmt(v, 1) : kit.fmt.int(v));
      const avgTxt = avg >= 1 ? `${num(avg)} windows per pile` : `1 window per ${num(1 / avg)} piles`;
      svg.append(txt(C, 488, y + 16, avgTxt, { 'font-size': 10.5 }));
      if (avg < 1) svg.append(S('rect', { x: 488, y: y + 24, width: 150, height: 16, rx: 4, style: { fill: 'var(--bad)', opacity: 0.9 } }), txt(C, 492, y + 36, 'more cells than windows', { 'font-size': 10, fill: 'var(--bg)' }));
      else if (avg < 5) svg.append(S('rect', { x: 488, y: y + 24, width: 64, height: 16, rx: 4, style: { fill: 'var(--warn)' } }), txt(C, 492, y + 36, 'too thin', { 'font-size': 10, fill: 'var(--bg)' }));
    });
    svgHost.textContent = '';
    svgHost.append(svg);
    stopNote.textContent = `Windows available: ${kit.fmt.int(N)}` + (STOPLAB[N] ? ` (${STOPLAB[N]})` : '');
  }
  const sl = kit.slider({ label: 'Windows available', min: 0, max: STOPS.length - 1, step: 1, value: 4, format: (v) => kit.fmt.int(STOPS[v]), onInput: (v) => draw(STOPS[v]) });
  panel.append(sl.el, stopNote, svgHost,
    cap(C, 'Each shelf is all the windows, dealt out into one pile per cell. Longer k-mers mean more piles, so thinner piles. Slide the amount of data up. Even with every base in the genome, a contiguous table reaching ten bases either side cannot be filled. Two positions make 16 piles at any distance.'),
    E('p', { class: 'g-small g-muted' }, 'Averages are windows ÷ piles; real piles are uneven. "Too thin" means fewer than 5 per pile on average, a common rule of thumb. Real counts: a4_summary.json and nested_skyscraper_summary.json; the 21-mer and genome rows are arithmetic.'));
  draw(STOPS[4]);
}
function ex3C(panel, C) {
  const { kit, E, tok } = C;
  const T = genT2(kit), ORDER = [-1, 1, -2, 2, -3, 3], GAPS = [1, 2, 3, 6, 10, 15], W = 420, H = 384;
  const cnt = [new Map([[0, T.N]])];
  for (let L = 1; L <= 6; L++) {
    const mp = new Map();
    for (let i = 0; i < T.N; i++) { let k = 0; for (let l = 0; l < L; l++) k = k * 4 + T.base(i, ORDER[l]); mp.set(k, (mp.get(k) || 0) + 1); }
    cnt.push(mp);
  }
  let level = 1, gap = 1;
  const cv1 = E('canvas', { class: 'g-canvas g-canvas-wide' }), cv2 = E('canvas', { class: 'g-canvas g-canvas-wide' });
  const g1 = sizeCanvas(cv1, W, H), g2 = sizeCanvas(cv2, W, H);
  const rd = E('div', { class: 'g-small' }), rd2 = E('div', { class: 'g-small' });
  const scale = 40 / T.N;
  function tree(g, levels, mapsFor, labels) {
    if (!g) return;
    g.fillStyle = tok('--surface'); g.fillRect(0, 0, W, H);
    const dx = (W - 40) / Math.max(levels, 1), warn = tok('--warn'), cols = BL.map((b) => tok('--base-' + b));
    g.lineCap = 'butt';
    g.fillStyle = tok('--accent'); g.fillRect(4, H / 2 - (T.N * scale) / 2, 16, T.N * scale);
    for (let L = 1; L <= levels; L++) {
      const mp = mapsFor(L), n = 4 ** L, nP = 4 ** (L - 1);
      for (let k = 0; k < n; k++) {
        const c = mp.get(k) || 0;
        if (!c) continue;
        const pk = Math.floor(k / 4), x0 = 20 + (L - 1) * dx, x1 = 20 + L * dx;
        const y0 = ((pk + 0.5) * H) / nP, y1 = ((k + 0.5) * H) / n;
        g.strokeStyle = c < 5 ? warn : cols[k % 4];
        g.lineWidth = Math.max(0.3, c * scale);
        g.beginPath(); g.moveTo(x0, y0); g.bezierCurveTo((x0 + x1) / 2, y0, (x0 + x1) / 2, y1, x1, y1); g.stroke();
      }
      g.fillStyle = tok('--muted'); g.font = '10px system-ui, sans-serif';
      g.fillText(labels[L - 1], 20 + L * dx - 18, 12);
    }
  }
  function draw1() {
    tree(g1, level, (L) => cnt[L], ORDER.map(pl));
    const mp = cnt[level], n = 4 ** level;
    let thin = 0; for (let k = 0; k < n; k++) if ((mp.get(k) || 0) < 5) thin++;
    rd.textContent = `${level} bases read (${ORDER.slice(0, level).map(pl).join(', ')}): ${kit.fmt.int(n)} branch tips; ${kit.fmt.int(thin)} hold fewer than 5 windows; ${kit.fmt.int(n - mp.size)} have stopped (no windows).`;
  }
  function draw2() {
    const m1 = new Map(), m2 = new Map();
    for (let i = 0; i < T.N; i++) { const a = T.base(i, -gap), b = T.base(i, gap); m1.set(a, (m1.get(a) || 0) + 1); m2.set(a * 4 + b, (m2.get(a * 4 + b) || 0) + 1); }
    tree(g2, 2, (L) => (L === 1 ? m1 : m2), [pl(-gap), pl(gap)]);
    let lo = 0; for (let k = 0; k < 16; k++) if ((m2.get(k) || 0) < 5) lo++;
    rd2.textContent = `Two forks, at ${pl(-gap)} and ${pl(gap)}: 16 tips, ${lo} with fewer than 5 windows. The ${Math.max(0, 2 * gap - 2)} bases between are skipped.`;
  }
  const bGrow = kit.button('Grow one level', () => { level = Math.min(6, level + 1); draw1(); });
  const bBack = kit.button('Back', () => { level = Math.max(1, level - 1); draw1(); });
  const sG = kit.slider({ label: 'Distance of the two positions', min: 0, max: 5, step: 1, value: 0, format: (v) => '±' + GAPS[v], onInput: (v) => { gap = GAPS[v]; draw2(); } });
  panel.append(head(C, kit.toyBadge(), bGrow, bBack),
    E('div', { class: 'g-two g-two-even' }, E('div', { class: 'g-fig' }, E('strong', {}, 'Fork on every neighbouring base'), cv1, rd), E('div', { class: 'g-fig' }, E('strong', {}, 'Fork only on two chosen positions'), sG.el, cv2, rd2)),
    cap(C, 'Toy data: 2,000 windows. Each fork reads one more neighbouring base. Branch thickness is the number of windows passing through; amber branches carry fewer than 5. The branches thin out and stop. The second tree forks only twice, on two chosen positions, and skips the bases between.'));
  draw1(); draw2();
  C.onTheme(() => { draw1(); draw2(); });
}

function ex3b(m, C) {
  const { kit, E, tok } = C;
  const cv = E('canvas', { class: 'g-canvas g-canvas-wall' });
  let mode = 'pairs', seed = 7, lit = null;
  const rd = E('div', { class: 'g-read-big' }), litRd = E('div', {});
  function draw() {
    const pairs = mode === 'pairs';
    const Wd = pairs ? 464 : 280, Ht = pairs ? 240 : 232;
    const g = sizeCanvas(cv, Wd, Ht);
    cv.style.aspectRatio = `${Wd} / ${Ht}`;
    cv.style.maxWidth = Wd + 'px';
    if (!g) return;
    g.fillStyle = tok('--surface'); g.fillRect(0, 0, Wd, Ht);
    const line = tok('--line'), s2 = tok('--surface-2'), warn = tok('--warn');
    if (pairs) {
      for (let t = 0; t < 435; t++) {
        const x = (t % 29) * 16 + 1, y = Math.floor(t / 29) * 16 + 1, on = lit && lit[t];
        for (let a = 0; a < 4; a++) for (let b = 0; b < 4; b++) { g.fillStyle = on ? warn : s2; g.fillRect(x + b * 3.5, y + a * 3.5, 3, 3); }
        g.strokeStyle = line; g.lineWidth = 0.5; g.strokeRect(x - 0.5, y - 0.5, 14, 14);
      }
    } else {
      for (let t = 0; t < 4060; t++) { const x = (t % 70) * 4, y = Math.floor(t / 70) * 4; g.fillStyle = lit && lit[t] ? warn : s2; g.fillRect(x, y, 3, 3); }
    }
    rd.textContent = pairs ? '435 tables × 16 cells = 6,960 cells. Every table uses all the windows.' : '4,060 tables × 64 cells = 259,840 cells.';
  }
  function light() {
    const n = mode === 'pairs' ? 435 : 4060, r = kit.rng(seed);
    lit = Array.from({ length: n }, () => r() < 0.05);
    const k = lit.filter(Boolean).length;
    litRd.textContent = `Seed ${seed}: ${k} of ${kit.fmt.int(n)} tables lit by chance at the 5% level, with no signal in the data (about ${kit.fmt.int(n * 0.05)} expected).`;
    draw();
  }
  const bPairs = kit.button('pairs', () => { mode = 'pairs'; lit = null; litRd.textContent = ''; setPressed(bPairs, true); setPressed(bTrip, false); draw(); });
  const bTrip = kit.button('triples', () => { mode = 'triples'; lit = null; litRd.textContent = ''; setPressed(bPairs, false); setPressed(bTrip, true); draw(); });
  const bLight = kit.button('Light up by chance', () => { seed = 7; light(); });
  const bAgain = kit.button('Again', () => { seed += 1; light(); });
  const bClear = kit.button('Reset', () => { lit = null; seed = 7; litRd.textContent = ''; draw(); });
  setPressed(bPairs, true);
  m.append(head(C, kit.toyBadge(), bPairs, bTrip, bLight, bAgain, bClear), E('div', { class: 'g-fig' }, cv), rd, litRd,
    cap(C, 'Small tables are cheap, but there are many of them: 435 pairs and 4,060 triples in a window of 15 bases either side. If each were judged on its own at the usual 5% level, about 22 pairs would light up with no signal at all. Press the button to see it happen. So the bar has to be set for all tables at once. That is the job of Significance testing and calibration.'),
    E('p', { class: 'g-small g-muted' }, 'Each small square is one 4 × 4 table for one pair of positions (in the triples view, one 64-cell table per square). Lighting is a coin toss with a 1-in-20 chance per table, standing in for a world with no real pattern.'));
  draw();
  C.onTheme(draw);
}

// ======================= Exhibit 4 =======================
function ex4(m, C) {
  C.kit.optionTabs(m, [
    { label: 'Option A: What do you need?', render: (p) => ex4A(p, C) },
    { label: 'Option B: Territory map', render: (p) => ex4B(p, C) },
    { label: 'Option C: The grid of dots', render: (p) => ex4C(p, C) },
  ]);
}
function ex4A(panel, C) {
  const { kit, E } = C;
  const pressed = new Set();
  const reqBtns = REQS.map((r, i) => { const b = kit.button(r.text, () => { if (pressed.has(i)) pressed.delete(i); else pressed.add(i); update(); }, { class: 'kit-btn g-req' }); return b; });
  const counter = E('div', { class: 'g-counter' });
  const grid = E('div', { class: 'g-cards' });
  const cards = CLASSES.map((cl, ci) => {
    const circles = E('div', { class: 'g-circles' });
    const dots = REQS.map((r, i) => { const s = E('span', { class: 'g-circ', title: r.text + ': ' + CAP[cl.key][i] }, glyph(C, CAP[cl.key][i], 16)); circles.append(s); return s; });
    const tag = E('div', { class: 'g-tag g-small' });
    const card = E('div', { class: 'g-card' + (cl.key === 'weft' ? ' g-card-weft' : '') }, E('strong', {}, cl.name), E('div', { class: 'g-small' }, cl.desc),
      cl.ex ? E('div', { class: 'g-small g-muted' }, cl.ex) : null, circles, tag,
      cl.key === 'weft' ? E('div', { class: 'g-small g-limits-card' }, E('b', {}, 'Limits: '), WEFT_LIMITS) : null);
    grid.append(card);
    return { cl, card, dots, tag, ci };
  });
  function update() {
    reqBtns.forEach((b, i) => setPressed(b, pressed.has(i)));
    let standing = 0, reserv = 0;
    cards.forEach(({ cl, card, dots, tag, ci }) => {
      dots.forEach((d, i) => d.classList.toggle('is-ring', pressed.has(i)));
      const st = [...pressed].map((i) => [i, CAP[cl.key][i]]);
      const no = st.find(([, s]) => s === 'no');
      const part = st.filter(([, s]) => s === 'partly');
      card.classList.toggle('is-out', !!no);
      card.classList.toggle('is-partly', !no && part.length > 0);
      card.style.order = no ? 100 + ci : ci;
      tag.textContent = '';
      if (no) tag.append(E('b', {}, 'Out: '), reasonOf(cl.key, REQS[no[0]].key) || ('cannot: ' + REQS[no[0]].text.toLowerCase() + '.'));
      else if (part.length) tag.append(E('b', {}, 'With reservations: '), part.map(([i]) => reasonOf(cl.key, REQS[i].key) || REQS[i].short + ': partly.').join(' '));
      if (cl.key !== 'weft' && !no) { standing++; if (part.length) reserv++; }
    });
    counter.textContent = `Still standing: ${standing} of 7 existing kinds of model` + (reserv ? ` (${reserv} with reservations)` : '') + ', and this method.';
  }
  const preset = (lab, keys) => kit.button(lab, () => { pressed.clear(); keys.forEach((k) => pressed.add(REQS.findIndex((r) => r.key === k))); update(); });
  panel.append(
    E('div', { class: 'kit-row' }, E('label', {}, 'Presets:'),
      preset('Find a pattern like exhibit 1, eight bases apart, without knowing it is there', ['reach', 'gaps', 'combos', 'named', 'nohyp']),
      preset('Check a published model for what it misses', ['audit', 'named', 'calibrated']),
      preset('Everything', REQS.map((r) => r.key)),
      kit.button('Clear', () => { pressed.clear(); update(); })),
    E('div', { class: 'g-need' }, E('div', { class: 'g-reqs' }, E('strong', {}, 'What do you need?'), ...reqBtns), E('div', {}, counter, grid)),
    E('div', { class: 'g-small g-muted' }, 'Circles, left to right, follow the list of needs: filled = yes, half = partly, empty = no.'),
    cap(C, 'Each card is a kind of model. Press what you need. Cards that cannot do it drop out, with the reason. No single requirement is new: each is met by something that already exists, except the last. What is missing is one tool that meets them together.'),
    E('p', { class: 'g-small g-muted' }, SOURCE_NOTE));
  update();
}
function ex4B(panel, C) {
  const { E, S } = C;
  const W = 860, H = 400, PX = 220, CW = 70, BH = 100, TOP = 30;
  const COLS = ['±1', '±2', '±3', '±4', '±5', '±10', '±15', '…', 'thousands'];
  const ci = { 1: 0, 2: 1, 3: 2, 4: 3, 5: 4, 10: 5, 15: 6, far: 8 };
  const bandY = (b) => TOP + (3 - b) * BH; // band 1 bottom, 3 top
  const reg = (c0, c1, b0, b1, ins = 4) => ({ x: PX + c0 * CW + ins, y: bandY(b1) + ins, width: (c1 - c0 + 1) * CW - 2 * ins, height: (b1 - b0 + 1) * BH - 2 * ins });
  const svg = box(C, W, H, 'g-terr');
  const defs = S('defs');
  const pat = S('pattern', { id: '01-gaps-terr-hatch', width: 8, height: 8, patternUnits: 'userSpaceOnUse', patternTransform: 'rotate(45)' });
  pat.append(S('rect', { x: 0, y: 0, width: 3, height: 8, style: { fill: 'var(--warn)' } }));
  const flt = S('filter', { id: '01-gaps-fog', x: '-10%', y: '-10%', width: '120%', height: '120%' });
  flt.append(S('feGaussianBlur', { stdDeviation: 8 }));
  const mk = S('marker', { id: '01-gaps-arrow', viewBox: '0 0 10 10', refX: 9, refY: 5, markerWidth: 7, markerHeight: 7, orient: 'auto-start-reverse' });
  mk.append(S('path', { d: 'M0,0 L10,5 L0,10 Z', style: { fill: 'var(--ink)' } }));
  defs.append(pat, flt, mk); svg.append(defs);
  for (let b = 1; b <= 3; b++) svg.append(S('rect', { x: PX, y: bandY(b), width: 9 * CW, height: BH, style: { fill: b % 2 ? 'var(--surface)' : 'var(--surface-2)', stroke: 'var(--line)' } }));
  ['single positions', 'pairs of positions', 'triples of positions'].forEach((t, i) => svg.append(txt(C, 118, bandY(i + 1) + BH / 2 + 4, t, { 'text-anchor': 'end', 'font-size': 12 })));
  svg.append(txt(C, 10, 18, 'What is tested together ↑', { 'font-size': 11, fill: 'var(--muted)' }));
  COLS.forEach((t, i) => svg.append(txt(C, PX + i * CW + CW / 2, TOP + 3 * BH + 16, t, { 'text-anchor': 'middle', 'font-size': 11 })));
  svg.append(txt(C, PX + 4.5 * CW, TOP + 3 * BH + 36, 'How far from the site →', { 'text-anchor': 'middle', 'font-size': 12, fill: 'var(--muted)' }));
  const L = {};
  const g = (k) => { const n = S('g', { class: 'g-terr-g', tabindex: 0 }); L[k] = n; return n; };
  // drawn under everything: this method
  const gw = g('weft');
  gw.append(S('rect', { ...reg(0, 6, 1, 3, 2), rx: 12, style: { fill: 'var(--accent)', opacity: 0.35 } }), txt(C, PX + 3.5 * CW, bandY(3) + 18, 'this method: tested and named (windows up to 64 bases)', { 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 600 }));
  const gd = g('deep');
  gd.append(S('rect', { x: PX + 6, y: TOP + 6, width: 9 * CW - 12, height: 3 * BH - 12, rx: 20, filter: 'url(#01-gaps-fog)', style: { fill: 'var(--muted)', opacity: 0.32 } }), txt(C, PX + 8 * CW + CW / 2, bandY(2) + 50, 'deep networks', { 'text-anchor': 'middle', 'font-size': 10 }), txt(C, PX + 8 * CW + CW / 2, bandY(2) + 64, '(fog)', { 'text-anchor': 'middle', 'font-size': 10, fill: 'var(--muted)' }));
  const gi = g('indep');
  gi.append(S('rect', { ...reg(0, 6, 1, 1), rx: 10, style: { fill: 'var(--accent-2)', opacity: 0.4 } }), txt(C, PX + 4 * CW, bandY(1) + BH - 14, 'independent-position models', { 'font-size': 10 }));
  const gk = g('kmer');
  gk.append(S('rect', { ...reg(0, 3, 1, 3, 8), rx: 10, style: { fill: 'url(#01-gaps-terr-hatch)', opacity: 0.6, stroke: 'var(--warn)' } }),
    S('rect', { ...reg(4, 4, 1, 3, 8), rx: 10, style: { fill: 'none', stroke: 'var(--warn)', strokeDasharray: '5 4' } }),
    txt(C, PX + 4 * CW + CW / 2, bandY(3) + 40, '11-mers:', { 'text-anchor': 'middle', 'font-size': 9 }), txt(C, PX + 4 * CW + CW / 2, bandY(3) + 52, 'more cells', { 'text-anchor': 'middle', 'font-size': 9 }), txt(C, PX + 4 * CW + CW / 2, bandY(3) + 64, 'than data', { 'text-anchor': 'middle', 'font-size': 9 }),
    txt(C, PX + 2 * CW, bandY(2) + 60, 'k-mer tables', { 'text-anchor': 'middle', 'font-size': 10 }));
  const gp = g('pm2');
  gp.append(S('rect', { ...reg(0, 1, 1, 3, 14), rx: 10, style: { fill: 'var(--good)', opacity: 0.45 } }), txt(C, PX + CW, bandY(3) + 40, '±2 models', { 'text-anchor': 'middle', 'font-size': 10 }), txt(C, PX + CW, bandY(3) + 54, 'also four at a time', { 'text-anchor': 'middle', 'font-size': 9 }));
  const gf = g('fold');
  gf.append(S('rect', { x: PX + 2 * CW + 6, y: bandY(2) + 24, width: 4 * CW - 12, height: 14, rx: 7, style: { fill: 'var(--accent-2)', fillOpacity: 0.15, stroke: 'var(--accent-2)', strokeDasharray: '4 3' } }), txt(C, PX + 4 * CW, bandY(2) + 20, 'hairpins only, chosen in advance', { 'text-anchor': 'middle', 'font-size': 9.5 }));
  const gv = g('vc');
  gv.append(S('rect', { x: 128, y: TOP + 10, width: 84, height: 3 * BH - 20, rx: 12, style: { fill: 'var(--accent-2)', fillOpacity: 0.12, stroke: 'var(--accent-2)', strokeDasharray: '2 3' } }));
  ['designed', '9-base', 'libraries:', 'totals per', 'band,', 'positions', 'not named'].forEach((t, i) => gv.append(txt(C, 170, TOP + 120 + i * 13, t, { 'text-anchor': 'middle', 'font-size': 9.5 })));
  const hole = S('g', { 'pointer-events': 'none' });
  hole.append(S('rect', { ...reg(2, 6, 2, 3, 1), rx: 6, style: { fill: 'none', stroke: 'var(--accent)', strokeWidth: 2.5, strokeDasharray: '8 5' } }), txt(C, PX + 4.5 * CW, bandY(3) + 60, 'No tested, named combinations here', { 'text-anchor': 'middle', 'font-size': 12.5, 'font-weight': 700 }));
  const arrows = S('g', { 'pointer-events': 'none' });
  const from = [PX + 5.5 * CW, bandY(3) + 80];
  [[PX + 8 * CW + 20, bandY(2) + 80], [PX + 2.6 * CW, bandY(2) + 76], [PX + 5 * CW, bandY(1) + 50]].forEach(([x, y]) => arrows.append(S('path', { d: `M${from[0]},${from[1]} Q${(from[0] + x) / 2},${Math.min(from[1], y) - 10} ${x},${y}`, 'marker-end': 'url(#01-gaps-arrow)', style: { fill: 'none', stroke: 'var(--ink)', strokeWidth: 1.6 } })));
  arrows.append(txt(C, PX + 6.4 * CW, bandY(2) + 40, 'tests what this model left behind', { 'font-size': 10.5, 'font-weight': 600 }));
  const order = ['weft', 'deep', 'indep', 'kmer', 'pm2', 'fold', 'vc'];
  const layer = S('g');
  svg.append(layer, hole, arrows);
  const info = E('div', { class: 'g-card-text' }, E('span', { class: 'g-muted' }, 'Point at or tap a territory to read about that kind of model.'));
  order.forEach((k) => {
    const n = L[k], cl = CLASSES.find((c) => c.key === k);
    const show = () => {
      info.textContent = '';
      info.append(E('strong', {}, cl.name), E('p', {}, cl.desc), E('ul', { class: 'g-small' }, ...REQS.map((r, i) => E('li', {}, glyph(C, CAP[k][i], 12), ` ${r.short}: ${CAP[k][i]}. ${reasonOf(k, r.key)}`))),
        k === 'weft' ? E('p', { class: 'g-small' }, 'Limits: ' + WEFT_LIMITS) : null);
    };
    n.addEventListener('mouseenter', show); n.addEventListener('focus', show); n.addEventListener('click', show);
  });
  const vis = { weft: false, deep: true, indep: true, kmer: true, pm2: true, fold: true, vc: true };
  const auditCb = E('input', { type: 'checkbox', disabled: true });
  function redraw() {
    layer.textContent = '';
    order.forEach((k) => { if (vis[k]) layer.append(L[k]); });
    auditCb.disabled = !vis.weft;
    if (!vis.weft) auditCb.checked = false;
    arrows.style.display = auditCb.checked ? '' : 'none';
  }
  const checks = E('div', { class: 'g-checks g-checks-row' });
  order.filter((k) => k !== 'weft').forEach((k) => {
    const cb = E('input', { type: 'checkbox' }); cb.checked = vis[k];
    cb.addEventListener('change', () => { vis[k] = cb.checked; redraw(); });
    checks.append(E('label', { class: 'g-check' }, cb, ' ' + CLASSES.find((c) => c.key === k).name));
  });
  const wCb = E('input', { type: 'checkbox' });
  wCb.addEventListener('change', () => { vis.weft = wCb.checked; redraw(); });
  auditCb.addEventListener('change', redraw);
  panel.append(checks, E('div', { class: 'kit-row' }, E('label', { class: 'g-check' }, wCb, ' Show this method'), E('label', { class: 'g-check' }, auditCb, ' Show the audit use')),
    E('div', { class: 'g-fig' }, svg),
    E('div', { class: 'g-small g-legend' }, E('span', { class: 'g-sw g-sw-solid' }), ' solid fill = tested and named ', E('span', { class: 'g-sw g-sw-hatch' }), ' hatching = inside one lumped table, not separated ', E('span', { class: 'g-sw g-sw-fog' }), ' fog = may be used inside the model, not reported'),
    info,
    cap(C, 'A map of what is tested. Left to right is distance from the site; bottom to top is how many positions are tested together. Solid colour means a combination is tested and named. Hatching means it is somewhere inside one big table. Fog means a model may be using it without saying so. The dashed outline is the region with no solid colour.'),
    E('p', { class: 'g-small g-muted' }, 'This map has no axis for "one false-alarm rate" or "audits other models"; see the other two demonstrations for those. ' + SOURCE_NOTE));
  redraw();
}
function ex4C(panel, C) {
  const { kit, E } = C;
  const hi = new Set();
  let onlyMeet = false, rowSel = null;
  const table = E('table', { class: 'g-matrix' });
  const thead = E('thead'), tbody = E('tbody');
  table.append(thead, tbody);
  const hBtns = REQS.map((r, i) => { const b = E('button', { type: 'button', class: 'g-colbtn', title: r.text }, r.short); b.addEventListener('click', () => { if (hi.has(i)) hi.delete(i); else hi.add(i); update(); }); return b; });
  thead.append(E('tr', {}, E('th', {}, 'Kind of model'), ...hBtns.map((b) => E('th', {}, b))));
  const rows = CLASSES.map((cl) => {
    const nameB = E('button', { type: 'button', class: 'g-rowbtn' }, cl.name);
    nameB.addEventListener('click', () => { rowSel = rowSel === cl.key ? null : cl.key; update(); });
    const tds = REQS.map((r, i) => E('td', { title: reasonOf(cl.key, r.key) }, glyph(C, CAP[cl.key][i]), E('span', { class: 'g-sr' }, ' ' + CAP[cl.key][i])));
    const tr = E('tr', { class: cl.key === 'weft' ? 'g-row-weft' : '' }, E('th', {}, nameB), ...tds);
    tbody.append(tr);
    return { cl, tr, tds };
  });
  const existing = CLASSES.filter((c) => c.key !== 'weft');
  const best = REQS.map((r, i) => { const s = existing.map((c) => CAP[c.key][i]); return s.includes('yes') ? 'yes' : s.includes('partly') ? 'partly' : 'no'; });
  tbody.append(E('tr', { class: 'g-row-any' }, E('th', {}, 'Any existing model?'), ...best.map((s) => E('td', {}, glyph(C, s), E('span', { class: 'g-sr' }, ' ' + s)))));
  const reasons = E('div', { class: 'g-card-text' });
  const tgl = kit.button('Show rows that meet every highlighted column', () => { onlyMeet = !onlyMeet; update(); });
  function update() {
    hBtns.forEach((b, i) => b.classList.toggle('is-on', hi.has(i)));
    setPressed(tgl, onlyMeet);
    rows.forEach(({ cl, tr, tds }) => {
      tds.forEach((td, i) => td.classList.toggle('is-col', hi.has(i)));
      const fails = [...hi].some((i) => CAP[cl.key][i] === 'no');
      tr.classList.toggle('is-dim', onlyMeet && fails);
      tr.classList.toggle('is-rowsel', rowSel === cl.key);
    });
    reasons.textContent = '';
    if (rowSel) {
      const cl = CLASSES.find((c) => c.key === rowSel);
      reasons.append(E('strong', {}, cl.name), E('ul', { class: 'g-small' }, ...REQS.map((r, i) => E('li', {}, glyph(C, CAP[cl.key][i], 12), ` ${r.text}: ${CAP[cl.key][i]}. ${reasonOf(cl.key, r.key)}`))), cl.key === 'weft' ? E('p', { class: 'g-small' }, 'Limits: ' + WEFT_LIMITS) : null);
    }
    [...hi].sort().forEach((i) => {
      reasons.append(E('strong', {}, REQS[i].text), E('ul', { class: 'g-small' }, ...CLASSES.map((cl) => E('li', {}, glyph(C, CAP[cl.key][i], 12), ` ${cl.name}: ${CAP[cl.key][i]}. ${reasonOf(cl.key, REQS[i].key)}`))));
    });
    if (!rowSel && !hi.size) reasons.append(E('span', { class: 'g-muted' }, 'Tap a column header to highlight it and list the reasons; tap a row name to list that kind of model’s seven reasons.'));
  }
  panel.append(tgl, E('div', { class: 'g-scroll' }, table), reasons,
    cap(C, 'Rows are kinds of model, columns are things you might need. Read down a column: most are met by something. Read along a row: no existing row is filled.'),
    E('p', { class: 'g-small' }, 'Limits of this method: ' + WEFT_LIMITS),
    E('p', { class: 'g-small g-muted' }, SOURCE_NOTE));
  update();
}

// ======================= Exhibit 5 =======================
const MODELS = [
  { key: 'none', name: 'No model', reads: () => false, p: () => 0.5 },
  { key: 'pm2', name: 'Model that reads ±2', reads: (p) => Math.abs(p) <= 2, p: (w) => (w.b[fi(-1)] === 3 ? 0.6875 : 0.375) },
  { key: 'pm4', name: 'Model that reads ±4', reads: (p) => Math.abs(p) <= 4, p: (w) => {
    const e1 = w.b[fi(-1)] === 3 ? 0.55 : 0.15, b1 = 0.25;
    const e2 = w.b[fi(1)] === COMP[w.b[fi(-3)]] ? 0.11875 : 0.04375, b2 = 0.0625;
    return (e1 * e2) / (e1 * e2 + b1 * b2);
  } },
];
function meanSingle(W, model, s) {
  const sum = [0, 0, 0, 0], n = [0, 0, 0, 0], i = fi(s);
  for (const w of W) { const b = w.b[i]; sum[b] += w.y - model.p(w); n[b]++; }
  return sum.map((v, k) => (n[k] ? v / n[k] : 0));
}
function meanPair(W, model, s1, s2) {
  const sum = new Array(16).fill(0), n = new Array(16).fill(0), i1 = fi(s1), i2 = fi(s2);
  for (const w of W) { const c = w.b[i1] * 4 + w.b[i2]; sum[c] += w.y - model.p(w); n[c]++; }
  return sum.map((v, k) => (n[k] ? v / n[k] : 0));
}
function ex5(m, C) {
  C.kit.optionTabs(m, [
    { label: 'Option A: Subtract the model', render: (p) => ex5A(p, C) },
    { label: 'Option B: Which lights go out', render: (p) => ex5B(p, C) },
  ]);
}
function barsSvg(C, size) {
  const { S } = C;
  const svg = box(C, 200, 170, 'g-bars' + (size ? ' g-small-fig' : ''));
  const z = 80, sc = 240;
  svg.append(S('line', { x1: 20, x2: 190, y1: z, y2: z, style: { stroke: 'var(--ink)', strokeWidth: 1 } }));
  svg.append(txt(C, 18, z - 57, '+0.25', { 'text-anchor': 'end', 'font-size': 8, fill: 'var(--muted)' }), txt(C, 18, z + 63, '−0.25', { 'text-anchor': 'end', 'font-size': 8, fill: 'var(--muted)' }), txt(C, 18, z + 3, '0', { 'text-anchor': 'end', 'font-size': 8, fill: 'var(--muted)' }));
  const bars = BL.map((b, i) => {
    const r = S('rect', { x: 30 + i * 40, y: z, width: 26, height: 0, style: { fill: C.kit.baseColor(b) } });
    const t = txt(C, 43 + i * 40, 166, b, { 'text-anchor': 'middle', 'font-weight': 700 });
    const v = txt(C, 43 + i * 40, z, '', { 'text-anchor': 'middle', 'font-size': 9 });
    svg.append(r, t, v);
    return { r, v };
  });
  function set(vals) {
    vals.forEach((val, i) => {
      const h = Math.min(66, Math.abs(val) * sc);
      const { r, v } = bars[i];
      r.setAttribute('y', (val >= 0 ? z - h : z).toFixed(1)); r.setAttribute('height', h.toFixed(1));
      v.setAttribute('y', (val >= 0 ? z - h - 3 : z + h + 10).toFixed(1));
      v.textContent = (val >= 0 ? '+' : MINUS) + Math.abs(val).toFixed(2);
    });
  }
  return { svg, set };
}
function sqGridSvg(C, small) {
  const { S, kit } = C;
  const svg = box(C, 200, 200, 'g-sqgrid' + (small ? ' g-small-fig' : ''));
  const OX = 30, OY = 8, CS = 40;
  const cells = [];
  for (let a = 0; a < 4; a++) {
    svg.append(S('rect', { x: 8, y: OY + a * CS + 12, width: 16, height: 16, rx: 3, style: { fill: kit.baseColor(BL[a]) } }), txt(C, 16, OY + a * CS + 24, BL[a], { 'text-anchor': 'middle', 'font-size': 10, fill: 'var(--bg)', 'font-weight': 700 }));
    svg.append(S('rect', { x: OX + a * CS + 12, y: OY + 4 * CS + 4, width: 16, height: 16, rx: 3, style: { fill: kit.baseColor(BL[a]) } }), txt(C, OX + a * CS + 20, OY + 4 * CS + 16, BL[a], { 'text-anchor': 'middle', 'font-size': 10, fill: 'var(--bg)', 'font-weight': 700 }));
    for (let b = 0; b < 4; b++) {
      const x = OX + b * CS, y = OY + a * CS;
      svg.append(S('rect', { x, y, width: CS, height: CS, style: { fill: 'var(--surface)', stroke: 'var(--line)' } }));
      const sq = S('rect', { x: x + CS / 2, y: y + CS / 2, width: 0, height: 0 });
      const t = txt(C, x + CS / 2, y + CS / 2 + 4, '', { 'text-anchor': 'middle', 'font-size': 11, 'font-weight': 700 });
      svg.append(sq, t);
      cells.push({ sq, t, x, y });
    }
  }
  function set(vals) {
    vals.forEach((v, c) => {
      const { sq, t, x, y } = cells[c];
      const s = Math.min(1, Math.abs(v) / 0.25) * (CS - 4);
      sq.setAttribute('x', (x + (CS - s) / 2).toFixed(1)); sq.setAttribute('y', (y + (CS - s) / 2).toFixed(1));
      sq.setAttribute('width', s.toFixed(1)); sq.setAttribute('height', s.toFixed(1));
      sq.style.fill = v > 0 ? 'var(--accent)' : 'none';
      sq.style.stroke = v > 0 ? 'none' : 'var(--muted)';
      t.textContent = Math.abs(v) < 0.005 ? '' : v > 0 ? '+' : MINUS;
      t.style.fill = v > 0 && s > 16 ? 'var(--bg)' : 'var(--ink)';
    });
  }
  return { svg, set };
}
function ex5A(panel, C) {
  const { kit, E, S } = C;
  const W = genT1(kit, 12, 4000, 4000, 0.3, true);
  let model = 0, pA = -3, pB = 1, pending = null, anim = null;
  let cur1 = [0, 0, 0, 0], cur2 = new Array(16).fill(0);
  // block 1: 40 sample windows
  const s1 = box(C, 120, 262, 'g-samples');
  const r = kit.rng(77);
  const evS = r.shuffle([...Array(4000).keys()]).slice(0, 20).map((i) => W[i]);
  const bgS = r.shuffle([...Array(4000).keys()]).slice(0, 20).map((i) => W[4000 + i]);
  [[evS, 'var(--accent)', 12], [bgS, 'var(--muted)', 140]].forEach(([set, col, y0]) => {
    s1.append(S('rect', { x: 0, y: y0 - 1, width: 4, height: set.length * 5.6, style: { fill: col } }));
    set.forEach((w, k) => [-6, -5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5, 6].forEach((p, j) => s1.append(S('rect', { x: 8 + j * 8.4, y: y0 + k * 5.6, width: 7.6, height: 4.8, style: { fill: kit.baseColor(BL[p === 0 ? 1 : w.b[fi(p)]]) } }))));
  });
  s1.append(txt(C, 8, 9, 'events (y = 1)', { 'font-size': 9, fill: 'var(--muted)' }), txt(C, 8, 137, 'background (y = 0)', { 'font-size': 9, fill: 'var(--muted)' }));
  // block 2: model footprint
  const fp = box(C, 13 * 24 + 8, 64, 'g-fp13');
  const fpG = S('g'); fp.append(fpG);
  const modelName = E('div', { class: 'g-read-big' });
  const probeLab = E('div', { class: 'g-small' });
  function drawFp() {
    fpG.textContent = '';
    const M = MODELS[model];
    for (let p = -6; p <= 6; p++) {
      const x = 4 + (p + 6) * 24;
      if (p === 0) { fpG.append(S('rect', { x: x + 1, y: 10, width: 22, height: 22, rx: 3, style: { fill: kit.baseColor('C') } })); continue; }
      const rr = S('rect', { x: x + 1, y: 10, width: 22, height: 22, rx: 3, class: 'g-cell', tabindex: 0, role: 'button', 'aria-label': 'probe position ' + pl(p), style: { fill: M.reads(p) ? 'var(--accent-2)' : 'var(--surface-2)', fillOpacity: M.reads(p) ? 0.45 : 1, stroke: p === pA || p === pB ? 'var(--accent)' : p === pending ? 'var(--ink)' : 'var(--line)', strokeWidth: p === pA || p === pB || p === pending ? 2.5 : 1 } });
      const pick = () => {
        if (pending == null) pending = p;
        else if (pending !== p) { [pA, pB] = [pending, p].sort((a, b) => a - b); pending = null; update(); return; }
        else pending = null;
        drawFp();
      };
      rr.addEventListener('click', pick);
      rr.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); pick(); } });
      fpG.append(rr, txt(C, x + 12, 25, pl(p), { 'text-anchor': 'middle', 'font-size': 9, 'pointer-events': 'none' }));
      if (p === -1) fpG.append(txt(C, x + 12, 46, 'probe 1', { 'text-anchor': 'middle', 'font-size': 8, fill: 'var(--muted)' }));
    }
    fpG.append(txt(C, 4, 60, 'shaded = positions this model reads; outlined = the pair in probe 2', { 'font-size': 9, fill: 'var(--muted)' }));
    modelName.textContent = M.name;
    probeLab.textContent = pending != null ? `Probe 2: first position ${pl(pending)} chosen; click a second.` : `Probe 2: pair (${pl(pA)}, ${pl(pB)}). Click two cells to probe another pair.`;
  }
  const b1 = barsSvg(C), g2 = sqGridSvg(C);
  const btns = MODELS.map((M, i) => kit.button(M.name, () => setModel(i)));
  function update() {
    if (anim) anim.cancel();
    const M = MODELS[model];
    const t1 = meanSingle(W, M, -1), t2 = meanPair(W, M, pA, pB);
    const f1 = cur1.slice(), f2 = cur2.slice();
    anim = kit.animate(600, (t) => {
      const k = ease(t);
      cur1 = f1.map((v, i) => v + (t1[i] - v) * k); cur2 = f2.map((v, i) => v + (t2[i] - v) * k);
      b1.set(cur1); g2.set(cur2);
    });
    btns.forEach((b, i) => setPressed(b, i === model));
    drawFp();
  }
  function setModel(i) { model = i; update(); }
  const stepHost = E('div', { class: 'g-stepper' });
  panel.append(head(C, kit.toyBadge(), ...btns),
    E('div', { class: 'g-flow' },
      E('div', { class: 'g-block' }, E('strong', {}, 'What happened'), s1),
      E('div', { class: 'g-arrow', 'aria-hidden': 'true' }, '−'),
      E('div', { class: 'g-block' }, E('strong', {}, 'What the model expected'), modelName, fp, probeLab),
      E('div', { class: 'g-arrow', 'aria-hidden': 'true' }, '='),
      E('div', { class: 'g-block' }, E('strong', {}, 'What is left over'),
        E('div', { class: 'g-probes' },
          E('div', {}, E('div', { class: 'g-small' }, 'Probe 1: position −1, mean leftover per base'), b1.svg),
          E('div', {}, E('div', { class: 'g-small' }, 'Probe 2: the pair, mean leftover per cell'), g2.svg)))),
    cap(C, 'Toy data, with toy models that know the true rule inside the positions they read. Each window has a leftover: what happened, minus what the model expected. The bars and squares are average leftovers, grouped by the bases at the probed positions. Where the model has accounted for a pattern, the leftovers average to zero. Where it is blind, the pattern is still there. The method runs this check for every choice of positions.'),
    E('p', { class: 'g-small g-muted' }, 'Leftover for one window = y − p, where y is 1 for an event window and 0 for background, and p is the model’s expected chance of an event. Probe 2 squares: filled = positive, outline = negative; full cell = 0.25. The toy models are not fitted, so they carry no fitting noise; real audits use fitted models, weights and shuffling (see Auditing any model’s blind spots).'),
    E('strong', {}, 'Prefer to be led? Step through:'), stepHost);
  kit.stepper(stepHost, [
    { title: 'No model', text: 'With no model, the leftovers are just events against background. Both the single position and the pair stand out.', enter: () => { pA = -3; pB = 1; pending = null; setModel(0); } },
    { title: 'Model that reads ±2', text: 'This model reads two bases either side. It has accounted for the preference at −1, so nothing is left there. Position −3 is outside its reach, so the pair is still in the leftovers.', enter: () => { pA = -3; pB = 1; pending = null; setModel(1); } },
    { title: 'Model that reads ±4', text: 'A model that reads far enough, and knows the pair, leaves nothing at either.', enter: () => { pA = -3; pB = 1; pending = null; setModel(2); } },
  ]);
}
function ex5B(panel, C) {
  const { kit, E, S } = C;
  const PROBES = [{ lab: 'position −1', s: [-1] }, { lab: 'position +4 (nothing planted)', s: [4] }, { lab: 'pair (−3, +1)', s: [-3, 1] }, { lab: 'pair (−5, +2) (nothing planted)', s: [-5, 2] }];
  let seed = 12, W = null, revealed = 0;
  const grid = E('div', { class: 'g-lamps' });
  const status = E('div', { class: 'g-small' });
  function build() {
    W = genT1(kit, seed, 4000, 4000, 0.3, true);
    grid.textContent = '';
    grid.append(E('div', {}), ...MODELS.map((M) => E('div', { class: 'g-lamp-h' }, M.key === 'none' ? 'No model' : M.key === 'pm2' ? 'Reads ±2' : 'Reads ±4')));
    PROBES.forEach((pr) => {
      grid.append(E('div', { class: 'g-lamp-rowh' }, pr.lab));
      MODELS.forEach((M, mi) => {
        const vals = pr.s.length === 1 ? meanSingle(W, M, pr.s[0]) : meanPair(W, M, pr.s[0], pr.s[1]);
        const mx = Math.max(...vals.map(Math.abs));
        const litOn = mx > 0.08;
        const fig = pr.s.length === 1 ? barsSvg(C, true) : sqGridSvg(C, true);
        fig.set(vals);
        const lamp = box(C, 20, 20, 'g-lampsvg');
        lamp.append(S('circle', { cx: 10, cy: 10, r: 7, style: { fill: litOn ? 'var(--warn)' : 'none', stroke: litOn ? 'var(--warn)' : 'var(--muted)', strokeWidth: 1.5 } }));
        const cell = E('div', { class: 'g-lamp-cell' + (mi < revealed ? '' : ' is-hidden') },
          E('div', { class: 'g-lamp-top' }, lamp, E('span', { class: 'g-small' }, litOn ? 'left over' : 'cleared'), E('span', { class: 'g-small g-muted' }, ` largest ${kit.fmt(mx, 3)}`)), fig.svg,
          E('div', { class: 'g-lamp-q', 'aria-hidden': 'true' }, '?'));
        cell.dataset.col = mi;
        grid.append(cell);
      });
    });
    status.textContent = `Sample ${seed - 11}. Columns shown: ${revealed} of 3.`;
  }
  function reveal(n) { revealed = n; grid.querySelectorAll('.g-lamp-cell').forEach((c) => c.classList.toggle('is-hidden', +c.dataset.col >= revealed)); status.textContent = `Sample ${seed - 11}. Columns shown: ${revealed} of 3.`; }
  panel.append(head(C, kit.toyBadge(), kit.button('Reveal next column', () => reveal(Math.min(3, revealed + 1))), kit.button('Show all', () => reveal(3)), kit.button('Reset', () => reveal(0)), kit.button('New sample', () => { seed += 1; build(); })),
    status, E('div', { class: 'g-scroll' }, grid),
    cap(C, 'Rows are four places to look; columns are three models. A lamp is lit where the leftovers still show a pattern. Read across a row to see which model clears it.'),
    E('p', { class: 'g-small g-muted' }, 'Footnote: the lamp lights when the largest average leftover in the panel is above 0.08. That is a display threshold for this toy only, not a test: the sampling scatter of a cell average built from about 500 windows is about 0.02, so 0.08 is rarely crossed by chance. Real audits use a calibrated bar; see Significance testing and calibration. The toy models know the true rule inside the positions they read.'));
  build();
}

// ======================= Exhibit 6 =======================
function ex6(m, C) {
  if (!needReal(C, m)) return;
  C.kit.optionTabs(m, [
    { label: 'Option A: A hundred squares each', render: (p) => ex6A(p, C) },
    { label: 'Option B: Bars on the ruler', render: (p) => ex6B(p, C) },
  ]);
}
const NOTE6 = 'Read with care. These are statistical associations across many sites, not mechanisms. A weak pair signal of unknown cause appears in every signature against matched background, and it is included in the purple squares. The analysis is exploratory, with replication in a second cohort. Source: a4_summary.json.';
function spreadToggle(C, onChange) {
  let on = false;
  const b = C.kit.button('What if strength were spread evenly?', () => { on = !on; setPressed(b, on); onChange(on); });
  setPressed(b, false);
  return b;
}
function ex6A(panel, C) {
  const { kit, E, S } = C;
  const G = C.real.g2_share;
  const evenIn = Math.round((100 * G.pairs_inside) / G.pairs_tested);
  const host = E('div', { class: 'g-waffles' });
  const info = E('div', { class: 'g-card-text' }, E('span', { class: 'g-muted' }, 'Point at or tap a grid for its exact numbers.'));
  const evenNote = E('p', { class: 'g-small g-hidden' }, `Spread evenly: ${G.pairs_inside} of the ${G.pairs_tested} tested pairs (${kit.fmt((100 * G.pairs_inside) / G.pairs_tested, 1)}%) lie wholly inside ±2, so equal strength per pair would give ${evenIn} grey square and ${100 - evenIn} purple. Compare with the real grids: pairs near the site are individually much stronger than their number suggests, and most of the total is still further out in three of the four.`);
  const grids = G.rows.map((row) => {
    const svg = box(C, 150, 176, 'g-waffle');
    const rg = S('g'); svg.append(rg);
    for (let p = -15; p <= 15; p++) rg.append(S('rect', { x: 3 + (p + 15) * 4.6, y: 6, width: 4, height: 8, style: { fill: Math.abs(p) <= 2 ? 'var(--muted)' : 'var(--accent)', opacity: p === 0 ? 1 : 0.55 } }));
    rg.append(S('path', { d: `M${3 + 13 * 4.6},18 v4 h${5 * 4.6 - 0.6} v-4`, style: { fill: 'none', stroke: 'var(--muted)' } }));
    const sq = S('g'); svg.append(sq);
    const cells = [];
    for (let i = 0; i < 100; i++) { const r = S('rect', { x: 5 + (i % 10) * 14, y: 30 + Math.floor(i / 10) * 14, width: 12, height: 12, rx: 1.5 }); sq.append(r); cells.push(r); }
    const div = E('div', { class: 'g-waffle-wrap', tabindex: 0 }, svg,
      E('div', { class: 'g-small' }, E('b', {}, row.sig), ` (${row.label})`),
      E('div', { class: 'g-small' }, `${kit.fmt(row.pct_outside, 1)}% beyond ±2; ${kit.fmt(100 - row.pct_outside, 1)}% inside`),
      E('div', { class: 'g-small g-muted' }, `${row.sig_o2} pairs passed the bar, of ${G.pairs_tested} tested`),
      E('div', { class: 'g-small g-muted' }, `${kit.fmt.int(row.n_total)} windows`));
    const show = () => { info.textContent = ''; info.append(E('strong', {}, `${row.sig} (${row.label})`), E('div', {}, `Windows: ${kit.fmt.int(row.n_total)}. Pairs passing the corrected bar: ${row.sig_o2} of ${G.pairs_tested}. Share of their summed G² from pairs reaching beyond ±2: ${kit.fmt(row.pct_outside, 1)}%. Inside ±2: ${kit.fmt(100 - row.pct_outside, 1)}%.`)); };
    div.addEventListener('mouseenter', show); div.addEventListener('focus', show); div.addEventListener('click', show);
    host.append(div);
    return { row, cells };
  });
  function draw(even) {
    grids.forEach(({ row, cells }) => {
      const nIn = even ? evenIn : Math.round(100 - row.pct_outside);
      cells.forEach((c, i) => { c.style.fill = i < nIn ? 'var(--muted)' : 'var(--accent)'; });
    });
    evenNote.classList.toggle('g-hidden', !even);
  }
  panel.append(head(C, spreadToggle(C, draw)), host,
    E('div', { class: 'g-small g-legend' }, E('span', { class: 'g-sw', style: { background: 'var(--muted)' } }), ' pairs within two bases of the site ', E('span', { class: 'g-sw', style: { background: 'var(--accent)' } }), ' pairs reaching beyond two bases. Each grid: share of total pair signal strength (summed G²), not share of pairs and not where along the window.'),
    evenNote, info,
    cap(C, 'Real data: four mutation signatures in tumour genomes from an external cohort. Each grid is the total strength (summed G²) of all pair signals that passed the corrected bar, cut into 100 squares. Purple squares come from pairs with at least one position more than two bases from the mutated site, where a ±2 model cannot look. In three of the four, most of the signal is out there. In the tobacco signature it is just under half.'),
    E('div', { class: 'kit-note' }, NOTE6),
    leftoverFig(C));
  draw(false);
}
function strip(C, n, k, cols, sz = 3, gap = 1) {
  const { S } = C;
  const rows = Math.ceil(n / cols), st = sz + gap;
  const svg = box(C, cols * st, rows * st, 'g-stripsvg');
  svg.style.maxWidth = cols * st * 1.6 + 'px';
  for (let i = 0; i < n; i++) svg.append(S('rect', { x: (i % cols) * st, y: Math.floor(i / cols) * st, width: sz, height: sz, style: i < k ? { fill: 'var(--warn)' } : { fill: 'var(--surface-2)', stroke: 'var(--line)', strokeWidth: 0.3 } }));
  return svg;
}
function leftoverFig(C) {
  const { kit, E } = C;
  const R = C.real.leftovers;
  const wrap = E('div', { class: 'g-leftovers' }, E('h4', { class: 'g-h4' }, 'What two simple in-house models leave behind'));
  R.rows.forEach((r) => {
    const line = (lab, n, k, cols, sz) => E('div', { class: 'g-lo-line' }, E('span', { class: 'g-small g-lo-lab' }, lab), strip(C, n, k, cols, sz, sz > 4 ? 2 : 1), E('span', { class: 'g-small' }, `${k} of ${n}`));
    wrap.append(E('div', { class: 'g-lo-sig' },
      E('div', {}, E('b', {}, r.sig), E('span', { class: 'g-small g-muted' }, ` — ${kit.fmt.int(r.n_audit)} test windows`)),
      E('div', { class: 'g-lo-model' }, E('div', { class: 'g-small' }, E('b', {}, '±2 table'), ' (in-house, same structure as the mutation_motif class)', E('span', { class: 'g-weight' }, ` information available: ${kit.fmt.int(r.pm2_weight)}`)),
        E('div', { class: 'g-lo-group' }, E('span', { class: 'g-small g-muted' }, 'inside its own window:'), line('singles', R.home_singles, r.pm2_home_o1, R.home_singles, 9), line('pairs', R.home_pairs, r.pm2_home_o2, R.home_pairs, 9)),
        E('div', { class: 'g-lo-group' }, E('span', { class: 'g-small g-muted' }, 'over the whole ±15 window:'), line('singles', R.full_singles, r.pm2_full_o1, R.full_singles, 3), line('pairs', R.full_pairs, r.pm2_full_o2, 109, 3))),
      E('div', { class: 'g-lo-model' }, E('div', { class: 'g-small' }, E('b', {}, 'independent-position model'), ' (in-house, same structure as the pmsignature class)', E('span', { class: 'g-weight' }, ` information available: ${kit.fmt.int(r.indep_weight)}`)),
        E('div', { class: 'g-lo-group' }, line('singles', R.full_singles, r.indep_o1, R.full_singles, 3), line('pairs', R.full_pairs, r.indep_o2, 109, 3)))));
  });
  wrap.append(E('div', { class: 'g-small g-muted' }, 'Legend: one small square per test; amber = a leftover pattern that passed the bar. Number only: filled squares are placed at the start of each strip, not at their positions, because positions are not in the summary file.'),
    cap(C, 'Two simple models built in-house, tested for leftovers on about 21,500 held-out windows per signature. Each small square is one test; a filled square is a leftover pattern that passed the bar. Inside its own window the ±2 model leaves almost nothing, as it should. Outside, patterns remain. The independent-position model leaves few single positions and some pairs. These models have the same structure as published tools but are not those tools. Counts depend on how much data there is (the number at the end of each row; see Auditing any model’s blind spots), so do not compare counts between rows with different weights or with other studies.'),
    E('p', { class: 'g-small g-muted' }, 'Source: a4_summary.json (structural_controls). Models fitted on 90% of windows, leftovers tested on the other 10%.'));
  return wrap;
}
function ex6B(panel, C) {
  const { kit, E, S } = C;
  const G = C.real.g2_share, R = C.real.leftovers;
  const evenOut = (100 * (G.pairs_tested - G.pairs_inside)) / G.pairs_tested;
  const RW = 31 * 14;
  const svg = box(C, RW + 140, G.rows.length * 74 + 8, 'g-rulerbars');
  const parts = G.rows.map((row, k) => {
    const y = k * 74 + 4;
    svg.append(txt(C, 0, y + 12, row.sig, { 'font-weight': 700 }), txt(C, 0, y + 25, row.label, { 'font-size': 9.5, fill: 'var(--muted)' }));
    const x0 = 120;
    for (let p = -15; p <= 15; p++) svg.append(S('rect', { x: x0 + (p + 15) * 14 + 0.5, y, width: 13, height: 12, style: Math.abs(p) <= 2 ? { fill: 'var(--muted)', opacity: 0.6 } : { fill: 'var(--accent)', opacity: 0.2 } }));
    svg.append(txt(C, x0 + 15 * 14 + 7, y + 22, '±2', { 'text-anchor': 'middle', 'font-size': 8, fill: 'var(--muted)' }));
    svg.append(txt(C, x0, y + 38, 'share of total pair signal (summed G²)', { 'font-size': 9, fill: 'var(--muted)' }));
    const rIn = S('rect', { x: x0, y: y + 42, height: 18, style: { fill: 'var(--muted)' } });
    const rOut = S('rect', { y: y + 42, height: 18, style: { fill: 'var(--accent)' } });
    const tIn = txt(C, x0 + 3, y + 55, '', { 'font-size': 10, fill: 'var(--bg)', 'font-weight': 700 });
    const tOut = txt(C, x0 + RW - 3, y + 55, '', { 'font-size': 10, fill: 'var(--bg)', 'font-weight': 700, 'text-anchor': 'end' });
    svg.append(rIn, rOut, tIn, tOut);
    return { row, rIn, rOut, tIn, tOut, x0 };
  });
  function draw(even) {
    parts.forEach(({ row, rIn, rOut, tIn, tOut, x0 }) => {
      const out = even ? evenOut : row.pct_outside, wIn = (RW * (100 - out)) / 100;
      rIn.setAttribute('width', wIn.toFixed(1)); rOut.setAttribute('x', (x0 + wIn).toFixed(1)); rOut.setAttribute('width', (RW - wIn).toFixed(1));
      tIn.textContent = wIn > 34 ? kit.fmt(100 - out, 1) + '%' : '';
      tOut.textContent = kit.fmt(out, 1) + '%';
    });
  }
  const tbl = E('table', { class: 'g-matrix g-lo-table' },
    E('thead', {}, E('tr', {}, ...['Signature', 'Test windows', '±2 table: information available', '±2 table inside ±2: singles of 2, pairs of 5', '±2 table over ±15: singles of 28, pairs of 434', 'Independent-position: information available', 'Independent-position: singles of 28', 'Independent-position: pairs of 434'].map((h) => E('th', {}, h)))),
    E('tbody', {}, ...R.rows.map((r) => E('tr', {}, E('th', {}, r.sig), E('td', {}, kit.fmt.int(r.n_audit)), E('td', {}, kit.fmt(r.pm2_weight, 1)), E('td', {}, `${r.pm2_home_o1}, ${r.pm2_home_o2}`), E('td', {}, `${r.pm2_full_o1}, ${r.pm2_full_o2}`), E('td', {}, kit.fmt(r.indep_weight, 1)), E('td', {}, String(r.indep_o1)), E('td', {}, String(r.indep_o2))))));
  panel.append(head(C, spreadToggle(C, draw)), E('div', { class: 'g-fig' }, svg),
    E('p', { class: 'g-small g-muted' }, `The bar is not a map of where the signal sits along the ruler: it is one number per signature. Spread evenly, ${G.pairs_inside} of ${G.pairs_tested} tested pairs lie wholly inside ±2, giving ${kit.fmt(100 - evenOut, 1)}% / ${kit.fmt(evenOut, 1)}%. Pairs passing the bar: ${G.rows.map((r) => `${r.sig} ${r.sig_o2}`).join(', ')}, of ${G.pairs_tested}; windows: ${G.rows.map((r) => `${r.sig} ${kit.fmt.int(r.n_total)}`).join(', ')}.`),
    cap(C, 'Real data: four mutation signatures in tumour genomes from an external cohort. Each bar is the total strength (summed G²) of all pair signals that passed the corrected bar. The purple part comes from pairs with at least one position more than two bases from the mutated site, where a ±2 model cannot look. In three of the four, most of the signal is out there. In the tobacco signature it is just under half.'),
    E('div', { class: 'kit-note' }, NOTE6.replace('purple squares', 'purple part of each bar')),
    E('h4', { class: 'g-h4' }, 'What two simple in-house models leave behind'),
    E('div', { class: 'g-scroll' }, tbl),
    cap(C, 'Two simple models built in-house (the ±2 table has the same structure as the mutation_motif class, the independent-position model the same structure as the pmsignature class), tested for leftovers on about 21,500 held-out windows per signature. Each count is the number of leftover patterns that passed the bar. These models are not the published tools. Counts depend on how much data there is (the information columns; see Auditing any model’s blind spots), so do not compare counts between rows with different weights or with other studies.'),
    E('p', { class: 'g-small g-muted' }, 'Source: a4_summary.json (structural_controls).'));
  draw(false);
}
