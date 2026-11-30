// Section 04-calibration, stage "blind". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; symbol layer added (labels g, scores G², the bar q on Demonstration 2,
// and a short "In symbols" block saying what a gate conditions on).
import { BASES, KIT, Ln, S, T, axis, badgeRow, box, btn, cap, clear, diamond, el, fmtP, getBlind, guard, jit, tabbed } from '../core.js';

// SY = ctx.sym, set in mount() before anything is drawn.
let SY = null;

function blindGrid(panel) {
  const cols = [
    ['Random noise mistaken for signal', 'Large scores produced by chance alone. This is what the bar handles (steps 4 and 5).'],
    ['Background not comparable (e.g. GC content)', 'The background differs from the events in a way that is not the event, such as GC content. See step 2.'],
    ['Event sites differ from controls for a non-biological reason', 'For example, mutations being easier to detect in some sequences than others. No gate here contains event windows, so none can see this. See Demonstration 2.'],
    ['Model badly calibrated', 'A model\'s predictions are systematically too high or too low. See Auditing any model\'s blind spots.'],
    ['Model\'s own fitting noise', 'When the audited model was fitted on part of the same data, its estimation noise can look like signal. See Auditing any model\'s blind spots.'],
  ];
  const rows = [
    ['Control versus control', 'sees sees blind na na', '2/19 and 1/19; 0/17 and 0/17', 'One set of matched control windows is labelled as events and compared with the other controls. It never contains a mutated site, so it cannot detect anything that distinguishes mutated sites from controls for non-mechanistic reasons.'],
    ['Unmatched background (built to fail)', 'sees sees blind na na', '10/10', 'The background is deliberately not matched for GC content. It shows that a gate can fail when the background is not comparable.'],
    ['Outcomes simulated from the model\'s predictions', 'sees na na blind blind', 'passed', 'Outcomes are simulated from the model\'s own predictions, so calibration is perfect by construction. It checks the shuffling, not what happens when the model is badly calibrated.'],
    ['Predictions bent out of calibration first', 'sees na na sees blind', '0–1 of 20 in each of four germline runs', 'Predictions are bent out of calibration before outcomes are simulated. It uses a fixed prediction vector, so it cannot see the noise that comes from fitting the model.'],
    ['Model refitted in every null run', 'sees na na na sees', '5/20 at order 1: did not pass', 'The model is refitted inside every null run, so its own fitting noise is included. 5 of 20 runs raised a false alarm for single positions; the recorded numbers match a hard-coded branch of the script.'],
  ];
  const ICON = { sees: '● sees', blind: '○ cannot see', na: '—' };
  const detail = el('div', { class: 'c04-detail' }, 'Click a row or a column heading.');
  const table = el('table', { class: 'c04-grid9' });
  const head = el('tr', {}, el('th', { class: 'row', style: { cursor: 'default' } }, 'Gate'));
  cols.forEach(([c, d], j) => { const th = el('th', { class: 'col' }, c); th.addEventListener('click', () => { mark(-1, j); detail.textContent = `${c}: ${d}`; }); head.append(th); });
  head.append(el('th', { class: 'col', style: { cursor: 'default' } }, 'Real result'));
  const body = el('tbody');
  const cells = rows.map(([name, v, res, desc], i) => {
    const th = el('th', { class: 'row' }, name); th.addEventListener('click', () => { mark(i, -1); detail.textContent = `${name}. ${desc} Result: ${res}.`; });
    const tds = v.split(' ').map((k, j) => el('td', { class: k, 'data-col': j }, ICON[k]));
    body.append(el('tr', {}, th, tds, el('td', { class: 'res' }, res)));
    return [th, ...tds];
  });
  table.append(el('thead', {}, head), body);
  function mark(ri, cj) { cells.forEach((rw, i) => rw.forEach((c, j) => c.classList.toggle('is-sel', i === ri || (j > 0 && j - 1 === cj)))); }
  const fade = btn('Show only what is unseen', () => { const on = !table.classList.contains('fade-seen'); table.classList.toggle('fade-seen', on); fade.setAttribute('aria-pressed', on ? 'true' : 'false'); cells.forEach((rw) => rw.forEach((c, j) => { if (j === 3) c.classList.toggle('colnone', on); })); });
  panel.append(el('div', { class: 'kit-row' }, fade), el('div', { class: 'c04-tablewrap', style: { maxHeight: 'none' } }, table), detail,
    cap('Each row is a kind of signal-free test the project ran; each column is a way a result could be wrong. No gate covers every column, and the third column is covered by none of them.'),
    el('p', { class: 'c04-src' }, 'Cell contents follow docs/interim_audit.md: steer 3, steer 6, a later pass on the calibration gate\'s fixed prediction vector, and steer 17.'));
}

function blindToy(panel) {
  const B = getBlind();
  let ran = false, reveal = false;
  const sv = box(720, 470, 'A gate that passes while the scan is wrong'), live = el('p', { class: 'c04-live' });
  panel.append(badgeRow(), el('div', { class: 'kit-row' }, btn('Run both', () => { ran = true; draw(); }), btn('Reveal how events were collected', () => { reveal = !reveal; draw(); }), btn('Reset', () => { ran = false; reveal = false; draw(); })), sv, live,
    cap(`Toy data (seed ${B.seed}). The gate compares controls with controls and passes; the scan compares events with controls and reports a hit. The hit is not noise, but it comes from how the events were collected, not from biology, and the gate could not have warned us because it never saw an event. This shows a possibility the gates leave open; it is not a finding about the project's hits.`));
  function group(x, y, title, bases, cls) {
    sv.append(T(x, y - 8, title, cls), S('rect', { x: x - 4, y: y - 2, width: 158, height: 158, rx: 8, class: 'f-none s-line' }));
    bases.forEach((b, i) => sv.append(S('circle', { cx: x + 8 + (i % 10) * 15, cy: y + 10 + Math.floor(i / 10) * 15, r: 5.5, style: { fill: KIT.baseColor(BASES[b]) } })));
    const g = bases.filter((b) => b === 2).length; sv.append(T(x, y + 172, `G: ${g} of ${bases.length}`, 't-s t-mut'));
  }
  const top = Math.max(20, 2 * Math.ceil(Math.max(B.gate.rn.obs[0], B.scan.rn.obs[0], ...B.gate.rn.maxima, ...B.scan.rn.maxima) / 2));
  function lane(y, title, res, g1, g0) {
    const sx = axis(sv, 160, 690, y + 14, 0, top, top / 10);
    sv.append(T(10, y - 9, title, 't-s')); // above the lane, clear of the grey dots (it used to overlap them)
    SY.tag(sv, 10, y - 27, [{ k: 'g' }, ` = 1: ${g1};  `, { k: 'g' }, ` = 0: ${g0}`]);
    if (!ran) return;
    res.rn.maxima.forEach((v, r) => sv.append(S('circle', { cx: sx(v), cy: y + (jit(r) - 0.5) * 12, r: 1.8, class: 'f-mut', 'fill-opacity': 0.5 })));
    sv.append(SY.mark(Ln(sx(res.bar), y - 12, sx(res.bar), y + 14, 'c04-barline'), 'q'), SY.mark(diamond(sx(res.rn.obs[0]), y, 7, 'f-acc s-ink', { 'stroke-width': 1 }), 'G2'),
      T(10, y + 20, res.p <= 0.05 ? `hit, p = ${fmtP(res.p)}` : `pass, p = ${fmtP(res.p)}`, res.p <= 0.05 ? 't-s t-bad' : 't-s t-good'));
    SY.tag(sv, sx(res.bar) - 4, y - 8, 'q', { anchor: 'end', fs: 13 });
  }
  function draw() {
    clear(sv);
    const ox = reveal ? 150 : 0;
    if (reveal) {
      const g = B.cand.filter((c) => c.b === 2).length;
      sv.append(T(10, 30, `all candidate sites: ${B.cand.length}`, 't-s'), T(10, 46, `(G at ${g} of them)`, 't-s t-mut'), S('path', { d: 'M20 70h100l-38 46v40l-24 12v-52z', class: 'f-none s-warn', 'stroke-width': 2 }),
        T(10, 196, 'kept as an event:', 't-s t-warn'), T(10, 212, '90% if G, 50% otherwise', 't-s t-warn'), T(10, 228, 'first 100 kept', 't-s t-mut'));
    }
    const w = reveal ? 175 : 230;
    group(10 + ox, 40, 'events', B.events, 't-acc');
    group(10 + ox + w, 40, 'controls 1', B.c1, 't-mut');
    group(10 + ox + 2 * w, 40, 'controls 2', B.c2, 't-mut');
    lane(300, 'Gate: controls 1 against controls 2', B.gate, 'controls 1', 'controls 2');
    lane(380, 'Scan: events against controls 1 + 2', B.scan, 'events', 'controls 1 + 2');
    sv.append(T(160, 440, 'score (G²) at one position; grey = 199 shuffles; diamond = real labels; teal = bar', 't-s t-mut'));
    live.textContent = ran ? `Gate: adjusted p ${fmtP(B.gate.p)} (${B.gate.p > 0.05 ? 'passes' : 'raises an alarm'}). Scan: adjusted p ${fmtP(B.scan.p)} (${B.scan.p <= 0.05 ? 'reports a hit' : 'no hit'}).${B.ok ? '' : ' Warning: no seed from 77 to 86 gave the intended pass-and-hit pair.'}` : 'Press "Run both".';
  }
  draw();
}

function exBlind(node) {
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: gate against fault grid', render: blindGrid },
    { label: 'Demonstration 2: a gate that passes while the scan is wrong', render: blindToy },
  ]);
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('A gate estimates the chance of any hit when the labels ', m.inline(m.i('g', 'g')),
      ' are exchangeable by construction: both groups are controls, so swapping labels changes nothing. No event window enters that condition, so it says nothing about a systematic difference between event and background windows.'),
    math: m.math(m.i('P'), m.paren(m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), m.sym('G2', { sub: 't' }), m.o('>'), m.i('q', 'q'), m.space(0.4), m.o('∣'), m.space(0.4),
      m.text('labels'), m.space(0.3), m.i('g', 'g'), m.space(0.3), m.text('exchangeable')), m.o('≈'), m.i('α', 'alpha')),
    source: 'expanded from Methods, "Stratified Westfall–Young max-T calibration and GPD tail" (the largest score and the bar) and the noise-only control screens in Results; the condition is written out here',
    legend: [
      { key: 'g', where: 'the two groups named above each lane in Demonstration 2: the gate compares controls with controls, the scan events with controls.' },
      { key: 'G2', sub: ['t'], where: 'the diamonds (the toy has one position, so one score per lane).' },
      { key: 'F', where: 'just one position in this toy.' },
      { key: 'q', where: 'the teal bar in each lane.' },
      { key: 'alpha', where: 'not drawn: 0.05. The gate passes because its p-value is above it.' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exBlind);
}
