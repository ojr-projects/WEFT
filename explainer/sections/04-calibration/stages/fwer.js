// Section 04-calibration, stage "fwer". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; symbol tags and marks added (DEV.md, "symbols.js").
import { KIT, Ln, S, T, axis, badgeRow, box, btn, cap, clear, el, f1, getNull, guard, tabbed, tile, tog } from '../core.js';

// SY = ctx.sym, FM = the formula block; LIVE = what the "Step by step" numbers follow (the 100 worlds once built, the slider's bar).
let SY = null, FM = null;
// Draw a symbol tag. A plain text part that starts with a space loses that space after a coloured glyph in the SVG renderer
// (G²_t with -> "G²_twith"), so a leading space becomes an en space (a no-break space is too narrow after an italic glyph).
const symTag = (svg, x, y, parts, opts) => SY.tag(svg, x, y, Array.isArray(parts) ? parts.map((p) => (typeof p === 'string' ? p.replace(/^ /, String.fromCharCode(0x2002)) : p)) : parts, opts);
const LIVE = { D: null, b: null };
const N_SHAPES = 28, ALPHA = 0.05;
// q for the bar from the largest scores, q₁ for the single-shape bar
const qTag = (single) => (single ? { k: 'q', sub: '1' } : { k: 'q' });

function liveSteps() {
  const m = SY.m, D = LIVE.D;
  const q1 = () => m.sym('q', { sub: ['1'] }), q = () => m.i('q', 'q'), al = () => m.n('0.05', 'alpha'), nN = () => m.n(String(N_SHAPES), 'n');
  const ind = 1 - (1 - ALPHA) ** N_SHAPES;
  const steps = [
    { note: `If the n = ${N_SHAPES} tests were independent, each held at α = 0.05 by the single-shape bar, the chance that a noise-only scan reports something would be:`,
      math: m.math(m.n('1'), m.o('−'), m.sup(m.paren(m.n('1'), m.o('−'), al()), nN()), m.o('='), m.n('1'), m.o('−'), m.sup(m.n('0.95'), nN()), m.o('='), m.n(ind.toFixed(3))) },
  ];
  if (!D) {
    steps.push({ note: 'Press "Generate the 100 worlds" in Demonstration 1, or open Demonstration 2 or 3, to see what the toy noise-only scans actually give.' });
    return steps;
  }
  const cs = D.maxObs.filter((v) => v > D.singleBar).length, cm = D.maxObs.filter((v) => v > D.maxBar).length;
  const est = (bar, c) => m.math(m.text('share of scans with'), m.space(0.4), m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), m.sym('G2', { sub: 't' }), m.o('>'), bar,
    m.o('='), m.frac(m.n(String(c)), m.n('100')), m.o('='), m.n((c / 100).toFixed(2)));
  steps.push({ note: `What the 100 toy noise-only scans actually gave. Single-shape bar q₁ = ${f1(D.singleBar)}: ${cs} of 100 reported something (the formula above, which ignores that pairs share positions, says ${Math.round(ind * 100)}).`,
    math: est(m.row(q1(), m.o('='), m.n(f1(D.singleBar), 'q')), cs) });
  steps.push({ note: `The same scans with the bar from the largest scores, q = ${f1(D.maxBar)}: ${cm} of 100. This share estimates the FWER; anything from about 1 to 10 in 100 is consistent with 0.05.`,
    math: est(m.row(q(), m.o('='), m.n(f1(D.maxBar), 'q')), cm) });
  if (LIVE.b != null) {
    const c = D.maxObs.filter((v) => v > LIVE.b).length;
    steps.push({ note: `At the bar you set in Demonstration 2, ${LIVE.b.toFixed(1)}: ${c} of 100 scans.`, math: est(m.n(LIVE.b.toFixed(1), 'q'), c) });
  }
  return steps;
}
function refresh() { if (FM) FM.set({ expanded: liveSteps() }); }
function haveNull(D) { if (LIVE.D !== D) { LIVE.D = D; refresh(); } }

function fwerGrid(panel) {
  const st = { which: 0, shown: 0, sel: -1, D: null };
  const sv = box(720, 360, '100 noise-only scans'), detail = el('div', { class: 'c04-detail' }, 'Tap a square after generating to see its 28 scores.');
  const tg = tog(['Bar for one shape tested alone', 'Bar from the largest scores'], (i) => { st.which = i; draw(); }, 0);
  const genB = btn('Generate the 100 worlds', async () => {
    genB.disabled = true; genB.textContent = 'Building 100 toy worlds…';
    st.D = await getNull(); genB.textContent = 'Generated';
    haveNull(st.D);
    let row = 0; const step = () => { row++; st.shown = row * 10; draw(); if (row < 10 && !KIT.reducedMotion()) setTimeout(step, 70); else { st.shown = 100; draw(); } };
    step();
  });
  panel.append(badgeRow(), tg.el, el('div', { class: 'kit-row' }, genB), sv, detail,
    cap('Toy data. Each square is a whole scan of 28 pairs in a world with no signal; red with a cross means it reported at least one hit. With the single-shape bar most scans cry wolf; with the bar from the largest scores about 1 in 20 do (anything from about 1 to 10 is normal). This counts scans, not shapes. To keep it fast, the bar was learned by shuffling the first world and reused for the others, which have the same size and make-up; the real method shuffles each dataset.'));
  const g = S('g'); sv.append(g);
  function draw() {
    clear(g);
    const D = st.D, bar = D ? (st.which ? D.maxBar : D.singleBar) : null;
    let red = 0, tot = 0;
    for (let w = 0; w < 100; w++) {
      const x = 10 + (w % 10) * 34, y = 10 + Math.floor(w / 10) * 34;
      if (!D || w >= st.shown) { g.append(S('rect', { x, y, width: 30, height: 30, rx: 3, class: 'c04-quiet', 'stroke-dasharray': '2 2' })); continue; }
      const o = D.obs[w], k = o.filter((v) => v > bar).length; tot += k; if (k) red++;
      const sq = S('rect', { x, y, width: 30, height: 30, rx: 3, class: (k ? 'c04-alarm' : 'c04-quiet') + ' c04-click', style: w === st.sel ? { strokeWidth: '3px', stroke: 'var(--ink)' } : null });
      sq.addEventListener('click', () => { st.sel = w; draw(); });
      g.append(sq);
      o.forEach((v) => g.append(SY.mark(Ln(x + 2 + Math.min(v, 35) / 35 * 26, y + 11, x + 2 + Math.min(v, 35) / 35 * 26, y + 21, v > bar ? 's-bad' : 's-mut', { 'stroke-width': v > bar ? 1.6 : 0.8, 'pointer-events': 'none' }), 'G2')));
      g.append(SY.mark(Ln(x + 2 + Math.min(bar, 35) / 35 * 26, y + 4, x + 2 + Math.min(bar, 35) / 35 * 26, y + 27, 's-acc2', { 'stroke-width': 1.2, 'pointer-events': 'none' }), 'q'));
      g.append(T(x + 25, y + 10, k ? '×' : '✓', k ? 't-s t-bad' : 't-s t-good', { 'text-anchor': 'middle', 'pointer-events': 'none' }));
    }
    if (D) {
      g.append(T(370, 60, `${red} of ${st.shown}`, 't-xl'), T(370, 84, 'scans report at least one hit', ''), T(370, 116, `${tot} false hits in total`, 't-mut'),
        SY.mark(T(370, 160, `bar in use: ${f1(bar)}`, 't-acc2'), 'q'), T(370, 182, st.which ? '(95th percentile of the 299 largest scores)' : '(95th percentile of all single noise scores)', 't-s t-mut'),
        T(370, 230, 'Inside each square: 28 ticks = the world\'s 28', 't-s t-mut'), T(370, 246, 'scores on a 0–35 scale; teal line = the bar.', 't-s t-mut'));
      const qq = qTag(!st.which);
      symTag(g, 370, 280, ['tick: ', { k: 'G2', sub: 't' }, ' for one shape ', { k: 't' }, ' · teal line: ', qq], { parent: g });
      symTag(g, 370, 302, ['red square: max ', { k: 'G2', sub: 't' }, ' > ', qq, ' in that scan'], { parent: g });
      if (st.which) symTag(g, 370, 324, ['share of red squares ≈ FWER ≤ ', { k: 'alpha' }, ' = 0.05'], { parent: g });
      else symTag(g, 370, 324, ['if the ', { k: 'n' }, ' = 28 were independent: 1 − (1 − ', { k: 'alpha' }, ')', { k: 'n', t: '²⁸' }, ' ≈ 0.76'], { parent: g });
    } else g.append(T(370, 60, 'Press "Generate the 100 worlds".', 't-mut'));
    if (D && st.sel >= 0) {
      const o = D.obs[st.sel], over = [];
      o.forEach((v, k) => { if (v > bar) over.push(`(${D.names[k]}) ${f1(v)}`); });
      const ds = box(720, 60, 'Scores of one world');
      const sx = axis(ds, 20, 700, 34, 0, 35, 5);
      o.forEach((v) => ds.append(SY.mark(Ln(sx(Math.min(v, 35)), 10, sx(Math.min(v, 35)), 32, v > bar ? 's-bad' : 's-mut', { 'stroke-width': 2 }), 'G2')));
      ds.append(SY.mark(Ln(sx(Math.min(bar, 35)), 4, sx(Math.min(bar, 35)), 34, 'c04-barline'), 'q'));
      clear(detail); detail.append(el('div', {}, `World ${st.sel + 1}: ${over.length ? 'pairs above the bar: ' + over.join(', ') : 'no pair above the bar.'}`), ds);
    }
  }
  draw();
}

function fwerCurve(panel) {
  const pr = el('p', { class: 'c04-progress' }, 'Building 100 toy worlds…'); panel.append(pr);
  getNull().then((D) => {
    pr.remove();
    haveNull(D);
    let b = D.maxBar;
    const sv = box(720, 300, 'Number of noise-only scans with any score above the bar'), gridSv = box(360, 180, 'The 100 scans');
    const readout = el('p', { class: 'c04-live' });
    const sl = KIT.slider({ label: 'Bar', min: 10, max: 35, step: 0.1, value: +b.toFixed(1), format: (v) => (+v).toFixed(1), onInput: (v) => { b = v; draw(); } });
    const sLab = sl.el.querySelector('label'); if (sLab) SY.mark(sLab, 'q');
    panel.append(badgeRow('Drag the bar on the chart or use the slider.'), sl.el, sv, readout, el('div', { style: { maxWidth: '440px' } }, gridSv),
      cap('Toy data. Drag the bar: the curve counts the noise-only scans (of 100) that would report something. The bar from the largest scores is where the curve meets 5. It was learned once from the first world, as in Demonstration 1.'));
    const sx = (v) => 60 + (v - 10) / 25 * 640, sy = (n) => 260 - n / 100 * 240;
    const count = (bb) => D.maxObs.filter((m) => m > bb).length;
    let d = ''; for (let v = 10; v <= 35.0001; v += 0.05) { const c = count(v); d += (d ? 'L' : 'M') + `${sx(v).toFixed(1)} ${sy(c).toFixed(1)}`; }
    axis(sv, 60, 700, 262, 10, 35, 5, 'bar position (score)');
    for (let n = 0; n <= 100; n += 20) sv.append(Ln(56, sy(n), 700, sy(n), 'c04-grid'), T(52, sy(n) + 4, String(n), 't-s t-mut', { 'text-anchor': 'end' }));
    sv.append(T(60, 14, 'scans (of 100) with at least one score above the bar', 't-s t-mut'), S('path', { d, class: 'f-none s-ink', 'stroke-width': 2 }),
      SY.mark(Ln(60, sy(5), 700, sy(5), 's-warn', { 'stroke-dasharray': '5 4', 'stroke-width': 1.5 }), 'alpha'), T(696, sy(5) - 4, '5 of 100', 't-s t-warn', { 'text-anchor': 'end' }));
    symTag(sv, 700, 14, ['curve: scans with max ', { k: 'G2', sub: 't' }, ' > ', { k: 'q' }], { anchor: 'end' });
    symTag(sv, 640, sy(5) - 4, [{ k: 'alpha' }, ' × 100 ='], { anchor: 'end' });
    [[D.singleBar, 'single-shape bar', true], [D.maxBar, 'bar from largest scores', false]].forEach(([v, n, one], i) => {
      sv.append(SY.mark(Ln(sx(v), 256, sx(v), 268, 's-acc2', { 'stroke-width': 3 }), 'q'), Ln(sx(v), 40 + i * 16, sx(v), 256, 's-acc2', { 'stroke-dasharray': '1 3' }), T(sx(v) + 4, 36 + i * 16, n, 't-s t-acc2'));
      symTag(sv, sx(v) - 4, 36 + i * 16, [qTag(one)], { anchor: 'end' });
    });
    const hG = S('g'); sv.append(hG);
    const pick = (e) => { const ctm = sv.getScreenCTM(); if (!ctm) return; const pt = sv.createSVGPoint(); pt.x = e.clientX; pt.y = e.clientY; const x = pt.matrixTransform(ctm.inverse()).x; b = Math.max(10, Math.min(35, 10 + (x - 60) / 640 * 25)); sl.set(+b.toFixed(1)); draw(); };
    sv.addEventListener('pointerdown', (e) => { pick(e); try { sv.setPointerCapture(e.pointerId); } catch (_) { /* ignore */ } });
    sv.addEventListener('pointermove', (e) => { if (e.buttons) pick(e); });
    function draw() {
      clear(hG); clear(gridSv);
      const c = count(b);
      hG.append(SY.mark(Ln(sx(b), 20, sx(b), 262, 'c04-barline'), 'q'), S('circle', { cx: sx(b), cy: sy(c), r: 6, class: 'f-acc2' }), T(sx(b) + 8, sy(c) - 8, String(c), 't-l t-acc2'));
      for (let w = 0; w < 100; w++) gridSv.append(S('rect', { x: 6 + (w % 20) * 17.4, y: 6 + Math.floor(w / 20) * 17.4, width: 15, height: 15, rx: 2, class: D.maxObs[w] > b ? 'c04-alarm' : 'c04-quiet' }));
      gridSv.setAttribute('viewBox', '0 0 360 96');
      readout.textContent = `Bar at ${b.toFixed(1)}: ${c} of 100 noise-only scans report something. Single-shape bar ${f1(D.singleBar)}; bar from the largest scores ${f1(D.maxBar)}.`;
      LIVE.b = b; refresh();
    }
    draw();
  });
}

function fwerLights(panel) {
  const pr = el('p', { class: 'c04-progress' }, 'Building 100 toy worlds…'); panel.append(pr);
  getNull().then((D) => {
    pr.remove();
    haveNull(D);
    let w = -1, seen = 0, lit = 0, big = 0;
    const sv = box(720, 240, 'Lights for one world'), live = el('p', { class: 'c04-live' });
    panel.append(badgeRow(), el('div', { class: 'kit-row' }, btn('Next world', () => next(1)), btn('Run all 100', () => next(100 - seen)), btn('Reset', () => { w = -1; seen = 0; lit = 0; big = 0; draw(); })), sv, live,
      cap(`Toy data. Each small light is one pair, lit if its score beats the single-shape bar (${f1(D.singleBar)}). Each is wrong only about 1 time in 20, but with 28 of them the big light, "the scan said something", is on most of the time.`));
    function next(n) { for (let i = 0; i < n && seen < 100; i++) { w = seen; seen++; const k = D.obs[w].filter((v) => v > D.singleBar).length; lit += k; if (k) big++; } draw(); }
    function draw() {
      clear(sv);
      sv.append(T(20, 24, w < 0 ? 'Press "Next world".' : `World ${w + 1}: one light per pair`, 't-s t-mut'));
      symTag(sv, 490, 24, ['lit: ', { k: 'G2', sub: 't' }, ' > ', qTag(true)], { anchor: 'end' });
      for (let k = 0; k < 28; k++) {
        const on = w >= 0 && D.obs[w][k] > D.singleBar, x = 30 + (k % 14) * 34, y = 56 + Math.floor(k / 14) * 40;
        sv.append(SY.mark(S('circle', { cx: x, cy: y, r: 11, class: on ? 'f-bad' : 'c04-quiet' }), 't'));
        if (on) sv.append(T(x, y + 4, '×', 't-tile', { 'text-anchor': 'middle' }));
        if (w >= 0) sv.append(T(x, y + 24, D.names[k], 't-s t-mut', { 'text-anchor': 'middle', 'font-size': 7 }));
      }
      const any = w >= 0 && D.obs[w].some((v) => v > D.singleBar);
      sv.append(S('circle', { cx: 600, cy: 80, r: 44, class: any ? 'f-bad' : 'c04-quiet' }), T(600, 86, any ? '× something' : 'quiet', any ? 't-tile' : 't-s t-mut', { 'text-anchor': 'middle' }), T(600, 144, 'the scan said something', 't-s t-mut', { 'text-anchor': 'middle' }));
      symTag(sv, 600, 164, ['max ', { k: 'G2', sub: 't' }, ' > ', qTag(true)], { anchor: 'middle' });
      sv.append(T(20, 190, `Worlds seen: ${seen}.  Small lights lit: ${lit} of ${28 * seen}${seen ? ` (${KIT.fmt.pct(lit / (28 * seen))})` : ''}.`, ''), T(20, 214, `Big light lit: ${big} of ${seen}${seen ? ` (${KIT.fmt.pct(big / seen)})` : ''}.`, 't-bad'));
      live.textContent = seen ? `Per pair, about ${KIT.fmt.pct(lit / (28 * seen))} of lights are lit. Per scan, ${KIT.fmt.pct(big / seen)}.` : '';
    }
    draw();
  });
}

function exFwer(node) {
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: a hundred noise-only scans', render: fwerGrid },
    { label: 'Demonstration 2: slide the bar', render: fwerCurve },
    { label: 'Demonstration 3: per-shape versus per-scan lights', render: fwerLights },
  ]);
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const G = () => m.sym('G2', { sub: 't' }), q = () => m.i('q', 'q'), q1 = () => m.sym('q', { sub: ['1'] }), al = () => m.i('α', 'alpha');
  const maxG = () => m.row(m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), G());
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('Scan data with no signal, so every hit is false. The scan reports a false hit exactly when its largest score clears the bar ', m.inline(q()),
      '. The single-shape bar ', m.inline(q1()), ' instead holds each shape on its own to ', m.inline(al()), ', and the chance of some false hit grows with the number of shapes ', m.inline(m.i('n', 'n')), '.'),
    math: [
      m.math(m.up('FWER'), m.o('='), m.up('P'), m.paren(m.text('at least one false hit')), m.o('='), m.up('P'), m.paren(maxG(), m.o('>'), q()), m.o('≤'), al()),
      m.math(m.up('P'), m.paren(G(), m.o('>'), q1()), m.o('='), al(), m.space(2), m.text('but'), m.space(1),
        m.up('P'), m.paren(m.text('some'), m.space(0.3), G(), m.o('>'), q1()), m.o('='), m.n('1'), m.o('−'), m.sup(m.paren(m.n('1'), m.o('−'), al()), m.i('n', 'n')), m.space(0.6), m.text('if independent')),
    ],
    source: 'Methods, "Stratified Westfall–Young max-T calibration and GPD tail", state only the aim (control FWER across correlated tests, without assuming independence). Both lines are expanded from that aim; q, q₁ and the independence line are ours',
    legend: [
      { key: 'G2', sub: ['t'], where: 'the ticks in each square (1); one small light (3).' },
      { key: 't', where: 'one tick (1), one small light (3).' },
      { key: 'F', where: 'one square: all 28 pairs of one scan (1); the 28 small lights (3).' },
      { key: 'n', where: '28 in this toy (378 in the real pair scans); in the last tag beside the squares (1).' },
      { key: 'q', where: 'the teal line, with "Bar from the largest scores" chosen (1); the slider and the vertical line (2).' },
      { key: 'q', sub: ['1'], means: 'for one shape tested alone: 95% of all single noise scores fall below it, so each shape alone is wrong 1 time in 20.', where: 'the teal line with "Bar for one shape tested alone" chosen (1); the "single-shape bar" mark (2); the bar for the lights (3).' },
      { key: 'alpha', where: 'the dashed "5 of 100" line (2).' },
    ],
  });
  refresh();
  guard(tabbed(body.querySelector('.c04-mount')), exFwer);
}
