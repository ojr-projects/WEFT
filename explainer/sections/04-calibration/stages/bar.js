// Section 04-calibration, stage "bar". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js. This stage is also the worked example of the symbol layer (DEV.md):
// barPile() and barRanked() tag and mark their pictures, mount() builds the "In symbols" block, and each draw() refreshes its live
// steps (the last demonstration drawn sets the R they use).
import { KIT, Ln, RS, S, T, axis, badgeRow, barOf, box, btn, cap, clear, cntGE, diamond, el, f1, fmtP, getM, guard, jit, pAdjMax, pairName, progressInto, quantile, tabbed, tog, withReal } from '../core.js';

// SY = ctx.sym and FM = the formula block ({el, set}); both set in mount() before anything is drawn.
let SY = null, FM = null;
// Draw a symbol tag. A plain text part that starts with a space loses that space after a coloured glyph in the SVG renderer
// (G²_t with -> "G²_twith"), so a leading space becomes an en space (a no-break space is too narrow after an italic glyph).
const symTag = (svg, x, y, parts, opts) => SY.tag(svg, x, y, Array.isArray(parts) ? parts.map((p) => (typeof p === 'string' ? p.replace(/^ /, String.fromCharCode(0x2002)) : p)) : parts, opts);

/** The live "Step by step" items: one shape's adjusted p-value and the bar, both at the current number of shuffles R. */
function liveSteps(R, name, v, c, bar) {
  const m = SY.m, k = Math.floor(0.05 * (R + 1));
  const Rn = (s) => m.n(String(s), 'R'), G = m.sym('G2', { sub: 't' });
  return [
    { note: `For the pair (${name}), with R = ${R} shuffles. Its real score, and how many shuffles had a largest score at least that big:`,
      math: [m.math(G, m.o('='), m.n(f1(v), 'G2'), m.space(1.5), m.sum(m.row(m.i('r', 'r'), m.o('='), m.n('1')), m.i('R', 'R')), m.ind(m.sym('M', { psup: 'r' }), m.o('≥'), m.sym('G2', { sub: 't' })), m.o('='), m.n(String(c))),
        m.math(m.sym('padj'), m.paren(m.i('t', 't')), m.o('='), m.frac(m.row(m.n('1'), m.o('+'), m.n(String(c))), m.row(Rn(R), m.o('+'), m.n('1'))), m.o('='), m.n(fmtP((c + 1) / (R + 1)), 'padj'))] },
    { note: `The bar at R = ${R}: count down the sorted largest scores to the ⌊α(R + 1)⌋-th one.`,
      math: m.math(m.floor(m.i('α', 'alpha'), m.paren(Rn(R), m.o('+'), m.n('1'))), m.o('='), m.floor(m.n('0.05', 'alpha'), m.o('×'), m.n(String(R + 1))), m.o('='), m.n(String(k)),
        m.space(1.5), m.i('q', 'q'), m.o('='), m.n(bar == null ? '–' : f1(bar), 'q')) },
    { note: 'Every shape in the scan is judged against the same pile, so this one bar holds for all of them at once.',
      math: m.math(m.text('hit'), m.space(0.6), m.o('⇔'), m.space(0.6), m.sym('padj'), m.paren(m.i('t', 't')), m.o('≤'), m.i('α', 'alpha'), m.space(0.6), m.o('⇔'), m.space(0.6), m.sym('G2', { sub: 't' }), m.o('>'), m.i('q', 'q')) },
  ];
}

function barPile(panel) {
  const M = getM(), run = M.run, obs = run.obs, names = M.sc.names;
  const st = { R: 999, shown: 0, showBar: false, sel: -1, timer: null };
  const sv = box(720, 412, 'Pile of largest scores and the bar'), live = el('p', { class: 'c04-live' }), arith = el('p', { class: 'c04-live' });
  const stepBox = el('div');
  const rT = tog(RS.map(String), (i) => { stop(); st.R = RS[i]; st.shown = st.R; st.showBar = true; draw(); }, 4, 'Number of shuffles');
  panel.append(badgeRow('Click a diamond to see its adjusted p-value worked out.'), stepBox, rT.el,
    el('div', { class: 'kit-row' }, btn('Run', () => fill()), btn('Reset', () => sp.go(0))), sv, live, arith,
    cap('Toy data, 28 pairs. Upper pile: the largest score of each shuffle. Lower hump: every single noise score. The diamonds between the dashed line and the bar beat 95% of single noise scores, yet sit well inside the pile of largest ones.'));
  const sx = (v) => 50 + Math.min(v, 70) / 70 * 650;
  axis(sv, 50, 700, 386, 0, 70, 10, 'score (G²)');
  sv.append(T(50, 30, 'the real scores (28 pairs)', 't-s t-acc'), T(50, 104, 'largest score in each shuffle', 't-s t-mut'), T(700, 350, 'lower hump: every noise score of every shape', 't-s t-mut', { 'text-anchor': 'end' }));
  const g = S('g'); sv.append(g);
  // symbols: the "Number of shuffles" label is R; static tags for the two rows of the picture.
  // The M tag sits under its label, left of the dashed line, where the left tail of the pile is low.
  const rLab = rT.el.querySelector('label'); if (rLab) SY.mark(rLab, 'R');
  symTag(sv, 700, 30, [{ k: 'G2', sub: 't' }, ', one per shape ', { k: 't' }, ' in ', { k: 'F' }], { anchor: 'end' });
  symTag(sv, 50, 130, [{ k: 'M', psup: 'r' }, ', ', { k: 'r' }, ' = 1 … ', { k: 'R' }]);
  const singleCache = {};
  const single = (R) => { if (singleCache[R] == null) { const all = []; for (let r = 0; r < R; r++) run.rows[r].forEach((v) => all.push(v)); singleCache[R] = quantile(all, 0.95); } return singleCache[R]; };
  function draw() {
    clear(g);
    const R = st.R, n = st.shown, sb = single(R), bar = barOf(run.maxima, R);
    const h = new Array(70).fill(0); for (let r = 0; r < R; r++) run.rows[r].forEach((v) => { h[Math.min(69, Math.floor(v))]++; });
    const hTop = Math.max(1, ...h);
    h.forEach((c, b) => { if (c) g.append(S('rect', { x: sx(b), y: 370 - c / hTop * 62, width: sx(1) - sx(0) - 0.6, height: c / hTop * 62, class: 'f-mut', 'fill-opacity': 0.35 })); });
    g.append(Ln(sx(sb), 110, sx(sb), 380, 'c04-dash'), T(sx(sb) - 4, 299, 'bar for one shape alone', 't-s t-mut', { 'text-anchor': 'end' }));
    if (n > 0) {
      const full = new Array(140).fill(0); for (let r = 0; r < R; r++) full[Math.min(139, Math.floor(run.maxima[r] / 0.5))]++;
      const cnt = new Array(140).fill(0); for (let r = 0; r < n; r++) cnt[Math.min(139, Math.floor(run.maxima[r] / 0.5))]++;
      const topM = Math.max(1, ...full), bw = sx(0.5) - sx(0);
      if (R >= 499) cnt.forEach((c, b) => { if (c) g.append(SY.mark(S('rect', { x: sx(b * 0.5), y: 284 - c / topM * 166, width: bw - 0.4, height: c / topM * 166, class: 'f-mut' }), 'M')); });
      else {
        const rad = R <= 19 ? 4 : R <= 99 ? 2.6 : 1.9, dy = Math.min(2 * rad, 166 / topM), seen = new Array(140).fill(0);
        for (let r = 0; r < n; r++) { const b = Math.min(139, Math.floor(run.maxima[r] / 0.5)); seen[b]++; g.append(SY.mark(S('circle', { cx: sx(b * 0.5 + 0.25), cy: 284 - (seen[b] - 0.5) * dy, r: Math.min(rad, dy / 2 + 0.3), class: 'f-mut' }), 'M')); }
      }
    }
    if (st.showBar && bar != null) {
      const c = cntGE(run.maxima, R, bar);
      g.append(S('rect', { x: sx(bar), y: 110, width: 700 - sx(bar), height: 176, class: 'f-acc2', 'fill-opacity': 0.15 }),
        SY.mark(Ln(sx(bar), 38, sx(bar), 380, 'c04-barline'), 'q'), T(sx(bar) + 5, 46, `bar: ${f1(bar)}`, 't-acc2'), T(sx(bar) + 5, 126, `${c} of ${R} shuffles`, 't-s t-acc2'));
      symTag(g, sx(bar) - 5, 36, 'q', { anchor: 'end', fs: 14 });
    }
    obs.forEach((v, k) => {
      const y = 64 + (jit(k) - 0.5) * 34, p = pAdjMax(run.maxima, R, v), hit = st.showBar && p <= 0.05;
      const d = SY.mark(diamond(sx(v), y, k === st.sel ? 8 : 6, 'f-acc c04-click ' + (hit ? (k === M.planted ? 's-good' : 's-bad') : 's-ink'), { 'stroke-width': hit ? 2.5 : 0.8 }), 'G2');
      d.append(S('title', {}, `pair (${names[k]}): score ${f1(v)}, adjusted p ${fmtP(p)}`));
      d.addEventListener('click', () => { st.sel = k; draw(); });
      g.append(d);
    });
    if (obs[M.planted] > 0) g.append(T(sx(obs[M.planted]), 90, `(−3,+2): ${f1(obs[M.planted])}`, 't-s', { 'text-anchor': 'middle' }));
    if (st.sel >= 0) {
      const v = obs[st.sel], c = cntGE(run.maxima, R, v);
      g.append(Ln(sx(v), 114, 700, 114, 's-ink', { 'stroke-width': 1.5 }), Ln(sx(v), 108, sx(v), 120, 's-ink', { 'stroke-width': 1.5 }), Ln(700, 108, 700, 120, 's-ink', { 'stroke-width': 1.5 }));
      // below the bracket, so it clears the "(−3,+2)" label above it
      symTag(g, 700, 132, [{ k: 'M', psup: 'r' }, ' ≥ ', { k: 'G2', sub: 't' }, `: ${c} shuffles`], { anchor: 'end' });
      arith.textContent = `Pair (${names[st.sel]}), score ${f1(v)}. Largest scores at or above ${f1(v)}: ${c}. Adjusted p = (${c} + 1) / (${R} + 1) = ${fmtP((c + 1) / (R + 1))}.`;
    } else arith.textContent = '';
    const above = obs.filter((v) => v > sb).length, hits = [];
    obs.forEach((v, k) => { if (pAdjMax(run.maxima, R, v) <= 0.05) hits.push(names[k]); });
    let t = `Real scores above the dashed line: ${above} of 28.` + (n > 0 ? '' : ' Press Run (or Next) to pile up the largest scores.');
    if (st.showBar) t += ` Bar: ${f1(bar)} (${Math.floor(0.05 * (R + 1))} of the ${R} largest scores sit at or above it). Hits: ${hits.length ? hits.map((h) => '(' + h + ')').join(', ') : 'none'}.`;
    if (R === 19) t += ' With 19 shuffles the bar is the largest of the 19. The smallest adjusted p you can get is 1/20.';
    live.textContent = t;
    // the formula block's live steps follow the clicked pair (or the planted pair until one is clicked) and the chosen R
    const kSel = st.sel >= 0 ? st.sel : M.planted;
    if (FM && kSel >= 0) FM.set({ expanded: liveSteps(R, names[kSel], obs[kSel], cntGE(run.maxima, R, obs[kSel]), bar) });
  }
  function stop() { if (st.timer) { clearTimeout(st.timer); st.timer = null; } }
  function fill(thenBar = true) {
    stop(); st.showBar = false; st.shown = 0;
    if (KIT.reducedMotion()) { st.shown = st.R; st.showBar = thenBar; draw(); return; }
    let i = 0;
    const tick = () => { i++; st.shown = Math.round(st.R * i / 10); if (i === 10) st.showBar = thenBar; draw(); if (i < 10) st.timer = setTimeout(tick, 60); else st.timer = null; };
    tick();
  }
  const sp = KIT.stepper(stepBox, [
    { title: 'One shape at a time.', text: 'The dashed line is the bar for one shape tested alone. Several real scores clear it.', enter() { stop(); st.shown = 0; st.showBar = false; st.sel = -1; draw(); } },
    { title: 'Run the shuffles.', text: 'The pile of largest scores sits well to the right of ordinary noise.', enter() { st.sel = -1; fill(false); } },
    { title: 'The bar.', text: 'Only real scores right of the bar are hits: here, the planted pair alone. The other tall scores are what the largest noise score does all the time.', enter() { stop(); st.shown = st.R; st.showBar = true; draw(); } },
  ]);
}

function barRanked(panel) {
  const M = getM(), run = M.run, names = M.sc.names;
  let R = 199;
  const holder = el('div', { class: 'c04-tablewrap', style: { maxHeight: '520px' } }), live = el('p', { class: 'c04-live' });
  const rT = tog(RS.map(String), (i) => { R = RS[i]; draw(); }, 2, 'Number of shuffles');
  const rLab = rT.el.querySelector('label'); if (rLab) SY.mark(rLab, 'R');
  panel.append(badgeRow(), rT.el, holder, live, cap('Toy data. Every shuffle\'s largest score, sorted, largest at the top, with the real scores slotted in where they rank. A real score inside the top 1 in 20 is a hit.'));
  function draw() {
    clear(holder);
    const k = Math.floor(0.05 * (R + 1));
    const list = Array.from(run.maxima).slice(0, R).map((v) => ({ v, real: -1 }));
    run.obs.forEach((v, j) => list.push({ v, real: j }));
    list.sort((a, b) => b.v - a.v || (a.real >= 0 ? -1 : 1));
    const nShow = R <= 199 ? list.length : Math.min(list.length, k + 60);
    const top = 30; // room for the symbol key above the list
    let y = top, seenMax = 0, yK = null;
    const sv = box(720, 20);
    symTag(sv, 170, 16, ['thin grey bars: ', { k: 'M', psup: 'r' }, ', sorted · thick bars: real ', { k: 'G2', sub: 't' }, ' with its ', { k: 'padj', sub: 'emp' }, '(', { k: 't' }, ')']);
    for (let i = 0; i < nShow; i++) {
      const e = list[i], w = Math.min(e.v, 70) / 70 * 520;
      if (e.real >= 0) {
        const p = pAdjMax(run.maxima, R, e.v);
        sv.append(SY.mark(S('rect', { x: 170, y, width: w, height: 9, class: 'f-acc' }), 'G2'), T(164, y + 8, `real (${names[e.real]}) ${f1(e.v)}`, 't-s t-acc', { 'text-anchor': 'end' }), SY.mark(T(176 + w, y + 8, `p = ${fmtP(p)}`, 't-s t-acc'), 'padj'));
        y += 12;
      } else {
        seenMax++;
        sv.append(SY.mark(S('rect', { x: 170, y, width: w, height: 3.4, class: 'f-mut' }), 'M'));
        if (seenMax === k) yK = y + 4;
        y += 4.4;
      }
    }
    if (yK != null) {
      sv.append(S('path', { d: `M700 ${top}H708V${yK}H700`, class: 'f-none s-acc2', 'stroke-width': 2 }), T(712, top + 12, `top ${k}`, 't-s t-acc2', { transform: `rotate(90 712 ${top + 12})` }), SY.mark(Ln(170, yK + 1, 700, yK + 1, 'c04-barline', { 'stroke-width': 1.5 }), 'q'));
      const ord = k % 10 === 1 && k % 100 !== 11 ? 'st' : k % 10 === 2 && k % 100 !== 12 ? 'nd' : k % 10 === 3 && k % 100 !== 13 ? 'rd' : 'th';
      symTag(sv, 694, yK + 15, [{ k: 'q' }, ' = the ⌊', { k: 'alpha' }, `(${R} + 1)⌋ = ${k}${ord} largest `, { k: 'M', psup: 'r' }], { anchor: 'end' });
    }
    if (nShow < list.length) { const rest = list.slice(nShow); sv.append(T(170, y + 14, `… ${rest.filter((e) => e.real < 0).length} more shuffle maxima and ${rest.filter((e) => e.real >= 0).length} real scores below, all smaller`, 't-s t-mut')); y += 20; }
    sv.setAttribute('viewBox', `0 0 730 ${y + 10}`);
    holder.append(sv);
    live.textContent = `${R} shuffles. The top 1 in 20 is the ${k} largest. Real scores inside it: ${run.obs.filter((v) => pAdjMax(run.maxima, R, v) <= 0.05).length}.`;
    if (FM) FM.set({ expanded: liveSteps(R, names[M.planted], run.obs[M.planted], cntGE(run.maxima, R, run.obs[M.planted]), barOf(run.maxima, R)) });
  }
  draw();
}

function exBar(node) {
  const M = getM();
  progressInto(node, M.run, 999, () => KIT.optionTabs(node, [
    { label: 'Demonstration 1: pile and bar', render: barPile },
    { label: 'Demonstration 2: ranked list', render: barRanked },
  ]));
}

function realBars(host, real) {
  const s = real.sbs2;
  host.append(el('h4', {}, 'The same thing in a real scan'),
    el('p', {}, `SBS2 mutations, ${KIT.fmt.int(s.n_fg)} event windows against ${KIT.fmt.int(s.n_bg)} background windows, ${KIT.fmt.int(s.n_perm)} shuffles.`),
    el('table', { class: 'c04-t' }, el('thead', {}, el('tr', {}, el('th', {}, 'What was scanned'), el('th', {}, 'How many shapes'), el('th', {}, 'Bar position reported by the program*'))),
      el('tbody', {}, ['o1', 'o2', 'o3'].map((o) => el('tr', {}, el('td', {}, s.gpd[o].label), el('td', {}, s.gpd[o].shapesNote || KIT.fmt.int(s.gpd[o].shapes)), el('td', {}, f1(s.gpd[o].threshold)))))),
    el('p', { class: 'c04-small' }, '*The value below which 7 of every 8 largest noise scores fall (the program records this boundary; the 1-in-20 bar is a little higher). The bar rises with the number of shapes and with the size of each shape\'s count table.'),
    el('p', {}, `Among the ${s.n_pairs_tested} pairs, the middle score was ${f1(s.median_g2)} and the pair ${pairName(s.hits_o2[0])} scored ${f1(s.hits_o2[0].g2)}. The weakest pair still called had a score of ${f1(s.hits_o2[s.hits_o2.length - 1].g2)} and an adjusted p of ${fmtP(s.hits_o2[s.hits_o2.length - 1].p_adj)}.`),
    el('p', { class: 'c04-src' }, 'Source: ' + s.source));
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const G = (o) => m.sym('G2', o), Mr = m.sym('M', { psup: 'r' });
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('The largest score in shuffle ', m.inline(m.i('r', 'r')), ' is ', m.inline(Mr.cloneNode(true)),
      '. A shape\'s adjusted p-value counts the shuffles whose largest score reached its real score ', m.inline(G({ sub: 't' })),
      '; the 1 added on top and below counts the real labelling as one more shuffle. The bar ', m.inline(m.i('q', 'q')), ' leaves 1 shuffle in 20 above it.'),
    math: [
      m.math(Mr, m.o('='), m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), G({ sub: 't', psup: 'r' })),
      m.math(m.sym('padj'), m.paren(m.i('t', 't')), m.o('='),
        m.frac(m.row(m.n('1'), m.o('+'), m.sum(m.row(m.i('r', 'r'), m.o('='), m.n('1')), m.i('R', 'R')), m.ind(m.sym('M', { psup: 'r' }), m.o('≥'), G({ sub: 't' }))),
          m.row(m.i('R', 'R'), m.o('+'), m.n('1')))),
      m.math(m.i('q', 'q'), m.o('='), m.text('the'), m.space(0.3), m.floor(m.i('α', 'alpha'), m.paren(m.i('R', 'R'), m.o('+'), m.n('1'))), m.text('-th largest of'), m.space(0.3),
        m.sym('M', { psup: [{ t: '1', k: 'r' }] }), m.o(','), m.o('…'), m.o(','), m.sym('M', { psup: 'R' })),
    ],
    source: 'Methods, "Stratified Westfall–Young max-T calibration and GPD tail" (first two lines verbatim, with the score T written G²); the bar q is expanded from them, since the Methods give it no symbol',
    legend: [
      { key: 'G2', sub: ['t'], where: 'the diamonds (Demonstration 1) or the thick purple bars (Demonstration 2), one per pair.' },
      { key: 't', where: 'one diamond, or one thick bar.' },
      { key: 'F', where: 'all 28 pairs of positions in this toy.' },
      { key: 'M', psup: 'r', where: 'the grey pile (1) or the thin grey bars (2): one per shuffle.' },
      { key: 'r', where: 'one entry in the pile.' },
      { key: 'R', where: 'the "Number of shuffles" buttons.' },
      { key: 'q', where: 'the solid teal line.' },
      { key: 'alpha', where: 'the share of the pile to the right of the bar.' },
      { key: 'padj', where: 'the line under the picture after you click a diamond (1), or "p =" beside each thick bar (2).' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exBar);
  const realHost = body.querySelector('[data-real="bars"]');
  if (realHost) withReal(realHost, realBars);
}
