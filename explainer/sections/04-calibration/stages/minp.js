// Section 04-calibration, stage "minp". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; symbol tags added (DEV.md, "symbols.js").
// Deliberately no SY.mark() on bulk content (table cells, column headings, dots, diamonds, bar lines, p boxes): with ~800 marked
// elements in the table and ~3,500 on the rulers, moving the mouse across a picture lit and dimmed most of it at every step. Only the few symTag() labels per picture are
// linked, so hovering a legend entry still points at where its symbol lives.
import { KIT, Ln, POS6, S, T, anim, argMax, axis, badgeRow, barOf, box, btn, cap, clear, cntGE, diamond, el, f1, fmtP, getF, guard, jit, pAdjMax, tabbed, tog, withReal } from '../core.js';

// SY = ctx.sym, FM = the formula block; SEL = the shape whose numbers "Step by step" shows (4 = position +2, or the last sorted column).
let SY = null, FM = null, SEL = 4;
// Draw a symbol tag. A plain text part that starts with a space loses that space after a coloured glyph in the SVG renderer
// (G²_t with -> "G²_twith"), so a leading space becomes an en space (a no-break space is too narrow after an italic glyph).
const symTag = (svg, x, y, parts, opts) => SY.tag(svg, x, y, Array.isArray(parts) ? parts.map((p) => (typeof p === 'string' ? p.replace(/^ /, String.fromCharCode(0x2002)) : p)) : parts, opts);

/** Live "Step by step": shape j's own p, how many shuffles had a smaller-or-equal best share, and the max-T p for comparison. */
function liveSteps(D, j) {
  const m = SY.m, { run, R, mp } = D, pos = POS6[j];
  const own = Array.from(run.rows.slice(0, R), (s) => s[j]), c = cntGE(own, R, run.obs[j]);
  const cm = Array.from(mp.minp).filter((p) => p <= mp.pShape[j]).length, c2 = cntGE(run.maxima, R, run.obs[j]);
  const Rn = () => m.n(String(R), 'R'), G = (o) => m.sym('G2', o), pt = () => m.sym('pshape', { sub: 't' }), pe = () => m.row(m.sym('padj'), m.paren(m.i('t', 't')));
  const frac = (k) => m.frac(m.row(m.n('1'), m.o('+'), m.n(String(k))), m.row(Rn(), m.o('+'), m.n('1')));
  const sum = () => m.sum(m.row(m.i('r', 'r'), m.o('='), m.n('1')), m.i('R', 'R'));
  return [
    { note: `Shape t = position ${pos} (click a column heading in Demonstration 1 to choose another). Its real score is ${f1(run.obs[j])}; ${c} of its own ${R} shuffled scores are at least that big.`,
      math: m.math(pt(), m.o('='), frac(c), m.o('='), m.n(fmtP(mp.pShape[j]), 'pshape')) },
    { note: `In ${cm} of the ${R} shuffles the smallest share over all six positions was at or below ${fmtP(mp.pShape[j])}.`,
      math: m.math(sum(), m.ind(m.sym('pmin', { psup: 'r' }), m.o('≤'), pt()), m.o('='), m.n(String(cm)), m.space(1.5), pe(), m.o('='), frac(cm), m.o('='), m.n(fmtP(mp.pAdj[j]), 'padj')) },
    { note: `For comparison, the one bar on raw scores (step 4): ${c2} shuffles had a largest score at least ${f1(run.obs[j])}, so position ${pos} is ${D.pMax[j] <= 0.05 ? 'called' : 'not called'} that way and ${mp.pAdj[j] <= 0.05 ? 'called' : 'not called'} by min-P.`,
      math: m.math(sum(), m.ind(m.sym('M', { psup: 'r' }), m.o('≥'), G({ sub: 't' })), m.o('='), m.n(String(c2)), m.space(1.5), pe(), m.o('='), frac(c2), m.o('='), m.n(fmtP(D.pMax[j]), 'padj')) },
  ];
}
function refresh(D) { if (FM) FM.set({ expanded: liveSteps(D, SEL) }); }

function minpData() {
  const F = getF(), run = F.fen, R = 499;
  return { F, run, R, mp: F.mp, bar: barOf(run.maxima, R), pMax: Array.from(run.obs, (v) => pAdjMax(run.maxima, R, v)), minpBar: Array.from(F.mp.minp).sort((a, b) => a - b)[Math.floor(0.05 * (R + 1)) - 1] };
}

function minpTable(panel) {
  const D = minpData(), { run, R, mp } = D;
  const st = { mode: 0, sorted: -1, timer: null, a: null };
  const sv = box(720, 760, 'Shuffle table read two ways'), live = el('p', { class: 'c04-live' }), stepBox = el('div');
  const mT = tog(['One bar on raw scores', 'Rank each shape first'], (i) => { st.mode = i; unsort(); draw(); }, 0);
  panel.append(badgeRow('Click a column heading to sort that column.'), stepBox, mT.el, el('div', { class: 'kit-row' }, btn('Reset', () => sp.go(0))), sv, live,
    cap(`Toy data. Rows are shuffles, columns are shapes; 40 of the ${R} shuffles are shown, all ${R} are used. On raw scores two loud columns win almost every row and set the bar for everyone. Ranking each column against itself puts all shapes on one scale. Outlined cells mark each row's winner.`));
  const share = (j, v) => mp.pOwn(j, v), shade = (s) => Math.max(0.06, Math.log(s) / Math.log(1 / (R + 1)));
  const colX = (j) => 70 + j * 72, rowY = (r) => (r < 0 ? 46 : 72 + r * 12);
  const g = S('g'); sv.append(g);
  function draw() {
    clear(g);
    const rank = st.mode === 1;
    g.append(T(8, 58, 'real', 't-s t-acc'), T(540, 30, rank ? 'row winner (smallest share)' : 'row winner (largest score)', 't-s t-mut'));
    // symbol tags: the real row, a shuffled row, the winners column (left margin and above the winners)
    const cellKey = rank ? 'pshape' : 'G2';
    symTag(g, 8, 42, [{ k: cellKey, sub: 't' }], { parent: g });
    symTag(g, 8, 88, [{ k: cellKey, sub: 't', psup: 'r' }], { parent: g });
    symTag(g, 545, 52, [rank ? { k: 'pmin', sub: 'min', psup: 'r' } : { k: 'M', psup: 'r' }], { parent: g });
    for (let j = 0; j < 6; j++) {
      const h = T(colX(j) + 34, 30, POS6[j], 't-l c04-click', { 'text-anchor': 'middle' });
      h.addEventListener('click', () => sortCol(j)); g.append(h);
    }
    const order = []; for (let j = 0; j < 6; j++) order.push(null);
    if (st.sorted >= 0) { const j = st.sorted, ent = [-1]; for (let r = 0; r < 40; r++) ent.push(r); ent.sort((a, b) => (b < 0 ? run.obs[j] : run.rows[b][j]) - (a < 0 ? run.obs[j] : run.rows[a][j])); order[j] = ent; }
    for (let r = -1; r < 40; r++) {
      const vals = r < 0 ? run.obs : run.rows[r];
      const win = r < 0 ? -1 : (rank ? Array.from(vals).map((v, j) => share(j, v)).reduce((bi, s, j, arr) => (s < arr[bi] ? j : bi), 0) : argMax(vals));
      for (let j = 0; j < 6; j++) {
        const v = vals[j], s = share(j, v), y = order[j] ? 46 + order[j].indexOf(r) * 12 + (order[j].indexOf(r) > 0 ? 14 : 0) : rowY(r);
        const cg = S('g', { transform: `translate(${colX(j)} ${y})` }, S('rect', { width: 68, height: r < 0 ? 16 : 11, class: 'f-mut', 'fill-opacity': rank ? shade(s) : Math.min(1, v / 35) }));
        if (r < 0 || order[j] && r === -1) cg.append(S('rect', { width: 68, height: 16, class: 'f-none s-acc', 'stroke-width': 2.5 }));
        if (j === win) cg.append(S('rect', { x: -1, y: -1, width: 70, height: 13, class: 'f-none s-ink', 'stroke-width': 1.6 }));
        cg.append(T(34, r < 0 ? 12 : 9, rank ? s.toFixed(3) : f1(v), r < 0 ? 't-s t-mono' : 't-s t-mono', { 'text-anchor': 'middle', 'font-size': r < 0 ? 10 : 8.5 }));
        g.append(cg);
      }
      if (r >= 0) g.append(T(545, rowY(r) + 9, rank ? `${share(win, vals[win]).toFixed(3)} (${POS6[win]})` : `${f1(vals[win])} (${POS6[win]})`, 't-s t-mono', { 'font-size': 8.5 }));
    }
    g.append(T(70, 72 + 40 * 12 + 14, `… ${R - 40} more shuffles, used in every calculation`, 't-s t-mut'));
    // row winners lane
    const y0 = 600;
    if (!rank) {
      const sx = axis(g, 70, 690, y0 + 20, 0, 35, 5, `largest score in each of the ${R} rows; teal = bar`);
      run.maxima.forEach((v, r) => g.append(S('circle', { cx: sx(Math.min(v, 35)), cy: y0 + 8 + (jit(r) - 0.5) * 12, r: 1.6, class: 'f-mut', 'fill-opacity': 0.5 })));
      g.append(Ln(sx(D.bar), y0 - 6, sx(D.bar), y0 + 22, 'c04-barline'), T(sx(D.bar) + 4, y0 - 8, `bar ${f1(D.bar)}`, 't-s t-acc2'));
      symTag(g, sx(D.bar) - 4, y0 - 8, 'q', { anchor: 'end', parent: g });
      symTag(g, 70, y0 - 8, [{ k: 'M', psup: 'r' }, ', one per row'], { parent: g });
    } else {
      const lx = (s) => 70 + Math.log(s) / Math.log(1 / (R + 1)) * 620;
      g.append(Ln(70, y0 + 20, 690, y0 + 20, 'c04-axis'), T(70, y0 + 34, 'share 1', 't-s t-mut'), T(690, y0 + 34, `1/${R + 1}`, 't-s t-mut', { 'text-anchor': 'end' }), T(380, y0 + 48, `smallest share in each of the ${R} rows (log scale); teal = bar at the lowest 5%`, 't-s t-mut', { 'text-anchor': 'middle' }));
      mp.minp.forEach((s, r) => g.append(S('circle', { cx: lx(s), cy: y0 + 8 + (jit(r) - 0.5) * 12, r: 1.6, class: 'f-mut', 'fill-opacity': 0.5 })));
      g.append(Ln(lx(D.minpBar), y0 - 6, lx(D.minpBar), y0 + 22, 'c04-barline'), T(lx(D.minpBar) - 4, y0 - 8, `bar: share ${D.minpBar.toFixed(3)}`, 't-s t-acc2', { 'text-anchor': 'end' }));
      symTag(g, lx(D.minpBar) + 4, y0 - 8, 'q', { parent: g });
      symTag(g, 690, y0 - 8, [{ k: 'pmin', sub: 'min', psup: 'r' }, ', one per row'], { anchor: 'end', parent: g });
    }
    [[0, 'One bar on raw scores', D.pMax], [1, 'Rank each shape first', mp.pAdj]].forEach(([mI, name, ps]) => {
      const y = 680 + mI * 36;
      g.append(T(8, y + 14, name, st.mode === mI ? 't-s' : 't-s t-mut', { 'font-weight': st.mode === mI ? 700 : 400 }));
      ps.forEach((p, j) => {
        const hit = p <= 0.05;
        g.append(S('rect', { x: 170 + j * 88, y, width: 82, height: 22, rx: 4, class: hit ? (j === 4 ? 'f-good' : 'f-bad') : 'c04-quiet', 'fill-opacity': hit ? 0.3 : 1 }),
          T(170 + j * 88 + 41, y + 15, `${POS6[j]} ${hit ? 'hit' : 'no'} ${fmtP(p)}`, 't-s', { 'text-anchor': 'middle' }));
      });
    });
    symTag(g, 170, 674, [{ k: 'padj', sub: 'emp' }, ' per shape'], { parent: g });
    live.textContent = rank
      ? `Rank mode. Position +2: share among its own shuffles ${fmtP(mp.pShape[4])}; adjusted p by the rank rule ${fmtP(mp.pAdj[4])}.`
      : `Raw mode. Bar ${f1(D.bar)}. Rows whose largest score comes from −3 or −2: ${run.rows.slice(0, R).filter((s) => argMax(s) <= 1).length} of ${R}. Real score at +2: ${f1(run.obs[4])}.`;
    if (st.sorted >= 0) { const j = st.sorted, c = cntGE(Array.from(run.rows.slice(0, R), (s) => s[j]), R, run.obs[j]); live.textContent += ` Column ${POS6[j]} sorted: ${c} of its ${R} shuffled scores are at least as large as the real one, so its share is (${c} + 1) / ${R + 1} = ${fmtP((c + 1) / (R + 1))}.`; }
  }
  function unsort() { if (st.timer) clearTimeout(st.timer); st.timer = null; st.sorted = -1; }
  function sortCol(j) { unsort(); st.sorted = j; SEL = j; refresh(D); draw(); st.timer = setTimeout(() => { st.sorted = -1; st.timer = null; draw(); }, 3500); }
  const sp = KIT.stepper(stepBox, [
    { title: 'Raw scores.', text: `The largest score in almost every row comes from −3 or −2. They set the bar at about ${f1(D.bar)}. The real effect at +2 scores ${f1(run.obs[4])} and is ${D.pMax[4] <= 0.05 ? 'called' : 'not called'}.`, enter() { unsort(); st.mode = 0; mT.set(0); draw(); } },
    { title: 'Sort the +2 column.', text: `Among its own shuffles, the real score at +2 is larger than nearly all of them. Its own share is about ${fmtP(mp.pShape[4])}.`, enter() { st.mode = 0; mT.set(0); unsort(); st.sorted = 4; draw(); } },
    { title: 'Rank each shape first.', text: `After ranking, each column has the same spread. The row winners now come from all six columns. Position +2 is ${mp.pAdj[4] <= 0.05 ? 'called' : 'not called'}; −3 and −2 are not, because their real scores are ordinary for them.`, enter() { unsort(); st.mode = 1; mT.set(1); draw(); } },
  ]);
}

function minpRulers(panel) {
  const D = minpData(), { run, R, mp } = D;
  let mode = 0, a = null;
  const sv = box(720, 440, 'Six rulers'), live = el('p', { class: 'c04-live' });
  const mT = tog(['One ruler for all shapes', 'Each shape against its own noise'], (i) => { mode = i; go(true); }, 0);
  panel.append(badgeRow(), mT.el, sv, live, cap('Toy data. First setting: one ruler for all shapes. Second: each shape against its own noise. The diamond at +2 is unremarkable on the shared ruler and extreme on its own. The bottom strip holds the smallest share from each shuffle; its lowest 5% sets the bar on the rank scale.'));
  const x0 = 90, x1 = 690, raw = (v) => x0 + Math.min(v, 35) / 35 * (x1 - x0), rk = (s) => x0 + Math.log(s) / Math.log(1 / (R + 1)) * (x1 - x0);
  const dots = [], dias = [];
  for (let j = 0; j < 6; j++) {
    const y = 26 + j * 52;
    sv.append(T(8, y + 4, POS6[j], 't-l'), Ln(x0, y, x1, y, 'c04-grid'));
    for (let r = 0; r < R; r++) { const v = run.rows[r][j], c = S('circle', { cy: y + (jit(r * 7 + j) - 0.5) * 18, r: 1.6, class: 'f-mut', 'fill-opacity': 0.4 }); dots.push({ c, a: raw(v), b: rk(mp.pOwn(j, v)) }); sv.append(c); }
    const d = S('path', { class: 'f-acc s-ink', 'stroke-width': 1 }); dias.push({ d, y, a: raw(run.obs[j]), b: rk(mp.pShape[j]) }); sv.append(d);
  }
  const ax = S('g'), barG = S('g'), labG = S('g'); sv.append(ax, barG, labG);
  const yS = 26 + 6 * 52 + 6;
  const bestLab = T(8, yS + 4, 'best share', 't-s t-mut', { 'font-size': 9 }); sv.append(bestLab);
  const sDots = Array.from(mp.minp, (s, r) => { const c = S('circle', { cx: rk(s), cy: yS + (jit(r) - 0.5) * 12, r: 1.6, class: 'f-mut', 'fill-opacity': 0.5 }); sv.append(c); return c; });
  function go(animate) {
    if (a) a.cancel();
    const set = (t) => {
      const m = mode ? t : 1 - t;
      dots.forEach((o) => o.c.setAttribute('cx', o.a + (o.b - o.a) * m));
      dias.forEach((o) => { const x = o.a + (o.b - o.a) * m; o.d.setAttribute('d', `M${x} ${o.y - 7}L${x + 7} ${o.y}L${x} ${o.y + 7}L${x - 7} ${o.y}Z`); });
    };
    clear(ax); clear(barG); clear(labG);
    sDots.forEach((c) => c.setAttribute('opacity', mode ? 1 : 0)); bestLab.setAttribute('opacity', mode ? 1 : 0);
    // the same dots and diamonds are raw scores on the shared ruler and own-noise shares on the rank scale; the key line below says which
    symTag(labG, x0, 424, mode
      ? ['dots: ', { k: 'pshape', sub: 't', psup: 'r' }, ' · diamond: ', { k: 'pshape', sub: 't' }, ' · bottom strip: ', { k: 'pmin', sub: 'min', psup: 'r' }, ' · teal line: ', { k: 'q' }, ' · p beside each ruler: ', { k: 'padj', sub: 'emp' }]
      : ['dots: ', { k: 'G2', sub: 't', psup: 'r' }, ', one per shuffle · diamond: real ', { k: 'G2', sub: 't' }, ' · teal line: ', { k: 'q' }, ' · p beside each ruler: ', { k: 'padj', sub: 'emp' }], { parent: labG });
    if (mode) {
      ax.append(Ln(x0, 26 + 6 * 52 + 24, x1, 26 + 6 * 52 + 24, 'c04-axis'), T(x0, 26 + 6 * 52 + 40, 'share of own shuffles at or above: 1', 't-s t-mut'), T(x1, 26 + 6 * 52 + 40, `1/${R + 1}`, 't-s t-mut', { 'text-anchor': 'end' }));
      barG.append(Ln(rk(D.minpBar), 10, rk(D.minpBar), yS + 8, 'c04-barline'), T(rk(D.minpBar) - 4, 12, 'bar on the rank scale', 't-s t-acc2', { 'text-anchor': 'end' }));
    } else {
      axis(ax, x0, x1, 26 + 6 * 52 + 24, 0, 35, 5, 'score (G²)');
      barG.append(Ln(raw(D.bar), 10, raw(D.bar), 26 + 5 * 52 + 14, 'c04-barline'), T(raw(D.bar) + 4, 12, `one bar: ${f1(D.bar)}`, 't-s t-acc2'));
    }
    const ps = mode ? mp.pAdj : D.pMax;
    ps.forEach((p, j) => labG.append(T(8, 26 + j * 52 + 18, `p ${fmtP(p)}`, p <= 0.05 ? (j === 4 ? 't-s t-good' : 't-s t-bad') : 't-s t-mut')));
    if (animate) a = anim(600, set); else set(1);
    live.textContent = mode ? `Rank scale. Adjusted p for +2: ${fmtP(mp.pAdj[4])}. For −3 and −2: ${fmtP(mp.pAdj[0])} and ${fmtP(mp.pAdj[1])}.` : `Shared ruler. One bar at ${f1(D.bar)}. Adjusted p for +2: ${fmtP(D.pMax[4])}.`;
  }
  go(false);
}

function exMinp(node) {
  const F = getF();
  if (!F.ok) node.append(el('p', { class: 'sec-error' }, 'The toy world did not pass its acceptance checks for any seed from 31 to 40; the pictures below may not show the intended contrast.'));
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: shuffle table, two readings', render: minpTable },
    { label: 'Demonstration 2: six rulers', render: minpRulers },
  ]);
}

function realRepair(host, real) {
  const d = real.dd_repair, rows = d.rows, sv = box(720, rows.length * 40 + 56, 'Bar before and after the repair');
  const x0 = 170, sx = (v) => x0 + v / 560 * 500;
  rows.forEach((r, i) => {
    const y = 20 + i * 40;
    sv.append(T(x0 - 8, y + 14, r.contrast, 't-s', { 'text-anchor': 'end' }),
      S('rect', { x: x0, y, width: sx(r.before) - x0, height: 13, class: 'f-mut' }), T(sx(r.before) + 4, y + 11, `before: ${r.before}`, 't-s t-mut'),
      S('rect', { x: x0, y: y + 16, width: sx(r.after) - x0, height: 13, class: 'f-acc' }), T(sx(r.after) + 4, y + 27, `after: ${f1(r.after)}`, 't-s t-acc'));
  });
  const yb = rows.length * 40 + 24;
  sv.append(Ln(sx(d.cleanBar), 12, sx(d.cleanBar), yb, 'c04-dash'), T(sx(d.cleanBar) + 4, yb + 14, `${d.cleanBar}: bar expected for 378 pairs with clean noise`, 't-s t-mut'));
  host.append(el('p', { class: 'c04-small' }, 'Real numbers. Bars are the 80th percentile of the largest shuffled pair scores in each two-process contrast.'), sv, el('p', { class: 'c04-src' }, 'Source: ' + d.source));
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const G = (o) => m.sym('G2', o), pt = (o) => m.sym('pshape', o), pm = () => m.sym('pmin', { psup: 'r' });
  const sum = () => m.sum(m.row(m.i('r', 'r'), m.o('='), m.n('1')), m.i('R', 'R')), den = () => m.row(m.i('R', 'R'), m.o('+'), m.n('1'));
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('Each shape first gets its own p-value ', m.inline(pt({ sub: 't' })), ' from its own shuffles. In shuffle ', m.inline(m.i('r', 'r')), ', ', m.inline(pm()),
      ' is the smallest such share over all shapes. The adjusted p-value then has the same form as in step 4, with ', m.inline(pm(), m.o('≤'), pt({ sub: 't' })),
      ' in place of ', m.inline(m.sym('M', { psup: 'r' }), m.o('≥'), G({ sub: 't' })), '.'),
    math: [
      m.math(pt({ sub: 't' }), m.o('='), m.frac(m.row(m.n('1'), m.o('+'), sum(), m.ind(G({ sub: 't', psup: 'r' }), m.o('≥'), G({ sub: 't' }))), den())),
      m.math(pm(), m.o('='), m.op('min', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), pt({ sub: 't', psup: 'r' })),
      m.math(m.sym('padj'), m.paren(m.i('t', 't')), m.o('='), m.frac(m.row(m.n('1'), m.o('+'), sum(), m.ind(pm(), m.o('≤'), pt({ sub: 't' }))), den())),
    ],
    source: 'Methods, "Stratified Westfall–Young max-T calibration and GPD tail", give only the max-T form (step 4). These three lines are expanded from it to follow the program\'s min-P routine, with the same "1 +" counting; p_t^(r) is the same share for a shuffled score, and p_min is our name',
    legend: [
      { key: 't', where: 'a column (1), a ruler (2).' },
      { key: 'G2', sub: ['t'], where: 'the outlined "real" row on raw scores (1); the diamonds on the shared ruler (2).' },
      { key: 'G2', sub: ['t'], psup: 'r', means: 'the score of shape t in shuffle r.', where: 'a cell of the table on raw scores (1); a grey dot on the shared ruler (2).' },
      { key: 'pshape', sub: ['t'], where: 'the "real" row after "Rank each shape first" (1); the diamonds on the rank scale (2).' },
      { key: 'pshape', sub: ['t'], psup: 'r', means: 'the same share for a shuffled score: how unusual it is among its own shape\'s shuffles.', where: 'a cell after ranking (1); a grey dot on the rank scale (2).' },
      { key: 'pmin', psup: 'r', where: 'the row winner after ranking and the dots in the lane below the table (1); the bottom strip (2).' },
      { key: 'M', psup: 'r', where: 'the row winner on raw scores, and the lane below the table (1).' },
      { key: 'q', where: 'the teal line: on raw scores, or on the rank scale, where it is the lowest 5% of the smallest shares.' },
      { key: 'padj', means: 'adjusted p-value: max-T on raw scores, min-P after ranking.', where: 'the boxes at the bottom of (1); the p beside each ruler (2).' },
      { key: 'r', where: 'one row of the table.' },
      { key: 'R', where: 'not drawn: 499 shuffles, of which 40 rows are shown.' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exMinp);
  refresh(minpData());
  const realHost = body.querySelector('[data-real="ddrepair"]');
  if (realHost) withReal(realHost, realRepair);
}
