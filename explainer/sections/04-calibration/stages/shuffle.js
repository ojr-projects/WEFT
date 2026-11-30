// Section 04-calibration, stage "shuffle". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; the symbol layer (tags, marks, "In symbols" block) follows stages/bar.js.
import { BASES, KIT, Ln, POS6, S, T, anim, axis, badgeRow, box, btn, cap, clear, el, f1, getS, guard, score1, shuffleLabels, tabbed, tile, tog } from '../core.js';

// SY = ctx.sym and FM = the formula block ({el, set}); both set in mount() before anything is drawn.
// SYNC[i] re-sends demonstration i's live numbers to the block (called when the reader switches back to that tab).
let SY = null, FM = null;
const SYNC = [];

/** g_i with an optional "(r)" superscript; r may be a number shown in place of r (still linked to r). */
const gi = (r) => SY.m.sym('g', { sub: 'i', psup: r == null ? undefined : (r === 'r' ? 'r' : [{ t: String(r), k: 'r' }]) });
const G2t = (r) => SY.m.sym('G2', { sub: 't', psup: r == null ? undefined : (r === 'r' ? 'r' : [{ t: String(r), k: 'r' }]) });

/** The live "Step by step" items for the current labels. */
function liveSteps(W, lab, n, sel, nAbove) {
  const m = SY.m, N = W.n;
  let changed = 0, ev = 0, ev0 = 0;
  for (let i = 0; i < N; i++) { if (lab[i] !== W.label[i]) changed++; ev += lab[i]; ev0 += W.label[i]; }
  const sumI = m.sum(m.row(m.i('i', 'i'), m.o('='), m.n('1')), m.n(String(N)));
  const r = n === 0 ? null : n;
  const cur = score1(W, lab, sel), real = score1(W, W.label, sel);
  return [
    { note: n === 0
      ? `Real labels, no shuffle yet. ${ev0} of the ${N} windows carry the event label. Press Shuffle to deal them again.`
      : `Shuffle r = ${n}: ${changed} of the ${N} windows now carry a different label. All ${N} sequences are where they were, and the number of event labels is unchanged:`,
      math: m.math(sumI, r == null ? gi() : gi(r), m.o('='), m.n(String(ev)), m.space(1), m.o('='), m.space(1), m.sum(m.row(m.i('i', 'i'), m.o('='), m.n('1')), m.n(String(N))), gi()) },
    { note: `The score at position ${POS6[sel]} (the shape t) with ${n === 0 ? 'the real labels' : 'these shuffled labels'}, and with the real labels:`,
      math: m.math(r == null ? G2t() : G2t(r), m.o('='), m.n(f1(cur), 'G2'), m.space(2), G2t(), m.o('='), m.n(f1(real), 'G2')) },
    { note: n === 0 ? 'No shuffled scores yet.' : `Shuffled scores at or above the real one so far: ${nAbove} of ${n}, a share of ${f1(100 * nAbove / n)}%.`,
      math: n === 0 ? null : m.math(m.sum(m.row(m.i('r', 'r'), m.o('='), m.n('1')), m.n(String(n), 'R')), m.ind(G2t('r'), m.o('≥'), G2t()), m.o('='), m.n(String(nAbove))) },
  ];
}
function sendSteps(...args) { if (FM) FM.set({ expanded: liveSteps(...args) }); }

function drawScoreStrip(g, x0, x1, y, cur, isReal, hist, realV, max) {
  clear(g);
  const sx = (v) => x0 + Math.min(v, max) / max * (x1 - x0);
  g.append(T(x0, y - 8, `score (G²) = ${f1(cur)} ${isReal ? '(real labels)' : '(shuffled labels)'}`, isReal ? 't-acc' : 't-mut'));
  g.append(SY.mark(S('rect', { x: x0, y, width: Math.max(1, sx(cur) - x0), height: 12, class: isReal ? 'f-acc' : 'f-mut' }), 'G2'));
  axis(g, x0, x1, y + 16, 0, max, 5);
  const ty = y + 58;
  g.append(T(x0, ty - 6, 'every score so far: thin grey = shuffles, thick = real labels', 't-s t-mut'));
  g.append(Ln(x0, ty + 16, x1, ty + 16, 'c04-axis'));
  hist.forEach((v) => g.append(Ln(sx(v), ty + 1, sx(v), ty + 15, 's-mut', { 'stroke-opacity': 0.6 })));
  g.append(Ln(sx(realV), ty - 2, sx(realV), ty + 18, 's-acc', { 'stroke-width': 3.5 }));
  // symbol: the score just drawn is G²_t (real labels) or G²_t^(r) (shuffled)
  SY.tag(g, x1, y - 8, [isReal ? { k: 'G2', sub: 't' } : { k: 'G2', sub: 't', psup: 'r' }], { anchor: 'end' });
}

function exShuffle(node) {
  const W = getS();
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: label chips on a window stack', render: (p) => shuffleChips(p, W) },
    { label: 'Demonstration 2: two bags', render: (p) => shuffleBags(p, W) },
  ]);
  // switching back to a tab re-sends that tab's live numbers to the "In symbols" block
  node.querySelectorAll('.kit-tabs > button').forEach((b, i) => b.addEventListener('click', () => { if (SYNC[i]) SYNC[i](); }));
}

function shuffleChips(panel, W) {
  const st = { lab: W.label.slice(), sel: 1, r: KIT.rng(405), n: 0, hist: [], a1: null, a2: null };
  const rowsSvg = box(200, 474, 'Windows, each with a label chip'), pileSvg = box(360, 440, 'Base counts by label, and the score');
  const status = el('p', { class: 'c04-live' }), live = el('p', { class: 'c04-live' });
  panel.append(badgeRow('Click a column heading to choose a position.'),
    el('div', { class: 'kit-row' }, btn('Shuffle once', () => doShuffle(1)), btn('Shuffle ×20', () => doShuffle(20)), btn('Reset to real labels', reset)),
    el('div', { class: 'c04-twocol' }, el('div', { style: { flex: '0 1 250px' } }, rowsSvg), el('div', { style: { flex: '1 1 320px', maxWidth: '460px' } }, pileSvg)),
    status, live,
    cap('Toy data: 24 windows, 8 of them event windows. Press Shuffle: the label chips move, the sequences do not, and the piles are recounted. At position −2 the real score sits far to the right of most shuffled ones; at the other positions it does not.'));
  const rowY = (w) => 26 + (w < 12 ? 0 : 230) + (w % 12) * 18;
  const colX = (c) => 36 + c * 22, colPos = (c) => (c < 3 ? c : c - 1);
  const colG = [];
  for (let c = 0; c < 7; c++) {
    const anchor = c === 3, g = S('g', { class: anchor ? null : 'c04-click' });
    g.append(T(colX(c) + 8, 14, anchor ? '0' : POS6[colPos(c)], anchor ? 't-s t-mut' : 't-s', { 'text-anchor': 'middle' }));
    for (let w = 0; w < 24; w++) {
      if (anchor) g.append(S('rect', { x: colX(c), y: rowY(w), width: 16, height: 16, rx: 2, class: 'f-mut' }), T(colX(c) + 8, rowY(w) + 12, 'C', 't-tile', { 'text-anchor': 'middle' }));
      else g.append(SY.mark(tile(colX(c), rowY(w), 16, W.seq[w * 6 + colPos(c)]), 'x'));
    }
    if (!anchor) g.addEventListener('click', () => { st.sel = colPos(c); draw(false); });
    colG.push(g); rowsSvg.append(g);
  }
  const selRect = SY.mark(S('rect', { y: 18, width: 20, height: 454, rx: 3, class: 'f-none s-ink', 'stroke-width': 2 }), 't');
  rowsSvg.append(selRect);
  const chips = [];
  for (let w = 0; w < 24; w++) {
    const ev = W.label[w] === 1;
    const g = SY.mark(S('g', { transform: `translate(0 ${rowY(w)})` },
      ev ? [S('circle', { cx: 14, cy: 8, r: 7, class: 'f-acc' }), S('circle', { cx: 14, cy: 8, r: 2.3, class: 'f-bg' })]
        : S('circle', { cx: 14, cy: 8, r: 6.2, class: 'f-none s-mut', 'stroke-width': 1.6 })), 'g');
    chips.push({ g, ev, row: w, y: rowY(w) }); rowsSvg.append(g);
  }
  // symbols: the chip column is g_i; the tiles (in the gap between the two halves) are x_i, which never move
  SY.tag(rowsSvg, 14, 12, [{ k: 'g', sub: 'i' }], { anchor: 'middle', fs: 11 });
  SY.tag(rowsSvg, 110, 252, [{ k: 'x', sub: 'i' }, '\u2002stay put'], { anchor: 'middle', fs: 11 });
  // pile panel
  const titleT = T(20, 20, '', 't-l');
  pileSvg.append(titleT, T(20, 46, 'event windows (8)', 't-acc'), T(20, 196, 'background windows (16)', 't-mut'));
  SY.tag(pileSvg, 340, 46, [{ k: 'g', sub: 'i' }, '\u2002= 1'], { anchor: 'end' });
  SY.tag(pileSvg, 340, 196, [{ k: 'g', sub: 'i' }, '\u2002= 0'], { anchor: 'end' });
  for (let b = 0; b < 4; b++) pileSvg.append(T(62 + b * 80, 166, BASES[b], 't-s t-mut', { 'text-anchor': 'middle' }), T(62 + b * 80, 306, BASES[b], 't-s t-mut', { 'text-anchor': 'middle' }), Ln(36 + b * 80, 152, 88 + b * 80, 152, 'c04-axis'), Ln(36 + b * 80, 292, 88 + b * 80, 292, 'c04-axis'));
  const sq = [];
  for (let w = 0; w < 24; w++) { const r = S('rect', { x: 0, y: 0, width: 10, height: 10, rx: 1.5 }); sq.push(r); pileSvg.append(r); }
  const scoreG = S('g'); pileSvg.append(scoreG);
  function pilePos(lab) {
    const cnt = [[0, 0, 0, 0], [0, 0, 0, 0]];
    return sq.map((_, w) => { const l = lab[w] ? 0 : 1, b = W.seq[w * 6 + st.sel], k = cnt[l][b]++; return [40 + b * 80 + (k % 4) * 11, (l === 0 ? 151 : 291) - 11 - Math.floor(k / 4) * 11]; });
  }
  function moveChips(newLab, animate) {
    const dest = new Map();
    for (const grp of W.strata) for (const ev of [true, false]) {
      const mine = chips.filter((c) => c.ev === ev && grp.includes(c.row)).sort((a, b) => a.row - b.row);
      const rows = grp.filter((w) => (newLab[w] === 1) === ev);
      mine.forEach((c, i) => dest.set(c, rows[i]));
    }
    if (st.a1) st.a1.cancel();
    const from = chips.map((c) => c.y);
    chips.forEach((c) => { c.row = dest.get(c); });
    const set = (t) => chips.forEach((c, i) => { c.y = from[i] + (rowY(c.row) - from[i]) * t; c.g.setAttribute('transform', `translate(0 ${c.y})`); });
    if (animate) st.a1 = anim(500, set); else set(1);
  }
  function draw(animate) {
    const pos = pilePos(st.lab), selCol = st.sel < 3 ? st.sel : st.sel + 1;
    colG.forEach((g, c) => g.setAttribute('opacity', c === selCol ? 1 : 0.45));
    selRect.setAttribute('x', colX(selCol) - 2);
    titleT.textContent = `Position ${POS6[st.sel]}: one square per window`;
    sq.forEach((r, w) => { r.style.fill = KIT.baseColor(BASES[W.seq[w * 6 + st.sel]]); });
    if (st.a2) st.a2.cancel();
    const from = sq.map((r) => [+r.getAttribute('x'), +r.getAttribute('y')]);
    const set = (t) => sq.forEach((r, w) => { r.setAttribute('x', from[w][0] + (pos[w][0] - from[w][0]) * t); r.setAttribute('y', from[w][1] + (pos[w][1] - from[w][1]) * t); });
    if (animate) st.a2 = anim(500, set); else set(1);
    const cur = score1(W, st.lab, st.sel), real = score1(W, W.label, st.sel), hist = st.hist.map((l) => score1(W, l, st.sel));
    drawScoreStrip(scoreG, 20, 340, 344, cur, st.n === 0, hist, real, 25);
    const above = hist.filter((v) => v >= real).length;
    status.textContent = st.n === 0 ? 'Real labels.' : `Shuffle ${st.n} of this session.`;
    live.textContent = `Real score at ${POS6[st.sel]}: ${f1(real)}. Shuffled scores at or above it so far: ${above} of ${hist.length}.`;
    SYNC[0] = () => sendSteps(W, st.lab, st.n, st.sel, above);
    SYNC[0]();
  }
  function doShuffle(times) {
    let lab = st.lab;
    for (let i = 0; i < times; i++) { lab = shuffleLabels(st.r, W, W.strata); st.hist.push(lab); st.n++; }
    const a = times === 1 && !KIT.reducedMotion();
    moveChips(lab, a); st.lab = lab; draw(a);
  }
  function reset() { st.lab = W.label.slice(); st.r = KIT.rng(405); st.n = 0; st.hist = []; moveChips(st.lab, false); draw(false); }
  draw(false);
}

function shuffleBags(panel, W) {
  const st = { lab: W.label.slice(), sel: 1, r: KIT.rng(405), n: 0, hist: [], a: null };
  const sv = box(720, 470, 'Two bags of windows');
  const live = el('p', { class: 'c04-live' });
  const posT = tog(POS6, (i) => { st.sel = i; draw(false); }, 1, 'Position');
  const posLab = posT.el.querySelector('label'); if (posLab) SY.mark(posLab, 't');
  panel.append(badgeRow(), posT.el,
    el('div', { class: 'kit-row' }, btn('Shuffle once', () => doShuffle(1)), btn('Shuffle ×20', () => doShuffle(20)), btn('Reset', reset)),
    sv, live,
    cap('Toy data. Each disc is one window, coloured by its base at the chosen position. A shuffle empties both bags and refills them at random, keeping the bag sizes. If the bags look as different after a shuffle as before, the label was not telling us much.'));
  const holdX = (w) => 52 + (w % 12) * 24 + (w < 12 ? 0 : 340);
  sv.append(T(20, 22, 'holding row (only during a shuffle; labels are dealt again inside each half)', 't-s t-mut'),
    Ln(360, 30, 360, 66, 's-line', { 'stroke-width': 3 }),
    SY.mark(S('rect', { x: 40, y: 92, width: 290, height: 118, rx: 14, class: 'f-none s-acc', 'stroke-width': 2.5 }), 'g'),
    SY.mark(S('rect', { x: 384, y: 92, width: 316, height: 118, rx: 14, class: 'f-none s-mut', 'stroke-width': 1.5, 'stroke-dasharray': '6 4' }), 'g'),
    T(48, 86, 'event bag (8 windows)', 't-acc'), T(392, 86, 'background bag (16 windows)', 't-mut'));
  // symbols: which bag a disc is in is its label g_i; the holding row is where π_r re-deals them
  SY.tag(sv, 330, 86, [{ k: 'g', sub: 'i' }, '\u2002= 1'], { anchor: 'end' });
  SY.tag(sv, 700, 86, [{ k: 'g', sub: 'i' }, '\u2002= 0'], { anchor: 'end' });
  SY.tag(sv, 700, 22, [{ k: 'pi', sub: 'r' }, '\u2002deals the labels again'], { anchor: 'end' });
  const histG = S('g'), scoreG = S('g'); sv.append(histG, scoreG);
  const discs = [];
  for (let w = 0; w < 24; w++) { const c = SY.mark(S('circle', { r: 11, cx: 0, cy: 0 }), 'x'); discs.push(c); sv.append(c); }
  function bagPos(lab) {
    let ke = 0, kb = 0;
    return discs.map((_, w) => {
      if (lab[w]) { const k = ke++; return [86 + (k % 4) * 66, 128 + Math.floor(k / 4) * 46]; }
      const k = kb++; return [406 + (k % 8) * 39, 128 + Math.floor(k / 8) * 46];
    });
  }
  function moveTo(pos, ms, done) {
    const from = discs.map((d) => [+d.getAttribute('cx'), +d.getAttribute('cy')]);
    return anim(ms, (t) => discs.forEach((d, w) => { d.setAttribute('cx', from[w][0] + (pos[w][0] - from[w][0]) * t); d.setAttribute('cy', from[w][1] + (pos[w][1] - from[w][1]) * t); }), done);
  }
  function draw(animate) {
    discs.forEach((d, w) => { d.style.fill = KIT.baseColor(BASES[W.seq[w * 6 + st.sel]]); });
    if (st.a) st.a.cancel();
    const pos = bagPos(st.lab);
    if (animate) st.a = moveTo(discs.map((_, w) => [holdX(w), 48]), 280, () => { st.a = moveTo(pos, 320); });
    else moveTo(pos, 0);
    clear(histG);
    for (const [ev, x0, size] of [[1, 56, 8], [0, 410, 16]]) {
      const cnt = [0, 0, 0, 0];
      for (let w = 0; w < 24; w++) if (st.lab[w] === ev) cnt[W.seq[w * 6 + st.sel]]++;
      histG.append(Ln(x0 - 6, 310, x0 + 252, 310, 'c04-axis'), T(x0 - 6, 236, 'share of the bag with each base', 't-s t-mut'));
      cnt.forEach((c, b) => {
        const h = (c / size) * 64;
        histG.append(S('rect', { x: x0 + b * 64, y: 310 - h, width: 40, height: h, style: { fill: KIT.baseColor(BASES[b]) } }), T(x0 + b * 64 + 20, 324, `${BASES[b]} ${c}`, 't-s', { 'text-anchor': 'middle' }));
      });
    }
    const cur = score1(W, st.lab, st.sel), real = score1(W, W.label, st.sel), hist = st.hist.map((l) => score1(W, l, st.sel));
    drawScoreStrip(scoreG, 40, 680, 370, cur, st.n === 0, hist, real, 25);
    const above = hist.filter((v) => v >= real).length;
    live.textContent = (st.n === 0 ? 'Real labels. ' : `Shuffle ${st.n} of this session. `) + `Real score at ${POS6[st.sel]}: ${f1(real)}; shuffled scores at or above it so far: ${above} of ${hist.length}.`;
    SYNC[1] = () => sendSteps(W, st.lab, st.n, st.sel, above);
    SYNC[1]();
  }
  function doShuffle(times) {
    for (let i = 0; i < times; i++) { st.lab = shuffleLabels(st.r, W, W.strata); st.hist.push(st.lab); st.n++; }
    draw(times === 1 && !KIT.reducedMotion());
  }
  function reset() { st.lab = W.label.slice(); st.r = KIT.rng(405); st.n = 0; st.hist = []; draw(false); }
  draw(false);
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  const xi = () => m.sym('x', { sub: 'i' });
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('Window ', m.inline(m.i('i', 'i')), ' has a sequence ', m.inline(xi()), ' and a label ', m.inline(gi()),
      ' (1 = event, 0 = background). Shuffle ', m.inline(m.i('r', 'r')), ' gives each window the label of another window, picked by a random reordering ',
      m.inline(m.sym('pi', { sub: 'r' })), '. The sequences do not move, so the count of event labels stays the same.'),
    math: [
      m.math(gi('r'), m.o('='), m.sub(m.i('g', 'g'), m.row(m.sym('pi', { sub: 'r' }), m.paren(m.i('i', 'i')))), m.o(','), m.space(1.2),
        xi(), m.space(0.4), m.text('unchanged')),
      m.math(m.sum(m.i('i', 'i'), null), gi('r'), m.o('='), m.sum(m.i('i', 'i'), null), gi()),
    ],
    source: 'expanded from Methods, "Stratified Westfall–Young max-T calibration and GPD tail", which says the group labels g_i are shuffled; x and π are this page\'s notation',
    legend: [
      { key: 'i', where: 'one row of tiles (Demonstration 1) or one disc (Demonstration 2).' },
      { key: 'x', sub: ['i'], where: 'the row of base tiles (Demonstration 1), or a disc\'s colour at the chosen position (Demonstration 2).' },
      { key: 'g', sub: ['i'], where: 'the chip beside each row, filled for 1 and open for 0 (Demonstration 1), or the bag a disc sits in (Demonstration 2).' },
      { key: 'pi', sub: ['r'], where: 'the chips or discs moving when you press Shuffle. In this toy labels are dealt within each half of 12 windows; step 2 says why.' },
      { key: 'r', where: 'one press of Shuffle once; the count is in the line under the picture.' },
      { key: 't', means: 'the shape being scored; here a single position', where: 'the chosen column (Demonstration 1) or Position button (Demonstration 2).' },
      { key: 'G2', sub: ['t'], where: 'the score bar; thin grey marks are shuffled scores, the thick mark the real one.' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exShuffle);
}
