// Section 04-calibration, stage "fences". See ../DEV.md for the contract.
// Drawing code moved here from the old one-file section.js; the symbol layer (tags, marks, "In symbols" block) follows stages/bar.js.
import { BASES, KIT, Ln, POS6, S, T, anim, axis, badgeRow, barOf, box, btn, cap, clear, diamond, el, f1, fmtP, getF, guard, jit, makeRunner, maxOf, pAdjMax, shuffleLabels, tabbed, tile, tog } from '../core.js';

// SY = ctx.sym and FM = the formula block ({el, set}); both set in mount() before anything is drawn.
// SYNC[i] re-sends demonstration i's live numbers to the block (called when the reader switches back to that tab).
let SY = null, FM = null;
const SYNC = [];

/** Σ over the windows of stratum k (shown 1-based) of g_i, with "(r)" when shuffled. */
function sumStratum(k, shuffled) {
  const m = SY.m;
  return m.row(m.sum(m.row(m.i('i', 'i'), m.o(':'), m.sym('s', { sub: 'i' }), m.o('='), m.n(String(k), 's')), null),
    m.sym('g', { sub: 'i', psup: shuffled ? 'r' : undefined }));
}

/** The live "Step by step" items for the fence rig: event labels per stratum now and in the real data, then the bar. */
function liveSteps(F, md) {
  const m = SY.m, W = F.W, e = [0, 0], e0 = [0, 0];
  for (let w = 0; w < W.n; w++) { e[W.strat[w]] += md.lab[w]; e0[W.strat[w]] += W.label[w]; }
  const same = e[0] === e0[0] && e[1] === e0[1];
  const bar = md.barShown() ? barOf(md.maxima, md.R) : null;
  const steps = [
    { note: md.R === 0 ? 'Real labels. Event labels in each stratum:' : `After shuffle r = ${md.R}, fence ${md.open ? 'open' : 'closed'}. Event labels in each stratum now, and in the real data:`,
      math: [m.math(sumStratum(1, md.R > 0), m.o('='), m.n(String(e[0])), m.space(2), sumStratum(2, md.R > 0), m.o('='), m.n(String(e[1]))),
        md.R > 0 ? m.math(sumStratum(1, false), m.o('='), m.n(String(e0[0])), m.space(2), sumStratum(2, false), m.o('='), m.n(String(e0[1]))) : null].filter(Boolean) },
    md.open
      ? { note: `With the fence open, labels cross between strata, so the counts drift${md.R > 0 && !same ? ` (${e[0]} and ${e[1]} instead of ${e0[0]} and ${e0[1]})` : ''}. The shuffles lose the fact that events prefer stratum 2.`,
        math: m.math(m.sub(m.i('s', 's'), m.row(m.sym('pi', { sub: 'r' }), m.paren(m.i('i', 'i')))), m.o('≠'), m.sym('s', { sub: 'i' }), m.space(0.6), m.text('for some windows'), m.space(0.4), m.i('i', 'i')) }
      : { note: 'With the fence closed, every shuffle keeps both counts exactly, because a label only moves to a window of the same stratum.',
        math: m.math(m.sub(m.i('s', 's'), m.row(m.sym('pi', { sub: 'r' }), m.paren(m.i('i', 'i')))), m.o('='), m.sym('s', { sub: 'i' }), m.space(0.6), m.text('for every window'), m.space(0.4), m.i('i', 'i')) },
  ];
  if (bar != null) steps.push({ note: `The bar after ${md.R} shuffles (how it is set is step 4):`, math: m.math(m.i('q', 'q'), m.o('='), m.n(f1(bar), 'q')) });
  return steps;
}

function fenceModel(F) {
  const m = { open: false, R: 0, r: null, noise: [], maxima: [], lab: null, obs: F.sc.score(F.W.label) };
  m.reset = (open) => { m.open = open; m.R = 0; m.r = KIT.rng(5); m.noise = []; m.maxima = []; m.lab = F.W.label.slice(); };
  m.step = () => { m.lab = shuffleLabels(m.r, F.W, m.open ? F.W.all : F.W.strata); const s = F.sc.score(m.lab); m.noise.push(s); m.maxima.push(maxOf(s)); m.R++; };
  m.barShown = () => m.R >= 19 && (m.R + 1) % 20 === 0;
  m.reset(false);
  return m;
}

function makeLanes(parent, m) {
  const H = 6 * 40 + 54, sv = box(720, H, 'One lane per position: real score and shuffled scores');
  parent.append(sv);
  const x0 = 60, x1 = 600, sx = (v) => x0 + Math.min(v, 35) / 35 * (x1 - x0);
  for (let j = 0; j < 6; j++) { const y = 24 + j * 40; sv.append(T(8, y + 4, POS6[j], 't-l'), Ln(x0, y, x1, y, 'c04-grid')); }
  axis(sv, x0, x1, 6 * 40 + 12, 0, 35, 5, 'score (G²); grey dots = shuffles, diamond = real labels');
  SY.tag(sv, 716, 6 * 40 + 40, [{ k: 'G2', sub: 't' }, '\u2002diamond, ', { k: 'G2', sub: 't', psup: 'r' }, '\u2002grey'], { anchor: 'end', fs: 11 });
  const gDots = S('g'), gTop = S('g'); sv.append(gDots, gTop);
  let drawn = 0;
  function update() {
    if (m.R < drawn) { clear(gDots); drawn = 0; }
    for (let r = drawn; r < m.R; r++) for (let j = 0; j < 6; j++) gDots.append(S('circle', { cx: sx(m.noise[r][j]), cy: 24 + j * 40 + (jit(r * 6 + j) - 0.5) * 16, r: 1.8, class: 'f-mut', 'fill-opacity': 0.45 }));
    drawn = m.R;
    clear(gTop);
    const show = m.barShown(), bar = show ? barOf(m.maxima, m.R) : null;
    if (show) {
      gTop.append(SY.mark(Ln(sx(bar), 8, sx(bar), 6 * 40 + 12, 'c04-barline'), 'q'), T(sx(bar) + 4, 12, `bar ${f1(bar)}`, 't-s t-acc2'));
      SY.tag(gTop, sx(bar) - 4, 12, 'q', { anchor: 'end' });
    }
    for (let j = 0; j < 6; j++) {
      const y = 24 + j * 40;
      gTop.append(SY.mark(diamond(sx(m.obs[j]), y, 7, 'f-acc s-ink', { 'stroke-width': 1 }), 'G2'));
      if (show) {
        const p = pAdjMax(m.maxima, m.R, m.obs[j]), hit = p <= 0.05;
        gTop.append(T(610, y + 4, hit ? 'above the bar' : 'below', hit ? (j === 4 ? 't-good' : 't-bad') : 't-mut'), T(610, y + 17, `p = ${fmtP(p)}`, 't-s t-mut'));
      }
    }
  }
  update();
  return update;
}

function fenceRig(panel, F, labels, viewFn, captionText, idx) {
  const m = fenceModel(F);
  let sel = 4, busy = false;
  const staged = el('p', { class: 'c04-stage-text' }), live = el('p', { class: 'c04-live' });
  const viewBox = el('div'), lanesBox = el('div');
  const tg = tog(labels, (i) => { m.reset(i === 1); refresh(null, false); });
  const posT = tog(POS6, (i) => { sel = i; view.update(m, sel, null, false, true); }, 4, 'Dot colour shows position');
  panel.append(badgeRow(), tg.el, staged, posT.el,
    el('div', { class: 'kit-row' }, btn('Shuffle ×1', () => run(1)), btn('Shuffle ×100', () => run(0)), btn('Reset', () => { m.reset(m.open); refresh(null, false); })),
    viewBox, lanesBox, live, cap(captionText));
  const view = viewFn(viewBox, F);
  const lanes = makeLanes(lanesBox, m);
  function refresh(oldLab, animate) {
    view.update(m, sel, oldLab, animate, false); lanes();
    staged.textContent = m.open
      ? 'Fence open: the shuffles forget that events prefer stratum 2, so −3 and −2, whose base mix depends on the stratum, now look unusual. Both would be called; neither has anything to do with the event.'
      : 'Fence closed: shuffled events still prefer stratum 2, so −3 and −2 score high in the shuffles too, and their real scores are unremarkable.';
    const bar = m.barShown() ? barOf(m.maxima, m.R) : null;
    live.textContent = `Fence ${m.open ? 'open' : 'closed'}. Shuffles so far: ${m.R}.` + (bar != null ? ` Bar: ${f1(bar)} (leaves 1 shuffle in 20 above it).` : ' The bar is drawn at 99, 199, 299 … shuffles.');
    SYNC[idx] = () => { if (FM) FM.set({ expanded: liveSteps(F, m) }); };
    SYNC[idx]();
  }
  function run(times) {
    if (busy) return;
    if (times === 1) { if (m.R >= 999) return; const old = m.lab; m.step(); refresh(old, !KIT.reducedMotion()); return; }
    const target = Math.min(999, (Math.floor((m.R + 1) / 100) + 1) * 100 - 1);
    if (target <= m.R) return;
    const per = Math.ceil((target - m.R) / 10);
    busy = true;
    const batch = () => {
      const stop = Math.min(target, m.R + per);
      while (m.R < stop) m.step();
      refresh(null, false);
      if (m.R < target && !KIT.reducedMotion()) setTimeout(batch, 40);
      else { while (m.R < target) m.step(); refresh(null, false); busy = false; }
    };
    batch();
  }
  refresh(null, false);
}

function pensView(host, F) {
  const W = F.W, sv = box(720, 272, 'Two pens of windows separated by a fence');
  host.append(sv);
  const xy = (w) => { const s = W.strat[w], i = w - (s ? 120 : 0); return [30 + s * 370 + (i % 12) * 26, 64 + Math.floor(i / 12) * 20]; };
  sv.append(SY.mark(S('rect', { x: 14, y: 46, width: 318, height: 212, rx: 10, class: 'f-none s-line', 'stroke-width': 1.5 }), 's'), SY.mark(S('rect', { x: 384, y: 46, width: 318, height: 212, rx: 10, class: 'f-none s-line', 'stroke-width': 1.5 }), 's'));
  // symbols: each pen is one stratum s
  SY.tag(sv, 330, 34, [{ k: 's' }, '\u2002= 1'], { anchor: 'end' });
  SY.tag(sv, 700, 34, [{ k: 's' }, '\u2002= 2'], { anchor: 'end' });
  const t1 = T(16, 34, '', 't-s'), t2 = T(386, 34, '', 't-s'), fenceG = S('g');
  sv.append(t1, t2, fenceG);
  const dots = [];
  for (let w = 0; w < W.n; w++) { const [x, y] = xy(w); const d = SY.mark(S('circle', { cx: x, cy: y, r: 6.2 }), 'i'); dots.push(d); sv.append(d); }
  const rings = [];
  for (let w = 0; w < W.n; w++) if (W.label[w]) {
    const g = SY.mark(S('g', {}, S('circle', { cx: 0, cy: 0, r: 8.8, class: 'f-none s-acc', 'stroke-width': 2 }), S('circle', { cx: 0, cy: 0, r: 1.8, class: 'f-bg' })), 'g');
    const [x, y] = xy(w); g.setAttribute('transform', `translate(${x} ${y})`);
    rings.push({ g, w, x, y }); sv.append(g);
  }
  let a = null;
  function update(m, sel, oldLab, animate, colourOnly) {
    dots.forEach((d, w) => { d.style.fill = KIT.baseColor(BASES[W.seq[w * 6 + sel]]); });
    if (colourOnly) return;
    let e1 = 0; for (let w = 0; w < 120; w++) e1 += m.lab[w];
    let e2 = 0; for (let w = 120; w < 240; w++) e2 += m.lab[w];
    t1.textContent = `Stratum 1: ${e1} event, ${120 - e1} background`;
    t2.textContent = `Stratum 2: ${e2} event, ${120 - e2} background`;
    clear(fenceG);
    if (m.open) fenceG.append(Ln(358, 46, 358, 128, 's-line', { 'stroke-width': 3 }), Ln(358, 176, 358, 258, 's-line', { 'stroke-width': 3 }), T(358, 156, 'gate open', 't-s t-warn', { 'text-anchor': 'middle' }));
    else fenceG.append(Ln(358, 46, 358, 258, 's-ink', { 'stroke-width': 3 }), T(358, 40, 'fence', 't-s t-mut', { 'text-anchor': 'middle' }));
    if (a) a.cancel();
    if (!oldLab) { const ev = []; for (let w = 0; w < W.n; w++) if (m.lab[w]) ev.push(w); rings.forEach((r, i) => { r.w = ev[i]; }); }
    else {
      for (const grp of m.open ? W.all : W.strata) {
        const inG = new Set(grp), rs = rings.filter((r) => inG.has(r.w)).sort((p, q) => p.w - q.w), ws = grp.filter((w) => m.lab[w]);
        rs.forEach((r, i) => { r.w = ws[i]; });
      }
    }
    const from = rings.map((r) => [r.x, r.y]), to = rings.map((r) => xy(r.w));
    const set = (t) => rings.forEach((r, i) => { r.x = from[i][0] + (to[i][0] - from[i][0]) * t; r.y = from[i][1] + (to[i][1] - from[i][1]) * t; r.g.setAttribute('transform', `translate(${r.x} ${r.y})`); });
    if (animate) a = anim(550, set); else set(1);
  }
  return { update };
}

function decksView(host, F) {
  const W = F.W, sv = box(720, 262, 'Two decks dealt into event and background piles');
  host.append(sv);
  function update(m, sel) {
    clear(sv);
    const ev = [0, 0];
    for (let w = 0; w < W.n; w++) ev[W.strat[w]] += m.lab[w];
    for (let s = 0; s < 2; s++) {
      const y0 = 24 + s * 118, mix = [0, 0, 0, 0];
      for (let w = s * 120; w < s * 120 + 120; w++) mix[W.seq[w * 6 + sel]]++;
      for (let k = 2; k >= 0; k--) sv.append(SY.mark(S('rect', { x: 20 + k * 4, y: y0 + k * 4, width: 62, height: 84, rx: 6, class: 'f-surf s-line', 'stroke-width': 1.2 }), 's'));
      sv.append(T(30, y0 + 40, `deck ${s + 1}`, 't-s'), T(30, y0 + 56, '120 cards', 't-s t-mut'));
      SY.tag(sv, 30, y0 + 76, [{ k: 's' }, `\u2002= ${s + 1}`], { fs: 11 });
      let x = 112;
      sv.append(T(112, y0 + 12, `deck ${s + 1} base mix at ${POS6[sel]}`, 't-s t-mut'));
      mix.forEach((c, b) => { const wd = c / 120 * 170; sv.append(S('rect', { x, y: y0 + 18, width: wd, height: 16, style: { fill: KIT.baseColor(BASES[b]) } })); if (wd > 14) sv.append(T(x + wd / 2, y0 + 30, BASES[b], 't-tile', { 'text-anchor': 'middle' })); x += wd; });
      sv.append(Ln(112, y0 + 58, 300, y0 + 58, 's-mut', { 'marker-end': null }), T(206, y0 + 52, 'deal', 't-s t-mut', { 'text-anchor': 'middle' }));
      const he = ev[s] / 120 * 80, hb = (120 - ev[s]) / 120 * 80;
      sv.append(SY.mark(S('rect', { x: 310, y: y0 + 88 - he, width: 36, height: he, class: 'f-acc' }), 'g'), T(328, y0 + 102, `event ${ev[s]}`, 't-s t-acc', { 'text-anchor': 'middle' }),
        S('rect', { x: 380, y: y0 + 88 - hb, width: 36, height: hb, class: 'f-none s-mut', 'stroke-width': 1.5 }), T(398, y0 + 102, `background ${120 - ev[s]}`, 't-s t-mut', { 'text-anchor': 'middle' }));
    }
    if (m.open) sv.append(S('rect', { x: 10, y: 14, width: 290, height: 236, rx: 10, class: 'f-none s-warn', 'stroke-width': 2, 'stroke-dasharray': '6 4' }), T(155, 258, 'decks combined: one deck of 240, dealt 80 / 160', 't-s t-warn', { 'text-anchor': 'middle' }));
    sv.append(T(460, 30, `all piles together, position ${POS6[sel]}`, 't-s t-mut'));
    [[1, 'event', 60], [0, 'background', 140]].forEach(([l, name, y]) => {
      const c = [0, 0, 0, 0]; let n = 0;
      for (let w = 0; w < W.n; w++) if (m.lab[w] === l) { c[W.seq[w * 6 + sel]]++; n++; }
      sv.append(T(460, y - 6, `${name} pile (${n} cards)`, l ? 't-s t-acc' : 't-s t-mut'));
      SY.tag(sv, 700, y - 6, [{ k: 'g', sub: 'i' }, `\u2002= ${l}`], { anchor: 'end', fs: 11 });
      let x = 460;
      c.forEach((v, b) => { const wd = v / n * 240; sv.append(S('rect', { x, y, width: wd, height: 26, style: { fill: KIT.baseColor(BASES[b]) } })); if (wd > 24) sv.append(T(x + wd / 2, y + 17, `${BASES[b]} ${v}`, 't-tile', { 'text-anchor': 'middle' })); x += wd; });
    });
  }
  return { update };
}

function fencesSummary(panel, F) {
  const W = F.W, R = 499, free = makeRunner(W, F.sc, W.all, 5), fen = F.fen;
  free.ensure(R); fen.ensure(R);
  const sv = box(720, 6 * 56 + 50, 'Shuffled scores per position, fence open and closed');
  const x0 = 120, x1 = 590, sx = (v) => x0 + Math.min(v, 35) / 35 * (x1 - x0);
  const bars = [barOf(free.maxima, R), barOf(fen.maxima, R)];
  for (let j = 0; j < 6; j++) {
    const y0 = 16 + j * 56;
    sv.append(T(8, y0 + 22, POS6[j], 't-l'));
    [free, fen].forEach((run, mI) => {
      const y = y0 + 8 + mI * 22;
      sv.append(T(40, y + 4, mI ? 'closed' : 'open', 't-s t-mut'), Ln(x0, y, x1, y, 'c04-grid'));
      for (let r = 0; r < R; r++) sv.append(S('circle', { cx: sx(run.rows[r][j]), cy: y + (jit(r + j * 999) - 0.5) * 12, r: 1.5, class: 'f-mut', 'fill-opacity': 0.4 }));
      sv.append(SY.mark(Ln(sx(bars[mI]), y - 9, sx(bars[mI]), y + 9, 'c04-barline'), 'q'), SY.mark(diamond(sx(run.obs[j]), y, 6, 'f-acc s-ink', { 'stroke-width': 1 }), 'G2'));
      const p = pAdjMax(run.maxima, R, run.obs[j]);
      sv.append(T(600, y + 4, `p = ${fmtP(p)}${p <= 0.05 ? ' hit' : ''}`, p <= 0.05 ? (j === 4 ? 't-s t-good' : 't-s t-bad') : 't-s t-mut'));
    });
  }
  // symbols, on the top row only: the real score G²_t and the bar q (open fence)
  SY.tag(sv, sx(free.obs[0]), 12, [{ k: 'G2', sub: 't' }], { anchor: 'middle', fs: 11 });
  SY.tag(sv, sx(bars[0]), 12, 'q', { anchor: 'middle', fs: 11 });
  axis(sv, x0, x1, 6 * 56 + 16, 0, 35, 5, 'score (G²); short teal marks = each version\'s bar');
  panel.append(badgeRow(), sv, cap(`Toy data, ${R} shuffles each. Upper strip: fence open; lower strip: fence closed. The diamond is the real score, the same in both. −3 and −2 are hits only with the fence open. Bars: ${f1(bars[0])} open, ${f1(bars[1])} closed.`));
}

function exFences(node) {
  const F = getF();
  const capA = 'Toy data, 240 windows. Events are three times as common in stratum 2, and −3 and −2 have a different base mix in each stratum; the only planted effect is at +2. Shuffle with the fence open, then closed, and compare where the grey noise scores land for −3 and −2.';
  KIT.optionTabs(node, [
    { label: 'Demonstration 1: two pens with a gate', render: (p) => fenceRig(p, F, ['Fence: closed', 'Fence: open'], pensView, capA, 0) },
    { label: 'Demonstration 2: dealing from two decks', render: (p) => fenceRig(p, F, ['Deal each deck separately', 'Combine decks first'], decksView, 'Toy data. Each stratum is its own deck, dealt again into the same pile sizes. Combining the decks first loses the fact that events come mostly from deck 2. The coloured bars show each deck\'s base mix at the chosen position.', 1) },
    { label: 'Demonstration 3: before and after, summary', render: (p) => fencesSummary(p, F) },
  ]);
  node.querySelectorAll('.kit-tabs > button').forEach((b, i) => b.addEventListener('click', () => { if (SYNC[i]) SYNC[i](); }));
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, real }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  const pii = () => m.row(m.sym('pi', { sub: 'r' }), m.paren(m.i('i', 'i')));
  FM = SY.formula(body.querySelector('.c04-symbols'), {
    lead: say('Each window ', m.inline(m.i('i', 'i')), ' belongs to one stratum ', m.inline(m.sym('s', { sub: 'i' })),
      '. Shuffle ', m.inline(m.i('r', 'r')), ' may only hand window ', m.inline(m.i('i', 'i')), ' the label of a window in the same stratum, so every stratum keeps its own number of event labels.'),
    math: [
      m.math(m.sym('g', { sub: 'i', psup: 'r' }), m.o('='), m.sub(m.i('g', 'g'), pii()), m.o(','), m.space(0.8), m.text('with'), m.space(0.6),
        m.sub(m.i('s', 's'), pii()), m.o('='), m.sym('s', { sub: 'i' })),
      m.math(m.sum(m.row(m.i('i', 'i'), m.o(':'), m.sym('s', { sub: 'i' }), m.o('='), m.i('s', 's')), null), m.sym('g', { sub: 'i', psup: 'r' }), m.o('='),
        m.sum(m.row(m.i('i', 'i'), m.o(':'), m.sym('s', { sub: 'i' }), m.o('='), m.i('s', 's')), null), m.sym('g', { sub: 'i' }),
        m.space(0.8), m.text('for every stratum'), m.space(0.4), m.i('s', 's')),
    ],
    source: 'expanded from Methods, "Stratified Westfall–Young max-T calibration and GPD tail", which says WEFT "permutes labels strictly within strata" (shuffling the group labels g_i); the formulas are this page\'s',
    legend: [
      { key: 's', where: 'the two pens (Demonstration 1) or the two decks (Demonstration 2); "closed" in Demonstration 3 means shuffling inside each.' },
      { key: 'i', where: 'one dot (Demonstration 1) or one card (Demonstration 2).' },
      { key: 'g', sub: ['i'], where: 'the rings around event windows (Demonstration 1), or the event and background piles (Demonstration 2).' },
      { key: 'pi', sub: ['r'], where: 'the rings moving when you shuffle; with the gate open they can cross the fence.' },
      { key: 'r', where: 'one press of Shuffle ×1; the count is in the line under the picture.' },
      { key: 'G2', sub: ['t'], where: 'the diamonds (real labels); grey dots are the same scores after each shuffle.' },
      { key: 'q', where: 'the teal line, drawn once 99, 199 … shuffles have run (how it is set is step 4).' },
    ],
  });
  guard(tabbed(body.querySelector('.c04-mount')), exFences);
}
