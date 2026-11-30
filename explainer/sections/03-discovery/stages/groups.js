// Section 03-discovery, stage "groups". See ../DEV.md for the contract.
import { E, K, P1, P2, R, badges, box, caption, cell, fG, fI, fitPair, grid4, line, pattern, row, seg, sum, txt } from '../core.js';

// Symbol layer. SY = ctx.sym, set in mount() before ex10A runs.
let SY = null;
const DOT = '·';

function mixControls(onChange) {
  const st = { k: 4, matched: false };
  const sl = K.slider({ label: 'Share of events that come from group 1', min: 1, max: 7, step: 1, value: 4, format: (v) => v + '/8', onInput: (v) => { st.k = v; onChange(); } });
  const tg = seg(['Background: drawn evenly', 'Background: matched to the events'], (i) => { st.matched = i === 1; onChange(); });
  const reset = K.button('Reset', () => { st.k = 4; st.matched = false; sl.set(4); tg.set(0); onChange(); });
  return { st, el: E('div', {}, row(sl.el, reset), tg.el) };
}
// grid4 appends its 8 letter labels last (row, column, row, column…): rows are the first letter a, columns the second b.
function markLabels(grid) { [...grid.children].slice(-8).forEach((t, n) => SY.mark(t, n % 2 ? 'b' : 'a')); return grid; }
// onState(state) is called after every redraw with the numbers the picture shows (for the expression block).
function ex10A(pane, onState) {
  const ps = [box(300, 220, 'Group 1'), box(300, 220, 'Group 2'), box(300, 220, 'All windows pooled')], mix = box(640, 104, 'Mix of groups');
  ps.forEach((s) => { s.style.maxWidth = '460px'; }); mix.style.maxWidth = '820px';
  const C = mixControls(draw);
  function draw() {
    const s = C.st.k / 8, t = C.st.matched ? s : 0.5;
    const e1 = P1.map((v) => 2 * s * v), e2 = P2.map((v) => 2 * (1 - s) * v), b1 = P1.map((v) => 2 * t * v), b2 = P2.map((v) => 2 * (1 - t) * v);
    const eP = e1.map((v, i) => v + e2[i]), bP = b1.map((v, i) => v + b2[i]);
    const g2s = [];
    [[e1, b1, 'Group 1'], [e2, b2, 'Group 2'], [eP, bP, 'All windows pooled']].forEach(([e, b, title], k) => {
      const svg = ps[k], mx = Math.max(...e, ...b), g = fitPair(e, b).g2, op = (col) => (v) => ({ fill: col, 'fill-opacity': v / mx });
      g2s.push(g);
      const sv = k === 2 ? DOT : 's';
      svg.replaceChildren(SY.mark(txt(0, 14, title, { fw: 600 }), 's'), SY.mark(txt(20, 40, 'events', { fs: 10, color: 'var(--accent)' }), 'g'), SY.mark(txt(165, 40, 'background', { fs: 10 }), 'g'));
      svg.append(markLabels(grid4(20, 56, e, { cw: 30, ch: 24, fill: op('var(--accent)'), label: (v) => fI(v), fs: 9, extra: (c) => SY.mark(c, 'O') })),
        markLabels(grid4(165, 56, b, { cw: 30, ch: 24, fill: op('var(--muted)'), label: (v) => fI(v), fs: 9, extra: (c) => SY.mark(c, 'O') })));
      const warn = k === 2 && g > 16.9;
      svg.append(SY.mark(txt(20, 192, `G² for the pair: ${fG(g)}`, { fw: 600, color: warn ? 'var(--warn)' : null }), 'G2'));
      if (warn) svg.append(txt(20, 208, 'would look like a hit (rule of thumb 16.9)', { fs: 10, color: 'var(--warn)' }));
      // tags: which group, and what the numbers are
      if (k < 2) SY.tag(svg, 296, 14, 's', { after: ` = ${k + 1}`, anchor: 'end' });
      else SY.tag(svg, 296, 14, ['summed over ', { k: 's' }], { anchor: 'end', fs: 12 });
      SY.tag(svg, 80, 167, [{ k: 'O', sub: [sv, { t: '1', k: 'g' }, 'a', 'b'] }], { anchor: 'middle', fs: 14 });
      SY.tag(svg, 225, 167, [{ k: 'O', sub: [sv, { t: '0', k: 'g' }, 'a', 'b'] }], { anchor: 'middle', fs: 14 });
    });
    mix.replaceChildren();
    [['events', s], ['background', t]].forEach(([l, v], r) => {
      const y = 12 + r * 32, gv = { t: r ? '0' : '1', k: 'g' };
      mix.append(txt(190, y + 14, `${l}: ${Math.round(v * 8)}/8 from group 1`, { anchor: 'end', fs: 10 }), R(200, y, 240 * v, 20, { fill: 'var(--ink)', opacity: 0.55 }), R(200 + 240 * v, y, 240 * (1 - v), 20, { fill: 'var(--line)' }), R(200, y, 240, 20, { fill: 'none', stroke: 'var(--line)' }));
      SY.tag(mix, 452, y + 15, [{ k: 'N', sub: [{ t: '1', k: 's' }, gv] }, ' / ', { k: 'N', sub: [DOT, gv] }, ` = ${Math.round(v * 8)}/8`], { fs: 13 });
    });
    mix.append(txt(200, 94, 'dark = group 1, light = group 2', { fs: 9, cls: 'd3-mut' }));
    if (onState) onState({ k: C.st.k, matched: C.st.matched, s, t, e1, e2, b1, b2, eP, bP, g2s });
  }
  pane.append(badges(K.toyBadge()), C.el, E('div', { class: 'd3-flex' }, cell(ps[0]), cell(ps[1])), E('div', { class: 'd3-scroll' }, mix), E('div', { class: 'd3-flex' }, cell(ps[2])),
    caption("Inside each group events and background are identical, so there is nothing to find (toy data). Slide the mix: the pooled tables drift apart and G² climbs, with no change inside either group. Now switch the background to 'matched' and slide again. The false pattern cannot form."));
  return draw;
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m, words = (s) => m.text(s.replace(/^ | $/g, '\u00a0'));
  const one = { t: '1', k: 'g' }, zero = { t: '0', k: 'g' };
  const O = (...sub) => m.sym('O', { sub }), N = (...sub) => m.sym('N', { sub });
  const sumS = () => m.sum(m.i('s', 's'));
  const pct = (x) => (100 * x).toFixed(1).replace(/\.0$/, '') + '%';
  let block = null;

  function render(st) {
    const n1 = sum(st.e1), n0 = sum(st.b1), m1 = sum(st.e2), m0 = sum(st.b2), NE = n1 + m1, NB = n0 + m0;
    const AA = 0, AT = 3; // a same-letter cell and a partner-letter cell
    const L = (a, b) => [{ t: a, k: 'a' }, { t: b, k: 'b' }];
    const frac = (top, bottom) => m.frac(top, bottom);
    const opts = {
      lead: 'Each count now carries one more label, s, for the group it came from. Pooling adds the groups together. The trouble is that events and background are added in different proportions.',
      math: [
        m.math(O(DOT, 'g', 'a', 'b'), m.o('='), sumS(), O('s', 'g', 'a', 'b')),
        m.math(N('s', 'g'), m.o('='), m.sum(m.row(m.i('a', 'a'), m.o(','), m.i('b', 'b'))), O('s', 'g', 'a', 'b')),
        m.math(frac(O('s', one, 'a', 'b'), N('s', one)), m.o('='), frac(O('s', zero, 'a', 'b'), N('s', zero)),
          m.space(0.6), m.o('⇒'), m.space(0.6), m.sym('G2'), m.o('='), m.n('0'), m.space(0.6), words('in each group')),
        m.math(frac(O(DOT, 'g', 'a', 'b'), N(DOT, 'g')), m.o('='), sumS(), frac(N('s', 'g'), N(DOT, 'g')), m.o('·'), frac(O('s', zero, 'a', 'b'), N('s', zero))),
      ],
      source: 'Methods, "Exact stratified difference-in-differences contrasts", where s is the stratum and a dot in place of an index means "added up over that index". The Methods state the rule (strata that differ in base composition are not pooled); the lines above spell out why, in the paper\'s notation',
      legend: [
        { key: 's', means: 'which group (stratum) a window comes from: here, one of two kinds of place in the genome. In the real runs, the three letters at the mutated site.', where: 'the Group 1 and Group 2 panels (s = 1, 2); the pooled panel adds them up.' },
        { key: 'O', sub: ['s', 'g', 'a', 'b'], where: 'the numbers in the Group 1 and Group 2 panels.' },
        { key: 'O', sub: [DOT, 'g', 'a', 'b'], means: 'the pooled count: the same cell added up over both groups', where: 'the numbers in the pooled panel.' },
        { key: 'N', sub: ['s', 'g'], means: 'the number of windows on side g that come from group s. Divided by the side\'s total, it is that side\'s share from group s', where: 'the grey bars: the dark part is the share from group 1.' },
        { key: 'g', where: 'events (left grid, g = 1) or background (right grid, g = 0) in every panel.' },
        { key: 'a', where: 'the row of each grid.' },
        { key: 'b', where: 'the column of each grid.' },
        { key: 'G2', where: 'the line under each panel.' },
      ],
      expanded: [
        { note: `Inside each group the event table is the background table scaled up or down. Same-letter cell A, A in group 1, at the current mix: the same share of each side's windows, so there is no pair pattern and G² = ${fG(st.g2s[0])} (group 1) and ${fG(st.g2s[1])} (group 2).`,
          math: m.math(frac(O({ t: '1', k: 's' }, one, ...L('A', 'A')), N({ t: '1', k: 's' }, one)), m.o('='), frac(m.n(fI(st.e1[AA])), m.n(fI(n1))), m.o('='), m.n(pct(st.e1[AA] / n1)),
            m.space(1.5), frac(O({ t: '1', k: 's' }, zero, ...L('A', 'A')), N({ t: '1', k: 's' }, zero)), m.o('='), frac(m.n(fI(st.b1[AA])), m.n(fI(n0))), m.o('='), m.n(pct(st.b1[AA] / n0))) },
        { note: 'The pooled tables are each a mix of the two groups\' own tables (last line above). Both sides use the same group tables; only the weights differ. The weights are the shares set by the slider:',
          math: m.math(words('events: '), frac(N({ t: '1', k: 's' }, one), N(DOT, one)), m.o('='), m.n(`${st.k}/8`), m.space(1.5),
            words('background: '), frac(N({ t: '1', k: 's' }, zero), N(DOT, zero)), m.o('='), m.n(`${Math.round(st.t * 8)}/8`)) },
        { note: 'Group 1 favours same-letter pairs such as A, A and group 2 favours partner pairs such as A, T. ' + (st.s === st.t
            ? 'At the current setting events and background take the same share from each group, so the two pooled tables are the same mix and there is no pattern. '
            : `Here events lean more on group ${st.s > st.t ? 1 : 2} than background does, so the pooled events get more ${st.s > st.t ? 'A, A and less A, T' : 'A, T and less A, A'} than the pooled background. The event-to-background ratio now depends on the pair of letters together: a pair pattern no single group has. `)
            + `Pooled G² = ${fG(st.g2s[2])}${st.g2s[2] > 16.9 ? ', above the rule of thumb of 16.9' : ''}.`,
          math: m.math(frac(O(DOT, one, ...L('A', 'A')), N(DOT, one)), m.o('='), m.n(pct(st.eP[AA] / NE)), m.space(0.6),
            frac(O(DOT, zero, ...L('A', 'A')), N(DOT, zero)), m.o('='), m.n(pct(st.bP[AA] / NB)), m.space(1.8),
            frac(O(DOT, one, ...L('A', 'T')), N(DOT, one)), m.o('='), m.n(pct(st.eP[AT] / NE)), m.space(0.6),
            frac(O(DOT, zero, ...L('A', 'T')), N(DOT, zero)), m.o('='), m.n(pct(st.bP[AT] / NB))) },
        { note: 'Remedy 1, matched background: each event brings background windows from its own group, so both sides have the same share from every group by construction. The two pooled tables are then the same mix and G² stays at 0 wherever the slider is (try "Background: matched to the events").',
          math: m.math(frac(N('s', zero), N(DOT, zero)), m.o('='), frac(N('s', one), N(DOT, one)), m.space(0.6), words('for every '), m.i('s', 's')) },
        { note: 'Remedy 2, shuffling inside groups: to judge chance, the labels g are shuffled only among windows with the same s. Every shuffled copy keeps how many events and background windows each group has, so it has the same mix as the real data, and any G² that the mix alone could create shows up in the shuffles too.',
          math: m.math(N('s', 'g'), words(' unchanged by the shuffle, for every '), m.i('s', 's'), words(' and '), m.i('g', 'g')) },
      ],
    };
    if (block) block.set(opts); else block = SY.formula(body.querySelector('.d3-symbols'), opts);
  }
  const draw = ex10A(body.querySelector('.d3-mount'), render);
  draw();
}
