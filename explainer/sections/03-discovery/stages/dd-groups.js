// Section 03-discovery, stage "dd-groups". See ../DEV.md for the contract.
import { B4, DASH, E, G12, K, R, S, badges, box, caption, cell, clamp, contrastOf, divFill, ease, fG, fitContrastGrouped, g12Data, g2Of, line, ln, row, seg, small, sum, tapeG, txt } from '../core.js';

let SY = null; // ctx.sym, set in mount()
const f2 = (v) => (Math.abs(v) < 0.005 ? 0 : v).toFixed(2);

/** Everything the picture and the expression block show for preset pi (same fits as core.g12Data, split up for display). */
const MEMO = [];
function stats(pi) { return (MEMO[pi] = MEMO[pi] || stats0(pi)); }
function stats0(pi) {
  const D = g12Data(pi), G = fitContrastGrouped(D.gs), obs = D.gs.flat();
  const contrib = D.gs.map((_, s) => { let a = 0; for (let t = 0; t < 4; t++) G.fit1[4 * s + t].forEach((v, x) => { if (v > 0) a += v * ln(v / G.fit0[4 * s + t][x]); }); return 2 * a; });
  return { D, G, contrib, shift: contrastOf(G.fit1.slice(0, 4)), gNull: g2Of(obs, G.fit0), gShift: g2Of(obs, G.fit1),
    ev: [0, 1].map((c) => D.gs.map((g) => sum(g[2 * c]))) }; // ev[c][s]: event windows of process c in group s
}

const DY = 14; // room under the bars for the process tags
function ex12A(pane, onData) {
  let pi = 0, pooledShown = false, tested = false, anim = null;
  const ps = [box(280, 292 + DY, 'Group 1'), box(280, 292 + DY, 'Group 2'), box(280, 292 + DY, 'Groups pooled')], shared = box(680, 104, 'Shared shift across groups');
  function panel(svg, title, tabs, c, g, grow, flag, s, shift) {
    const mx = Math.max(...tabs.flat()), sc = (90 / mx) * grow, LAB = ['events 1', 'backgr. 1', 'events 2', 'backgr. 2'];
    svg.replaceChildren(txt(0, 14, title, { fw: 600 }), SY.mark(txt(0, 30, `G² for the contrast: ${fG(g)}`, { fs: 10, fw: 600, color: flag ? 'var(--warn)' : null }), 'G2'));
    if (flag) svg.append(txt(170, 30, flag, { fs: 10, color: 'var(--warn)' }));
    if (s != null) SY.tag(svg, 276, 14, 's', { after: ` = ${s + 1}`, anchor: 'end' });
    else SY.tag(svg, 276, 14, ['added up over ', { k: 's' }], { anchor: 'end', fs: 11 });
    tabs.forEach((t, q) => { t.forEach((v, x) => svg.append(SY.mark(R(14 + q * 66 + x * 15, 132 - v * sc, 14, v * sc, { fill: q % 2 ? 'var(--muted)' : 'var(--accent)' }, S('title', {}, `${LAB[q]}, ${B4[x]}: ${v}`)), 'O'))); svg.append(SY.mark(txt(14 + q * 66 + 30, 146, LAB[q], { anchor: 'middle', fs: 8, cls: 'd3-mut' }), 'g')); });
    [0, 1].forEach((cv) => SY.tag(svg, 77 + cv * 132, 160, 'cproc', { after: ` = ${cv}`, anchor: 'middle', fs: 11 }));
    const base = 210 + DY;
    svg.append(line(10, 132, 274, 132), line(20, base, 260, base, { stroke: 'var(--muted)' }), txt(10, 166 + DY, 'contrast per letter (centred)', { fs: 9, cls: 'd3-mut' }));
    c.forEach((v, x) => { const hh = clamp(v, -1.4, 1.4) * 40 * grow; svg.append(R(40 + x * 55, hh >= 0 ? base - hh : base, 26, Math.abs(hh), divFill(v, 0.0001), S('title', {}, `${B4[x]}: ${v.toFixed(2)}`)), SY.mark(txt(53 + x * 55, 284 + DY, B4[x], { anchor: 'middle', fw: 700, color: K.baseColor(B4[x]) }), 'a')); });
    if (shift) shift.forEach((v, x) => { const hh = clamp(v, -1.4, 1.4) * 40; if (Math.abs(hh) > 0.5) svg.append(R(38 + x * 55, hh >= 0 ? base - hh : base, 30, Math.abs(hh), { ...DASH, 'pointer-events': 'none' }, S('title', {}, `shared shift, ${B4[x]}: ${v.toFixed(2)}`))); });
  }
  function draw(grow = 1) {
    const T = stats(pi), D = T.D;
    D.gs.forEach((tabs, s) => panel(ps[s], `Group ${s + 1}`, tabs, D.cIn[s], D.gIn[s], 1, null, s, tested ? T.shift : null));
    if (pooledShown) panel(ps[2], 'Groups pooled', D.pooled, D.cPool, D.gPool, grow, D.gPool > 7.8 ? (D.gShared < 7.8 ? 'false alarm' : 'above the band') : null, null, null);
    else ps[2].replaceChildren(txt(0, 14, 'Groups pooled', { fw: 600 }), txt(0, 40, 'Press "Pool the groups".', { cls: 'd3-mut' }));
    if (tested) {
      shared.replaceChildren(SY.mark(tapeG(20, 18, T.contrib, { scale: 10, w: 600, band: [7.8, 3], label: `Shared across groups (what the method reports): G² = ${fG(D.gShared)}` + (D.gShared > 7.8 ? ' · above the band' : '') }), 'G2'));
      SY.tag(shared, 20, 80, ['made of: ', { k: 's' }, ` = 1 adds ${f2(T.contrib[0])}, `, { k: 's' }, ` = 2 adds ${f2(T.contrib[1])}; together `, { k: 'G2', sub: ['dd'] }, ` = ${f2(D.gShared)}`], { fs: 11 });
      shared.append(txt(20, 98, T.shift.some((v) => Math.abs(v) > 0.0125) ? 'Dashed outlines in the group panels: the one shift, the same in both groups, that the test allows.' : 'The best shared shift is zero, so there are no dashed outlines in the group panels.', { fs: 10, cls: 'd3-mut' }));
    } else shared.replaceChildren(txt(20, 30, 'Press "Test inside groups".', { cls: 'd3-mut' }));
    onData(T);
  }
  pane.append(badges(K.toyBadge()), seg(G12.map((p) => p.lab), (i) => { pi = i; draw(); }).el,
    row(K.button('Pool the groups', () => { if (anim) anim.cancel(); pooledShown = true; anim = K.animate(700, (t) => draw(ease(t))); }), K.button('Test inside groups', () => { tested = true; draw(); }), K.button('Reset', () => { if (anim) anim.cancel(); pooledShown = false; tested = false; draw(); })),
    E('div', { class: 'd3-flex' }, cell(ps[0]), cell(ps[1]), cell(ps[2])), E('div', { class: 'd3-scroll' }, shared),
    small('Bars, left to right in each panel: process 1 events, process 1 background, process 2 events, process 2 background; letters A, C, G, T within each.'),
    caption('Two processes, two groups, one position (toy data). In the first preset neither group shows any difference between the processes, yet pooling the groups produces one, because the processes draw on the groups in different proportions. Testing inside groups reports zero. In the second preset both groups agree on the same shift, and it is reported.'));
  draw();
}

// ---------- the expression block ----------
function blockOpts(m, T) {
  const D = T.D, words = (s) => m.text(s), dot = { t: '·', k: null };
  const O = (sub) => m.sym('O', { sub }), Ex = (sub, sup) => m.sym('E', { sub, sup });
  const full = ['s', 'cproc', 'g', 'a', 'b'], toy = ['s', 'cproc', 'g', 'a'];
  const shiftSup = [{ t: 'shift', k: null }];
  const n = (v) => m.n(f2(v)); // two decimals, so that the parts visibly add up
  const sumSCG = () => [m.sum(m.row(m.i('s', 's'))), m.sum(m.row(m.i('c', 'cproc'), m.o(','), m.i('g', 'g'))), m.sum(m.i('a', 'a'))];
  const keep = (sub) => m.math(Ex(sub), m.o('='), O(sub));
  const sign = (v) => (v < -0.005 ? '−' : '+') + Math.abs(v).toFixed(2);
  const preset0 = T.ev[0][0] !== T.ev[1][0];
  return {
    lead: 'Add one more label to every count: s, the group (stratum) it falls in. The paper writes the contrast made inside groups, for the pair of positions (i, j), as:',
    math: m.math(m.sym('G2', { sub: ['dd'] }), m.paren(m.i('i', 'i'), m.o(','), m.i('j', 'j')), m.o('='), m.n('2'),
      m.sum(m.row(m.i('s', 's'), m.o('='), m.n('1')), m.i('S', 's')), m.sum(m.row(m.i('c', 'cproc'), m.o(','), m.i('g', 'g'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1')))),
      m.sum(m.row(m.i('a', 'a'), m.o(','), m.i('b', 'b'), m.o('='), m.n('0')), m.n('3')), O(full), m.ln(), m.frac(O(full), Ex(full))),
    source: 'Methods, "Exact stratified difference-in-differences contrasts", equation 2',
    legend: [
      { key: 's', where: 'Group 1 is s = 1, Group 2 is s = 2 (tag at the top right of each panel). The third panel adds the groups up.' },
      { key: 'cproc', means: 'which of the two mutation processes: c = 0 for process 1, c = 1 for process 2. Not the c used elsewhere in this section for the letter at a third position.', where: 'the tags under the bars: the left two sets of bars are c = 0, the right two c = 1.' },
      { key: 'g', where: 'the bar labels: "events" is g = 1, "backgr." is g = 0.' },
      { key: 'a', where: 'the letters A, C, G, T: the four bars inside each set, and the letters under the contrast bars.' },
      { key: 'O', sub: full, where: 'the bar heights (the toy has one position, so there is no b).' },
      { key: 'E', sub: full, means: 'the expected table: what the counts would be if, inside every group, the two processes had the same event-to-background pattern', where: 'not drawn.' },
      { key: 'G2', sub: ['dd'], where: 'the orange tape under the panels (what the method reports). The "G² for the contrast" at the top of a panel is the same kind of test for that group alone.' },
      { key: 'i', where: 'not drawn: the toy looks at a single position, so there is no second offset j and no second letter b.' },
      { key: 'j', where: 'not drawn (see i).' },
    ],
    expanded: [
      { note: 'This toy uses one position instead of a pair, so b drops out everywhere below: each count is O with four labels, and each group has 2 processes × 2 sides × 4 letters = 16 counts, the 16 bars of its panel. For example, process 1 events with letter A in group 1:',
        math: m.math(O([{ t: '1', k: 's' }, { t: '0', k: 'cproc' }, { t: '1', k: 'g' }, { t: 'A', k: 'a' }]), m.o('='), m.n(String(D.gs[0][0][0]))) },
      { note: 'What E holds fixed, in every group separately (a dot means "added up over that label"). First, the letter counts at each position, for each process and each side. So neither a process\'s own letter preferences nor how many of its mutations fall in each group can pass for a difference. In the one-position toy this is the total height of each set of four bars.',
        math: [keep(['s', 'cproc', 'g', 'a', dot]), keep(['s', 'cproc', 'g', dot, 'b'])] },
      { note: 'Second, events and background added together keep each process\'s pair counts in each group: each process keeps the sequence background of its own sites there.', math: keep(['s', 'cproc', dot, 'a', 'b']) },
      { note: 'Third, the two processes added together keep each group\'s event-to-background pattern. Each group keeps its own pattern, but the two processes must share it. With only these totals kept, E has no difference between the processes in any group.', math: keep(['s', dot, 'g', 'a', 'b']) },
      { note: 'What the calculation behind this picture (and the method\'s code) then measures. It fits a second table that keeps all of the above plus one more set of totals: the counts added up over the groups. That frees exactly one thing: a shift in the pattern between the two processes, the same in every group (the dashed outlines). G² is how much that one shared shift improves on E, added up group by group:',
        math: [m.math(Ex(toy, shiftSup), m.o(':'), m.space(0.4), words('also keeps'), m.space(0.4), O([dot, 'cproc', 'g', 'a'])),
          m.math(m.sym('G2', { sub: ['dd'] }), m.o('='), m.n('2'), ...sumSCG(), Ex(toy, shiftSup), m.ln(), m.frac(Ex(toy, shiftSup), Ex(toy)), m.o('='), n(T.contrib[0]), m.o('+'), n(T.contrib[1]), m.o('='), n(D.gShared))] },
      { note: 'The same number another way. The two per-group G² values at the top of the panels (O against E inside each group) add up to all the disagreement there is. The shared shift accounts for part of it; whatever is left points different ways in different groups and is not counted.' + (D.gIn[0] + D.gIn[1] < 0.005 ? ' In this preset there is no disagreement at all.' : T.gShift < 0.005 ? ' In this preset nothing is left over: both groups need exactly the same shift.' : ''),
        math: m.math(n(D.gIn[0]), m.o('+'), n(D.gIn[1]), m.o('−'), n(T.gShift), m.o('='), n(D.gShared), m.space(1), m.paren(words('all disagreement − what one shared shift cannot explain'))) },
      { note: `Why a pattern pointing opposite ways in two groups adds up to nothing: the shift is fitted to the counts added up over the groups, where +x in one group and −x in the other cancel. The best single shift is then zero, the second table equals E, and G² is zero. A difference counts only as far as the groups agree on it. In this preset the shared shift (on the log scale, centred) is A ${sign(T.shift[0])}, C ${sign(T.shift[1])}, G ${sign(T.shift[2])}, T ${sign(T.shift[3])}.` },
      { note: `The pooled version adds the groups up first and fits one table with the same totals but no s. ${preset0 ? `Here process 1 has ${T.ev[0][0]} of its event windows in group 1 and ${T.ev[0][1]} in group 2; process 2 has ${T.ev[1][0]} and ${T.ev[1][1]}. Pooled, process 1 looks like group 1 and process 2 like group 2, so the difference between the groups shows up as a difference between the processes.` : 'When the processes draw on the groups in different proportions, pooled process 1 looks mostly like one group and process 2 like the other, so a difference between the groups shows up as a difference between the processes.'} Inside groups every comparison is between the two processes in the same group, so the mix cannot enter.`,
        math: [m.math(O([dot, 'cproc', 'g', 'a']), m.o('='), m.sum(m.i('s', 's')), O(toy)),
          m.math(words('pooled: '), m.sym('G2'), m.o('='), n(D.gPool), m.space(1.5), words('inside groups: '), m.sym('G2', { sub: ['dd'] }), m.o('='), n(D.gShared))] },
    ],
  };
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  let block = null, last = null;
  ex12A(body.querySelector('.d3-mount'), (T) => { if (T === last) return; last = T; if (block) block.set(blockOpts(m, T)); });
  block = SY.formula(body.querySelector('.d3-symbols'), blockOpts(m, last));
}
