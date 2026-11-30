// Section 03-discovery, stage "order3". See ../DEV.md for the contract.
import { B4, DASH, E, K, R, S, TRI, badges, box, caption, cell, clamp, f1, fG, fitTriple, grid4, piece, range, row, tapeG, txt } from '../core.js';

// Symbol layer. SY = ctx.sym, set in mount() before ex9A runs.
let SY = null;
const DOT = '·';
// The four kinds of total the rescaling holds fixed, in the order of core.js tripleMargins(): kind 0..3.
// Subscripts: g, a, b, c with a dot where the letter has been added up over.
const KIND_SUB = [['g', 'a', 'b', DOT], ['g', 'a', DOT, 'c'], ['g', DOT, 'b', 'c'], [DOT, 'a', 'b', 'c']];

function pairTabs3(t) { const z = () => new Array(16).fill(0), p = [z(), z(), z()]; t.forEach((v, i) => { const a = i >> 4, b = (i >> 2) & 3, c = i & 3; p[0][4 * a + b] += v; p[1][4 * a + c] += v; p[2][4 * b + c] += v; }); return p; }
// grid4 appends its 8 letter labels last (row, column, row, column…): mark rows with one key and columns with another.
function markLabels(grid, rowKey, colKey) {
  const labs = [...grid.children].slice(-8);
  labs.forEach((t, n) => SY.mark(t, n % 2 ? colKey : rowKey));
  return grid;
}
function ex9A(pane) {
  const F = fitTriple(TRI.ev, TRI.bg, 4, true), shots = F.shots, fitEnd = F.fit;
  const pieces = [TRI.ev, TRI.bg].flatMap((t, g) => t.map((o, i) => piece(o, fitEnd[g][i])));
  const sv = [box(590, 306, 'Event table for three positions'), box(590, 306, 'Background table for three positions')], tape = box(680, 70, 'G² tape'), msg = E('p', { class: 'd3-readout' });
  let step = 1, fitShow = fitEnd, anim = null;
  const HALF = ['positions 1 and 2', 'positions 1 and 3', 'positions 2 and 3', 'merged 64 cells'];
  function draw() {
    sv.forEach((svg, g) => {
      const obs = g ? TRI.bg : TRI.ev, col = g ? 'var(--muted)' : 'var(--accent)', cw = 30, ch = 24, side = (v) => Math.sqrt(clamp(v / 10, 0, 1.4)) * 22;
      const gv = { t: g ? '0' : '1', k: 'g' };
      svg.replaceChildren(SY.mark(txt(0, 14, g ? 'background (64 cells)' : 'events (64 cells)', { fw: 600 }), 'g'));
      range(4).forEach((c3) => {
        const lab = txt(30 + c3 * 140, 34, '', { fs: 9, color: K.baseColor(B4[c3]), fw: 700 });
        lab.append('position 3 is ', SY.mark(S('tspan', {}, B4[c3]), 'c'));
        svg.append(lab);
        const grid = grid4(40 + c3 * 140, 52, range(16).map((k) => 16 * (k >> 2) + 4 * (k & 3) + c3), { cw, ch, labels: c3 === 0, extra: (cel, i, _k, cx, cy) => {
          const s = side(obs[i]); cel.append(SY.mark(R(cx + (cw - s) / 2, cy + (ch - s) / 2, s, s, { fill: col, opacity: 0.8 }), 'O'));
          if (step >= 3) { const se = side(fitShow[g][i]); cel.append(SY.mark(R(cx + (cw - se) / 2, cy + (ch - se) / 2, se, se, { ...DASH, 'stroke-width': 1 }), 'E')); }
          if (step >= 4) { const sp = Math.sqrt(pieces[g * 64 + i] / 1.6) * 9; cel.append(SY.mark(R(cx + cw - sp - 1, cy + ch - sp - 1, sp, sp, { fill: 'var(--warn)', 'fill-opacity': 0.8 }), 'G2')); }
        }, title: (i) => `observed ${obs[i]}` + (step >= 3 ? `, expected ${f1(fitShow[g][i])}` : '') });
        svg.append(c3 === 0 ? markLabels(grid, 'a', 'b') : grid);
      });
      // tags: which letter runs where, which side, and what the squares are
      SY.tag(svg, 27, 34, [{ k: 'c' }, ' →'], { anchor: 'end', fs: 11 });
      SY.tag(svg, 30, 48, [{ k: 'b' }, ' →'], { anchor: 'end', fs: 11 });
      SY.tag(svg, 8, 96, [{ k: 'a' }, ' ↓'], { anchor: 'middle', fs: 11 });
      SY.tag(svg, 585, 14, 'g', { after: g ? ' = 0' : ' = 1', anchor: 'end' });
      SY.tag(svg, 40, 168, [{ k: 'O', sub: [gv, 'a', 'b', 'c'] }, ' = solid square'], { fs: 13 });
      if (step >= 3) SY.tag(svg, 200, 168, [{ k: 'E', sub: [gv, 'a', 'b', 'c'] }, ' = dashed square'], { fs: 13 });
      if (step >= 4) SY.tag(svg, 380, 168, [{ k: 'G2' }, ' piece = orange corner'], { fs: 13 });
      if (step >= 2) {
        const pt = pairTabs3(obs), same = pairTabs3(TRI.ev).every((t, k) => t.every((v, i) => v === pairTabs3(TRI.bg)[k][i]));
        const keys = [['a', 'b'], ['a', 'c'], ['b', 'c']];
        ['positions 1 and 2', '1 and 3', '2 and 3'].forEach((l, k) => {
          svg.append(txt(40 + k * 150, 186, l, { fs: 9, cls: 'd3-mut' }));
          svg.append(markLabels(grid4(40 + k * 150, 206, pt[k], { cw: 22, ch: 18, label: (v) => v, fs: 8 }), ...keys[k]));
          SY.tag(svg, 40 + k * 150, 294, [{ k: 'O', sub: KIND_SUB[k].map((x) => (x === 'g' ? gv : x)) }], { fs: 13 });
        });
        svg.append(txt(500, 236, same ? '✓ same as' : '✗ differs from', { fs: 10, fw: 600, color: same ? 'var(--good)' : 'var(--bad)' }), txt(500, 250, g ? 'events' : 'background', { fs: 10 }));
      }
    });
    tape.replaceChildren(step >= 4 ? tapeG(20, 18, pieces, { scale: 600 / 90, band: [40.1, 27], w: 620 }) : txt(20, 30, 'The gap appears at step 4.', { cls: 'd3-mut' }));
    if (step >= 4) {
      SY.tag(tape, 670, 58, [{ k: 'G2', sub: 'i,j,k' }, ' = whole tape'], { anchor: 'end', fs: 13 });
      SY.tag(tape, 20 + 27 * (600 / 90), 58, [{ k: 'df' }, ' = 27 at the dashed tick'], { anchor: 'middle', fs: 13 });
    }
  }
  function rescale() {
    if (anim) anim.cancel(); let k = 0;
    const tick = () => {
      fitShow = shots[k].fit;
      if (k === 0) msg.textContent = 'Start: every expected cell is 1.';
      else {
        const kind = shots[k].kind;
        msg.replaceChildren(`Half-step ${k} of 4: keeping the totals for ${HALF[kind]} (`, SY.m.inline(SY.m.sym('E', { sub: KIND_SUB[kind] }), SY.m.o('='), SY.m.sym('O', { sub: KIND_SUB[kind] })), ').');
      }
      draw(); if (k < 4 && k < shots.length - 1) { k++; anim = K.animate(600, () => {}, tick); }
    };
    tick();
  }
  const rbtn = K.button('Show the rescaling', rescale);
  K.stepper(pane, [
    { title: 'Observed: 64 cells per group', text: 'Square area = count. Events pile up on 16 of the 64 combinations of three letters; the background is spread evenly.', enter: () => { step = 1; draw(); } },
    { title: 'Every pair table is flat', text: 'Summing the 64 cells down to each pair of positions gives 16 everywhere, in events and in background. So a pair test, or a single-position test, sees nothing here.', enter: () => { step = 2; draw(); } },
    { title: 'Expected, built from the pairs', text: 'Dashed squares: the expected table. It is rescaled until it has the same pair tables as the observed one (in each group) and the same merged cells (events plus background). Those are the things it is allowed to copy. 7 on the 16 special cells, 3 elsewhere.', enter: () => { step = 3; fitShow = fitEnd; draw(); } },
    { title: 'The gap', text: `Orange pieces are each cell's share of G². What they measure is the one thing the expected table was not allowed to copy: a three-letter pattern that differs between events and background. Total G² = ${fG(F.g2)}.`, enter: () => { step = 4; fitShow = fitEnd; msg.textContent = ''; draw(); } },
  ]);
  pane.prepend(badges(K.toyBadge()));
  sv.forEach((s) => { s.style.maxWidth = '820px'; });
  pane.append(row(rbtn, msg), E('div', { class: 'd3-scroll' }, sv[0]), E('div', { class: 'd3-scroll' }, sv[1]), E('div', { class: 'd3-scroll' }, tape),
    caption('A toy in which no single position and no pair shows anything, yet the three together do: events pile up on 16 of the 64 combinations. Only a three-position test can see this. Real examples are rarely this pure. The "Show the rescaling" button runs the four half-steps once; this toy settles in one round.'));
  draw();
  return F;
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const F = ex9A(body.querySelector('.d3-mount'));

  // ---------- the expression block ----------
  const m = SY.m;
  const O = (...sub) => m.sym('O', { sub }), Ex = (...sub) => m.sym('E', { sub });
  const one = { t: '1', k: 'g' }, zero = { t: '0', k: 'g' };
  const words = (s) => m.text(s.replace(/^ | $/g, '\u00a0'));
  const sumG = m.sum(m.row(m.i('g', 'g'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1'))));
  const sumL = (k) => m.sum(m.row(m.i(k, k), m.o('='), m.n('0')), m.n('3'));
  // live numbers from the same fit the picture uses: cell (A, A, A) is one of the 16 special cells, (A, A, C) an ordinary one
  const cellLine = (lab, i) => m.math(
    O(one, ...lab), m.o('='), m.n(String(TRI.ev[i])), m.o(','), m.space(0.3), Ex(one, ...lab), m.o('='), m.n(f1(F.fit[0][i])), m.space(1.5),
    O(zero, ...lab), m.o('='), m.n(String(TRI.bg[i])), m.o(','), m.space(0.3), Ex(zero, ...lab), m.o('='), m.n(f1(F.fit[1][i])));
  const L = (a, b, c) => [{ t: a, k: 'a' }, { t: b, k: 'b' }, { t: c, k: 'c' }];
  const READ = ['positions 1 and 2 together, events and background each', 'positions 1 and 3 together, each side', 'positions 2 and 3 together, each side', 'each three-letter combination, both sides added'];
  const keep = (sub, n) => m.math(Ex(...sub), m.o('='), O(...sub), m.space(1), words(`(${READ[n]})`));

  SY.formula(body.querySelector('.d3-symbols'), {
    lead: 'The test for three positions is the same sum as for a pair, now taken over all 2 × 64 = 128 cells: in every cell, the observed count is set against the expected one.',
    math: m.math(m.sym('G2', { sub: ['i', 'j', 'k'] }), m.o('='), m.n('2'), sumG, sumL('a'), sumL('b'), sumL('c'),
      O('g', 'a', 'b', 'c'), m.ln(), m.frac(O('g', 'a', 'b', 'c'), Ex('g', 'a', 'b', 'c'))),
    source: 'Methods, equation 1, written out for a triple of offsets (i, j, k). The Methods describe it in words: order-3 tests at triple (i, j, k) fit the 2 × 4³ all-two-way-margins IPF model (df = 27)',
    legend: [
      { key: 'G2', sub: ['i', 'j', 'k'], where: 'the whole orange tape at step 4; each orange corner in a cell is that cell\'s share.' },
      { key: 'O', sub: ['g', 'a', 'b', 'c'], where: 'the solid squares (area = count).' },
      { key: 'E', sub: ['g', 'a', 'b', 'c'], where: 'the dashed squares, from step 3.' },
      { key: 'g', where: 'which picture: events on top (g = 1), background below (g = 0).' },
      { key: 'a', where: 'the row inside each small grid.' },
      { key: 'b', where: 'the column inside each small grid.' },
      { key: 'c', means: 'the letter at the third position of the shape. (A later step uses another c, for the process; that is a different symbol.)', where: 'which of the four small grids: "position 3 is A, C, G or T".' },
      { key: 'i', means: 'where the first position sits, counted from the event', where: 'not drawn (the toy has no real offsets). In the caution above, (i, j, k) = (−4, −3, +2).' },
      { key: 'j', where: 'not drawn; −3 in the caution above.' },
      { key: 'k', where: 'not drawn; +2 in the caution above.' },
      { key: 'df', where: 'the dashed tick on the tape, at 27.' },
    ],
    expanded: [
      { note: 'A dot in place of a letter means "added up over that letter". For example, the number of event windows with letter a at position 1 and b at position 2, whatever sits at position 3, is one cell of the "positions 1 and 2" table at step 2:',
        math: m.math(O('g', 'a', 'b', '·'), m.o('='), m.sum(m.i('c', 'c')), O('g', 'a', 'b', 'c')) },
      { note: 'Half-steps 1 to 3 hold the three pair tables fixed, in each group separately. Why: whatever single positions or any pair of positions can explain (a letter that is common at one position, two positions that like to match) is already measured by the simpler tests and must not be counted again here. Adding a pair table up once more gives a single-position table, so single positions are held fixed too.',
        math: [keep(KIND_SUB[0], 0), keep(KIND_SUB[1], 1), keep(KIND_SUB[2], 2)] },
      { note: 'Half-step 4 holds the merged cells fixed: events plus background, for every three-letter combination. Why: some combinations are simply common in the genome, in events and background alike. That is a habit of the genome shared by both groups, not something the events do, so the expected table is given it for free.',
        math: keep(KIND_SUB[3], 3) },
      { note: 'What is left free is the only thing the expected table cannot copy: a three-letter combination that is more (or less) common in events than in background, beyond what its pairs predict. Here every pair table is flat, so the expected table spreads each combination evenly. On a special cell (A, A, A) and an ordinary one (A, A, C):',
        math: [cellLine(L('A', 'A', 'A'), 0), cellLine(L('A', 'A', 'C'), 1)] },
      { note: 'Summing over all 128 cells gives the length of the tape. It is far past what chance usually gives:',
        math: m.math(m.sym('G2', { sub: ['i', 'j', 'k'] }), m.o('='), m.n(fG(F.g2)), m.space(1.5), words('typical if nothing is going on: about '), m.n('27'), words(', above '), m.n('40.1'), words(' only 1 time in 20')) },
      { note: 'Why 27 degrees of freedom: at each position, once three of the four letters are known the fourth is fixed by the totals, so each position has 3 free choices. A pattern that needs all three positions at once has 3 × 3 × 3 = 27 separate ways to differ between events and background.',
        math: m.math(m.sym('df'), m.o('='), m.paren(m.n('4'), m.o('−'), m.n('1')), m.o('×'), m.paren(m.n('4'), m.o('−'), m.n('1')), m.o('×'), m.paren(m.n('4'), m.o('−'), m.n('1')), m.o('='), m.n('27')) },
    ],
  });
}
