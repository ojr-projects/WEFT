// Section 03-discovery, stage "gap". See ../DEV.md for the contract.
import { BG, DASH, E, K, R, SCEN, badges, box, caption, cell, f1, fG, fitPair, grid4, pairLab, pattern, piece, row, scenPicker, small, sum, tapeG, txt } from '../core.js';

const pearson = (o, f) => ((o - f) ** 2) / f;
let SY = null; // ctx.sym, set in mount()
const mk = (n, k) => (SY ? SY.mark(n, k) : n);

// ---------- exhibit 7: gap ----------
function gapData(scen, f) {
  const ev = SCEN[scen.v].ev.map((x) => x * f), bg = BG.map((x) => x * f), fp = fitPair(ev, bg), fit = [fp.fitE, fp.fitB];
  const cells = [ev, bg].flatMap((t, g) => t.map((o, i) => ({ g, i, o, e: fit[g][i], v: piece(o, fit[g][i]), p: pearson(o, fit[g][i]) })));
  return { cells, g2: fp.g2, x2: sum(cells.map((c) => c.p)) };
}
function ex7A(pane, scen, onState) {
  let f = 1, laid = false, sel = null, anim = null, D;
  const sv = [box(300, 286, 'Events: observed bars, expected outlines, gap squares'), box(300, 286, 'Background: observed bars, expected outlines, gap squares')], tape = box(680, 70, 'G² tape'), out = E('p', { class: 'd3-readout' }), selOut = E('p', { class: 'd3-readout' });
  function drawGrids() {
    sv.forEach((svg, g) => {
      svg.replaceChildren(mk(txt(0, 14, g ? 'background' : 'events', { fw: 600 }), 'g'));
      const grid = grid4(30, 34, D.cells.filter((c) => c.g === g), { cw: 64, ch: 56, extra: (cel, c, i, cx, cy) => {
        const px = 1 / f, side = Math.min(44, (8 * Math.abs(c.o - c.e)) / Math.sqrt(c.e) / Math.sqrt(f));
        cel.append(mk(R(cx + 8, cy + 54 - c.o * px, 18, c.o * px, { fill: g ? 'var(--muted)' : 'var(--accent)' }), 'O'), mk(R(cx + 8, cy + 54 - c.e * px, 18, c.e * px, DASH), 'E'));
        cel.append(R(cx + 62 - side, cy + 54 - side, side, side, { fill: 'var(--warn)', 'fill-opacity': 0.7 }));
      }, outline: (c, i) => sel === g * 16 + i, onPick: (i) => { if (sel === g * 16 + i) return; sel = g * 16 + i; drawGrids(); drawTape(1); },
      title: (c) => `${pairLab(c.i)}: observed ${f1(c.o)}, expected ${f1(c.e)}` });
      if (SY) [...grid.querySelectorAll(':scope > text')].slice(0, 8).forEach((t, k) => SY.mark(t, k % 2 ? 'b' : 'a'));
      svg.append(grid);
      if (SY) {
        const gv = { t: g ? '0' : '1', k: 'g' };
        SY.tag(svg, 294, 14,['bars ', { k: 'O', sub: [gv, 'a', 'b'] }, ' · dashed ', { k: 'E', sub: [gv, 'a', 'b'] }], { anchor: 'end', fs: 11 });
        SY.tag(svg, 30, 279, ['square area ∝ (', { k: 'O' }, ' − ', { k: 'E' }, ')² ÷ ', { k: 'E' }], { fs: 10 });
      }
    });
    const c = sel == null ? null : D.cells[sel];
    selOut.textContent = c ? `${c.g ? 'background' : 'events'}, cell ${pairLab(c.i)}: observed ${f1(c.o)}, expected ${f1(c.e)}, share of G² ${c.v.toFixed(2)}` : 'Hover or tap a cell to see its share.';
    if (onState) onState({ D, f, sel, scen: scen.v });
  }
  function drawTape(prog) {
    tape.replaceChildren(laid ? tapeG(20, 18, D.cells.map((c) => c.v), { scale: 14 / f, band: [16.9, 9], prog, hi: sel, w: 620 }) : txt(20, 30, 'Press "Lay the squares on the tape".', { cls: 'd3-mut' }));
    if (!SY) return;
    tape.querySelectorAll('rect[fill="var(--warn)"]').forEach((r) => SY.mark(r, 'G2'));
    tape.querySelectorAll('text[font-weight="600"]').forEach((t) => SY.mark(t, 'G2'));
    SY.tag(tape, 674, 58,['each piece = one cell · whole length = ', { k: 'G2', sub: ['i', 'j'] }], { anchor: 'end', fs: 11 });
  }
  function load() { D = gapData(scen, f); drawGrids(); drawTape(1); out.textContent = `G² = ${fG(D.g2)} · chi-square as done by hand = ${fG(D.x2)}`; }
  const sl = K.slider({ label: 'sample size', min: 1, max: 10, step: 1, value: 1, format: (v) => '×' + v, onInput: (v) => { f = v; load(); } });
  pane.append(badges(K.toyBadge()), scenPicker(scen, load),
    row(K.button('Lay the squares on the tape', () => { if (anim) anim.cancel(); laid = true; anim = K.animate(900, drawTape); }), K.button('Reset', () => { if (anim) anim.cancel(); laid = false; sel = null; drawGrids(); drawTape(1); }), sl.el),
    E('div', { class: 'd3-flex' }, cell(sv[0]), cell(sv[1])), selOut, tape, out,
    small('The squares are the hand chi-square; the tape is G², a close relative that adds up more neatly. The totals differ by under 3% here.'),
    caption("Each orange square is one cell's gap, scaled by how big the expected count is (toy data). Laid end to end they make G². In 'single positions only' the tape is empty although the event and background tables differ in almost every cell: all of that difference was already explained. Drag the sample size and watch the same pattern earn a longer tape."));
  load();
}

// ---------- the expression block ----------
function symBlock(body, scen) {
  const m = SY.m, el = body.querySelector('.d3-symbols');
  const X = (key, g, a, b) => m.sym(key, { sub: [g, a, b] });
  const Ex = () => X('E', 'g', 'a', 'b');
  const G2ij = () => m.sym('G2', { sub: ['i', 'j'] });
  const two = (s, d = 2) => (Math.abs(s) < 0.005 ? 0 : s).toFixed(d).replace('-', '−');
  const sums = () => [m.sum(m.row(m.i('g', 'g'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1')))), m.sum(m.row(m.i('a', 'a'), m.o('='), m.n('0')), m.n('3')), m.sum(m.row(m.i('b', 'b'), m.o('='), m.n('0')), m.n('3'))];
  const paper = () => m.math(G2ij(), m.o('='), m.n('2'), ...sums(), X('O', 'g', 'a', 'b'), m.ln(), m.frac(X('O', 'g', 'a', 'b'), Ex()));
  const X2 = () => m.sup(m.i('X'), m.n('2')); // Pearson's statistic: not in the registry, left uncoloured
  const fmtO = (o) => (Number.isInteger(o) ? String(o) : o.toFixed(1));
  const H = SY.formula(el, { math: paper() });
  const cache = new Map(); // G² at sample size ×1 per scenario
  const g2At1 = (v) => { if (!cache.has(v)) cache.set(v, gapData({ v }, 1).g2); return cache.get(v); };
  return function set({ D, f, sel }) {
    const best = D.cells.reduce((b, c, k) => (c.v > D.cells[b].v ? k : b), 0), k = sel == null ? best : sel, c = D.cells[k];
    const gt = { t: c.g ? '0' : '1', k: 'g' }, at = { t: pairLab(c.i)[0], k: 'a' }, bt = { t: pairLab(c.i)[1], k: 'b' };
    const Oc = () => X('O', gt, at, bt), Ec = () => X('E', gt, at, bt);
    const nO = () => m.n(fmtO(c.o), 'O'), nE = () => m.n(c.e.toFixed(2), 'E');
    const half = 2 * c.o * Math.log(c.o / c.e);
    const sE = sum(D.cells.filter((x) => !x.g).map((x) => x.v)), sB = sum(D.cells.filter((x) => x.g).map((x) => x.v));
    const paperSum = sum(D.cells.map((x) => (x.o > 0 ? 2 * x.o * Math.log(x.o / x.e) : 0)));
    const which = `${c.g ? 'background' : 'events'} cell ${pairLab(c.i)} (${pairLab(c.i)[0]} at −4, ${pairLab(c.i)[1]} at +2)`;
    const ex = (o, e) => ({ p: piece(o, e), x: pearson(o, e) });
    const s1 = ex(20, 12), s2 = ex(128, 120), g1 = g2At1(scen.v);
    H.set({
      lead: 'G² adds up, over all 32 cells of the two tables, a comparison of the observed count O with the expected count E. Each cell contributes the observed count times the log of the ratio O ÷ E; the sum is doubled.',
      math: paper(),
      source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL", the G² equation (9 degrees of freedom); here i = −4 and j = +2',
      legend: [
        { key: 'G2', sub: ['i', 'j'], where: 'the whole length of the orange tape, and the "G² =" readout.' },
        { key: 'O', sub: ['g', 'a', 'b'], where: 'the solid bars, one per cell.' },
        { key: 'E', sub: ['g', 'a', 'b'], where: 'the dashed outlines: the expected table from the previous step.' },
        { key: 'g', where: 'the left grid (events, g = 1) or the right grid (background, g = 0).' },
        { key: 'a', where: 'the row: letter at −4.' },
        { key: 'b', where: 'the column: letter at +2.' },
        { key: 'i', where: 'not drawn: the first position, −4.' },
        { key: 'j', where: 'not drawn: the second position, +2.' },
        { key: 'df', where: 'not drawn: 9 for a pair. The dashed tick on the tape is at 9.' },
      ],
      expanded: [
        { note: E('span', {}, `One cell's term, with live numbers for the ${sel == null ? 'cell with the largest share (hover or tap a cell to choose another)' : 'cell you picked'}: the ${which}, at sample size ×${f}.`),
          math: m.math(m.n('2'), Oc(), m.ln(), m.frac(Oc(), Ec()), m.o('='), m.n('2'), m.o('×'), nO(), m.o('×'), m.ln(), m.frac(nO(), nE()), m.o('='), m.n(two(half))) },
        { note: 'That term is negative when the observed count is below the expected one, so it cannot be drawn as a length. The tape draws each cell as the same term minus 2(O − E). Those extra bits add up to zero over each table, because the expected table has the same totals as the observed one; so the pieces sum to the same G², and every piece is zero or positive. This cell\'s piece of tape:',
          math: m.math(m.n('2'), m.paren(Oc(), m.ln(), m.frac(Oc(), Ec()), m.o('−'), m.paren(Oc(), m.o('−'), Ec())), m.o('='), m.n('2'), m.paren(m.n(two(half / 2)), m.o('−'), m.paren(nO(), m.o('−'), nE())), m.o('='), m.n(two(c.v), 'G2')) },
        { note: `All 32 terms added up. The 16 event pieces sum to ${two(sE, 1)}, the 16 background pieces to ${two(sB, 1)}; the paper's form, adding 2 O ln(O ÷ E) over the 32 cells, gives ${fG(paperSum)} as well.`,
          math: m.math(G2ij(), m.o('='), m.n(two(sE, 1)), m.o('+'), m.n(two(sB, 1)), m.o('='), m.n(fG(D.g2), 'G2')) },
        { note: 'The orange squares in the grids are the older hand calculation, Pearson\'s chi-square: each cell\'s squared difference divided by the expected count. Its total sits beside G² in the readout under the tape; the two nearly agree.',
          math: m.math(X2(), m.o('='), ...sums(), m.frac(m.sup(m.paren(X('O', 'g', 'a', 'b'), m.o('−'), Ex()), m.n('2')), Ex()), m.o('='), m.n(fG(D.x2)), m.space(1.2), m.text('for this cell: '), m.frac(m.sup(m.paren(nO(), m.o('−'), nE()), m.n('2')), nE()), m.o('='), m.n(two(c.p))) },
        { note: `Why the ratio matters. Missing by 8 out of 12 (observed 20) and missing by 8 out of 120 (observed 128) are the same difference, but the first is far more surprising. The G² piece is ${two(s1.p)} against ${two(s2.p)}; the Pearson term ${two(s1.x)} against ${two(s2.x)}. Both shrink about tenfold when the expected count is ten times larger.`,
          math: [m.math(m.n('2'), m.paren(m.n('20'), m.ln(), m.frac(m.n('20'), m.n('12')), m.o('−'), m.n('8')), m.o('='), m.n(two(s1.p)), m.space(1.5), m.frac(m.sup(m.n('8'), m.n('2')), m.n('12')), m.o('='), m.n(two(s1.x))),
            m.math(m.n('2'), m.paren(m.n('128'), m.ln(), m.frac(m.n('128'), m.n('120')), m.o('−'), m.n('8')), m.o('='), m.n(two(s2.p)), m.space(1.5), m.frac(m.sup(m.n('8'), m.n('2')), m.n('120')), m.o('='), m.n(two(s2.x)))] },
        { note: `Why G² grows with the number of windows. The sample-size slider multiplies every observed count by the same number, and the expected table scales with it. The ratio O ÷ E does not change, but every O in front of the log is multiplied, so G² is multiplied too. For this scenario G² is ${two(g1)} at ×1; ${f === 1 ? `move the slider to ×k and it becomes k × ${two(g1)}` : `at ×${f} it is ${fG(D.g2)} = ${f} × ${two(g1)}`}.`,
          math: m.math(m.n('2'), m.sum(null, null), m.paren(m.i('k'), X('O', 'g', 'a', 'b')), m.ln(), m.frac(m.row(m.i('k'), X('O', 'g', 'a', 'b')), m.row(m.i('k'), Ex())), m.o('='), m.i('k'), m.o('×'), m.n('2'), m.sum(null, null), X('O', 'g', 'a', 'b'), m.ln(), m.frac(X('O', 'g', 'a', 'b'), Ex()), m.space(1), m.text(`(k = ${f} here)`)) },
        { note: 'What 9 degrees of freedom means. Each group has 16 cells, but the totals the expected table had to match already pin most of them down; the only freedom left is a 3 × 3 block of pair pattern in which the events can differ from the background. With nothing going on, G² averages about 9 (the dashed tick on the tape) and passes 16.9 (the end of the shaded band) only 1 time in 20.',
          math: m.math(m.sym('df'), m.o('='), m.paren(m.n('4'), m.o('−'), m.n('1')), m.o('×'), m.paren(m.n('4'), m.o('−'), m.n('1')), m.o('='), m.n('9')) },
      ],
    });
  };
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  let setSym = null, pending = null, last = null;
  const onState = (st) => {
    const key = `${st.scen}:${st.f}:${st.sel}`;
    if (key === last) return; last = key;
    if (setSym) setSym(st); else pending = st;
  };
  ex7A(body.querySelector('.d3-mount'), ctx.scen, onState);
  setSym = symBlock(body, ctx.scen);
  if (pending) setSym(pending);
}
