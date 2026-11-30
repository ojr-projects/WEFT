// Section 03-discovery, stage "dd". See ../DEV.md for the contract.
import { B4, E, K, PAT, PATG, R, SRC_STEER, badges, box, caption, ddToy, divFill, fG, fX, grid4, pairLab, pattern, realBadge, seg, small, source, tapeG, txt } from '../core.js';

// a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.order2.tsv: g2_dd and lor_diff_16 (SBS13 minus SBS2); threshold perm_max_o2_q95 = 32.6
const DD = {
  '-4 2': { g2dd: 8.0, diff: [0.011, 0.026, -0.024, -0.013, 0.012, 0.012, -0.002, -0.022, -0.006, -0.016, 0.006, 0.015, -0.017, -0.023, 0.021, 0.019] },
  '2 3': { g2dd: 838.5, diff: [-0.012, 0.056, 0.146, -0.191, 0.003, -0.017, -0.096, 0.110, 0.081, 0.120, 0.068, -0.269, -0.072, -0.159, -0.119, 0.349] },
};

let SY = null; // ctx.sym, set in mount()

function ddReal(key) {
  return { toy: false, p1: PAT['SBS2 ' + key], p2: PAT['SBS13 ' + key], diff: DD[key].diff, g1: PATG['SBS2 ' + key], g2: PATG['SBS13 ' + key], gdd: DD[key].g2dd, pos: key.split(' ').map(Number), max: 0.4, key };
}
function ddControls(onChange) {
  const st = { real: false, k: 12, key: '-4 2' };
  const sl = K.slider({ label: 'How much pairing does process 2 have? (0 = none)', min: 0, max: 12, step: 1, value: 12, format: (v) => (v === 12 ? '12 = same as process 1' : v === 0 ? '0 = none' : String(v)), onInput: (v) => { st.k = v; onChange(); } });
  const ps = seg(['pair (−4, +2)', 'pair (+2, +3)'], (i) => { st.key = i ? '2 3' : '-4 2'; onChange(); });
  const sync = () => { sl.el.style.display = st.real ? 'none' : ''; ps.el.style.display = st.real ? '' : 'none'; };
  const mode = seg(['toy', 'real'], (i) => { st.real = i === 1; sync(); onChange(); });
  sync();
  return { st, el: E('div', {}, mode.el, sl.el, ps.el), data: () => (st.real ? ddReal(st.key) : ddToy(st.k)) };
}
function ddFoot(holder, d) {
  holder.replaceChildren(...(d.toy ? [badges(K.toyBadge())] : [badges(realBadge()), small('The difference shown is computed inside groups and averaged, so it is close to, not exactly, the subtraction of the two patterns. Threshold from shuffling for this contrast: 32.6. Exploratory analysis; external cohort.'),
    source('benchmarks/results/a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.order2.tsv (g2_dd, lor_diff_16); ' + SRC_STEER + 'SBS2.order2.tsv, SBS13.order2.tsv (lor_16)')]));
}
const PG = { x: 440, cw: 40, ch: 30 }; // pattern grids: left edge, cell size
function ex11A(pane, onData) {
  const svg = box(860, 480, 'Two patterns and their difference'), foot = E('div');
  const C = ddControls(draw);
  let pick = 6, outlines = []; // picked cell (default C at the first position, G at the second); its outline in each pattern grid
  const cProc = (r) => ({ t: String(r), k: 'cproc' });
  function place() {
    outlines.forEach(([o, top]) => { o.setAttribute('x', PG.x + (pick & 3) * PG.cw + 1); o.setAttribute('y', top + (pick >> 2) * PG.ch + 1); });
  }
  const onPick = (i) => { if (i === pick) return; pick = i; place(); onData(C.data(), pick); };
  function draw() {
    const d = C.data(), cnt = (v, mx, col) => ({ fill: col, 'fill-opacity': v / mx });
    svg.replaceChildren(); outlines = [];
    [['Process 1', d.A1, d.B1, d.p1, d.g1, d.toy ? '' : 'SBS2: 98,283 events · 294,849 background'], ['Process 2', d.A2, d.B2, d.p2, d.g2, d.toy ? '' : 'SBS13: 98,453 events · 295,359 background']].forEach(([lab, A, B, p, g, realTxt], r) => {
      const y = 30 + r * 150;
      svg.append(txt(0, y + 64, lab, { fw: 600 }));
      SY.tag(svg, 0, y + 82, 'cproc', { after: ` = ${r}` });
      if (d.toy) {
        const mx = Math.max(...A, ...B);
        svg.append(txt(110, y + 4, 'events', { fs: 10, color: 'var(--accent)' }), txt(250, y + 4, 'background', { fs: 10 }),
          SY.mark(grid4(110, y + 24, A, { cw: 30, ch: 24, fill: (v) => cnt(v, mx, 'var(--accent)'), labels: false, title: (v, i) => `process ${r + 1}, events, ${pairLab(i)}: ${v}` }), 'O'),
          SY.mark(grid4(250, y + 24, B, { cw: 30, ch: 24, fill: (v) => cnt(v, mx, 'var(--muted)'), labels: false, title: (v, i) => `process ${r + 1}, background, ${pairLab(i)}: ${v}` }), 'O'));
        SY.tag(svg, 230, y + 4, 'g', { after: ' = 1', anchor: 'end', fs: 11 });
        SY.tag(svg, 370, y + 4, 'g', { after: ' = 0', anchor: 'end', fs: 11 });
        SY.tag(svg, 240, y + 136, [{ k: 'O', sub: [cProc(r), 'g', 'a', 'b'] }, ' (shading)'], { anchor: 'middle', fs: 11 });
      } else svg.append(txt(110, y + 64, realTxt, { fs: 11 }));
      svg.append(txt(395, y + 70, '÷', { cls: 'd3-big', anchor: 'middle' }), grid4(PG.x, y + 10, p, { cw: PG.cw, ch: PG.ch, fill: (v) => divFill(v, d.max), label: (v) => fX(v), fs: 9, title: (v, i) => `${pairLab(i)}: ${v.toFixed(3)}`, onPick }));
      SY.tag(svg, PG.x + 2 * PG.cw, y - 11, [{ k: 'theta', sub: [cProc(r), 'a', 'b'] }], { anchor: 'middle', fs: 11 });
      svg.append(txt(620, y + 60, 'G² against its own background:', { fs: 10, cls: 'd3-mut' }), txt(620, y + 78, fG(g), { cls: 'd3-big' }));
    });
    const y3 = 330;
    svg.append(txt(395, y3 + 70, '−', { cls: 'd3-big', anchor: 'middle' }), txt(0, y3 + 64, 'Difference', { fw: 600 }), txt(0, y3 + 80, '(process 2 − process 1)', { fs: 9, cls: 'd3-mut' }));
    svg.append(grid4(PG.x, y3 + 10, d.diff, { cw: PG.cw, ch: PG.ch, fill: (v) => divFill(v, d.max), label: (v) => (Math.abs(v) < 0.005 ? '' : fX(v)), fs: 9, title: (v, i) => `${pairLab(i)}: ${v.toFixed(3)}`, onPick }));
    SY.tag(svg, PG.x + 2 * PG.cw, y3 - 11, [{ k: 'theta', sub: [cProc(1), 'a', 'b'] }, ' − ', { k: 'theta', sub: [cProc(0), 'a', 'b'] }], { anchor: 'middle', fs: 11 });
    // which way the letters run, on the difference grid only: rows = a, columns = b
    SY.tag(svg, PG.x + 4 * PG.cw + 6, y3 + 6, 'b', { after: ' →', fs: 11 });
    SY.tag(svg, PG.x - 4, y3 + 10 + 4 * PG.ch + 14, 'a', { after: ' ↓', anchor: 'end', fs: 11 });
    // outline the picked cell in all three pattern grids
    [40, 190, y3 + 10].forEach((top) => { const o = R(0, 0, PG.cw - 2, PG.ch - 2, { fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2, 'pointer-events': 'none' }); outlines.push([o, top]); svg.append(o); });
    place();
    const sc = d.toy ? 6 : 220 / 900;
    svg.append(SY.mark(tapeG(620, y3 + 40, [d.gdd], d.toy ? { scale: sc, w: 220, band: [16.9, 9], label: `G² for the difference = ${fG(d.gdd)}` } : { scale: sc, w: 220, thr: 32.6, label: `G² for the difference = ${fG(d.gdd)} (${d.gdd > 32.6 ? 'hit' : 'not a hit'})` }), 'G2'));
    SY.tag(svg, 620, y3 + 98, [{ k: 'G2', sub: ['dd'] }, ': one shared pattern forced on both'], { fs: 11 });
    if (!d.toy && d.key === '-4 2') svg.append(txt(620, y3 + 116, 'shared by both: strong in each,', { fs: 10, fw: 600 }), txt(620, y3 + 130, 'absent from the difference', { fs: 10, fw: 600 }));
    if (d.toy && d.gdd < 0.05) svg.append(txt(620, y3 + 116, 'same pattern in both: it cancels', { fs: 10, fw: 600 }));
    ddFoot(foot, d);
    onData(d, pick);
  }
  pane.append(C.el, E('div', { class: 'd3-scroll' }, svg), foot,
    caption("Each process against its own background, then one result against the other. In the toy, slide process 2 until its pattern equals process 1's: both single comparisons are strong, and the difference of differences is zero. In the real example two APOBEC-related processes share the partner-letter pattern at (−4,+2), which cancels, but differ just downstream at (+2,+3). Hover or tap a cell of any pattern grid to follow it through the steps below."));
  draw();
}

// ---------- the expression block ----------
function num(m, v, dp = 3) { const s = Math.abs(v).toFixed(dp); return v < -0.5 * 10 ** -dp ? m.row(m.o('−'), m.n(s)) : m.n(s); }
function blockOpts(m, d, pick) {
  const A = B4[pick >> 2], Bl = B4[pick & 3], cell = pairLab(pick);
  const c = (t) => ({ t: String(t), k: 'cproc' }), gg = (t) => ({ t: String(t), k: 'g' });
  const O = (cv, gv, a = 'a', b = 'b') => m.sym('O', { sub: [cv, gv, a, b] });
  const th = (cv, a = 'a', b = 'b') => m.sym('theta', { sub: [cv, a, b] });
  const la = { t: A, k: 'a' }, lb = { t: Bl, k: 'b' };
  const half = () => m.frac(m.n("1"), m.n("2"));
  // plain (unregistered) symbols r and D with linked subscripts
  const leaf = (x) => (typeof x === 'object' ? (/^[0-9]+$/.test(x.t) ? m.n(x.t, x.k) : m.i(x.t, x.k)) : m.i(x === 'cproc' ? 'c' : x, x));
  const subOf = (base, items) => m.sub(m.i(base), m.row(...items.flatMap((x, n) => (n ? [m.o(','), leaf(x)] : [leaf(x)]))));
  const D = (a = 'a', b = 'b') => subOf('D', [a, b]);
  const r = (cv, a = 'a', b = 'b') => subOf('r', [cv, a, b]);
  const words = (s) => m.text(s);
  const steps = [];
  // step 1: one process against its own background
  const s1 = { note: 'One process against its own background. For process c, take the log of the event count over the background count, cell by cell. The picture first adds ½ to every count so that an empty cell does not give the log of zero. Nothing is held fixed yet: r just says how much more often the pair of letters turns up beside this process\'s mutations than in its own matched background.',
    math: [m.math(r('cproc'), m.o('='), m.ln(), m.paren(O('cproc', gg(1)), m.o('+'), half()), m.o('−'), m.ln(), m.paren(O('cproc', gg(0)), m.o('+'), half()))] };
  if (d.toy) {
    const raw0 = pattern(d.A1, d.B1).raw[pick], raw1 = pattern(d.A2, d.B2).raw[pick];
    s1.math.push(m.math(r(c(0), la, lb), m.o('='), m.ln(), m.paren(m.n(String(d.A1[pick])), m.o('+'), half()), m.o('−'), m.ln(), m.paren(m.n(String(d.B1[pick])), m.o('+'), half()), m.o('='), num(m, raw0),
      m.space(1.2), r(c(1), la, lb), m.o('='), num(m, raw1)));
  } else s1.note += ' (The real example starts from the published patterns of the next step, so this step has no numbers for it.)';
  steps.push(s1);
  // step 2: remove row and column averages
  steps.push({ note: `Remove the row and column averages. A letter that is simply more common at one of the two positions near this process's mutations lifts a whole row or a whole column. That is a one-position preference, already tested one position at a time. Taking away each row's and each column's average (and adding back the overall average, which was taken away twice) leaves only the pairing: this is the pattern in the coloured grids. For the outlined cell (${cell}):`,
    math: [m.math(th('cproc'), m.o('='), r('cproc'), m.o('−'), words('row average'), m.o('−'), words('column average'), m.o('+'), words('overall average')),
      m.math(th(c(0), la, lb), m.o('='), num(m, d.p1[pick]), m.space(0.4), m.paren(words(fX(d.p1[pick]))), m.space(1.2), th(c(1), la, lb), m.o('='), num(m, d.p2[pick]), m.space(0.4), m.paren(words(fX(d.p2[pick]))))] });
  // step 3: subtract
  const s3 = { note: 'Subtract process 1 (c = 0) from process 2 (c = 1), cell by cell. Removing averages and subtracting can be done in either order, so this is the bracket formula at the top, with ½ added to each count and the row and column averages removed. This is the bottom grid.',
    math: [m.math(D(), m.o('='), th(c(1)), m.o('−'), th(c(0)))] };
  if (d.toy) s3.math.push(m.math(D(la, lb), m.o('='), num(m, d.p2[pick]), m.o('−'), m.paren(num(m, d.p1[pick])), m.o('='), num(m, d.diff[pick])));
  else { s3.math.push(m.math(th(c(1), la, lb), m.o('−'), th(c(0), la, lb), m.o('='), num(m, d.p2[pick] - d.p1[pick]), m.space(1.2), D(la, lb), m.o('='), num(m, d.diff[pick]))); s3.note += ' In the real example the published difference is worked out inside each group of sites and then averaged (the next step explains why), so it is close to, not exactly, the plain subtraction.'; }
  steps.push(s3);
  // step 4: why shared things cancel
  steps.push({ note: 'Why anything both processes share drops out. Suppose something common to both (the same pairing, or a quirk of how the windows were collected) adds the same amount δ to the pattern of both processes in a cell. Then δ appears inside both brackets and is subtracted away, however large it is:',
    math: m.math(m.paren(th(c(1)), m.o('+'), m.i('δ')), m.o('−'), m.paren(th(c(0)), m.o('+'), m.i('δ')), m.o('='), th(c(1)), m.o('−'), th(c(0))) });
  // step 5: the test
  const sumOver = (k) => m.sum(m.i(k === 'cproc' ? 'c' : k, k));
  const keep = (over) => m.math(sumOver(over), m.sym('E', { sub: ['cproc', 'g', 'a', 'b'] }), m.o('='), sumOver(over), m.sym('O', { sub: ['cproc', 'g', 'a', 'b'] }));
  const verdict = d.toy ? (d.gdd > 16.9 ? 'beyond the rule-of-thumb band' : 'inside the rule-of-thumb band') : (d.gdd > 32.6 ? 'above the shuffling threshold of 32.6: a hit' : 'below the shuffling threshold of 32.6: not a hit');
  steps.push({ note: 'The test. The subtraction shows where the processes differ; the test asks whether that difference is more than noise. An expected table E is fitted in which both processes are forced to share one pair pattern. E keeps four sets of totals of the observed counts O (each line adds up over the index under the Σ). First, for each process and each side, the letter counts at the first position and at the second position. Held fixed so that a process that simply prefers some letters at one position cannot pass for a difference in pairing:',
    math: [keep('b'), keep('a')] });
  steps.push({ note: 'Second, for each process, events and background added together keep their pair counts. Held fixed so that each process keeps the sequence background of its own sites (the two processes strike different parts of the genome):', math: keep('g') });
  steps.push({ note: 'Third, for each side, the two processes added together keep their pair counts. This keeps the event-to-background pair pattern, but only one of it, shared by both processes:', math: keep('cproc') });
  steps.push({ note: `Nothing else is kept, so E has a single pair pattern for both processes. G² for the difference adds up, over all 2 × 2 × 16 = 64 cells, how far O sits from E (the formula at the top). It is large only if the processes need different pair patterns. It has 9 degrees of freedom: the 9 free values of a 4 × 4 pattern once row and column averages are removed. Here it is ${fG(d.gdd)}, ${verdict}.`,
    math: m.math(m.sym('G2', { sub: ['dd'] }), m.o('='), m.n(fG(d.gdd))) });

  return {
    lead: 'Write c for the process (c = 0 for process 1, c = 1 for process 2) and g for the side (g = 1 events, g = 0 background). For one cell, letter a at the first position and b at the second, the difference of differences is the second process\'s event-to-background log ratio minus the first\'s; the test then asks whether one shared pattern could explain both:',
    math: [
      m.math(D(), m.o('='), m.o('['), m.ln(), O(c(1), gg(1)), m.o('−'), m.ln(), O(c(1), gg(0)), m.o(']'), m.o('−'), m.o('['), m.ln(), O(c(0), gg(1)), m.o('−'), m.ln(), O(c(0), gg(0)), m.o(']')),
      m.math(m.sym('G2', { sub: ['dd'] }), m.o('='), m.n('2'), m.sum(m.row(m.i('c', 'cproc'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1')))), m.sum(m.row(m.i('g', 'g'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1')))),
        m.sum(m.row(m.i('a', 'a'), m.o('='), m.n('0')), m.n('3')), m.sum(m.row(m.i('b', 'b'), m.o('='), m.n('0')), m.n('3')),
        m.sym('O', { sub: ['cproc', 'g', 'a', 'b'] }), m.ln(), m.frac(m.sym('O', { sub: ['cproc', 'g', 'a', 'b'] }), m.sym('E', { sub: ['cproc', 'g', 'a', 'b'] }))),
    ],
    source: 'Methods, "Exact stratified difference-in-differences contrasts", equation 2, here for a single group of sites (S = 1, so the sum over s drops out). The first line, D for one cell, is written out here for clarity; it is the contrast that equation tests',
    legend: [
      { key: 'cproc', means: 'which of the two mutation processes: c = 0 for process 1, c = 1 for process 2. This c is not the c used elsewhere in this section for the letter at a third position; that one does not appear in this step.', where: 'the small tags under "Process 1" and "Process 2".' },
      { key: 'g', where: 'the small event (g = 1) and background (g = 0) grids on the left (toy only).' },
      { key: 'O', sub: ['cproc', 'g', 'a', 'b'], where: 'the shading of the small event and background grids (toy only; the real example lists only the totals).' },
      { key: 'theta', sub: ['cproc', 'a', 'b'], means: 'the pattern of process c: its event-to-background ratio per cell on the log scale, with row and column averages removed', where: 'the two upper coloured grids. Each cell shows e raised to Δθ, so ×1.30 means 30% more often than its row and column alone would give.' },
      { key: 'a', where: 'the rows of each grid (letter at the first position).' },
      { key: 'b', where: 'the columns of each grid (letter at the second position).' },
      { key: 'E', sub: ['cproc', 'g', 'a', 'b'], means: 'the expected table, fitted so that both processes share one pair pattern', where: 'not drawn; only its distance from O, the tape, is shown.' },
      { key: 'G2', sub: ['dd'], means: 'how badly the shared-pattern table E fits: the evidence that the two processes pair letters differently', where: 'the orange tape at the bottom right.' },
    ],
    expanded: steps,
  };
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  const m = SY.m;
  let block = null, last = null;
  const onData = (d, pick) => { last = [d, pick]; if (block) block.set(blockOpts(m, d, pick)); };
  ex11A(body.querySelector('.d3-mount'), onData);
  block = SY.formula(body.querySelector('.d3-symbols'), blockOpts(m, ...last));
}
