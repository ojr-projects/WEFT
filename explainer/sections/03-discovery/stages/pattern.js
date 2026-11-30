// Section 03-discovery, stage "pattern". See ../DEV.md for the contract.
import { BG, E, EV_BOTH, EV_PAIR, K, PART, PAT, PATG, R, S, SRC_STEER, badges, box, caption, cell, check, clamp, colTot, divFill, fG, fX, grid4, line, offLab, pairLab, pattern, realBadge, row, rowTot, seg, small, source, txt } from '../core.js';

let SY = null; // ctx.sym, set in mount()
const PS = 0.5; // the pseudocount core.js pattern() uses by default

// ---------- exhibit 8: pattern ----------
const DATA8 = [
  { lab: 'toy: both', ev: EV_BOTH, bg: BG, pos: [-4, 2] },
  { lab: 'toy: pairing only', ev: EV_PAIR, bg: BG, pos: [-4, 2] },
  { lab: 'real: SBS2 (−4, +2)', key: 'SBS2 -4 2', pos: [-4, 2] },
  { lab: 'real: SBS2 (−3, +1)', key: 'SBS2 -3 1', pos: [-3, 1] },
  { lab: 'real: SBS5 (−4, +2), not a hit', key: 'SBS5_C -4 2', pos: [-4, 2] },
];

function realFoot(d) {
  return d.key ? [badges(realBadge()), small(`G² for this pair: ${fG(PATG[d.key])}. Exploratory analysis; external cohort.`), source(SRC_STEER + 'SBS2.order2.tsv, SBS5_C.order2.tsv, column lor_16')] : [badges(K.toyBadge())];
}
// o.stage: 0 = log ratio, 1 = column averages removed, 2 = row averages removed too (Δθ)
function patSvg(M, o) {
  const svg = box(480, 370, 'Pattern grid'), cw = 84, ch = 64, gx = 64, gy = 44, mx = o.max;
  svg.style.maxWidth = '560px';
  svg.append(txt(0, 14, `rows: letter at ${offLab(o.pos[0])} · columns: letter at ${offLab(o.pos[1])}`, { fs: 10, cls: 'd3-mut' }));
  const grid = grid4(gx, gy, M, { cw, ch, fill: (v) => divFill(v, mx), label: (v) => fX(v), fs: 13, outline: o.partner ? (v, i) => PART.includes(i) : null, title: (v, i) => `${pairLab(i)}: ${v.toFixed(3)} on the log scale` });
  svg.append(grid);
  const cm = colTot(M).map((v) => v / 4), rm = rowTot(M).map((v) => v / 4), yb = gy + 4 * ch + 34, xb = gx + 4 * cw + 34;
  svg.append(line(gx, yb, gx + 4 * cw, yb, { stroke: 'var(--muted)' }), txt(gx - 6, yb + 3, 'column average', { anchor: 'end', fs: 8, cls: 'd3-mut' }), line(xb, gy, xb, gy + 4 * ch, { stroke: 'var(--muted)' }), txt(xb, gy - 8, 'row avg.', { anchor: 'middle', fs: 8, cls: 'd3-mut' }));
  cm.forEach((v, b) => { const hh = clamp(v / mx, -1, 1) * 24; svg.append(R(gx + b * cw + 30, hh >= 0 ? yb - hh : yb, 24, Math.abs(hh), divFill(v, 0.0001), S('title', {}, `column average ${v.toFixed(3)}`))); });
  rm.forEach((v, a) => { const ww = clamp(v / mx, -1, 1) * 24; svg.append(R(ww >= 0 ? xb : xb + ww, gy + a * ch + 22, Math.abs(ww), 20, divFill(v, 0.0001), S('title', {}, `row average ${v.toFixed(3)}`))); });
  if (SY) {
    [...grid.querySelectorAll(':scope > text')].slice(0, 8).forEach((t, k) => SY.mark(t, k % 2 ? 'b' : 'a'));
    if (o.stage === 2) grid.querySelectorAll(':scope > g > text.d3-num').forEach((t) => SY.mark(t, 'theta'));
    const g1 = { t: '1', k: 'g' }, g0 = { t: '0', k: 'g' };
    const head = [
      ['cells: ', { k: 'O', sub: [g1, 'a', 'b'] }, ' ÷ ', { k: 'O', sub: [g0, 'a', 'b'] }],
      ['cells: the same, column average removed'],
      ['cells: ', { k: 'theta', sub: 'a,b' }, ', what is left'],
    ][o.stage];
    SY.tag(svg, 478, 14, head, { anchor: 'end', fs: 13 });
    SY.tag(svg, xb, gy + 4 * ch + 20, ['avg over ', { k: 'b' }], { anchor: 'middle', fs: 12 });
    SY.tag(svg, gx - 6, yb + 19, ['avg over ', { k: 'a' }], { anchor: 'end', fs: 12 });
  }
  return svg;
}
function ex8A(pane, onState) {
  let di = 2, partner = true;
  const holder = E('div');
  function build() {
    const d = DATA8[di], mx = d.key ? 0.4 : 0.7, note = small('These are relative to the row and column averages, not mutation rates.');
    holder.replaceChildren();
    if (d.key) { holder.append(patSvg(PAT[d.key], { max: mx, pos: d.pos, partner, stage: 2 }), small('Final step shown; the published tables store only this.'), note, ...realFoot(d)); if (onState) onState({ d, step: 2 }); return; }
    const P = pattern(d.ev, d.bg), host = E('div');
    holder.append(host, ...realFoot(d));
    const show = (stg, M, k, last) => { stg.replaceChildren(patSvg(M, { max: mx, pos: d.pos, partner, stage: k })); if (last) stg.append(note); if (onState) onState({ d, P, step: k }); };
    K.stepper(host, [
      { title: 'Ratio in each cell', text: 'Events ÷ background in each cell (a half is added to every count first, so an empty cell cannot give a ratio of zero or infinity). Dividing by the background cancels habits the genome has in both groups.', enter: (s) => show(s, P.raw, 0) },
      { title: "Subtract each column's average", text: "Each column is shifted so that its average is ×1. This takes out the events' own liking for a letter at the second position. The column bars drain to zero.", enter: (s) => show(s, P.ac, 1) },
      { title: "Subtract each row's average", text: 'Each row is shifted the same way, taking out the liking for a letter at the first position. What is left belongs to the pair.', enter: (s) => show(s, P.ar, 2, true) },
    ]);
  }
  pane.append(seg(DATA8.map((d) => d.lab), (i) => { di = i; build(); }, di).el, check(' outline partner letters', (v) => { partner = v; build(); }, true).el, holder,
    caption('The pair\'s own pattern, after row and column averages are removed. Cells shaded in the event colour are letter pairs seen more often in events than the single positions predict; cells in the second colour, less often. In the real APOBEC example the four partner-letter cells stand out at both (−4,+2) and (−3,+1). For the slow background process SBS5 the same shape shows nothing.'));
  build();
}

// ---------- the expression block ----------
function symBlock(body) {
  const m = SY.m, el = body.querySelector('.d3-symbols');
  const g1 = { t: '1', k: 'g' }, g0 = { t: '0', k: 'g' };
  // ℓ (the cell's log ratio) is not a registry symbol: drawn uncoloured, with linked a, b
  const ell = (a = 'a', b = 'b') => m.sub(m.i('ℓ'), m.row(typeof a === 'string' ? m.i(a, 'a') : m.i(a.t, 'a'), typeof b === 'string' ? m.i(b, 'b') : m.i(b.t, 'b')));
  const qtr = () => m.frac(m.n('1'), m.n('4')), sxt = () => m.frac(m.n('1'), m.n('16'));
  const half = () => m.frac(m.n('1'), m.n('2'));
  const defL = () => m.math(ell(), m.o('='), m.ln(), m.frac(m.row(m.sym('O', { sub: [g1, 'a', 'b'] }), m.o('+'), half()), m.row(m.sym('O', { sub: [g0, 'a', 'b'] }), m.o('+'), half())));
  const defT = () => m.math(m.sym('theta', { sub: ['a', 'b'] }), m.o('='), ell(), m.o('−'), qtr(), m.sum(m.i('b′', 'b')), ell('a', 'b′'), m.o('−'), qtr(), m.sum(m.i('a′', 'a')), ell('a′', 'b'), m.o('+'), sxt(), m.sum(m.row(m.i('a′', 'a'), m.o(','), m.i('b′', 'b'))), ell('a′', 'b′'));
  const H = SY.formula(el, { math: [defL(), defT()] });
  const d3 = (v) => (Math.abs(v) < 0.0005 ? 0 : v).toFixed(3).replace('-', '−');
  const pn = (v) => (d3(v).startsWith('−') ? m.paren(m.n(d3(v))) : m.n(d3(v)));
  return function set({ d, P, step }) {
    const toy = !d.key, i = 6, cA = { t: 'C', k: 'a' }, cB = { t: 'G', k: 'b' }; // the cell C at the first position, G at the second
    const thetaCG = () => m.sym('theta', { sub: [cA, cB] });
    const flag = (k) => (step === k ? E('span', { class: 'd3x-flag' }, toy ? ' ◀ the step shown' : ' ◀ the only step stored for real data') : '');
    let live = [];
    if (toy) {
      const L = P.raw, rowM = (L[4] + L[5] + L[6] + L[7]) / 4, colM = (L[2] + L[6] + L[10] + L[14]) / 4, all = L.reduce((s, v) => s + v, 0) / 16;
      live = [
        { note: E('span', {}, E('strong', {}, 'Ratio in each cell.'), flag(0), ` Events divided by background, with a half added to every count first (the code's pseudocount, ${PS}) so an empty cell cannot give zero or infinity. The log turns "times" into "plus", so averages can be subtracted. Dividing by the background cancels the genome's own habits, which both groups share. For the cell C then G in this table:`),
          math: m.math(ell(cA, cB), m.o('='), m.ln(), m.frac(m.row(m.n(String(d.ev[i]), 'O'), m.o('+'), half()), m.row(m.n(String(d.bg[i]), 'O'), m.o('+'), half())), m.o('='), m.n(d3(L[i])), m.space(1), m.text(`(shown as ${fX(L[i])})`)) },
        { note: E('span', {}, E('strong', {}, "Subtract each column's average."), flag(1), " The average of a column is the events' general liking for that letter at the second position, whatever the first letter. Taking it out holds that dull fact aside. For column G:"),
          math: m.math(m.frac(m.n('1'), m.n('4')), m.sum(m.i('a′', 'a')), ell('a′', cB), m.o('='), m.n(d3(colM))) },
        { note: E('span', {}, E('strong', {}, "Subtract each row's average."), flag(2), ' The same for the first position. After the column step, a row\'s average is its original average minus the overall average, which is why the overall average comes back with a plus sign in the formula. For row C, and the overall average:'),
          math: m.math(m.frac(m.n('1'), m.n('4')), m.sum(m.i('b′', 'b')), ell(cA, 'b′'), m.o('='), m.n(d3(rowM)), m.space(1.5), m.frac(m.n('1'), m.n('16')), m.sum(m.row(m.i('a′', 'a'), m.o(','), m.i('b′', 'b'))), ell('a′', 'b′'), m.o('='), m.n(d3(all))) },
        { note: 'Put together for the cell C then G. The picture shows the result as a multiplier, e to the power Δθ:',
          math: m.math(thetaCG(), m.o('='), m.n(d3(L[i])), m.o('−'), pn(rowM), m.o('−'), pn(colM), m.o('+'), pn(all), m.o('='), m.n(d3(P.ar[i]), 'theta'), m.space(1), m.text(`(shown as ${fX(P.ar[i])})`)) },
      ];
    } else {
      live = [
        { note: E('span', {}, E('strong', {}, 'Real data.'), flag(2), ' The published results store only the final 16 numbers, so the picture shows the last step. For the cell C then G:'),
          math: m.math(thetaCG(), m.o('='), m.n(d3(PAT[d.key][i]), 'theta'), m.space(1), m.text(`(shown as ${fX(PAT[d.key][i])})`)) },
      ];
    }
    H.set({
      lead: 'ℓ (uncoloured) is the log of the events-to-background ratio in one cell. Δθ is what remains of ℓ after the row and column averages are taken out. Each move uses one button of the stepper.',
      math: [defL(), defT()],
      source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL": "the double-centered 16-cell interaction log-odds matrix Δθ with a, b"; the first line is what this page\'s code computes (pseudocount ½, natural log), the second is double-centring written out',
      legend: [
        { key: 'theta', sub: ['a', 'b'], where: 'the numbers in the last picture of the stepper (and in the real examples), as multipliers e to the power Δθ.' },
        { key: 'O', sub: [{ t: '1', k: 'g' }, 'a', 'b'], means: 'the observed count in one cell of the events table (g = 1); with g = 0, the background table', where: 'not drawn here; the counts are the tables from step 4.' },
        { key: 'g', where: 'not drawn: 1 = events, on top of the ratio; 0 = background, underneath.' },
        { key: 'a', where: 'the row: letter at the first position.' },
        { key: 'b', where: 'the column: letter at the second position.' },
      ],
      expanded: [
        ...live,
        { note: 'Why not divide each count by its group\'s total first? It would subtract the same number from every ℓ, and that number is removed with the averages anyway, so Δθ would not change.' },
        { note: E('span', {}, 'The paper also reports a size measure, ', m.inline(m.sym('KL')), ' in nats, which, unlike G², does not grow with the number of windows. It is not drawn here.') },
      ],
    });
    const lis = el.querySelectorAll('.d3-sym-steps > ol > li');
    lis.forEach((li, k) => li.classList.toggle('d3x-now', toy && k === step));
  };
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  let setSym = null, pending = null;
  ex8A(body.querySelector('.d3-mount'), (st) => { if (setSym) setSym(st); else pending = st; });
  setSym = symBlock(body);
  if (pending) setSym(pending);
}
