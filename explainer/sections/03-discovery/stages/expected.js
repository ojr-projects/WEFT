// Section 03-discovery, stage "expected". See ../DEV.md for the contract.
import { BG, DASH, E, K, R, S, SCEN, badges, box, caption, cell, check, clamp, colTot, ease, f1, fitPair, full, grid4, lerp, line, pairLab, range, row, rowTot, scenPicker, txt } from '../core.js';

// Symbol layer: SY = ctx.sym, set in mount(). The code's table 0 is the events (paper g = 1), table 1 the background (g = 0).
let SY = null;
const gOf = (t) => ({ t: t ? '0' : '1', k: 'g' });

function gauge(svg, x, y, tLen, cLen, th, horiz, col) {
  const L = Math.min(cLen, tLen), over = Math.max(0, cLen - tLen), mk = (n, k) => (SY ? SY.mark(n, k) : n);
  if (horiz) svg.append(mk(R(x, y, L, th, { fill: col, opacity: 0.75 }), 'E'), mk(R(x + tLen, y, over, th, { fill: 'var(--warn)' }), 'E'), mk(R(x, y, tLen, th, DASH), 'O'));
  else svg.append(mk(R(x, y, th, L, { fill: col, opacity: 0.75 }), 'E'), mk(R(x, y + tLen, th, over, { fill: 'var(--warn)' }), 'E'), mk(R(x, y, th, tLen, DASH), 'O'));
}
// grid4 output: mark the number in each cell, the optional sub-line, and the row (a) / column (b) letters.
function markGrid(gEl, cellKey, subKey) {
  if (!SY) return gEl;
  gEl.querySelectorAll(':scope > g > text.d3-num').forEach((t) => SY.mark(t, cellKey));
  if (subKey) gEl.querySelectorAll(':scope > g > text.d3-mut').forEach((t) => SY.mark(t, subKey));
  [...gEl.querySelectorAll(':scope > text')].slice(0, 8).forEach((t, k) => SY.mark(t, k % 2 ? 'b' : 'a'));
  return gEl;
}

function ex6A(pane, scen, onState) {
  let ev, shots, h = 0, anim = null, compare = false, showObs = false, gsc = 1;
  const svgE = box(400, 320, 'Fitted event table with row and column gauges'), svgB = box(400, 320, 'Fitted background table with gauges'), svgM = box(210, 210, 'Merged pair counts as gauges');
  const chart = box(280, 92, 'Largest gauge gap after each half-step'), status = E('p', { class: 'd3-readout' }), banner = E('p', { class: 'd3-readout' });
  const KIND = ['rows', 'columns', 'cells'];
  chart.style.maxWidth = '420px'; svgM.style.maxWidth = '300px';
  const bK = [K.button('Rows', () => stepTo(h + 1)), K.button('Columns', () => stepTo(h + 1)), K.button('Cells', () => stepTo(h + 1))];
  const bCmp = K.button('Compare with observed', () => { compare = true; render(); });
  const settledAt = () => shots.findIndex((s) => s.kind === 2 && s.mis < 0.01);
  function stop() { if (anim) anim.cancel(); anim = null; }
  function load() {
    stop(); ev = SCEN[scen.v].ev; shots = fitPair(ev, BG, true).shots; h = 0; compare = false;
    gsc = 56 / Math.max(...rowTot(ev), ...colTot(ev), ...rowTot(BG), ...colTot(BG));
    render();
  }
  function stepTo(k, ms = 500) {
    if (k >= shots.length) return; stop();
    const a = shots[h].fit, b = shots[k].fit;
    anim = K.animate(ms, (t) => render(a.map((tb, g) => tb.map((v, i) => lerp(v, b[g][i], ease(t))))), () => { anim = null; h = k; render(); });
  }
  function run() {
    stop(); const s = settledAt(), target = s >= 0 ? s : shots.length - 1, h0 = h; if (target <= h0) return;
    anim = K.animate(250 * (target - h0), (t) => { h = h0 + Math.round(t * (target - h0)); render(); }, () => { anim = null; h = target; render(); });
  }
  function panel(svg, g, fit) {
    const obs = g ? BG : ev, f = fit[g], col = g ? 'var(--muted)' : 'var(--accent)', gx = 40, gy = 34, cw = 64, ch = 48;
    svg.replaceChildren(SY ? SY.mark(txt(0, 14, g ? 'background, fitted' : 'events, fitted', { fw: 600 }), 'g') : txt(0, 14, g ? 'background, fitted' : 'events, fitted', { fw: 600 }));
    svg.append(markGrid(grid4(gx, gy, f, { cw, ch, fill: (v) => ({ fill: col, 'fill-opacity': clamp(v / 48, 0, 1) }), label: (v) => f1(v), sub: showObs ? (v, i) => 'obs ' + obs[i] : null,
      outline: compare ? (v, i) => Math.abs(obs[i] - v) > 1 : null, outlineColor: 'var(--warn)', title: (v, i) => `${pairLab(i)}: fitted ${f1(v)}, observed ${obs[i]}` }), 'E', 'O'));
    const rt = rowTot(obs), ct = colTot(obs), rc = rowTot(f), cc = colTot(f);
    range(4).forEach((a) => gauge(svg, gx + 4 * cw + 8, gy + a * ch + 14, rt[a] * gsc, rc[a] * gsc, 20, true, col));
    range(4).forEach((b) => gauge(svg, gx + b * cw + 22, gy + 4 * ch + 8, ct[b] * gsc, cc[b] * gsc, 20, false, col));
    if (!SY) return;
    // tags: fitted cells, row gauges (fill = fitted row total, dashed = observed target), column gauges likewise
    const gv = gOf(g);
    SY.tag(svg, 296, 14, [{ k: 'E', sub: [gv, 'a', 'b'] }, ' in the cells'], { anchor: 'end', fs: 12 });
    SY.tag(svg, 400, 13, ['fill ', { k: 'E', sub: [gv, 'a', '·'] }], { anchor: 'end', fs: 12 });
    SY.tag(svg, 400, 28, ['dashed ', { k: 'O', sub: [gv, 'a', '·'] }], { anchor: 'end', fs: 12 });
    SY.tag(svg, 40, 308, ['columns: fill ', { k: 'E', sub: [gv, '·', 'b'] }, ', dashed ', { k: 'O', sub: [gv, '·', 'b'] }], { fs: 12 });
  }
  function render(fitOver) {
    const fit = fitOver || shots[h].fit, shot = shots[h];
    panel(svgE, 0, fit); panel(svgB, 1, fit);
    svgM.replaceChildren(txt(0, 14, 'merged pair counts', { fw: 600 }), txt(0, 28, 'events + background', { fs: 9, cls: 'd3-mut' }));
    svgM.append(markGrid(grid4(30, 50, range(16), { cw: 40, ch: 30, extra: (c, i, _i, cx, cy, cw, chh) => {
      const tg = ev[i] + BG[i], cu = fit[0][i] + fit[1][i], fr = Math.min(1, cu / tg);
      const fillR = R(cx + 2, cy + chh - 2 - fr * (chh - 4), cw - 4, fr * (chh - 4), { fill: 'var(--ink)', opacity: 0.25 }), dash = R(cx + 2, cy + 2, cw - 4, chh - 4, DASH);
      c.append(SY ? SY.mark(fillR, 'E') : fillR, SY ? SY.mark(dash, 'O') : dash);
      if (cu > tg * 1.005) c.append(R(cx + 1, cy + 1, cw - 2, chh - 2, { fill: 'none', stroke: 'var(--warn)', 'stroke-width': 2.5 }));
    }, title: (_v, i) => `${pairLab(i)}: target ${ev[i] + BG[i]}, now ${f1(fit[0][i] + fit[1][i])}` }), null));
    if (SY) {
      SY.tag(svgM, 30, 188, ['dashed ', { k: 'O', sub: ['·', 'a', 'b'] }], { fs: 11 });
      SY.tag(svgM, 30, 204, ['fill ', { k: 'E', sub: [{ t: '1', k: 'g' }, 'a', 'b'] }, ' + ', { k: 'E', sub: [{ t: '0', k: 'g' }, 'a', 'b'] }], { fs: 11 });
    }
    const next = h + 1 < shots.length ? shots[h + 1].kind : -2;
    bK.forEach((b, k) => { b.disabled = next !== k || !!anim; b.classList.toggle('is-active', next === k); });
    const s = settledAt(), settled = s >= 0 && h >= s;
    status.textContent = h === 0 ? 'Start: every fitted cell is 1.0. Press "Rows".' : `Round ${shot.sweep}, after ${KIND[shot.kind]} · largest gauge gap ${shot.mis < 0.001 ? shot.mis.toExponential(1) : shot.mis.toFixed(3)}`;
    banner.textContent = settled ? `Settled after ${shots[s].sweep} round${shots[s].sweep === 1 ? '' : 's'}.` : '';
    bCmp.style.display = settled ? '' : 'none';
    chart.replaceChildren(txt(0, 10, 'largest gauge gap (log scale)', { fs: 9, cls: 'd3-mut' }), line(30, 80, 276, 80), line(30, 14, 30, 80));
    [2, 0, -2].forEach((p) => chart.append(txt(26, 80 - ((p + 3) / 5) * 66 + 3, `1e${p}`, { anchor: 'end', fs: 8, cls: 'd3-mut' })));
    const N = Math.max(12, Math.min(shots.length - 1, 24)), pts = shots.slice(0, h + 1).filter((_, k) => k <= N).map((sh, k) => `${30 + (k / N) * 246},${80 - ((clamp(Math.log10(Math.max(sh.mis, 1e-3)), -3, 2) + 3) / 5) * 66}`);
    chart.append(S('polyline', { points: pts.join(' '), fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1.5 }));
    if (!fitOver && onState) onState({ ev, shots, h, settled, settledSweep: s >= 0 ? shots[s].sweep : null });
  }
  const chk = check(' show observed counts', (v) => { showObs = v; render(); });
  pane.append(badges(K.toyBadge()), scenPicker(scen, load),
    row(...bK, K.button('Run to the end', run), K.button('Reset', () => { stop(); h = 0; compare = false; render(); }), chk.el, bCmp), status, banner,
    E('div', { class: 'd3-flex' }, cell(svgE), cell(svgB)), E('div', { class: 'd3-flex' }, cell(svgM, true), cell(chart)),
    caption("The expected table is built by stretching rows, then columns, then cells, and repeating until every gauge is full at once (toy data). Dashed outlines are targets taken from the observed tables; orange shows overshoot. Try 'single positions only': the expected table lands exactly on the observed one, so there is nothing left for the pair to explain. Try 'pairing only': each position alone shows nothing, and the whole difference is left over."));
  load();
}

// ---------- the expression block ----------
function symBlock(body) {
  const m = SY.m, el = body.querySelector('.d3-symbols');
  const X = (key, g, a, b) => m.sym(key, { sub: [g, a, b] });
  const G1 = { t: '1', k: 'g' }, cA = { t: 'C', k: 'a' }, cB = { t: 'G', k: 'b' };
  const w = (s) => m.text(s);
  const constraints = [
    m.math(m.sum(m.i('b', 'b')), X('E', 'g', 'a', 'b'), m.o('='), X('O', 'g', 'a', '·'), m.space(1), w('(rows)')),
    m.math(m.sum(m.i('a', 'a')), X('E', 'g', 'a', 'b'), m.o('='), X('O', 'g', '·', 'b'), m.space(1), w('(columns)')),
    m.math(m.sum(m.i('g', 'g')), X('E', 'g', 'a', 'b'), m.o('='), X('O', '·', 'a', 'b'), m.space(1), w('(merged cells)')),
  ];
  const upd = (tot) => m.math(X('E', 'g', 'a', 'b'), m.o('←'), X('E', 'g', 'a', 'b'), m.o('×'), m.frac(X('O', ...tot), X('E', ...tot)));
  const fx = (v) => (Math.abs(v) >= 100 ? v.toFixed(0) : v.toFixed(v < 10 ? 2 : 1));
  // Live example for one update: the state just before the last time this half-step ran, or the current state if it has not run yet.
  function example(st, kind) {
    const { ev, shots, h } = st;
    let idx = -1; for (let q = h; q >= 1; q--) if (shots[q].kind === kind) { idx = q; break; }
    const pre = idx > 0 ? shots[idx - 1].fit : shots[h].fit, when = idx > 0 ? `The last time this ran (round ${shots[idx].sweep})` : 'The next time this runs';
    const verb = idx > 0 ? 'were' : 'will be';
    let target, now, lhs, what;
    if (kind === 0) { target = rowTot(ev)[1]; now = rowTot(pre[0])[1]; lhs = () => X('E', G1, cA, 'b'); what = 'the events row C (first letter C)'; }
    else if (kind === 1) { target = colTot(ev)[2]; now = colTot(pre[0])[2]; lhs = () => X('E', G1, 'a', cB); what = 'the events column G (second letter G)'; }
    else { target = ev[6] + BG[6]; now = pre[0][6] + pre[1][6]; lhs = () => X('E', 'g', cA, cB); what = 'the pair C then G, events plus background'; }
    const has = idx > 0 ? 'had' : 'has';
    const note = `${when}, ${what} ${has} a fitted total of ${fx(now)} against an observed target of ${target}, so its cells ${verb} multiplied by ${target} ÷ ${fx(now)} = ${(target / now).toFixed(3)}:`;
    return { note, math: m.math(lhs(), m.o('←'), lhs(), m.o('×'), m.frac(m.n(String(target), 'O'), m.n(fx(now), 'E')), m.o('='), lhs(), m.o('×'), m.n((target / now).toFixed(3))) };
  }
  const flag = (s) => E('span', { class: 'd3x-flag' }, s);
  const H = SY.formula(el, { math: constraints });
  function set(st) {
    const active = st.h === 0 ? -1 : st.shots[st.h].kind; // half-step just done (-1: none yet)
    const lab = (k) => (active === k ? flag(' ◀ the half-step just done') : st.h === 0 && k === 0 ? flag(' ◀ next') : '');
    const ex = [0, 1, 2].map((k) => example(st, k));
    const step = (k, title, why, tot) => ({ note: E('span', {}, E('strong', {}, title), lab(k), ' ', why, ' ', ex[k].note), math: [upd(tot), ex[k].math] });
    H.set({
      lead: 'The expected table E must add up, in three ways, to the same totals as the observed table O. Each line below is one of the three dull facts; the letters g, a and b run over both groups and all four letters, so each line is really 8 or 16 separate totals.',
      math: constraints,
      source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL": the null "preserves all single-position foreground/control effects (O with g, a, · and O with g, ·, b) as well as the pooled background dinucleotide correlation (O with ·, a, b)"; E is fitted by IPF "until the maximum marginal discrepancy falls below 10⁻¹⁰"',
      legend: [
        { key: 'E', sub: ['g', 'a', 'b'], where: 'the number in each cell of the two fitted tables. Its totals are the filled parts of the gauges.' },
        { key: 'O', sub: ['g', 'a', '·'], means: 'a row total of the observed table: how many windows in group g have letter a at the first position, whatever the second letter', where: 'the dashed outline of each gauge to the right of a row.' },
        { key: 'O', sub: ['g', '·', 'b'], means: 'a column total: how many windows in group g have letter b at the second position', where: 'the dashed outline of each gauge under a column.' },
        { key: 'O', sub: ['·', 'a', 'b'], means: 'a merged count: windows with letters a then b, events and background added together', where: 'the dashed outlines in the small "merged pair counts" grid.' },
        { key: 'g', where: 'which fitted table: events (g = 1) or background (g = 0).' },
        { key: 'a', where: 'the row (letter at −4).' },
        { key: 'b', where: 'the column (letter at +2).' },
      ],
      expanded: [
        { note: 'A dot in place of a label means "added up over it". A row total adds the four cells in a row; a merged count adds the events cell and the background cell for the same pair:',
          math: [m.math(X('O', 'g', 'a', '·'), m.o('='), m.sum(m.i('b', 'b')), X('O', 'g', 'a', 'b'), m.space(1.5), X('O', '·', 'a', 'b'), m.o('='), X('O', G1, 'a', 'b'), m.o('+'), X('O', { t: '0', k: 'g' }, 'a', 'b'))] },
        { note: E('span', {}, E('strong', {}, 'Start.'), st.h === 0 ? flag(' ◀ now') : '', ' Every fitted cell is set to 1, so the expected table knows nothing yet. Each half-step then multiplies a group of cells by one number: the observed total divided by the fitted total. That makes the fitted total equal to the target, and, because every cell in the group is multiplied by the same number, keeps the cells of the group in the same proportion to each other.'),
          math: m.math(X('E', 'g', 'a', 'b'), m.o('='), m.n('1'), m.space(0.6), w('for all 32 cells')) },
        step(0, '"Rows".', 'Holds fixed how often each group shows each letter at the first position. Each row of each table is multiplied so its total matches the observed row total.', ['g', 'a', '·']),
        step(1, '"Columns".', 'Holds fixed the same thing for the second position. This spoils the row totals a little, which the next round repairs.', ['g', '·', 'b']),
        step(2, '"Cells".', "Holds fixed the genome's own habit of linking the two positions: the 16 merged pair counts. The events cell and the background cell for a pair are multiplied by the same number, so the step fixes the pair's total without saying which group it favours.", ['·', 'a', 'b']),
        { note: `Go round again: rows, columns, cells. The program stops when the largest gap between any filled gauge and its dashed target (the chart) is below 10⁻¹⁰. ${st.settledSweep ? `The picture calls it settled once the gap is below 0.01, after ${st.settledSweep} round${st.settledSweep === 1 ? '' : 's'} for this scenario.` : ''}`,
          math: m.math(m.text('largest '), m.o('|'), X('E', 'g', 'a', '·'), m.o('−'), X('O', 'g', 'a', '·'), m.o('|'), m.o(','), m.space(0.3), m.text('and the same for the other two sets of totals'), m.o('<'), m.sup(m.n('10'), m.n('−10'))) },
        { note: 'What is not held fixed: how the pair pattern differs between events and background. In the finished table the log of the events-to-background ratio of any cell is a number for its row plus a number for its column, with no extra for the particular pair. The next step measures how far the observed table is from that.',
          math: m.math(m.ln(), m.frac(X('E', G1, 'a', 'b'), X('E', { t: '0', k: 'g' }, 'a', 'b')), m.o('='), w('(a number for row '), m.i('a', 'a'), w(')'), m.o('+'), w('(a number for column '), m.i('b', 'b'), w(')')) },
      ],
    });
    // emphasise the update that matches the current half-step
    const lis = el.querySelectorAll('.d3-sym-steps > ol > li'), nowIdx = active >= 0 ? active + 2 : 1;
    lis.forEach((li, k) => li.classList.toggle('d3x-now', k === nowIdx));
  }
  return set;
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  let setSym = null, last = null, pending = null;
  const onState = (st) => {
    const key = `${ctx.scen.v}:${st.h}`;
    if (key === last) return; last = key;
    if (setSym) setSym(st); else pending = st;
  };
  ex6A(body.querySelector('.d3-mount'), ctx.scen, onState);
  setSym = symBlock(body);
  if (pending) setSym(pending);
}
