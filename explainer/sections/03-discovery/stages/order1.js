// Section 03-discovery, stage "order1". See ../DEV.md for the contract.
// One position, two groups, four letters: the 2 × 4 table, its expected counts and G²_i, drawn as a literal picture of the arithmetic.
import { B4, DASH, E, K, R, R1, S, SRC_STEER, T_SINGLE, badges, box, caption, ease, fG, fI, g2Single, lerp, line, realBadge, seg, source, sum, txt } from '../core.js';

const DATA = [
  { lab: 'toy', ev: T_SINGLE.ev, bg: T_SINGLE.bg, toy: true },
  { lab: 'real, offset −2', ...R1['-2'] },
  { lab: 'real, offset +1', ...R1['1'] },
];
function realNote(holder, di) { holder.replaceChildren(...(di ? [badges(realBadge()), source(SRC_STEER + 'SBS2.order1.tsv; SBS2, external cohort; exploratory analysis')] : [badges(K.toyBadge())])); }

// ---------- numbers ----------
const num = (x, dp) => Math.abs(x).toLocaleString('en-GB', { minimumFractionDigits: dp, maximumFractionDigits: dp });
const sgn = (x, dp) => { const s = num(x, dp); return (x < 0 && /[1-9]/.test(s) ? '−' : '') + s; };
const pct = (x) => Math.round(100 * x) + '%';
/** Everything the picture and the expression need for one data set. Cells are in reading order: A events, A background, C events, … */
function calc(d) {
  const { expE, expB, g2 } = g2Single(d.ev, d.bg);
  const n1 = sum(d.ev), n0 = sum(d.bg), n = n1 + n0, pool = d.ev.map((x, i) => x + d.bg[i]), toy = !!d.toy;
  const cells = [];
  B4.forEach((L, i) => [[1, d.ev[i], expE[i]], [0, d.bg[i], expB[i]]].forEach(([g, o, e]) => cells.push({ i, g, L, o, e, r: o / e, c: o > 0 ? 2 * o * Math.log(o / e) : 0 })));
  // Decimals for the eight shares: the fewest (from 1 for real data, 2 for the toy) at which the rounded shares add up exactly to the
  // rounded total, so the bottom row visibly sums to the G² shown. If none does, the sum line says "≈" instead (cdp.exact = false).
  const g2r = g2, cdp = [toy ? 2 : 1, 2, 3].map((dp) => ({ dp, exact: Math.abs(sum(cells.map((k) => +k.c.toFixed(dp))) - +g2r.toFixed(dp)) < 10 ** -(dp + 3) })).find((x) => x.exact) || { dp: 2, exact: false };
  const fmt = {
    O: (x) => fI(x), E: (x) => (toy ? num(x, 1) : fI(x)), r: (x) => num(x, toy ? 2 : 3),
    c: (x) => sgn(x, cdp.dp), G: (x) => (toy ? num(x, 2) : fG(x)), Gs: (x) => num(x, cdp.dp),
  };
  const pearson = sum(cells.map((k) => ((k.o - k.e) ** 2) / k.e));
  return { d, toy, n1, n0, n, pool, expE, expB, g2, cells, fmt, pearson, exact: cdp.exact, share: n1 / n, sc: 225 / Math.max(...pool) };
}

// ---------- geometry ----------
const W = 760, H = 470, LZ = 150, BASE = 320, HMAX = 225, BW = 40;
const ROW = { O: 362, E: 381, r: 400, c: 419 }, SUMY = 452;
const cxOf = (i) => LZ + 75 + 150 * i;
const xOf = (i, g) => (g ? cxOf(i) - 50 : cxOf(i) + 10); // left edge of the events (g = 1) or background (g = 0) bar
const FILL = { 1: 'var(--accent)', 0: 'var(--muted)' };

// ---------- the stage ----------
function build(body, ctx) {
  const SY = ctx.sym, m = SY.m, pane = body.querySelector('.d3-mount');
  let di = 0, step = 1, anim = null, c = calc(DATA[0]);
  const svg = box(W, H, 'One position: observed bars, the letter piles, the overall split, the expected outlines, and the pieces of G²');
  const holder = E('div', { class: 'd3-scroll o1-scroll' }, svg);
  const note = E('div');

  // A bar of v windows standing on y = yb. Toy counts are drawn as blocks of two so they can be counted.
  function bar(x, yb, v, fill, attrs = {}) {
    const g = S('g', attrs), h = v * c.sc;
    if (!c.toy) g.append(R(x, yb - h, BW, h, { fill }));
    else for (let k = 0; k * 2 < v; k++) { const bh = Math.min(2, v - k * 2) * c.sc; g.append(R(x, yb - k * 2 * c.sc - bh, BW, bh - 0.7, { fill })); }
    return g;
  }
  const obs = (x, yb, v, g, attrs) => SY.mark(bar(x, yb, v, FILL[g], attrs), 'O');
  const sub1 = (g, a) => [{ t: String(g), k: 'g' }, { t: a, k: 'a' }];

  function header(k8) {
    const est = (s) => s.length * 6.1;
    const t1 = `events: ${fI(c.n1)} windows`, t0 = `background: ${fI(c.n0)} windows`;
    let x = 8;
    [[1, t1], [0, t0]].forEach(([g, t]) => {
      svg.append(R(x, 8, 11, 11, { fill: FILL[g], rx: 2 }), txt(x + 16, 18, t, { fs: 11 }));
      SY.tag(svg, x + 16 + est(t) + 6, 18, 'g', { after: ` = ${g}`, fs: 11 });
      x += 16 + est(t) + 52;
    });
    if (k8) svg.append(SY.mark(txt(W - 8, 20, `G² = ${c.fmt.G(c.g2)}`, { anchor: 'end', cls: 'd3-big', color: 'var(--sym-G2)' }), 'G2'));
  }

  // The tall bar on the left: all N windows, split N₁ : N₀. Same height whatever N is, because only the fraction matters.
  function splitBar() {
    const top = BASE - HMAX, h1 = HMAX * c.share, x = 14;
    svg.append(SY.mark(S('g', {}, R(x, BASE - h1, 30, h1, { fill: FILL[1] }), R(x, top, 30, HMAX - h1, { fill: FILL[0] }), R(x, top, 30, HMAX, { fill: 'none', stroke: 'var(--ink)' })), 'N'));
    svg.append(SY.mark(txt(x, top - 8, `all windows: ${fI(c.n)}`, { fs: 10, fw: 600 }), 'N'));
    SY.tag(svg, x, top - 22, 'N', { fs: 11 });
    [[1, BASE - h1 / 2, c.n1, c.share], [0, top + (HMAX - h1) / 2, c.n0, 1 - c.share]].forEach(([g, y, v, f]) => {
      SY.tag(svg, x + 36, y - 9, 'N',{ sub: [{ t: String(g), k: 'g' }], fs: 11 });
      svg.append(SY.mark(txt(x + 36, y + 8, `${fI(v)} (${pct(f)})`, { fs: 10, fw: 600, color: g ? 'var(--accent)' : null }), 'N'));
    });
  }

  function column(i, e) {
    const cx = cxOf(i), xe = xOf(i, 1), xb = xOf(i, 0), xp = cx - 20, d = c.d, o1 = d.ev[i], o0 = d.bg[i], P = c.pool[i], sc = c.sc;
    const E1 = c.expE[i], E0 = c.expB[i], L = B4[i], first = i === 0;
    if (step === 1) {
      svg.append(obs(xe, BASE, o1, 1), obs(xb, BASE, o0, 0));
      if (first) { SY.tag(svg, xe + BW / 2, BASE - o1 * sc - 6, 'O', { sub: sub1(1, L), anchor: 'middle' }); SY.tag(svg, xb + BW / 2, BASE - o0 * sc - 6, 'O', { sub: sub1(0, L), anchor: 'middle' }); }
      return;
    }
    if (step >= 2 && step <= 4) {
      if (step === 2 && e < 1) { // the two bars slide together into one pile
        svg.append(obs(lerp(xe, xp, e), BASE, o1, 1), obs(lerp(xb, xp, e), lerp(BASE, BASE - o1 * sc, e), o0, 0));
        return;
      }
      const top = BASE - P * sc, yb = BASE - o1 * sc;
      svg.append(obs(xp, BASE, o1, 1), obs(xp, yb, o0, 0), R(xp, top, BW, P * sc, { fill: 'none', stroke: 'var(--ink)', 'stroke-width': 1 }));
      svg.append(SY.mark(txt(cx, top - 5, fI(P), { anchor: 'middle', fs: 10, fw: 600 }), 'O'));
      if (first) SY.tag(svg, cx, top - 22, 'O', { sub: ['·', { t: L, k: 'a' }], anchor: 'middle' });
      if (step >= 3) svg.append(txt(cx + 24, Math.min(BASE - 3, yb + 4), `${pct(o1 / P)} events`, { fs: 10, fw: 600, color: 'var(--accent)' }));
      if (step === 4) {
        const cut = BASE - P * sc * c.share, h = P * sc;
        svg.append(SY.mark(S('g', {}, R(cx - 31, BASE - h * c.share, 6, h * c.share, { fill: FILL[1] }), R(cx - 31, top, 6, h * (1 - c.share), { fill: FILL[0] })), 'N'));
        svg.append(SY.mark(line(cx - 31, cut, cx + 20, cut, { ...DASH, 'stroke-width': 2 }), 'E'));
        svg.append(SY.mark(txt(cx - 35, cut + 4, pct(c.share), { anchor: 'end', fs: 10, fw: 600, color: 'var(--sym-N)' }), 'N'));
      }
      return;
    }
    // steps 5–7: observed bars with their expected outlines
    const fade = step === 5 ? e : 1;
    svg.append(obs(xe, BASE, o1, 1, { opacity: 0.15 + 0.85 * fade }), obs(xb, BASE, o0, 0, { opacity: 0.15 + 0.85 * fade }));
    if (step >= 6) [[xe, o1, E1], [xb, o0, E0]].forEach(([x, o, ex]) => svg.append(R(x - 2, BASE - Math.max(o, ex) * sc, BW + 4, Math.abs(o - ex) * sc, { fill: 'var(--sym-G2)', 'fill-opacity': 0.4 })));
    svg.append(SY.mark(R(lerp(xp, xe, fade), BASE - E1 * sc, BW, E1 * sc, DASH, S('title', {}, `expected ${c.fmt.E(E1)}`)), 'E'));
    svg.append(SY.mark(R(lerp(xp, xb, fade), lerp(BASE - P * sc, BASE - E0 * sc, fade), BW, E0 * sc, DASH, S('title', {}, `expected ${c.fmt.E(E0)}`)), 'E'));
    if (first && fade >= 1) {
      SY.tag(svg, xe + BW / 2, BASE - Math.max(o1, E1) * sc - 6, 'O', { sub: sub1(1, L), anchor: 'middle' });
      SY.tag(svg, xb + BW / 2, BASE - Math.max(o0, E0) * sc - 6, 'O', { sub: sub1(0, L), anchor: 'middle' });
      SY.tag(svg, xe - 4, BASE - E1 * sc + 12, 'E', { sub: sub1(1, L), anchor: 'end' });
      SY.tag(svg, xb + BW + 4, BASE - E0 * sc + 12, 'E', { sub: sub1(0, L) });
    }
  }

  // The rows of numbers under the bars, one per piece of arithmetic, and the running sum.
  function rows(t) {
    const shown = { O: true, E: step >= 4, r: step >= 6, c: step >= 7 };
    const k = step === 7 ? (t >= 1 ? 8 : Math.max(1, Math.ceil(t * 8))) : 0;
    const lab = { O: 'observed', E: 'expected', r: 'ratio', c: 'share of G²' };
    const tags = {
      O: [{ k: 'O', sub: ['g', 'a'] }], E: [{ k: 'E', sub: ['g', 'a'] }],
      r: [{ k: 'O', sub: ['g', 'a'] }, ' / ', { k: 'E', sub: ['g', 'a'] }], c: ['2 ', { k: 'O' }, ' ln(', { k: 'O' }, '/', { k: 'E' }, ')'],
    };
    const key = { O: 'O', E: 'E', r: null, c: 'G2' };
    Object.keys(ROW).forEach((r) => {
      if (!shown[r]) return;
      const y = ROW[r];
      svg.append(txt(6, y, lab[r], { fs: 10, cls: 'd3-mut' }));
      SY.tag(svg, LZ - 4, y, tags[r], { anchor: 'end', fs: 11 });
      c.cells.forEach((cl, n) => {
        if (r === 'c' && n >= k) return;
        const v = r === 'O' ? c.fmt.O(cl.o) : r === 'E' ? c.fmt.E(cl.e) : r === 'r' ? c.fmt.r(cl.r) : c.fmt.c(cl.c);
        const node = txt(xOf(cl.i, cl.g) + BW / 2, y, v, { anchor: 'middle', fs: 9.5, fw: r === 'c' ? 600 : null, color: r === 'c' ? 'var(--sym-G2)' : r === 'E' ? 'var(--sym-E)' : null });
        svg.append(key[r] ? SY.mark(node, key[r]) : node);
      });
    });
    if (step === 7) {
      const terms = c.cells.slice(0, k).map((cl) => c.fmt.c(cl.c)), run = sum(c.cells.slice(0, k).map((cl) => cl.c));
      const tx = txt(6, SUMY, '', { fs: 10, cls: 'o1-sum' });
      tx.append(SY.mark(S('tspan', { 'font-weight': 700 }, 'G²'), 'G2'), ' = ' + terms.map((s, n) => (n ? (s[0] === '−' ? ' − ' + s.slice(1) : ' + ' + s) : s)).join(''));
      if (k < 8) tx.append(` … (${k} of 8 so far: ${c.fmt.c(run)})`);
      else tx.append(c.exact ? ' = ' : ' ≈ ', SY.mark(S('tspan', { 'font-weight': 700 }, c.fmt.Gs(c.g2)), 'G2'));
      svg.append(tx);
    }
    return k;
  }

  function draw(t = 1) {
    const e = ease(t);
    svg.replaceChildren();
    B4.forEach((L, i) => { const cx = cxOf(i); svg.append(line(cx - 62, BASE, cx + 62, BASE, { stroke: 'var(--ink)' }), SY.mark(txt(cx, BASE + 17, L, { anchor: 'middle', fw: 700, fs: 13, color: K.baseColor(L) }), 'a')); });
    if (step >= 3) splitBar();
    B4.forEach((_, i) => column(i, e));
    const k = rows(t);
    header(step === 7 && k === 8);
  }

  function go(stg, s) {
    if (!holder.parentNode) stg.append(holder);
    step = s; if (anim) anim.cancel(); anim = null;
    const ms = { 2: 700, 5: 700, 7: 1600 }[s];
    if (ms) anim = K.animate(ms, (t) => draw(t)); else draw(1);
    emph();
  }

  // ---------- the stepper (texts are getters so they follow the chosen data set) ----------
  const A = () => ({ o1: c.d.ev[0], o0: c.d.bg[0], P: c.pool[0], E1: c.expE[0] });
  const same = () => c.cells.every((k) => Math.abs(k.o - k.e) < 1e-9);
  const STEPS = [
    { title: 'What was counted', get text() { return `Each bar is a number of windows at this one position, one pair of bars per letter: events in purple, background in grey. The numbers are in the first row under the picture. ${c.n1 === c.n0 ? `The two groups have ${fI(c.n1)} windows each.` : `The two groups are not the same size: ${fI(c.n1)} event windows and ${fI(c.n0)} background windows.`}`; } },
    { title: 'A total for each letter', get text() { const a = A(); return `Put each letter's two bars into one pile. The pile's height is how often that letter turns up here, whichever group the window came from (for A: ${fI(a.o1)} + ${fI(a.o0)} = ${fI(a.P)}). The pile keeps its colours, so you can still see how that letter's own windows divide between events and background.`; } },
    { title: 'The overall split', get text() { return `Now ignore the letters. Of all ${fI(c.n)} windows, ${fI(c.n1)} are events: ${pct(c.share)} (the bar on the left). This is the idea being tested: if the mutation process does not care which letter sits here, every letter's pile should divide the way all windows do, ${pct(c.share)} events. Beside each pile is that letter's own split, for comparison.`; } },
    { title: 'Cut every pile at that same split', get text() { const a = A(); return `Every pile is cut at the same ${pct(c.share)} mark (dashed line), whatever its own colours say. Below the cut is the expected number of event windows for that letter, above it the expected background. For A: ${fI(a.P)} × ${fI(c.n1)} / ${fI(c.n)} = ${c.fmt.E(a.E1)}. That is the familiar row total × column total ÷ grand total. The expected counts are the second row.`; } },
    { title: 'Put the pieces back as outlines', get text() { return `The two parts of each cut pile go back to where the bars stood, as dashed outlines. They are not the original bars, because every pile was cut at the overall split, not at its own split. ${same() ? 'Here every bar sits exactly on its outline: the background was matched on this position, so every letter already divides like all windows do.' : "Where a letter's own split differs from the overall split, its bars miss their outlines: the events bar is above its outline by exactly as much as the background bar is below it, or the other way round."}`; } },
    { title: 'Compare each bar with its outline', text: 'Divide each observed count by its expected count (third row). 1 is a perfect match, above 1 means more than expected, below 1 fewer. A ratio is used, not a difference, because being 8 windows short matters more out of 12 than out of 120. Orange shows the gaps.' },
    { title: 'Add up the gaps: G²', get text() { return `Each bar contributes 2 × O × ln(O / E), where O is its count and E its outline (bottom row). It is positive when the bar is above its outline and negative when below. The eight add up to G² = ${c.fmt.G(c.g2)}. G² is never below zero, and is zero only when every bar sits on its outline${same() ? ', as here' : ''}. The bigger it is, the harder it is to believe that all four letters share one split.`; } },
  ].map((s, n) => ({ title: s.title, get text() { return s.text; }, enter: (stg) => go(stg, n + 1) }));

  pane.append(note, seg(DATA.map((d) => d.lab), (i) => { di = i; c = calc(DATA[i]); realNote(note, i); fb.set(formulaOpts()); stp.go(stp.index); }).el);
  realNote(note, 0);

  // ---------- the expression block ----------
  const O = (g, a) => m.sym('O', { sub: [g, a] }), Ex = (g, a) => m.sym('E', { sub: [g, a] });
  const g1 = { t: '1', k: 'g' }, g0 = { t: '0', k: 'g' }, aA = { t: 'A', k: 'a' };
  const Ng = (g) => (g == null ? m.sym('N') : m.sym('N', { sub: [g] }));
  const w = (s) => m.text(s);
  const N = (s, key) => m.n(s, key);
  const term = (s, key) => (s[0] === '−' ? m.paren(N(s, key)) : N(s, key));
  function formulaOpts() {
    const a = A(), f = c.fmt, ratio = a.o1 / a.E1, cA = c.cells[0].c;
    const sumRow = [];
    c.cells.forEach((cl, n) => { if (n) sumRow.push(m.o('+')); sumRow.push(term(f.c(cl.c), 'G2')); });
    return {
      lead: 'The paper writes the test at one position i as a sum over the eight bars: two groups g times four letters a.',
      math: [
        m.math(m.sym('G2', { sub: ['i'] }), m.o('='), m.n('2'),
          m.sum(m.row(m.i('g', 'g'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1')))),
          m.sum(m.row(m.i('a', 'a'), m.o('='), m.n('0')), m.n('3')),
          O('g', 'a'), m.ln(), m.frac(O('g', 'a'), Ex('g', 'a')), m.space(1.5), m.sym('df'), m.o('='), m.n('3')),
        m.math(Ex('g', 'a'), m.o('='), O('·', 'a'), m.o('×'), m.frac(Ng('g'), Ng())),
        m.math(O('·', 'a'), m.o('='), O(g1, 'a'), m.o('+'), O(g0, 'a'), m.o(','), m.space(1),
          Ng('g'), m.o('='), m.sum(m.i('a', 'a')), O('g', 'a'), m.o(','), m.space(1), Ng(), m.o('='), Ng(g1), m.o('+'), Ng(g0)),
      ],
      source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL": equation 1 with one position instead of two ("order-1 tests at a single offset i evaluate the 2 × 4 likelihood-ratio G²_i, df = 3"). The letters A, C, G, T are coded a = 0 … 3. For one position the expected counts follow directly from the totals, as in the second and third lines',
      legend: [
        { key: 'G2', sub: ['i'], where: 'the sum of the bottom row; shown top right at the last step.' },
        { key: 'O', sub: ['g', 'a'], where: 'the solid bars, and the first row of numbers.' },
        { key: 'O', sub: ['·', 'a'], means: 'the dot in place of g means "both groups added together": one pile per letter', where: 'the piles in steps 2 to 4, with their totals on top.' },
        { key: 'N', sub: ['g'], means: 'the number of windows in group g (N₁ events, N₀ background); N without a label is all windows, N₁ + N₀', where: 'the tall split bar on the left, and its thin copies beside each pile in step 4.' },
        { key: 'E', sub: ['g', 'a'], where: 'the dashed cut on each pile, then the dashed outlines; the second row of numbers.' },
        { key: 'g', where: 'purple (g = 1, events) or grey (g = 0, background).' },
        { key: 'a', means: 'the letter (A, C, G or T) found at the position being tested', where: 'the letter under each pair of bars.' },
        { key: 'i', means: 'the one position being tested, counted from the mutated site', where: c.d.toy ? 'not drawn; the toy position stands for any one offset.' : `not drawn; here ${di === 1 ? '−2' : '+1'}.` },
        { key: 'df', means: 'how many of the eight bars are free to miss their outlines once the four letter totals and the two group totals are fixed: choose the events bars for three letters and every other bar follows (8 − 4 − 2 + 1 = 3)', where: 'not drawn. It matters for judging how large is large, which comes in a later section.' },
      ],
      expanded: [
        { note: `Step 1, what was counted. One bar, events at letter A, and the two group sizes:`,
          math: m.math(O(g1, aA), m.o('='), N(fI(a.o1), 'O'), m.space(1.5), Ng(g1), m.o('='), N(fI(c.n1), 'N'), m.space(1.5), Ng(g0), m.o('='), N(fI(c.n0), 'N')) },
        { note: 'Step 2, the pile for letter A, both groups added:',
          math: m.math(O('·', aA), m.o('='), O(g1, aA), m.o('+'), O(g0, aA), m.o('='), N(fI(a.o1)), m.o('+'), N(fI(a.o0)), m.o('='), N(fI(a.P), 'O')) },
        { note: 'Step 3, the overall split: the share of all windows that are events. This one number is used for every letter:',
          math: m.math(m.frac(Ng(g1), Ng()), m.o('='), m.frac(N(fI(c.n1)), N(fI(c.n))), m.o('='), N(num(c.share, 3), 'N')) },
        { note: "Step 4, cut A's pile at that split. This is row total × column total ÷ grand total:",
          math: m.math(Ex(g1, aA), m.o('='), O('·', aA), m.o('×'), m.frac(Ng(g1), Ng()), m.o('='), N(fI(a.P)), m.o('×'), N(num(c.share, 3)), m.o('='), N(f.E(a.E1), 'E')) },
        { note: `Step 5, why the outline is not the original bar: A's own split is ${fI(a.o1)} / ${fI(a.P)} = ${num(a.o1 / a.P, 3)}, not ${num(c.share, 3)}. So:`,
          math: m.math(O(g1, aA), m.o('='), N(fI(a.o1), 'O'), m.space(1), w(Math.abs(a.o1 - a.E1) < 1e-9 ? 'equals' : 'differs from'), m.space(1), Ex(g1, aA), m.o('='), N(f.E(a.E1), 'E')) },
        { note: 'Step 6, compare by ratio (a ratio, because missing by 8 matters more out of 12 than out of 120):',
          math: m.math(m.frac(O(g1, aA), Ex(g1, aA)), m.o('='), m.frac(N(fI(a.o1), 'O'), N(f.E(a.E1), 'E')), m.o('='), N(c.fmt.r(ratio))) },
        { note: "Step 7, this bar's share of G², then all eight shares added (the bottom row, left to right):",
          math: [m.math(m.n('2'), m.o('×'), N(fI(a.o1), 'O'), m.o('×'), m.ln(), m.frac(N(fI(a.o1), 'O'), N(f.E(a.E1), 'E')), m.o('='), N(f.c(cA), 'G2')),
            m.math(m.sym('G2', { sub: ['i'] }), m.o('='), ...sumRow, m.o(c.exact ? '=' : '≈'), N(f.Gs(c.g2), 'G2'))] },
        { note: `Why the total cannot be negative: each bar's share is always at least 2 × (O − E), and the O − E values cancel out over the table (within each letter, the two bars miss their outlines by the same amount in opposite directions). So the shares can be negative, but their total is zero or more. Pearson's chi-square on the same expected counts, the sum of (O − E)² / E, gives ${c.toy ? num(c.pearson, 2) : fG(c.pearson)} here, against G² = ${f.G(c.g2)}.`,
          math: m.math(m.sym('G2', { sub: ['i'] }), m.o('≥'), m.n('0'), m.space(2), w('Pearson: '), m.sum(m.i('g', 'g')), m.sum(m.i('a', 'a')),
            m.frac(m.sup(m.paren(O('g', 'a'), m.o('−'), Ex('g', 'a')), m.n('2')), Ex('g', 'a'))) },
      ],
    };
  }
  const fb = SY.formula(body.querySelector('.d3-symbols'), formulaOpts());
  const fbSet = fb.set; fb.set = (o) => { fbSet(o); emph(); };

  // Emphasise, in the expression block, the symbols that the current step is about.
  const LEG = [[1, 5, 6], [2], [3], [3, 4], [4, 1], [1, 4], [0]], KEYS = [['O', 'g', 'a'], ['O'], ['N'], ['N', 'E'], ['E', 'O'], ['O', 'E'], ['G2']];
  function emph() {
    const blk = body.querySelector('.d3-symbols'); if (!blk) return;
    blk.querySelectorAll('.o1-now').forEach((n) => n.classList.remove('o1-now'));
    const lis = blk.querySelectorAll('.d3-sym-legend > li');
    (LEG[step - 1] || []).forEach((j) => lis[j] && lis[j].classList.add('o1-now'));
    const keys = KEYS[step - 1] || [];
    blk.querySelectorAll('.d3-sym-eq [data-sym]').forEach((n) => { if (n.closest('.d3-sym-steps')) return; if (keys.includes(n.getAttribute('data-sym'))) n.classList.add('o1-now'); });
    const st = blk.querySelectorAll('.d3-sym-steps ol > li'); if (st[step - 1]) st[step - 1].classList.add('o1-now');
  }

  const stp = K.stepper(pane, STEPS);
  pane.append(caption('Solid bars are counts. The dashed cut and the dashed outlines are what the counts would be if every letter divided between events and background the way all windows do. Orange is the gap. At real offset −2 the gaps look modest on the picture, but over so many windows they add up to a G² in the thousands. At +1 there are no gaps at all, because the background was matched on that position: for every letter, background has exactly three times the event count.'));
  emph();
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  build(body, ctx);
}
