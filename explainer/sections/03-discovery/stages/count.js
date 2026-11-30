// Section 03-discovery, stage "count". See ../DEV.md for the contract.
import { B4, E, K, OFF12, R, S, badges, box, caption, cell, ease, lerp, line, offLab, range, row, seg, small, txt } from '../core.js';

// ---------- exhibit 4: count ----------
const SHAPES4 = [[-1], [-4, 2], [-4, -3, 2]];
const SHAPE_LABELS = ['(−1)', '(−4, +2)', '(−4, −3, +2)'];
const cellOf = (w, shape) => shape.reduce((acc, o) => acc * 4 + B4.indexOf(w[OFF12.indexOf(o)]), 0);
function trayGeom(order) {
  if (order === 1) return { xy: (c) => [24 + c * 82, 84], cw: 78, ch: 290, tok: [10, 10], per: 7, top: 16 };
  if (order === 2) return { xy: (c) => [64 + (c & 3) * 72, 96 + (c >> 2) * 66], cw: 70, ch: 62, tok: [16, 8], per: 4, top: 14 };
  return { xy: (c) => [14 + ((c >> 2) & 3) * 88 + (c & 3) * 20, 112 + (c >> 4) * 18], cw: 19, ch: 17, tok: [3, 3], per: 5, top: 2 };
}
function token(w, shape, x, y, ev, dot) {
  const g = S('g', { transform: `translate(${x},${y})` }), stroke = ev ? 'var(--accent)' : 'var(--muted)';
  if (dot) { g.append(S('circle', { cx: 1.5, cy: 1.5, r: 1.5, fill: stroke })); return g; }
  const tw = shape.length === 1 ? 10 : 6 * shape.length, th = shape.length === 1 ? 10 : 8;
  shape.forEach((o, k) => g.append(R((k * tw) / shape.length, 0, tw / shape.length, th, { fill: K.baseColor(w[OFF12.indexOf(o)]) })));
  g.append(R(0, 0, tw, th, { fill: 'none', stroke, 'stroke-width': 1.2 }));
  return g;
}
function slotXY(geom, c, k) { const [x, y] = geom.xy(c); return [x + 2 + (k % geom.per) * (geom.tok[0] + 1.5), y + geom.top + Math.floor(k / geom.per) * (geom.tok[1] + 1.5)]; }
// Symbol layer (worked example for DEV.md). SY = ctx.sym, set in mount(). Letter keys by position in the shape, and their offsets.
let SY = null;
const LETTER = ['a', 'b', 'c'], OFFSET = ['i', 'j', 'k'];
// "−4 is A" with the offset linked to i/j/k and the letter linked to a/b/c (tspans keep the label's own colour).
function posLabel(x, y, pos, o, b, attrs) {
  const t = txt(x, y, '', attrs);
  t.textContent = '';
  t.append(SY.mark(S('tspan', {}, offLab(o)), OFFSET[pos]), ' is ', SY.mark(S('tspan', {}, b), LETTER[pos]));
  return t;
}
function drawTray(svg, wins, n, ev, shape, qStart) {
  const geom = trayGeom(shape.length), L = shape.length, cnt = new Array(4 ** L).fill(0);
  svg.replaceChildren();
  svg.append(SY.mark(txt(10, 14, `${ev ? 'event' : 'background'} windows waiting: ${48 - n}`, { fw: 600, color: ev ? 'var(--accent)' : null }), 'g'));
  for (let q = 0; q < 16 && qStart + q < 48; q++) svg.append(token(wins[qStart + q], shape, 10 + q * 21, 24, ev, false));
  range(4 ** L).forEach((c) => { const [x, y] = geom.xy(c); svg.append(R(x, y, geom.cw, geom.ch, { fill: 'var(--surface)', stroke: 'var(--line)' })); });
  for (let k = 0; k < n; k++) { const c = cellOf(wins[k], shape), [x, y] = slotXY(geom, c, cnt[c]); cnt[c]++; svg.append(token(wins[k], shape, x, y, ev, L === 3)); }
  range(4 ** L).forEach((c) => { const [x, y] = geom.xy(c); if (L < 3) svg.append(SY.mark(txt(x + geom.cw - 3, y + 11, cnt[c], { anchor: 'end', fs: 10, fw: 600 }), 'O')); else svg.append(SY.mark(R(x, y, geom.cw, geom.ch, { fill: 'transparent' }, S('title', {}, `${cnt[c]} windows`)), 'O')); });
  if (L === 1) B4.forEach((b, c) => svg.append(posLabel(geom.xy(c)[0] + geom.cw / 2, 78, 0, -1, b, { anchor: 'middle', fs: 10, color: K.baseColor(b), fw: 700 })));
  if (L === 2) B4.forEach((b, k) => { svg.append(posLabel(60, 96 + k * 66 + 34, 0, -4, b, { anchor: 'end', fs: 9, color: K.baseColor(b), fw: 700 }), posLabel(64 + k * 72 + 35, 90, 1, 2, b, { anchor: 'middle', fs: 9, color: K.baseColor(b), fw: 700 })); });
  if (L === 3) { B4.forEach((b, k) => svg.append(posLabel(14 + k * 88 + 40, 104, 1, -3, b, { anchor: 'middle', fs: 9, color: K.baseColor(b), fw: 700 }))); svg.append(txt(14, 200, 'inside each small tray: rows = −4, columns = +2', { fs: 9, cls: 'd3-mut' })); }
  // tags: which side (g), what the numbers are (O with one index per position), and which letter sits where
  const gv = { t: ev ? '1' : '0', k: 'g' }, sub = [gv, ...LETTER.slice(0, L)];
  SY.tag(svg, 350, 14, 'g', { after: ev ? ' = 1' : ' = 0', anchor: 'end' });
  SY.tag(svg, 350, L === 3 ? 70 : 60, [{ k: 'O', sub }, L === 3 ? ' = windows in one small cell' : ' = the number in a cell'], { anchor: 'end', fs: 14 });
  const yKey = L === 3 ? 222 : 380;
  shape.forEach((o, p) => SY.tag(svg, L === 3 ? 14 : 64, yKey + p * 15, [{ k: LETTER[p] }, ' = letter at ', { k: OFFSET[p] }, ` = ${offLab(o)}` + (L === 2 ? (p ? ' (columns)' : ' (rows)') : L === 3 ? [' (rows)', ' (tray groups)', ' (columns)'][p] : '')], { fs: 11 }));
  return cnt;
}
function ex4A(pane, toy) {
  let si = 1, n = 0, busy = false, anim = null;
  const sv = [box(360, 402, 'Event windows sorted into cells'), box(360, 402, 'Background windows sorted into cells')];
  const reveal = E('p', { class: 'd3-reveal', style: { display: 'none' } }, 'Planted in this toy: a letter at −4 tends to be answered by its partner (A with T, C with G) at +2, in events only. Look at the cells on the rising diagonal of the two trays. T is also common at −1 in events.');
  const sides = [[sv[0], toy.ev, true], [sv[1], toy.bg, false]];
  function draw(m = n, q = m) { sides.forEach(([s, w, ev]) => drawTray(s, w, m, ev, SHAPES4[si], q)); reveal.style.display = m >= 48 ? '' : 'none'; }
  function stop() { if (anim) anim.cancel(); anim = null; busy = false; }
  function dropOne() {
    if (busy || n >= 48) return; busy = true;
    const shape = SHAPES4[si], geom = trayGeom(shape.length);
    draw(n, n + 1);
    const flies = sides.map(([s, w, ev]) => {
      const c = cellOf(w[n], shape), k = w.slice(0, n).filter((x) => cellOf(x, shape) === c).length, [tx, ty] = slotXY(geom, c, k);
      const t = token(w[n], shape, 10, 24, ev, false); s.append(t); return { t, tx, ty };
    });
    anim = K.animate(350, (t) => { const e = ease(t); flies.forEach((f) => f.t.setAttribute('transform', `translate(${lerp(10, f.tx, e)},${lerp(24, f.ty, e)})`)); }, () => { n++; busy = false; anim = null; draw(); });
  }
  function dropAll() { stop(); const n0 = n; if (n0 >= 48) return; anim = K.animate((48 - n0) * 20, (t) => draw(n0 + Math.round(t * (48 - n0))), () => { n = 48; anim = null; draw(); }); }
  pane.append(badges(K.toyBadge()), seg(SHAPE_LABELS, (i) => { stop(); si = i; draw(); }, 1).el,
    row(K.button('Drop one', dropOne), K.button('Drop all', dropAll), K.button('Reset', () => { stop(); n = 0; draw(); })),
    E('div', { class: 'd3-flex' }, cell(sv[0]), cell(sv[1])), reveal,
    caption('Each window is dropped into the cell named by the letters it shows through the stencil (toy data, 48 windows a side). The two trays are the whole input to the test for this shape. With real data the trays hold tens of thousands of windows, but there are still only 16 cells.'));
  draw();
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SY = ctx.sym;
  ex4A(body.querySelector('.d3-mount'), ctx.toy);

  // The expression block. Live numbers come from the same toy windows the trays use.
  const m = SY.m, toy = ctx.toy, pair = [-4, 2];
  // the final tables for the pair (−4, +2): tab[4 * a + b], a = letter at −4 (row), b = letter at +2 (column)
  const table = (wins) => { const t = new Array(16).fill(0); wins.forEach((w) => { t[cellOf(w, pair)]++; }); return t; };
  const tE = table(toy.ev), tB = table(toy.bg), C = 1, G = 2;
  const rowC = [0, 1, 2, 3].map((b) => tE[4 * C + b]), colG = [0, 1, 2, 3].map((a) => tE[4 * a + G]);
  const total = (xs) => String(xs.reduce((s, x) => s + x, 0));
  const O = (g, a, b) => m.sym('O', { sub: [g, a, b] });
  const one = { t: '1', k: 'g' }, lC = { t: 'C', k: 'a' }, lG = { t: 'G', k: 'b' }, dot = '·';
  const words = (s) => m.text(s), sp = () => m.space(0.35);
  const plus = (xs) => xs.flatMap((x, n) => (n ? [m.o('+'), m.n(String(x))] : [m.n(String(x))]));
  const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
  SY.formula(body.querySelector('.d3-symbols'), {
    lead: say('The paper calls the number in one cell ', m.inline(m.sym('O')), ', with three small labels: the group ', m.inline(m.i('g', 'g')),
      ' (which tray), then the letters ', m.inline(m.i('a', 'a')), ' and ', m.inline(m.i('b', 'b')), ' seen at the two offsets of the shape (which cell).'),
    math: [
      m.math(O('g', 'a', 'b'), m.o('='), words('number of windows in group'), sp(), m.i('g', 'g'), sp(), words('with letter'), sp(), m.i('a', 'a'),
        sp(), words('at offset'), sp(), m.i('i', 'i'), sp(), words('and letter'), sp(), m.i('b', 'b'), sp(), words('at offset'), sp(), m.i('j', 'j')),
      m.math(m.i('g', 'g'), m.o('∈'), m.set(m.n('0', 'g'), m.o(','), m.n('1', 'g')), m.space(1.2), m.i('a', 'a'), m.o(','), m.i('b', 'b'), m.o('∈'),
        m.set(words('A'), m.o(','), words('C'), m.o(','), words('G'), m.o(','), words('T'))),
    ],
    source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL", where O with subscripts g, a, b is the observed count, and O with a dot (for example O with g, a, ·) is a total (the paper codes the letters A, C, G, T as 0, 1, 2, 3)',
    legend: [
      { key: 'O', sub: ['g', 'a', 'b'], where: 'the number in the corner of each cell.' },
      { key: 'g', where: 'which tray: left (events, g = 1) or right (background, g = 0).' },
      { key: 'a', where: 'the row of a cell, when the shape (−4, +2) is chosen.' },
      { key: 'i', where: 'the −4 in the row labels ("−4 is A").' },
      { key: 'b', where: 'the column of a cell.' },
      { key: 'j', where: 'the +2 in the column labels ("+2 is A").' },
      { key: 'N', sub: ['g'], means: 'the number of windows in group g', where: 'the 48 windows waiting in each queue before any are dropped. Each one ends up in exactly one cell.' },
    ],
    expanded: [
      { note: 'One cell, once all 48 windows have been dropped (shape −4, +2). C at −4 with G at +2 is a partner pair, planted in the events:',
        math: m.math(O(one, lC, lG), m.o('='), m.n(String(tE[4 * C + G])), m.space(1.5), O({ t: '0', k: 'g' }, lC, lG), m.o('='), m.n(String(tB[4 * C + G]))) },
      { note: 'Totals. A dot in place of a label means "add up over all four letters there". The next steps use these totals. Along one row (here: event windows with C at −4):',
        math: [m.math(m.sym('O', { sub: ['g', 'a', dot] }), m.o('='), m.sum(m.i('b', 'b')), O('g', 'a', 'b')),
          m.math(m.sym('O', { sub: [one, lC, dot] }), m.o('='), ...plus(rowC), m.o('='), m.n(total(rowC)))] },
      { note: 'Down one column (here: event windows with G at +2):',
        math: [m.math(m.sym('O', { sub: ['g', dot, 'b'] }), m.o('='), m.sum(m.i('a', 'a')), O('g', 'a', 'b')),
          m.math(m.sym('O', { sub: [one, dot, lG] }), m.o('='), ...plus(colG), m.o('='), m.n(total(colG)))] },
      { note: 'Over the whole tray: all 16 cells together give back every window in the group.',
        math: m.math(m.sym('N', { sub: ['g'] }), m.o('='), m.sum(m.i('a', 'a')), m.sum(m.i('b', 'b')), O('g', 'a', 'b'), m.o('='), m.n('48')) },
      { note: 'With one position the cells are O with two labels (2 × 4 = 8 cells). With three positions there is a third letter c at a third offset k, and O gets four labels (2 × 64 = 128 cells):',
        math: m.math(m.sym('O', { sub: ['g', 'a'] }), m.space(1.5), m.sym('O', { sub: ['g', 'a', 'b', 'c'] })) },
    ],
  });
}
