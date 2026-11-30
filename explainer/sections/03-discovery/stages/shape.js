// Section 03-discovery, stage "shape". See ../DEV.md for the contract.
import { E, K, R, S, badges, box, caption, fI, full, line, offLab, range, row, seg, tilesG, txt } from '../core.js';

// Symbol layer: SYM = ctx.sym, set in mount(). The offsets of a shape, smallest first, are i, j, k (L is plain, not a registry symbol).
let SYM = null;
const OFFSET = ['i', 'j', 'k'];
const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };

// ---------- exhibit 3: shape ----------
function shapeText(offs) {
  const s = offs.slice().sort((a, b) => a - b), k = s.length;
  if (!k) return 'Click offsets on the ruler to open holes in the stencil (up to three).';
  const skip = s[k - 1] - s[0] - 1 - (k - 2);
  return `Shape (${s.map(offLab).join(', ')}) · order ${k}` + (k >= 2 ? ` · ${skip} letter${skip === 1 ? '' : 's'} skipped between them` : '');
}
function shapeCounts(W, order) {
  const P = 2 * W, c = [P, (P * (P - 1)) / 2, (P * (P - 1) * (P - 2)) / 6];
  return E('p', { class: 'd3-readout' }, ...[0, 1, 2].map((k) => { const t = `order ${k + 1}: ${fI(c[k])}`; return [k ? ' · ' : `Window ±${W}. Shapes of `, k + 1 === order ? E('strong', {}, t) : t]; }),
    E('br'), `of the ${fI(c[1])} pairs, ${P - 1} are neighbours`);
}
function ex3A(pane, toy, onDraw) {
  const TW = 34, X0 = (620 - 13 * TW) / 2, RY = 20, SY = 66;
  let chosen = [-4, 2], win = 6;
  const svg = box(620, 316, 'A stencil over the stack of windows'), info = E('p', { class: 'd3-readout' }), cnt = E('div');
  function toggle(o) { const i = chosen.indexOf(o); if (i >= 0) chosen.splice(i, 1); else { if (chosen.length >= 3) chosen.shift(); chosen.push(o); } draw(); }
  function draw() {
    svg.replaceChildren();
    range(13).forEach((j) => {
      const o = j - 6, x = X0 + j * TW, on = chosen.includes(o);
      const g = S('g', o === 0 ? {} : { class: 'd3-hot', role: 'button', tabindex: 0, 'aria-label': 'offset ' + offLab(o) });
      g.append(R(x + 1, RY, TW - 2, 28, { rx: 4, fill: on ? 'var(--accent)' : 'var(--surface)', stroke: o === 0 ? 'var(--ink)' : 'var(--line)' }), txt(x + TW / 2, RY + 18, offLab(o), { anchor: 'middle', fw: o === 0 ? 700 : null, color: on ? 'var(--bg)' : null }));
      if (o !== 0) { g.addEventListener('click', () => toggle(o)); g.addEventListener('keydown', (ev) => { if (ev.key === 'Enter' || ev.key === ' ') { ev.preventDefault(); toggle(o); } }); }
      svg.append(g);
    });
    toy.ev.forEach((w, k) => svg.append(tilesG(full(w), TW, 4.2, { attrs: { transform: `translate(${X0},${SY + k * 5})` } })));
    range(13).forEach((j) => { if (!chosen.includes(j - 6)) svg.append(R(X0 + j * TW, SY - 3, TW, 246, { fill: 'var(--surface)', opacity: 0.9 })); });
    chosen.forEach((o) => svg.append(R(X0 + (o + 6) * TW, SY - 3, TW - 1, 246, { fill: 'none', stroke: 'var(--accent)', 'stroke-width': 2 })));
    // tags: i, j, k over the open holes, smallest offset first; the ruler numbers of the open holes are marked too
    const sorted = chosen.slice().sort((a, b) => a - b);
    sorted.forEach((o, p) => {
      SYM.tag(svg, X0 + (o + 6) * TW + TW / 2, RY - 6, OFFSET[p], { anchor: 'middle', fs: 14 });
      const lab = svg.querySelector(`[aria-label="offset ${offLab(o)}"] text`); if (lab) SYM.mark(lab, OFFSET[p]);
    });
    info.textContent = shapeText(chosen);
    cnt.replaceChildren(shapeCounts(win, chosen.length));
    if (onDraw) onDraw(sorted, win);
  }
  const presets = [['one position (−1)', [-1]], ['neighbours (−2, −1)', [-2, -1]], ['gapped pair (−4, +2)', [-4, 2]], ['triple (−4, −3, +2)', [-4, -3, 2]]];
  pane.append(badges(K.toyBadge()), row(...presets.map(([l, s]) => K.button(l, () => { chosen = s.slice(); draw(); }))),
    seg(['window ±6', 'window ±15'], (i) => { win = i ? 15 : 6; draw(); }).el, svg, info, cnt,
    caption('A shape is a stencil laid over the stack: only the chosen columns show through (toy data). Notice how few of the possible pairs are neighbours. A method that reads only a short unbroken run of letters around the event cannot look through most of these stencils.'));
  draw();
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SYM = ctx.sym;
  const m = SYM.m, L = () => m.i('L');
  const tuple = (xs) => m.paren(...xs.flatMap((x, n) => (n ? [m.o(','), x] : [x])));
  const names = (k) => OFFSET.slice(0, k).map((o) => m.i(o, o));
  const Lm = (d) => m.row(m.i('L'), m.paren(m.i('L'), m.o('−'), m.n(String(d))));
  function build(sorted, win) {
    const n = 2 * win, c = [n, (n * (n - 1)) / 2, (n * (n - 1) * (n - 2)) / 6], k = sorted.length;
    const math = [m.math(tuple(names(1)), m.space(1.2), tuple(names(2)), m.space(1.2), tuple(names(3)))];
    if (k) math.push(m.math(tuple(names(k)), m.o('='), tuple(sorted.map((o, p) => m.n(offLab(o), OFFSET[p])))));
    math.push(m.math(m.text('pairs:'), m.space(0.5), m.frac(Lm(1), m.n('2')), m.o('='), m.n(fI(c[1]))),
      m.math(m.text('triples:'), m.space(0.5), m.frac(m.row(Lm(1), m.paren(m.i('L'), m.o('−'), m.n('2'))), m.n('6')), m.o('='), m.n(fI(c[2]))));
    return {
      lead: say('A shape is written as the list of its offsets, smallest first (', m.inline(m.i('i', 'i'), m.o('<'), m.i('j', 'j'), m.o('<'), m.i('k', 'k')),
        '). Its order is how many offsets it has: 1, 2 or 3. A window with ', m.inline(L()), ' offsets (here ', m.inline(L(), m.o('='), m.n(String(n))),
        ') has ', m.inline(L()), ' shapes of order 1, and many more of order 2 and 3:'),
      math,
      source: 'Methods: offset pairs (i, j) and triples (i, j, k); "Two-sample discrete interaction testing via IPF and Amari KL": 378 tested pairs in standard ±15 bp scans',
      legend: [
        { key: 'i', where: 'the i above the leftmost open hole of the stencil, and its number on the ruler.' },
        { key: 'j', where: 'the j above the second open hole.' },
        { key: 'k', where: 'the k above the third open hole (shapes of order 3 only).' },
      ],
      expanded: [
        { note: say('Pairs: the first offset can be any of the ', m.inline(L()), ', the second any of the other ', m.inline(m.row(L(), m.o('−'), m.n('1'))),
          '. That counts every pair twice, for example (−4, +2) and (+2, −4), so halve it:'),
          math: m.math(m.frac(m.row(m.n(String(n)), m.o('×'), m.n(String(n - 1))), m.n('2')), m.o('='), m.n(fI(c[1])), m.space(1), m.text('pairs')) },
        { note: 'Triples: each set of three offsets turns up in 3 × 2 × 1 = 6 different orders, so divide by 6:',
          math: m.math(m.frac(m.row(m.n(String(n)), m.o('×'), m.n(String(n - 1)), m.o('×'), m.n(String(n - 2))), m.n('6')), m.o('='), m.n(fI(c[2])), m.space(1), m.text('triples')) },
        { note: 'The paper\'s standard scans use ±15 letters (L = 30) and leave out the matched offsets −1 and +1 (step 2), so 28 offsets remain:',
          math: m.math(m.frac(m.row(m.n('28'), m.o('×'), m.n('27')), m.n('2')), m.o('='), m.n('378'), m.space(1), m.text('tested pairs')) },
      ],
    };
  }
  let f = null;
  const pending = { s: [-4, 2], w: 6 };
  f = SYM.formula(body.querySelector('.d3-symbols'), build(pending.s, pending.w));
  ex3A(body.querySelector('.d3-mount'), ctx.toy, (s, w) => f.set(build(s, w)));
}
