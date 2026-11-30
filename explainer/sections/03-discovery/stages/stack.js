// Section 03-discovery, stage "stack". See ../DEV.md for the contract.
import { B4, K, R, S, badges, box, caption, clamp, ease, full, lerp, offLab, range, row, tilesG, txt } from '../core.js';

// ---------- symbol layer ----------
// SYM = ctx.sym, set in mount(). L and w are not registry symbols: they are drawn as plain (uncoloured) italic maths.
let SYM = null;
const PLAIN = new Set(['L', 'w']);
/** A sentence mixing plain text and inline maths, for the expression block. */
const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };
/** sym.tag, with the string parts 'L' and 'w' shown as plain italic symbols (no colour, no linking). */
function ptag(svg, x, y, parts, opts) {
  const t = SYM.tag(svg, x, y, parts, opts);
  t.querySelectorAll('tspan.d3-symtag-plain').forEach((s) => { if (PLAIN.has(s.textContent)) { s.setAttribute('class', 'd3-symtag-glyph'); s.style.fill = 'var(--ink)'; } });
  return t;
}

// ---------- exhibit 1: stack ----------
function ex1A(pane, toy) {
  const W = 720, H = 400, TW = 22, X0 = (W - 13 * TW) / 2, SY = 110, PX = 700 / 400, SX = 10, STY = 34;
  let svg = null, all = false, anim = null;
  const counts = range(13).map((j) => { const c = [0, 0, 0, 0]; toy.ev.forEach((w) => { c[B4.indexOf(full(w)[j])]++; }); return c; });
  const addBtn = K.button('Add the other 42', () => { if (anim) anim.cancel(); all = true; addBtn.disabled = true; draw(3, 1); });
  function draw(st, t) {
    svg.replaceChildren();
    const strip = S('g', { opacity: st >= 3 ? 0.45 : 1 });
    toy.strip.forEach((b, i) => strip.append(R(SX + i * PX, STY, PX + 0.15, 26, { fill: K.baseColor(b) })));
    svg.append(txt(SX, 14, 'A stretch of genome, 400 letters, with six mutations (toy data)', { cls: 'd3-mut' }), strip);
    toy.anchors.forEach((a) => {
      const x = SX + a * PX + PX / 2;
      svg.append(S('path', { d: `M${x - 5},${STY - 11} L${x + 5},${STY - 11} L${x},${STY - 2} Z`, fill: 'var(--accent)' }));
      if (st >= 2) svg.append(R(SX + (a - 6) * PX - 1, STY - 1, 13 * PX + 2, 28, { fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1.5 }));
    });
    if (st < 3) return;
    const n = all || st >= 4 ? 48 : 6, rh = n === 48 ? 4.6 : 22, still = t >= 1;
    range(13).forEach((j) => { const h = txt(X0 + j * TW + TW / 2, SY - 10, offLab(j - 6), { anchor: 'middle', fs: 10, fw: j === 6 ? 700 : null, cls: j === 6 ? null : 'd3-mut' }); svg.append(j === 6 ? h : SYM.mark(h, 'i')); });
    svg.append(R(X0 + 6 * TW - 2, SY - 4, TW + 3, n * rh + 6, { fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1.5 }));
    const dim = st >= 4 ? (j) => j !== 5 : null;
    for (let k = 0; k < n; k++) {
      let x = X0, y = SY + k * rh, sx = 1, sy = 1;
      if (n === 6 && !still) {
        const e = ease(clamp((t * 1200 - k * 120) / 600, 0, 1));
        x = lerp(SX + (toy.anchors[k] - 6) * PX, X0, e); y = lerp(STY, SY + k * rh, e); sx = lerp(PX / TW, 1, e); sy = lerp(26 / (rh - 2), 1, e);
      }
      svg.append(tilesG(full(toy.ev[k]), TW, rh - (rh > 6 ? 2 : 0.6), { letters: n === 6 && still, dim, attrs: { transform: `translate(${x},${y}) scale(${sx},${sy})` } }));
      if (n === 6 && still) svg.append(R(X0 + 6 * TW, y, TW - 1, rh - 2, { fill: 'none', stroke: 'var(--ink)', 'stroke-width': 2 }));
    }
    if (st >= 4) {
      const by = SY + n * rh + 10;
      range(13).forEach((j) => {
        let yy = by;
        counts[j].forEach((c, b) => { const hh = (40 * c) / 48; svg.append(R(X0 + j * TW, yy, TW - 2, hh, { fill: K.baseColor(B4[b]), opacity: j === 5 ? 1 : 0.4 }, S('title', {}, `offset ${offLab(j - 6)}: ${B4[b]} in ${c} of 48`))); yy += hh; });
      });
      svg.append(txt(X0 + 5 * TW + TW / 2, by + 56, `column −1: T in ${counts[5][3]} of 48 windows`, { anchor: 'middle', fw: 600 }));
    }
    if (!still) return;
    // tags: the offsets i (column headers), the anchor, one window w of L letters, and the N windows (bracket on the right)
    const xr = X0 + 13 * TW, bot = SY + n * rh - (rh > 6 ? 2 : 0);
    ptag(svg, X0 - 8, SY - 10, [{ k: 'i' }, ' ='], { anchor: 'end' });
    ptag(svg, X0 + 6 * TW + TW / 2, SY - 26, ['anchor, offset 0: not one of the ', 'L'], { anchor: 'middle', fs: 11 });
    ptag(svg, xr + 16, SY + (rh > 6 ? rh / 2 + 3 : 5), ['← one window ', 'w', ': ', 'L', ' = 12 letters'], { fs: 11 });
    svg.append(S('path', { class: 'd3-symtag', d: `M${xr + 5},${SY} h4 V${bot} h-4`, style: { fill: 'none', stroke: 'var(--sym-N)', strokeWidth: 1.2 } }));
    ptag(svg, xr + 16, (SY + bot) / 2 + 10, [{ k: 'N' }, ` = ${n} windows`]);
  }
  function go(stg, st) {
    if (!svg) { svg = box(W, H + 10, 'Windows cut from a genome strip and stacked on the mutated letter'); stg.append(svg, row(addBtn)); }
    if (anim) anim.cancel();
    addBtn.disabled = st !== 3 || all;
    if (st === 3 && !all) anim = K.animate(1320, (t) => draw(3, t)); else draw(st, 1);
  }
  pane.append(badges(K.toyBadge()));
  K.stepper(pane, [
    { title: 'Six mutations in a stretch of DNA', text: 'Each mark is a mutated letter.', enter: (s) => go(s, 1) },
    { title: 'Cut a window around each', text: 'Six letters either side of each mutation are cut out: 13 letters per window.', enter: (s) => go(s, 2) },
    { title: 'Stack them on the mutated letter', text: 'The windows are stacked so that the mutated letter (here always C) sits in column 0.', enter: (s) => go(s, 3) },
    { title: 'Read down a column', text: 'The bars under the stack count the four letters in each column over all 48 windows.', enter: (s) => go(s, 4) },
  ]);
  pane.append(caption('Six windows, then forty-eight, lined up on the mutated letter (toy data). The bars underneath count the letters in each column. Notice that column −1 is mostly one colour: that is what a shared preference looks like once the windows are aligned.'));
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SYM = ctx.sym;
  ex1A(body.querySelector('.d3-mount'), ctx.toy);

  const m = SYM.m, top = full(ctx.toy.ev[0]);
  const w = (s) => m.sub(m.i('w'), s === 'i' ? m.i('i', 'i') : m.n(s, 'i'));
  const offs = (...xs) => xs.flatMap((x, k) => (k ? [m.o(','), x] : [x]));
  SYM.formula(body.querySelector('.d3-symbols'), {
    lead: say('Write one window as ', m.inline(m.i('w')), ': a row of ', m.inline(m.i('L')), ' letters, one for each offset ', m.inline(m.i('i', 'i')),
      ', with the anchor (the mutated letter itself) left out. ', m.inline(m.sym('N')), ' is the number of windows in the stack.'),
    math: [
      m.math(m.i('w'), m.o('='), m.paren(...offs(w('−6'), m.o('…'), w('−1'), w('+1'), m.o('…'), w('+6')))),
      m.math(m.i('i', 'i'), m.o('∈'), m.set(...offs(m.n('−6'), m.o('…'), m.n('−1'), m.n('+1'), m.o('…'), m.n('+6')))),
      m.math(m.i('L'), m.o('='), m.n('12'), m.space(1.5), m.sym('N'), m.o('='), m.n('48')),
    ],
    source: 'Methods, "Anchored sequence encoding and bit-parallel tabulation": N sequences of length L, typically L = 30 for ±15 bp windows with the mutated anchor base omitted. The letter w is only this page\'s shorthand',
    legend: [
      { key: 'i', means: 'an offset, that is, how far a column is from the anchor: −4 is four letters to the left, +2 two to the right. The anchor (offset 0) is not one of them. From step 3 on, i is the first offset of a shape', where: 'the numbers above the columns (and the small numbers under each w).' },
      { key: 'N', means: 'how many windows are stacked', where: 'the bracket on the right: 6 windows, then all 48.' },
    ],
    expanded: [
      { note: say('The letter of a window at offset ', m.inline(m.i('i', 'i')), ' is ', m.inline(w('i')), '. For the top window of the stack:'),
        math: m.math(w('−1'), m.o('='), m.text(top[5]), m.space(1.5), w('+1'), m.o('='), m.text(top[7])) },
      { note: say(m.inline(m.i('L')), ' counts the offsets, not the anchor. The toy windows reach 6 letters each side; the paper\'s windows reach 15:'),
        math: [m.math(m.i('L'), m.o('='), m.n('6'), m.o('+'), m.n('6'), m.o('='), m.n('12')),
          m.math(m.i('L'), m.o('='), m.n('15'), m.o('+'), m.n('15'), m.o('='), m.n('30'))] },
    ],
  });
}
