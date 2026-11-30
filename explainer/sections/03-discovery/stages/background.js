// Section 03-discovery, stage "background". See ../DEV.md for the contract.
import { E, K, R, SRC_STEER, badges, box, caption, clamp, drawBase, ease, lerp, range, row, source, tilesG, txt } from '../core.js';

// Symbol layer: SYM = ctx.sym, set in mount().
let SYM = null;
const say = (...parts) => { const s = document.createElement('span'); s.append(...parts); return s; };

// ---------- exhibit 2: background ----------
function ex2A(pane, toy) {
  const TW = 8, X0 = 36, SY = 46, ST = 20;
  let e = 0, state = 0, done = 0, counted = false, anim = null, view, cands, chosen;
  const svg = box(720, 270, 'One event window and three look-alike background windows'), counter = E('p', { class: 'd3-readout' });
  function setup() {
    const a = toy.anchors[e], fill = K.rng(307 + e);
    view = range(81).map((p) => { const gi = a - 40 + p; return gi >= 0 && gi < 400 ? toy.strip[gi] : drawBase(fill); });
    const trip = view.slice(39, 42).join('');
    const find = () => range(81).filter((p) => p >= 6 && p <= 74 && Math.abs(p - 40) >= 7 && view.slice(p - 1, p + 2).join('') === trip);
    cands = find();
    if (cands.length < 3) { [9, 28, 59, 73].forEach((p) => [-1, 0, 1].forEach((d) => { view[p + d] = trip[d + 1]; })); cands = find(); }
    chosen = K.rng(306 + e).shuffle(cands).slice(0, 3).sort((x, y) => x - y);
  }
  function draw(t = 1) {
    svg.replaceChildren();
    svg.append(txt(X0, 16, `Event ${e + 1} of 6 and the 80 letters around it (toy data)`, { cls: 'd3-mut' }));
    view.forEach((b, p) => svg.append(R(X0 + p * TW, SY, TW - 0.6, 18, { fill: K.baseColor(b), opacity: state === 2 && Math.abs(p - 40) > 6 && !chosen.some((c) => Math.abs(p - c) <= 6) ? 0.35 : 1 })));
    svg.append(R(X0 + 39 * TW - 1, SY - 2, 3 * TW + 1, 22, { fill: 'none', stroke: 'var(--accent)', 'stroke-width': 2.5 }));
    if (state >= 1) {
      cands.forEach((p) => svg.append(R(X0 + (p - 1) * TW - 1, SY - 2, 3 * TW + 1, 22, { fill: 'none', stroke: 'var(--muted)', 'stroke-width': 2, opacity: state === 2 && !chosen.includes(p) ? 0.35 : 1 })));
      svg.append(txt(X0, SY + 40, `${cands.length} candidates in this stretch have the same three central letters (${view.slice(39, 42).join('')})`));
    }
    svg.append(txt(60, 128, 'event', { fw: 600 }), txt(400, 128, 'background', { fw: 600 }));
    svg.append(tilesG(view.slice(34, 47), ST, 18, { letters: true, attrs: { transform: 'translate(60,136)' } }), R(60 + 6 * ST - 1, 135, 3 * ST, 20, { fill: 'none', stroke: 'var(--accent)', 'stroke-width': 1.5, transform: `translate(${-ST},0)` }));
    if (state === 2) chosen.forEach((p, k) => {
      const k2 = ease(clamp((t * 900 - k * 120) / 600, 0, 1));
      const x = lerp(X0 + (p - 6) * TW, 400, k2), y = lerp(SY, 136 + k * 24, k2), sx = lerp(TW / ST, 1, k2);
      svg.append(tilesG(view.slice(p - 6, p + 7), ST, 18, { letters: t >= 1, attrs: { transform: `translate(${x},${y}) scale(${sx},1)` } }));
    });
    // tags: the group label g at the end of each row, the matched offsets −1 and +1 over the event's centre, and N0 = 3 × N1
    SYM.tag(svg, 60 + 13 * ST + 6, 150, 'g', { after: ' = 1' });
    [[5, '−1'], [6, '0'], [7, '+1']].forEach(([c, s]) => SYM.tag(svg, 60 + c * ST + ST / 2, 131, c === 6 ? [s] : [{ k: 'i', t: s }], { anchor: 'middle', fs: 10 }));
    if (state === 2 && t >= 1) {
      chosen.forEach((p, k) => SYM.tag(svg, 400 + 13 * ST + 6, 136 + k * 24 + 14, 'g', { after: ' = 0' }));
      SYM.tag(svg, 400, 228, [{ k: 'N', sub: [{ t: '0', k: 'g' }] }, ' = 3 × ', { k: 'N', sub: [{ t: '1', k: 'g' }] }]);
    }
    const num = (v) => SYM.mark(E('span', {}, String(v)), 'N');
    counter.replaceChildren('events ', num(done), ' · background ', num(3 * done));
  }
  const run = (fn) => { if (anim) anim.cancel(); fn(); };
  pane.append(badges(K.toyBadge()), row(
    K.button('Find sites with the same three letters', () => run(() => { if (state < 1) state = 1; draw(); })),
    K.button('Pick three', () => run(() => { state = 2; if (!counted) { done++; counted = true; } anim = K.animate(1000, draw); })),
    K.button('Next event', () => run(() => { e = (e + 1) % 6; state = 0; counted = false; setup(); draw(); })),
    K.button('Reset', () => run(() => { e = 0; state = 0; done = 0; counted = false; setup(); draw(); }))), svg, counter,
  caption('One mutated site and three unmutated look-alikes from the same neighbourhood (toy data). Notice that the three central columns are identical in all four windows by construction. In the real runs: 98,283 event windows and 294,849 background windows, exactly three each.'),
  source(SRC_STEER + 'SBS2.summary.json, keys n_fg, n_bg'));
  setup(); draw();
}

/** Called once, the first time this stage is opened. body = the stage body (prose already injected); ctx = { kit, core, sym, root, toy, scen }. */
export function mount(body, ctx) {
  SYM = ctx.sym;
  ex2A(body.querySelector('.d3-mount'), ctx.toy);

  const m = SYM.m, g = (v) => m.inline(m.i('g', 'g'), m.o('='), m.n(v, 'g'));
  const N = (v) => m.sym('N', { sub: [{ t: v, k: 'g' }] });
  SYM.formula(body.querySelector('.d3-symbols'), {
    lead: say('Every window now carries a group label ', m.inline(m.i('g', 'g')), ': ', g('1'), ' for an event window, ', g('0'),
      ' for a background window. The windows in each group are counted separately, so each group has its own total.'),
    math: m.math(N('0'), m.o('='), m.n('3'), m.o('×'), N('1')),
    source: 'Methods, "Two-sample discrete interaction testing via IPF and Amari KL" (foreground g = 1 versus control g = 0), and "Somatic cancer cohorts": three non-mutated control sites per mutation, from the same chromosome and the same three-letter context',
    legend: [
      { key: 'g', where: 'the label at the end of each row: the event window is g = 1, its three look-alikes are g = 0.' },
      { key: 'N', sub: ['g'], means: 'the number of windows in group g: N with 1 underneath counts event windows, N with 0 underneath counts background windows', where: 'the counter under the picture, and the relation under the look-alikes.' },
      { key: 'i', means: 'an offset (step 1). The look-alikes have the same letters as the event at offsets −1 and +1, and at the anchor', where: '−1 and +1 above the outlined centre of the event window.' },
    ],
    expanded: [
      { note: 'In the real run for the SBS2 mutations (the numbers quoted under the picture):',
        math: [m.math(N('1'), m.o('='), m.n('98,283')), m.math(N('0'), m.o('='), m.n('294,849'), m.o('='), m.n('3'), m.o('×'), m.n('98,283'))] },
      { note: say('Because the letters at −1 and +1 are copied, those two offsets cannot differ between the groups. The paper leaves them out of the single-position tests:'),
        math: m.math(m.i('i', 'i'), m.o('∉'), m.set(m.n('−1'), m.o(','), m.n('+1'))) },
      { note: 'To keep the picture small, the toy trays from step 4 on hold 48 windows on each side, not 48 and 144:',
        math: m.math(N('1'), m.o('='), N('0'), m.o('='), m.n('48'), m.space(1), m.text('(toy)')) },
    ],
  });
}
