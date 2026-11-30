// The map under the page title: Fig. 1h of the technical report, redrawn as live SVG.
// Data: every pair with adjusted p <= 0.05 in the PCAWG validation scans, as [offset 1, offset 2, G²].
// Sources (same files as python/paper_figs/fig1_method.py, panel h):
//   SBS2: benchmarks/results/paper_assets/sbs2_val_excl.order2.tsv (46,113 mutated windows, 138,339 controls,
//         378 pairs tested, 1,000 shuffles, 0.56 s; sbs2_val_excl.summary.json)
//   SBS5: benchmarks/results/p5_pcawg/validation/SBS5_C.order2.tsv
const DATA = {
  sbs2: [[-6, 3, 37.5], [-6, 4, 37.5], [-5, -3, 35.9], [-5, -2, 53.7], [-5, 2, 166.1], [-5, 3, 116.1], [-4, -2, 62.0], [-4, 2, 833.7], [-4, 3, 73.6], [-4, 4, 34.2], [-3, -2, 152.3], [-3, 2, 123.0], [-2, 2, 42.6], [-2, 3, 64.4], [2, 3, 199.9], [3, 4, 154.9], [3, 5, 48.0], [4, 5, 62.2]],
  sbs5: [[-6, -5, 33.1], [-4, -2, 43.3], [-3, -2, 69.7], [-3, 3, 33.7], [2, 3, 52.7], [4, 7, 36.6]],
};

const off = (o) => (o > 0 ? '+' + o : '−' + Math.abs(o));
const isStem = (a, b) => a + b === -2 && a <= -4 && b >= 2;

export function mount(host, kit) {
  const { el, svg: S } = kit;
  const W = 1000, H = 330, Y = 232, X = (o) => 500 + o * 30;
  const root = S('svg', { viewBox: `0 0 ${W} ${H}`, class: 'hero-fig-svg', role: 'img',
    'aria-label': 'Arc map of position pairs linked around APOBEC mutations, with a clock-like baseline below' });
  const readout = el('p', { class: 'hero-fig-readout', 'aria-live': 'polite' }, 'Hover or tap an arc to see the pair and its score.');
  const T = (x, y, s, attrs = {}) => S('text', { x, y, ...attrs }, s);

  const max = Math.max(...DATA.sbs2.map((p) => p[2]));
  const say = (label, a, b, g) => { readout.textContent = `${label}: positions ${off(a)} and ${off(b)}, G² = ${g.toFixed(1)}`; };
  const arc = (a, b, h, up, attrs, label, g) => {
    const p = S('path', { d: `M${X(a)} ${Y + (up ? -7 : 7)} A ${(X(b) - X(a)) / 2} ${h} 0 0 ${up ? 1 : 0} ${X(b)} ${Y + (up ? -7 : 7)}`,
      fill: 'none', 'stroke-linecap': 'round', tabindex: 0, class: 'hero-arc', ...attrs },
      S('title', {}, `${label} (${off(a)}, ${off(b)}): G² = ${g.toFixed(1)}`));
    const on = () => say(label, a, b, g);
    p.addEventListener('pointerenter', on); p.addEventListener('focus', on); p.addEventListener('click', on);
    return p;
  };

  // SBS2 above the ruler, weakest first so the strong arcs sit on top (same scaling as the paper panel)
  const hOf = (g) => 0.35 + 1.65 * (Math.log10(Math.max(g, 10)) - 1.3) / (Math.log10(max) - 1.3);
  for (const [a, b, g] of [...DATA.sbs2].sort((p, q) => p[2] - q[2])) {
    const stem = isStem(a, b);
    root.append(arc(a, b, hOf(g) * 100, true, { stroke: 'var(--accent)', 'stroke-width': (0.6 + 2.0 * Math.pow(g / max, 0.45)) * 1.7,
      opacity: stem ? 0.95 : 0.45 }, stem ? 'APOBEC, hairpin stem' : 'APOBEC', g));
  }
  // SBS5 below the ruler
  for (const [a, b, g] of DATA.sbs5) {
    root.append(arc(a, b, (0.22 + 0.45 * Math.min(g / 200, 1)) * 105, false, { stroke: 'var(--muted)', 'stroke-width': 2, opacity: 0.8 }, 'Clock-like baseline', g));
  }

  // Ruler
  root.append(S('line', { x1: X(-15.3), y1: Y, x2: X(15.3), y2: Y, stroke: 'var(--ink)', 'stroke-width': 1.2 }));
  for (let o = -15; o <= 15; o++) {
    if (o === 0) {
      root.append(S('rect', { x: X(0) - 10, y: Y - 10, width: 20, height: 20, rx: 3, fill: 'var(--ink)' }),
        T(X(0), Y + 5, 'C', { 'text-anchor': 'middle', 'font-size': 13, 'font-weight': 700, style: 'fill: var(--bg)' }));
    } else if (o === -1 || o === 1) {
      root.append(S('rect', { x: X(o) - 8, y: Y - 6, width: 16, height: 12, rx: 2, fill: 'var(--surface-2)', stroke: 'var(--muted)', 'stroke-width': 0.8 }));
    } else {
      root.append(S('line', { x1: X(o), y1: Y - 4, x2: X(o), y2: Y + 4, stroke: 'var(--ink)', 'stroke-width': 1 }));
    }
  }
  for (const o of [-15, -10, 10, 15]) root.append(T(X(o), Y + 24, off(o), { 'text-anchor': 'middle', 'font-size': 12, style: 'fill: var(--muted)' }));
  // −4 and +2 sit below the deepest baseline arc so that no arc crosses them
  for (const o of [-4, 2]) root.append(T(X(o), Y + 66, off(o), { 'text-anchor': 'middle', 'font-size': 13, 'font-weight': 700, style: 'fill: var(--accent)' }));

  // Labels
  const top = Y - 7 - hOf(max) * 100;
  root.append(
    S('line', { x1: X(-1) + 4, y1: top - 2, x2: X(6.1), y2: top + 2, stroke: 'var(--accent)', 'stroke-width': 1 }),
    T(X(6.3), top + 7, `(−4, +2)  G² = ${max.toFixed(1)}`, { 'font-size': 15, 'font-weight': 700, style: 'fill: var(--accent)' }),
    T(X(6.3), top + 27, 'two bases that pair to close a DNA hairpin', { 'font-size': 12.5, style: 'fill: var(--muted)' }),
    T(X(-15.3), 34, 'APOBEC mutations (SBS2)', { 'font-size': 15, 'font-weight': 700, style: 'fill: var(--accent)' }),
    T(X(-15.3), 53, `${DATA.sbs2.length} linked pairs of positions`, { 'font-size': 12.5, style: 'fill: var(--muted)' }),
    T(X(-15.3), H - 30, 'Clock-like baseline (SBS5)', { 'font-size': 13, 'font-weight': 700, style: 'fill: var(--muted)' }),
    T(X(-15.3), H - 12, `${DATA.sbs5.length} linked pairs, all weak`, { 'font-size': 12.5, style: 'fill: var(--muted)' }),
    T(X(15.3), H - 12, 'position relative to the mutated C; grey boxes at −1 and +1 are matched, not scanned', { 'text-anchor': 'end', 'font-size': 11.5, style: 'fill: var(--muted)' }));

  host.append(el('div', { class: 'hero-fig-scroll' }, root), readout);
}
