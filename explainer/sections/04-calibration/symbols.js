// Section 04-calibration: the symbol layer (see DEV.md, "Symbols").
// 1. tag(svg, x, y, key, opts) / mark(node, key)   put a symbol on the picture (both set data-sym)
// 2. formula(container, {title, lead, math, legend, expanded, source})   the expression block under the picture
// 3. scope(stageBody)   links them: hover / focus / tap any symbol to highlight every element with that data-sym in the stage
// Maths is native MathML, built only with the m.* helpers below. Colours live in section.css as --sym-<key>, both themes.
// This is a section-local copy of sections/03-discovery/symbols.js (same API), with its own registry, its own class prefix (c04-)
// and its highlight rules scoped to #sec-04-calibration. Additions over the discovery copy: the `psup` option ("(r)" superscript)
// on tag() and m.sym(), and m.ind / m.op / m.floor / m.abs.

const MML = 'http://www.w3.org/1998/Math/MathML';
const SVGNS = 'http://www.w3.org/2000/svg';

/**
 * The fixed registry. Notation follows the paper's Methods ("Stratified Westfall–Young max-T calibration and GPD tail";
 * "Two-sample discrete interaction testing via IPF and Amari KL"). Where the Methods name no symbol (the bar, min-P, null
 * runs), the choice is ours and DEV.md says so. glyph = plain text used in SVG tags and the legend.
 * Colour token: var(--sym-<key>) in section.css. G2, g and s use the same colours as section 03 so the two sections agree.
 */
export const REGISTRY = {
  G2: { glyph: 'G²', name: 'score (G²)', means: 'the score of one shape: how far its event and background counts differ beyond what the simpler pieces predict. The Methods write the general statistic as T; in these scans T is G².' },
  t: { glyph: 't', name: 'one shape', means: 'one shape (one test) in the scan: a position, a pair or a triple' },
  F: { glyph: '𝓕', name: 'all shapes tested', means: 'the family: every shape tested in the scan at one order, for example all 378 pairs' },
  n: { glyph: 'n', name: 'number of shapes', means: 'how many shapes the family holds (n = |𝓕|)' },
  g: { glyph: 'g', name: 'label', means: 'g = 1 for event windows (foreground), g = 0 for background windows (control). This is what a shuffle moves.' },
  s: { glyph: 's', name: 'stratum', means: 'a group of windows that share a known nuisance. Labels are only shuffled inside a stratum.' },
  R: { glyph: 'R', name: 'number of shuffles', means: 'how many times the labels are shuffled (the Methods give R = 1,000; the real SBS2 scan quoted here used 2,000)' },
  r: { glyph: 'r', name: 'one shuffle', means: 'which shuffle: r = 1, 2, …, R' },
  M: { glyph: 'M', name: 'largest score in a shuffle', means: 'the largest score over every shape in the family, in shuffle r' },
  q: { glyph: 'q', name: 'the bar', means: 'the threshold: only 1 shuffle in 20 has a largest score above it. A shape whose real score clears it is a hit.' },
  alpha: { glyph: 'α', name: 'error level', means: 'the accepted chance that a scan of pure noise reports any hit at all: 0.05, or 1 in 20' },
  padj: { glyph: 'p', name: 'adjusted p-value', means: 'the share of shuffles whose largest score reached the shape\'s real score, with the real labelling counted as one of the arrangements' },
  pshape: { glyph: 'p', name: 'per-shape p-value', means: 'a shape\'s real score judged against its own shuffled scores only: the share of them at or above it' },
  pmin: { glyph: 'p', name: 'smallest per-shape p in a shuffle', means: 'in shuffle r, the smallest per-shape p-value over every shape (the "min-P" version of the bar uses these)' },
  u: { glyph: 'u', name: 'start of the tail', means: 'the score above which the top of the pile is fitted by a curve' },
  Nu: { glyph: 'Nᵤ', name: 'scores in the tail', means: 'how many of the R largest scores lie above u (the paper fits the top 250)' },
  xi: { glyph: 'ξ', name: 'tail shape', means: 'whether the fitted tail bends. The paper allows ξ ≥ 0; in the scans shown ξ = 0, a straight line on the log scale.' },
  sigma: { glyph: 'σ', name: 'tail scale', means: 'how quickly the fitted tail thins out: a larger σ means a slower fall' },
  J: { glyph: 'J', name: 'number of null runs', means: 'how many complete runs of the pipeline were made on data with no signal' },
  K: { glyph: 'K', name: 'false alarms', means: 'how many of those null runs reported at least one hit' },
};
export const KEYS = Object.keys(REGISTRY);

// ---------- marking ----------
function keyed(node, key) {
  if (!key) return node;
  if (!REGISTRY[key]) console.warn('[04-calibration symbols] unknown symbol key', key);
  node.setAttribute('data-sym', key);
  node.classList.add('c04-sym');
  node.style.setProperty('--sc', `var(--sym-${key})`);
  return node;
}
/** Mark an existing SVG or HTML node as "this is <key>". Returns the node. */
export function mark(node, key) {
  keyed(node, key);
  if (node.namespaceURI === SVGNS) node.classList.add('c04-sym-svg');
  return node;
}

// ---------- tags on the picture ----------
// parts: a key string, or an array of parts. A part is plain text, or {k: key, sub: [...], sup: [...], t: 'text instead of glyph'}.
// Sub/sup items: a key string ('a'), plain text (',' or '1'), or {t: '1', k: 'g'} (text shown, linked to key).
function tspan(text, attrs = {}) {
  const t = document.createElementNS(SVGNS, 'tspan');
  for (const [k, v] of Object.entries(attrs)) if (v != null) t.setAttribute(k, String(v));
  t.textContent = text;
  return t;
}
function scriptItems(items) { return (Array.isArray(items) ? items : String(items).split(',')).map((x) => (typeof x === 'string' ? x.trim() : x)); }
/**
 * Draw a small coloured math label on an SVG picture and return the <text>. Tags hide when the reader unticks "Show symbols on the picture".
 * tag(svg, x, y, 'O', { sub: 'g,a,b' })                         O with subscript g, a, b (each linked to its own key)
 * tag(svg, x, y, 'g', { after: ' = 1', anchor: 'end' })         g = 1
 * tag(svg, x, y, ['count ', { k: 'O', sub: [{ t: '1', k: 'g' }, 'a', 'b'] }])   mixed text and symbols
 * tag(svg, x, y, 'M', { psup: 'r' })                          M^(r)   (psup = parenthesised superscript; also allowed on array parts)
 * opts: sub, sup, psup, before, after, anchor ('start'|'middle'|'end'), fs (font size, default 12), parent (append here instead of svg)
 */
export function tag(svg, x, y, parts, opts = {}) {
  const list = Array.isArray(parts) ? parts : [opts.before || null, { k: parts, sub: opts.sub, sup: opts.sup, psup: opts.psup }, opts.after || null].filter((p) => p != null && p !== '');
  const text = document.createElementNS(SVGNS, 'text');
  text.setAttribute('class', 'c04-symtag');
  text.setAttribute('x', x); text.setAttribute('y', y);
  // inline style, not the font-size attribute: section.css sets `.c04-svg text { font-size: 12px }`, which would beat an attribute
  text.style.fontSize = (opts.fs || 12) + 'px';
  if (opts.anchor) text.setAttribute('text-anchor', opts.anchor);
  let shift = 0; // current baseline offset in em
  const at = (want) => { const dy = want - shift; shift = want; return dy ? dy + 'em' : null; };
  for (const p of list) {
    if (typeof p === 'string') { text.append(tspan(p, { dy: at(0), class: 'c04-symtag-plain' })); continue; }
    const reg = REGISTRY[p.k] || { glyph: p.k };
    text.append(keyed(tspan(p.t || reg.glyph, { dy: at(0), class: 'c04-symtag-glyph' }), p.k));
    for (const [items, lift] of [[p.sub, 0.32], [p.sup, -0.45]]) {
      if (items == null || items === '') continue;
      scriptItems(items).forEach((it, n) => {
        if (n) text.append(tspan(',', { dy: at(lift), 'font-size': '0.8em' }));
        const isObj = typeof it === 'object', key = isObj ? it.k : REGISTRY[it] ? it : null, label = isObj ? it.t : key ? REGISTRY[key].glyph : it;
        const node = tspan(label, { dy: at(lift), 'font-size': '0.8em', class: key ? 'c04-symtag-glyph' : null });
        text.append(key ? keyed(node, key) : node);
      });
    }
    if (p.psup != null && p.psup !== '') { // "(r)" superscript, as in M^(r)
      text.append(tspan('(', { dy: at(-0.45), 'font-size': '0.8em' }));
      scriptItems(p.psup).forEach((it) => {
        const isObj = typeof it === 'object', key = isObj ? it.k : REGISTRY[it] ? it : null, label = isObj ? it.t : key ? REGISTRY[key].glyph : it;
        const node = tspan(label, { dy: at(-0.45), 'font-size': '0.8em', class: key ? 'c04-symtag-glyph' : null });
        text.append(key ? keyed(node, key) : node);
      });
      text.append(tspan(')', { dy: at(-0.45), 'font-size': '0.8em' }));
    }
  }
  if (shift) text.append(tspan('​', { dy: at(0) }));
  (opts.parent || svg).append(text);
  return text;
}

// ---------- MathML helpers ----------
function mnode(tag, kids = [], key = null, attrs = {}) {
  const n = document.createElementNS(MML, tag);
  for (const [k, v] of Object.entries(attrs)) if (v != null) n.setAttribute(k, String(v));
  for (const c of kids.flat(Infinity)) if (c != null && c !== false) n.append(toNode(c));
  return keyed(n, key);
}
const OPS = new Set(['=', '+', '−', '-', ',', '(', ')', '[', ']', '{', '}', '∈', '×', '·', '<', '>', '≤', '≥', ':', '|', '/', '…', '≈', '∣']);
function toNode(c) {
  if (c instanceof Node) return c;
  const s = String(c);
  if (/^[0-9.]+$/.test(s)) return mnode('mn', [document.createTextNode(s)]);
  if (OPS.has(s)) return mnode('mo', [document.createTextNode(s)]);
  return mnode('mi', [document.createTextNode(s)]);
}
const tx = (s) => document.createTextNode(String(s));
/**
 * Build MathML without writing markup. Every helper that takes `key` puts class c04-sym + data-sym on that element.
 * Plain strings given as children become <mn> (digits), <mo> (=, +, −, ',', ∈, ×, brackets…) or <mi> (anything else).
 * Put keys on leaves (m.i/m.n) rather than on wrappers, so highlighting one index does not dim its neighbours.
 */
export const m = {
  /** Displayed equation (display style). Rendered inline inside a centred, horizontally scrollable .c04-sym-eq box, so a long
   *  equation scrolls inside its box on a phone instead of widening the page (a display="block" box would be clipped on the left). */
  math: (...kids) => mnode('math', [mnode('mrow', kids)], null, { displaystyle: 'true' }),
  /** Inline maths inside a sentence. */
  inline: (...kids) => mnode('math', [mnode('mrow', kids)]),
  row: (...kids) => mnode('mrow', kids),
  i: (s, key) => mnode('mi', [tx(s)], key),
  /** Upright identifier such as ln or df. */
  up: (s, key) => mnode('mi', [tx(s)], key, { mathvariant: 'normal' }),
  n: (s, key) => mnode('mn', [tx(s)], key),
  o: (s, key) => mnode('mo', [tx(s)], key),
  text: (s, key) => mnode('mtext', [tx(s)], key),
  space: (em = 0.3) => mnode('mspace', [], null, { width: em + 'em' }),
  sub: (base, sub, key) => mnode('msub', [base, sub], key),
  sup: (base, sup, key) => mnode('msup', [base, sup], key),
  subsup: (base, sub, sup, key) => mnode('msubsup', [base, sub, sup], key),
  frac: (num, den, key) => mnode('mfrac', [num, den], key),
  /** Big sum with limits: m.sum(m.row('g', '∈', ...), null) or m.sum(m.row('a','=','0'), '3'). */
  sum: (under, over, key) => {
    const op = mnode('mo', [tx('∑')], key, { largeop: 'true', movablelimits: 'false' });
    if (under != null && over != null) return mnode('munderover', [op, under, over]);
    if (under != null) return mnode('munder', [op, under]);
    return op;
  },
  /** Round brackets around kids. */
  paren: (...kids) => mnode('mrow', [mnode('mo', [tx('(')]), ...kids, mnode('mo', [tx(')')])]),
  /** Set braces around kids. */
  set: (...kids) => mnode('mrow', [mnode('mo', [tx('{')]), ...kids, mnode('mo', [tx('}')])]),
  ln: () => mnode('mi', [tx('ln')]),
  /** Upright exp. */
  exp: () => mnode('mi', [tx('exp')]),
  /** Indicator 𝟙[ ...kids ]: 1 when the statement inside is true, else 0. */
  ind: (...kids) => mnode('mrow', [mnode('mi', [tx('𝟙')], null, { mathvariant: 'normal' }), mnode('mo', [tx('[')]), ...kids, mnode('mo', [tx(']')])]),
  /** Named operator with a limit underneath, e.g. m.op('max', m.row(m.i('t','t'), '∈', m.sym('F'))) or m.op('min', ...). */
  op: (name, under, key) => {
    const op = mnode('mo', [tx(name)], key, { movablelimits: 'false' });
    return under != null ? mnode('munder', [op, under]) : op;
  },
  /** Floor brackets ⌊ ⌋. */
  floor: (...kids) => mnode('mrow', [mnode('mo', [tx('⌊')]), ...kids, mnode('mo', [tx('⌋')])]),
  /** Bars | | (e.g. |𝓕|). */
  abs: (...kids) => mnode('mrow', [mnode('mo', [tx('|')], null, { lspace: '0', rspace: '0' }), ...kids, mnode('mo', [tx('|')], null, { lspace: '0', rspace: '0' })]),
  /**
   * A registry symbol, with optional keyed subscripts/superscripts:
   * m.sym('M', { psup: 'r' })               ->  M^(r), the r linked to r
   * m.sym('G2', { sub: 't' })               ->  G²_t ;  m.sym('G2', { sub: 't', psup: 'r' })  ->  G²_t^(r)
   * m.sym('M', { psup: [{ t: '1', k: 'r' }] })  ->  M^(1), the 1 linked to r
   * m.sym('padj') -> p_emp (write the shape after it: m.sym('padj'), m.paren(m.i('t', 't')))
   * m.sym('pmin', { psup: 'r' }) -> p_min^(r) ;  m.sym('pshape', { sub: 't' }) -> p_t ;  m.sym('Nu') -> N_u (u linked to u)
   * Pass { plain: true } for an unlinked copy (used inside the legend).
   */
  sym(key, o = {}) {
    const K = o.plain ? null : key;
    const script = (items) => mnode('mrow', scriptItems(items).flatMap((it, n) => {
      const isObj = typeof it === 'object', k = o.plain ? null : isObj ? it.k : REGISTRY[it] ? it : null;
      const label = isObj ? it.t : REGISTRY[it] ? REGISTRY[it].glyph : it;
      const leaf = /^[0-9]+$/.test(label) ? mnode('mn', [tx(label)], k) : mnode('mi', [tx(label)], k);
      return n ? [mnode('mo', [tx(',')], null, { lspace: '0', rspace: '0.1em' }), leaf] : [leaf];
    }));
    // psup: a parenthesised superscript, as in the Methods' M^(r): m.sym('M', { psup: 'r' })
    const pscript = (items) => mnode('mrow', [mnode('mo', [tx('(')], null, { lspace: '0', rspace: '0' }), script(items), mnode('mo', [tx(')')], null, { lspace: '0', rspace: '0' })]);
    if (key === 'G2' && (o.sub != null || o.psup != null)) {
      // G²_t^(r): the 2 and the (r) share the superscript slot
      const G = mnode('mi', [tx('G')], K), two = mnode('mn', [tx('2')], K);
      const supRow = o.psup != null ? mnode('mrow', [two, pscript(o.psup)]) : two;
      return o.sub != null ? mnode('msubsup', [G, script(o.sub), supRow]) : mnode('msup', [G, supRow]);
    }
    let base;
    if (key === 'G2') base = mnode('msup', [mnode('mi', [tx('G')], K), mnode('mn', [tx('2')], K)]);
    else if (key === 'F') base = mnode('mi', [tx('𝓕')], K, { mathvariant: 'normal' });
    else if (key === 'padj') base = mnode('msub', [mnode('mi', [tx('p')], K), mnode('mi', [tx('emp')], K, { mathvariant: 'normal' })]);
    else if (key === 'pmin') base = mnode('msub', [mnode('mi', [tx('p')], K), mnode('mi', [tx('min')], K, { mathvariant: 'normal' })]);
    else if (key === 'Nu') base = mnode('msub', [mnode('mi', [tx('N')], K), mnode('mi', [tx('u')], o.plain ? null : 'u')]);
    else base = mnode('mi', [tx(REGISTRY[key] ? REGISTRY[key].glyph : key)], K);
    if (o.psup != null) {
      const sup = pscript(o.psup);
      return o.sub != null ? mnode('msubsup', [base, script(o.sub), sup]) : mnode('msup', [base, sup]);
    }
    if (o.sub != null && o.sup != null) return mnode('msubsup', [base, script(o.sub), script(o.sup)]);
    if (o.sub != null) return mnode('msub', [base, script(o.sub)]);
    if (o.sup != null) return mnode('msup', [base, script(o.sup)]);
    return base;
  },
};

// ---------- highlight linking ----------
const scoped = new WeakSet();
let styled = false;
function ensureStyle() {
  if (styled) return; styled = true;
  // One rule per registry key: highlight the matching key, everything else with a data-sym is dimmed by section.css.
  const P = '#sec-04-calibration .c04-symscope';
  const css = KEYS.map((k) => `${P}[data-sym-on="${k}"] .c04-sym[data-sym="${k}"]{opacity:1;fill-opacity:1;stroke-opacity:1}` +
    `${P}[data-sym-on="${k}"] .c04-sym:not(.c04-sym-svg)[data-sym="${k}"]{outline:2px solid var(--sc);outline-offset:1px;border-radius:3px}` +
    `${P}[data-sym-on="${k}"] tspan.c04-sym[data-sym="${k}"]{font-weight:800;text-decoration:underline}` +
    `${P}[data-sym-on="${k}"] .c04-sym-svg[data-sym="${k}"]:not(tspan){filter:drop-shadow(0 0 1.5px var(--sc)) drop-shadow(0 0 1.5px var(--sc))}` +
    `${P}[data-sym-on="${k}"] li.c04-sym[data-sym="${k}"]{background:var(--surface-2)}`).join('\n');
  const st = document.createElement('style');
  st.setAttribute('data-c04-symbols', '');
  st.textContent = css;
  document.head.append(st);
}
/**
 * Make `el` (a stage body) a symbol scope. Called by the section loader for every stage before mount(); safe to call twice.
 * Hover or focus on any [data-sym] highlights that key across the scope; leaving clears it. Click/tap pins it; tapping it again,
 * tapping something that is neither a symbol nor a control, or pressing Escape, unpins. The current key is in el's data-sym-on attribute, so redrawn pictures
 * pick the highlight up automatically.
 */
export function scope(el) {
  if (!el || scoped.has(el)) return el;
  scoped.add(el); ensureStyle();
  el.classList.add('c04-symscope');
  let hover = null, pin = null;
  const apply = () => {
    const k = hover || pin;
    if (k) el.setAttribute('data-sym-on', k); else el.removeAttribute('data-sym-on');
    el.querySelectorAll('.c04-sym-legend > li').forEach((li) => li.setAttribute('aria-pressed', String(li.getAttribute('data-sym') === pin)));
  };
  const keyOf = (t) => { const n = t && t.closest ? t.closest('[data-sym]') : null; return n && el.contains(n) ? n.getAttribute('data-sym') : null; };
  el.addEventListener('pointerover', (e) => { const k = keyOf(e.target); if (k !== hover) { hover = k; apply(); } });
  el.addEventListener('pointerleave', () => { if (hover) { hover = null; apply(); } });
  el.addEventListener('focusin', (e) => { const k = keyOf(e.target); if (k !== hover) { hover = k; apply(); } });
  el.addEventListener('focusout', () => { if (hover) { hover = null; apply(); } });
  el.addEventListener('click', (e) => {
    const k = keyOf(e.target);
    // pressing a control (Drop one, a slider, a checkbox…) keeps the pin, so the reader can watch a symbol while the picture changes
    const onControl = e.target && e.target.closest && e.target.closest('button, input, select, label, a, summary, [role="button"]:not(.c04-sym)');
    if (k) { pin = pin === k ? null : k; if (!pin) hover = null; apply(); } else if (pin && !onControl) { pin = null; apply(); }
  });
  el.addEventListener('keydown', (e) => {
    if ((e.key === 'Enter' || e.key === ' ') && e.target.matches && e.target.matches('.c04-sym-legend > li')) { e.preventDefault(); e.target.click(); }
    if (e.key === 'Escape' && (pin || hover)) { pin = null; hover = null; apply(); }
  });
  /** Programmatic control (used by the headless check): el.c04sym.set('M') / set(null). */
  el.c04sym = { set(k) { pin = k; hover = null; apply(); }, refresh: apply, get active() { return hover || pin; } };
  return el;
}

// ---------- the "Show symbols on the picture" switch ----------
/** A checkbox (default on) that hides or shows every tag() label in the stage. Returns the <label>. */
export function toggle(container, { label = 'Show symbols on the picture', on = true } = {}) {
  const input = document.createElement('input'); input.type = 'checkbox'; input.checked = on;
  const lab = document.createElement('label'); lab.className = 'c04-check c04-sym-toggle';
  lab.append(input, ' ' + label);
  const target = () => container.closest('.c04-symscope') || container.closest('.c04-stage-body') || container;
  input.addEventListener('change', () => target().classList.toggle('c04-tags-off', !input.checked));
  container.append(lab);
  if (!on) queueMicrotask(() => target().classList.add('c04-tags-off'));
  return lab;
}

// ---------- the expression block ----------
function asList(x) { return x == null ? [] : Array.isArray(x) ? x : [x]; }
function eqBox(math) { const d = document.createElement('div'); d.className = 'c04-sym-eq'; d.append(typeof math === 'function' ? math() : math); return d; }
/**
 * Render the "In symbols" block into the stage's .c04-symbols div (replaces its contents) and return {el, set(newOpts)}.
 * opts:
 *   title     heading (default 'In symbols')
 *   lead      one plain sentence before the expression (string or Node)
 *   math      the expression as written in the paper's Methods: an m.math(...) node, or an array of them
 *   source    where it comes from, e.g. 'Methods, equation 1' (shown as small print)
 *   legend    array of keys or {key, where, means, sub, psup}: where = where it is on the picture; means overrides the registry text;
 *             sub / psup = subscripts / "(r)" superscript to show on the legend glyph, e.g. sub: ['t'], psup: 'r'
 *   expanded  optional array of {note, math}: shown under a collapsible "Step by step"; open: true to start it open
 *   toggle    false to omit the "Show symbols on the picture" checkbox
 */
export function formula(container, opts = {}) {
  const el = container;
  el.classList.add('c04-symblock');
  let cur = {};
  let stepsOpen = false, tagsOn = true;
  function render() {
    const o = cur;
    const prevSteps = el.querySelector('details.c04-sym-steps'); if (prevSteps) stepsOpen = prevSteps.open;
    const prevTog = el.querySelector('.c04-sym-toggle input'); if (prevTog) tagsOn = prevTog.checked;
    el.replaceChildren();
    const head = document.createElement('div'); head.className = 'c04-sym-head';
    const h = document.createElement('h4'); h.textContent = o.title || 'In symbols';
    head.append(h);
    if (o.toggle !== false) toggle(head, { on: tagsOn });
    el.append(head);
    if (o.lead) { const p = document.createElement('p'); p.className = 'c04-sym-lead'; p.append(o.lead); el.append(p); }
    asList(o.math).forEach((mm) => el.append(eqBox(mm)));
    if (o.source) { const p = document.createElement('p'); p.className = 'c04-small-print'; p.textContent = 'As written in the paper: ' + o.source + '.'; el.append(p); }
    const leg = asList(o.legend);
    if (leg.length) {
      const ul = document.createElement('ul'); ul.className = 'c04-sym-legend'; ul.setAttribute('aria-label', 'What each symbol means');
      leg.forEach((it) => {
        const e = typeof it === 'string' ? { key: it } : it, reg = REGISTRY[e.key] || { glyph: e.key, name: e.key, means: '' };
        const li = keyed(document.createElement('li'), e.key);
        li.tabIndex = 0; li.setAttribute('role', 'button'); li.setAttribute('aria-pressed', 'false');
        const chip = document.createElement('span'); chip.className = 'c04-sym-chip'; chip.setAttribute('aria-hidden', 'true');
        const glyph = document.createElement('span'); glyph.className = 'c04-sym-glyph';
        glyph.append(m.inline(m.sym(e.key, { plain: true, sub: e.sub, psup: e.psup })));
        const txt = document.createElement('span'); txt.className = 'c04-sym-means';
        const nm = document.createElement('strong'); nm.textContent = reg.name;
        txt.append(nm, ': ' + (e.means || reg.means));
        if (e.where) { const w = document.createElement('span'); w.className = 'c04-sym-where'; w.textContent = 'On the picture: ' + e.where; txt.append(w); }
        li.append(chip, glyph, txt);
        ul.append(li);
      });
      el.append(ul);
    }
    const steps = asList(o.expanded);
    if (steps.length) {
      const d = document.createElement('details'); d.className = 'c04-sym-steps'; d.open = stepsOpen || !!o.open;
      const s = document.createElement('summary'); s.textContent = 'Step by step';
      d.append(s);
      const ol = document.createElement('ol');
      steps.forEach((st) => {
        const li = document.createElement('li');
        if (st.note) { const p = document.createElement('p'); p.append(st.note); li.append(p); }
        asList(st.math).forEach((mm) => li.append(eqBox(mm)));
        ol.append(li);
      });
      d.append(ol); el.append(d);
    }
    const sc = el.closest('.c04-symscope'); if (sc && sc.c04sym) sc.c04sym.refresh();
  }
  function set(next) { cur = { ...cur, ...next }; render(); }
  set(opts);
  return { el, set };
}

export default { REGISTRY, KEYS, m, tag, mark, formula, toggle, scope };

// ===== added for stages shuffle, fences by stage author A =====
// i (one window), x (its sequence) and π (the shuffle's reordering of windows). The Methods write labels as g_i (window i);
// x and π are this section's choices.
REGISTRY.i = { glyph: 'i', name: 'one window', means: 'which window: i = 1, 2, …, up to the number of windows' };
REGISTRY.x = { glyph: 'x', name: 'a window\'s sequence', means: 'the bases of window i. A shuffle never moves them.' };
REGISTRY.pi = { glyph: 'π', name: 'the shuffle', means: 'shuffle r as a reordering: window i receives the label that window π_r(i) had' };
KEYS.push('i', 'x', 'pi');
// ===== end stages shuffle, fences =====
