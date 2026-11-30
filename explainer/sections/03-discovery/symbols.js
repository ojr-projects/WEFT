// Section 03-discovery: the symbol layer (see DEV.md, "Symbols").
// 1. tag(svg, x, y, key, opts) / mark(node, key)   put a symbol on the picture (both set data-sym)
// 2. formula(container, {title, lead, math, legend, expanded, source})   the expression block under the picture
// 3. scope(stageBody)   links them: hover / focus / tap any symbol to highlight every element with that data-sym in the stage
// Maths is native MathML, built only with the m.* helpers below. Colours live in section.css as --sym-<key>, both themes.

const MML = 'http://www.w3.org/1998/Math/MathML';
const SVGNS = 'http://www.w3.org/2000/svg';

/**
 * The fixed registry. Notation follows the paper's Methods ("Two-sample discrete interaction testing via IPF and Amari KL";
 * "Exact stratified difference-in-differences contrasts"). glyph = plain text used in SVG tags and the legend.
 * Colour token: var(--sym-<key>) in section.css. Positions and their letters share a colour (a with i, b with j, c with k).
 */
export const REGISTRY = {
  O: { glyph: 'O', name: 'observed count', means: 'how many windows were actually counted in one cell' },
  E: { glyph: 'E', name: 'expected count', means: 'how many windows the cell would hold if nothing new were going on (the fitted table)' },
  g: { glyph: 'g', name: 'which side', means: 'g = 1 for event windows (foreground), g = 0 for background windows (control)' },
  a: { glyph: 'a', name: 'first letter', means: 'the letter (A, C, G or T) at the first position of the shape' },
  b: { glyph: 'b', name: 'second letter', means: 'the letter at the second position of the shape' },
  c: { glyph: 'c', name: 'third letter', means: 'the letter at the third position of a three-position shape' },
  i: { glyph: 'i', name: 'first offset', means: 'where the first position sits, counted from the event (for example −4)' },
  j: { glyph: 'j', name: 'second offset', means: 'where the second position sits (for example +2)' },
  k: { glyph: 'k', name: 'third offset', means: 'where the third position sits, in a three-position shape' },
  N: { glyph: 'N', name: 'total', means: 'a total number of windows' },
  G2: { glyph: 'G²', name: 'G²', means: 'one number that sums up the whole gap between the observed and expected tables' },
  df: { glyph: 'df', name: 'degrees of freedom', means: 'how many separate ways the table is free to differ from the expected one: 3 for one position, 9 for a pair, 27 for a triple' },
  theta: { glyph: 'Δθ', name: 'pair pattern', means: 'the pair\'s own pattern: event-to-background ratio per cell on the log scale, with row and column averages removed' },
  KL: { glyph: 'KL₂', name: 'effect size', means: 'a measure of how strong the pair effect is that, unlike G², does not grow with the number of windows' },
  s: { glyph: 's', name: 'matched group', means: 'a group of sites that share a known nuisance, such as the same three letters at the mutation (a stratum)' },
  cproc: { glyph: 'c', name: 'process', means: 'which of the two mutation processes is being compared (c = 0 or 1). Not the same c as the third letter.' },
};
export const KEYS = Object.keys(REGISTRY);

// ---------- marking ----------
function keyed(node, key) {
  if (!key) return node;
  if (!REGISTRY[key]) console.warn('[03-discovery symbols] unknown symbol key', key);
  node.setAttribute('data-sym', key);
  node.classList.add('d3-sym');
  node.style.setProperty('--sc', `var(--sym-${key})`);
  return node;
}
/** Mark an existing SVG or HTML node as "this is <key>". Returns the node. */
export function mark(node, key) {
  keyed(node, key);
  if (node.namespaceURI === SVGNS) node.classList.add('d3-sym-svg');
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
 * opts: sub, sup, before, after, anchor ('start'|'middle'|'end'), fs (font size, default 12), parent (append here instead of svg)
 */
export function tag(svg, x, y, parts, opts = {}) {
  const list = Array.isArray(parts) ? parts : [opts.before || null, { k: parts, sub: opts.sub, sup: opts.sup }, opts.after || null].filter((p) => p != null && p !== '');
  const text = document.createElementNS(SVGNS, 'text');
  text.setAttribute('class', 'd3-symtag');
  text.setAttribute('x', x); text.setAttribute('y', y);
  text.setAttribute('font-size', opts.fs || 12);
  if (opts.anchor) text.setAttribute('text-anchor', opts.anchor);
  let shift = 0; // current baseline offset in em
  const at = (want) => { const dy = want - shift; shift = want; return dy ? dy + 'em' : null; };
  for (const p of list) {
    if (typeof p === 'string') { text.append(tspan(p, { dy: at(0), class: 'd3-symtag-plain' })); continue; }
    const reg = REGISTRY[p.k] || { glyph: p.k };
    text.append(keyed(tspan(p.t || reg.glyph, { dy: at(0), class: 'd3-symtag-glyph' }), p.k));
    for (const [items, lift] of [[p.sub, 0.32], [p.sup, -0.45]]) {
      if (items == null || items === '') continue;
      scriptItems(items).forEach((it, n) => {
        if (n) text.append(tspan(',', { dy: at(lift), 'font-size': '0.8em' }));
        const isObj = typeof it === 'object', key = isObj ? it.k : REGISTRY[it] ? it : null, label = isObj ? it.t : key ? REGISTRY[key].glyph : it;
        const node = tspan(label, { dy: at(lift), 'font-size': '0.8em', class: key ? 'd3-symtag-glyph' : null });
        text.append(key ? keyed(node, key) : node);
      });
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
 * Build MathML without writing markup. Every helper that takes `key` puts class d3-sym + data-sym on that element.
 * Plain strings given as children become <mn> (digits), <mo> (=, +, −, ',', ∈, ×, brackets…) or <mi> (anything else).
 * Put keys on leaves (m.i/m.n) rather than on wrappers, so highlighting one index does not dim its neighbours.
 */
export const m = {
  /** Displayed equation (display style). Rendered inline inside a centred, horizontally scrollable .d3-sym-eq box, so a long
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
  /**
   * A registry symbol, with optional keyed subscripts/superscripts:
   * m.sym('O', { sub: ['g', 'a', 'b'] })  ->  O_{g,a,b}, each letter linked to its own key
   * m.sym('O', { sub: [{ t: '1', k: 'g' }, 'a', 'b'] })  ->  O_{1,a,b}, the 1 linked to g
   * m.sym('G2', { sub: ['i', 'j'] }) ; m.sym('theta', { sub: ['a', 'b'] }) ; m.sym('KL')
   * Pass { plain: true } for an unlinked copy (used inside the legend).
   */
  sym(key, o = {}) {
    const K = o.plain ? null : key;
    let base;
    if (key === 'G2') base = mnode('msup', [mnode('mi', [tx('G')], K), mnode('mn', [tx('2')], K)]);
    else if (key === 'theta') base = mnode('mrow', [mnode('mo', [tx('Δ')], K, { lspace: '0', rspace: '0' }), mnode('mi', [tx('θ')], K)]);
    else if (key === 'KL') base = mnode('msub', [mnode('mi', [tx('KL')], K, { mathvariant: 'normal' }), mnode('mn', [tx('2')], K)]);
    else if (key === 'df') base = mnode('mi', [tx('df')], K, { mathvariant: 'normal' });
    else base = mnode('mi', [tx(REGISTRY[key] ? REGISTRY[key].glyph : key)], K);
    const script = (items) => mnode('mrow', scriptItems(items).flatMap((it, n) => {
      const isObj = typeof it === 'object', k = o.plain ? null : isObj ? it.k : REGISTRY[it] ? it : null;
      const label = isObj ? it.t : REGISTRY[it] ? REGISTRY[it].glyph : it;
      const leaf = /^[0-9]+$/.test(label) ? mnode('mn', [tx(label)], k) : mnode('mi', [tx(label)], k);
      return n ? [mnode('mo', [tx(',')], null, { lspace: '0', rspace: '0.1em' }), leaf] : [leaf];
    }));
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
  const P = '#sec-03-discovery .d3-symscope';
  const css = KEYS.map((k) => `${P}[data-sym-on="${k}"] .d3-sym[data-sym="${k}"]{opacity:1;fill-opacity:1;stroke-opacity:1}` +
    `${P}[data-sym-on="${k}"] .d3-sym:not(.d3-sym-svg)[data-sym="${k}"]{outline:2px solid var(--sc);outline-offset:1px;border-radius:3px}` +
    `${P}[data-sym-on="${k}"] tspan.d3-sym[data-sym="${k}"]{font-weight:800;text-decoration:underline}` +
    `${P}[data-sym-on="${k}"] .d3-sym-svg[data-sym="${k}"]:not(tspan){filter:drop-shadow(0 0 1.5px var(--sc)) drop-shadow(0 0 1.5px var(--sc))}` +
    `${P}[data-sym-on="${k}"] li.d3-sym[data-sym="${k}"]{background:var(--surface-2)}`).join('\n');
  const st = document.createElement('style');
  st.setAttribute('data-d3-symbols', '');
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
  el.classList.add('d3-symscope');
  let hover = null, pin = null;
  const apply = () => {
    const k = hover || pin;
    if (k) el.setAttribute('data-sym-on', k); else el.removeAttribute('data-sym-on');
    el.querySelectorAll('.d3-sym-legend > li').forEach((li) => li.setAttribute('aria-pressed', String(li.getAttribute('data-sym') === pin)));
  };
  const keyOf = (t) => { const n = t && t.closest ? t.closest('[data-sym]') : null; return n && el.contains(n) ? n.getAttribute('data-sym') : null; };
  el.addEventListener('pointerover', (e) => { const k = keyOf(e.target); if (k !== hover) { hover = k; apply(); } });
  el.addEventListener('pointerleave', () => { if (hover) { hover = null; apply(); } });
  el.addEventListener('focusin', (e) => { const k = keyOf(e.target); if (k !== hover) { hover = k; apply(); } });
  el.addEventListener('focusout', () => { if (hover) { hover = null; apply(); } });
  el.addEventListener('click', (e) => {
    const k = keyOf(e.target);
    // pressing a control (Drop one, a slider, a checkbox…) keeps the pin, so the reader can watch a symbol while the picture changes
    const onControl = e.target && e.target.closest && e.target.closest('button, input, select, label, a, summary, [role="button"]:not(.d3-sym)');
    if (k) { pin = pin === k ? null : k; if (!pin) hover = null; apply(); } else if (pin && !onControl) { pin = null; apply(); }
  });
  el.addEventListener('keydown', (e) => {
    if ((e.key === 'Enter' || e.key === ' ') && e.target.matches && e.target.matches('.d3-sym-legend > li')) { e.preventDefault(); e.target.click(); }
    if (e.key === 'Escape' && (pin || hover)) { pin = null; hover = null; apply(); }
  });
  /** Programmatic control (used by the headless check): el.d3sym.set('O') / set(null). */
  el.d3sym = { set(k) { pin = k; hover = null; apply(); }, refresh: apply, get active() { return hover || pin; } };
  return el;
}

// ---------- the "Show symbols on the picture" switch ----------
/** A checkbox (default on) that hides or shows every tag() label in the stage. Returns the <label>. */
export function toggle(container, { label = 'Show symbols on the picture', on = true } = {}) {
  const input = document.createElement('input'); input.type = 'checkbox'; input.checked = on;
  const lab = document.createElement('label'); lab.className = 'd3-check d3-sym-toggle';
  lab.append(input, ' ' + label);
  const target = () => container.closest('.d3-symscope') || container.closest('.d3-stage-body') || container;
  input.addEventListener('change', () => target().classList.toggle('d3-tags-off', !input.checked));
  container.append(lab);
  if (!on) queueMicrotask(() => target().classList.add('d3-tags-off'));
  return lab;
}

// ---------- the expression block ----------
function asList(x) { return x == null ? [] : Array.isArray(x) ? x : [x]; }
function eqBox(math) { const d = document.createElement('div'); d.className = 'd3-sym-eq'; d.append(typeof math === 'function' ? math() : math); return d; }
/**
 * Render the "In symbols" block into the stage's .d3-symbols div (replaces its contents) and return {el, set(newOpts)}.
 * opts:
 *   title     heading (default 'In symbols')
 *   lead      one plain sentence before the expression (string or Node)
 *   math      the expression as written in the paper's Methods: an m.math(...) node, or an array of them
 *   source    where it comes from, e.g. 'Methods, equation 1' (shown as small print)
 *   legend    array of keys or {key, where, means, sub}: where = where it is on the picture; means overrides the registry text;
 *             sub = subscripts to show on the legend glyph, e.g. ['g','a','b']
 *   expanded  optional array of {note, math}: shown under a collapsible "Step by step"; open: true to start it open
 *   toggle    false to omit the "Show symbols on the picture" checkbox
 */
export function formula(container, opts = {}) {
  const el = container;
  el.classList.add('d3-symblock');
  let cur = {};
  let stepsOpen = false, tagsOn = true;
  function render() {
    const o = cur;
    const prevSteps = el.querySelector('details.d3-sym-steps'); if (prevSteps) stepsOpen = prevSteps.open;
    const prevTog = el.querySelector('.d3-sym-toggle input'); if (prevTog) tagsOn = prevTog.checked;
    el.replaceChildren();
    const head = document.createElement('div'); head.className = 'd3-sym-head';
    const h = document.createElement('h4'); h.textContent = o.title || 'In symbols';
    head.append(h);
    if (o.toggle !== false) toggle(head, { on: tagsOn });
    el.append(head);
    if (o.lead) { const p = document.createElement('p'); p.className = 'd3-sym-lead'; p.append(o.lead); el.append(p); }
    asList(o.math).forEach((mm) => el.append(eqBox(mm)));
    if (o.source) { const p = document.createElement('p'); p.className = 'd3-small-print'; p.textContent = 'As written in the paper: ' + o.source + '.'; el.append(p); }
    const leg = asList(o.legend);
    if (leg.length) {
      const ul = document.createElement('ul'); ul.className = 'd3-sym-legend'; ul.setAttribute('aria-label', 'What each symbol means');
      leg.forEach((it) => {
        const e = typeof it === 'string' ? { key: it } : it, reg = REGISTRY[e.key] || { glyph: e.key, name: e.key, means: '' };
        const li = keyed(document.createElement('li'), e.key);
        li.tabIndex = 0; li.setAttribute('role', 'button'); li.setAttribute('aria-pressed', 'false');
        const chip = document.createElement('span'); chip.className = 'd3-sym-chip'; chip.setAttribute('aria-hidden', 'true');
        const glyph = document.createElement('span'); glyph.className = 'd3-sym-glyph';
        glyph.append(m.inline(m.sym(e.key, { plain: true, sub: e.sub })));
        const txt = document.createElement('span'); txt.className = 'd3-sym-means';
        const nm = document.createElement('strong'); nm.textContent = reg.name;
        txt.append(nm, ': ' + (e.means || reg.means));
        if (e.where) { const w = document.createElement('span'); w.className = 'd3-sym-where'; w.textContent = 'On the picture: ' + e.where; txt.append(w); }
        li.append(chip, glyph, txt);
        ul.append(li);
      });
      el.append(ul);
    }
    const steps = asList(o.expanded);
    if (steps.length) {
      const d = document.createElement('details'); d.className = 'd3-sym-steps'; d.open = stepsOpen || !!o.open;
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
    const sc = el.closest('.d3-symscope'); if (sc && sc.d3sym) sc.d3sym.refresh();
  }
  function set(next) { cur = { ...cur, ...next }; render(); }
  set(opts);
  return { el, set };
}

export default { REGISTRY, KEYS, m, tag, mark, formula, toggle, scope };
