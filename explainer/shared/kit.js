// Shared helpers for every section. Sections receive this object as the second argument of init(root, kit).
const SVG_NS = 'http://www.w3.org/2000/svg';

/** Create an HTML element. el('div', {class:'x', onclick: fn}, child1, 'text', ...) */
export function el(tag, attrs = {}, ...children) {
  const node = document.createElement(tag);
  setAttrs(node, attrs);
  append(node, children);
  return node;
}

/** Create an SVG element. svg('circle', {cx:1, cy:2, r:3}) ; svg('svg', {viewBox:'0 0 600 300'}) */
export function svg(tag, attrs = {}, ...children) {
  const node = document.createElementNS(SVG_NS, tag);
  if (tag === 'svg' && !('width' in attrs)) node.setAttribute('width', '100%');
  setAttrs(node, attrs);
  append(node, children);
  return node;
}

function setAttrs(node, attrs) {
  for (const [k, v] of Object.entries(attrs || {})) {
    if (v == null || v === false) continue;
    if (k.startsWith('on') && typeof v === 'function') node.addEventListener(k.slice(2).toLowerCase(), v);
    else if (k === 'style' && typeof v === 'object') Object.assign(node.style, v);
    else if (k === 'text') node.textContent = v;
    else if (k === 'html') node.innerHTML = v;
    else node.setAttribute(k, v === true ? '' : String(v));
  }
}
function append(node, children) {
  for (const c of children.flat(Infinity)) {
    if (c == null || c === false) continue;
    node.append(c instanceof Node ? c : document.createTextNode(String(c)));
  }
}

/** Seeded random number generator (mulberry32). const r = rng(42); r() -> [0,1); r.int(n); r.pick(arr); r.normal(); r.shuffle(arr) */
export function rng(seed = 1) {
  let a = seed >>> 0;
  const f = () => {
    a = (a + 0x6d2b79f5) >>> 0;
    let t = a;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  f.int = (n) => Math.floor(f() * n);
  f.pick = (arr) => arr[f.int(arr.length)];
  f.normal = () => Math.sqrt(-2 * Math.log(1 - f())) * Math.cos(2 * Math.PI * f());
  f.shuffle = (arr) => { const o = arr.slice(); for (let i = o.length - 1; i > 0; i--) { const j = f.int(i + 1); [o[i], o[j]] = [o[j], o[i]]; } return o; };
  return f;
}

export const BASES = ['A', 'C', 'G', 'T'];
/** CSS colour (a var() reference) for a nucleotide letter. */
export function baseColor(b) { return `var(--base-${String(b).toUpperCase().replace('U', 'T')})`; }

/** A row of coloured nucleotide tiles as an HTML element. opts.highlight = array of indices to outline; opts.dim = indices to fade. */
export function seqTiles(seq, opts = {}) {
  const hi = new Set(opts.highlight || []), dim = new Set(opts.dim || []);
  return el('span', { class: 'kit-seq' }, [...seq].map((b, i) => el('span', {
    class: 'kit-tile', text: b,
    style: { background: baseColor(b), opacity: dim.has(i) ? 0.25 : 1, outline: hi.has(i) ? '2px solid var(--ink)' : 'none' },
  })));
}

/** A push button. button('Shuffle', fn) */
export function button(label, onClick, attrs = {}) {
  return el('button', { class: 'kit-btn', type: 'button', onclick: onClick, ...attrs }, label);
}

/** A labelled range slider. slider({label, min, max, step, value, format, onInput}) -> {el, get value(), set(v)} */
export function slider({ label, min = 0, max = 1, step = 0.01, value = 0, format = (v) => v, onInput = () => {} }) {
  const out = el('span', { class: 'kit-val', style: { fontFamily: 'var(--mono)', minWidth: '4ch' } }, format(value));
  const input = el('input', { type: 'range', min, max, step, value, 'aria-label': label });
  input.addEventListener('input', () => { out.textContent = format(+input.value); onInput(+input.value); });
  const row = el('div', { class: 'kit-row' }, el('label', {}, label), input, out);
  return { el: row, get value() { return +input.value; }, set(v) { input.value = v; out.textContent = format(+v); } };
}

/**
 * Tab label shown to the reader: "Demonstration <i+1>: <rest>". A leading "Option <letter>" or
 * "Demonstration <n>" (with optional colon) is stripped first, so numbering always follows position in the row.
 */
export function demoLabel(label, i) {
  const rest = String(label ?? '').replace(/^\s*(?:Option\s+[A-Za-z]|Demonstration\s+\d+)\b\s*:?\s*/, '').trim();
  return `Demonstration ${i + 1}` + (rest ? ': ' + rest : '');
}

/**
 * Alternative visual treatments of the same concept, switchable in place.
 * optionTabs(container, [{label:'piles', render(panel){...}}, ...], {initial:0})
 * Buttons read "Demonstration 1: piles", "Demonstration 2: ...", numbered by position (see demoLabel).
 * render is called the first time a tab is shown; it may return a cleanup function, called when leaving the tab.
 */
export function optionTabs(container, options, { initial = 0 } = {}) {
  const tabs = el('div', { class: 'kit-tabs', role: 'tablist' });
  const panel = el('div', { class: 'kit-panel', role: 'tabpanel' });
  const panes = options.map(() => null), cleanups = options.map(() => null);
  let current = -1;
  const btns = options.map((o, i) => button(demoLabel(o.label, i), () => show(i), { role: 'tab' }));
  function show(i) {
    if (i === current) return;
    if (current >= 0) { panes[current].style.display = 'none'; if (typeof cleanups[current] === 'function') { /* keep state; pause only */ } }
    if (!panes[i]) {
      panes[i] = el('div', {});
      panel.append(panes[i]);
      try { cleanups[i] = options[i].render(panes[i]); }
      catch (e) { panes[i].append(el('p', { class: 'sec-error' }, 'This demonstration failed to draw: ' + e.message)); console.error(e); }
    }
    panes[i].style.display = '';
    btns.forEach((b, j) => b.setAttribute('aria-pressed', j === i ? 'true' : 'false'));
    current = i;
  }
  tabs.append(...btns);
  container.append(tabs, panel);
  show(initial);
  return { show, get current() { return current; } };
}

/**
 * Step-through control for a staged explanation.
 * stepper(container, [{title, text, enter(stage, index){...}}, ...]) -> {go(i), get index()}
 * Draw into the returned .stage element; enter() is called every time a step becomes current and must set the full state for that step.
 */
export function stepper(container, steps, { initial = 0 } = {}) {
  const stage = el('div', { class: 'kit-stage' });
  const title = el('strong', {}), text = el('p', { class: 'kit-caption' });
  const count = el('span', { class: 'kit-val', style: { fontFamily: 'var(--mono)', color: 'var(--muted)' } });
  let i = -1;
  const prev = button('← Back', () => go(i - 1)), next = button('Next →', () => go(i + 1)), reset = button('Restart', () => go(0));
  function go(n) {
    n = Math.max(0, Math.min(steps.length - 1, n));
    i = n;
    title.textContent = steps[i].title || '';
    text.textContent = steps[i].text || '';
    count.textContent = `${i + 1} / ${steps.length}`;
    prev.disabled = i === 0; next.disabled = i === steps.length - 1;
    try { steps[i].enter && steps[i].enter(stage, i); } catch (e) { console.error(e); }
  }
  container.append(el('div', { class: 'kit-row' }, prev, next, reset, count, title), text, stage);
  go(initial);
  return { go, stage, get index() { return i; } };
}

/** Run fn once when node first scrolls into view. */
export function onVisible(node, fn) {
  if (!('IntersectionObserver' in window)) { fn(); return; }
  const io = new IntersectionObserver((es) => { if (es.some((e) => e.isIntersecting)) { io.disconnect(); fn(); } }, { threshold: 0.15 });
  io.observe(node);
}

/** True when the reader asked for reduced motion: jump to end states instead of animating. */
export function reducedMotion() { return window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches; }

/** Animate t from 0 to 1 over ms, calling draw(t). Returns {cancel()}. Jumps to 1 under reduced motion. */
export function animate(ms, draw, done) {
  if (reducedMotion() || ms <= 0) { draw(1); done && done(); return { cancel() {} }; }
  let raf, start;
  const tick = (now) => { start ??= now; const t = Math.min(1, (now - start) / ms); draw(t); if (t < 1) raf = requestAnimationFrame(tick); else done && done(); };
  raf = requestAnimationFrame(tick);
  return { cancel() { cancelAnimationFrame(raf); } };
}

/** Number formatting. fmt(0.12345, 2) -> "0.12"; fmt.int(12345) -> "12,345"; fmt.pct(0.123) -> "12.3%" */
export function fmt(x, digits = 2) { return Number(x).toFixed(digits); }
fmt.int = (x) => Math.round(x).toLocaleString('en-GB');
fmt.pct = (x, digits = 1) => (100 * x).toFixed(digits) + '%';

/** URL of a file inside a section folder: sectionUrl('03-discovery', 'data/x.json') */
export function sectionUrl(id, rel) { return new URL(`../sections/${id}/${rel}`, import.meta.url).href; }
export async function loadJson(id, rel) { const r = await fetch(sectionUrl(id, rel)); if (!r.ok) throw new Error(`${rel}: ${r.status}`); return r.json(); }

/** A "toy data" badge to place beside illustrative figures. */
export function toyBadge() { return el('span', { class: 'kit-toy' }, 'toy data'); }

export const kit = { el, svg, rng, BASES, baseColor, seqTiles, button, slider, optionTabs, stepper, onVisible, reducedMotion, animate, fmt, sectionUrl, loadJson, toyBadge };
export default kit;
