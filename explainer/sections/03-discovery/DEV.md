# 03-discovery: developer guide for stage authors

This section is split into 13 numbered stages so that several people can work on it at once without editing the same files.

## The one rule

**A stage author edits only `stages/<key>.html` and `stages/<key>.js` for the stage(s) assigned to them.**

If you need something in `core.js`, `symbols.js` or `section.css`, **add** it in a clearly marked block at the **end** of that file. Never edit or reorder existing lines:

```js
// ===== added for stage <key> by <who> =====
export const myHelper = ...;
// ===== end stage <key> =====
```

```css
/* ===== added for stage <key> ===== */
#sec-03-discovery .d3-mything { ... }
/* ===== end stage <key> ===== */
```

Do not edit `section.html`, `section.js`, `index.html` or anything in `shared/`. If a new registry symbol is needed, add it the same way (see "Adding a symbol" below).

## File layout

```
section.html        lede, "Open all steps / Close all steps", 13 closed <details class="d3-stage" data-stage="<key>">,
                    three bridge paragraphs, and the closing "What this does not tell you" (static, unnumbered)
section.js          thin loader: on a stage's first open, fetches stages/<key>.html, imports stages/<key>.js, calls mount()
section.css         all styles (every selector starts #sec-03-discovery), including the symbol colour tokens
core.js             everything shared: data, statistics, drawing helpers, the self-test
symbols.js          the symbol layer: tags on pictures, MathML expression blocks, hover linking
stages/<key>.html   the stage's prose (HTML fragment, no doctype), then <div class="d3-mount"> and <div class="d3-symbols">
stages/<key>.js     export function mount(body, ctx)
data/scan.json      real pair scans used by stage "scan"
```

Stage keys, in order (badge number = position): 1 `stack`, 2 `background`, 3 `shape`, 4 `count`, 5 `order1`, 6 `expected`, 7 `gap`, 8 `pattern`, 9 `order3`, 10 `groups`, 11 `dd`, 12 `dd-groups`, 13 `scan`. Stage titles live in `section.html` summaries; ask the section owner to change one.

## The mount contract

```js
// stages/<key>.js
import { K, E, S, box, txt /* … */ } from '../core.js';
export function mount(body, ctx) { /* draw */ }
```

- Called **once**, the first time the stage is opened, after the fragment has been injected into `body` (the `.d3-stage-body` div). May be async.
- Draw the interactive into `body.querySelector('.d3-mount')` (it is already framed and scrolls sideways if too wide) and the expression block into `body.querySelector('.d3-symbols')` (it is hidden while empty).
- `ctx = { kit, core, sym, root, toy, scen }`:
  - `kit`: the shared kit (same object as `core.K`).
  - `core`: the `core.js` module namespace (same instance as a static `import` of `'../core.js'`; either style is fine).
  - `sym`: the `symbols.js` module namespace.
  - `root`: the section's root element. Query only inside `root` or `body`; never `document.getElementById`.
  - `toy`: `makeToy()` result shared by all stages: `{ ev, bg, strip, anchors }` (48 event and 48 background windows of 12 letters, offsets −6…+6 without the anchor; a 400-letter strip; six anchor indices).
  - `scen`: `makeScen()` result shared by `expected` and `gap` (`scen.v`, `scen.set(i)`, `scen.sub(fn)`). Use `scenPicker(scen, onChange)` so the two stay in sync.
- `body` is already a symbol scope (`sym.scope(body)` was called), so tags, marks and expressions in it are linked automatically.
- Any thrown error is shown in the stage as "This step could not be loaded (…)"; closing and reopening retries.
- The page's "Open all" opens every `<details>` at once, so all 13 stages can load concurrently. Do not rely on module-level state shared with other stages; use `ctx`.
- No tab bar: stages 1–12 mount one drawing directly. Only `scan` keeps `kit.optionTabs` (Options A/B/C); its mount adds class `d3-has-tabs` to `.d3-mount` to drop the frame.
- Prefer animations via `K.animate` (jumps to the end under reduced motion). Do not depend on IntersectionObserver.

### The fragment

```html
<p>Plain-language prose. One idea per paragraph.</p>
<p>…</p>
<div class="d3-mount"></div>
<div class="d3-symbols"></div>
```

Paragraphs, captions, small print and reveal boxes span the full stage width (the 72ch caps in `shared/base.css` are overridden in this section).

## core.js exports

Kit and DOM

- `K`: the kit. `S(tag, attrs, ...kids)`: SVG element. `E(tag, attrs, ...kids)`: HTML element. `ID`: `'03-discovery'`.

Small utilities and formatting

- `range(n)`, `sum(a)`, `clamp(x, lo, hi)`, `lerp(a, b, t)`, `ease(t)` (smoothstep), `ln` (Math.log).
- `fG(g)`: G² with one decimal and thousands separator. `f1(x)`: one decimal. `fI(x)`: integer with separators. `fX(v)`: `×e^v` to 2 dp.
- `pairLab(i)`: cell index 0–15 → `'AC'`. `offLab(o)`: offset → `'−4'`, `'0'`, `'+2'`.
- `full(w)`: 12-letter window → 13 letters with anchor C. `drawBase(r)`: draws a letter with toy frequencies.

Constants and data

- `B4` letters; `COMP` partner letters; `SAME` / `PART` cell indices of same-letter / partner-letter pairs; `OFF12` toy offsets −6…+6 without 0.
- `DASH`: SVG attrs for the dashed "expected" outline.
- `BG`, `EV_SINGLE`, `EV_PAIR`, `EV_BOTH`: 16-cell toy tables; `SCEN`: the three scenarios (`label`, `desc`, `ev`).
- `T_SINGLE`: toy single-position table. `R1`: real SBS2 order-1 counts at −2 and +1.
- `PAT`: real double-centred pattern matrices (`'SBS2 -4 2'` …); `PATG`: their G²; `SRC_STEER`: source path prefix.
- `TRI`: toy 64-cell triple tables. `P1`, `P2`: toy group tables (same-letter, partner-letter). `G12`: the two grouped-contrast presets.

Statistics (ports of `ipf.rs`, design §3)

- `g2Of(obs, fit)`: G² for lists of tables. `ipf(obs, margins, {sweeps, tol, init, snaps})`: generic IPF; returns `{fit, shots, sweeps}`.
- `rowsM(T)`, `colsM(T)`, `linkM(pairs, L)`, `tripleMargins(n)`, `ddSingleMargins(off)`: margin builders.
- `g2Single(ev, bg)`: order 1, `{expE, expB, g2}`. `fitPair(ev, bg, snaps)`: order 2, `{fit, fitE, fitB, g2, shots}`. `fitTriple(ev, bg, n, snaps)`: order 3.
- `piece(o, f)`: one cell's share of G². `pattern(ev, bg, ps)`: `{raw, ac, ar}` log ratio, after column centring, after row centring.
- `fitContrastPair(a1, b1, a2, b2)`, `fitContrastSingle(tabs)`, `fitContrastGrouped(groups)`: difference-of-differences fits.
- `rowTot(t)`, `colTot(t)`: 4×4 margins. `mergeG`, `centred`, `contrastOf`, `g12Data(pi)`: grouped-contrast data for preset `pi`. `ddToy(k)`: toy two-process contrast.
- `makeToy()`, `makeScen()`: the objects passed as `ctx.toy` and `ctx.scen` (call them yourself only in tests).
- `selfTest()`: logs the design §4.2 check values to the console.

Drawing helpers

- `box(w, h, label)`: responsive SVG with viewBox. `R(x, y, w, h, attrs, ...kids)`: rect. `txt(x, y, s, {anchor, cls, fs, fw, color})`: text. `line(x1, y1, x2, y2, attrs)`.
- `tilesG(letters, tw, th, {letters, dim, attrs})`: row of coloured letter tiles. `grid4(x, y, vals, {cw, ch, fill, label, sub, outline, title, onPick, extra, labels, head, fs})`: 4×4 grid, rows = first position, columns = second. `tapeG(x, y, vals, {scale, w, band, thr, prog, hi, label})`: G² pieces end to end.
- `divFill(v, max)`: diverging fill (accent up, accent-2 down).
- HTML bits: `caption(t)`, `small(t)`, `realBadge()`, `badges(...)`, `source(...)`, `cell(node, narrow)`, `row(...)`, `seg(labels, onPick, initial)` → `{el, set}`, `check(label, onChange, on)` → `{el, on}`, `scenPicker(scen, onChange)`.

## symbols.js

Notation follows the paper's Methods (`WEFT/paper/manuscript.tex`, "Two-sample discrete interaction testing via IPF and Amari KL" and "Exact stratified difference-in-differences contrasts").

### API

- `sym.tag(svg, x, y, key, opts)` draws a small coloured maths label on an SVG and returns the `<text>`. `opts`: `sub`, `sup` (`'g,a,b'`, `['g','a','b']`, or items like `{t: '1', k: 'g'}` = show "1", link to g), `before`, `after` (plain text), `anchor`, `fs` (default 12), `parent`. Pass an array instead of a key for mixed text: `sym.tag(svg, x, y, [{k: 'a'}, ' = letter at ', {k: 'i'}, ' = −4'])`. Every symbol tspan gets `data-sym`. Tags are hidden when the reader unticks "Show symbols on the picture". Redraw them in your draw function like any other mark (the highlight survives redraws).
- `sym.mark(node, key)` marks an existing SVG or HTML node (a count label, a cell, a tspan) as that symbol. It sets `data-sym`, class `d3-sym` and `--sc`, and returns the node. Marks are not hidden by the switch.
- `sym.formula(container, opts)` renders the "In symbols" block and returns `{el, set(newOpts)}` (call `set` to re-render with live numbers). `opts`:
  - `title`: default `'In symbols'`
  - `lead`: one plain sentence
  - `math`: one `m.math(...)` or an array of them, the expression as written in the Methods
  - `source`: e.g. `'Methods, equation 1'`
  - `legend`: keys or `{key, where, means, sub}`. `where` = where it is on the picture. `means` overrides the registry text. `sub` = subscripts on the legend glyph.
  - `expanded`: an array of `{note, math}`, shown under a collapsible "Step by step"
  - `open`: start the steps open
  - `toggle: false`: omit the "Show symbols on the picture" checkbox, which is included by default
- `sym.toggle(container)`: a standalone "Show symbols on the picture" checkbox (default on) for a stage that tags without a formula block.
- `sym.scope(el)`: already done for every stage body. Hover or focus on any `[data-sym]` highlights that key in the stage and dims the others. Leaving clears it. Click or tap pins it. Tapping it again, tapping a non-control, or pressing Escape unpins. Pressing buttons, sliders or checkboxes keeps the pin. `body.d3sym.set('O')` / `set(null)` sets it from code.
- `sym.REGISTRY`, `sym.KEYS`: the registry.
- `sym.m`: MathML builders (never write MathML strings):
  - `m.math(...)`: displayed equation, in display style. It is centred and scrolls sideways in its own box.
  - `m.inline(...)`, `m.row(...)`
  - Leaves: `m.i(s, key)` (identifier), `m.n(s, key)` (number), `m.o(s, key)` (operator), `m.text(s, key)` (upright words), `m.up(s, key)` (upright identifier, e.g. df), `m.ln()`, `m.space(em)`
  - Scripts and fractions: `m.sub(base, sub, key)`, `m.sup`, `m.subsup`, `m.frac(num, den, key)`
  - Sums: `m.sum(under, over, key)`, with limits under and over
  - Brackets: `m.paren(...)` for ( ), `m.set(...)` for { }
  - `m.sym(key, {sub, sup, plain})`: a registry symbol with linked indices, e.g. `m.sym('O', {sub: ['g','a','b']})`, `m.sym('G2', {sub: ['i','j']})`, `m.sym('theta', {sub: ['a','b']})`
  - Plain string children become mn (digits), mo (`= + − , ∈ × ( ) { }` …) or mi.
  - Put keys on leaves, not wrappers, so highlighting one index does not dim its neighbours.

### Copy-paste example (the G² expression for stage `gap`)

```js
export function mount(body, ctx) {
  const { sym } = ctx, m = sym.m;
  // … draw the picture; inside draw(): sym.tag(svg, 300, 20, 'E', { sub: 'g,a,b' }); sym.mark(someRect, 'O');
  const O = m.sym('O', { sub: ['g', 'a', 'b'] }), Ex = m.sym('E', { sub: ['g', 'a', 'b'] });
  sym.formula(body.querySelector('.d3-symbols'), {
    lead: 'G² adds up, over every cell of both trays, how far the observed count sits from the expected one.',
    math: m.math(m.sym('G2', { sub: ['i', 'j'] }), m.o('='), m.n('2'),
      m.sum(m.row(m.i('g', 'g'), m.o('∈'), m.set(m.n('0'), m.o(','), m.n('1')))),
      m.sum(m.row(m.i('a', 'a'), m.o('='), m.n('0')), m.n('3')),
      m.sum(m.row(m.i('b', 'b'), m.o('='), m.n('0')), m.n('3')),
      O, m.ln(), m.frac(m.sym('O', { sub: ['g', 'a', 'b'] }), Ex)),
    source: 'Methods, equation 1 (9 degrees of freedom)',
    legend: [{ key: 'G2', where: 'the length of the orange tape.' }, { key: 'O', sub: ['g', 'a', 'b'], where: 'the solid bars.' },
      { key: 'E', sub: ['g', 'a', 'b'], where: 'the dashed outlines.' }, 'g', 'a', 'b'],
    expanded: [{ note: "One cell's share:", math: m.math(/* … */) }],
  });
}
```

The full worked example is `stages/count.js`: `posLabel()` marks offsets and letters in the tray labels, `drawTray()` tags g, O and the key lines, and `mount()` builds the block.

### Registry

| key | glyph | colour token | meaning |
|---|---|---|---|
| `O` | O | `--sym-O` (purple, near accent) | observed count in a cell |
| `E` | E | `--sym-E` (teal) | expected (fitted) count |
| `g` | g | `--sym-g` (magenta) | which side: 1 = events (foreground), 0 = background (control) |
| `a` | a | `--sym-a` (indigo) | letter at the first position of the shape |
| `b` | b | `--sym-b` (olive) | letter at the second position |
| `c` | c | `--sym-c` (brick) | letter at the third position |
| `i` | i | `--sym-i` = `--sym-a` | offset of the first position |
| `j` | j | `--sym-j` = `--sym-b` | offset of the second position |
| `k` | k | `--sym-k` = `--sym-c` | offset of the third position |
| `N` | N | `--sym-N` (slate) | a total number of windows |
| `G2` | G² | `--sym-G2` (orange, the gap colour) | the G² statistic |
| `df` | df | `--sym-df` (slate) | degrees of freedom (3, 9, 27) |
| `theta` | Δθ | `--sym-theta` (crimson) | the pair's double-centred log-odds pattern Δθ_ab |
| `KL` | KL₂ | `--sym-KL` (green-teal) | Amari interaction divergence, an effect size |
| `s` | s | `--sym-s` (brown) | matched group (stratum) |
| `cproc` | c | `--sym-cproc` (steel blue) | process (0 or 1) in a contrast. Not the third letter `c`. Say so in the legend. |

Colours are defined once in `section.css` for light and dark. Every one has a contrast of at least 4.5:1 against `--surface`, `--bg` and `--surface-2` in both themes. Colour is never the only cue: the legend names each symbol, and the highlight adds an outline (HTML/MathML), a glow (SVG shapes) or bold underline (SVG text).

**Adding a symbol:** append an entry to `REGISTRY` at the end of `symbols.js` in a marked block (`REGISTRY.newKey = {glyph, name, means}`; `KEYS` is computed before that point, so also push the key: `KEYS.push('newKey')`), and add `--sym-newKey` in all three theme blocks in a marked block at the end of `section.css`. Highlight rules are generated on first use, so add the entry before any stage mounts (a module-level statement in symbols.js does this).

## CSS class conventions (all under `#sec-03-discovery`)

- **Structure:** `d3-stage`, `d3-stage-body`, `d3-stage-num`, `d3-stage-ttl`, `d3-stage-chev`, `d3-coda`, `d3-bridge`, `d3-mount` (framed), `d3-has-tabs`, `d3-symbols`.
- **Figures:** `d3-svg` (from `box`), `d3-num` (haloed SVG number), `d3-mut` (muted SVG text), `d3-big`, `d3-hot` (clickable), `d3-flex` / `d3-cell` / `d3-narrow`, `d3-scroll` (min-width 620 px, scrolls), `d3-readout`, `d3-small-print`, `d3-reveal`, `d3-card`, `d3-check`, `d3-badges`, `d3-real`, `d3-source`, `d3-knobs`, `d3-seg`, `d3-linkbtn`.
- **Symbols:** `d3-sym` (+ `data-sym`, `--sc`), `d3-sym-svg`, `d3-symtag`, `d3-symtag-glyph`, `d3-symscope` (+ `data-sym-on`), `d3-tags-off`, `d3-symblock`, `d3-sym-head`, `d3-sym-lead`, `d3-sym-eq`, `d3-sym-legend`, `d3-sym-chip`, `d3-sym-glyph`, `d3-sym-means`, `d3-sym-where`, `d3-sym-steps`, `d3-sym-toggle`.
- Use theme tokens only (`--ink`, `--muted`, `--accent`, `--sym-*`, …). Events are `--accent`, background is `--muted`; observed is solid, expected is a dashed outline (`DASH`).

## Testing

- **Self-test:** open `http://localhost:8765/index.html?selftest#03-discovery`. The console prints 13 values (see NOTES.md), each with `want`. Mismatches are logged as errors.
- **Headless check (as run for this restructure):** put a temporary harness page in the site root, because it must be same-origin with the page. Delete it afterwards. The harness:
  - iframes `/index.html?selftest#03-discovery` and clicks "Open all steps"
  - waits until every stage has an SVG in `.d3-mount` or an error
  - records per stage: prose count, SVG count, tab count, errors
  - dispatches `PointerEvent('pointerover')` on a legend item and on an SVG tspan, then reads `data-sym-on` and computed opacity/filter
  - checks `documentElement.scrollWidth <= clientWidth`
  - sets `location.hash = '#03-discovery/gap'`
  - imports `core.js` and runs `selfTest()` with console captured
  - writes JSON into a `<pre>`

  Run it with headless Edge, always with a process timeout:

  ```
  msedge.exe --headless=new --disable-gpu --user-data-dir=<temp> --window-size=1100,900 --force-prefers-reduced-motion
             --enable-logging=stderr --v=0 --virtual-time-budget=30000 --dump-dom http://localhost:8765/_harness.html?w=360
  ```

  Use `--screenshot=<png>` instead of `--dump-dom` for pictures. Under virtual time, requestAnimationFrame and IntersectionObserver do not fire. Reduced motion makes `K.animate` jump to the end, and the loader does not use IntersectionObserver.
- Check 360 px (no page-level horizontal scroll), light and dark (`document.documentElement.dataset.theme = 'dark'`), and keyboard: stage summaries and legend items take focus, and Enter/Space toggles them.

## Deep links

`#03-discovery/<key>` opens and scrolls to that stage **once the section has loaded**. That covers in-page links, later hash changes, and a hash already present when the reader opens the panel. On a fresh page load `index.html` opens the panel named by the part of the hash before `/` (changed 2026-11-30), the section loads, and its `init()` opens the stage.
