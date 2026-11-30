# 04-calibration: developer guide for stage authors

Section title: **Significance testing and calibration** (set in `index.html`, not here). The section is split into 9 numbered stages so that several people can work on it at once without editing the same files. It follows the same contract as `sections/03-discovery/DEV.md`, with two differences: every stage here **keeps its option tabs** (all alternative drawings stay), and the class prefix is `c04-`.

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
#sec-04-calibration .c04-mything { ... }
/* ===== end stage <key> ===== */
```

Do not edit `section.html`, `section.js`, `index.html` or anything in `shared/`. Stage titles live in the `section.html` summaries; ask the section owner to change one. If a new registry symbol is needed, add it the same way (see "Adding a symbol").

## File layout

```
section.html        lede (two paragraphs + "Words used here"), "Open all steps / Close all steps",
                    9 closed <details class="c04-stage" data-stage="<key>">, and the closing "What this does not tell you" (static, unnumbered coda)
section.js          thin loader: on a stage's first open, fetches stages/<key>.html, imports stages/<key>.js, calls mount(); re-exports _engine
section.css         all styles (every selector starts #sec-04-calibration), including the symbol colour tokens
core.js             everything shared: toy worlds, shuffling, scoring, runners, caches, drawing helpers, real-data loading
symbols.js          the symbol layer: tags on pictures, MathML expression blocks, hover linking (section-local copy, see below)
stages/<key>.html   the stage's prose (HTML fragment, no doctype), <div class="c04-mount">, <div class="c04-symbols">, and any extra hosts
stages/<key>.js     export function mount(body, ctx), plus that stage's drawing code (moved unchanged from the old section.js)
data/real.json      every real number used by the tables and charts, each with its repository source
```

Stage keys, in order (badge number = position): 1 `shuffle`, 2 `fences`, 3 `maxone`, 4 `bar`, 5 `fwer`, 6 `minp`, 7 `tail`, 8 `gates`, 9 `blind`. The old prose and figures still call these "exhibit 1" … "exhibit 9"; the numbers are the same as the step badges.

## The mount contract

```js
// stages/<key>.js
import { KIT, S, T, Ln, box, el, getM /* … */ } from '../core.js';
export function mount(body, ctx) { /* draw */ }
```

- Called **once**, the first time the stage is opened, after the fragment has been injected into `body` (the `.c04-stage-body` div). May be async (return a promise).
- Draw the interactive into `body.querySelector('.c04-mount')` and the expression block into `body.querySelector('.c04-symbols')` (it is hidden while empty).
- Every stage keeps `kit.optionTabs` with all its alternatives. Pass the mount through `tabbed(mountEl)` (from core) first: it adds `c04-has-tabs`, which drops the mount's own frame because the tab panel draws one. Tab buttons are numbered "Demonstration 1: …", "Demonstration 2: …" by `shared/kit.js` from their position; keep the labels as they are (`'Option A: two bags'` and `'two bags'` both display as "Demonstration N: two bags").
- Extra hosts stay in the fragment where they were in the old page, and `mount()` fills them: `bar` has `[data-real="bars"]`, `minp` has `[data-real="ddrepair"]`, `tail` has `[data-fig="ladder"]`, `gates` has `[data-real="modelgates"]`. They are filled with `withReal(host, fn)`.
- `ctx = { kit, core, sym, root, real }`:
  - `kit`: the shared kit (same object as `core.KIT`).
  - `core`: the `core.js` module namespace (same instance as a static `import` of `'../core.js'`).
  - `sym`: the `symbols.js` module namespace.
  - `root`: the section's root element. Query only inside `root` or `body`; never `document.getElementById`.
  - `real`: `core.getReal`, a function returning the (cached) promise of `data/real.json`.
- `body` is already a symbol scope (`sym.scope(body)` was called), so tags, marks and expressions in it are linked automatically.
- A thrown error in `mount()` is shown in the stage as "This step could not be loaded (…)"; closing and reopening retries. The existing stages wrap their drawing in `guard(mountEl, fn)`, which shows a failure inside the mount instead and keeps the prose.
- "Open all steps" opens every stage at once, so all 9 can load concurrently. Shared caches live in `core.js` (see below); do not keep other module-level state that another stage relies on.
- Animations go through `anim()` / `KIT.animate` (they jump to the end under reduced motion). Do not use `kit.onVisible` or IntersectionObserver: the stage is only mounted when it is opened, so draw at mount. (The old one-file section drew each figure through `kit.onVisible`; that is gone.)

### The fragment

```html
<p>Plain-language prose. One idea per paragraph.</p>
<p class="c04-small">Small print.</p>
<div class="c04-mount"></div>
<div class="c04-symbols"></div>
<p class="c04-small">Small print after the picture.</p>
<div class="c04-real" data-real="…"></div>   <!-- only where the stage already had one -->
```

Paragraphs, captions, small print, live readouts, detail boxes and notes span the full stage width (no `ch` caps anywhere in this section).

## core.js exports

Kit and constants

- `KIT` (also exported as `K`): the kit, a live binding. `setKit(k)`: replace it (testing only; `section.js` calls it from `init`). `ID`: `'04-calibration'`.
- `POS6` (−3 … +3 without 0), `POS8` (−4 … +4 without 0), `BASES` (`A C G T`), `RS` (the shuffle counts offered: 19, 99, 199, 499, 999).

Engine (ports of the repository's arithmetic, design/04-calibration.md §4)

- `drawBase(r, p)`, `pack(rows, L, pos, nS)`: build a world `{L, pos, n, seq, label, strat, strata, all}`.
- Worlds: `worldS()` (24 windows, 6 positions, 2 strata), `worldF(seed)` (240 windows, loud strata, planted +2), `worldM(seed, planted)` (900 windows, 8 positions, 3 strata, planted (−3,+2)).
- `shuffleLabels(r, W, strata)`: shuffle labels inside each group of `strata` (`W.strata` = fenced, `W.all` = one group).
- Scores: `scoreOne(e, b)` (order 1), `scorePair(E, B)` (order 2, IPF), `makeScorer(W, order)` → `{m, shapes, names, score(lab)}`, `score1(W, lab, p)`.
- `makeRunner(W, sc, strata, seed)` → `{W, sc, obs, rows, labs, maxima, ensure(n), ensureAsync(n, onProg)}`: `rows[r]` = every shape's score in shuffle r, `maxima[r]` = the largest.
- `maxOf`, `argMax`, `cntGE(a, R, v)`, `pAdjMax(maxima, R, v)` = (count ≥ v + 1)/(R + 1), `barOf(maxima, R)` = the ⌊0.05(R + 1)⌋-th largest maximum, `quantile(v, q)`.
- `minP(rows, R, obs)` → `{pOwn(j, v), pShape, minp, pAdj}`. `fitTail(maxima, R)` → `{k, thr, sigma, R, top, p(x)}` (exponential tail, null below 200 shuffles). `pReported(maxima, R, fit, v)`.
- `binom(n, k, p)`, `binomTail(n, k, p)`.
- `blindWorld(seed)`.

Shared caches (single instance for the whole section; always go through these)

- `getS()` World S. `getM()` → `{W, sc, run, planted}` (World M, its runner with seed 7). `getF()` → `{W, sc, seed, ok, free, fen, mp}` (first passing seed in 31–40). `getNull()` → promise of the 100 noise-only worlds `{obs, maxObs, names, ref, singleBar, maxBar}`. `getBlind()` (first passing seed in 77–86). `getReal()` → promise of `data/real.json`.
- The underlying `cacheM`, `cacheF`, `cacheS`, `nullP`, `cacheBlind` are exported only because the old code had them at top level; never assign them.

Drawing helpers

- `S(tag, attrs, ...kids)`: SVG element. `el(tag, attrs, ...kids)`: HTML element. `btn(label, fn)`. `box(w, h, label)`: responsive SVG (`c04-svg`). `T(x, y, s, cls, extra)`: text (a `'font-size'` in `extra` becomes an inline style). `Ln(x1, y1, x2, y2, cls, extra)`. `clear(node)`.
- `axis(g, x0, x1, y, lo, hi, step, label)` → scale function. `tile(x, y, s, b)`, `diamond(x, y, r, cls, extra)`, `hatch(svg)` → fill url.
- `cap(text)` (caption), `badgeRow(text)` (toy badge + caption), `tog(labels, onChange, initial, prefix)` → `{el, set, value}` (button group), `progressInto(panel, run, n, then)` (runs shuffles with a progress line).
- `f1(v)`, `fmtP(p)`, `sup(n)`, `pairName(hit)`, `ease(t)`, `anim(ms, draw, done)`, `jit(i)`.
- Loader helpers: `withReal(node, fn)` (load real.json, then `fn(node, real)`; failures shown in `node`), `guard(node, fn)`, `tabbed(mountEl)`.
- `_engine`: the testing hook (also re-exported by `section.js`).

## symbols.js

**Why a local copy, not `../03-discovery/symbols.js`:** discovery's copy has its own registry (O, E, a, b, …; none of this section's symbols), its classes are `d3-*`, its generated highlight rules and all its CSS are scoped to `#sec-03-discovery`, and sections load lazily and independently (the 03 stylesheet is not even on the page until a reader opens 03). Importing it would give unknown-key warnings and no colours or highlighting here, and an edit in 03 could break 04. So this section has its own copy with the **same API**, its own registry, class prefix `c04-`, highlight rules scoped to `#sec-04-calibration`, and the colour tokens in this section's `section.css`. G², g and s use the same colours as discovery.

Notation follows the paper's Methods (`WEFT/paper/manuscript.tex`, "Stratified Westfall–Young max-T calibration and GPD tail"). The Methods write the statistic as T_t over a family 𝓕, the shuffle maximum as M^(r) and the adjusted p-value as p_emp(t) = (1 + Σ_r 𝟙[M^(r) ≥ T_t])/(R + 1); for these scans T is G². The Methods give no symbol for the bar, for min-P, or for null runs and false alarms; `q`, `p_min`, `J` and `K` are this section's choices.

### API (as in discovery, plus `psup` and four helpers)

- `sym.tag(svg, x, y, key, opts)` draws a small coloured maths label on an SVG and returns the `<text>`. `opts`: `sub`, `sup`, **`psup`** (parenthesised superscript: `psup: 'r'` gives M^(r)), `before`, `after`, `anchor`, `fs` (default 12, set as an inline style), `parent`. Pass an array for mixed text: `sym.tag(svg, x, y, [{ k: 'M', psup: 'r' }, ' ≥ ', { k: 'G2', sub: 't' }])`. Tags are hidden when the reader unticks "Show symbols on the picture". Redraw them in your draw function like any other mark (pass `{ parent: g }` to draw into a group you clear).
- `sym.mark(node, key)` marks an existing SVG or HTML node (a line, a pile bar, a diamond, a `<label>`) as that symbol. Marks are not hidden by the switch.
- `sym.formula(container, opts)` renders the "In symbols" block and returns `{el, set(newOpts)}`; `set` re-renders with live numbers. `opts`: `title`, `lead` (string or node), `math` (one `m.math(...)` or an array), `source`, `legend` (keys or `{key, where, means, sub, psup}`), `expanded` (`[{note, math}]` under "Step by step"), `open`, `toggle: false`.
- `sym.toggle(container)`, `sym.scope(el)` (already done for every stage body; `body.c04sym.set('q')` / `set(null)` sets the highlight from code), `sym.REGISTRY`, `sym.KEYS`.
- `sym.m`: MathML builders, as in discovery (`math`, `inline`, `row`, `i`, `up`, `n`, `o`, `text`, `space`, `sub`, `sup`, `subsup`, `frac`, `sum`, `paren`, `set`, `ln`, `sym`), plus:
  - `m.exp()`; `m.ind(...kids)` → 𝟙[…]; `m.op('max', under)` / `m.op('min', under)`; `m.floor(...kids)` → ⌊…⌋; `m.abs(...kids)` → |…|.
  - `m.sym(key, {sub, sup, psup, plain})`: `m.sym('M', { psup: 'r' })` → M^(r); `m.sym('G2', { sub: 't', psup: 'r' })` → G²_t^(r); `m.sym('M', { psup: [{ t: '1', k: 'r' }] })` → M^(1) linked to r; `m.sym('padj')` → p_emp (write `m.paren(m.i('t', 't'))` after it); `m.sym('pmin', { psup: 'r' })` → p_min^(r); `m.sym('pshape', { sub: 't' })` → p_t; `m.sym('Nu')` → N_u (the u is linked to `u`); `m.sym('F')` → 𝓕.
  - Put keys on leaves, not wrappers.

### Worked example: stage `bar`

`stages/bar.js` is the pattern to copy. `mount()` sets `SY = ctx.sym`, builds the block with `SY.formula(...)` and keeps the handle in `FM`; `barPile()` marks the "Number of shuffles" label as `R`, draws two static tags (`G²_t, one per shape t in 𝓕` and `M^(r), one per shuffle r = 1 … R`), marks the pile as `M`, the bar line as `q` (plus a `q` tag), the diamonds as `G2`, and tags the clicked pair's bracket with `M^(r) ≥ G²_t: c shuffles`; at the end of each `draw()` it calls `FM.set({ expanded: liveSteps(...) })`, so "Step by step" shows the clicked pair's count, its p_emp and the bar at the current R. Only Demonstration 1 is tagged; Demonstration 2 (ranked list) is untouched.

```js
FM = SY.formula(body.querySelector('.c04-symbols'), {
  lead: 'One plain sentence.',
  math: [m.math(m.sym('M', { psup: 'r' }), m.o('='), m.op('max', m.row(m.i('t', 't'), m.o('∈'), m.sym('F'))), m.sym('G2', { sub: 't', psup: 'r' })), /* … */],
  source: 'Methods, "Stratified Westfall–Young max-T calibration and GPD tail"',
  legend: [{ key: 'G2', sub: ['t'], where: 'the diamonds.' }, { key: 'M', psup: 'r', where: 'the grey pile.' }, 'r', 'R', 'q'],
});
```

### Registry

| key | glyph | colour token (light / dark) | meaning |
|---|---|---|---|
| `G2` | G² | `--sym-G2` orange `#a05500` / `#f2aa55` (= discovery) | a shape's score; the Methods' T_t |
| `t` | t | `--sym-t` brick `#8b3d1d` / `#f09a7c` | one shape (one test) |
| `F` | 𝓕 | `--sym-F` slate `#4d5966` / `#b4bec9` | the family: every shape tested at one order |
| `n` | n | `--sym-n` slate | number of shapes, n = \|𝓕\| |
| `g` | g | `--sym-g` magenta `#a2316c` / `#f08cbc` (= discovery) | label: 1 = event, 0 = background; what a shuffle moves |
| `s` | s | `--sym-s` brown `#6b4f2a` / `#d8b98a` (= discovery) | stratum; labels move only inside one |
| `R` | R | `--sym-R` indigo `#3a44b0` / `#a3abf7` | number of shuffles |
| `r` | r | `--sym-r` indigo | one shuffle, r = 1 … R |
| `M` | M | `--sym-M` purple `#6b3fa0` / `#c4a5f0` | M^(r), the largest score in shuffle r |
| `q` | q | `--sym-q` teal `#0e7380` / `#5cc8d2` (the bar line is `--accent-2`, also teal) | the bar (ours; the Methods give no symbol) |
| `alpha` | α | `--sym-alpha` crimson `#a8203d` / `#ff93a6` | error level, 0.05 |
| `padj` | p_emp | `--sym-padj` green `#00695c` / `#4fd1b9` | adjusted p-value, p_emp(t) |
| `pshape` | p_t | `--sym-pshape` olive `#6a6a00` / `#cfcf5c` | per-shape p (against its own shuffles) |
| `pmin` | p_min | `--sym-pmin` steel `#2c6e8f` / `#7cc0e2` | smallest per-shape p in one shuffle (min-P; ours) |
| `u` | u | `--sym-u` plum `#8a2f8f` / `#e39be8` | start of the fitted tail (the Methods' u) |
| `Nu` | N_u | `--sym-Nu` slate | number of shuffle maxima above u (the paper: 250) |
| `xi` | ξ | `--sym-xi` olive | GPD shape (ξ ≥ 0; 0 in the scans shown) |
| `sigma` | σ | `--sym-sigma` steel | GPD scale |
| `J` | J | `--sym-J` slate | number of null runs (ours) |
| `K` | K | `--sym-K` brick | false alarms among them (ours) |

Colours repeat only between symbols that do not meet in the same stage (for example `xi` and `pshape`). Every colour has a contrast of at least 4.7:1 against `--bg`, `--surface` and `--surface-2` in both themes. Colour is never the only cue: the legend names each symbol, and the highlight adds an outline (HTML/MathML), a glow (SVG shapes) or bold underline (SVG text).

**Adding a symbol:** append `REGISTRY.newKey = {glyph, name, means}` and `KEYS.push('newKey')` at the end of `symbols.js` in a marked block, and add `--sym-newKey` in all three theme blocks in a marked block at the end of `section.css`. Highlight rules are generated on first use, so the entry must exist before any stage mounts (a module-level statement in `symbols.js` does this).

## CSS class conventions (all under `#sec-04-calibration`)

- **Structure:** `c04-stage`, `c04-stage-body`, `c04-stage-num`, `c04-stage-ttl`, `c04-stage-chev`, `c04-stage-tools`, `c04-coda`, `c04-mount`, `c04-has-tabs`, `c04-symbols`. (`c04-stage-text` is an older, unrelated class: the staged sentence in the fences rig.)
- **Text:** `c04-lead`, `c04-small`, `c04-src` (source line, mono), `c04-live` (mono readout), `c04-detail`, `c04-progress`, `c04-real` (real-data box), `kit-note`.
- **Figures:** `c04-svg` (from `box`), `c04-fig` (the ladder host), text classes `t-s t-l t-xl t-mono t-mut t-acc t-acc2 t-bad t-good t-warn t-tile`, fill `f-*` and stroke `s-*` colour classes, `c04-axis`, `c04-grid`, `c04-barline`, `c04-dash`, `c04-click`, `c04-alarm`, `c04-quiet`, `c04-hatch-line`, `c04-twocol`, `c04-tablewrap`, `c04-t`, `c04-wide`, `c04-select`, `c04-grid9`, `c04-badgeRow`.
- **Symbols:** `c04-sym` (+ `data-sym`, `--sc`), `c04-sym-svg`, `c04-symtag`, `c04-symtag-glyph`, `c04-symscope` (+ `data-sym-on`), `c04-tags-off`, `c04-symblock`, `c04-sym-head`, `c04-sym-lead`, `c04-sym-eq`, `c04-sym-legend`, `c04-sym-chip`, `c04-sym-glyph`, `c04-sym-means`, `c04-sym-where`, `c04-sym-steps`, `c04-sym-toggle`, `c04-check`, `c04-small-print`.
- `.c04-ex` and `.c04-close` are left over from the one-page layout and are no longer used.
- Theme tokens only (`--ink`, `--muted`, `--accent`, `--accent-2`, `--sym-*`, …). Events are `--accent`, the bar is `--accent-2`.

## Testing

- **Headless check (as run for this restructure):** put a temporary harness page in the site root (it must be same-origin), delete it afterwards. The one used here (`_h_cal_scaffold.html`, deleted):
  - iframes `/index.html#04-calibration` (width from `?w=`), hooks `console.error`, `console.warn`, `error` and `unhandledrejection` in the frame;
  - clicks "Open all steps" and waits until every stage has its tab buttons or an error, then clicks every tab of every stage once;
  - records per stage: prose count, SVG count, table count, tab count and labels, `.sec-error` texts, and whether the extra hosts were filled;
  - in `bar`, dispatches `PointerEvent('pointerover')` on a legend item and on an SVG tspan and reads `data-sym-on`; sets `body.c04sym.set('q')` and reads the bar line's computed `filter` and the pile's `opacity`;
  - checks `documentElement.scrollWidth <= clientWidth` and that prose has `max-width: none`;
  - clicks "Close all steps", sets `location.hash = '#04-calibration/minp'` and reads which stage opened;
  - imports `section.js` and `core.js` and checks that `_engine.getM() === core.getM()` (and the same for `getF`, `getNull`, `getBlind`), plus the World M / F / blind check values in NOTES.md;
  - writes JSON into a `<pre>`.

  Run it with headless Edge, always with a process timeout:

  ```
  timeout 150 msedge.exe --headless=new --disable-gpu --user-data-dir=<temp> --window-size=1100,900 --force-prefers-reduced-motion
                         --enable-logging=stderr --v=0 --virtual-time-budget=90000 --dump-dom "http://localhost:8765/_harness.html?w=360"
  ```

  Use `--screenshot=<png>` instead of `--dump-dom` for pictures. For a screenshot of one stage, grow the iframe to its content height and shift it up with `position: absolute; top: -<offset>` (scrolling the iframe or the outer page did not work reliably under headless Edge). Under virtual time, requestAnimationFrame and IntersectionObserver do not fire; reduced motion makes `anim`/`K.animate` jump to the end. `getNull()` (stage `fwer`, Demonstrations 2 and 3) takes a few seconds of virtual time.
- Check 360 px (no page-level horizontal scroll), light and dark (`document.documentElement.dataset.theme = 'dark'`), and keyboard: stage summaries and legend items take focus, and Enter/Space toggles them.

## Deep links

`#04-calibration/<key>` opens and scrolls to that stage **once the section has loaded** (in-page links, later hash changes, or a hash already present when the reader opens the panel). On a fresh page load `index.html` does not recognise the hash, so it does not open the panel; that needs a shell change.
