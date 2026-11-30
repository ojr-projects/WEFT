# 03-discovery: implementation notes

Built from `design/03-discovery.md`. The on-page text follows the spec. All statistics are computed in `core.js` from the tables shown, using a generic iterative proportional fitting routine that ports `ipf.rs` (spec §3). For file layout, the stage contract and the symbol layer, see **DEV.md**.

## Structure (restructured 2026-11-30)

- The section is 13 numbered, collapsible stages, all closed by default. Keys in order: stack, background, shape, count, order1, expected, gap, pattern, order3, groups, dd, dd-groups, scan. Three short bridge paragraphs divide them into groups. The closing "What this does not tell you" is a final unnumbered collapsible.
- "Open all steps / Close all steps" buttons sit at the top of the section.
- Each stage's prose is in `stages/<key>.html` and its code in `stages/<key>.js`, loaded on first open by `section.js`. Shared code is in `core.js`; the symbol layer is in `symbols.js`.
- Prose inside the section uses the full width of the stage body; the 72ch caps from `shared/base.css` are overridden here.
- Backup of the pre-restructure section: `/home/oliver/code/weft_demo_site_backups/03-discovery_2026-11-30`.

## Self-test

Open `index.html?selftest#03-discovery`. The console prints each §4.2 check value. All match after the restructure:

| Check | Value |
|---|---|
| Single position (§3.1) | 15.14 |
| Pair, three scenarios | 0.00 / 32.62 / 17.90 |
| Triple | 75.13 |
| Pooled mix at s = 6/8 | 18.37 |
| Contrast at k = 0 and k = 6 | 31.57 and 8.16 |
| Grouped contrast, preset 1 (merged / shared) | 21.94 / 0.00 |
| Grouped contrast, preset 2 (merged / shared) | 47.99 / 14.67 |
| Real offset −2 | 3,474.7 (computed 3474.656; within the test's relative tolerance) |

Stage 6 also reproduces the "both" scenario: fitted row A is 8.7, 6.0, 11.4, 15.9, the mismatch after round 3 is 0.009, and it settles after 3 rounds.

## Drawings

Option B was dropped on the owner's instruction. Stages 1–12 show one drawing each, with no tab bar. Stage 13 (scan) keeps three tabs: A The triangle, B Arcs over the window, C Sorted skyline. The removed Option B code is in the backup.

| # | Stage | Drawing |
|---|---|---|
| 1 | stack | Cut and stack (stepper, "Add the other 42") |
| 2 | background | Find three look-alikes |
| 3 | shape | Stencil |
| 4 | count | Sorting tray (three shapes), plus the worked symbol-layer example |
| 5 | order1 | Pool, then share out (toy, real −2, real +1) |
| 6 | expected | Rows, columns, cells (gauges, mismatch chart, compare) |
| 7 | gap | A square for every cell (tape, sample-size slider, Pearson against G²) |
| 8 | pattern | Take out the averages (toy stepper; real final matrices) |
| 9 | order3 | Four trays (stepper, "Show the rescaling") |
| 10 | groups | Change the mix |
| 11 | dd | Two rows, then subtract (toy slider, real (−4,+2) and (+2,+3)) |
| 12 | dd-groups | Inside each group, then together |
| 13 | scan | Tabs A / B / C as above |

Stages 6 and 7 share one scenario selector state (`ctx.scen`), so changing it in one updates the other.

## Symbol layer

`symbols.js` provides tags on pictures, the "In symbols" expression block with legend and "Step by step", and hover/focus/tap linking within a stage. The paper's notation is used (O, E, g, a, b, c, i, j, k, N, G², df, Δθ, KL₂, s, c for process). Stage `count` is the fully worked example. The other stages do not have it yet.

## Requests to the shell (not done; shell files are off limits)

- **Deep links to a stage on a fresh page load.** Fixed 2026-11-30: `index.html` now opens the panel named by the part of the hash before `/`. Earlier note: `index.html`'s `openFromHash` looks up `panel-<whole hash>`, so `#03-discovery/gap` opens nothing and the section never loads. Inside the section, `#03-discovery/<key>` works once the section has loaded: in-page links, later hash changes, or the hash already present when the reader opens the panel. A one-line shell change would make it work from a cold load: use `location.hash.slice(1).split('/')[0]` as the panel id. The section then picks up the stage itself.
- The hero text in `index.html` mentions "option buttons". After this change, only stage 13 in this section has them.

## Not built (unchanged from the first build)

- **Stage 6:** the spec's "animate one grid row at a time on the first Rows press" is not built. Each half-step instead animates all cells smoothly from the previous state to the next.
- **Stage 12:** "Pool the groups" grows the pooled panel's bars rather than sliding the bars across from groups 1 and 2.

## Data

`data/scan.json` was extracted read-only from:

- `WEFT/benchmarks/results/second_pass_closure/steer8_wgs/{SBS2,SBS5_C}.order2.tsv`
- the matching `order1.tsv` files
- the matching `summary.json` files

Each pair row is `[off1, off2, g2 (1 dp), hit, excluded]`. `hit` = `p_adj ≤ 0.05` and `excluded = 0`. The result has 27 hits for SBS2 and 11 for SBS5, with thresholds 33.2 and 33.0. The SBS2/SBS13 pattern and difference matrices are embedded in `core.js` (PAT, PATG) and `stages/dd.js` (DD), rounded to 3 dp; the difference values come from `a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.order2.tsv`, column `lor_diff_16`.

## Open questions for the owner

- **Stage 12:** the sentence that an outside audit caught the pooled version is kept as specified. The owner should confirm they want it on a demo page.
- **Stage 9:** the real triple (−4,−3,+2) is mentioned only in the caution paragraph, with no G² value.

## Known limitations

- **Stage 1:** the SVG keeps room for 48 rows, so steps 1–2 show empty space below the genome strip.
- **Stages 9 and 11:** below about 620 px wide these scroll horizontally inside their own container. Long equations in the symbol block also scroll inside their own box. A check at 360 px found no page-level overflow.
- **Headless Chrome/Edge:** in virtual-time mode they do not run IntersectionObserver or requestAnimationFrame callbacks. The loader uses neither, and `K.animate` jumps to the end under reduced motion.
