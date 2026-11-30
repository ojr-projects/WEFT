# 04-calibration: implementation notes

Built from `design/04-calibration.md`. Section title: "Significance testing and calibration" (was "Knowing when to believe a hit").

## Restructure (stages)

The section was split the same way as 03-discovery; `DEV.md` is the contract for stage authors. Files: `section.html` (lede, open/close all, 9 closed numbered stages, coda), `section.js` (thin lazy loader, re-exports `_engine`), `core.js` (all shared code), `symbols.js` (section-local symbol layer), `stages/<key>.html|js` for `shuffle fences maxone bar fwer minp tail gates blind`, `data/real.json`.

- The drawing code was moved, not changed: every function body is as it was in the one-file `section.js`. Figures now draw when their stage is first opened instead of through `kit.onVisible`.
- Every stage keeps all its option tabs (2, 3, 3, 2, 3, 2, 2, 2, 2). `shared/kit.js` shows them as "Demonstration N: …".
- Text has no width caps in this section (the 72ch/80ch caps on small print, readouts and detail boxes were removed).
- Symbols: only stage `bar` (Demonstration 1) has tags and an "In symbols" block so far, as the worked example.
- Exhibit numbers in the prose and captions ("Exhibit 6 deals with that", "exhibits 4 and 5") match the step badges but still say "exhibit".
- Checked headless (Edge) at 1100 px, 360 px and dark: every stage loads with its tabs, every tab draws, no console errors, no page-level horizontal overflow, the deep link works, the shared caches are single instances, and the check values below still hold.

## What is built (tabs per exhibit)

| # | Exhibit | Options built | Not built |
|---|---|---|---|
| 1 | shuffle | A label chips on a window stack (animated chips and pile squares); B two bags (two-phase animation through a fenced holding row) | C sorting gate (spec: "only if time allows") |
| 2 | fences | A two pens with a gate; B dealing from two decks; C static before/after summary (499 shuffles each) | none |
| 3 | maxone | A triangle of pairs (4-step stepper, then free play, win counts per cell); B skyline (water line and sideways ruler); C shuffle table (World S) | none |
| 4 | bar | A pile and bar (3-step stepper, R selector, Run, click a diamond for the worked p-value); C ranked list; real SBS2 bar-by-order table under both | B finish line |
| 5 | fwer | A hundred noise-only scans (click a square for details); B slide the bar (drag on the chart or use the slider); C per-shape versus per-scan lights | none |
| 6 | minp | A shuffle table with two readings (3-step stepper, click a column heading to sort it); B six rulers (animated stretch, plus a strip of each shuffle's best share); real before/after chart | C loud-neighbour analogy (spec: "build last, if at all") |
| 7 | tail | A staircase that runs out (4-step stepper, score marker, "Fit the tail"); B zoom into the tail (area under the curve, x1000 height zoom); real SBS2 ladder always shown, with "Check one" | none |
| 8 | gates | A lamp board (5 gates selectable; per-cohort lamps for PCAWG with tooltips and a strip of smallest pair p-values); B binomial "how many is too many" (all gates plus "try your own"); model-audit gate table with the refit row and the audit's provenance note | C assembly line (spec: header graphic, optional) |
| 9 | blind | A gate-versus-fault grid (row and column clicks, "show only what is unseen"); B toy where the gate passes while the scan hits | none |

## Checks run

The engine was run in headless Chrome through a temporary harness (now deleted).

- World F (seed 31) passes all three acceptance checks. Observed scores are 13.7, 14.9, 1.2, 3.0, 14.1, 2.5; free/fenced bars (95th percentile) are 11.6 and 29.3; min-P calls +2 only, at p = 0.024. All of these match the spec.
- World M (seed 2024, shuffles from `kit.rng(7)`, 999 shuffles):
  - The planted pair scores 64.0, and the next three score 20.5, 20.0 and 18.9, with p = 0.37, 0.41 and 0.55.
  - The single-shape bar is 17.1, and 4 pairs are above it.
  - Percentiles of the maxima are 19.3, 22.6 and 26.6. The only hit under the max bar is (−3,+2).
  - Tail fit: k = 249, thr 21.9, sigma 2.94.
  - The largest of the 999 maxima is 37.8, not the spec's 33.9. Pages show the live value.
- Noise worlds: 77 of 100 cross the single-shape bar (the spec's check run with 300 shuffles gave 78), at 1.35 per world; 4 of 100 cross the max bar. Both are inside the acceptance ranges.
- Blind toy: seed 77 passes, with gate p 0.21 and scan p 0.035.
- Robustness: every tab, button, select, slider and clickable SVG element was exercised with 0 console errors, 0 exceptions and no NaN in SVG attributes. HTML tags balance (python `html.parser`), every CSS selector is prefixed, and every kit helper is used with its kit.js signature.

World F and the blind toy also check their seeds at runtime: they try seeds 31–40 and 77–86 in turn. If none passes, the exhibit shows a warning.

## Decisions and deviations

- **Bars.** All drawn bars use the spec's "k-th largest maximum" rule. For World F with 499 fenced shuffles this gives 30.0, where the spec quotes the 95th-percentile value of about 29.3. Captions use the live value.
- **Option C of exhibit 4** uses its own R selector (default 199) and is independent of option A.
- **Real data overrides.**
  - Exhibit 6's real chart fills the "after" values for all six contrasts from `stratified_dd/validation/*.summary.json`. The spec showed dashes for three of them, but those files exist.
  - The ladder shows all 13 order-2 hits from `SBS2.order2.tsv`, not 9; all values are read from that file.
- **Ladder scale.** The ladder uses two scales: 1 to 10⁻⁴ is expanded, and 10⁻⁴ to 10⁻¹⁵⁰ is compressed. A dashed line and a note mark the change, so the counted pairs can be read.
- **Static prose numbers.** Real numbers inside the static prose paragraphs (pilot 10/10 and 0/20, 142 strata, 551, 278, 28.8–29.6, 5 versus 11 pairs, the refit sentence) are copied from the spec into `section.html`. The tables and charts read `data/real.json`.
- **Column sort.** In exhibit 6 option A the column sort jumps to sorted order and does not animate. It reverts after 3.5 s.
- **Staged text in option B.** Exhibit 2's staged text says "fence" in option B too, although that option's toggle is labelled with decks.
- **Possible issue for the owner: PCAWG gate rule.** `P5_PROTOCOL.md` states the PCAWG gate rule as "FWER <= 0.10". 2 of 19 at order 1 is 0.105, just above that. The page makes no pass/fail claim for that gate: the binomial view colours bars only for the documented "at most 3 of 20" rule. The owner may want to check this.
- **Section 03 vocabulary.** "score (G²)" is used throughout, as the spec asks. If section 03 settles on another name, change it here.
- **SVG sizes.** Diagrams scale by viewBox. Headless Chrome cannot render narrower than about 485 px; at that width there is no horizontal page overflow. At 360 px, SVG text in the 720-unit diagrams becomes small (about 6–7 px).
- **Testing hook.** `section.js` also exports `_engine` for testing (defined in `core.js`, re-exported). The page does not use it.
