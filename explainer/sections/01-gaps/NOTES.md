# 01-gaps: implementation notes

Built from `design/01-gaps.md`. Files: `section.html`, `section.css`, `section.js`, `data/real.json`.

## What is built

| Exhibit | Options built (all via kit.optionTabs) |
|---|---|
| 1. A pattern no single position shows (toy T1, seed 11) | A Find the hidden pair (rec), B Sort the stack, C Flat logo, one arc |
| 2. Every model has a footprint | A Footprint rows (rec), B The triangle of pairs, C Lens cards |
| 3. Why not just a longer k-mer | A Split the square (rec; toy T2, seed 101, plus the real-numbers strip), B Deal the cards (real numbers), C The branching tree (toy T2) |
| 3, part two: The price: many small questions | Single treatment, as specified (435-grid wall / 4,060-square triples view, seed 7 lighting, "Again") plus the mixing paragraph |
| 4. The map, with the hole | A What do you need? (rec), B Territory map, C The grid of dots |
| 5. Asking a model what it left behind (toy T1, seed 12) | A Subtract the model (rec; buttons plus a kit.stepper), B Which lights go out |
| 6. Is there anything in the hole? (real A4) | A A hundred squares each (rec; plus the leftover strips), B Bars on the ruler (plus the leftover table) |

All prose from part 5 of the spec is in `section.html`, including the closing "What this does not tell you" list.

## Numbers

- Toy readouts (X², counts, mean leftovers, cell counts, lit tables) are computed at run time from `kit.rng` data. I checked them in headless Edge: exhibit 1 "Try every pair" ends on (−3, +1) with X² = 166.3, and other pairs cross 16.92 by chance. In exhibit 5 the mean leftovers match the spec's hand-derived values: −1 under no model 0.181 (spec about 0.19); pair under no model 0.163 (about 0.16) and under ±2 0.149 (about 0.14); everything under ±4 is 0.03 or less.
- Real numbers come only from `data/real.json`, each block with a `source` string. I re-read every value from `benchmarks/results/a4_comparators/a4_summary.json` and `p6_skyscraper_layers/nested_skyscraper_summary.json`, and all match the spec. The 11-mer cell count, 1,048,576, is also in the nested summary file (`SBS2[4].n_states`).
- In exhibit 4 the preset results match the spec. Presets 1 and 2 leave no existing class standing. Every single requirement except "audit" leaves at least 3 classes.

## Decisions and deviations

- Exhibit 1B shows 120 rows at 3.5 px rather than 60, following the spec's own fallback for weak banding.
- Exhibit 2B counters: "by name" counts the ±2 class; "lumped" counts the k-mer class; the structure-first class gets its own line, "tested only if chosen in advance". "Not reachable" = 435 − (by name ∪ lumped), giving 407 at 9-mer and 390 with the 11-mer stretch, as in the spec.
- Exhibit 2A: the narrow-screen fallback (collapse rows to name + verdict, ruler only for the tapped row) is not built. Below 760 px the rows stack instead: name, ruler, then verdict.
- Exhibit 4C: rows can be tapped to list their reasons, and columns can be multi-selected for highlighting. The spec gives no reason string for some cells, such as fold reach and deep nohyp; those show only the state word.
- Exhibit 5B: the lamp uses 0.08 as specified. For the "nothing planted" pair (−5, +2) the largest cell |mean| is about 0.06, because it is the maximum over 16 cells. It stays unlit in seed 12 but could light in an unlucky sample. The footnote calls 0.08 a display threshold, not a test.
- Exhibit 3, part two: the triples view can also be "lit". The count shown is computed, and the expected value is printed as 5% of the number of tables.
- Canvas figures (3A, 3C, the 3b wall) redraw when the theme changes, through a MutationObserver on `data-theme` plus the colour-scheme media query.

## Known limits

- `section.js` is about 1,680 lines, above the brief's guideline of about 1,500. It has no globals and is self-contained.
- The cross-references are written as plain text in figure captions. In body prose they are links (`#03-discovery` and so on), which open the panel through the shell's hash handler.
- Owner questions from the designer remain open: the merged indep/pmsignature card, the "partly" gradings, the extra structure-first class, and whether exhibit 6 belongs here.

## Requests to the shell

None.
