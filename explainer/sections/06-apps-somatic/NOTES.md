# 06-apps-somatic: implementation notes

Built from `design/06-apps-somatic.md`. Every exhibit E1–E10 has all three designed options, shown with `kit.optionTabs`. E11, the opening and the closing note are static HTML. Each exhibit is built the first time it scrolls into view (`kit.onVisible`). Each option is drawn the first time its tab is shown.

## Data files (all extracted read-only from the WEFT repo; each names its source inside)

- `data/floor.json`: (−3,−2) and (+2,+3) `g2`, `kl_2` and `p_adj` for 7 cohorts, from `second_pass_closure/steer8_wgs/<cohort>.order2.tsv`.
- `data/grids.json`: every 16-cell grid used in E5, E6, E7-C and E9-B, read straight from the TSVs (`lor_16` / `lor_diff_16`), with G² and adjusted p. All values match the spec tables.
- `data/sbs17_wave.json`: `steer9_75bp.<cohort>` arrays plus the stored fits, for 4 cohorts.
- `data/ladder_hits.json`: per-rung summary values plus the true hit positions from `p6_skyscraper_layers/<cohort>_<rung>.order{1,2}.tsv` (hit = `p_adj` ≤ 0.05 and `excluded` = 0). The counts match `sig_o1` and `sig_o2` on all 18 rungs. This extract makes **E10 Option C** fully real, so it is built. The spec allowed this only with the extract.
- Small constants are inline in `section.js`, each with a source comment: the stem series (E4), the triplet odds ratios (E5), the top-6 lists and the replication table (E6), the confounder steps (E7) and the replication table (E9). I checked the E7 and E9 numbers against `second_pass_closure.json` and `a1_summary.json`.

## Checks done

- I re-ran the E8 fit procedure in Python on the JSON arrays. For SBS17b at P = 10.29 it gives R² 0.7527 and b = (0.0007, 0.0757, −0.0720), the spec's reference result. The best P is 10.29 for SBS17a/b and 10.32 for SBS28. SBS3_T peaks at 10.97 in the page's scan, against a stored 10.96, a 0.01 bp difference. The page shows the value it computes.
- On SBS17b the E8-C peak spacings are 11, 10, 10, 10, 10 (mean 10.2), computed live.
- `section.js` parsed as an ES module with esprima. I installed it in my scratchpad and replaced `??` with `||` for the parse only. A scan of the syntax tree found no undeclared identifiers. Every kit call was checked against `shared/kit.js`.

## Decisions and deviations

1. **Opening statement:** I dropped "about 2,700 whole genomes" for PCAWG, because it is not in the results files. The spec offers this. The other background statements are kept, worded as background with no repository source: the APOBEC hairpin preference from laboratory work, SBS17's tissue distribution, and the DNA helical repeat of 10–10.5 bp. Remove them if you want checked statements only.
2. **E1 toy exclusion zone is ±20, not the spec's ±8.** With the spec's forced TCA sites (C at 8, 23, 42, 84, 105), none of them lies within ±8 of the mutation, so the "crossed out" step would show nothing. With ±20, the site at 42 is crossed out. The frame says "(here ±5, ±60 and ±20)". Other TCA sites that appear by chance in the random ribbon are removed (A→G), so exactly five candidates remain, as the spec requires.
3. **In E3 the mutated C (position 0) cannot be edited**, so it stays "the mutated C". All other tiles cycle when clicked.
4. **E4 reconstructed control counts are shown**, labelled "reconstructed from the stored odds ratios; accurate to about 1%". They are computed in the page with the spec's formula. The odds-ratio pills are computed live from the two piles and match the stored ORs to two decimals; the hover text also prints the stored value. Option B uses only stored ORs and intervals. Remove the counts if you prefer shares only.
5. **E4-A bins:** each bin is 100 squares, each square 1% of that bin's windows, mutated squares filled from the bottom. I used one stacked column per bin rather than two side-by-side columns, so the reference line (mutated share in the no-pair bin) can be read directly against each bin. "Show true sizes" switches to one linear scale.
6. **E6-A** lands on the stored `lor_diff_16`. Tapping a cell compares the simple subtraction with the stored within-triplet value. The note on single-cell size (about 0.35, a ratio of about 1.42) is computed from the stored grid.
7. **E6-B fade rule:** it fades pairs that are in both cohorts' top-6 lists and absent from the contrast list, which gives (−4,+2) and (−3,+1). It is labelled as an illustration.
8. **E2-A slider marker at 9,393** is a button ("Set N to 9,393") plus a note, because the native range input cannot carry a tick label.
9. **E2-C (water level)** is built as the third tab. Its caption carries the designer's caution and does not say the flat tanks are "nearly full". On a log scale they are not.
10. **E7-A** uses a stepper over the four stored states only, never free checkboxes, so no unrun combination can be shown. Step 1 is drawn as a re-extracted heap (it fades in), not as a filter.
11. **E10-A:** residual arcs are the three strongest real hits on each rung, ranked by `f2` from the TSVs. The sparse model's own pair terms are not stored per pair, so its arcs are the union of the table rungs' listed residual pairs, labelled "+ more pairs (not all listed in the summary)".
12. The E8 cohort selector includes SBS28, which the spec allows as a fourth series.

## Known limitations

- There is no JS runtime here (no node), so nothing has been run in a browser. Checks were by parse, undeclared-name scan and careful reading. Layout spacing, label collisions in particular, is untested on screen. The most likely spots are E10-A, where long arcs such as SBS17b (−10,+9) on the top rung can touch the row label, and E10-B's hit pips at narrow widths.
- `section.css` contains one `@keyframes sec06-pulse` at-rule. It is not a selector, so it cannot carry the prefix, and its name is section-specific.
- Wide figures scroll sideways inside their own container below about 620–760 px, as the brief allows for wide diagrams.
- Animations are reader-started. Under reduced motion they jump to the end state (`kit.animate`, plus explicit checks in E3-B and E6-A). The pulse highlight is CSS and is switched off by `base.css` under reduced motion.

## Requests to the shell

None.
