# 06-apps-somatic: implementation notes

## Layout (2026-11-30 restructure: findings first)

The section opens with a headline, five finding cards (`.findings` / `.finding`, shared rules in `shared/base.css`) and an "exploratory" note. Below them, "How we got there" holds the eleven former exhibits as closed `<details class="step" data-step="<key>">` (numbered 1–11) and the closing notes as an unnumbered coda (`data-step="limits"`). A step's demonstrations (`kit.optionTabs`) are built the first time the step opens: on its toggle, on "Open all steps", on the page's "Open all", on a breadcrumb click or on a deep link `#06-apps-somatic/<key>`. Nothing uses IntersectionObserver or `kit.onVisible` any more.

Step keys: 1 `compare`, 2 `floor`, 3 `hairpin`, 4 `stems`, 5 `triple`, 6 `contrast`, 7 `confounders`, 8 `wave`, 9 `replication`, 10 `ladder`, 11 `uses`, coda `limits`. Breadcrumb links (`a[data-goto]`) open and scroll to their step and set the hash with `history.replaceState` (no hashchange, so the shell does not scroll back to the panel top).

Inside step 7 the four sieve states are now called "stage 0–3" (were "step 0–3") so they cannot be confused with the section's step numbers.

### Findings cards: numbers and sources

All plotted values come from `data/findings.json` (summary statistics only; its `source` field names each file). It was extracted with a throwaway Python script that applies exactly the rules of the paper figure scripts:

- **Atlas** (wide card; Fig. 4a, `python/paper_figs/fig4_atlas.py`): `benchmarks/results/a1_nonpcawg/wgs_dd/<contrast>.order2.tsv` (POLE: `wes_dd/WES_SBS10a_vs_SBS5_C.order2.tsv`), rows `excluded != 1` and `p_adj <= 0.05`, column `g2_dd`. Arc height and width use the figure's common log-G² scale (log10 G² from 1.45 to 3.45, floor 0.08). Pair counts per row (11, 7, 15, 4, 4, 5, 58, 34, 9, 48, 5, 0) match `a1_summary.json` `wgs_dd[].sig_maxt` / `wes_dd[].sig_maxt` (checked in the script). Mutation counts in the readout: `n_a` from the same summary. Text numbers: 232 pairs, r = 0.908, median ratio 0.89 (manuscript, Results "pan-cancer interaction atlas", Fig. 4b); SBS28 13,811 mutations (`a1_summary.json`).
- **SBS2 against SBS13** (Fig. 3e,f): arcs from `a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.order2.tsv` (16 pairs, (+2,+3) G² 838.5; (−4,+2) G² 8.0). Ladder from `paper_assets/apobec_dissection.json` → `sbs2_vs_sbs13_p2p3` (838.5; `steer10_p95.all_p95` 1,010.0; `linear_no_stem_p95` 458.6; `tca_linear_no_stem_p95` 161.9). SBS1 vs SBS5 0 pairs: `a1_summary.json`. "+2 to +8", "8 of 9 replicate", UNG/REV1 prediction: manuscript, section "SBS2 and SBS13 diverge…".
- **Wave** (Fig. 4d): `paper_assets/dd_orientation_and_controls.json` → `wave_75bp_spectra.<cohort>` (`offsets`, `at_lor`, `best` fit over |offset| 4–75: SBS17b 10.30 bp R² 0.57; SBS28 10.35 bp R² 0.42; SBS3_T best 11.0 R² 0.13) and `wave_75bp_corrs` (SBS17a r = 0.969, SBS28 r = 0.888). Points with |offset| < 4 dropped; the plot clips values beyond ±0.3 (said under the plot). Pich et al. 2018 as prior report: manuscript and `docs/sense_audit.md` item 5. Step 8's own fit (16–75, 10.29 bp, R² 0.75) is a different window; its source note says so.
- **Stem series** (Fig. 3c): `second_pass_closure.json` → `steer8.true_stem_titration.{nonPCAWG_SBS2, nonPCAWG_SBS13, nonPCAWG_SBS5C}.loop3_from_m3_p1` (counted outwards from the closing pair (−3,+1)): 0.99×, 1.55×, 4.13× (SBS2); 1.50×, 3.57× (SBS13); SBS5 1.17× at 5+ with every 95% interval including 1. These match the current manuscript and are the same numbers step 4 already used. The "about 3.3 times" in `docs/sense_audit.md` belongs to the older, superseded series and is not used.
- **Baseline**: `p5_pcawg/validation/SBS5_C.order2.tsv`, `p_adj <= 0.05`, column `g2` (6 pairs, max 69.7; as `fig1_method.py` panel h and the page header). "3 of 3 SBS5, 6 of 7 SBS1 replicate": manuscript, first Results section (also step 9's table). "To our knowledge previously unnoted" and the list of candidate causes: same paragraph.

Novelty tags follow the manuscript's Discussion sentence ("to our knowledge, new observations": SBS2–SBS13 divergence, shared baseline, SBS28 periodicity; recovered known biology: hairpin stems, SBS17 periodicity). The coda says no literature search was run. Phrases flagged in `docs/sense_audit.md` ("nucleosome phasing" as a finding, "reveals its exact physical origin", intensity adjectives) are not used.

## Original build notes

Built from `design/06-apps-somatic.md`. Every exhibit E1–E10 has all three designed options, shown with `kit.optionTabs`. E11, the opening and the closing note are static HTML. (The `kit.onVisible` loading described originally was replaced by open-on-first-toggle; see above.) Each option is drawn the first time its tab is shown.

## Data files (all extracted read-only from the WEFT repo; each names its source inside)

- `data/findings.json`: everything the five finding cards plot (see "Findings cards" above).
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

- 2026-11-30: checked in headless Edge with a temporary harness (deleted afterwards): section opens with 5 cards and 0 open steps; every breadcrumb opens and mounts its step; "Open all steps" builds all 10 demonstration sets, every Demonstration tab draws with no `.sec-error` and no console errors; deep link `#06-apps-somatic/wave` works; no page-level horizontal overflow at 1100 px or 360 px. Screenshots of the cards were inspected in light and dark themes.
- Originally there was no JS runtime here (no node). Checks were by parse, undeclared-name scan and careful reading. Layout spacing, label collisions in particular, is untested on screen. The most likely spots are E10-A, where long arcs such as SBS17b (−10,+9) on the top rung can touch the row label, and E10-B's hit pips at narrow widths.
- `section.css` contains one `@keyframes sec06-pulse` at-rule. It is not a selector, so it cannot carry the prefix, and its name is section-specific.
- Wide figures scroll sideways inside their own container below about 620–760 px, as the brief allows for wide diagrams.
- Animations are reader-started. Under reduced motion they jump to the end state (`kit.animate`, plus explicit checks in E3-B and E6-A). The pulse highlight is CSS and is switched off by `base.css` under reduced motion.

## Requests to the shell

None.
