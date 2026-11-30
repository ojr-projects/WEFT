# 07-apps-models: implementation notes

Built from `design/07-apps-models.md`. Files: `section.html` (all prose), `section.css` (every selector prefixed `#sec-07-apps-models`), `section.js` (one ES module, `init(root, kit)`, about 1,430 lines), `data/*.json`.

## Data

The four data files were extracted directly from the WEFT repository (read only) with a small Python script, not typed by hand. Each has a top-level `source` field.

- `germline_chr22.json`: `a3_summary.json`, 8 classes x 6 models (auroc, sig_o1/o2, max_F1/F2, q80, top_o1/o2).
- `germline_confirm.json`: `a3_confirm_chr20_chr18.json`, chr20/chr18 x 8 classes x 5 models (+ total_weight).
- `chr18_mb.json`: `a3_chr18_diagnostic.json`, chr18 and chr20 A>C (all megabase rows, subsets, top lists, GC-minus-AT signs, correlation).
- `splicing.json`: `b2_hard_decoy_5chrom.json`, `b2_summary.json` (chr9 3' constant and MaxEntScan audits, chr9 AUROCs), `b2_wong_deepdive.json`, `p7_splicing_audit_summary.json` (R² 0.70696). Numbers that exist only in markdown are labelled inside the file: the chr9 weights and mid-range counts (`B2_SPLICEAI_RESULTS.md` §3A, audit steer 11) and the auditor's quick fits (0.745, 0.05-0.13, variances 0.41/0.09, 0.6%; audit steer 14).
- chr22/chr20/chr18 site counts for exhibit 2 are constants in `section.js` (`SITES`), from `A3_GERMLINE_RESULTS.md`.

## What was built (options per exhibit)

| # | Exhibit | Options built |
|---|---|---|
| 1 | card | A two cards + legend with hover/focus/tap highlight; B four-station pipeline (stepper; stations 1-3 toy, seed 3) |
| 2 | heldout | A chromosome tiles (3-step stepper, piles at 1 square = 20,000 sites, two rows of 11 under 520 px); B timeline with lock |
| 3 | window-toy | A slide the window (live toy audit, 100 shuffles x 5 widths, show-the-truth); B observed vs predicted piles; C sequence wall (canvas) |
| 4 | ladder | A staircase of strips (3 classes, "add letters" stepper, show all); B shrinking piles (7 classes, toggle, mark C>A/C>G); C fit-and-hits line charts |
| 5 | confirm | A 24 small ladders (3 measures, flags, info bars, click for detail card, one-column picker under 520 px); B one grouping, three chromosomes; C sortable tick sheet |
| 6 | cpg | A before/after strips with view switch (cross-fade); B hidden-tag toy (seed 21) + real cards |
| 7 | rounding | A ruler (slider + drag); B staircase (hover/drag) |
| 8 | standin-toy | A two regions, one strip (delta slider, model switch, audit-within-region switch); B sorting bins |
| 9 | chr18 | A megabase ribbon with 6 subset buttons and chr18/chr20 toggle; B seen/predicted piles with reorder; C scatter with clickable GC bands and chr20 overlay; plus the static follow-on strip |
| 10 | maxent | A gene strip (decoy set, site, model toggles; 5' hatch; scrolls under ~620 px); B "what is being compared" stepper diagram |
| 11 | weight | A squares of information; B p(1-p) hill toy (seed 31) with bisection presets |
| 12 | planted | A twenty tries per size (run/reset, chr9 row, odds-ratio ruler, clean-audit card); B detection staircase |
| 13 | assay | A squares of spread (equal / sized-by-spread animation) + position strip; B scoreboard with 3-step stepper + 6-in-1,000 pile + position strip |
| 14 | gains | A six cards with hinge (first open, "show all limits", thumbnail scrolls to the exhibit); B two-column ledger |

Every exhibit also has a collapsed "Show the numbers" table with its source, or a toy-rule note for the toys. Exhibits draw when first scrolled into view (`kit.onVisible`); option tabs draw on first show.

## Verification done

- `html.parser` balance check on `section.html`: clean. CSS selector prefix check: clean.
- Served on a private port; all 7 files returned 200.
- Headless Chrome (Windows) with a temporary harness in this folder (deleted afterwards): loaded the section, clicked all 32 option tabs, every button, every checkbox, set every slider to its maximum: no errors, no "failed to draw".
- Toy behaviour matches the designer's check exactly. Exhibit 3: k=0 hits -3 -2 -1 +1 +2 +3 +4 and the (-4,+2) pair; k=1 -3 -2 +2 +3 +4; k=2 -3 +3 +4; k=3 +4; k=4 none; -5 never. Exhibit 8 (letters only): delta 0 -> 0 hits, 0.25 -> 4, 0.5 -> 10, 0.8 -> 10; letters + region, or within-region audit -> 0.
- Screenshots checked at 1000 px, at a real 360 px viewport (iframe), and in dark mode.

## Deviations and decisions

- Opening statement says "four of them" rather than the spec's "five": the section audits Baymer, Roulette, MaxEntScan and SpliceAI (matching the closing note). Change back if the owner counts differently.
- "That looks like failure" (assay paragraph) is written "looks like a poor result", because the spec's own banned-word list includes "failure" for the assay.
- Hits on real strips are coloured from the file's counts (first min(listed, sig) entries), never from crossing the drawn q80 line. For chr9 and the assay, hit status uses the stored adjusted p (< 0.05).
- Exhibit 6 strips use each audit's own q80 (3.63 / 3.61) rather than the exhibit 4 constant 3.65; caption says so.
- Exhibit 8 shuffle seed is 13 (the spec gave none). Exhibit 3 uses kit.rng(5) for the shuffles at each width.
- Exhibit 10: the 5' view shows hard decoys only (the spec gives no chr9 5' audit), and draws no arcs at 5'. The chr9 3' constant-model data (from `b2_summary.json`) were added so the model toggle works for both decoy sets.
- Exhibit 11 B: with the spec's toy rule, matching SpliceAI's 3% share needs a sharpness of about 30, not the spec's slider maximum of 6. The slider maximum is set to cover the bisection result.
- Exhibit 9: a sixth subset button "Audit within each megabase" (16 -> 10 single, 13 pairs) was added, as the spec's risk item 8 suggests. The "drop the most extreme" button drops 11 megabases on chr18 and 2 (33, 58) on chr20, from the file.
- Exhibit 4 B: the warn outline marks the single-position piles of C>A and C>G only.

## Not built / known limitations

- The optional guided `kit.stepper` tour for exhibit 9 Option A was not built (the subset and chromosome buttons give the same states).
- No pulsing square in exhibit 1B station 4.
- At 360 px the stacked ladder strips (exhibit 4A) and most 720-unit SVGs scale down rather than scroll, so their small labels are hard to read on a phone. Only the 40-tile MaxEntScan strip scrolls horizontally, as the spec asked.
- The canvas sequence wall (exhibit 3C) reads theme colours when drawn; after a theme switch it updates on the next control change.
- In headless tests IntersectionObserver never fired, so the harness disabled it. In a normal browser, exhibits draw as they scroll into view.

## Requests to the shell

None.
