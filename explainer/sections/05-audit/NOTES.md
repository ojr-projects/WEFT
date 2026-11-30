# 05-audit implementation notes

Built from `design/05-audit.md`. Files: `section.html`, `section.css`, `section.js` (about 1,420 lines), `data/real.json`.

## What was built

| Exhibit | Options in tabs | Fixed panel under the tabs |
|---|---|---|
| 1 One site | A sticks on a probability axis (3-step stepper, flip), B two piles per site, C number line with a jump | |
| 2 The weight | A rectangle under the diagonal, B twenty repeats | |
| 3 Bands | A sort, cut, level (4-step stepper, animated sort and level), B shelves (level and "model too high in band 4") | |
| 4 Cell sums | A four bins of sticks (step through bands, statistic bars, bar from shuffling), B scales, C sorted ribbon | worked 8-site table, computed in code |
| 5 Pairs | A peel the grid (4-step stepper), B parallel lines (fit and gaps) | |
| 6 Shuffling | A shuffle and watch the tallest bar (order 1 / order 2), B why within bands (marked "going deeper") | |
| 7 What a hit means | A the signpost (4-step stepper), B same direction everywhere | C real chr18 numbers, table, source |
| 8 Power | A sharpen the model, B three squares (real), C where the weight lives | real chr9 table, bullets, mandatory sentence, source |
| 9 Planted effects | A plant it yourself (real audits, 20 per batch, chunked), B lamps (real), C ruler (real) | real table, source |
| 10 Fitting noise | A two wobbles, B extra slab (with real range bars) | real table, source |
| 11 Refit null | A two nulls, one observation, B the loop (stepper plus laps) | C real number lines, table, source |
| 12 Counts and sample size | A rising tide, B detection curtain (compare, compare fairly) | C real bars on blocks, table, source |
| 13 Reading a result | A report card (4 scenarios), B follow the path | |

The closing "What this does not tell you" note is in `section.html`.

Not built: 2C (drag ticks to change weight squares), 3C (histogram bricks), 5C (sixteen bins), 10C (shrink the training set). The spec marked these as third choices.

## Build-time checks (spec 0.3)

The checks were run twice: in the browser (the section logs `[05-audit] T1 checks:` to the console the first time exhibit 4, 5 or 6 draws) and in a Python mirror of the same generator and audit. The two give identical numbers. Seed 505 passes, so no seed change was needed.

- Total weight 116.67 (check 3: between 100 and 130, passed).
- Order-1 statistics at −3 … +3: 1.47, 0.39, 0.66, 1.73, 0.64, 9.94; bar (95th percentile of 200 shuffle maxima, seed 606) 3.377. Check 1 passed.
- Order-2 statistic at (−2,+2) 8.10; bar 2.561; all 14 other pairs below. Check 2 passed.

## Deviations from the spec, and why

1. **T2 (exhibit 7 toy) is stronger than specified.** With the spec's parameters (A/T share 0.65 vs 0.45, event rate 0.31 vs 0.19) the toy gave 0 hits out of 10. I measured this in the Python mirror, so the "hits at nearly every position" story could not be shown. The toy now uses A/T share 0.75 vs 0.35 and event rate 0.37 vs 0.13 (average still 0.25). With one band it gives 7 of 10 hits, and A+T sums are positive at 10 of 10 positions. Banded by region it gives 0 of 10. The step text is computed from these results rather than hard-coded.
2. **d_min in exhibit 8 uses sqrt(48 / W), not sqrt(16 / W).** The spec's own algebra, (4 − 1) × 3 / 0.1875 = 48, and its check "W = 133 gives exactly the bar" both need 48. Exhibit 12 already used 48.
3. **Exhibit 8A slider goes to 10, and "nearly perfect" is 8, not 6.** At s = 6 the toy's total weight is 131 and the expected statistic is 3.96, right on the bar of 4. At s = 8 (W ≈ 101) the miss is clearly lost.
4. **Exhibit 8A is a strip plot, not a 40-bin dot histogram.** With 2,000 sites at s = 0, every dot sits at p = 0.5, so one bin column would need 2,000 stacked dots. Each dot is placed at its prediction with a random vertical spread, and the caption says so.
5. **Exhibit 8C caption is computed.** At sharpness 6 the toy does not put almost all weight in two bands: the largest two hold about 12%, and 18 of 64 bands hold 80%. The caption reports the computed counts and gives the real SpliceAI figure (76–83% in two bands) separately.
6. **Exhibit 9 "ruled out" rule.** Shading starts at the smallest tested odds ratio found in at least 19 of 20 runs. In the real data only the hard-decoy 5′ row qualifies (19 of 20). The chr9 random-decoy row has 18 of 20 and is not shaded. The spec text said "5′ rows", but the ≥ 19 rule is the one the spec uses elsewhere.
7. **Seeds not given in the spec:** T2 shuffles use 708; 6B uses 616 (within bands) and 617 (anywhere); 9A uses 909 for bases and 910 + run for outcomes (so that run 0 does not reuse the base seed), with shuffles at 5000 + run; 11B uses 1111 for A and 1112 for B; 12B jitter uses 1213; 3A jitter uses 31; 8A jitter uses 81.
8. **Exhibit 6B result in this toy.** With levelling off and the top band distorted, the within-band bar rises from 3.54 to 8.39, and the "anywhere" bar stays near 3.8. Under "anywhere", −1 and +1 become false hits. The real +3 miss (about 10.9) stays above both bars here, so the caption's "a real miss can hide under it" is true of misses between those bars but is not demonstrated by +3. The readout lists which positions clear each bar.
9. **11B toy.** One position is drawn site by site so that the trays show real made-up outcomes (the first 25 sites per cell). The other five positions use binomial counts (normal approximation when n·p·(1−p) > 30, as the spec allows).

## Known limitations

- SVG text is sized for a 720-wide viewBox (11–15 px). At 360 px wide, SVG labels render at roughly 6–8 px. Readouts and captions are HTML and stay legible. A proper fix would need separate narrow layouts.
- At 360 px, exhibit 1A shows 6 sites instead of 12 (decided when the tab is first drawn).
- The report card scenario "your own model, equal split" has no numbers ("toy"), as in the spec.
- Exhibit 6 overlaps section 04. Both options are kept; option B is labelled "going deeper".

## Requests to the shell

None.
