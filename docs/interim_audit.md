# WEFT interim audit (2026-11-28, at commit `94ee460`)

Interim review of the theory, the Rust statistics core and the P5 pan-cancer results. To be extended when more work lands (P6 residual audits, comparators, plots).

**What was reviewed.** Read in full: `rust/src/perm.rs`, `ipf.rs`, `gpd.rs`; `benchmarks/p5_pcawg_extract.py`, `p5_pcawg_scan.py`, `p5_pcawg_report_and_dd.py`; all docs. Checked against the P5 result tables with read-only scripts. Nothing was re-run.

**Not reviewed yet.** `count.rs`, `pack.rs`, `hoeffding.rs`, `eb.rs`, `io.rs`, the Python pilot scripts beyond a skim, and the E6 null audit. The continuous mode is therefore only assessed at the design level.

## Summary

The core calculations are right and the single-cohort scan is well calibrated against sampling noise. The open problems are about what a hit means, not whether it is real:

- The factorial contrast, which is the tool meant to answer "is this signature-specific?", is currently miscalibrated wherever the two cohorts have different trinucleotide spectra.
- Single-cohort hits are population-level associations. Most of the 244 confirmed pairs trace to a generic floor present in every signature plus one or two broad features in SBS17 and UV.
- Only the APOBEC results currently have the specificity that supports a mechanistic reading.

## Major steers

### 1. Fix the factorial contrast before reading anything from it

The factorial statistic is computed on tables pooled over trinucleotide strata, while the permutation shuffles condition labels within strata. When the two cohorts have different trinucleotide mixes, pooling alone produces a non-zero contrast (log-linear interactions are not collapsible over a mixture). The permutation reproduces this, so the max-statistic threshold balloons.

A clean null for 378 pairs at 9 df puts the 80th percentile of the permutation maximum near 31. Observed on the validation half:

| Contrast | 80th pct of permutation max | Smallest G² reaching p_adj ≤ 0.05 | Distant pairs with G² > 31 (of 231) | Of those, significant |
|---|---:|---:|---:|---:|
| SBS17a vs SBS3_T | 551 | 651 | 45 | 0 |
| SBS7a vs SBS5_C | 358 | 473 | 5 | 0 |
| SBS17b vs SBS3_T | 324 | 360 | 50 | 3 |
| SBS2 vs SBS5_C | 124 | 173 | 1 | 0 |
| SBS1 vs SBS5_C | 112 | none | 0 | 0 |
| SBS2 vs SBS13 | 29 | 43 | 3 | 2 |
| SBS9 vs SBS3_T | 29 | 39 | 0 | 0 |

"Distant" means both offsets at least 5 from the anchor. The threshold tracks how different the trinucleotide spectra are: SBS17b has 62% of its mutations in one stratum, SBS3 is flat; SBS2 and SBS13 share contexts and get a nominal threshold.

Consequences:

- **Power is lost unevenly.** One threshold, set by the shapes most coupled to the trinucleotide, is applied to every shape. In SBS17b vs SBS3_T, pair (−7,−6) has G²_dd = 278 and p_adj = 0.75.
- **"Signature-specific hits sit only at ±3" is not supported.** It is what this threshold would produce regardless.
- **SBS1 vs SBS5_C is not a clean negative control.** Nothing below G² ≈ 112 could have been called.
- **The reported log-odds differences carry the same pooling artefact.**
- **The contrasts with matched spectra are trustworthy as they stand:** SBS2 vs SBS13, SBS9, SBS18 and SBS22 against their baselines.

The mechanism is inferred from the thresholds and the code, not from per-shape permutation output; saving per-shape permutation means would confirm it in one run.

Suggested fix, in order of preference:

1. Make the statistic stratified: sum per-stratum G², or include stratum as a factor in the fitted model.
2. Otherwise reweight or subsample both cohorts to a common trinucleotide mix.
3. In either case standardise each shape by its own permutation distribution (min-P rather than raw max-T), so near-anchor shapes do not set the bar for distant ones.

### 2. A hit is a population-level association, not a contact between two positions

The "pure order-2" statistic is exact for the pooled table. That table mixes trinucleotide classes, tumour types and sub-processes, and a cohort is really "all mutations in channel X of tumours Y" (assignment is by sample and 96-channel posterior ≥ 0.70, so up to 30% belong to other processes). Any subpopulation carrying a sequence feature produces pairwise and three-way terms among all positions of that feature.

SBS17 shows this pattern:

- 149 of the 244 confirmed pairs are SBS17a/b, and bulk inflation is about 2: more than half of all pairs are elevated.
- Adjacent-pair G² is 90–280 across the whole ±15 window, against about 10 for SBS3_T and SBS5_C.
- Order-1 divergence is large at −9 to −6, as large as at −4 to −2.
- The log-odds matrices at (−8,−7) and (+5,+6) are near-identical: AA, TT and CG depleted, CA and TG enriched. The same dinucleotide shift at two unrelated places points to a sequence class, not to position-specific chemistry.

Read this as one or two broad features (for example mutations at a fixed position in a recurring element, or rotational positioning on nucleosomes; both are hypotheses) seen through 149 tests. UV (SBS7a) similarly looks like one upstream pyrimidine-tract feature at −6 to −2.

Suggested steps:

- Count features, not shapes, in any summary.
- Rescan within single trinucleotide classes and single tumour types.
- Condition on the strongest feature and rescan to see what remains.
- Intersect SBS17 sites with annotated elements before interpreting.

### 3. There is a generic floor, and the null gate cannot see it

Pairs (−3,−2) and (+2,+3) are confirmed in 16 and 14 of the 17 cohorts with any hit, including the flat or clock-like ones (SBS5, SBS40, SBS3, SBS1), at pure pairwise divergence of roughly 0.0004–0.004 nats. So "15 cohorts show interactions beyond ±2 bp" mostly counts this floor, and the P5 gate was easier to pass than intended.

Possible sources, not yet separated:

- genuine generic extended-context mutability;
- marginalising over the excluded ±1 positions in a genome with higher-order dependence;
- callability differences between called mutation sites and arbitrary neighbouring sites.

The control-versus-control gate tests whether controls are exchangeable with each other. It never contains a mutated site, so it cannot detect anything that distinguishes mutated sites from controls for non-mechanistic reasons. Use the flat signatures as an empirical floor and report effects relative to it, and rely on a repaired contrast (steer 1) for specificity.

### 4. Replication across the donor split rules out noise, not confounding

Both halves share the caller, reference, masking, control construction and every systematic bias. At 15k–100k mutations per cohort, any systematic difference replicates, so 88.7% says little about mechanism. Evidence for mechanism has to come from specificity:

- a base-pairing pattern in the log-odds matrix;
- position specificity;
- survival in a calibrated contrast;
- dose-response against an independent predictor, such as stem stability for hairpins;
- an independent cohort and caller.

Only the APOBEC hits have several of these today.

### 5. Before the residual audits: fix the scale and the permutation unit

Interaction is scale-dependent. A saturating readout such as PSI turns additive energies into pervasive pairwise terms, and the additive model's R² of 0.19 in the 5′ splice-site pilot suggests much of the flagged epistasis there is of this kind. Audit residuals on the model's own latent scale, or after fitting a global nonlinearity, or the audit reports the scale.

The continuous mode permutes outcomes within strata, which assumes exchangeable residuals. Residuals of rare-event mutation-rate models are strongly heteroscedastic and skewed, so this needs its own real-data null before any "model X misses interaction Y" claim.

## What holds up

- **Test statistics.** The two-sample and factorial IPF fits are the correct likelihood-ratio tests for "no highest-order term", with the right degrees of freedom. The per-order KL decomposition is correct.
- **Single-cohort calibration.** The permutation-max threshold is 30.3–30.9 in all 19 validation cohorts, as expected under a clean null.
- **Tail extrapolation.** The fitted tail is exponential with scale above 2, which is conservative for a chi-square maximum. Adjusted p-values like 1e-200 are extrapolations from 2,000 permutations and are only meaningful as ranks.
- **Control construction.** Strand handling and trinucleotide matching are correct in code. Exact duplicate control windows are 0.0–0.3% of controls.
- **Locked split.** The validation half was used once and the decision rules were not changed after registration.
- **APOBEC.** (−4,+2) with a Watson–Crick pattern survives against the clock-like baseline, the (−4,−3,+2) triple replicates, and SBS2 vs SBS13 runs at a nominal threshold with 6 of 6 downstream pairs replicating. The "UNG/REV1 repair" reading of the latter in the handoff doc is untested.

## Simple code and protocol items that affect results

No arithmetic bug was found in the files read. The items below are choices in code that change what the numbers mean.

- **Factorial runs pool over strata** (`p5_pcawg_report_and_dd.py` passes trinucleotide as the stratum; `run_factorial` in `perm.rs` uses it only for shuffling). This is steer 1.
- **Order-3 confirmation has no direction check.** Order-2 requires log-odds correlation above 0.5 between halves; order-3 requires only a validation p-value (`p5_pcawg_scan.py`).
- **The PCAWG null gate covers orders 1–2 only.** Order-3 calls on PCAWG rest on the earlier chromosome-1 audit.
- **Overlapping windows are not excluded.** Clustered mutations (kataegis, dense UV) can give overlapping foreground windows, and controls can overlap other mutations' windows. Impact not quantified; exact duplicates are rare.
- **Contrast hits are not corrected across the 12 contrasts.** Minor at current hit counts.

## To revisit

- Per-shape permutation diagnostics for the factorial mode, then the repaired contrast results.
- The unread Rust modules, especially `hoeffding.rs` before P6.
- SBS17 and UV feature deconvolution.
- Comparator runs and an independent cohort.

---

# Second pass (2026-11-28, at commit `87426d4`)

Covers the six commits after `94ee460`: the audit response, the P6 and P7 residual audits, the nested k-mer figure, external replication (A1) and the mechanistic follow-ups (A2). Steers are numbered on from the first pass.

**What was reviewed.** Read in full: the `ipf.rs` and `perm.rs` changes, `hoeffding.rs`, `run_continuous`, `p6_mutation_residual_audit.py`, `p6_nested_kmer_skyscraper.py`, `p7_splicing_latent_audit.py`, `a2_mechanistic_doseresponse.py`, and all new results docs and summary JSONs. Three read-only check scripts were run on the cohort files and result tables; nothing in the pipeline was re-run.

**Not reviewed yet.** `p5_audit_followups.py`, `p5_overlap_check.py` and `a1_nonpcawg_extract.py` (results only), most of `a1_nonpcawg_scan.py`, the plotting code, and `count.rs`, `pack.rs`, `eb.rs`.

## Summary

- The factorial fix is correct and does what the response says. Steer 1 is closed.
- The residual audit (continuous mode) now has the same fault the factorial mode had, and its null gate cannot see it. Hit counts from P6 and P7 are not comparable between models.
- The APOBEC "three-body" result is two adjacent stem base pairs. The partner of −3 is +1, which the scan excludes.
- The SBS17 periodic pattern is real and replicates, but "10.3 bp nucleosome phasing, confirmed" is not what the fit shows.
- External replication is strong. It removes caller and cohort artefacts, not those of control construction or signature assignment.

## Status of the first-pass steers

| Steer | Status |
|---|---|
| 1. Factorial contrast | Fixed. The statistic is a common-interaction likelihood-ratio test across strata; the permutation threshold is 28.8–29.6 in every contrast in both cohorts. SBS1 vs SBS5_C is now a real negative control. |
| 2. Features, not contacts | Reporting rule adopted. The SBS17 feature survives removal of homopolymers, repeats and CTCF motifs. Its cause is still open (steer 9). |
| 3. Generic floor | Size confirmed (about 0.0005–0.001 nats). Cause still unknown. The single-trinucleotide "0 pairs" result reflects lower sample size, not a smaller effect. |
| 4. Replication vs confounding | Partly addressed by A1 and A2 (steer 10). |
| 5. Scale and permutation unit | Scale addressed for splicing. The permutation problem is not (steers 6 and 7). |

## Major steers

### 6. The residual audit has the steer-1 fault: fix it before reading hit counts

Continuous mode computes a pooled F statistic and shuffles residuals within predicted-value strata. The shuffle keeps each stratum's mean residual. When a model is miscalibrated on held-out data, those means are non-zero, and the strata are defined by the sequence, so shuffled data still show large F at any position the prediction depends on. The permutation maximum then sets one inflated bar for every shape.

The implied threshold lies between the largest non-significant and the smallest significant F:

| Residuals audited | Order-1 threshold | Order-2 threshold |
|---|---:|---:|
| SBS2, constant model (nominal case) | 3.3–6.2 | 3.6–3.8 |
| SBS2, 9-mer table | above 19.8 (no hits) | 3.4–4.5 |
| SBS7a, 9-mer table | 89–109 | 5.7–6.2 |
| SBS7a, order-1 logistic | 10–29 | 24–28 |
| SBS17b, 9-mer table | 63–72 | 6.2–6.4 |
| MMR, order-1 logistic | 58–116 | 3.6–3.7 |
| Splicing, linear additive | above 3.6 (no hits) | 81–154 |

Consequences:

- **Hit counts cannot be compared between models.** Each model gets its own bar, and worse-calibrated models get a higher one.
- **"0 hits" is not a pass.** The SBS2 9-mer residuals have order-1 F up to 19.8 and SBS7a 11-mer up to 109, both called clean.
- **"The 9-mer cancels −4 to +4" is not shown.** For SBS2 the top residual pair is still (−4,+2), inside the window.
- **The splicing comparison "linear: 1 pair, global-epistasis: 6 pairs" is a threshold effect.** The linear residuals have a pair with F = 81 called non-significant.
- **The null gate cannot detect this.** It simulates outcomes from the model's own predictions, so calibration is perfect by construction. Stratified and unstratified shuffles gave identical false-positive counts in the gate.

The mechanism is inferred from the code and thresholds, as in steer 1; per-shape permutation means would confirm it.

Suggested fix:

1. Stratify the statistic: centre residuals within stratum, or fit stratum as a factor.
2. Add the per-shape min-P output that the factorial mode now has.
3. Add a null gate where the model is wrong in calibration only (for example, predictions passed through a distorted link), and require nominal thresholds there.

### 7. Decide what a residual hit means, then test that

Two issues, both about meaning.

**The test is not on the model's scale.** The audit runs an ANOVA on output-scale residuals. For a nonlinear model this does not test for a missing term on the latent scale. The global-epistasis pairwise model contains every order-1 term and still shows 5 of 9 order-1 residual hits (F = 45 at +6). So an order-2 hit from the same audit cannot be read as a missing pair. The matching test is a score test:

- for a logistic rate model, sums of raw residuals y − p per cell, with variance p(1 − p). This tests for a missing logit-scale term, the same quantity the discrete mode measures;
- for a global-epistasis model, residuals weighted by the slope of the link.

**A window-limited model must leave the out-of-window P5 hits.** That the 9-mer residuals show (−8,−7) in SBS17b restates P5. The informative numbers are the held-out log-losses already in the summaries:

| Cohort | 3-mer | Order-1, ±15 | 9-mer table | 11-mer table | Order-1 + discovery pairs |
|---|---:|---:|---:|---:|---:|
| SBS2 | 0.5623 | 0.5535 | 0.5544 | 0.5550 | 0.5494 |
| SBS7a | 0.5623 | 0.5097 | 0.5044 | 0.5053 | 0.5011 |
| SBS17b | 0.5623 | 0.4742 | 0.4910 | 0.4905 | 0.4498 |

Reading:

- A wide additive model is level with a 9-mer table in SBS2, slightly behind in SBS7a and clearly ahead in SBS17b. Width matters at least as much as saturation.
- The pairs add 0.004 to 0.024 nats per site. That is the practical size of the interaction signal.
- The in-house tables under-fit at this sample size (the 9-mer is worse than the 7-mer for SBS2, the 11-mer worse than the 9-mer in two of three cohorts). Their residual hits mix "cannot represent" with "too little data". Published models will behave differently.
- The last floor of the nested figure fits the pairs the scan found and is then audited by the same scan. That is a closure check. The same holds for the "0/36, 0/84 pass certificate" of the order-3 splicing model.

### 8. The APOBEC three-way hit is a two-base-pair stem; the scan hides the first pair

The docs call (−4,+2) the closing pair of a 3-nt loop and −3 the loop apex, and read the (−4,−3,+2) hit as a three-body effect: T at −3 is preferred only once the stem forms. In the cohort files the preferred base at −3 is the Watson–Crick partner of +1. Odds ratios at −3 when (−4,+2) is paired (nonPCAWG SBS2):

| Context | Partner of +1 | A | C | G | T |
|---|---|---:|---:|---:|---:|
| TCA | T | 0.65 | 1.03 | 0.67 | **1.65** |
| TCC | G | 0.60 | 0.98 | **2.10** | 0.73 |
| TCG | C | 0.39 | **4.80** | 0.27 | 0.56 |
| TCT | A | **1.14** | 1.03 | 0.64 | 1.09 |

PCAWG SBS2 and nonPCAWG SBS13 show the same pattern; SBS5_C shows none. The A2 analysis looked only at TCA, where the partner happens to be T.

So the loop is −2 to 0 with the cytosine at its 3′ end, which is the published APOBEC3A substrate as I recall it. The closing pair is (−3,+1), and (−4,+2) is the second pair. Consequences:

- **The flagship order-3 result is base pairing.** It is the product of two adjacent pairwise contacts, seen as a triple because +1 is fixed within each stratum. It strengthens the hairpin story and removes the "three-body" claim.
- **The stem titration starts one pair late.** Pairing at (−4,+2) has odds ratio 1.72 when (−3,+1) is also paired and 1.15 when it is not. The reported "4-nt loop" series is likewise the second pair.
- **Excluding ±1 costs more than order-1.** Matching makes order-1 at ±1 null by construction, but pairs with one leg at ±1 are still testable. Test them. This is also the first thing to try for the pairs (−3,−2) and (+2,+3), which top nearly every contrast and sit next to the excluded positions.

### 9. SBS17 periodicity: consistent with nucleosome phasing, not measured

What is established: the A/T enrichment profile around SBS17 sites oscillates, replicates in nonPCAWG (r = 0.999), and is shared by SBS17a and SBS28. What is not:

- **The period is not 10.3 bp.** The fit peaks at 11.5 bp (R² = 0.83). At 10.3 it gives 0.61. The 10.3 figure appears in the docs and figure labels but was never estimated.
- **The fit is weak evidence for any period.** The window holds two cycles, and positions within 3 bp of the site are dropped; with them the best R² is 0.54.
- **No nucleosome data were used.** "Confirmed to the base pair" and "reproduces Pich et al." rest on sequence alone.

Call it a hypothesis until SBS17 sites are placed against dyad maps, or against a sequence-based positioning score on a longer window (±75 bp gives seven cycles).

### 10. What the external cohort does and does not add

The nonPCAWG replication (252 of 275 pairs, median log-odds correlation 0.92) rules out one consortium's caller and one set of donors. It shares with PCAWG the signature assignment, reference, repeat mask and control construction, so the generic floor and anything driven by how controls are chosen replicate too.

Two points going forward:

- **Neither held-out set is clean any more.** The PCAWG validation half has now been used for the repaired contrast, the deconvolution, and model audits. The nonPCAWG data were used for exploration in A2. New claims are exploratory unless tested on data not yet opened.
- **SBS2 vs SBS13.** The downstream divergence survives restriction to non-hairpin sites and a single trinucleotide, which is good evidence against the two obvious confounders. The untested one is assignment purity: up to 30% of each cohort belongs to other processes, and those differ between C>T and C>G. Rerun at posterior ≥ 0.95 or in APOBEC-hypermutated tumours only before the "outcome-branching stage" reading.

## What holds up (second pass)

- **Stratified factorial.** Null and alternative models, degrees of freedom and the permutation are right. The stratum-weighted log-odds difference is a reasonable summary.
- **Continuous-mode arithmetic.** The weighted ANOVA in `hoeffding.rs` is correct. The problem in steer 6 is the null, not the statistic.
- **Scale matters in splicing, as predicted.** A monotonic link lifts additive R² from 0.19 to 0.56. The pairwise increment falls from 0.29 to 0.14 and the three-way from 0.13 to 0.03. This is the solid P7 result.
- **Hairpin dose-response.** Monotonic in both cohorts, flat in controls, and stronger once (−3,+1) is counted.
- **MaxEntScan and +2.** The residual structure involving +2 matches how that model factors the GT/GC position. The hit list beyond that is subject to steers 6 and 7.
- **Overlap, order-3 nulls, order-3 direction check, cross-contrast correction.** Done; 9 of 12 triples pass the direction check.

## Simple code and protocol items that affect results (second pass)

- **Continuous mode pools the statistic over strata** (`run_continuous` in `perm.rs`). This is steer 6.
- **`fit_nucleosome_wave` swaps foreground and background** (`a2_mechanistic_doseresponse.py`: `cA_*` is foreground in the order-1 tables, the code treats `cB_*` as foreground). Period and R² are unaffected; the sign is inverted, so the reported "peak offset +4 bp" is the A/T trough.
- **Order-3 factorial is still pooled** in stratified mode. No reported result depends on it yet.
- **More than 64 strata falls back to the pooled statistic** with only a stderr warning. Make it an error, or record it in the summary.
- **The A1 denominator differs from P5.** A1 counts pairs with adjusted p ≤ 0.05 in both PCAWG halves (275, no direction check); P5 confirmed 244. Use one definition.
- **Stale text.** The handoff and roadmap say all first-pass steers are closed and both residual null gates pass; steer 5 is open in the sense of steer 6.

## To revisit (second pass)

- Stratified continuous statistic, then the P6 and P7 tables again.
- Pairs with a leg at ±1, in all cohorts.
- SBS17 against nucleosome positions.
- Published-model audits (A3, A4, B2) once the residual test is a score test.
- `count.rs`, `pack.rs`, `eb.rs` and the two unread P5 follow-up scripts.

---

# Third pass (2026-11-29, at commit `81e0b75`)

Covers the three commits after `87426d4`: the second-pass response (stratified score test, `--matched-offsets`, the steer 8–10 reruns), the SpliceAI and MaxEntScan audit (B1–B2), the Baymer and Roulette germline audit (A3) and the comparator and three-locus splicing work (A4). Steers are numbered on from the second pass.

**What was reviewed.** Read in full: the rewritten `run_continuous`, the `hoeffding.rs`, `count.rs` and `main.rs` changes, `b2_spliceai_audit.py`, `a3_germline_chr22_audit.py`, `a4_published_comparators.py`, the response and the three new results docs. Two read-only check scripts were run on the cached score tables and cohort files; nothing in the pipeline was re-run.

**Not reviewed yet.** `second_pass_closure.py` (header and the period scan only), `b1_build_splicing_datasets.py` (decoy selection only), `b2_wong_deepdive.py`, `spliceai_torch.py`, the new CLI tests, the P6 and P7 script changes, the plotting code, `pack.rs`, `eb.rs`.

## Summary

- The second-pass fixes are real. Steers 6 to 10 are closed or correctly re-scoped.
- The audit now has two blind sides that the null gate cannot see. A clean result can mean no power, and a hit can be the audited model's own fitting noise.
- The SpliceAI "zero blind spots" result is the first kind. The test there has about 3% of the information it has for a constant model.
- The in-window hits on in-house models are the second kind. A 50/50 split doubles the expected statistic for terms the model already contains.
- The Baymer series on germline data is the cleanest demonstration of the method so far.
- Two splicing claims do not survive a look at the data: the SpliceAI "GC collapse", and replication of the order-3 result across three loci.

## Status of the second-pass steers

| Steer | Status |
|---|---|
| 6. Pooled statistic in continuous mode | Fixed. Residuals are centred within stratum and the statistic is a score test with a dispersion denominator. The bar is nominal (3.5–4.0 at order 1) wherever predictions are mid-range: P6 and A3. It is not nominal for sharp classifiers (steer 11). |
| 7. Test on the model's scale | Fixed. With latent-scale scores the global-epistasis pairwise model shows 0 of 9 order-1 hits, where it showed 5 before. |
| 8. APOBEC closing pair | Closed. (−3,+1) is now tested and ranks second in nonPCAWG SBS2. A single closing pair has no effect on its own (0.99×); the series then rises from 1.55× at two pairs to 4.1× at five or more, and is flat in the control. |
| 9. SBS17 period | Period now measured: 10.29 bp on ±16 to ±75 bp in SBS17b and SBS17a (R² 0.75 and 0.77), absent in the SBS3 control. The foreground/background swap is fixed. The link to nucleosomes is still untested, as the response says. |
| 10. Assignment purity | Closed. The SBS2 vs SBS13 difference at (+2,+3) survives posterior ≥ 0.95 in hypermutated tumours, a single trinucleotide and non-hairpin sites. The point about used-up held-out sets stands. |

## Major steers

### 11. A clean audit means something only where the test has power

The score test weights each site by p(1 − p). A model that is nearly always right leaves almost no weight. On held-out chr9:

| Model | Total weight, 5′SS | Total weight, 3′SS | Sites with 0.05 < p < 0.95 |
|---|---:|---:|---:|
| Constant | 5,446 | 5,482 | all (about 29,000) |
| MaxEntScan | 1,262 | 1,540 | 8,147 / 9,310 |
| SpliceAI | 166 | 122 | 949 / 672 |

For SpliceAI:

- 43 (5′SS) and 49 (3′SS) of the 64 strata sit entirely at the weight floor;
- two strata hold 76–83% of the information;
- ten sites carry 76–90% of the squared residuals.

That is the information of about 500–650 coin flips, spread over 703 pairs of 16 cells each. "0/38, 0/703, 0/220" is what any model would get there, including one with large local errors on the few sites it gets wrong. It is not a certificate.

Related: the bar is not the same for every model, contrary to the response. The order-1 80% threshold is 4.2 for the constant model, 2.4 for MaxEntScan and 18 for SpliceAI. The denominator averages squared Pearson residuals over sites; the numerator weights them by p(1 − p). When the two disagree, the statistic is rescaled (I get ratios of 0.59 and 4.7, which reproduce 2.4 and 18). The permutation absorbs the rescaling, so the calls stay valid, but F values and thresholds cannot be compared between models.

Suggested fix:

1. Report total weight next to every hit count, and refuse to call a model clean below some minimum.
2. Add a planted-effect check to the gate: put a known pair effect into simulated outcomes and report how often it is found. A gate that only counts false positives passes a test with no power.
3. For SpliceAI, use a benchmark where it is not near-perfect: hard decoys (high-scoring non-sites), all five test chromosomes, or quantitative usage as the outcome.

### 12. Held-out audits count the model's own fitting noise as signal

The permutation treats the model's predictions as fixed. They carry training error, and on held-out data that error looks like a real pattern in the residuals. For a term the model already contains, the expected statistic is 1 + n_test / n_train, not 1.

Check: a saturated ±2 bp table fitted on one part of a nonPCAWG cohort, with the in-window order-1 and pair statistics computed on the rest (40 random splits):

| Split (train:test) | SBS17b | SBS2 | SBS7a | Theory |
|---|---:|---:|---:|---:|
| 50:50 | 1.8–1.9 | 1.8–2.2 | 1.6–2.6 | 2.0 |
| 90:10 | 0.95–1.06 | 0.89–1.12 | 0.98–1.12 | 1.11 |

Where this bites:

- **A4 "home regime" hits.** The saturated ±2 bp table shows 1–2 of 2 order-1 hits inside its own window; the independent-position model shows 1–3 of 28. These are fitting noise, not misfit.
- **The top floor of the nested figure.** It is trained on the discovery half and audited on the equal-sized validation half. Its 4–5 order-1 and 3–11 order-2 hits at F ≈ 5 are what a doubled statistic gives.
- **Any in-house model on an equal split.** Hits near the bar in directions the model has are not evidence.

Published models trained on far more data than they are audited on (Baymer, Roulette, MaxEntScan, SpliceAI) are not affected. P7 is mildly affected (24,405 train, 6,078 test: factor 1.25).

The null gate cannot see this either: it uses a fixed prediction vector. Fix: audit on a small fraction of the training size, or add the training-variance term to the test, and make the gate fit the model on simulated training data.

### 13. Residual hits on published models: features of the comparison, with small effects

Steer 2 applies to the new audits.

**Splice sites.** Decoys are random in-gene GT or AG positions, so they are mostly intronic on both sides. Real 5′ sites have an exon upstream. The MaxEntScan order-1 hits at −18 to −4 are then exon-versus-intron composition at least as much as "splicing enhancers". The 3′ hits just upstream of −20 fit the branchpoint region and are more specific, but the same caveat holds for +5.

**Germline.** The Baymer series is the best result in the repo for the method: thresholds are nominal, power is high, and hits fall steadily from 3-mer to 9-mer. Three cautions on the Roulette comparison:

- **Effect sizes.** The distal hits "in both models" are 0.02–0.05 on the logit scale, 2–5% of the rate. I checked whether they are base composition by adding the GC fraction of the outer window as a covariate; they are not removed. The cause is open. Cases are called rare variants, so context-dependent calling and filtering sit in the residual alongside mutation.
- **Roulette's distributed rates are coarse.** The rate column has 59–100 distinct values per mutation class, about 10% apart, against 54,000 for the Baymer 9-mer. Residuals of a few percent are within that rounding. The strongest Roulette hits in A>G and C>G are at ±3, inside its own 7-mer, which the "±4 bp ring" reading in the doc passes over.
- **Roulette is not held out.** As I recall it was fitted genome-wide on gnomAD, which includes chr22 and most 1000 Genomes samples. Baymer's odd-chromosome fit is held out. The gap is unlikely to matter much for a model this small, but the two are not on equal terms.

The CpG result (Roulette 0.62 against 0.56 AUROC, residuals clean) is solid and has an obvious cause in methylation.

### 14. Zero-shot SpliceAI on the splicing assay: two readings to drop

**"Non-canonical GC collapse" is the noise floor.** Among held-out GC variants only 0.6% exceed 10% inclusion, and the outcome variance is 0.09 against 0.41 for GT. A pairwise model trained on the assay itself reaches R² 0.05–0.13 on the GC half (my quick ridge fit with a free link). SpliceAI's 0.063 is what there is to explain.

**On GT, SpliceAI does not fail.** Its zero-shot R² of 0.774 is level with a pairwise model trained on the assay (0.745 by the same quick fit; P7's own pairwise model has 0.707 over all variants). The audit finds hits because it has power here, and what it finds is that assay and model disagree on single-position effects at 6 of 7 positions. With order-1 off, order-2 hits through a one-dimensional link are not evidence about "U1 duplex stacking". They also include everything specific to the minigene assay.

So the "two-regime" headline (certified on the genome, fails on mutagenesis) is a low-power pass (steer 11) set against a high-power comparison with a different measurement.

### 15. The three-locus replication rests on one locus, and it is the P7 locus

- **BRCA2** is the same exon as the P7 data. Agreement there is a second processing of one experiment.
- **SMN1.** 17% of values are at the clip floor (PSI ≤ 0.01%) and 61% below 1%. A link adds nothing to the additive model (R² 0.203 linear, 0.206 with link; 0.203 by my free-link check), so the model audited is in effect linear on log-clipped data. The 17 of 56 order-3 hits are what a mostly-floor outcome leaves after a pairwise fit, not "genuine U1 cooperativity".
- **IKBKAP.** 26% at the floor, 99% below 1%. The pairwise fit fell back: its R² (0.1992) equals the linear pairwise fit and is below the additive model (0.330).
- **Cross-locus "pairwise grammar is conserved" (0 of 28).** This is a null result from predictors with R² 0.2–0.43 and 7 of 8 order-1 terms off. Steer 11 applies.

Before reading interactions from these loci, model the floor (a count-based or censored likelihood on the read counts), then repeat.

## What holds up (third pass)

- **Stratified score test.** The centring, weights and permutation in `run_continuous` do what the response says. I reproduced the Roulette A>G order-1 statistics independently (22.7, 11.3, 7.2 against the reported 23.4, 11.6, 7.4).
- **Baymer 3-mer to 9-mer on germline.** Monotone, nominal thresholds, held out by chromosome.
- **Roulette on CpG transitions.**
- **APOBEC stem series from the true closing pair, SBS17 period, SBS2 vs SBS13 at high purity.** As in the status table.
- **MaxEntScan order-3 inside its window.** 100 of 220 triples for the constant model, 0 for MaxEntScan, at adequate power.

## Simple code and protocol items that affect results (third pass)

- **B2 quotes a P7 pairwise R² of 0.878** as the reference for SpliceAI. The P7 results file has 0.707, and no results file contains 0.878.
- **"85–95% of pairs lie outside ±2 bp"** (A4). 429 of the 434 tested pairs (98.8%) are outside, so the figure is below chance. The share of G² (51–93%) is the meaningful number.
- **A4 comparators are stand-ins.** A smoothed ±2 bp table, an L2 logistic model and ridge regressions, not `mutation_motif`, `pmsignature` or `vcregression`. Fine as sanity controls; the docs call them the published tools.
- **IKBKAP pairwise fit falls back to the linear fit** (see steer 15) and is still audited and tabulated.
- **Order-3 factorial is still pooled** in stratified mode (carried over).
- **Roadmap.** "All steers 1–10 closed" is close to true. Steer 3 (the generic floor) is still unexplained.

## To revisit (third pass)

- Power reporting and a planted-effect gate, then the SpliceAI audit on a harder benchmark.
- Fitting-noise correction, then the nested figure and A4 again.
- Three-locus data with a floor-aware likelihood.
- Roulette's training domain and rate binning, which I stated from memory.
- `b2_wong_deepdive.py`, `spliceai_torch.py`, the rest of `second_pass_closure.py`, `pack.rs`, `eb.rs`.

---

# Fourth pass (2026-11-29, at commit `b3ad0c0`)

## What was reviewed

- `docs/THIRD_PASS_AUDIT_RESPONSE.md` and the one commit since the third pass: the hard-decoy SpliceAI benchmark, the 90:10 nested figure and A4 rerun, the SMN1 floor diagnostic, stratified order-3 factorial, and the rewritten A3 / A4 / B2 results documents.
- I ran one read-only check on the cached hard-decoy tables. Nothing in the pipeline was re-run.

**Not reviewed:** the body of `ipf_stratified_dd_order3` beyond its set-up and call sites, `viz_skyscraper.py`, and the items still listed under "To revisit (third pass)".

## Summary

The third-pass response is sound. Steers 11, 13, 14 and 15 are closed, and the results documents now say what the calculations support. Steer 12 is reduced, not removed: the new refit null gate fails its own threshold at order 1.

The main risk before publication is no longer in the calculations. It is that the roadmap, which is the plan the figures and manuscript are assembled from, still carries the claims the results documents have withdrawn.

## Status of the third-pass steers

| Steer | Status | Comment |
|---|---|---|
| 11 Power | Closed | Total weight is reported, and the planted-effect gate states what a clean audit excludes: a single-pair odds ratio of about 3.3 (95% power at 5′ sites, 60% at 3′ sites), nothing smaller. My check of the new benchmark is below. |
| 12 Fitting noise | Reduced | 90:10 takes the expected inflation from 2.0 to 1.11. The top floor of the nested figure is now 0 or 1 hits. See steer 17. |
| 13 Comparison features | Closed | Caveats are in A3 and B2. The 3′ branchpoint hits (−25 to −21) survive on the hard decoys, where both classes are intronic upstream, so that one is not a composition artefact. |
| 14 Assay readings | Closed | Both readings withdrawn; the 0.878 reference is corrected to 0.707. |
| 15 Three loci | Closed | Replication claim withdrawn. See the SMN1 item below. |

**Check of the hard-decoy SpliceAI benchmark.** The shared-domain construction is correct: the same sequence-only filter is applied to real sites and decoys, so it cannot create the artefact he found with the first, asymmetric filter. Two things I checked on the audit chromosomes:

- **Information is no longer concentrated.** The ten largest residuals carry 4% of the squared residual (76–90% on the old chr9 benchmark); 316 (5′) and 356 (3′) sites have a residual above 0.5.
- **Label noise is small.** Decoys are sites absent from the MANE transcript, so some are real splice sites of other transcripts. Of the decoys SpliceAI scores above 0.5, 17 of 79 (5′) and 7 of 46 (3′) are annotated splice sites in another GENCODE transcript. They account for 5% and 2% of all squared residual. Worth one sentence in the methods; it does not change the result.

## Major steers

### 16. The roadmap still carries the withdrawn claims, and the paper is built from it

`docs/ROADMAP.md` changed in one row this round (C2). Its "done" rows and its figure and table plan still state:

- **A3:** "orthogonal blind spots", Roulette "leaks the ±4 bp 9-mer ring". A3 now says these residuals include positions inside Roulette's own window and are within its rate rounding.
- **A4:** "85.0%–95.1% of pairs" outside ±2 bp, "17/56 order-3 triples" on SMN1, cross-locus "conserving pairwise grammar". All three are withdrawn in the A4 document.
- **B2:** SpliceAI "passes with 0/38, 0/703", "GC collapses", "U1-snRNA duplex-stacking epistasis". All withdrawn in the B2 document.
- **Current state:** SBS17 "deconvolved as nucleosome minor-groove rotational phasing". The period is measured; the nucleosome link is still untested (steer 9).
- **Figure and table plan:** "APOBEC contact map" (steer 2: hits are associations, not contacts), "10.3-bp nucleosome wave", and "Table 4: Residual-completeness certificates" (steer 11: a clean audit is a power-bounded statement).

Update the roadmap rows and the D1–D3 plan to match the results documents before the figures are frozen. Otherwise these claims return through the manuscript.

### 17. The refit null gate fails at order 1, and hit counts still move with sample size

**The gate.** Refitting the model inside the null loop is the right test for fitting noise. Its result for SBS17b is 5 false-positive runs of 20 at order 1. Every other gate in the repository passes at 3 of 20 or fewer; this one is recorded as closed. With a 1.11 inflation I would expect a family-wise rate near 10% (my estimate, not measured), so 5 of 20 is on the high side of plausible. Two further points:

- **Pair selection is outside the loop.** The pairs entering the model are chosen once on the real training data; the gate refits coefficients only.
- **The gate numbers in the summary file are typed in.** `p6_nested_kmer_skyscraper.py` has a `--skip-refit-gate` branch that writes hard-coded gate results, and the committed JSON matches that branch's rounding. The numbers may well come from a real earlier run, but the file is not that run's output.

What this means for the figure: "0 or 1 hits on the top floor" is consistent with the refit null, and the single SBS17b hits should not be discussed. For any audit of a model fitted in-house, the refit null (a parametric bootstrap) is the calibration to use, in place of the permutation null.

**Counts depend on sample size.** Moving A4 from an 80,000-site audit set to about 21,600 cut the ±2 bp model's order-2 hits on SBS17b from 53 to 13 and the independent-position model's from 51 to 16. The model classes did not change. Hit counts are the height of every bar in the planned figures, so each count needs its total weight beside it, and comparisons between panels need an effect-size measure (share of residual deviance, or log-odds per hit).

### 18. Freeze the analysis, then confirm the headline claims once on unused data

Every split in the repository has now been used, and this round added choices made after seeing results (the decoy domain bounds, the 1% PSI cut, the split ratio). The response acknowledges this. For the paper, that makes the current results exploratory unless something is confirmed on data the pipeline has not touched. The cheapest candidate:

- **Germline:** Baymer is trained on odd chromosomes and A3 used chr22 only. The other even chromosomes are held out and unused. Running the frozen A3 pipeline on two of them would confirm the 3-mer to 9-mer series, which is the cleanest result in the project.

For the somatic and splicing tracks I do not see unused data in the repository. Say so in the paper and describe those analyses as exploratory with external replication (nonPCAWG), which is accurate.

## What holds up (fourth pass)

- **SpliceAI on hard decoys.** Clean at orders 1 and 2 on four held-out chromosomes, with the power bound stated.
- **MaxEntScan 3′ branchpoint residuals.** Reproduced on a second benchmark with matched intronic context.
- **A4 home-regime controls at 90:10.** The ±2 bp model clears its own window at order 2 on all four signatures, as steer 12 predicted.
- **Stratified order-3 factorial.** Wired through observation and permutation in `run_factorial`; I did not read the fitting loop in full.

## Simple code and protocol items that affect results (fourth pass)

- **SMN1 "active regime" is selected on the outcome.** Keeping variants with PSI ≥ 1% truncates the response in both training and test. It shows the floor matters (14 order-3 hits fall to 5), which is the point he makes. The remaining 5 are not interpretable either; do not carry them into a figure.
- **SpliceAI "all sites" rows.** Thresholds there are 1.4 (5′) and 9.6 (3′), not nominal, and the 3′ row has one hit at −35. The boundary-subset rows (thresholds near 4) are the ones to cite, as the document does.
- **MaxEntScan 5′ hits on hard decoys** (34 of 38, 120 of 703) keep the exon-versus-intron caveat: 90% of decoys are intronic.

## To revisit (fourth pass)

- Roadmap and figure plan after they are brought in line with the results documents.
- Refit null with pair selection inside the loop, and with more than 20 replicates.
- The confirmation run on unused even chromosomes, if done.
- The manuscript draft itself, once it exists; the unread modules listed in earlier passes.

---

# Fifth pass (2026-11-29, at commit `04b0ff2`)

## What was reviewed

- `docs/FOURTH_PASS_AUDIT_RESPONSE.md` and the one commit since the fourth pass: the roadmap rewrite, the refit bootstrap in `p6_nested_kmer_skyscraper.py`, and the confirmation run `a3_confirm_even_chroms.py` with its results file.
- I ran one read-only check: chr22 rebuilt with the confirmation run's control sampler, audited for the 9-mer model. Nothing in the pipeline was re-run.

**Not reviewed:** the re-rendered figure, and the modules listed as unread in earlier passes.

## Summary

Steers 16, 17 and 18 are closed. No issue in the calculations now stands in the way of drafting. What remains is one reporting gap in the confirmation table (below), the long-standing open items, and the material that does not exist yet (manuscript, final figures, the planned benchmarks against the published tools).

## Status of the fourth-pass steers

| Steer | Status | Comment |
|---|---|---|
| 16 Roadmap | Closed | The done rows, current state and figure and table plan now match the results documents. |
| 17 Refit null | Closed | The bootstrap simulates training and test outcomes, reselects pairs and refits on every replicate, and the summary file is written by the run. Top-floor maxima sit inside the bootstrap null (SBS2 p = 0.44 and 0.56; SBS17b p = 0.10 and 0.12). The permutation null on the same replicates gives 3 of 40 and 2 of 40, so the earlier 5 of 20 was on the unlucky side. Each floor now carries total weight and log-likelihood gain. |
| 18 Confirmation | Closed, with the gap below | The chr20 and chr18 files were downloaded after the fourth pass was written. AUROC and log-likelihood gain rise at every step of the 3-mer to 9-mer series in all 16 class-by-chromosome cases, and match chr22 closely (A>G 9-mer AUROC 0.662, 0.662, 0.663). |

## Major steer

### 19. The confirmation table leaves out order 1, where chr18 does not confirm

The table in A3 section 3 shows AUROC, log-likelihood and order-2 counts. Order-1 counts are in the results file and not in the table. They matter:

| Class, 9-mer model | chr22 | chr20 | chr18 |
|---|---|---|---|
| A>C: order 1 / order 2 hits | 1 / 0 | 3 / 0 | 16 / 12 |
| A>C: order-1 hits, 3-mer to 9-mer | 6, 4, 2, 1 | 8, 8, 4, 3 | 16, 15, 17, 16 |
| C>T non-CpG: order-1 hits, 3-mer to 9-mer | 10, 5, 4, 2 | 12, 13, 12, 11 | 13, 15, 15, 15 |

- **Order-1 residuals do not fall with k on chr18,** and barely fall on chr20 for C>T. The "ring-by-ring collapse" holds for order 2 and for the fit statistics, not for order 1.
- **A>C on chr18 is an outlier.** Its order-2 maximum goes up from the 7-mer to the 9-mer (11.0 to 12.4), and the note that counts "scale cleanly with total weight" does not cover it: chr18 has 1.6 times the weight of chr20 and goes from 0 to 12 order-2 hits.
- **"16 of 16 monotone" is true for AUROC and log-likelihood.** For order-2 counts it is nearly true (chr18 CpG goes 19 to 20 between the 5-mer and 7-mer).

I do not know the cause. Order-1 hits spread across most of the ±10 window point to a regional difference between variant sites and controls on that chromosome arm, not a sequence-context effect, but I have not tested that. Before this table goes in a figure: add the order-1 column, and look at where on chr18 the A>C residual comes from (a per-megabase split of the residual would show it).

**One deviation from "exact frozen pipeline", checked and immaterial.** On chr22 the controls came from Roulette's callable sites. On chr20 and chr18 there is no Roulette file, so controls are any unmasked non-polymorphic site. I rebuilt chr22 with the new sampler: the 9-mer model gives 1 / 0 hits for A>C (1 / 0 originally), 10 / 3 for A>G (7 / 4), 4 / 1 for C>T non-CpG (2 / 0), 3 / 0 for A>T (3 / 1). The sampler does not explain chr18. State the difference in the methods.

## Still open from earlier passes

- **Steer 3, the generic floor.** Unexplained and acknowledged. It needs a paragraph in the limitations, since every discovery-mode hit count sits on top of it.
- **Steer 9, SBS17 period.** Measured; the link to nucleosome position is a hypothesis. The roadmap now says so.
- **Somatic and splicing tracks.** Exploratory with external replication, as now stated.
- **Comparators.** In-house model classes; the benchmarks against the published tools are planned.

## To revisit (fifth pass)

- A3 section 3 with order 1 added and the chr18 A>C residual located.
- The manuscript draft and final figures when they exist. That is where the next pass is most useful: checking each sentence and panel against the results documents.
- Unread modules: `pack.rs`, `eb.rs`, `spliceai_torch.py`, `b2_wong_deepdive.py`, most of `second_pass_closure.py`, the fitting loop of `ipf_stratified_dd_order3`.

---

# Sixth pass (2026-11-29, at commit `284bb02`)

## What was reviewed

- `docs/FIFTH_PASS_AUDIT_RESPONSE.md`, `benchmarks/a3_chr18_diagnostic.py` (read in full) and its results file, and the changes to A3 section 3 and the roadmap. I checked the quoted numbers against the results file. Nothing was re-run.

## Summary

Steer 19 is closed. No major steer is open, and nothing in the calculations stands in the way of drafting. Three wording points on the new diagnostic are below; none needs a rerun.

## Status of steer 19

- **Table.** Order 1 is now shown, and the text says what confirms (fit statistics in all 16 cases, order-2 collapse) and what does not (order 1 on chr18, A>C on chr18).
- **Localisation.** The diagnostic does what I asked for and the numbers match the file. The chr18 A>C residual is regional: per-megabase residuals track megabase GC (correlation −0.73), four megabases at 65–68 and 71–72 Mb have 30–34% variant fraction against 25% predicted, and the 11 high-GC megabases give 1 order-1 hit and 0 order-2 hits, the same as chr22.
- **Reading.** A sequence-only model has no regional term, so nearby bases stand in for the region. This is steers 2 and 7 again, shown on real data: an order-1 residual hit can be a proxy for something that is not sequence context. It is a useful result for the paper in that form.

## Wording points on the diagnostic

- **"Late-replicating" is not measured.** The repository has no replication-timing data; the measured quantity is megabase GC. Say "GC-poor megabase domains" and give replication timing as a possible cause.
- **Biological or technical is not distinguished.** The excess is in rare variants (allele count 1 or 2) from one call set, and concentrated in one trinucleotide class. "A genuine failure mode of stationary sequence-only models" assumes the excess is a real mutation-rate difference. A regional calling or filtering difference would look the same here. State both.
- **The "10-kb callability filter" is not a callability filter.** It keeps 10-kb bins containing at least one variant of the class and retains 99.4–100% of sites, so it tests nothing. The chr22 rebuild is the check that the sampler does not matter; cite that alone.

## Simple items

- **Counts move with the permutation seed.** chr18 A>C at the 9-mer gives 12 order-2 hits in the confirmation file and 15 in the diagnostic, on the same data. Quote one run, and treat differences of a few hits as noise.
- **The GC thresholds (0.36, 0.41) and the |z| > 5 cut were chosen after seeing the data.** Section 3.1 is exploratory; the confirmation claim rests on section 3 only.

## Before publication

Open items are now all of the framing kind, and the response commits to each: the generic floor (steer 3) in limitations, the SBS17 nucleosome link as a hypothesis, the somatic and splicing tracks as exploratory, the comparators as model classes.

Not yet reviewed, in order of how much it matters:

1. The manuscript and final figures, which do not exist yet. The next pass should check each claim and panel against the results documents.
2. The planned benchmarks against the published tools.
3. Modules never read: `pack.rs`, `eb.rs`, `spliceai_torch.py`, `b2_wong_deepdive.py`, most of `second_pass_closure.py`, the fitting loop of `ipf_stratified_dd_order3`.

---

# Seventh pass (2026-11-30, at commit `b9c7d7b`)

Covers the six code areas that earlier passes listed as never read. Steer numbering would continue from 20; this pass adds none.

## What was reviewed

- Read in full: `rust/src/pack.rs`, `rust/src/eb.rs`, `python/spliceai_torch.py`, `benchmarks/b2_wong_deepdive.py`, `benchmarks/second_pass_closure.py`, and `ipf_stratified_dd_order3` with its step function `ipf_step_2264` in `rust/src/ipf.rs`.
- Followed far enough to know how each is used: the callers in `perm.rs`, `count.rs` and `io.rs`; the scoring calls in `b2_spliceai_audit.py` and `b2_hard_decoy_5chrom.py`; the helper functions the Wong script imports; every `factorial` call in `benchmarks/`; the parts of `export_paper_assets.py` and `python/paper_figs/fig3_apobec.py` that read the closure and Wong outputs; and the matching sentences in `paper/manuscript.tex`.
- Checks run, all read-only with output outside the repository:
  1. `cargo test --release --locked --offline` with the build directory outside the repository: 10 unit tests and 3 CLI tests pass; `Cargo.lock` unchanged.
  2. A numpy re-implementation of `ipf_stratified_dd_order2` and `_order3`, compared with the Rust unit-test table, with the release binary on a simulated data set (`--max-order 3`), and with a long-run reference on the nonPCAWG SBS2 and SBS13 cohort files.
  3. 240 cached chr7 SpliceAI scores recomputed from single centred 10,001-bp windows.
  4. Numbers in `second_pass_closure.json`, `b2_wong_deepdive.json`, `b2_summary.json`, `a2_summary.json` and the two paper-asset summaries compared with the manuscript.
- Nothing in the pipeline was re-run.

## Not reviewed

- `spliceai_torch.py` was not compared with the reference Keras implementation: no environment here has TensorFlow. The architecture I checked it against (four stages of four residual units, kernels 11, 11, 21, 41, dilations 1, 4, 10, 25, skip connections after the input and each stage, 5,000-bp crop, output order neither/acceptor/donor, donor labelled at the last exon base and acceptor at the first) is from memory of the published model.
- The rest of `export_paper_assets.py`, the figure code beyond the lines named above, and the manuscript as a whole. The manuscript now exists; the sentence-by-sentence check proposed in the fifth pass has not been done.
- `b1_build_splicing_datasets.py` beyond decoy selection, and `a1_nonpcawg_extract.py`, which `second_pass_closure.py` imports its FASTA loader and lookup tables from.

## Summary

- No calculation fault in any of the six areas. Four are clean and need no action.
- The order-3 stratified contrast does what its order-2 sibling does, and the Rust output matches an independent implementation to 5 × 10⁻⁹. No reported result depends on it: every contrast in the repository runs at order 2.
- The two findings are about which script's numbers reached the manuscript. `second_pass_closure.py` produced the corrected APOBEC series and the high-purity SBS2 versus SBS13 restrictions that closed steers 8 and 10. The manuscript uses the earlier A2 numbers for the stem-length panel and for one of the three restriction rungs.
- Nothing here changes a significance call.

## What depends on each area

| Area | Reported results that depend on it |
|---|---|
| `pack.rs` | Everything computed by the Rust core. The two-word path (windows longer than 32) carries the germline audits (40 positions) and the splice-site audits (40 positions). |
| `eb.rs` | None. The shrunken effect sizes are written to the output tables and copied into the P5 candidate records, but no script ranks, filters or plots on them, and the manuscript does not mention them. |
| `spliceai_torch.py` | Every SpliceAI number: the chr9 weights, the hard-decoy audit (0/37, 0/666, 1/38, 0/703), the planted-effect bound, and the Wong assay R² and hit counts. |
| `b2_wong_deepdive.py` | The Wong table and null-gate row in `B2_SPLICEAI_RESULTS.md`. The manuscript's Wong numbers are recomputed in `export_paper_assets.py` with the same link fits and agree (below). |
| `second_pass_closure.py` | The closures of steers 8, 9 and 10; the manuscript's P ≥ 0.95 and no-hairpin SBS2 versus SBS13 figures (G² 1,010.0 and 458.6); the ±75 bp profiles behind the periodicity panel. |
| `ipf_stratified_dd_order3` | None. `p5_pcawg_report_and_dd.py`, `p5_audit_followups.py` and `export_paper_assets.py` pass `--max-order 2`; `a1_nonpcawg_scan.py`, `a2_mechanistic_doseresponse.py` and `second_pass_closure.py` use the default, which is 2. The order-3 tables in the results folders are all from single-cohort scans. |

## What holds up (seventh pass)

- **`pack.rs`.** Base codes, bit positions, the two-word split at position 32, the masks, and the row-major cell index (4a + b, 16a + 4b + c) are consistent with every extraction in `count.rs`, including the two-word and ambiguous-base paths. Lower case and U are read as bases. The unit test covers pairs and triples straddling the word boundary and passes. Ambiguous bases drop a sequence from the shapes that touch them, not from the whole scan as the methods text says; the cohort files contain none, so this changes nothing.
- **`eb.rs`.** The null mean and variance used for shrinkage are right for a chi-square statistic and for a partial R². Unused by any result.
- **`spliceai_torch.py`.** Layer order, weight transposition, batch-norm constants, crop, softmax, channel order, one-hot encoding and the plain average of the five models' probabilities match the published model as I recall it. The weight loader asserts every array shape, which would catch a skip convolution loaded into a residual slot. Chunked whole-gene scoring is exact because each chunk carries its own 5,000 bp on both sides. Callers reverse-complement minus-strand genes before scoring and read the donor channel at the last exon base and the acceptor channel at the first. Checked three ways:
  - 240 cached chr7 scores (positives in and out of the final partial chunk, and decoys) recomputed from single centred windows agree to 2.6 × 10⁻⁴;
  - mean score of real sites is the same on both strands (5′: 0.908 and 0.904; 3′: 0.910 and 0.903), and the other splice channel is below 0.001 at real sites;
  - 94% of real sites score above 0.5 against 0.04–0.08% of decoys, which a mis-wired network would not produce.
- **`b2_wong_deepdive.py`.** Links are fitted on the 2,000 calibration variants only and evaluated on the 6,078 test variants; the GT and GC subsets are split on sequence, not outcome; +2 is read from the right column; the score and weight (link slope times residual, slope squared) are the latent-scale test from steer 7. The JSON matches the script. The manuscript's recomputation agrees: R² 0.774 (GT) and 0.063 (GC) for SpliceAI, 6 of 7 positions and 7 of 21 pairs; MaxEntScan 4 of 7 and 3 of 21. Fitting the link on the subset or on all variants gives the same GT figure (0.7742 against 0.7737).
- **`second_pass_closure.py`.** Strand orientation, reverse-complement control windows, trinucleotide matching, the posterior calculation and the Watson–Crick stem count are right. The stem series, the P ≥ 0.95 contrast figures and the null runs in the JSON match what the third pass and the response quote (nonPCAWG SBS2: 0.99× at one pair, 1.55× at two, 4.13× at five or more; 49 tumours; 0 false calls in 7 null cohorts). The docstring says tumours need at least 50% APOBEC load; the code and the response say 40%.
- **`ipf_stratified_dd_order3`.** The null model fits the five per-stratum four-way margins, the alternative adds the margin pooled over strata, and the statistic is 2·Σ μ1·ln(μ1/μ0), with 27 degrees of freedom. This is the order-2 construction one order up. Strata with an empty condition-by-group cell are dropped, as at order 2. Checked:
  - the unit-test table gives 1.9 × 10⁻¹² in my implementation (the test requires below 10⁻⁸);
  - on a simulated data set (three strata, six positions, a planted condition-specific triple) run through the release binary, all 20 triples agree with my implementation to 5 × 10⁻⁹, as do the 15 pairs and the reported minimum expected count; the planted triple has G² = 296;
  - on the real SBS2 versus SBS13 data my order-2 implementation reproduces the results file (838.46 at (+2,+3), 7.97 at (−4,+2)).
- **Iteration caps.** Observed statistics are fitted with up to 50 iterations and permutation statistics with up to 24, at looser tolerance. I checked whether the shorter fit biases the permutation threshold, against a 1,500–3,000-iteration reference on the SBS2 versus SBS13 data and four relabelled copies. At order 2 both settings agree with the reference to 3 × 10⁻⁷ over all 378 pairs. At order 3 (203 of 3,276 triples sampled) the fits do not reach their tolerance within the cap, but the statistic is within 0.05 of the reference at 50 iterations and within 0.12 (0.6%) at 24, with a mean shift below 0.001, against G² values of 25–58. Immaterial. The methods text states a tolerance of 10⁻¹⁰, which the code does not use; give the actual settings.

## Simple code and protocol items that affect results (seventh pass)

- **The stem-length panel uses the series that steer 8 replaced.** `fig3_apobec.py` reads `a2_summary.json`, where the count starts at (−4,+2). The manuscript says so, and quotes 3.3× at five or more pairs. The same figure's schematic puts the closing pair at (−3,+1), and the methods call (−4,+2) the start "for 3-nt loops". Counted from the closing pair (`second_pass_closure.json`), the nonPCAWG SBS2 series is 0.99, 1.55, 1.89, 2.45, 4.13; the plotted one is 1.26, 1.39, 1.65, 2.15, 3.34. They differ in meaning at the first step: the plotted series shows an effect of one pair (1.26×), where a closing pair on its own has none (0.99×). Plot the closure series, or state that the plotted stem excludes the closing pair.
- **The (+2,+3) restriction ladder mixes two analyses.** The manuscript gives three rungs: P ≥ 0.95 (G² = 1,010.0, r = 0.99), hairpins removed (458.6, r = 0.98), non-hairpin TCA only (147.8, r = 0.96). The first two are the closure's high-purity cohort. The third is the A2 run at P ≥ 0.70 with the old stem definition, which keeps sites paired at (−3,+1). The closure's own third rung is G² = 161.9 with r = 0.83 against the full pattern. The pair stays significant either way (adjusted p = 1.4 × 10⁻¹⁰). "Remains intact" at r = 0.96 is not what the like-for-like rung shows. Quote 161.9 and 0.83, or label the third rung as a different cohort.
- **`all_p95_with_p1_legs` tests nothing new.** Its output is identical to `all_p95`. The strata are trinucleotides, so ±1 is constant within each stratum and a pair with a leg at ±1 has no within-stratum variation. I did not find this run quoted anywhere; do not cite it as a test of single-leg pairs in the contrast.
- **The Wong null gate passes at its own limit at order 2.** 3 false-positive runs of 20, with the assertion set at 3 or fewer; order 1 gives 0 and order 3 gives 1. The SpliceAI order-2 hits on this assay (7 of 21 on GT) should be read with that in mind where they sit near the bar.
- **Order-3 counts on the Wong data depend on the link input.** The same SpliceAI scores give 13 of 56 triples with a link on the logit and 2 of 56 with a link on the probability, at near-identical R² (0.659 and 0.658). The manuscript quotes neither; the B2 table should not be read at order 3.

## To revisit (seventh pass)

- The two manuscript items above, after the figure and sentence are changed.
- `spliceai_torch.py` against the reference implementation on a handful of sequences, if a TensorFlow environment becomes available. The evidence here is strong but indirect.
- The manuscript against the results documents, sentence by sentence. This pass found two mismatches while checking only the sentences that depend on two scripts.
- If an order-3 contrast is ever reported: the minimum-expected-count filter in the stratified version uses expected counts pooled over strata (42% of per-stratum cells are empty in the SBS2 versus SBS13 tables), and the order-3 fits stop at the iteration cap. Neither matters today.
