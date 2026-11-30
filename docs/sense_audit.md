# Sense audit: what biology the paper finds, and how well it says so

This note asks two questions of the draft manuscript. Which of its biological findings are new to the field? And does the text describe each one accurately and with the right emphasis?

It was written against `paper/manuscript.tex` at commit `5c1375d` (the source of `paper/weft_biorxiv.pdf`). The abstract, introduction, Results and Discussion were read in full; the Methods were only searched.

Two limits on what follows:

- The novelty judgements come from the reviewer's own knowledge of the literature. No literature search was run. Each "probably new" item should be checked against the papers named beside it before the claim is made in print.
- The paper's main contribution is the method. The list of new biology is short, and that is normal for a methods paper.

## Summary

- The strongest new biological result is the downstream sequence difference between the two APOBEC signatures. The paper describes it well but files it under a heading about hairpins.
- One new observation, a shared baseline of interactions seen in every mutational process, has almost dropped out of the text. It should come back, both as a finding and as a caveat.
- Two results (the SBS17 periodicity and the polymerase-epsilon asymmetry) are worded as mechanisms the data do not establish.
- The text relies on emphatic adjectives and never says which results are new and which confirm known biology. One sentence drawing that line would serve the paper better.

## Findings, ranked by how likely they are to be new

### Probably new

**1. The two APOBEC signatures differ in the bases just downstream of the mutation, independently of hairpins.**

- SBS2 and SBS13 start from the same event (APOBEC converts a C to a U) and differ in how the cell then handles the U.
- Comparing the two directly cancels the shared hairpin signal and leaves a pattern on the 3′ side, led by positions +2 and +3 and extending to about +8.
- The pattern holds at sites that cannot form a hairpin, within a single trinucleotide (TCA), and in tumours where nearly all mutations are APOBEC-attributed. Eight of nine pairs replicate in an independent cohort.
- Plain reading: the sequence just downstream appears to influence which repair route the U takes, as a step separate from where APOBEC strikes.
- Limits: it is a statistical pattern. No experiment supports the mechanism. Check against the APOBEC mechanism literature (the paper cites Petljak et al. 2022) for any prior report of downstream context differing between the two signatures.

**2. Every mutational process shows a small, reproducible set of short-range interactions, including the clock-like ones.**

- SBS1 and SBS5 have no proposed sequence-specific mechanism, yet against matched background sequence they show a few interacting pairs that replicate across cohorts. In the current Fig. 1h, SBS5 has 6 significant pairs with a maximum G² of 69.7.
- These disappear when one signature is compared with another, so they are common to all processes.
- The origin is unknown. Candidates are local sequence composition or DNA shape affecting all mutation, or an artefact of variant calling or of how background sites are chosen.
- It is a new observation without an explanation. It is also the reason the paper should rest its claims on contrasts between signatures.

**3. Chromosome 18 has an excess of A>C variants in GC-poor regions that a sequence-only model cannot explain.**

- The 9-mer model's leftover error for A>C on chr18 tracks the GC content of the surrounding megabase (r = −0.70 over 38 megabases) and vanishes in GC-rich megabases, where chr18 then looks like chr20 and chr22.
- Whether this is a real regional difference in mutation or a variant-calling effect is open.
- The GC split was chosen after seeing the result, so it is exploratory.

### A new angle on something already known

**4. APOBEC hairpins, recovered with no hairpin model.**

- That APOBEC3A prefers cytosines in hairpin loops is established (Buisson et al. 2019; Langenbucher et al. 2021).
- What is new here is methodological: the complementary stem pairs emerge from raw mutation counts, and there is a dose-response. Sites with five or more possible stem pairs are mutated about 3.3 times as often as sites with none.
- The apparent three-position interaction at (−4, −3, +2) turns out to be two neighbouring stem pairs. That is a useful caution for anyone reading higher-order hits, not new biology.

**5. A roughly 10-base-pair wave around SBS17 mutations, extending to ±75 bp.**

- A 10-bp periodicity of mutation rate on nucleosomes, strong for SBS17, is published (Pich et al. 2018).
- Here it appears from sequence alone, without nucleosome maps.
- The part more likely to be new is that SBS17a and SBS28 share the same wave (correlation with SBS17b of 0.97 and 0.89).
- Nucleosome position was not measured in this work, so the nucleosome reading is an inference from the period.

**6. Polymerase-epsilon mutations have a lopsided context.**

- Single-base effects extend upstream (−8 to −5) as well as peaking at −2, +2 and +3, while all five significant pairs lie downstream (+2 to +6).
- Extended context in these tumours is known in outline. The split between single-site and pairwise effects may be a modest refinement.
- It rests on 5 pairs out of 378 tested.

### Useful results that are not new biology

- **Roulette removes the CpG residuals that a 9-mer model leaves**, at the same amount of information available to the audit. This is a clean demonstration that the extra covariates explain something real.
- **Non-canonical GC donor sites are poorly predicted by both splicing models** on the BRCA2 assay (R² of 0.00 and 0.06, against 0.22 for a pairwise model fitted to the assay). Potentially useful to people who use these predictors.
- **The classical splice-site model misses branchpoint context.** This is a known consequence of its 23-base window, relocated by the method.
- **SpliceAI shows no detectable gaps on genomic sites.** The planted-effect test shows this only rules out strong missed pair effects (about a threefold change in odds).
- **Longer k-mer mutation models still leave structure behind.** Consistent with existing work showing that wider context helps.

## How the paper handles each finding

| Finding | Where it appears | Assessment |
|---|---|---|
| 1. SBS2 versus SBS13 downstream difference | Abstract; a full Results paragraph; Fig. 3e–f; Discussion | Well described. It sits in the second half of a section whose heading is about the hairpin, and its interpretation is one sentence. |
| 2. Shared baseline of interactions | Only as "6 significant pairs" for SBS5 in Fig. 1h, described as "a sparse matched SBS5 background" | Effectively missing as both an observation and a caveat. The atlas (Fig. 4a) uses contrasts, which cancel it, so the reader never learns it exists. |
| 3. chr18 A>C regional excess | A full Results paragraph; Fig. 2g; Fig. 5d–e; Discussion | Well described, and "biological or calling-related" is kept. The Results say the GC split "confirmed the regional origin"; only the Methods call it exploratory. |
| 4. APOBEC hairpin and stem series | A full section; Fig. 3a–d | Well described and cited as known biology. The three-way hit is correctly explained. |
| 5. SBS17 10-bp wave | Abstract ("nucleosome-phasing footprints"); section heading; Fig. 4d; Discussion | Overstated. "Matches the nucleosomal repeat" is supportable; "nucleosome phasing" as a heading and in the abstract is not, because nucleosomes were not measured. The shared wave in SBS28 gets one clause. |
| 6. Polymerase-epsilon asymmetry | A Results paragraph; Fig. 4c; Discussion | Clearly described. The reading as "single-base template contacts upstream" versus "cooperative duplex interactions downstream" is speculation presented as a result. |

## Wording that goes beyond the evidence

| Text | Problem | Suggested wording |
|---|---|---|
| "nucleosome phasing" (abstract, heading, Fig. 4 title, Discussion) | Nucleosome position was not measured | "a 10-bp periodicity consistent with nucleosome phasing" |
| "separating single-base template contacts upstream from cooperative duplex interactions downstream" | A structural mechanism inferred from 5 pairs | "single-position effects extend upstream, whereas all significant pairs lie downstream" |
| "reveals its exact physical origin"; "pairing at … stabilizes the closing rung" | A physical mechanism inferred from counts | "is explained by"; "is associated with" |
| "confirmed the regional origin" (chr18) | The split was chosen after seeing the data | "is consistent with a regional origin (exploratory analysis)" |
| "SpliceAI-10k misses 6/7 positions" on the assay | Judged at an 80% threshold (`q80`); the rest of the paper uses 95% | Report at the 95% threshold, or state plainly that this panel uses a looser one and why |
| "points to sequence-dependent processing after deamination" | Reasonable, but the only interpretive sentence for the lead finding | Keep, and add what it predicts (see below) |
| "crisp", "starkly", "striking", "crucially", "completely flat", "strictly" | Emphasis standing in for a statement of what is new | Remove; see recommendation 4 |

## Recommendations

1. **Restore the shared baseline.** Two sentences in Results where Fig. 1h is introduced: clock-like signatures show a small reproducible set of pairs against background; these cancel in contrasts; their origin is unknown. One sentence in the Discussion limitations, which also explains why the atlas uses contrasts.
2. **Give the SBS2-versus-SBS13 result its own subsection heading**, stating the finding. Add one sentence on what it predicts: for example, that the downstream pattern should track the balance between uracil excision followed by translesion synthesis and replication across the uracil, which is testable in cell lines lacking UNG or REV1.
3. **Soften the SBS17 and polymerase-epsilon mechanism wording** to "consistent with", as in the table above. Give the shared periodicity in SBS17a and SBS28 a sentence of its own, since that is the part most likely to be new.
4. **Say what is new in one Discussion sentence** and remove the intensity adjectives. For example: "The hairpin stem pairs and the 10-bp periodicity recover known biology without a model of either; the downstream difference between SBS2 and SBS13, the baseline of interactions shared by all processes, and the regional A>C excess on chromosome 18 are, to our knowledge, new observations."
5. **Mark the chr18 analysis as exploratory in the Results**, not only in the Methods.
6. **Bring the assay residual analysis to the same threshold as the rest of the paper**, or explain the looser one where it is used (it also appears in Fig. 2e).
