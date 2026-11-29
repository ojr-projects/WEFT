# Fifth-Pass External Audit Response (Steer 19 Closure)

*Prepared 2026-11-29 in direct response to the Fifth Pass (`docs/interim_audit.md` lines 500–552, reviewing commit `04b0ff2`).*

Steers 16, 17, and 18 were closed in Pass 5, leaving **one actionable reporting/diagnostic item (Steer 19)** before drafting the manuscript and final figures. Below is the complete resolution of Steer 19.

---

## Steer 19 — `chr20`/`chr18` Confirmation Table (Order-1 Column, Sampler Note & `chr18 A>C` Localization)

**Actions completed:**
1. **Added the Order-1 column (and `C>T_all`) to `benchmarks/results/a3_germline/A3_GERMLINE_RESULTS.md` §3** directly from live `a3_confirm_chr20_chr18.json`, alongside `W_tot`, AUROC, $\Delta\text{LL}$, Order-2 counts, and `maxF1`/`maxF2`.
2. **Corrected the monotonicity claim in §3** to state accurately what confirms and what does not:
   - **AUROC & $\Delta\text{LL}$:** strictly monotone `3 → 5 → 7 → 9-mer` in all `16 / 16` class-by-chromosome cases (matching `chr22` to 3–4 decimal places).
   - **Order-2 counts:** collapse sharply from `Null` to `9-mer` across all classes (`15 / 16` monotone across `3 → 9-mer`; `chr18 C>T_CpG` ticks `19 → 20` at `3 → 5-mer` before falling to `12 → 8`; `chr18 A>C` is an outlier at `o2 = 12/190` with `maxF2` rising `11.01 → 12.44` from `7-mer` to `9-mer`).
   - **Order-1 counts:** fall with $k$ on `chr20` for `A>G, C>A, A>T, A>C`, barely move on `chr20 C>T_nonCpG` (`12 → 13 → 12 → 11`), and **do not fall with $k$ on `chr18`** (`A>C`: `16 → 15 → 17 → 16`; `C>T_nonCpG`: `13 → 15 → 15 → 15`).
3. **Explicitly documented the control-sampler difference in §3:** `chr22` controls came from `Roulette v5.2`'s callable domain whereas `chr20`/`chr18` controls came from non-polymorphic uppercase `GRCh38` bases. Rebuilding `chr22` with the unmasked sampler reproduces the original `Baymer_9mer` audit closely (`A>C`: `1/0` vs `1/0`; `A>G`: `10/3` vs `7/4`; `C>T_nonCpG`: `4/1` vs `2/0`; `A>T`: `3/0` vs `3/1`), confirming this sampler difference does not drive the `chr18` outlier.
4. **Exploratory post-hoc localization of the `chr18 A>C` outlier and flat order-1 trajectories (`benchmarks/a3_chr18_diagnostic.py`, `benchmarks/results/a3_germline/a3_chr18_diagnostic.json`, summarized in `A3_GERMLINE_RESULTS.md` §3.1 — thresholds chosen post-hoc; pre-frozen confirmation rests on §3 only):**
   - **Finding 1 — Megabase-scale GC-correlated rate gradient:** On GC-poor `chr18` (`15 / 38` distal 1-Mb bins at `GC < 0.36`, vs `1 / 33` on `chr20` and `0` on `chr22`), per-1 Mb weighted logit residuals of pure-sequence `Baymer_9mer` exhibit massive regional overdispersion anti-correlated with megabase GC: `corr(Mb_GC, resid) = -0.731` ($\sum z_{\text{Mb}}^2 = 967.2$ across 38 Mbs) on `chr18 A>C` and `-0.596` ($\sum z_{\text{Mb}}^2 = 594.4$) on `chr18 C>T_nonCpG`. The strongest distal hotspot spans the 3.2-Mb GC-poor domain **`chr18: 65–68 Mb`** (`GC = 0.305–0.321`, `z = +13.82, +13.31, +7.48`, elevated across every 200-kb sub-window) plus `71–72 Mb` (`z = +7.41`), mirrored on the proximal half at `28–31 Mb` (`z = +13.0`) and `38–42 Mb` (`z = +14.0`). Because `Baymer` has no regional rate covariate, `18 / 20` offsets in `±10 bp` act as local-GC proxies (`GC - AT < 0`), keeping order-1 counts elevated; stratifying WEFT by `(1-Mb bin) × (4 p-quartiles)` cuts `o1` from `16 → 10` (`chr18 A>C`) and `15 → 9` (`chr18 C>T_nonCpG`).
   - **Finding 2 — Context × GC-poor megabase-domain interaction (biological vs technical cause open):** Even *within* `1-Mb × p_q4` or `100-kb × p_q2` strata, `chr18 A>C` retains large interior 3-mer residuals (`-1: F1 = 48.13`, `+1: F1 = 25.79`, `(-1, +1): F2 = 12.44`), which disappear cleanly in GC-normal megabases:
     - **`chr18 A>C` High-GC ($\ge 0.41$, 11 Mbs, $W = 6{,}765$):** **`o1 = 1/20 (maxF1 = 5.0)`, `o2 = 0/190 (maxF2 = 3.3)`** — matching `chr22` (`1/0`) and `chr20 High-GC` (`4/0`).
     - **`chr18 A>C` Mid-GC (`0.36–0.41`, 12 Mbs, $W = 8{,}256$):** `o1 = 4/20 (13.3)`, `o2 = 2/190 (3.5)`.
     - **`chr18 A>C` Low-GC (`< 0.36`, 15 Mbs, $W = 10{,}978$):** **`o1 = 11/20 (39.7)`, `o2 = 8/190 (10.9)`**, driven by a within-domain 3-mer spectrum shift enriching **`A[A>C]G` (`C[T>G]T`, `z = +11.6`)**, **`T[A>C]A` (`z = +5.5`)**, and **`T[A>C]G` (`z = +5.2`)** and depleting **`G[A>C]A` (`z = -6.0`)** and **`C[A>C]A` (`z = -5.6`)** relative to `Baymer`'s stationary genome-wide ODD-chromosome context table.
   - Because these are rare `AC <= 2` SNVs from a single WGS call set without direct replication-timing or mappability tracks, the excess in GC-poor megabases could reflect either a biological domain-dependent mutation-spectrum difference (e.g., late-replicating chromatin) or a regional sequencing/calling/filtering difference in GC-poor regions; both possibilities are stated explicitly. Either way, it concretely illustrates Steers 2 & 7 on real data: order-1 and interior-context residuals on a sequence-only model can flag unmodeled regional heterogeneity rather than purely local sequence context. *(Borderline hit counts vary by a few hits across permutation RNG seeds on identical `maxF` values—e.g., `12` in §3 vs `15` in the diagnostic run at `maxF2 = 12.44`—and are noted as Monte Carlo noise.)*

---

## Manuscript-Stage Open Items Confirmed for Drafting (Workstream D)

As noted in Pass 5, no calculation issue remains before drafting. The following four framing commitments are carried forward verbatim into the upcoming **D1–D3** manuscript draft and final figures:
1. **Steer 3 (generic discovery floor):** Dedicated paragraph in Limitations explaining the unexplained generic floor on top of which discovery-mode hit counts sit.
2. **Steer 9 (`SBS17` period):** Report the measured `10.29 bp` distal `A/T` period (`R² = 0.75–0.77`) while explicitly labeling nucleosome rotational phasing as an untested mechanistic hypothesis.
3. **Exploratory vs confirmatory split:** Frame PCAWG/nonPCAWG somatic and splicing tracks as exploratory discovery with external replication; frame the `chr20`/`chr18` `Baymer` audit as the pre-frozen confirmation run (including both its confirming fit/order-2 results and its `chr18` AT-domain non-stationarity finding).
4. **Comparators:** Refer to A4 comparators accurately as exact structural model-class reproductions (`5-mer` log-linear, `Indep-30`) alongside the published external tools already audited (`Baymer`, `Roulette v5.2`, `MaxEntScan`, `SpliceAI-10k`).
