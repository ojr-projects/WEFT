# Third-Pass Interim Audit Response (Closing Steers 11–15)

*Responds point-by-point to **Third Pass** (`docs/interim_audit.md` lines 281–411, at commit `81e0b75`).*

---

## Summary Table: Status of Steers 11–15 & Protocol Items

| Item | Issue Raised in Round 3 | Action Taken & Verified Result | Status |
|---|---|---|---|
| **Steer 11** | Low power on sharp classifiers (`SpliceAI` `W_tot = 166 / 122`); `0/38, 0/703` is not a zero-blind-spot certificate; dispersion rescaling across models | Added `total_weight`, `eff_n`, and `top2_stratum_weight_frac` to continuous `summary.json` (`rust/src/{perm,io}.rs`); added **planted-effect power gate** (`β = 0.0, 0.5, 0.8, 1.2`); verified low power on old random `chr9` decoys (`W=167`, power `5% / 35% / 90%`); built **unbiased shared-domain 5-chrom hard-decoy `SpliceAI-10k` benchmark (`chr1` cal $\to$ `chr3+5+7+9` audit, 56,000 windows scored on RTX 4070)** giving `W=266.2` (`effN=1,779`) on 5'SS & `213.0` (`effN=1,415`) on 3'SS; framed `0/38, 0/703` (`SpliceAI_mid`, nominal `q80=(4.20,4.15)`) honestly as ruling out large pairwise misses (`β >= 1.2`, 95% power on 5'SS) while refusing to certify subtle (`β <= 0.8`) effects. | **CLOSED ✅** |
| **Steer 12** | 50:50 split doubles expected in-span statistic ($1 + n_{\text{te}}/n_{\text{tr}} = 2.0\times$), creating fitting-noise hits on the WEFT skyscraper top floor & A4 home-regime checks | Re-ran **6-floor nested skyscraper** (`benchmarks/p6_nested_kmer_skyscraper.py`) and **A4 structural comparators** (`benchmarks/a4_published_comparators.py`) at **90:10** ($1 + n_{\text{te}}/n_{\text{tr}} = 1.11\times$) + added **refit-in-the-loop null gate** (`SBS2`: `o1=0/20, o2=2/20`; `SBS17b`: `o1=5/20, o2=0/20`, reflecting expected `1.11×` factor on a ~1,400p model at o1 with `0/20` at o2). Top WEFT skyscraper floor dropped to **`0/0` (`SBS2`, `W=7,201`)**, **`0/0` (`SBS7a`, `W=12,440`)**, and **`1/1` (`minP=0`, `SBS17b`, `W=11,469`)**, re-rendered in `fig_skyscraper_3d.png`. A4 home-regime controls cleared `0/5` o2 inside `±2 bp` across all 4 signatures and `0/28` o1 on 3/4 signatures. | **CLOSED ✅** |
| **Steer 13** | Exon-vs-intron decoy caveat on `MaxEntScan`; three `Roulette v5.2` cautions (59–100 bin quantization, `±3` inside-7-mer hits, non-held-out gnomAD domain; distal effect sizes 2–5%) | Documented all caveats explicitly in [B2_SPLICEAI_RESULTS.md](../benchmarks/results/b2_spliceai/B2_SPLICEAI_RESULTS.md) and [A3_GERMLINE_RESULTS.md](../benchmarks/results/a3_germline/A3_GERMLINE_RESULTS.md). Centered A3 on the strictly held-out ODD-chrom `Baymer` `3→9-mer` series and the `Roulette` `C>T_CpG` methylation closure (`0.62` vs `0.56` AUROC, `0/20, 0/190`). | **CLOSED ✅** |
| **Steer 14** | Drop overstated Wong 2018 "GC collapse" (assay noise floor) & "GT failure / U1 duplex stacking" (zero-shot `R²=0.774` matches assay-trained pairwise; hits are assay-vs-genome main-effect shift); fix `0.878 -> 0.707` typo | Fixed P7 reference `0.878 -> 0.707` and rewrote [B2_SPLICEAI_RESULTS.md](../benchmarks/results/b2_spliceai/B2_SPLICEAI_RESULTS.md) cleanly: zero-shot `SpliceAI-10k` achieves `R²=0.774` on canonical `GT` (matching assay-trained pairwise) while WEFT detects assay-vs-genome single-position shifts (`6/7` positions); `GC` `R²=0.063` is explicitly noted as the experimental noise floor (`0.6%` > 10% PSI). | **CLOSED ✅** |
| **Steer 15** | `BRCA2` in `psi_9nt.txt` duplicates P7; `SMN1`/`IKBKAP` heavily floor-clipped; broken `IKBKAP` fallback; underpowered cross-locus `o2=0/28` | Dropped the `IKBKAP` fallback and overstated 3-locus / cross-locus conserved-grammar claims in [A4_COMPARATORS_RESULTS.md](../benchmarks/results/a4_comparators/A4_COMPARATORS_RESULTS.md). Added an explicit **`SMN1` floor-clipping diagnostic** showing `16.6%` at `<=0.01%` floor inflates `GE_Pairwise` o3 from `5/56` (uncensored active `PSI >= 1%`, `GE_Add: 0.169 -> 0.282 -> GE_Pair: 0.557`) to `14/56`. | **CLOSED ✅** |
| **Protocol items** | Report `$G^2$ share` outside `±2 bp` instead of pair count; accurate model-class wording in A4; stratified order-3 factorial in `perm.rs` | Switched A4 headline to **`G^2` share outside `±2 bp` (`46.5%–93.8%`)** and exact model-class wording; implemented exact **`ipf_stratified_dd_order3` (`S × 2 × 2 × 64` nested LRT)** in `rust/src/{ipf,perm}.rs` with unit test (`10/10` unit + `3/3` CLI tests pass). | **CLOSED ✅** |

---

## Key Quantitative Details of Round-3 Reruns

### 1. Rust Core Upgrades (`rust/src/{ipf,perm,io}.rs`)
- Continuous `summary.json` now always prints `total_weight`, `eff_n`, and `top2_stratum_weight_frac` so audit power is immediately visible next to every hit count.
- Stratified factorial mode now runs exact `S × 2 × 2 × 64` nested IPF (`ipf_stratified_dd_order3`) for order 3 as well as orders 1 and 2, eliminating the last pooled fallback (`test_stratified_dd_order3_zero_under_simpson_bias` verified `< 1e-8` under severe Simpson pooling bias).

### 2. Steer 11 — Planted-Effect Power Gate & Unbiased Shared-Domain 5-Chrom Hard-Decoy `SpliceAI-10k` Audit
- During construction of the 5-chrom hard-decoy benchmark (`chr1, chr3, chr5, chr7, chr9`), an initial asymmetric filter (`MaxEnt <= 9.2` on canonical vs `MaxEnt >= 6.5` + `+5=G` on decoys) caused an ascertainment/collider artifact (`MaxEntScan AUROC = 0.38`, spurious `+5/+3` hits on `SpliceAI`).
- Restricting both canonical (`y=1`) and in-gene decoys (`y=0`) to the **exact same `x`-only domain** (`6.5 <= MaxEnt <= 9.2`, `+5=G, +3 in {A,G}` for 5'SS; `6.5 <= MaxEnt <= 9.2, -3 in {C,T}` for 3'SS) in `benchmarks/b2_hard_decoy_shared_domain.py` eliminated the collider artifact completely:
  - `MaxEntScan` (`AUROC = 0.648 / 0.637`, `W_tot = 2,458 / 2,965`) leaks `34/38, 120/703` (5'SS) and `30/38, 23/703` (3'SS, led by intronic-vs-intronic branchpoint `-21..-26`, `(-22,-21), (-25,-23)`).
  - `SpliceAI-10k` (`AUROC = 0.9962 / 0.9983`) inside the uncertain boundary (`0.01 < p < 0.99`, `W_tot = 255.4 / 202.4`, `effN = 1,640 / 1,280`, nominal `q80 = (4.20, 4.15) / (3.97, 3.85)`) yields **`0/38, 0/703`**, which the planted-effect power gate bounds explicitly: **95% power (5'SS) / 60% power (3'SS) at `β = 1.2` (`3.3×` OR)**, and low power at `β <= 0.8`.

### 3. Steer 12 — 90:10 6-Floor Nested Skyscraper & Refit-in-the-Loop Null Gate
- **`SBS2` (`n_tr=355,010, n_te=39,446`, `W=7,201`, refit-null `o1=0/20, o2=2/20`):** `3→5→7→9→11-mer → WEFT (289p)`: `o2 = 5 → 5 → 3 → 1 → 3 → 0`, `o1 = 6 → 5 → 1 → 2 → 2 → 0`, `LL = 0.55353` (beats 1M-state `11-mer` `0.55783`).
- **`SBS7a` (`n_tr=680,212, n_te=75,580`, `W=12,440`):** `o2 = 19 → 13 → 10 → 7 → 6 → 0`, `o1 = 14 → 14 → 16 → 16 → 15 → 0`, `LL = 0.50562` (beats `11-mer` `0.50775`).
- **`SBS17b` (`n_tr=715,147, n_te=79,461`, `W=11,469`, refit-null `o1=5/20, o2=0/20`):** `o2 = 58 → 45 → 38 → 34 → 33 → 1 (minP=0)`, `o1 = 28 → 26 → 24 → 23 → 24 → 1`, `LL = 0.44874` (beats `11-mer` `0.49004` by `-0.0413`!).
- Re-rendered cleanly into [fig_skyscraper_3d.png](../benchmarks/results/figures/fig_skyscraper_3d.png).

### 4. Open / Acknowledged Items Carried Transparently into the Manuscript
- **Steer 3 (generic baseline floor):** Remains an open descriptive feature of human genomic background matching; all specific biological claims are controlled via within-cohort stratified `dd` or external replication.
- **Used-up PCAWG/nonPCAWG splits:** Explicitly acknowledged; all post-audit analyses are framed transparently rather than claiming fresh pre-registered confirmatory splits.
