# WEFT: Session Handoff (Read This First)

*Updated 2026-11-28 after interim audit (`docs/interim_audit.md`), stratified factorial IPF fix, and full audit-response verification (`docs/INTERIM_AUDIT_RESPONSE.md`).*

## 1. Current State

- **Repo:** `~/code/WEFT` (`git@github.com:ojr-projects/WEFT.git`, branch `main`, noreply git email already configured locally; commit and push freely).
- **Theory & Novelty Audit:** `docs/THEORY_AND_PLAN.md` (novelty check against ~20 methods; unified Amari dual $(\eta, \theta)$ theory; benchmark matrix; predictions `P1–P7`; kill criteria).
- **Playbook & Interim Audit:** `docs/DEV_INSIGHTS.md`, `docs/interim_audit.md`, and `docs/INTERIM_AUDIT_RESPONSE.md`.
- **Day-1 Falsification Pilot:** `pilot/weft_pilot.py` + `pilot/PILOT_RESULTS.md` (all gates `P1–P4`, `P7` PASSED).
- **Production Rust PEXT CLI (`rust/` + `python/weft_cli.py`):**
  - Standalone CLI `rust/target/release/weft` (`discrete`, `factorial`, `continuous`, plain/`.gz`/stdin TSV, runtime `BMI2` `_pext_u64`, orders $k=1..3$, up to $L=64$).
  - **Audit upgrade (Steer 1):** `weft factorial` now defaults to **exact stratified $S \times 2 \times 2 \times 4^k$ common-interaction IPF** (`9` df, zero Simpson pooling bias) + stratum-weighted `lor_diff_16` + per-shape `perm_mean`/`perm_sd`/`p_adj_minp` + `perm_max_o2_q80`/`q95` in `summary.json` (7/7 unit tests incl. `test_stratified_dd_eliminates_simpson_pooling_bias` + `< 5e-9` Python parity + E6 300-null-screen BH `q=0.05` = `0` false calls).
- **Locked 50/50 PCAWG WGS Scan (`P5`, `benchmarks/results/p5_pcawg/P5_PCAWG_RESULTS.md` + `docs/INTERIM_AUDIT_RESPONSE.md`):**
  - `1,831` open-access ICGC PCAWG WGS donors (`920` discovery / `911` validation, SHA256 `854ecdf2...`).
  - **Null gates:** Phase-0 WGS control-vs-control o2 FWER `1/19` ($\lambda_2=0.993$); o3 FWER `0/6` ($\lambda_3=0.993\text{–}1.005$); fg window 18-mer overlap `0.01%–0.09%`.
  - **Repaired Stratified Factorial `dd` (cross-contrast BH, all 12 contrasts at nominal `q80 = 28.8–29.4`, `perm_mean = 9.0`):**
    - `SBS1 vs SBS5_C`: `0/0` ($\lambda_2=1.000$, clean full-power negative control).
    - `SBS2` / `SBS13` vs `SBS5_C`: recovers both **3-nt `(-4,+2)`** (WC `+0.21/+0.23`) and **4-nt `(-5,+2)`** (WC `+0.10`) APOBEC3A hairpin stems; `SBS2 vs SBS13` (`6/6`) cancels `(-4,+2)` and isolates 3'-downstream `+2..+7` divergence (hypothesis for downstream repair differences, not yet mechanistically proved).
    - **7 non-APOBEC signatures** replicate signature-specific beyond-`±2 bp` `dd` features: **`SBS17a/b`** (`16/20` & `27/33`, deconvolved as **`~10.3 bp` nucleosome rotational phasing** — AT peaks at `-12, -2, +9`, GC troughs at `-8/-7, +4/+5, +15`, reproducing Pich et al. 2018 *Cell* de novo!), **`SBS7a`** (`10/10`, upstream `-5..-2` poly-pyrimidine/CPD feature), **`MMR_MSI_T`** (`3/4`, alternating dinucleotide tracts), **`SBS18`** (`2/2`), **`SBS9`** (`2/2`), **`SBS22`** (`3/3`).
  - **Order-3 replication:** `9/12` pass strict 64-cell direction concordance `r_dv > 0.50`, led by **`SBS2 (-4,-3,+2)`** (`G2_val=145.0`, `r_dv = +0.862`, 3-way stem co-stacking `G-T...C` / `C-T...G`).
- **Track 2 (`P6`) Calibrated Mutation-Model Residual Audits (`benchmarks/p6_mutation_residual_audit.py`):**
  - **Steer-5 Heteroscedastic Null Gate (40 real-sequence replicates: 20 `SBS2` + 20 `SBS17b`, $\hat p$-quantile stratified):** FWER o1 `1/40` (`2.5%`), o2 `2/40` (`5.0%`) (**PASS**).
  - **Held-out PCAWG validation residual audits (`Order-1 pmsignature` $\to$ `5-mer mutation_motif` $\to$ `9-mer Baymer-tree`):** `9mer_Baymer` cleanly cancels `[-4..+4]` while leaving out-of-window `≥ ±5 bp` structure glowing in residuals: `SBS2` 4-nt hairpin stems **`(-5,+2)` (`F2=13.3`) & `(-5,+3)` (`8.0`)** (`o1=0/28`); `SBS7a` **`(-5,-4)` (`88.1`), `(-5,-3)` (`30.1`), `(-6,-4)` (`29.0`)** (`12` hits `≥ ±5 bp`); `SBS17b` **10.3-bp nucleosome outward troughs `(-8,-7)` (`97.5`), `(+5,+6)` (`82.9`), `(-9,-8)` (`75.1`)** (`66` hits `≥ ±5 bp`).
- **Track 3 (`P7`) Splicing Latent-Scale Residual Audits (`benchmarks/p7_splicing_latent_audit.py`):**
  - **Steer-5 Heteroscedastic Null Gate (20 real-sequence MPSA replicates):** FWER o1 `2/20`, o2 `0/20`, o3 `0/20` (**PASS**).
  - **Global-Epistasis (GE) scale vs linear scale on Wong 2018 5'SS (`n_train=24,405`, `n_test=6,078`):** Monotonic GE link triples order-1 $R^2$ (`0.190 → 0.563`), isolating true specific epistasis: `GE_Additive` residual audit flags `6/36` pairs (`(-2,-1)` `F2=18.2`, `(+5,+6)` `18.0`) + `6/84` triples (`GE_Pairwise` $R^2=0.707$, `GE_Order3` $R^2=0.737$ with exact **`0/36` o2 & `0/84` o3 PASS certificate**).
  - **Published `MaxEntScan` (`score5` + monotonic link, $R^2=0.571$):** Residual audit exposes `13/36` pairs & `6/84` triples led by `(-2,-1)`, `(-1,+2)`, `(+2,+5)`, `(-2,-1,+2)` — automatically diagnosing `MaxEntScan`'s factored-`GT` architectural blind spot to `+2 (U/C)` couplings!
- **Publication Figures (`python/viz.py` $\to$ `benchmarks/results/figures/`):** Rendered & visually verified `fig1_apobec_contact_map.png`, `fig2_pancancer_features.png`, `fig3_p6_residual_audit.png`, and `fig4_p7_splicing_audit.png`.

## 2. Environment & Cached Local Data

- **Python:** `~/micromamba/envs/nanomotif/bin/python` (NumPy 2.0, SciPy 1.18, Pandas 3.0; note: `matplotlib` is not installed in `nanomotif` yet — install or check another env if plotting).
- **Rust:** `~/.cargo/bin/cargo` and `rustc` installed. Reference PEXT code is in `~/code/hastur/src/main.rs`.
- **Reference genome on disk:** `/home/oliver/data/chip/_downloads/hg38.fa.gz` (soft-masked hg38).
- **Cached pilot data (gitignored under `data/pilot/`):**
  - `data/pilot/mpsa_data.csv.gz` (Wong 2018 5'SS MPSA, 30,483 sequences)
  - `data/pilot/tcga_blca/TCGA-BLCA_snvs.tsv.gz` (79 open-access hg38 MAFs, 56,902 SNVs)
  - `data/pilot/tcga_skcm/TCGA-SKCM_snvs.tsv.gz` (25 open-access hg38 MAFs, 113,729 SNVs)

## 3. Next Steps (Paper & External-Validation Priorities)

All core predictions **`P1–P7`** and the interim audit follow-ups have passed. High-leverage next steps for manuscript submission:
1. **Independent Cohort & Caller Validation (Audit Steer 4):** Replicate top features (`SBS2 (-4,+2)` & `(-4,-3,+2)`, `SBS2 vs SBS13` `+2..+7`, `SBS17b` 10.3-bp nucleosome wave, `SBS7a` `-5..-2`) on an independent open-access WGS cohort/caller (e.g., `nonPCAWG` `WGS_Other.20180413.simple.gz` on ICGC open S3, which also adds `POLE` `SBS10a/b`!) + germline `Roulette`/`Baymer` precomputed tables.
2. **Real `SpliceAI` Residual Audit (RTX 4070):** Score held-out human genomic 5'SS/3'SS variants or Wong 2018 5'SS constructs with `SpliceAI` on the local RTX 4070 and audit its held-out residuals with `weft continuous`.
3. **Second Audit Pass + Manuscript Draft:** Run a second audit pass covering `hoeffding.rs`, `count.rs`, `pack.rs`, `eb.rs`, `P6`, and `P7`, then draft the paper around `fig1`–`fig4`.

## 4. Standing User Preferences & Lessons

- **No CRISPR real-data analyses** (PAM, Cas, editing).
- **Never `pkill -f`** with a pattern matching the command line itself; list PIDs first with `[p]attern`.
- **Never commit large data files or AWS/secret identifiers**; `data/` and `target/` are gitignored.
- **Keep `DEV_INSIGHTS.md` discipline:** real-genome nulls before power claims, oracle checks on every truth/null source, locked splits before discovery, and honest reporting of confounders (e.g., WXS exon/intron bleed).
