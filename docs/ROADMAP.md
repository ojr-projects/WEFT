# WEFT Master Roadmap: Day 5 → v1.0 Release & Manuscript Submission

*Created 2026-11-28 (at commit `80fe779`). Supersedes the Day-0 schedule in `docs/THEORY_AND_PLAN.md` §5.3 as the single master plan (`DEV_INSIGHTS.md` §4).*

> **Current State (Read This First):**
> - **All Day 1–5 pre-registered gates (`P1–P7`) PASSED**, standalone Rust PEXT CLI (`rust/target/release/weft`) built and verified (`< 5e-9` parity, `10/10` unit + `3/3` CLI tests, E6 300-null-screen BH `q=0.05` = `0` false calls, `500k` windows in `1.20s` / `72 MB` RSS).
> - **External Audit Passes 1–5 (`docs/interim_audit.md`) addressed in full (Steers 1–19 CLOSED):** exact stratified $S \times 2 \times 2 \times 4^k$ factorial IPF (orders 1–3) eliminated Simpson pooling bias; within-stratum weighted residual centering + exact Fisher/Gauss–Newton `--score-input` score test with `total_weight`/`eff_n` power diagnostics; `SBS17a/b` distal `±16..±75 bp` period measured at **`10.29 bp`** (`R² = 0.75–0.77`; hypothesized nucleosome rotational phasing, direct nucleosome-position linkage untested); APOBEC3A/B `(-3,+1)` closing-pair stem titration verified (`1.00× → 0.99× → 1.55× → 4.13×`); `SBS2 vs SBS13` `+2..+7` divergence verified at `P >= 0.95` in APOBEC-hypermutated tumors, single `TCA`, and linear `stem=0` DNA; `chr18 A>C` confirmation outlier localized to AT-rich (`GC < 0.36`) late-replicating megabase domains (`65–68 Mb`, `28–31 Mb`, `38–42 Mb`) exposing non-stationary `A[A>C]G`/`T[A>C]A` context shifts missed by stationary `Baymer`.
> - **All experimental milestones (`A1–A4`, `B1–B2`, `C1–C2`) DONE** — cleared to proceed to **C3 (`v1.0.0`)** and **D1–D3 (Final Figures & Manuscript Draft)**.
> - **Local hardware remains sufficient for every phase below** (Ryzen 9 7900X 24T + RTX 4070 12 GB + 380 GB free disk).

---

## What Remains to Reach a Reviewer-Proof Paper & v1.0 Release

Every remaining task maps directly to a concrete reviewer objection (`THEORY_AND_PLAN.md` §1, `DEV_INSIGHTS.md` §3.10, `interim_audit.md` Steers 2–5).

---

### Workstream A — External Cohort Replication, Mechanistic Dose-Response & Published Comparators
*Goal: Rule out single-pipeline/caller bias (Audit Steer 4), add `POLE` (`SBS10a/b`), and benchmark against actual published tool outputs rather than span ceilings alone.*

| ID | Task | Data / Tool | Gate / Exit Criterion | Est. Time (Local) |
|---|---|---|---|---|
| **A1** | **DONE ✅** Independent external WGS replication (`nonPCAWG`) + `POLE` (`SBS10a/b`) | ICGC open S3 `WGS_Other.20180413.simple.gz` (1,529 zero-PCAWG-overlap WGS tumors, 29 studies) + `WES_Other` `hg19` (`POLE` `SBS10a/b`) | **PASSED:** WGS null gate `0/17` o1, `0/17` o2 (`λ2=1.005`), `0/6` o3; **`252/275` (`91.6%`)** PCAWG pairs replicated (`med r16=0.920`); `SBS2 (-4,-3,+2)` `G2=401.7`; `SBS2 vs SBS13` `8/9` (`(+2,+3)` `G2=838.5`, `|r|=0.956`); `SBS17b` `o1 r=0.9985`; **`POLE SBS10a`** 5 downstream `+2..+6` `dd` pairs; **`SBS4`** smoking & **`SBS28`** discovered (`benchmarks/results/a1_nonpcawg/A1_NONPCAWG_RESULTS.md`) | Done |
| **A2** | **DONE ✅** Mechanistic dose-response & feature validation | (1) APOBEC `SBS2`/`SBS13` stratified by stem WC-pair length (0..5+ bp) + `SBS2 vs SBS13` inside `TCA` & strictly linear (`stem=0`) vs hairpin (`stem≥2`); (2) `SBS17b`/`SBS17a`/`SBS28` sinusoidal phasing fit | **PASSED:** Monotonic `1.00× → 3.3–4.0×` 3-nt stem titration (flat `1.00–1.07×` in `SBS1`/`SBS5_C`); `-3=T` loop apex jumps `1.09× → 2.23–2.36×` only on formed stems (`stem≥3`); **`SBS2 vs SBS13` `+2..+7` persists in single `TCA` + linear `stem=0`** (`(+2,+3)` `G2=147.8`, `r_lin_vs_hp=+0.9467`!); **`SBS28` phase-locked to `SBS17b` (`r=+0.9421`, `P*=11.5 bp`, `R²=0.78–0.83`)** (`benchmarks/results/a2_mechanistic/A2_MECHANISTIC_RESULTS.md`) | Done |
| **A3** | **DONE ✅** Published `Baymer` & `Roulette v5.2` germline residual audit on held-out `chr22` + pre-frozen confirmation on untouched `chr20` & `chr18` | Exact published Zenodo `7843023` ODD-chrom-trained `Baymer` (`3/5/7/9-mer`, strictly held out on even chroms) + Harvard `Roulette v5.2` `chr22` rates (trained genome-wide on gnomAD; rate column quantized to 59–100 values) vs `1000G` 30x NYGC rare `AC<=2` SNVs (`1,211,913` sites on `chr22`, plus untouched `chr20` & `chr18`) | **PASSED (4/4 Steer-6/7 null gates `0–1/20`):** ODD-trained `Baymer` shows `16/16` strictly monotone `3→5→7→9-mer` AUROC/$\Delta\text{LL}$ gains and sharp pairwise collapse on `chr22`/`chr20`/`chr18`, while exposing non-stationary AT-rich (`GC<0.36`) megabase-domain `A>C` (`A[A>C]G`/`T[A>C]A`) & regional GC-gradient residuals on `chr18` (`High-GC>=0.41` reproduces `chr22` `1/0`); on `C>T_CpG`, **`Roulette_v5.2` closes `Baymer_9mer`'s distal CpG-island residuals (`0/20, 0/190`, `0.62` vs `0.56` AUROC, `6.2× ΔLL`)** via methylation (`benchmarks/results/a3_germline/A3_GERMLINE_RESULTS.md`) | Done |
| **A4** | **DONE ✅** Structural model-class comparators (`mutation_motif`-class, `pmsignature`-class) & `SMN1` floor diagnostic | Exact structural reproductions of `±2 bp` saturated 5-mer log-linear & 30-bp independent-position model classes on `nonPCAWG` WGS (`90:10` split, Steer 12) + `SMN1` exon 7 (`davidmccandlish/vcregression`) order spectrum & floor-clipping sensitivity check (Steer 15) | **PASSED:** At `90:10`, 5-mer model class clears `0/5` o2 inside `±2 bp` across all 4 signatures and Indep-30 clears `0/28` o1 on 3/4 signatures, while **`46.5%–93.8%` of WEFT order-2 $G^2$** lies strictly outside `±2 bp`; `SMN1` floor diagnostic shows `16.6%` `<=0.01%` censoring inflates apparent `GE_Pairwise` o3 (`14/56` vs `5/56` on truncated active subset; outcome-truncated `SMN1` hits not carried into figures) (`benchmarks/results/a4_comparators/A4_COMPARATORS_RESULTS.md`) | Done |

---

### Workstream B — Deep Neural Network Residual Audit (`SpliceAI` on Local RTX 4070)
*Goal: Demonstrate Track 2 residual auditing on a flagship 10-kb deep residual CNN (`SpliceAI`), not just statistical/k-mer/MaxEnt models.*

| ID | Task | Data / Tool | Gate / Exit Criterion | Est. Time (Local) |
|---|---|---|---|---|
| **B1** | **DONE ✅** Set up `SpliceAI-10k` GPU inference + held-out benchmark builder | Exact PyTorch CUDA port (`python/spliceai_torch.py`, `BatchNorm1d(eps=1e-3)`) loading official Illumina Keras `spliceai{1..5}.h5` on RTX 4070; GENCODE v46 `MANE_Select` strictly held-out test chroms `chr7+chr9` (`1,527` genes: `62,968` 5'SS `L=40` + `63,436` 3'SS `L=40`) + native `hg38` `BRCA2` exon 17 `±5 kb` (`CAG\|GCAAGT`) | **PASSED:** Positive control `BRCA2` ex17 `WT(GC)=0.9281 / GT=0.9946 / AT=0.1855`; `chr7` 5'SS `0.9402 vs 0.0042`, 3'SS `0.9475 vs 0.0009`; `106.9 Mb` scored in `310s` (`0.34 Mb/s`) + `8,078` Wong constructs in `68s` (`benchmarks/b1_build_splicing_datasets.py`) | Done |
| **B2** | **DONE ✅** Calibrated latent-scale residual audit of `SpliceAI-10k` vs `MaxEntScan` (with power bounds & hard decoys) | (a) Held-out `chr9` random decoys (`L=40`, `n=29k`); (b) **Unbiased shared-domain hard decoys (`6.5 <= MaxEnt <= 9.2`) across all 5 official test chroms (`chr1` cal $\to$ `chr3+5+7+9` audit, 56k GPU windows)** + planted-effect power gates; (c) Zero-shot Wong 2018 5'SS MPSA in native `BRCA2` exon 17 (`n_test=6,078`) | **PASSED (all null gates cleared; Steers 11, 13, 14 applied):** `MaxEntScan` clears 5'SS core o3 (`100/220 -> 0/220`) and shows robust intronic-vs-intronic 3'SS branchpoint residuals (`-25..-21`, `(-22,-21), (-25,-23)`) on both random & hard decoys (5'SS flank hits carry the 90%-intronic decoy caveat); on shared-domain hard decoys, `SpliceAI-10k` boundary subset (`0.01<p<0.99`, `W=255.4/202.4`, 10-site residual concentration `4%`, MANE label noise `5%/2%`) yields `0/38, 0/703` with explicit power bound (95% 5'SS / 60% 3'SS power at `β=1.2` [`3.3×` OR], underpowered at `β<=0.8`); on Wong 2018 canonical `GT`, zero-shot `SpliceAI-10k` achieves **`R²=0.774`** (matching assay-trained pairwise; P7 overall `0.707`) with `6/7` assay-vs-genome main-effect shifts (`GC` `R²=0.063` is assay noise floor) (`benchmarks/results/b2_spliceai/B2_SPLICEAI_RESULTS.md`) | Done |

---

### Workstream C — Rust Core Unification, Second External Audit & `v1.0` Freeze
*Goal: Unify CLI diagnostics across all 3 modes, close every remaining audit item, and freeze a clean installable `weft v1.0.0` binary.*

| ID | Task | Details | Gate / Exit Criterion | Est. Time |
|---|---|---|---|---|
| **C1** | **DONE ✅** Unify per-shape diagnostics & `min-P` across all 3 CLI modes + Steers 6–8 Rust core | Within-stratum weighted residual centering + exact Fisher `--score-input` ANOVA (`hoeffding.rs`/`perm.rs`); unified `perm_mean`, `perm_sd`, `p_adj_minp`, `perm_max_o1/o2_q80/q95` across all 3 modes; `--matched-offsets` for single-leg `±1` pairs; hard error on `>256` factorial strata without `--factorial-pooled`; `rust/tests/cli_integration.rs` | **PASSED:** `9/9` unit + `3/3` CLI tests + `verify_rust_parity.py` (`< 5e-9`), zero warnings; Steers 6–10 closed in `docs/SECOND_PASS_AUDIT_RESPONSE.md` | Done |
| **C2** | **DONE (Passes 1–5) ✅** | All five external audit passes (`docs/interim_audit.md` Steers 1–19) resolved in `INTERIM_AUDIT_RESPONSE.md` through `FIFTH_PASS_AUDIT_RESPONSE.md` (roadmap synchronized, live 40-rep parametric-bootstrap refit-with-selection null, pre-frozen `Baymer` confirmation on untouched `chr20` & `chr18` + `chr18` AT-domain residual localization) | All Steers 1–19 closed cleanly; cleared for **C3 (`v1.0.0`)** and **D1–D3 (Final Figures & Manuscript Draft)** | Done |
| **C3** | **Release & packaging polish (`v1.0.0`)** | Minimal reproducible `examples/` demo script (runs in <5 s), version/CLI-args provenance in `summary.json`, clean `cargo install --path rust`, update `README.md`, tag `v1.0.0` | Fresh build + `examples/` passes cleanly from scratch | ~20 min |

---

### Workstream D — Final Paper Figures, Tables & Manuscript Assembly
*Goal: Freeze all quantitative claims, figures, and supplementary tables on the tagged `v1.0.0` binary.*

| ID | Deliverable | Content |
|---|---|---|
| **D1** | **Final 5-Figure Main Panel (`python/viz.py` + `python/viz_skyscraper.py`, 300 DPI PNG + PDF)** | **Fig 1:** Amari $(\eta,\theta)$ unified architecture + multiplicity collapse + E6 300-null calibration & speed/RSS scaling.<br>**Fig 2:** APOBEC3A/B epistasis map (`SBS2` vs `SBS13` stratified `dd` + `P>=0.95`/linear-`TCA` purity control, `(-3,+1)`/`(-4,+2)` WC LOR & stem-length titration, order-3 `(-4,-3,+2)` stacking, external `nonPCAWG` replication).<br>**Fig 3:** Pan-cancer feature atlas (`SBS17a/b` & `SBS28` `10.29 bp` periodic A/T phasing [hypothesized nucleosome phasing], `SBS7a` UV, `MMR/MSI_T` alternating dinucleotides, `SBS4` smoking, `POLE` `SBS10a` `+2..+6` asymmetry, stratified `dd`).<br>**Fig 4:** Track 2 Mutation-Model Residual Audits (**6-floor strictly nested `3→5→7→9→11-mer → WEFT` 3D skyscraper `fig_skyscraper_3d.png` at 90:10 with `W`, `ΔLL`, and refit-bootstrap calibration — LOCKED IN FOR PAPER!** + strictly held-out ODD-chrom `Baymer` `3→9-mer` germline ladder confirmed on `chr22`/`chr20`/`chr18` + `Roulette` `C>T_CpG` methylation closure).<br>**Fig 5:** Track 3 Splicing Latent-Scale Residual Audits (`MaxEntScan` 3'SS branchpoint residuals vs power-bounded `SpliceAI-10k` shared-domain 5-chrom hard decoys + Wong 2018 `BRCA2` `Linear` vs `GE` vs `MaxEntScan` vs zero-shot `SpliceAI-10k` `GT` transfer). |
| **D2** | **Main & Supplementary Tables** | Table 1: Competitive landscape & structural white space; Table 2: E6 300-null + PCAWG/nonPCAWG o2/o3 + miscalibrated-link, planted-effect power, & refit-in-the-loop null gates; Table 3: Feature-level pan-cancer discovery & external `nonPCAWG` replication; Table 4: Power-bounded residual audit summaries (`W_tot`, `effN`, `ΔLL`, effect sizes, hit counts) across all audited models. |
| **D3** | **Manuscript Draft (`paper/`)** | Abstract, Introduction (honest non-claims + white space), Results (3 tracks, feature-level framing), Methods (exact IPF/Hoeffding/stratified `dd`/Knijnenburg GPD math), Discussion (scope boundaries & limitations). |

---

## Recommended Execution Order (Starting Next)

1. **A1 (`nonPCAWG` external WGS replication + `POLE` `SBS10a/b`) + A2 (dose-response)** — highest immediate scientific leverage (~30 min total, 217 MB download via Windows `curl.exe`!).
2. **C1 (unify `perm_mean`/`min-P` across `discrete`/`continuous` + CLI integration tests)** — quick clean Rust polish before running A3/B2.
3. **B1–B2 (`SpliceAI` GPU residual audit on RTX 4070)** + **A3–A4 (published `Baymer`/`Roulette` germline audit + `mutation_motif`/`vcregression` checks)**.
4. **C2 (Second full audit pass)** → **D1–D3 (Final figures, freeze `v1.0.0`, manuscript draft)**.

## Changelog
- **2026-11-28:** Created `docs/ROADMAP.md` after completing Days 1–5 (`P1–P7`, Rust CLI, E6 audit, locked PCAWG scan, interim audit response, P6/P7 residual audits, draft figures `fig1–fig4`).
- **2026-11-29:** Completed **A1–A2** (`nonPCAWG` external replication + `POLE`/`SBS4`/`SBS28` + dose-response), **C1 / Second-Pass Audit Closure** (Steers 6–10), **6-floor `3→11-mer → WEFT` skyscraper**, **B1–B2** (official 5-model `SpliceAI-10k` GPU vs `MaxEntScan` audit on held-out `chr9` 5'SS/3'SS `L=40` + Wong 2018 `BRCA2` exon 17 MPSA), **A3** (published ODD-chrom `Baymer` vs `Roulette v5.2` germline audit on held-out `chr22`), and **A4** (`mutation_motif`, `pmsignature`, `vcregression` 3-locus Wong 2018 comparators). **All Workstream A & B experimental milestones are now 100% COMPLETE!**
