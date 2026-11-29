# WEFT Master Roadmap: Day 5 → v1.0 Release & Manuscript Submission

*Created 2026-11-28 (at commit `80fe779`). Supersedes the Day-0 schedule in `docs/THEORY_AND_PLAN.md` §5.3 as the single master plan (`DEV_INSIGHTS.md` §4).*

> **Current State (Read This First):**
> - **All Day 1–5 pre-registered gates (`P1–P7`) PASSED**, standalone Rust PEXT CLI (`rust/target/release/weft`) built and verified (`< 5e-9` parity, E6 300-null-screen BH `q=0.05` = `0` false calls, `500k` windows in `1.20s` / `72 MB` RSS).
> - **First interim audit (`docs/interim_audit.md`) addressed in full (`docs/INTERIM_AUDIT_RESPONSE.md`):** exact stratified $S \times 2 \times 2 \times 4^k$ factorial IPF eliminated Simpson pooling bias (`q80 = 28.8–29.4` across all 12 contrasts), `SBS17a/b` deconvolved as `~10.3 bp` nucleosome minor-groove rotational phasing, PCAWG order-3 nulls passed (`0/6`, $\lambda_3 \approx 1.00$), Steer-5 heteroscedastic residual nulls passed on both PCAWG (`1/40` o1, `2/40` o2) and Wong 2018 5'SS (`2/20` o1, `0/20` o2, `0/20` o3).
> - **Four draft publication figures rendered & verified** (`benchmarks/results/figures/fig1–fig4`).
> - **Local hardware remains sufficient for every phase below** (Ryzen 9 7900X 24T + RTX 4070 12 GB + 380 GB free disk; no AWS box needed unless pulling full multi-100 GB gnomAD WGS VCFs).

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
| **A3** | **DONE ✅** Published `Baymer` & `Roulette v5.2` germline residual audit on held-out `chr22` | Exact published Zenodo `7843023` ODD-chrom-trained `Baymer` (`3/5/7/9-mer`) + Harvard `Roulette v5.2` base-resolution `chr22` rates vs `1000G` 30x NYGC rare `AC<=2` SNVs (`1,211,913` unique non-repeat sites, `100.00%` ref match, spatial 50/50 cal→audit split) | **PASSED (4/4 Steer-6/7 null gates `0–1/20`):** Exposes **orthogonal blind spots**: on `C>T_CpG`, `Baymer_9mer` leaks distal CpG-island proxies (`o1=5/20, o2=4/190`), whereas **`Roulette_v5.2` clears `0/20, 0/190` (`+0.061 AUROC`, `6.2× ΔLL`)**; conversely on `A>G`/`C>G`/`C>A`/`A>C`, `Roulette`'s 7-mer kernel leaks the **`±4 bp` 9-mer ring** (`A>G`: `o2=7/190`, `(+3,+4)[8.5], (-4,-3)[4.9]`; `C>G`: `o2=6/190`) which ODD-trained `Baymer_9mer` cuts sharply (`4/190`, `3/190`, `0/190` on `A>C`), while distal `±5..±10 bp` context persists in both (`benchmarks/results/a3_germline/A3_GERMLINE_RESULTS.md`) | Done |
| **A4** | **DONE ✅** Published comparator sanity controls (`mutation_motif`, `pmsignature`, `vcregression` + 3-locus Wong 2018) | Exact `±2 bp` 5-mer log-linear (`mutation_motif`) & 30-bp independent-position (`pmsignature`) on `nonPCAWG` WGS (`SBS2, SBS7a, SBS17b, SBS4`) + `vcregression` (`davidmccandlish/vcregression`) 3-locus Wong 2018 5'SS (`32,768` 9-mers across `SMN1` ex7, `BRCA2` ex17, `IKBKAP` ex20) | **PASSED:** **`85.0%–95.1%` of WEFT o2 pairs (`50.6%–93.3%` $G^2$)** lie strictly outside `mutation_motif`'s `±2 bp` horizon; `pmsignature` clears o1 while missing `5–51` pairs; `SMN1` ex7 reproduces `vcregression` (`o1/o2/o3 R² = 0.203/0.500/0.633`) and `GE_Pairwise` passes `o1=0/8, o2=0/28` while isolating **`17/56` order-3 triples** on `SMN1` (`(+2,+3,+4)[21.6]`) & `4/56` on `BRCA2`; cross-locus `SMN1 -> BRCA2` shifts main effects (`o1=7/8`) while conserving pairwise grammar (`o2=0/28`) (`benchmarks/results/a4_comparators/A4_COMPARATORS_RESULTS.md`) | Done |

---

### Workstream B — Deep Neural Network Residual Audit (`SpliceAI` on Local RTX 4070)
*Goal: Demonstrate Track 2 residual auditing on a flagship 10-kb deep residual CNN (`SpliceAI`), not just statistical/k-mer/MaxEnt models.*

| ID | Task | Data / Tool | Gate / Exit Criterion | Est. Time (Local) |
|---|---|---|---|---|
| **B1** | **DONE ✅** Set up `SpliceAI-10k` GPU inference + held-out benchmark builder | Exact PyTorch CUDA port (`python/spliceai_torch.py`, `BatchNorm1d(eps=1e-3)`) loading official Illumina Keras `spliceai{1..5}.h5` on RTX 4070; GENCODE v46 `MANE_Select` strictly held-out test chroms `chr7+chr9` (`1,527` genes: `62,968` 5'SS `L=40` + `63,436` 3'SS `L=40`) + native `hg38` `BRCA2` exon 17 `±5 kb` (`CAG\|GCAAGT`) | **PASSED:** Positive control `BRCA2` ex17 `WT(GC)=0.9281 / GT=0.9946 / AT=0.1855`; `chr7` 5'SS `0.9402 vs 0.0042`, 3'SS `0.9475 vs 0.0009`; `106.9 Mb` scored in `310s` (`0.34 Mb/s`) + `8,078` Wong constructs in `68s` (`benchmarks/b1_build_splicing_datasets.py`) | Done |
| **B2** | **DONE ✅** Calibrated latent-scale residual audit of `SpliceAI-10k` vs `MaxEntScan` | (a) Strictly held-out `chr9` 5'SS (`L=40`, `n=29,044`) & 3'SS (`L=40`, `n=29,240`), Platt-calibrated on `chr7`; (b) Zero-shot Wong 2018 5'SS MPSA in native `BRCA2` exon 17 (`n_test=6,078`, `3,054 GT + 3,024 GC`) | **PASSED (5/5 Steer-6/7 null gates cleared):** On `chr9`, `MaxEntScan` leaks `28/38` o1 & `51/703` o2 (5'SS flanks) and `15/38` o1 & `26/703` o2 (3'SS `-25..-21` branchpoint + `(-9,-5)` PPT), while **`SpliceAI-10k` (`AUROC=0.99974/0.99980`) passes with `0/38, 0/703, core 0/220`!** Yet on Wong 2018 MPSA (`BRCA2` ex17), `SpliceAI-10k` fails (`R²=0.658`, `o1=8/8, o2=8/28, o3=2/56`): non-canonical `GC` collapses (`R²=0.063`, `(-1,+2)/(+2,+5)`), and even canonical `GT` (`R²=0.774`) retains U1-snRNA duplex-stacking epistasis (`o2=7/21, o3=5/35`: `(-2,-1), (+5,+6), (+3,+4), (-3,-2,+3)`) (`benchmarks/results/b2_spliceai/B2_SPLICEAI_RESULTS.md`) | Done |

---

### Workstream C — Rust Core Unification, Second External Audit & `v1.0` Freeze
*Goal: Unify CLI diagnostics across all 3 modes, close every remaining audit item, and freeze a clean installable `weft v1.0.0` binary.*

| ID | Task | Details | Gate / Exit Criterion | Est. Time |
|---|---|---|---|---|
| **C1** | **DONE ✅** Unify per-shape diagnostics & `min-P` across all 3 CLI modes + Steers 6–8 Rust core | Within-stratum weighted residual centering + exact Fisher `--score-input` ANOVA (`hoeffding.rs`/`perm.rs`); unified `perm_mean`, `perm_sd`, `p_adj_minp`, `perm_max_o1/o2_q80/q95` across all 3 modes; `--matched-offsets` for single-leg `±1` pairs; hard error on `>256` factorial strata without `--factorial-pooled`; `rust/tests/cli_integration.rs` | **PASSED:** `9/9` unit + `3/3` CLI tests + `verify_rust_parity.py` (`< 5e-9`), zero warnings; Steers 6–10 closed in `docs/SECOND_PASS_AUDIT_RESPONSE.md` | Done |
| **C2** | **DONE (Passes 1–3) ✅** | All three external audit passes (`docs/interim_audit.md` Steers 1–15) resolved in `INTERIM_AUDIT_RESPONSE.md`, `SECOND_PASS_AUDIT_RESPONSE.md`, and `THIRD_PASS_AUDIT_RESPONSE.md` (`total_weight`/`eff_n`, planted-effect power gates, unbiased shared-domain 5-chrom `SpliceAI`, 90:10 skyscraper + refit-in-the-loop null gate, stratified order-3 factorial, honest `Roulette`/Wong/`SMN1` framing) | All Steers 1–15 addressed cleanly (Steer 3 floor acknowledged transparently) | Done |
| **C3** | **Release & packaging polish (`v1.0.0`)** | Minimal reproducible `examples/` demo script (runs in <5 s), version/CLI-args provenance in `summary.json`, clean `cargo install --path rust`, update `README.md`, tag `v1.0.0` | Fresh build + `examples/` passes cleanly from scratch | ~20 min |

---

### Workstream D — Final Paper Figures, Tables & Manuscript Assembly
*Goal: Freeze all quantitative claims, figures, and supplementary tables on the tagged `v1.0.0` binary.*

| ID | Deliverable | Content |
|---|---|---|
| **D1** | **Final 5-Figure Main Panel (`python/viz.py` + `python/viz_skyscraper.py`, 300 DPI PNG + PDF)** | **Fig 1:** Amari $(\eta,\theta)$ unified architecture + multiplicity collapse + E6 300-null calibration & speed/RSS scaling.<br>**Fig 2:** APOBEC3A/B contact map (`SBS2` vs `SBS13` stratified `dd`, `(-4,+2)` WC LOR, order-3 `(-4,-3,+2)` stem stacking, external `nonPCAWG` replication).<br>**Fig 3:** Pan-cancer feature atlas (`SBS17b` 10.3-bp nucleosome wave, `SBS7a` UV, `MMR/MSI_T` alternating dinucleotides, `SBS4` smoking, `POLE` `SBS10a` `+2..+6` asymmetry, repaired stratified `dd` across all signatures).<br>**Fig 4:** Track 2 Mutation-Model Residual Audits (**6-floor strictly nested `3→5→7→9→11-mer → WEFT` 3D skyscraper `fig_skyscraper_3d.png` — LOCKED IN FOR PAPER!** + published `Baymer`/`Roulette` germline audit).<br>**Fig 5:** Track 3 Splicing Latent-Scale Residual Audits (Wong 2018 `Linear` vs `GE` vs `MaxEntScan` vs `SpliceAI` + `vcregression` order spectrum). |
| **D2** | **Main & Supplementary Tables** | Table 1: Competitive landscape & structural white space; Table 2: E6 300-null + PCAWG o2/o3 + Steer-5 heteroscedastic residual null gates; Table 3: Feature-level pan-cancer discovery & external `nonPCAWG` replication; Table 4: Residual-completeness certificates across all audited models. |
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
