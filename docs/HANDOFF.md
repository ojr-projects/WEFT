# WEFT: Session Handoff (Read This First)

*Updated 2026-11-28 after Day-3 Production Rust PEXT CLI build, parity checks, and E6 100-null-screen real-genome audit (all gates PASS).*

## 1. Current State

- **Repo:** `~/code/WEFT` (`git@github.com:ojr-projects/WEFT.git`, branch `main`, noreply git email already configured locally; commit and push freely).
- **Theory & Novelty Audit:** `docs/THEORY_AND_PLAN.md` (novelty check against ~20 methods incl. `mutation_motif`, `pmsignature`, `Baymer`, `kmerPaPa`, `Roulette`, `MuRaL`, `MaxEntScan`, `vcregression`, `SQUID`, `SHAP-IQ`; unified Amari dual $(\eta, \theta)$ theory; benchmark matrix; predictions `P1–P7`; kill criteria).
- **Playbook:** `docs/DEV_INSIGHTS.md` (carried over from Comsequent & HASTUR).
- **Day-1 Falsification Pilot:** `pilot/weft_pilot.py` + `pilot/PILOT_RESULTS.md` (all gates `P1–P4`, `P7` PASSED).
- **Day-3 Production Rust PEXT CLI (`rust/` + `python/weft_cli.py`):**
  - Standalone CLI `rust/target/release/weft` with subcommands `discrete`, `factorial`, `continuous`, plain/`.gz`/stdin TSV I/O, runtime `BMI2` hardware `_pext_u64` dispatch (4-shape L1-batched fast path for $L \le 32$, dual-`u64` wide path up to $L = 64$), orders $k = 1, 2, 3$, exact $2 \times 4^k$ & $2 \times 2 \times 4^k$ IPF, Amari per-order KL ($k=1,2,3$), pre-factored Cholesky weighted $4^k$ ANOVA, order-wise EB shrinkage, deterministic thread-count-independent stratified Westfall–Young max-$T$ + Knijnenburg AD-gated profile-MLE GPD tail, and frozen-strata diagnostics (`n_permutable_strata`, `frac_permutable_fg`).
  - **Parity & Oracles (`benchmarks/verify_rust_parity.py`):** 6/6 Rust unit tests + `< 5e-9` numerical parity against `pilot/weft_pilot.py` across discrete, factorial `dd`, continuous ANOVA, wide `L=40` ($\pm 20\text{ bp}$), pure order-3 discrete/continuous oracles (Amari-3 error `1.2e-11`), exact thread determinism (`1` vs `16` threads = `0.0` diff), and real Wong 2018 5'SS MPSA (`N=30,483`, `k=1..3`, `R=500` in `0.067s`, finding `22/84` order-3 epistatic triples led by `(-1,+2,+3)`). *(Also caught & fixed two real Day-1 pilot bugs: missing RNA `U` in `pilot/weft_pilot.py` `BASE_LUT`, and interleaved-vs-concatenated `st_i` stratum misalignment in `pilot/p1_real_genome_nulls.py`.)*
  - **E6 100-Null-Screen Real-Genome BH FDR Audit (`benchmarks/e6_null_screen_audit.py`, `hg38 chr1`, $\pm 15\text{ bp}$, $R=1{,}000$, `exclude_offsets=[-1,1]`):**
    - Repeat-masked `matched_all` (`100` screens, `k=1..3`, `mean_cli=0.71s`): o1 FWER `2/100` (`BH=0`, `KS_p=0.526`, $\lambda=1.001$), o2 FWER `1/100` (`BH=0`, `KS_p=0.505`, $\lambda=1.017$), o3 FWER `5/100` (`BH=0`, `KS_p=0.993`, $\lambda=1.056$).
    - Repeat-masked `matched_gc_hard` (`100` screens, `k=1..2`, `0.04s`): o1 `2/100` (`BH=0`, `KS_p=0.387`, $\lambda=1.010$), o2 `8/100` (`BH=0`, `KS_p=0.101`, $\lambda=1.002$).
    - Unmasked with repeats `matched_all` (`100` screens, `k=1..2`, `0.02s`): o1 `2/100` (`BH=0`, `KS_p=0.998`, $\lambda=0.979$), o2 `6/100` (`BH=0`, `KS_p=0.560`, $\lambda=1.025$).
    - Oracle-fail unmatched GC (`10` screens): `10/10` o1 & `10/10` o2 (`BH=10/10`).
  - **Benchmarks (`benchmarks/bench_rust_core.py`, Ryzen 9 7900X 24T):** `500k` windows (`L=30`, `k≤2`, `R=1000`) = `1.20s` / `72 MB` RSS; `100k` windows (`L=30`, `k≤3`, `R=1000`) = `2.50s` / `44 MB` RSS; `200k` factorial `dd` (`L=30`, `k≤2`, `R=1000`) = `1.11s` / `51 MB` RSS; `100k` continuous (`L=30`, `k≤2`, `R=1000`) = `1.17s` / `29 MB` RSS.

## 2. Environment & Cached Local Data

- **Python:** `~/micromamba/envs/nanomotif/bin/python` (NumPy 2.0, SciPy 1.18, Pandas 3.0; note: `matplotlib` is not installed in `nanomotif` yet — install or check another env if plotting).
- **Rust:** `~/.cargo/bin/cargo` and `rustc` installed. Reference PEXT code is in `~/code/hastur/src/main.rs`.
- **Reference genome on disk:** `/home/oliver/data/chip/_downloads/hg38.fa.gz` (soft-masked hg38).
- **Cached pilot data (gitignored under `data/pilot/`):**
  - `data/pilot/mpsa_data.csv.gz` (Wong 2018 5'SS MPSA, 30,483 sequences)
  - `data/pilot/tcga_blca/TCGA-BLCA_snvs.tsv.gz` (79 open-access hg38 MAFs, 56,902 SNVs)
  - `data/pilot/tcga_skcm/TCGA-SKCM_snvs.tsv.gz` (25 open-access hg38 MAFs, 113,729 SNVs)

## 3. Next Steps (Day 4+ Priorities)

1. **Locked Pan-Cancer Multi-Signature Discovery Scan (`P5`):**
   - Pull open-access cohorts across **POLE (`TCGA-UCEC` / `COAD`)**, **MMR/MSI**, **UV (`SKCM`)**, **APOBEC3A vs. APOBEC3B (`BLCA`/`BRCA`)**, **smoking (`LUAD`)**, and ideally **WGS** (PCAWG open-access / germline singletons) — or strictly CDS-frame-matched controls for WXS (avoiding the $\pm 250\text{ bp}$ exon/intron bleed diagnosed in `P3`).
   - Register a SHA256-locked **50/50 donor discovery vs. held-out confirmation split** before inspecting discovery hits; benchmark head-to-head against `mutation_motif` ($\pm 2\text{ bp}$), `pmsignature`, and `Baymer`.
2. **Track 2 Residual Audits (`P6`) & Iconic 2D Contact-Map Visualization:**
   - Audit held-out prediction residuals $r_i = y_i - \hat f(x_i)$ of **`Baymer` / `Roulette` / `MuRaL`** (mutation rates) and **`MaxEntScan` / `SpliceAI`** (splicing), plus Wong 2018 order-3 residuals and `BRCA2` vs. `SMN1` factorial `dd`.
   - Build publication-grade **2D sequence-epistasis contact maps** (diagonal = order-1, upper triangle = order-2 IPF/Hoeffding, lower triangle = factorial `dd` or residual audit, side panel = Amari/Hoeffding per-order spectrum) — and wire cleanly for `~/code/Hassering` integration if desired.

## 4. Standing User Preferences & Lessons

- **No CRISPR real-data analyses** (PAM, Cas, editing).
- **Never `pkill -f`** with a pattern matching the command line itself; list PIDs first with `[p]attern`.
- **Never commit large data files or AWS/secret identifiers**; `data/` and `target/` are gitignored.
- **Keep `DEV_INSIGHTS.md` discipline:** real-genome nulls before power claims, oracle checks on every truth/null source, locked splits before discovery, and honest reporting of confounders (e.g., WXS exon/intron bleed).
