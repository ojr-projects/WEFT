# WEFT: Session Handoff (Read This First)

*Updated 2026-11-28 after Day-4 `P5` Locked 50/50 PCAWG WGS Pan-Cancer Discovery & Held-Out Confirmation (CLEAR PASS).*

## 1. Current State

- **Repo:** `~/code/WEFT` (`git@github.com:ojr-projects/WEFT.git`, branch `main`, noreply git email already configured locally; commit and push freely).
- **Theory & Novelty Audit:** `docs/THEORY_AND_PLAN.md` (novelty check against ~20 methods incl. `mutation_motif`, `pmsignature`, `Baymer`, `kmerPaPa`, `Roulette`, `MuRaL`, `MaxEntScan`, `vcregression`, `SQUID`, `SHAP-IQ`; unified Amari dual $(\eta, \theta)$ theory; benchmark matrix; predictions `P1–P7`; kill criteria).
- **Playbook:** `docs/DEV_INSIGHTS.md` (carried over from Comsequent & HASTUR).
- **Day-1 Falsification Pilot:** `pilot/weft_pilot.py` + `pilot/PILOT_RESULTS.md` (all gates `P1–P4`, `P7` PASSED).
- **Day-3 Production Rust PEXT CLI (`rust/` + `python/weft_cli.py`):**
  - Standalone CLI `rust/target/release/weft` (`discrete`, `factorial`, `continuous`, plain/`.gz`/stdin TSV, runtime `BMI2` `_pext_u64`, orders $k=1..3$, up to $L=64$, `< 5e-9` parity with Python pilot, E6 300-null-screen BH `q=0.05` FDR = `0` false calls, `500k` windows `k≤2` `R=1000` in `1.20s` / `72 MB` RSS).
- **Day-4 `P5` Locked 50/50 Pan-Cancer WGS Discovery & Confirmation (`benchmarks/results/p5_pcawg/P5_PCAWG_RESULTS.md`):**
  - **Dataset:** Open-access ICGC PCAWG WGS (`23.16M` consensus MAF records $\to$ `10.82M` high-purity $P \ge 0.70$ SigProfiler SBS assignments across `1,831` unique donors, `hg19` repeat-masked uppercase `±15 bp` windows + `1:3` locally matched `±500 bp` trinucleotide controls).
  - **Locked Split (`benchmarks/splits/pcawg_donor_split_v1.tsv`, SHA256 `854ecdf2...`, committed prior to MAF download completion):** `920` discovery / `911` held-out validation donors (`0` overlap).
  - **Phase 0 WGS Null Gate (19 cohorts, control-vs-control):** o1 FWER `2/19`, o2 FWER `1/19` (`5.3%`), mean $\lambda_2 = 0.993$ (**PASS**).
  - **Locked Replication (Discovery $\to$ Held-Out Validation, `R=2,000`, `--exclude-offsets -1,1`):**
    - **Order-2:** **`244/275` (`88.7%`)** confirmed (`p_adj_val <= 0.05` & 4×4 `LOR` Pearson `r > 0.50`, typical `r = 0.85–0.996`). Comparator blind spots: `100%` invisible to `pmsignature` (order-1), `97.1%` (`237/244`) invisible to `mutation_motif` (`±2 bp`), `65.2%` (`159/244`) invisible to `Baymer` (`±4 bp` 9-mer).
    - **Order-3:** **`12/12` (`100%`)** pure 3-way triples confirmed across **4 signatures**: **`SBS2` `(-4,-3,+2)`** (`G2_val=145.0`, `p=5.68e-12`, pure 3-way co-stacking of `G-T...C` / `C-T...G` in APOBEC3A 3-nt hairpin stems!), **`SBS7a`** (`(-4,-3,-2)`, `(-5,-4,-3)`), **`SBS17a`** (`(-4,-3,-2)`, `(-6,-5,-4)`), and **`SBS17b`** (`7` triples out to `(+7,+8,+9)`).
    - **Signature-Specificity `2×2` Factorial `dd` (Disc $\to$ Val vs. matched-pyrimidine `SBS5_C`/`SBS3_T`):** `SBS1` vs `SBS5_C` = `0/0` (clean negative control); **`SBS2` vs `SBS5_C`** = `1/1` (`(-4,+2)` ONLY, `G2_dd_val=437`, `r=0.99`, WC `+0.22`); **`SBS2` vs `SBS13`** = `6/6` (cancels shared `(-4,+2)` hairpin and exposes `SBS13`-specific 3'-downstream `(+2,+3)` `G2_dd_val=456` / `(+6,+7)` UNG/REV1 repair epistasis!); and **7 distinct non-APOBEC signatures** (`SBS7a`, `SBS17a`, `SBS17b`, `SBS18`, `MMR_MSI_T`, `SBS9`, `SBS22`) show confirmed signature-specific beyond-`±2 bp` `dd` epistasis (**P5 CLEAR PASS**, gate required $\ge 3$).

## 2. Environment & Cached Local Data

- **Python:** `~/micromamba/envs/nanomotif/bin/python` (NumPy 2.0, SciPy 1.18, Pandas 3.0; note: `matplotlib` is not installed in `nanomotif` yet — install or check another env if plotting).
- **Rust:** `~/.cargo/bin/cargo` and `rustc` installed. Reference PEXT code is in `~/code/hastur/src/main.rs`.
- **Reference genome on disk:** `/home/oliver/data/chip/_downloads/hg38.fa.gz` (soft-masked hg38).
- **Cached pilot data (gitignored under `data/pilot/`):**
  - `data/pilot/mpsa_data.csv.gz` (Wong 2018 5'SS MPSA, 30,483 sequences)
  - `data/pilot/tcga_blca/TCGA-BLCA_snvs.tsv.gz` (79 open-access hg38 MAFs, 56,902 SNVs)
  - `data/pilot/tcga_skcm/TCGA-SKCM_snvs.tsv.gz` (25 open-access hg38 MAFs, 113,729 SNVs)

## 3. Next Steps (Day 5+ Priorities)

1. **Track 2 Residual Audits (`P6`) & Track 3 Splicing Benchmark (`P7` full):**
   - Audit held-out prediction residuals $r_i = y_i - \hat f(x_i)$ of **`Baymer` / `Roulette` / `MuRaL`** (mutation rates, e.g., held-out germline / APOBEC mutations) and **`MaxEntScan` / `SpliceAI`** (splicing), plus Wong 2018 order-3 residuals & `vcregression` per-order $R^2$ comparison and `BRCA2` vs. `SMN1` factorial `dd`.
2. **Publication-Grade 2D Sequence-Epistasis Contact Maps (`python/viz.py`):**
   - Install `matplotlib` (or use an env with it) and render iconic 2D contact maps (diagonal = order-1, upper triangle = order-2 IPF/Hoeffding, lower triangle = factorial `dd` or residual audit, side panel = Amari/Hoeffding per-order spectrum) for `SBS2` vs `SBS13`, `SBS7a`, `SBS17b`, `MMR_MSI_T`, and Track 2 residual audits!
3. *(Optional extension for `P5`):* Add open-access **POLE (`TCGA-UCEC`/`COAD`)** with CDS-frame-matched controls or `nonPCAWG` WGS (`WGS_Other.20180413.simple.gz`) to round out the atlas with `SBS10a/b`.

## 4. Standing User Preferences & Lessons

- **No CRISPR real-data analyses** (PAM, Cas, editing).
- **Never `pkill -f`** with a pattern matching the command line itself; list PIDs first with `[p]attern`.
- **Never commit large data files or AWS/secret identifiers**; `data/` and `target/` are gitignored.
- **Keep `DEV_INSIGHTS.md` discipline:** real-genome nulls before power claims, oracle checks on every truth/null source, locked splits before discovery, and honest reporting of confounders (e.g., WXS exon/intron bleed).
