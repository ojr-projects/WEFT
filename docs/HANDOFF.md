# WEFT: Session Handoff (Read This First)

*Written 2026-11-28 at the end of Day-1 falsification pilot (all gates PASS).*

## 1. Current State

- **Repo:** `~/code/WEFT` (`git@github.com:ojr-projects/WEFT.git`, branch `main`, noreply git email already configured locally; commit and push freely).
- **Theory & Novelty Audit:** `docs/THEORY_AND_PLAN.md` (novelty check against ~20 methods incl. `mutation_motif`, `pmsignature`, `Baymer`, `kmerPaPa`, `Roulette`, `MuRaL`, `MaxEntScan`, `vcregression`, `SQUID`, `SHAP-IQ`; unified Amari dual $(\eta, \theta)$ theory; benchmark matrix; predictions `P1–P7`; kill criteria).
- **Playbook:** `docs/DEV_INSIGHTS.md` (carried over from Comsequent & HASTUR).
- **Day-1 Falsification Pilot:** `pilot/weft_pilot.py` + `pilot/PILOT_RESULTS.md`.
  - **All Day-1/2 gates PASSED (clear GO):**
    - Synthetic & oracle checks (`pilot/test_synthetic_oracles.py`): Amari Pythagorean error `7.5e-17`; zero-marginal WC hairpin `0` o1 / exact `[(-6,+3), (-5,+2), (-4,+1)]`; factorial `dd` cancels shared stem; continuous weighted ANOVA zero leakage on correlated DNA; synthetic null FWER `1/20` (o1), `0/20` (o2), $\lambda_2=1.011$.
    - `P1/P2` real-genome `hg38 chr1` nulls (`pilot/p1_real_genome_nulls.py`): repeat-masked `matched_all` `0/20`, `matched GC-selected` `0/20` ($\lambda_2=1.016$), unmatched GC oracle-fail `10/10`; unmasked `matched_all` `2/20`, `matched GC-selected` `0/20` ($\lambda_2=1.010$).
    - `P3` TCGA-BLCA APOBEC3A (`pilot/p3_apobec_tcga_pilot.py`, 40,746 unique C>T/G loci, `11.3s`): exonic null `0/0` ($\lambda_2=1.038$); de novo recovery (no folding prior) of 3-nt hairpin loop stems `(-4,+2)` ($G^2=973.7$, WC LOR `+0.267` vs `-0.089`), `(-3,+1)` ($G^2=580.6$), `(-5,+3)` ($G^2=216.2$) and 4-nt stems `(-4,+1)`, `(-5,+2)`.
    - `P4` 2×2 Factorial `dd` (`pilot/p4_factorial_dd_blca_vs_skcm.py`, BLCA APOBEC vs. SKCM UV, `16.0s`): collapsed bulk $\lambda$ from `6.01` $\to$ `1.385` (`1.311` TpC-only), cancelled all distal WXS exon/intron bleed artifacts, and left 18/276 pairs strictly inside `[-5, +5]` cleanly separating APOBEC3A WC hairpins from UV extended CPD couplings (`(-2,-1)`, `(+1,+2)`, `(-1,+2)`, `(-2,+1)`).
    - `P7` Wong 2018 5'SS MPSA (`pilot/p7_mpsa_5ss_pilot.py`, `0.90s`): additive residual audit yields `0/9` o1 and `10/36` FWER epistatic pairs (`(-1,+3)`, `(-2,-1)`, ...); pairwise residual audit returns `0/9` o1 and `0/36` o2 (exact PASS certificate).

## 2. Environment & Cached Local Data

- **Python:** `~/micromamba/envs/nanomotif/bin/python` (NumPy 2.0, SciPy 1.18, Pandas 3.0; note: `matplotlib` is not installed in `nanomotif` yet — install or check another env if plotting).
- **Rust:** `~/.cargo/bin/cargo` and `rustc` installed. Reference PEXT code is in `~/code/hastur/src/main.rs`.
- **Reference genome on disk:** `/home/oliver/data/chip/_downloads/hg38.fa.gz` (soft-masked hg38).
- **Cached pilot data (gitignored under `data/pilot/`):**
  - `data/pilot/mpsa_data.csv.gz` (Wong 2018 5'SS MPSA, 30,483 sequences)
  - `data/pilot/tcga_blca/TCGA-BLCA_snvs.tsv.gz` (79 open-access hg38 MAFs, 56,902 SNVs)
  - `data/pilot/tcga_skcm/TCGA-SKCM_snvs.tsv.gz` (25 open-access hg38 MAFs, 113,729 SNVs)

## 3. Next Steps (Day 3+ Priorities)

1. **Production Rust PEXT Core (`rust/`):**
   - Port anchored $4^k$ PEXT counting (`u64` 2-bit packed windows up to $L=32$, plus N-mask) with orders **$k = 1, 2, 3$** across $\pm 15\text{–}25\text{ bp}$ ($435$ pairs of $16$ cells; $4{,}060$ triples of $64$ cells).
   - Implement exact $2 \times 4^k$ IPF, $2 \times 2 \times 4^k$ factorial `dd` IPF, Amari per-order KL, exact weighted $4^k$ ANOVA / Hoeffding continuous mode, order-wise EB shrinkage, and stratified additive Westfall–Young max-$T$ ($R = 1{,}000\text{–}5{,}000$) + Knijnenburg GPD tail (with `exclude_positions` for conditioned offsets).
   - **Verification gates:** byte/numerical parity with `pilot/weft_pilot.py` on order-1/2 fixtures, AND an **E6-style 100-null-screen BH FDR audit** verifying deep-tail GPD calibration across many screens.
2. **Locked Pan-Cancer Multi-Signature Discovery Scan (`P5`):**
   - Pull open-access cohorts across **POLE (`TCGA-UCEC` / `COAD`)**, **MMR/MSI**, **UV (`SKCM`)**, **APOBEC3A vs. APOBEC3B (`BLCA`/`BRCA`)**, **smoking (`LUAD`)**, and ideally **WGS** (PCAWG open-access / germline singletons) — or strictly CDS-frame-matched controls for WXS (avoiding the $\pm 250\text{ bp}$ exon/intron bleed diagnosed in `P3`).
   - Register a SHA256-locked **50/50 donor discovery vs. held-out confirmation split** before inspecting discovery hits; benchmark head-to-head against `mutation_motif` ($\pm 2\text{ bp}$), `pmsignature`, and `Baymer`.
3. **Track 2 Residual Audits (`P6`) & Iconic 2D Contact-Map Visualization:**
   - Audit held-out prediction residuals $r_i = y_i - \hat f(x_i)$ of **`Baymer` / `Roulette` / `MuRaL`** (mutation rates) and **`MaxEntScan` / `SpliceAI`** (splicing), plus Wong 2018 order-3 residuals and `BRCA2` vs. `SMN1` factorial `dd`.
   - Build publication-grade **2D sequence-epistasis contact maps** (diagonal = order-1, upper triangle = order-2 IPF/Hoeffding, lower triangle = factorial `dd` or residual audit, side panel = Amari/Hoeffding per-order spectrum) — and wire cleanly for `~/code/Hassering` integration if desired.

## 4. Standing User Preferences & Lessons

- **No CRISPR real-data analyses** (PAM, Cas, editing).
- **Never `pkill -f`** with a pattern matching the command line itself; list PIDs first with `[p]attern`.
- **Never commit large data files or AWS/secret identifiers**; `data/` and `target/` are gitignored.
- **Keep `DEV_INSIGHTS.md` discipline:** real-genome nulls before power claims, oracle checks on every truth/null source, locked splits before discovery, and honest reporting of confounders (e.g., WXS exon/intron bleed).
