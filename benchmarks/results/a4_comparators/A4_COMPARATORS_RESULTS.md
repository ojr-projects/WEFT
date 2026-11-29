# Workstream A4 Results: Structural Model-Class Comparators & Splicing Floor Diagnostic

*(Updated in Round 3 per Steers 12 & 15: switched to a 90:10 train:audit split to eliminate 50:50 fitting-noise doubling, uses accurate model-class labels and share of $G^2$ outside $\pm 2\text{ bp}$, drops the broken `IKBKAP` fallback and cross-locus null overclaim, and adds an uncensored `SMN1` active-regime floor diagnostic.)*

**Script:** [a4_published_comparators.py](../../a4_published_comparators.py)  
**Machine-Readable Artifact:** [a4_summary.json](a4_summary.json)

---

## Executive Summary

1. **Structural `mutation_motif`-class ($\pm 2\text{ bp}$ saturated 5-mer log-linear model) & `pmsignature`-class (30-bp independent-position additive model) on external `nonPCAWG` WGS (`90:10` split, fitting-noise factor $1 + n_{\text{te}}/n_{\text{tr}} = 1.11\times$):**
   - Eliminating 50:50 fitting-noise doubling immediately restores exact home-regime calibration: the **$\pm 2\text{ bp}$ 5-mer model class** clears **`0/5` order-2 residuals inside $\pm 2\text{ bp}$ on all four signatures** (`0/2` order-1 on `SBS7a`, `SBS17b`, `SBS4`), and the **independent-position 30-bp model class** clears **`0/28` order-1 residuals on `SBS2`, `SBS7a`, `SBS17b`** (`1/28` on `SBS4`).
   - Meanwhile, **`46.5%–93.8%` of WEFT's total order-2 $G^2$ information** (`93.8%` `SBS2`, `82.9%` `SBS17b`, `62.8%` `SBS7a`, `46.5%` `SBS4`) lies strictly outside the $\pm 2\text{ bp}$ horizon (leaving `3–25/28` order-1 and `4–13/434` order-2 blind spots on `±15 bp` at `n_te ≈ 21.5k`), and the independent-position model misses `1–16` pairwise interactions (`14` `SBS7a`, `16` `SBS17b`).
2. **Wong et al. (2018) `SMN1` Exon 7 Order Spectrum & Floor-Clipping Diagnostic (Steer 15):**
   - In the raw 3-locus `psi_9nt.txt` table (`n = 30,056` shared 9-mers from `davidmccandlish/vcregression`), `SMN1` has `16.6%` of variants at the `<= 0.01%` PSI floor (`61.4% < 1%`) and `IKBKAP` has `25.8%` at the floor (`98.6% < 1%`), whereas `BRCA2` in `psi_9nt.txt` is the same exon already analyzed in P7 (`mpsa_data.csv.gz`).
   - On floor-clipped `SMN1`, `GE_Pairwise` reports `14/56` order-3 hits (`o1=0/8, o2=0/28`) because a monotonic link cannot smooth a 16.6% point mass at the clip floor (`GE_Add` barely moves over linear: `0.2049 -> 0.2074`).
   - Restricting strictly to the **uncensored active regime (`PSI >= 1.0%`, `n_te = 1,742`)**, where the monotonic link works cleanly (`Lin o1 = 0.1693 -> GE_Add = 0.2817 -> GE_Pair = 0.5572`), drops the order-3 count from `14` to **`5/56`** (`(-3,-2,-1)[6.6], (-1,+2,+3)[5.0], (+2,+3,+4)[5.0], (+2,+4,+5)[4.7]`, with `o1=0/8, o2=0/28`). Because selecting `PSI >= 1.0%` truncates on the outcome in both training and test, those remaining 5 hits are not biologically interpretable and are **not carried into manuscript figures** — the diagnostic serves solely to demonstrate Steer 15 (that floor censoring inflates apparent order-3 residuals unless modeled with a count-based or censored likelihood).

---

## 1. Structural 5-mer (`mutation_motif`-class) & Independent-Position (`pmsignature`-class) Controls (`90:10` Split)

Evaluated on external `nonPCAWG` WGS (`n_train ≈ 195,000`, `n_audit ≈ 21,600`, `W_tot ≈ 4,360–5,296`, `64` bins, `--score-input`, `matched_offsets = [-1, +1]`):

| Signature | Share of WEFT o2 $G^2$ Outside `±2 bp` | 5-mer Class Home `±2 bp` (o1, o2) | 5-mer Class Full `±15 bp` Leaks (o1, o2) | Indep-30 Class Home o1 | Indep-30 Class Missed o2 | Test LL (`Null / 5-mer / Indep30`) |
|---|---:|---:|---:|---:|---:|---|
| **`SBS2`** | **93.8%** | `(1/2, 0/5)` | `(3/28, 4/434)` | **0 / 28** | 1 / 434 | `0.6931 / 0.6790 / 0.6758` |
| **`SBS7a`** | **62.8%** | `(0/2, 0/5)` | `(8/28, 9/434)` | **0 / 28** | **14 / 434** | `0.6931 / 0.6313 / 0.6256` |
| **`SBS17b`** | **82.9%** | `(0/2, 0/5)` | `(25/28, 13/434)` | **0 / 28** | **16 / 434** | `0.6931 / 0.6355 / 0.5891` |
| **`SBS4`** | **46.5%** | `(0/2, 0/5)` | `(8/28, 0/434)` | 1 / 28 | 1 / 434 | `0.6931 / 0.6806 / 0.6764` |

*(Note: These are exact structural reproductions of the $\pm 2\text{ bp}$ saturated log-linear and 30-bp independent-position model classes rather than external package binaries; the `90:10` split eliminates the `2.0×` fitting-noise artifact observed under `50:50` splitting.)*

---

## 2. `SMN1` Exon 7 Order Spectrum & Floor-Clipping Diagnostic (Steer 15)

| `SMN1` Subset (`85:15` Split) | $n_{\text{test}}$ | Linear $R^2$ (`o1 / o2 / o3`) | `GE_Add` $\to$ `GE_Pair` $R^2$ | `GE_Additive` (`o1, o2, o3`) | `GE_Pairwise` (`o1, o2, o3`) | Top Surviving `GE_Pairwise` o3 |
|---|---:|---|---|---:|---:|---|
| All `SMN1` (16.6% clipped at `<=0.01%` floor) | 4,509 | `0.2049 / 0.5030 / 0.6424` | `0.2074 -> 0.5293` | `0/8, 17/28, 8/56` | `0/8, 0/28, 14/56` | Inflated by floor spike |
| **Active `SMN1` (`PSI >= 1.0%`, uncensored)** | 1,742 | `0.1693 / 0.5273 / 0.6511` | **`0.2817 -> 0.5572`** | `0/8, 1/28, 11/56` | **`0/8, 0/28, 5/56`** | `(-3,-2,-1)[6.6], (-1,+2,+3)[5.0], (+2,+3,+4)[5.0], (+2,+4,+5)[4.7]` |
