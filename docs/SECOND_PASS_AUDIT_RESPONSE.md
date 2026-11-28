# Response to Second-Pass Interim Audit (`docs/interim_audit.md`, Pass 2 at `87426d4`)

*Completed 2026-11-28. Closes Steers 6–10 and Workstream C1 before running `A3` (published `Baymer`/`Roulette`) and `B1–B2` (`SpliceAI` GPU).*

---

## Executive Summary of Resolutions

| Steer / Item | Root Issue Diagnosed | Fix Implemented & Verification |
|---|---|---|
| **Steer 6** *(Continuous stratum pooling & threshold inflation)* | Pooled `F`-statistic + within-stratum shuffling preserved non-zero stratum residual means on miscalibrated models, inflating thresholds (`19–154`) and breaking cross-model comparability. | Implemented **within-stratum weighted residual centering** ($\sum_{i\in s} w_i \tilde y_i = 0$ identically) + unified `perm_mean`, `perm_sd`, `p_adj_minp`, `perm_max_o1/o2_q80/q95` across all 3 CLI modes (`rust/src/perm.rs`, `io.rs`). Verified via Rust unit test (`test_continuous_miscalibrated_strata_eliminates_inflation`), CLI test, and **miscalibrated-link null gates** on both PCAWG (`SBS2` `0/20, 3/20`, `SBS17b` `1/20, 1/20`, `q80=(3.88–4.01, 3.24–3.37)`) and Wong 2018 5'SS (`1/20, 1/20, 1/20`). All 18 nested skyscraper floors now share an identical nominal bar (`q80_o1 = 3.61–4.01`, `q80_o2 = 3.05–3.26`). |
| **Steer 7** *(Latent-scale score test)* | Output-scale ANOVA on nonlinear/logistic/global-epistasis models did not test missing latent-scale terms (`GE_Pairwise` showed `5/9` spurious order-1 hits). | Generalized `hoeffding.rs` + `perm.rs` to exact Fisher-weighted score ANOVA (`--score-input` with `u = y - p, w = p(1-p)` for logistic; `u = g'(η)(y - g(η)), w = [g'(η)]²` for global epistasis). Re-running P7 on exact Gauss–Newton latent scores eliminated ALL spurious order-1 hits (`GE_Additive` `o1=0/9, o2=5/36`; `GE_Pairwise` `o1=0/9, o2=0/36, o3=2/84`; `GE_Order3` `o1=0/9, o3=0/84`). |
| **Steer 8** *(APOBEC `(-3,+1)` closing pair & single-leg `±1` testing)* | Excluding `±1` from all orders hid the true 3-nt loop closing stem pair `(-3,+1)`, making the `(-3,+1)+(-4,+2)` 2-bp stem appear as a 3-way `(-4,-3,+2)` term. | Added `--matched-offsets` (`-1,1`) in Rust (`main.rs`, `perm.rs`) that excludes matched offsets from order-1 and excludes `(-1,+1)` from order-2 while testing all single-leg `±1` pairs (`(-3,+1)`, `(-2,-1)`, `(+1,+2)`). Null gate with `--matched-offsets -1,1` passed `0/7` o1, `0/7` o2 (`λ2 = 0.913–0.995`). In `nonPCAWG SBS2`, **`(-3,+1)` jumped directly to #2 genome-wide (`G² = 611.7`, `wc_lor = +0.281`)**. True stem titration from `(-3,+1)` (`L0 → L5+`) shows exact thermodynamic nucleation: `1.00× → 0.99× (L1) → 1.55× (L2) → 1.89× (L3) → 2.45× (L4) → 4.13× (L5+)` (`4.23×` in PCAWG val; flat `1.00–1.06×` in `SBS5_C`). |
| **Steer 9** *(`SBS17` true periodicity & `cA/cB` swap bug)* | `±15 bp` held only ~2 cycles (`P* = 11.5 bp`) and `a2_mechanistic_doseresponse.py` swapped `cA` (fg) and `cB` (bg). | Fixed `cA`/`cB` sign in `a2_mechanistic_doseresponse.py`. Extracted **`±75 bp` repeat-masked windows (`150` flanking bp = ~14 full helical turns)** + `1:3` local controls for `nonPCAWG` `SBS17b`, `SBS17a`, `SBS28`, and `SBS3_T`. Across distal `±16..±75 bp` (zero local-flank confounding), exact sinusoidal fits lock directly onto **`P* = 10.29 bp` (`R² = 0.7527`) for `SBS17b`**, **`P* = 10.29 bp` (`R² = 0.7713`) for `SBS17a`**, and **`P* = 10.32 bp` (`R² = 0.4828`) for `SBS28`** (all peaking at `AT_peak ≈ -1.2 to -1.4 bp`), vs `R²@10.3 = 0.025` (`amp = 0.0076`) in `SBS3_T`! (Still framed carefully as sequence-measured `10.3 bp` periodicity consistent with nucleosome rotational phasing until crossed directly against experimental dyad maps.) |
| **Steer 10** *(`SBS2 vs SBS13` assignment purity `P ≥ 0.95` & hypermutated tumors)* | Up to 30% non-APOBEC contamination at `P ≥ 0.70` could differ between C>T and C>G. | Re-extracted `SBS2` (`n=85,064`) and `SBS13` (`n=123,377`) strictly from **49 APOBEC-hypermutated `nonPCAWG` WGS tumors** (`≥2k` & `≥40%` APOBEC) at **`P ≥ 0.95`**. Stratified `dd` (`q80 = 29.3`) got **stronger**: `19` pairs (`(+2,+3)` `G² = 1,010.0, p = 4.6×10⁻¹⁶³`; `(+6,+7)` `G² = 117.7, p = 5.5×10⁻¹⁶`). Restricting further to **single trinucleotide `TCA` + zero hairpin (`stem3 = 0 & stem4 = 0`) at `P ≥ 0.95`** (`24,163` vs `22,555`) still yielded **`7` genome-wide significant pairs** (`(+2,+3)` `G² = 161.9, p = 1.4×10⁻¹⁰`; `(+6,+7)` `G² = 49.4, p = 2.0×10⁻⁴`). |
| **Code items** | Silent `>64` strata fallback in `factorial`; missing `min-P` / `q80` in `discrete` & `continuous`; CLI integration tests. | Raised stratified `factorial` support to `256` strata and made `>256` without `--factorial-pooled` a hard error (tested in `cli_integration.rs`). Unified `p_adj_minp`, `perm_mean`, `perm_sd`, `perm_max_o1/o2_q80/q95` across all 3 modes. All `9/9` unit tests + `3/3` CLI tests + `verify_rust_parity.py` (`< 5e-9`) pass cleanly. |

---

## Key Updated Numbers (Exact Stratified Score Tests)

### 1. P6 6-Floor Strictly Nested Skyscraper (`3 → 5 → 7 → 9 → 11-mer → WEFT`, Exact Logit Score Test)
Every floor across `SBS2`, `SBS7a`, and `SBS17b` now shares an identical nominal permutation threshold (`q80_o1 ∈ [3.61, 4.01]`, `q80_o2 ∈ [3.05, 3.26]`):

- **`SBS2`:** `3-mer (o1=15, o2=18)` → `5-mer (12, 17)` → `7-mer (14, 12)` → `9-mer (14, 11)` → `11-mer (14, 11; (-4,+2) F2=28.1)` → **`WEFT sparse (217p): val_LL=0.5494, o1=5, o2=3 (max F2=5.3)`**.
- **`SBS7a`:** `3-mer (27, 49)` → `5-mer (19, 40)` → `7-mer (23, 35)` → `9-mer (22, 30)` → `11-mer (23, 28; (-5,-4) F2=61.1)` → **`WEFT sparse (541p): val_LL=0.5011, o1=5, o2=11 (max F2=5.2)`**.
- **`SBS17b`:** `3-mer (28, 158)` → `5-mer (26, 113)` → `7-mer (25, 89)` → `9-mer (27, 87)` → `11-mer (27, 84; (-8,-7) F2=104.5)` → **`WEFT sparse (1,045p): val_LL=0.4498, o1=4, o2=7 (max F2=4.6)`**.
*(Note: As flagged in Steer 7, the WEFT roof serves as an in-window closure check on discovery-selected pairs while the key held-out predictive metrics are the validation log-losses above; independent published-model audits follow in `A3` and `B2`.)*

### 2. P7 Wong 2018 5'SS Held-Out Audit (Exact Gauss–Newton Latent-Scale Score Test)
| Model | Held-Out Test $R^2$ | Resid `o1/9` | Resid `o2/36` | Resid `o3/84` | Top Surviving Latent-Scale Interactions |
|---|---:|---:|---:|---:|---|
| `Raw_y` | `-0.0001` | `8` | `15` | `10` | `(-1,+2) 137.0`, `(+2,+3) 67.5`, `(+2,+5) 46.8` |
| `Linear_Order1` | `0.1899` | `3` | `13` | `12` | Global saturation artifacts across all orders |
| `GE_Additive` | `0.5631` | **`0`** | **`5`** | **`0`** | `(+5,+6) 62.7`, `(-2,-1) 27.4`, `(-3,-2) 24.8` |
| `MaxEntScan_GE` | `0.5714` | **`5`** | **`3`** | **`0`** | `(+5,+6) 25.8`, `(-2,+3) 23.9`, `(-3,+3) 14.0` |
| `GE_Pairwise` | `0.7070` | **`0`** | **`0`** | **`2`** | `(+2,+3,+4) F3=6.3`, `(-3,+2,+6) F3=5.4` |
| `GE_Order3` | `0.7366` | **`0`** | `1` | **`0`** | Closure check |

---

## Artifacts
- Rust core: [`rust/src/{hoeffding,count,perm,io,main}.rs`](../rust/src/perm.rs), [`rust/tests/cli_integration.rs`](../rust/tests/cli_integration.rs)
- Closure harness & JSON: [`benchmarks/second_pass_closure.py`](../benchmarks/second_pass_closure.py), [`benchmarks/results/second_pass_closure/second_pass_closure.json`](../benchmarks/results/second_pass_closure/second_pass_closure.json)
- Updated score-test skyscraper: [`benchmarks/results/figures/fig_skyscraper_3d.png`](../benchmarks/results/figures/fig_skyscraper_3d.png)
