# Workstream A3 Results: Published `Baymer` (Zenodo `7843023`) vs `Roulette v5.2` Base-Resolution Germline Residual Audit on Held-Out `chr22`

**Engine:** WEFT Rust CLI (`--score-input`, exact Fisher latent-scale score ANOVA, 64 $\hat p$-quantile strata with within-stratum weighted residual centering, $R = 1{,}000$ permutations, FWER $\le 0.05$)  
**Published Models Audited (External Precomputed Rate Tables — Not Refitted Proxies):**
- **`Baymer` (`3-, 5-, 7-, 9-mer`):** Adams et al. (2023 *PLOS Genetics*, Zenodo `7843023`), strictly **ODD-chromosome-trained** posterior rates (`ODD.nfe_min_ac_2.nc_accessibility_mask.summary_json_converted.csv`) $\rightarrow$ **100% strictly out-of-sample on EVEN chromosome `chr22`**.
- **`Roulette v5.2`:** Seplyarskiy et al. (2023 *Nature Genetics*, Harvard BWH `22_rate_v5.2_TFBS_correction_all.tsv.gz`), base-resolution `GRCh38` `chr22` mutation rates combining 7-mer local context with CpG methylation, TFBS, and chromatin/epigenetic features.

**Held-Out Germline Variant Benchmark (`chr22`, `GRCh38`):**
- **Source:** 1000 Genomes 30x NYGC high-coverage `chr22` (`PASS`, biallelic SNVs, `AN >= 5,000`, rare `AC <= 2` singletons & doubletons) intersected with `Roulette v5.2` callable `chr22` (`109.3M` site-allele rows, **`100.00%` reference base match** to `GRCh38`), restricted to non-RepeatMasker unique uppercase `ACGT` $\pm 10\text{ bp}$ windows (`L = 20`, offsets `-10..-1, +1..+10`).
- **Size:** `1,211,913` sites (`406,936` rare `AC <= 2` germline SNVs + `804,977` non-polymorphic callable controls from the exact same `Roulette` domain).
- **Strict spatial calibration/audit split on `chr22`:** Proximal 50% of `chr22` calibrates the 2-parameter case-control prior Platt link; distal 50% is strictly held out for all AUROC, $\Delta\text{LL}$, null gates, and WEFT residual audits.
- **Script & Artifact:** [a3_germline_chr22_audit.py](../../a3_germline_chr22_audit.py), [a3_summary.json](a3_summary.json)

---

## Executive Headline: Orthogonal Blind Spots Exposed Across Two Flagship Germline Models

WEFT reveals that `Baymer` (9-mer sequence tree) and `Roulette v5.2` (7-mer + epigenetics/methylation) exhibit **strictly complementary, coordinate-localized blind spots** invisible to aggregate AUROC alone:

1. **Where `Roulette v5.2` crushes `Baymer_9mer` — Epigenetic / CpG-Island Methylation (`C>T_CpG`):**
   - Pure sequence `Baymer_9mer` (`AUROC = 0.5605`, $\Delta\text{LL} = +0.00275$) leaks **`o1 = 5/20`** (`-7, +10, +2, -9`) and **`o2 = 4/190`** (`(+9,+10), (+4,+5), (+7,+8)`) because distal GC/CpG-rich flanks act as sequence proxies for unmethylated CpG islands.
   - **`Roulette_v5.2`** incorporates base-resolution methylation (`AUROC = 0.6212`, $\Delta\text{LL} = +0.01700$, **6.2× Baymer's log-likelihood gain**) and earns an **exact zero-blind-spot certificate: `o1 = 0/20` (`maxF = 3.2`), `o2 = 0/190` (`maxF = 2.5`)**.
   - Similarly on `C>A` and `C>G`, `Roulette_v5.2` slashes `Baymer_9mer`'s massive `+1` CpG transversion residual by **~10×** (`F(+1)`: `351.1 -> 29.2` on `C>A`; `290.8 -> 31.9` on `C>G`).
2. **Where `Baymer_9mer` exposes exact sequence-span blind spots in `Roulette v5.2` — The `±4 bp` 9-mer Boundary (`A>G`, `C>G`, `C>A`, `A>C`):**
   - Because `Roulette`'s sequence kernel stops at 7-mer ($\pm 3\text{ bp}$), WEFT pinpoints sharp residual interactions directly on the **`±4 bp` 9-mer ring** inside `Roulette v5.2`:
     - **`A>G`:** `Roulette_v5.2` leaks **`o1 = 11/20`** (`+3 [23.4], +4 [11.6], -3 [7.4]`) and **`o2 = 7/190`** led by **`(+3,+4) [8.5], (-4,-3) [4.9], (-4,-2) [4.6], (+1,+3) [4.1], (-2,+4) [4.0]`** — whereas ODD-trained `Baymer_9mer` clears `<=3 bp` completely (`0` hits) and cuts `o2` from `7 -> 4` (`maxF2 = 4.6`).
     - **`C>G`:** `Roulette_v5.2` leaks **`o1 = +3 [44.7], -3 [32.3]`** and **`o2 = 6/190`** (`(-3,-2) [6.1], (-3,-1) [5.7], (-4,-2) [4.7], (-2,+4) [4.3], (-4,-3) [3.9]`), vs `Baymer_9mer` `o2 = 3/190` (`maxF2 = 3.9`).
     - **`C>A`:** `Roulette_v5.2` still leaks **`(-4,-3) [6.5]`** and **`(+3,+4) [3.0]`** at the 9-mer boundary.
     - **`A>C`:** `Baymer_9mer` reduces `o1` to `1/20` and `o2` to **`0/190`**, whereas `Roulette_v5.2` still leaks `o1 = 5/20` (`+1, -3, +2, +4, -8`).
3. **Where BOTH published models still leak — Distal `±5..±10 bp` Sequence Context:**
   - Across `A>G` (`-5, +5, +6, +7`), `C>A` (`-5, +7, -7, -8`, `(+1,+8)`), `C>G` (`-5, +5, -7`), `A>T` (`+7`), and `C>T_nonCpG` (`+7, -10`), distal positions beyond the 9-mer span survive in **both** `Baymer_9mer` and `Roulette v5.2`.

---

## 1. Steer-6/7 Miscalibrated-Link Null Gates on Held-Out `chr22` (4/4 PASSED)

20 replicates per model using broken calibration (`sigmoid(0.60 * logit(p_true) + 0.40)`), `64` $\hat p$-quantile bins, `--score-input`, `L = 20`:

| Class & Model | Reps | FWER o1 ($\le 3/20$) | FWER o2 ($\le 3/20$) | Med `q80` (o1, o2) | Status |
|---|---:|---:|---:|---:|---|
| `C>T_all` — `Baymer_9mer` | 20 | **0 / 20** | **0 / 20** | `(3.69, 3.06)` | **PASS** |
| `C>T_all` — `Roulette_v5.2` | 20 | **0 / 20** | **1 / 20** | `(3.71, 3.11)` | **PASS** |
| `A>G` — `Baymer_9mer` | 20 | **0 / 20** | **1 / 20** | `(3.65, 3.04)` | **PASS** |
| `A>G` — `Roulette_v5.2` | 20 | **1 / 20** | **1 / 20** | `(3.66, 3.06)` | **PASS** |

---

## 2. Full Head-to-Head Held-Out `chr22` Audit Table (Distal 50% Audit Split, `L=20`, `R=1,000`)

Every model sits on an identical nominal score-test null bar (`q80_o1 = 3.50–3.79`, `q80_o2 = 2.96–3.18`). Reported `o1` / `o2` counts use max-T FWER $\le 0.05$ (`summary.json`).

| Germline Class (`n_audit` / `fg`) | Model | AUROC | $\Delta\text{LL}$ vs Null | o1 (`sig/20`) | max $F_1$ (`q80`) | o2 (`sig/190`) | max $F_2$ (`q80`) |
|---|---|---:|---:|---:|---:|---:|---:|
| **`C>T_all`** (`195,010` / `98,603`) | `Null_Const` | 0.50000 | +0.00000 | 20 / 20 | 16583.3 (`3.71`) | 17 / 190 | 33.6 (`3.05`) |
| | `Baymer_3mer` | 0.71938 | +0.11575 | 8 / 20 | 160.8 (`3.71`) | 15 / 190 | 24.1 (`3.09`) |
| | `Baymer_5mer` | 0.73097 | +0.11819 | 7 / 20 | 31.8 (`3.65`) | 9 / 190 | 9.8 (`3.13`) |
| | `Baymer_7mer` | 0.73467 | +0.11949 | 5 / 20 | 9.6 (`3.67`) | 5 / 190 | 4.5 (`3.08`) |
| | **`Baymer_9mer`** | 0.73601 | +0.12016 | **2 / 20** | 9.3 (`3.66`) | **4 / 190** | 4.0 (`3.08`) |
| | **`Roulette_v5.2`** | **0.74234** | **+0.12529** | **3 / 20** | 7.2 (`3.64`) | **0 / 190** | 3.3 (`3.11`) |
| **`C>T_CpG`** (`44,077` / `38,928`) | `Null_Const` | 0.50000 | +0.00000 | 7 / 20 | 28.6 (`3.66`) | 9 / 190 | 7.7 (`3.01`) |
| | `Baymer_7mer` | 0.55426 | +0.00223 | 6 / 20 | 9.7 (`3.50`) | 5 / 190 | 4.6 (`3.01`) |
| | **`Baymer_9mer`** | 0.56050 | +0.00275 | **5 / 20** | 9.2 (`3.63`) | **4 / 190** | 4.3 (`2.96`) |
| | **`Roulette_v5.2`** | **0.62115** | **+0.01700** | **0 / 20** | **3.2** (`3.61`) | **0 / 190** | **2.5** (`3.07`) |
| **`C>T_nonCpG`** (`150,932` / `56,123`) | `Null_Const` | 0.50000 | +0.00000 | 12 / 20 | 218.0 (`3.78`) | 9 / 190 | 19.1 (`3.13`) |
| | `Baymer_5mer` | 0.56353 | +0.00578 | 5 / 20 | 43.1 (`3.45`) | 5 / 190 | 6.7 (`3.13`) |
| | **`Baymer_9mer`** | 0.57193 | +0.00778 | **2 / 20** | 8.4 (`3.71`) | **0 / 190** | 3.5 (`3.15`) |
| | **`Roulette_v5.2`** | **0.58127** | **+0.00985** | **2 / 20** | 6.7 (`3.60`) | **0 / 190** | 2.7 (`3.18`) |
| **`A>G`** (`144,298` / `41,153`) | `Null_Const` | 0.50000 | +0.00000 | 16 / 20 | 1589.6 (`3.66`) | 27 / 190 | 149.0 (`3.06`) |
| | `Baymer_3mer` | 0.61987 | +0.02009 | 11 / 20 | 448.7 (`3.64`) | 24 / 190 | 139.9 (`3.06`) |
| | `Baymer_5mer` | 0.64937 | +0.03250 | 10 / 20 | 118.5 (`3.56`) | 12 / 190 | 12.4 (`3.08`) |
| | `Baymer_7mer` | 0.65802 | +0.03582 | 8 / 20 | 22.2 (`3.56`) | 5 / 190 | 9.0 (`3.04`) |
| | **`Baymer_9mer`** | 0.66203 | +0.03766 | **7 / 20** | **13.8** (`3.62`) | **4 / 190** | **4.6** (`3.07`) |
| | **`Roulette_v5.2`** | **0.66267** | **+0.03856** | **11 / 20** | 23.4 (`3.68`) | **7 / 190** | 8.5 (`3.05`) |
| **`C>A`** (`85,256` / `20,659`) | `Null_Const` | 0.50000 | +0.00000 | 13 / 20 | 1049.0 (`3.66`) | 24 / 190 | 37.0 (`3.07`) |
| | **`Baymer_9mer`** | 0.66324 | +0.03162 | 12 / 20 | 351.1 (`3.75`) | 7 / 190 | 7.2 (`3.06`) |
| | **`Roulette_v5.2`** | **0.68035** | **+0.04096** | **9 / 20** | **29.2** (`3.71`) | **3 / 190** | **6.5** (`3.08`) |
| **`C>G`** (`88,110` / `22,009`) | `Null_Const` | 0.50000 | +0.00000 | 12 / 20 | 626.0 (`3.72`) | 19 / 190 | 28.8 (`3.06`) |
| | **`Baymer_9mer`** | 0.63813 | +0.02500 | **7 / 20** | 290.8 (`3.69`) | **3 / 190** | **3.9** (`3.09`) |
| | **`Roulette_v5.2`** | **0.64566** | **+0.02654** | 8 / 20 | 44.7 (`3.63`) | 6 / 190 | 6.1 (`3.09`) |
| **`A>T`** (`43,972` / `9,866`) | `Null_Const` | 0.50000 | +0.00000 | 9 / 20 | 178.6 (`3.73`) | 16 / 190 | 20.5 (`3.10`) |
| | **`Baymer_9mer`** | **0.62659** | +0.02009 | 3 / 20 | **6.2** (`3.64`) | **1 / 190** | **3.7** (`3.05`) |
| | **`Roulette_v5.2`** | 0.62237 | **+0.02323** | **1 / 20** | 7.6 (`3.70`) | **1 / 190** | 4.0 (`3.08`) |
| **`A>C`** (`49,310` / `11,589`) | `Null_Const` | 0.50000 | +0.00000 | 7 / 20 | 90.8 (`3.69`) | 10 / 190 | 12.7 (`3.08`) |
| | **`Baymer_9mer`** | **0.60774** | +0.01366 | **1 / 20** | **6.5** (`3.79`) | **0 / 190** | **3.4** (`3.09`) |
| | **`Roulette_v5.2`** | 0.60387 | **+0.01395** | 5 / 20 | 8.3 (`3.71`) | **0 / 190** | 3.4 (`3.07`) |
