# Workstream A3 Results: Published `Baymer` (Zenodo `7843023`) vs `Roulette v5.2` Base-Resolution Germline Residual Audit on Held-Out `chr22`

*(Updated in Round 3 per Steer 13: adds explicit quantization, training-domain, and effect-size caveats on the `Roulette v5.2` comparison.)*

**Engine:** WEFT Rust CLI (`--score-input`, exact Fisher latent-scale score ANOVA, 64 $\hat p$-quantile strata with within-stratum weighted residual centering, $R = 1{,}000$ permutations, FWER $\le 0.05$)  
**Published Models Audited (External Precomputed Rate Tables — Not Refitted Proxies):**
- **`Baymer` (`3-, 5-, 7-, 9-mer`):** Adams et al. (2023 *PLOS Genetics*, Zenodo `7843023`), strictly **ODD-chromosome-trained** posterior rates (`ODD.nfe_min_ac_2.nc_accessibility_mask.summary_json_converted.csv`) $\rightarrow$ **100% strictly held out on EVEN chromosome `chr22`**.
- **`Roulette v5.2`:** Seplyarskiy et al. (2023 *Nature Genetics*, Harvard BWH `22_rate_v5.2_TFBS_correction_all.tsv.gz`), base-resolution `GRCh38` `chr22` mutation rates combining 7-mer local context with CpG methylation, TFBS, and chromatin/epigenetic features. *(Note: `Roulette` was trained genome-wide on gnomAD, which includes `chr22` and overlaps 1000G samples, so `Roulette` is not strictly held out from `chr22` in the way ODD-chromosome `Baymer` is.)*

**Held-Out Germline Variant Benchmark (`chr22`, `GRCh38`):**
- **Source:** 1000 Genomes 30x NYGC high-coverage `chr22` (`PASS`, biallelic SNVs, `AN >= 5,000`, rare `AC <= 2` singletons & doubletons) intersected with `Roulette v5.2` callable `chr22` (`109.3M` site-allele rows, **`100.00%` reference base match** to `GRCh38`), restricted to non-RepeatMasker unique uppercase `ACGT` $\pm 10\text{ bp}$ windows (`L = 20`, offsets `-10..-1, +1..+10`).
- **Size:** `1,211,913` sites (`406,936` rare `AC <= 2` germline SNVs + `804,977` non-polymorphic callable controls from the exact same `Roulette` domain).
- **Strict spatial calibration/audit split on `chr22`:** Proximal 50% of `chr22` calibrates the 2-parameter case-control prior Platt link; distal 50% is strictly held out for all AUROC, $\Delta\text{LL}$, null gates, and WEFT residual audits.
- **Script & Artifact:** [a3_germline_chr22_audit.py](../../a3_germline_chr22_audit.py), [a3_summary.json](a3_summary.json)

---

## Executive Headline

1. **Cleanest Published Sequence-Context Ladder (`Baymer` `3→5→7→9-mer`, strictly held out on `chr22`):**
   - Across all six germline substitution classes on strictly held-out EVEN `chr22`, WEFT's nominal score test (`q80_o1 ≈ 3.65, q80_o2 ≈ 3.06`, high Fisher power) tracks a **monotone, ring-by-ring collapse of residual blind spots** from `Baymer_3mer` $\to$ `5mer` $\to$ `7mer` $\to$ `9mer` (e.g., `C>T_nonCpG`: `o1 = 12 → 10 → 5 → 4 → 2`, `o2 = 9 → 9 → 5 → 2 → 0/190`; `A>G`: `o2 = 27 → 24 → 12 → 5 → 4/190`; `A>C`: `o2 = 10 → 9 → 6 → 1 → 0/190`; `A>T`: `o2 = 16 → 13 → 6 → 3 → 1/190`).
2. **Epigenetic / CpG-Island Methylation Closure (`C>T_CpG`):**
   - Pure sequence `Baymer_9mer` (`AUROC = 0.5605`, $\Delta\text{LL} = +0.00275$) leaks **`o1 = 5/20`** (`-7, +10, +2, -9`) and **`o2 = 4/190`** (`(+9,+10), (+4,+5), (+7,+8)`) because distal GC/CpG-rich flanks act as sequence proxies for unmethylated CpG islands.
   - **`Roulette_v5.2`**, which incorporates base-resolution CpG methylation, jumps to **`AUROC = 0.6212` (+0.061)** and **$\Delta\text{LL} = +0.01700$ (6.2× Baymer's gain)** and clears all residuals cleanly (**`o1 = 0/20` [`maxF = 3.2`], `o2 = 0/190` [`maxF = 2.5`]**).
   - Similarly on `C>A` and `C>G`, `Roulette_v5.2` slashes `Baymer_9mer`'s large `+1` CpG transversion residual by ~10× (`F(+1)`: `351.1 -> 29.2` on `C>A`; `290.8 -> 31.9` on `C>G`).
3. **Important Cautions on Small Residuals in `Roulette v5.2` & Distal `±5..±10 bp` Hits (Steer 13):**
   - **Rate quantization in distributed `Roulette` files:** The distributed `chr22` `Roulette` rate column is discretized to **`59–100` distinct values per mutation class** (~10% multiplicative steps), compared to `~54,000+` distinct values in `Baymer_9mer`. Residuals of 2–5% (`0.02–0.05` on the logit scale) fall within this published rate binning. Moreover, `Roulette`'s strongest residual hits in `A>G` (`+3 [23.4]`, `-3 [7.4]`) and `C>G` (`+3 [44.7]`, `-3 [32.3]`, `(-3,-2) [6.1]`) include positions **inside** its own 7-mer window as well as the `±4 bp` 9-mer boundary (`(+3,+4) [8.5]`, `(-4,-3) [4.9–6.5]`, `(-4,-2) [4.6–4.7]`).
   - **Effect sizes & open cause of distal `±5..±10 bp` hits:** The distal hits surviving in both models (`-5, +5, +6, +7, -10`) have modest effect sizes (`0.02–0.05` logit, i.e., ~2–5% relative rate shift). They are not removed by adjusting for outer-window GC fraction, but because cases are called rare variants in 1000G 30x WGS, their mechanistic cause remains open (potentially mixing genuine extended sequence mutagenesis with subtle context-dependent calling or filtering).
   - **Training-domain asymmetry:** ODD-trained `Baymer` is strictly held out from `chr22`, whereas `Roulette` was trained genome-wide on gnomAD (which includes `chr22` and overlaps 1000G individuals).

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

Every model sits on a nominal score-test null bar (`q80_o1 = 3.50–3.79`, `q80_o2 = 2.96–3.18`). Reported `o1` / `o2` counts use max-T FWER $\le 0.05$ (`summary.json`).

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
| | **`Roulette_v5.2`** | **0.66267** | **+0.03856** | 11 / 20 | 23.4 (`3.68`) | 7 / 190 | 8.5 (`3.05`) |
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

---

## 3. Pre-Frozen Confirmation on Two Untouched Even Chromosomes (`chr20` & `chr18`, Steers 18–19)

To test whether the strictly held-out ODD-chromosome `Baymer` `3→5→7→9-mer` ladder generalizes to data never opened during development, we ran the frozen A3 audit ([a3_confirm_even_chroms.py](../../a3_confirm_even_chroms.py), [a3_confirm_chr20_chr18.json](a3_confirm_chr20_chr18.json)) once on two previously unused even chromosomes:
- **`chr20`:** `2,476,916` unique uppercase `GRCh38` sites (`619,229` rare `AC <= 2` 1000G 30x SNVs + `1,857,687` 1:3 controls; `100.00%` ref match).
- **`chr18`:** `3,265,748` unique uppercase `GRCh38` sites (`816,437` rare `AC <= 2` 1000G 30x SNVs + `2,449,311` 1:3 controls; `100.00%` ref match).
- **Control-sampler note (Methods deviation from `chr22`):** On `chr22`, non-polymorphic controls were sampled from `Roulette v5.2`'s callable site list; because no `Roulette` table was downloaded for `chr20` or `chr18`, controls on `chr20`/`chr18` were sampled uniformly from all non-polymorphic uppercase `GRCh38` `ACGT` `±10 bp` windows. Rebuilding `chr22` with this unmasked sampler reproduces the original `Baymer_9mer` audit closely (`A>C`: `o1=1, o2=0` vs `1/0`; `A>G`: `10/3` vs `7/4`; `C>T_nonCpG`: `4/1` vs `2/0`; `A>T`: `3/0` vs `3/1`), confirming that the sampler difference does not drive the `chr18` residuals below.

**What confirms and what does not (Steer 19):**
- **Fit statistics (`AUROC` and $\Delta\text{LL}$):** Strictly monotone `3 → 5 → 7 → 9-mer` in all **`16 / 16`** class-by-chromosome ladders, reproducing `chr22` AUROC to 3–4 decimal places (e.g., `A>G` `Baymer_9mer`: `0.6620 / 0.6621 / 0.6629`).
- **Order-2 pairwise residuals:** Collapse sharply from `Null` to `9-mer` across every class (monotone from `3-mer → 9-mer` in `15 / 16` cases; `chr18 C>T_CpG` ticks `19 → 20` between `3-mer` and `5-mer` before falling to `12 → 8`, and `C>T_all` ticks `+1` at `Null → 3-mer`). However, **`chr18 A>C` is a clear outlier** (`o2 = 12/190` at 9-mer with `maxF2` rising `11.01 → 12.44` from 7-mer to 9-mer, vs `0/190` on both `chr22` and `chr20`).
- **Order-1 main-effect residuals:** Drop with $k$ on `chr20` for `A>G`, `C>A`, `A>T`, and `A>C`, barely move on `chr20 C>T_nonCpG` (`12 → 13 → 12 → 11`), and **do not fall with $k$ on `chr18`** for `C>T_all` (`17 → 18 → 18 → 17`), `C>T_nonCpG` (`13 → 15 → 15 → 15`), or `A>C` (`16 → 15 → 17 → 16`). Every audit sits on the same nominal score-test null bar (`q80_o1 = 3.44–3.78`, `q80_o2 = 2.98–3.18`).

| Class | Unused Chrom | Audit $W_{\text{tot}}$ (`9-mer`) | `Baymer` AUROC (`3 → 5 → 7 → 9-mer`) | `Baymer` $\Delta\text{LL}$ (`3 → 9-mer`) | Order-1 (`Null → 3 → 5 → 7 → 9-mer`) | Order-2 (`Null → 3 → 5 → 7 → 9-mer`) | `maxF1` / `maxF2` (`9-mer`) |
|---|---|---:|---|---|---|---|---|
| **`C>T_all`** | `chr20` | 81,556 | `0.7049 → 0.7176 → 0.7211 → 0.7225` | `+0.08949 → +0.09309` | `20 → 16 → 14 → 13 → 13` | `32 → 33 → 30 → 24 → 17` | `18.3` / `7.7` |
| | `chr18` | 90,417 | `0.6859 → 0.6989 → 0.7022 → 0.7034` | `+0.07906 → +0.08263` | `20 → 17 → 18 → 18 → 17` | `37 → 38 → 34 → 27 → 17` | `27.8` / `7.5` |
| **`C>T_nonCpG`** | `chr20` | 68,821 | `0.5459 → 0.5681 → 0.5740 → 0.5761` | `+0.00187 → +0.00530` | `15 → 12 → 13 → 12 → 11` | `16 → 15 → 10 → 6 → 1` | `12.4` / `3.7` |
| | `chr18` | 79,201 | `0.5507 → 0.5709 → 0.5759 → 0.5777` | `+0.00243 → +0.00589` | `15 → 13 → 15 → 15 → 15` | `19 → 18 → 10 → 8 → 4` | `42.7` / `5.5` |
| **`C>T_CpG`** | `chr20` | 12,556 | `0.5406 → 0.5475 → 0.5579 → 0.5664` | `+0.00205 → +0.00608` | `19 → 17 → 15 → 15 → 14` | `20 → 19 → 17 → 13 → 11` | `16.3` / `9.1` |
| | `chr18` | 11,078 | `0.5435 → 0.5543 → 0.5657 → 0.5737` | `+0.00219 → +0.00662` | `19 → 18 → 16 → 16 → 15` | `23 → 19 → 20 → 12 → 8` | `26.0` / `6.7` |
| **`A>G`** | `chr20` | 53,072 | `0.6199 → 0.6489 → 0.6574 → 0.6621` | `+0.01823 → +0.03444` | `20 → 14 → 12 → 10 → 9` | `37 → 34 → 23 → 16 → 9` | `25.8` / `6.4` |
| | `chr18` | 82,801 | `0.6245 → 0.6500 → 0.6588 → 0.6629` | `+0.01872 → +0.03451` | `19 → 15 → 12 → 12 → 11` | `48 → 47 → 33 → 21 → 13` | `46.8` / `11.8` |
| **`C>A`** | `chr20` | 23,567 | `0.6004 → 0.6372 → 0.6568 → 0.6647` | `+0.01187 → +0.03224` | `13 → 13 → 12 → 10 → 9` | `35 → 33 → 27 → 18 → 10` | `428.3` / `8.2` |
| | `chr18` | 28,786 | `0.5950 → 0.6413 → 0.6591 → 0.6667` | `+0.01154 → +0.03400` | `19 → 18 → 18 → 13 → 11` | `49 → 45 → 31 → 19 → 9` | `438.6` / `6.1` |
| **`C>G`** | `chr20` | 20,935 | `0.5673 → 0.6145 → 0.6338 → 0.6400` | `+0.00551 → +0.02603` | `15 → 10 → 12 → 10 → 9` | `33 → 30 → 20 → 13 → 6` | `348.7` / `4.7` |
| | `chr18` | 24,442 | `0.5657 → 0.6116 → 0.6284 → 0.6327` | `+0.00531 → +0.02307` | `13 → 11 → 10 → 9 → 8` | `33 → 30 → 20 → 11 → 6` | `336.7` / `5.3` |
| **`A>T`** | `chr20` | 14,115 | `0.5965 → 0.6196 → 0.6297 → 0.6366` | `+0.01169 → +0.02389` | `16 → 13 → 9 → 7 → 5` | `33 → 29 → 16 → 4 → 1` | `17.0` / `3.8` |
| | `chr18` | 22,345 | `0.5922 → 0.6194 → 0.6311 → 0.6395` | `+0.01100 → +0.02557` | `17 → 15 → 11 → 8 → 7` | `38 → 37 → 25 → 14 → 6` | `14.0` / `4.8` |
| **`A>C`** | `chr20` | 15,903 | `0.5542 → 0.5831 → 0.6048 → 0.6114` | `+0.00314 → +0.01541` | `9 → 8 → 8 → 4 → 3` | `20 → 18 → 12 → 3 → 0` | `12.7` / `3.3` |
| | `chr18` | 25,999 | `0.5503 → 0.5816 → 0.5986 → 0.6051` | `+0.00274 → +0.01369` | **`16 → 16 → 15 → 17 → 16`** | **`26 → 23 → 21 → 19 → 12`** | **`48.1` / `12.4`** |

### 3.1 Exploratory Post-Hoc Localization of the `chr18` `A>C` Outlier and Persistent Order-1 Residuals (Steer 19)

*(Exploratory follow-up: the `GC` bin edges `0.36`/`0.41` and `|z| > 5` cut below were chosen after inspecting the §3 confirmation output; the pre-frozen confirmation claim rests on §3 only. Borderline FWER hit counts vary by a few hits with the permutation RNG seed on identical `maxF` values—for example, `chr18 A>C` `Baymer_9mer` yields `o2 = 12/190` in the §3 confirmation run and `15/190` in the diagnostic run at identical `maxF2 = 12.44`—so differences of a few hits should be treated as Monte Carlo boundary noise.)*

To locate the source of the `chr18` `A>C` outlier (`o1=16/20, o2=12/190`, `maxF1=48.13, maxF2=12.44` in §3) and the flat order-1 trajectories on `chr18`, we ran a per-megabase and megabase-GC diagnostic ([a3_chr18_diagnostic.py](../../a3_chr18_diagnostic.py), [a3_chr18_diagnostic.json](a3_chr18_diagnostic.json)) on `chr18` and `chr20` (`Baymer_9mer`).

**Two coupled regional patterns localize the `chr18` residuals:**

1. **Megabase-scale GC-correlated rate variation (explains the widespread order-1 residuals):**
   - `chr18` is unusually GC-poor (`15 / 38` distal 1-Mb bins have `GC < 0.36`, vs only `1 / 33` on `chr20` and `0` on `chr22`).
   - Because pure-sequence `Baymer` has no megabase-scale regional rate term, per-1 Mb weighted logit residuals on `chr18` show large regional overdispersion anti-correlated with megabase GC:
     - `chr18 A>C`: `corr(Mb_GC, logit_resid) = -0.731`, $\sum z_{\text{Mb}}^2 = 967.2$ across 38 Mbs (expected `38` under null), peaking across the 3.2-Mb GC-poor domain **`chr18: 65–68 Mb`** (`GC = 0.305–0.321`, `fg_rate = 0.300–0.340` vs $\hat p = 0.253$, `z = +13.82, +13.31, +7.48`, elevated across every 200-kb sub-window) and `71–72 Mb` (`GC = 0.320`, `z = +7.41`), while GC-rich bins (`46–49 Mb`, `58–59 Mb`, `GC = 0.41–0.49`) fall to `z = -6.36 to -5.80`. The proximal half of `chr18` shows the same GC-poor megabase pattern (`28–31 Mb` `z = +13.0`, `38–42 Mb` `z = +14.0`, `o1 = 13/20, o2 = 10/190, maxF1 = 77.8, maxF2 = 15.8`).
     - `chr18 C>T_nonCpG`: `corr(Mb_GC, logit_resid) = -0.596`, $\sum z_{\text{Mb}}^2 = 594.4$ across 37 Mbs (vs `-0.358`, `406.2` on `chr20 C>T_nonCpG`).
   - Because local `±10 bp` sequence GC correlates with megabase GC, `18 / 20` offsets on `chr18 A>C` show a negative `GC − AT` residual shift (`-0.013` to `-0.142` logit): nearby bases stand in as proxies for regional rate variation that local `k`-mer refinement cannot remove. Stratifying WEFT by `(1-Mb bin) × (4 p-quartiles)` immediately cuts `chr18 A>C` `o1` from `16 → 10` (`maxF1: 48.1 → 37.2`) and `chr18 C>T_nonCpG` `o1` from `15 → 9`.

2. **Context × GC-poor megabase-domain interaction (explains the `o2 = 12/190` & `maxF2 = 12.44` surge):**
   - The strongest `chr18 A>C` hits on `Baymer_9mer` are **interior to the 3-mer** (`offset -1: F1 = 48.13`, `offset +1: F1 = 25.79`, `(-1, +1): F2 = 12.44`, `(-1, +2): F2 = 5.92`) and persist under `1-Mb × p_q4` (`maxF2 = 12.91`) and `100-kb × p_q2` (`maxF2 = 13.51`) stratification, yet vanish in GC-normal megabases (and drop sharply when removing `|z| > 5` megabases: `maxF1: 48.1 → 22.5`, `maxF2: 12.4 → 7.3`, `o1: 16 → 7`, `o2: 15 → 3` within the diagnostic run):

| `Baymer_9mer` Subset (Distal Audit) | Mbs | Sites (`n`) | $W_{\text{tot}}$ | `fg` Rate (Shift) | `o1` (`maxF1`) | `o2` (`maxF2`) | Within-Domain Centered Top / Bottom 3-mer $z$ |
|---|---:|---:|---:|---|---|---|---|
| **`chr18 A>C` — High-GC ($\ge 0.41$)** | 11 | 36,900 | 6,765 | `0.222` (`-0.161`) | **`1 / 20`** (`5.0`) | **`0 / 190`** (`3.3`) | `AAG:+2.8, AAC:+2.5` / `GAG:-2.2, GAA:-1.6` |
| **`chr18 A>C` — Mid-GC (`0.36–0.41`)** | 12 | 45,137 | 8,256 | `0.232` (`-0.103`) | `4 / 20` (`13.3`) | `2 / 190` (`3.5`) | `AAG:+5.6, CAG:+3.9` / `GAA:-2.9, TAA:-1.8` |
| **`chr18 A>C` — Low-GC (`< 0.36`)** | **15** | **59,967** | **10,978** | **`0.276` (`+0.130`)** | **`11 / 20`** (`39.7`) | **`8 / 190`** (`10.9`) | **`AAG:+11.6, TAA:+5.5, TAG:+5.2`** / **`GAA:-6.0, CAA:-5.6`** |
| `chr20 A>C` — High-GC ($\ge 0.41$) | 29 | 73,250 | 13,632 | `0.236` (`-0.124`) | `4 / 20` (`8.4`) | `0 / 190` (`3.2`) | `AAC:+3.2, AAG:+3.1` / `GAC:-2.6, GAA:-2.1` |
| `chr20 A>C` — Mid-GC (`0.36–0.41`) | 3 | 9,010 | 1,673 | `0.253` (`-0.038`) | `0 / 20` (`4.7`) | `0 / 190` (`2.9`) | `AAG:+2.9, TAG:+2.6` / `GAC:-2.3, TAC:-2.0` |
| `chr20 A>C` — Low-GC (`< 0.36`) | 1 | 3,208 | 599 | `0.290` (`+0.147`) | `0 / 20` (`4.1`) | `0 / 190` (`2.7`) | `AAG:+2.7, AAC:+1.4` / `TAG:-1.3, GAT:-1.0` |
| `chr18 C>T_nonCpG` — High-GC ($\ge 0.41$) | 19 | 289,538 | 43,985 | `0.187` (`-0.016`) | `5 / 20` (`10.8`) | `1 / 190` (`4.6`) | `GCC:+3.5, GCT:+3.1` / `CCA:-2.4, TCC:-2.2` |
| `chr18 C>T_nonCpG` — Low-GC (`< 0.36`) | 10 | 123,828 | 18,522 | `0.203` (`+0.108`) | `4 / 20` (`32.7`) | `0 / 190` (`2.8`) | `GCC:+4.8, CCT:+4.0` / `CCA:-4.2, ACA:-4.1` |

- **Interpretation (biological vs technical mechanisms remain open):** On GC-normal megabases (`GC >= 0.41`), `chr18 A>C` matches `chr22` (`o1=1/20, o2=0/190`) and `chr20` (`o2=0/190`) closely. Inside `chr18`'s GC-poor megabase domains (`GC < 0.36`, `42%` of `chr18` vs `4%` of `chr20`), both the overall `A>C` variant fraction and the relative 3-mer spectrum (`A[A>C]G` / `C[T>G]T` `z = +11.6`, `T[A>C]A` `z = +5.5`, `T[A>C]G` `z = +5.2` vs `G[A>C]A` `z = -6.0`, `C[A>C]A` `z = -5.6`) diverge from `Baymer`'s stationary genome-wide (ODD-chromosome) context table. Because this dataset consists of rare `AC <= 2` SNVs from a single WGS call set (1000G 30x) without independent replication-timing or mappability tracks, these data do **not** distinguish between a biological domain-dependent mutation-spectrum shift (e.g., late-replicating GC-poor chromatin) and a regional sequencing, alignment, or variant-filtering difference in GC-poor regions. Either way, the diagnostic directly illustrates an essential property of sequence residual auditing (Steers 2 & 7): an order-1 or interior-context residual hit on a sequence-only model can flag unmodeled regional heterogeneity rather than purely local sequence context.


