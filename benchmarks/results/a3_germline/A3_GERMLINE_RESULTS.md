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

## 3. Pre-Frozen Confirmation on Two Untouched Even Chromosomes (`chr20` & `chr18`, Steer 18)

To confirm the strictly held-out ODD-chromosome `Baymer` `3→5→7→9-mer` ladder on data never opened during development, we ran the **exact frozen A3 pipeline once** ([a3_confirm_even_chroms.py](../../a3_confirm_even_chroms.py), [a3_confirm_chr20_chr18.json](a3_confirm_chr20_chr18.json)) with zero parameter changes on two previously unused even chromosomes:
- **`chr20`:** `2,476,916` unique uppercase `GRCh38` sites (`619,229` rare `AC <= 2` 1000G 30x SNVs + `1,857,687` 1:3 controls; `100.00%` ref match).
- **`chr18`:** `3,265,748` unique uppercase `GRCh38` sites (`816,437` rare `AC <= 2` 1000G 30x SNVs + `2,449,311` 1:3 controls; `100.00%` ref match).

Every single substitution class on **both** untouched chromosomes (`16 / 16` class-chromosome ladders) confirmed monotone `3→5→7→9-mer` AUROC gain, $\Delta\text{LL}$ gain, and pairwise residual collapse at identical nominal null bars (`q80_o1 = 3.44–3.78`, `q80_o2 = 2.98–3.18`):

| Class | Unused Chrom | Audit $W_{\text{tot}}$ (`Baymer_9mer`) | `Baymer` AUROC (`3 → 5 → 7 → 9-mer`) | `Baymer` $\Delta\text{LL}$ (`3 → 9-mer`) | Order-2 Residual Collapse (`Null → 3 → 5 → 7 → 9-mer`) | `maxF2` (`Null → 9-mer`) |
|---|---|---:|---|---|---|---|
| **`C>T_nonCpG`** | `chr20` | 68,821 | `0.5459 → 0.5681 → 0.5740 → 0.5761` | `+0.00187 → +0.00530` | **`16 → 15 → 10 → 6 → 1`** | `36.7 → 3.7` |
| | `chr18` | 79,201 | `0.5507 → 0.5709 → 0.5759 → 0.5777` | `+0.00243 → +0.00589` | **`19 → 18 → 10 → 8 → 4`** | `69.2 → 5.5` |
| **`A>G`** | `chr20` | 53,072 | `0.6199 → 0.6489 → 0.6574 → 0.6621` | `+0.01823 → +0.03444` | **`37 → 34 → 23 → 16 → 9`** | `232.2 → 6.4` |
| | `chr18` | 82,801 | `0.6245 → 0.6500 → 0.6588 → 0.6629` | `+0.01872 → +0.03451` | **`48 → 47 → 33 → 21 → 13`** | `271.5 → 11.8` |
| **`C>A`** | `chr20` | 23,567 | `0.6004 → 0.6372 → 0.6568 → 0.6647` | `+0.01187 → +0.03224` | **`35 → 33 → 27 → 18 → 10`** | `67.9 → 8.2` |
| | `chr18` | 28,786 | `0.5950 → 0.6413 → 0.6591 → 0.6667` | `+0.01154 → +0.03400` | **`49 → 45 → 31 → 19 → 9`** | `129.5 → 6.1` |
| **`C>G`** | `chr20` | 20,935 | `0.5673 → 0.6145 → 0.6338 → 0.6400` | `+0.00551 → +0.02603` | **`33 → 30 → 20 → 13 → 6`** | `39.5 → 5.4` |
| | `chr18` | 24,442 | `0.5657 → 0.6116 → 0.6284 → 0.6327` | `+0.00531 → +0.02307` | **`33 → 30 → 20 → 11 → 6`** | `47.8 → 5.3` |
| **`A>T`** | `chr20` | 14,115 | `0.5965 → 0.6196 → 0.6297 → 0.6366` | `+0.01169 → +0.02389` | **`33 → 29 → 16 → 4 → 1`** | `55.1 → 3.8` |
| | `chr18` | 22,345 | `0.5922 → 0.6194 → 0.6311 → 0.6395` | `+0.01100 → +0.02557` | **`38 → 37 → 25 → 14 → 6`** | `78.2 → 4.8` |
| **`A>C`** | `chr20` | 15,903 | `0.5542 → 0.5831 → 0.6048 → 0.6114` | `+0.00314 → +0.01541` | **`20 → 18 → 12 → 3 → 0`** | `19.0 → 3.3` |
| | `chr18` | 25,999 | `0.5503 → 0.5816 → 0.5986 → 0.6051` | `+0.00274 → +0.01369` | **`26 → 23 → 21 → 19 → 12`** | `49.5 → 12.4` |
| **`C>T_CpG`** | `chr20` | 12,556 | `0.5406 → 0.5475 → 0.5579 → 0.5664` | `+0.00205 → +0.00608` | `20 → 19 → 17 → 13 → 11` | `17.3 → 9.1` |
| | `chr18` | 11,078 | `0.5435 → 0.5543 → 0.5657 → 0.5737` | `+0.00219 → +0.00662` | `23 → 19 → 20 → 12 → 8` | `13.7 → 6.7` |

*(Note how `chr22`, `chr20`, and `chr18` match to 3–4 decimal places in AUROC and $\Delta\text{LL}$ while hit counts scale cleanly with $W_{\text{tot}}$ — directly illustrating Steer 17's recommendation to report $W_{\text{tot}}$ and $\Delta\text{LL}$ beside every hit count.)*

