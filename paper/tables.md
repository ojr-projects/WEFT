# WEFT Manuscript — Main & Supplementary Tables

*All quantitative entries are transcribed directly from committed benchmark artifacts (`benchmarks/results/`). Every residual-audit table reports Fisher information ($W_{\text{tot}}$) and predictive fit ($\text{AUROC}$ / $\Delta\text{LL}$ / $R^2$) alongside FWER hit counts.*

---

## Main Table 1. Competitive Landscape & Structural Capabilities

| Method / Tool Class | Window Span | Interaction Orders | Stratified `dd` Contrast | Calibrated Model-Residual Audit | Exact Non-Local Zero-Marginal Pairs | Calibration & Tail Control |
|---|---|---|---|---|---|---|
| **Contiguous $k$-mers** (`Baymer`, `kmerPaPa`, `SBS1536`) | $\pm 1\text{–}4\text{ bp}$ ($k \le 9$) | Contiguous joint only | No | No | No (exponential $4^k$ wall at $k \ge 11$) | Hierarchical shrinkage / counts |
| **Full joint log-linear** (`mutation_motif`) | $\pm 2\text{ bp}$ ($k = 5$) | 1–5 (contiguous) | No | No | No (capped at $\pm 2\text{ bp}$) | Asymptotic $G$-test |
| **Additive / PWM models** (`pmsignature`, STREME, HOMER) | Arbitrary | Order 1 only | No | No | No (blind to zero-marginal pairs) | Likelihood / enrichment |
| **Continuous epistasis** (`vcregression`, `MAVE-NN`) | Short ($L \le 12\text{ bp}$) | Dense GP / 1D GE | No | Partial (parametric) | Parametric only (not discrete events) | GP / parametric |
| **Deep sequence models** (`SpliceAI`, `Roulette`, `MuRaL`) | $7\text{ bp}$–$10\text{ kb}$ | Implicit black-box | No | **Audited target** | Black-box (no exact per-tuple test) | Held-out AUROC / LogLoss |
| **WEFT (`v1.0.0`)** | **Up to $L = 64\text{ bp}$ ($\pm 32\text{ bp}$)** | **Exact $k = 1, 2, 3$ sparse $4^k$** | **Yes ($S \times 2 \times 2 \times 4^k$ IPF)** | **Yes (Fisher score + 64 $\hat p$-strata)** | **Yes (BMI2 `_pext_u64` exact)** | **Stratified Westfall–Young max-$T$ + GPD ($\xi \ge 0$)** |

---

## Main Table 2. Null Calibration, Miscalibrated-Link, Refit-Bootstrap, and Planted-Effect Power Gates

| Calibration / Power Gate | Dataset & Design | Replicates / Screens | Empirical Null FWER ($\alpha = 0.05$) | Inflation $\lambda$ / Null `q80` | Result / Power Bound |
|---|---|---:|---|---|---|
| **E6-100 Repeat-Masked (`o1..o3`)** | Real `hg38` trinucleotide-matched nulls (`R=1,000`) | 100 | `o1: 2%`, `o2: 1%`, `o3: 5%`; **`0/100` BH ($q=0.05$)** | $\bar\lambda = (1.001, 1.017, 1.056)$ | **PASS** (KS $p = 0.50\text{–}0.99$) |
| **E6-100 Hard-GC (`o1..o2`)** | Real `hg38` GC-matched nulls | 100 | `o1: 2%`, `o2: 8%`; **`0/100` BH ($q=0.05$)** | $\bar\lambda = (1.010, 1.002)$ | **PASS** |
| **E6-100 Unmasked w/ Repeats (`o1..o2`)** | Real `hg38` unmasked matched nulls | 100 | `o1: 2%`, `o2: 6%`; **`0/100` BH ($q=0.05$)** | $\bar\lambda = (0.979, 1.025)$ | **PASS** |
| **E6-10 Unmatched-GC Oracle** | Deliberately confounded GC mismatch | 10 | `o1: 10/10`, `o2: 10/10` (`BH: 10/10`) | $\bar\lambda_1 = 61.93, \bar\lambda_2 = 1.338$ | **FAIL-ON-CONFOUND (expected)** |
| **`nonPCAWG` WGS Control-vs-Control** | 17 independent WGS cohorts (`±500 bp` matched) | 17 (`o3`: 6) | **`0/17` o1, `0/17` o2, `0/6` o3** | Med $\lambda_2 = 1.005$ (`0.944–1.046`) | **PASS** |
| **Stratified `dd` Negative Control** | `SBS1 vs SBS5_C` (`58.7k` vs `96.5k` WGS) | 1 | **`0` max-$T$, `0` min-$P$** | $\lambda_2 = 0.986$, `q80 = 29.5` | **PASS** (matches PCAWG `0/0`) |
| **Germline Broken-Link Null Gates** | `chr22` `C>T_all` & `A>G` (`Baymer_9mer`, `Roulette`) | 4 × 20 | **`0–1 / 20` o1, `0–1 / 20` o2** | Med `q80` `(3.65–3.71, 3.04–3.11)` | **PASS (4/4)** |
| **Skyscraper Refit-Bootstrap Null** | 90:10 `SBS2` & `SBS17b` (**pair selection inside loop**) | 2 × 40 | Fixed-perm FWER: `2/40, 1/40` (`SBS2`); `3/40, 2/40` (`SBS17b`) | `p_refit`: `SBS2 (0.44, 0.56)`; `SBS17b (0.10, 0.12)` | **PASS (top floor inside null)** |
| **`SpliceAI-10k` Hard 5'SS Power Gate** | Shared-domain 5-chrom (`W = 266.2`), planted WC $\beta$ | 4 × 20 | Null ($\beta=0$): **`0/20` o1, `0/20` o2** | Target pair power: `0%` ($\beta=0.5$), `15%` ($\beta=0.8$), **`95%` ($\beta=1.2$)** | **Rules out $\beta \ge 1.2$ ($3.3\times$ OR)** |
| **`SpliceAI-10k` Hard 3'SS Power Gate** | Shared-domain 5-chrom (`W = 213.0`), planted WC $\beta$ | 4 × 20 | Null ($\beta=0$): **`1/20` o1, `1/20` o2** | Target pair power: `0%` ($\beta=0.5$), `0%` ($\beta=0.8$), **`60%` ($\beta=1.2$)** | **Moderate power at $\beta \ge 1.2$** |

---

## Main Table 3. Track 1 Pan-Cancer Exploratory Discovery & External `nonPCAWG` WGS/WES Replication

*PCAWG discovery/validation split (`920` vs `911` WGS donors) replicated on `1,529` strictly non-overlapping `nonPCAWG` WGS tumors (29 studies) and `2,342` independent `hg19` WES tumors (`POLE` `SBS10a`).*

| Cohort (Track 1) | `nonPCAWG` $n_{\text{fg}}$ | PCAWG Confirmed → `nonPCAWG` Rep (FWER $\le 0.05$) | Median 16-cell `LOR` $r$ | Order-1 `LOR` $r$ | Flagship Replicated / Newly Discovered Feature (`nonPCAWG` stats) |
|---|---:|---:|---:|---:|---|
| **`SBS2`** (APOBEC `TpC>T`) | `98,283` | **`10 / 10` (`100%`)** | **`0.968`** | **`0.988`** | 3-nt hairpin `(-4,+2)` $G^2=1,764.8$ (`WC=+0.248`); o3 `(-4,-3,+2)` $G^2=401.7$ ($p=5.9\times 10^{-44}$); `(-3,+1)` stem titration `1.00× → 4.13×` |
| **`SBS13`** (APOBEC `TpC>G/A`) | `98,453` | **`14 / 14` (`100%`)** | **`0.916`** | **`0.992`** | Shared hairpin `(-4,+2)` $G^2=1,261.3$; o3 `(-4,-3,+2)` $G^2=229.5$; **`SBS2 vs SBS13` `dd`**: `8/9` rep, `(+2,+3)` $G^2_{\text{dd}}=838.5$ (`TCA` linear `stem=0`: $G^2_{\text{dd}}=147.8$, $r_{\text{lin,hp}}=+0.947$) |
| **`SBS17b`** (Esophageal/Gastric `T>G`) | `99,280` | **`80 / 87` (`92.0%`)** | **`0.947`** | **`0.999`** | Distal `±16..±75 bp` measured **`10.29 bp`** periodic `A/T` wave ($R^2 = 0.75$); o3 `(-4,-3,-2)` $G^2=389.1$ |
| **`SBS17a`** (`T>C`) | `50,078` | **`70 / 79` (`88.6%`)** | **`0.915`** | **`0.996`** | Phase-locked **`10.29 bp`** periodic `A/T` wave ($R^2 = 0.77$; $r=+0.969$ vs `SBS17b`) |
| **`SBS7a`** (UV Melanoma `C>T`) | `94,180` | **`32 / 35` (`91.4%`)** | **`0.940`** | **`0.996`** | Dipyridine track `(-3,-2)` $G^2=2,184.8$, `(-4,-3)` $980.3$, `(-5,-4)` $796.0$; o3 `(-4,-3,-2)` $193.6$ |
| **`MMR_MSI_T`** (Mismatch repair) | `64,437` | **`13 / 13` (`100%`)** | **`0.817`** | `0.709` | Alternating dinucleotide enrichment (`(+3,+4)` $G^2=420.9$, `(+2,+4)` $840.0$, homopolymer diagonal depleted) |
| **`SBS18`** (ROS `C>A`) | `62,718` | **`10 / 10` (`100%`)** | **`0.885`** | **`0.948`** | `(+2,+3)` $G^2=766.1$, `(-3,-2)` $G^2=446.9$ |
| **`SBS1`** (CpG clock, neg ctrl) | `58,720` | `6 / 7` (`85.7%`) | `0.933` | `0.965` | Generic background floor only; **`0 / 0` vs `SBS5_C` in stratified `dd`** |
| **`SBS4`** (Tobacco, new WGS) | `94,681` | *(0 public PCAWG)* | — | `0.666` | Smoking `dd` vs `SBS5_C`: `(-3,-2)` $G^2=176.6$, `(+2,+3)` $64.9$, `(-6,-5)` $40.7$; `0` o3 hits |
| **`SBS28`** (`T>G`, new WGS) | `13,811` | *(new WGS)* | — | — | Phase-locked to `SBS17b` (`r = +0.942`, `10.32 bp` distal wave); 9 `dd` pairs vs `SBS3_T` |
| **`POLE SBS10a`** (WES `dd` vs `SBS5_C`) | `15,386` | *(new WES)* | — | — | Symmetric `±6 bp` order-1 hotspot, but **all `5/5` stratified `dd` pairs strictly 3'-downstream (`+2..+6`)**: `(+5,+6)` $66.8$, `(+2,+3)` $65.0$, `(+3,+4)` $57.7$ |
| **Total Shared WGS (14 cohorts)** | — | **`252 / 275` (`91.6%`)** | **`0.920`** | — | High-purity `P >= 0.95` APOBEC hypermutators confirm `SBS2 vs SBS13` (`(+2,+3)` $G^2_{\text{dd}}=1,010.0$) |

---

## Main Table 4. Tracks 2 & 3 Power-Bounded Model-Residual Audit Summary

*All binary audits use `--score-input` ($u_i = y_i - \hat p_i$, $w_i = \hat p_i(1-\hat p_i)$, 64 $\hat p$-quantile strata with weighted centering, $R=1{,}000$, FWER $\le 0.05$).*

| Track & Benchmark | Model Audited | Held-Out Fit (`AUROC` / $\Delta\text{LL}$ / $R^2$) | Fisher $W_{\text{tot}}$ (`effN`) | Residual `o1` | Residual `o2` | Key Audit Verdict & Power/Domain Caveat |
|---|---|---|---:|---:|---:|---|
| **T2: Somatic `SBS2` (90:10)** | `11-mer` (`1.05M` states) → **`WEFT` (`289p`)** | $\Delta\text{LL}$: `+0.0078` → **`+0.0121`** | `7,132` → `7,201` | `2` → **`0`** | `3` → **`0`** | 11-mer stalls on hairpins; WEFT clears roof (`p_refit = 0.44, 0.56`) |
| **T2: Somatic `SBS7a` (90:10)** | `11-mer` (`1.05M`) → **`WEFT` (`829p`)** | $\Delta\text{LL}$: `+0.0549` → **`+0.0570`** | `12,347` → `12,439` | `15` → **`0`** | `6` → **`0`** | 11-mer hits sparsity wall; WEFT clears roof (`0/28, 0/378`) |
| **T2: Somatic `SBS17b` (90:10)** | `11-mer` (`1.05M`) → **`WEFT` (`1,405p`)** | $\Delta\text{LL}$: `+0.0715` → **`+0.1128`** | `12,423` → `11,469` | `24` → **`1`** | `33` → **`1`** | Contiguous $k$-mers miss 10.29-bp wave; WEFT top floor inside refit null (`p_refit = 0.10, 0.12`) |
| **T2: Germline `chr22` `C>T_CpG`** | `Baymer_9mer` (ODD) → **`Roulette v5.2`** | AUROC `0.561` → **`0.621`** (`6.2× ΔLL`) | High (`q80 ≈ 3.6/3.0`) | `5/20` → **`0/20`** | `4/190` → **`0/190`** | Methylation closes distal CpG-island proxies *(note: `Roulette` trained on gnomAD incl. `chr22`, quantized to 59–100 bins)* |
| **T2: Germline `chr22` `C>T_nonCpG`** | `Baymer` `3→5→7→9-mer` (strictly held out) | AUROC `0.540 → 0.572` | High (`q80 ≈ 3.7/3.1`) | `10 → 2/20` | `9 → 0/190` | Monotone ring-by-ring collapse; small 2–5% distal hits (`-10, +7`) open |
| **T2: Pre-Frozen `chr20` / `chr18`** | `Baymer` `3→5→7→9-mer` (16 ladders) | `16/16` monotone AUROC/$\Delta\text{LL}$ | `11k–90k` | Drops on `chr20`; flat on `chr18` | Sharp drop (`chr18 A>C` outlier: `12/190`) | Exploratory §3.1 localizes `chr18 A>C` to GC-poor Mbs (`r=-0.731`; `GC≥0.41`: `1/0`; bio vs calling open) |
| **T3: Hard 5'SS (`chr3+5+7+9`)** | `MaxEntScan` vs **`SpliceAI-10k`*** | AUROC `0.648` vs **`0.9962`** | `2,458` vs **`255.4`** (`1,640`) | `34/38` vs **`0/38`** | `120/703` vs **`0/703`** | `MaxEnt` has 90%-intronic decoy caveat; `SpliceAI` clean with **95% power at $\beta=1.2$** (underpowered $\beta \le 0.8$) |
| **T3: Hard 3'SS (`chr3+5+7+9`)** | `MaxEntScan` vs **`SpliceAI-10k`*** | AUROC `0.637` vs **`0.9983`** | `2,965` vs **`202.4`** (`1,280`) | `30/38` vs **`0/38`** | `23/703` vs **`0/703`** | `MaxEnt` flags intronic-vs-intronic branchpoint (`-25..-21`); `SpliceAI` clean (**60% power at $\beta=1.2$**) |
| **T3: Wong 2018 `BRCA2` ex17 (`GT`)** | `MaxEntScan_GE` vs **`SpliceAI_prob_GE`** | Test $R^2$: `0.664` vs **`0.774`** | Full continuous power | `4/7` vs **`6/7`** | `3/21` vs `7/21` | Zero-shot `SpliceAI` matches assay-trained pairwise (`~0.745`); WEFT flags assay-vs-genome main-effect shifts (`GC` $R^2=0.063$ is noise floor) |

*\*`SpliceAI-10k` genomic hard-decoy rows report the boundary subset (`0.01 < p < 0.99`) where permutation thresholds are nominal (`q80 ≈ 3.85–4.20`).*

---

## Supplementary Table S1. Pre-Frozen Confirmation on Untouched Even Chromosomes (`chr20` & `chr18`, Published ODD-Chrom `Baymer`)

| Class | Chrom | $W_{\text{tot}}$ (`9-mer`) | `Baymer` AUROC (`3 → 5 → 7 → 9-mer`) | $\Delta\text{LL}$ (`3 → 9-mer`) | Order-1 (`Null → 3 → 5 → 7 → 9-mer`) | Order-2 (`Null → 3 → 5 → 7 → 9-mer`) | `maxF1` / `maxF2` (`9-mer`) |
|---|---|---:|---|---|---|---|---|
| `C>T_all` | `chr20` | 81,556 | `0.7049 → 0.7176 → 0.7211 → 0.7225` | `+0.08949 → +0.09309` | `20 → 16 → 14 → 13 → 13` | `32 → 33 → 30 → 24 → 17` | `18.3` / `7.7` |
| `C>T_all` | `chr18` | 90,417 | `0.6859 → 0.6989 → 0.7022 → 0.7034` | `+0.07906 → +0.08263` | `20 → 17 → 18 → 18 → 17` | `37 → 38 → 34 → 27 → 17` | `27.8` / `7.5` |
| `C>T_nonCpG` | `chr20` | 68,821 | `0.5459 → 0.5681 → 0.5740 → 0.5761` | `+0.00187 → +0.00530` | `15 → 12 → 13 → 12 → 11` | `16 → 15 → 10 → 6 → 1` | `12.4` / `3.7` |
| `C>T_nonCpG` | `chr18` | 79,201 | `0.5507 → 0.5709 → 0.5759 → 0.5777` | `+0.00243 → +0.00589` | `15 → 13 → 15 → 15 → 15` | `19 → 18 → 10 → 8 → 4` | `42.7` / `5.5` |
| `C>T_CpG` | `chr20` | 12,556 | `0.5406 → 0.5475 → 0.5579 → 0.5664` | `+0.00205 → +0.00608` | `19 → 17 → 15 → 15 → 14` | `20 → 19 → 17 → 13 → 11` | `16.3` / `9.1` |
| `C>T_CpG` | `chr18` | 11,078 | `0.5435 → 0.5543 → 0.5657 → 0.5737` | `+0.00219 → +0.00662` | `19 → 18 → 16 → 16 → 15` | `23 → 19 → 20 → 12 → 8` | `26.0` / `6.7` |
| `A>G` | `chr20` | 53,072 | `0.6199 → 0.6489 → 0.6574 → 0.6621` | `+0.01823 → +0.03444` | `20 → 14 → 12 → 10 → 9` | `37 → 34 → 23 → 16 → 9` | `25.8` / `6.4` |
| `A>G` | `chr18` | 82,801 | `0.6245 → 0.6500 → 0.6588 → 0.6629` | `+0.01872 → +0.03451` | `19 → 15 → 12 → 12 → 11` | `48 → 47 → 33 → 21 → 13` | `46.8` / `11.8` |
| `C>A` | `chr20` | 23,567 | `0.6004 → 0.6372 → 0.6568 → 0.6647` | `+0.01187 → +0.03224` | `13 → 13 → 12 → 10 → 9` | `35 → 33 → 27 → 18 → 10` | `428.3` / `8.2` |
| `C>A` | `chr18` | 28,786 | `0.5950 → 0.6413 → 0.6591 → 0.6667` | `+0.01154 → +0.03400` | `19 → 18 → 18 → 13 → 11` | `49 → 45 → 31 → 19 → 9` | `438.6` / `6.1` |
| `C>G` | `chr20` | 20,935 | `0.5673 → 0.6145 → 0.6338 → 0.6400` | `+0.00551 → +0.02603` | `15 → 10 → 12 → 10 → 9` | `33 → 30 → 20 → 13 → 6` | `348.7` / `4.7` |
| `C>G` | `chr18` | 24,442 | `0.5657 → 0.6116 → 0.6284 → 0.6327` | `+0.00531 → +0.02307` | `13 → 11 → 10 → 9 → 8` | `33 → 30 → 20 → 11 → 6` | `336.7` / `5.3` |
| `A>T` | `chr20` | 14,115 | `0.5965 → 0.6196 → 0.6297 → 0.6366` | `+0.01169 → +0.02389` | `16 → 13 → 9 → 7 → 5` | `33 → 29 → 16 → 4 → 1` | `17.0` / `3.8` |
| `A>T` | `chr18` | 22,345 | `0.5922 → 0.6194 → 0.6311 → 0.6395` | `+0.01100 → +0.02557` | `17 → 15 → 11 → 8 → 7` | `38 → 37 → 25 → 14 → 6` | `14.0` / `4.8` |
| `A>C` | `chr20` | 15,903 | `0.5542 → 0.5831 → 0.6048 → 0.6114` | `+0.00314 → +0.01541` | `9 → 8 → 8 → 4 → 3` | `20 → 18 → 12 → 3 → 0` | `12.7` / `3.3` |
| `A>C` | `chr18` | 25,999 | `0.5503 → 0.5816 → 0.5986 → 0.6051` | `+0.00274 → +0.01369` | `16 → 16 → 15 → 17 → 16` | `26 → 23 → 21 → 19 → 12` | `48.1` / `12.4` |

---

## Supplementary Table S2. Rust CLI (`v1.0.0`) Wall-Clock Runtime, Memory & Numerical Parity

| Benchmark Workload (Ryzen 9 7900X, 24T, BMI2 `_pext_u64`) | $N$ | $L$ | Max Order | Permutations $R$ | Wall Time | Peak RSS | Max Diff vs Python Reference |
|---|---:|---:|---:|---:|---:|---:|---:|
| Discrete `±15 bp` | `100,000` | 30 | 2 | 2,000 | `0.46 s` | `17.4 MB` | `< 5.0 × 10⁻⁹` |
| Discrete `±15 bp` (large scale) | `500,000` | 30 | 2 | 1,000 | `1.20 s` | `72.0 MB` | `< 5.0 × 10⁻⁹` |
| Discrete `±15 bp` (order-3) | `100,000` | 30 | 3 | 1,000 | `2.51 s` | `43.6 MB` | `< 5.0 × 10⁻⁹` |
| Discrete wide window `±20 bp` | `100,000` | 40 | 2 | 1,000 | `1.12 s` | `22.9 MB` | `< 5.0 × 10⁻⁹` |
| Stratified Factorial `dd` `±15 bp` | `200,000` | 30 | 2 | 1,000 | `1.12 s` | `51.4 MB` | `< 5.0 × 10⁻⁹` |
| Continuous / Residual Audit `±15 bp` | `100,000` | 30 | 2 | 1,000 | `1.18 s` | `28.7 MB` | `< 5.0 × 10⁻⁹` |
| Thread-count determinism (`1` vs `16` threads, $k = 1\dots 3$) | — | — | 3 | — | — | — | **`0.0` (exact bit-for-bit)** |
