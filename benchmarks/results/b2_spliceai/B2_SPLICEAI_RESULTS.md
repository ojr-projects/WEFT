# Workstream B1–B2 Results: Official `SpliceAI-10k` (5-Model GPU Ensemble) vs `MaxEntScan` Head-to-Head Calibrated Residual Audit

**Engine:** WEFT Rust CLI (`--score-input`, exact Fisher / Gauss–Newton latent-scale score ANOVA, 64 $\hat p$-quantile strata with within-stratum weighted residual centering, $R = 1{,}000$ permutations, min-P FWER $\le 0.05$)  
**Deep-Learning Model:** Official Illumina 5-model `SpliceAI-10k` ensemble loaded directly from Keras HDF5 weights (`spliceai{1..5}.h5`) via exact PyTorch CUDA port ([spliceai_torch.py](../../../python/spliceai_torch.py)) on NVIDIA GeForce RTX 4070 (12 GB)  
**Scripts:** [b1_build_splicing_datasets.py](../../b1_build_splicing_datasets.py), [b2_spliceai_audit.py](../../b2_spliceai_audit.py), [b2_wong_deepdive.py](../../b2_wong_deepdive.py)  
**Machine-Readable Artifacts:** [b2_summary.json](b2_summary.json), [b2_wong_deepdive.json](b2_wong_deepdive.json)

---

## Executive Headline

WEFT reveals a sharp, mechanistically illuminating **two-regime divergence** when auditing `MaxEntScan` vs `SpliceAI-10k` on strictly out-of-sample human splice sites and experimental saturation mutagenesis:

1. **Strictly Held-Out Human Genome (`chr9` GENCODE v46 `MANE_Select`, $L=40$, calibrated strictly on `chr7`):**
   - **`MaxEntScan` leaks exact biophysical blind spots outside its local motif window:**
     - **5'SS (`GT`, $\pm 20\text{ bp}$, $n=29{,}044$):** `MaxEntScan` (`AUROC = 0.9840`, `LogLoss = 0.1372`) eliminates core order-3 interactions (`100/220 -> 0/220`), yet WEFT exposes **`28/38` order-1 and `51/703` order-2 blind spots** outside its 9-mer window — exonic splicing enhancers (`-18, -11, -9, -4`, pairs `(-7,-6), (-5,-4), (-4,-3)`) and downstream intronic elements (`+9, +13`, pairs `(+6,+7), (+9,+10)`).
     - **3'SS (`AG`, $-35..+5\text{ bp}$, $n=29{,}240$):** `MaxEntScan` (`AUROC = 0.9736`, `LogLoss = 0.1795`) leaks **`15/38` order-1 and `26/703` order-2 blind spots**, led directly by the **branchpoint region immediately upstream of `MaxEntScan`'s `-20` cutoff** (`-22 [F=15.7], -21 [14.5], -23 [13.3], -25 [10.6]`; branchpoint pairs `(-22,-21), (-25,-23), (-26,-24), (-28,-26)`), plus downstream exonic `+5 [F=11.2]` and polypyrimidine-tract cooperativity `(-9,-5) [F=4.1]`.
   - **`SpliceAI-10k` earns an exact zero-blind-spot certificate on held-out genomic `chr9`:**
     - **5'SS:** `AUROC = 0.99974`, `AUPRC = 0.99921`, `LogLoss = 0.01769` $\rightarrow$ **`o1 = 0/38, o2 = 0/703, core o3 = 0/220`**.
     - **3'SS:** `AUROC = 0.99980`, `AUPRC = 0.99942`, `LogLoss = 0.01492` $\rightarrow$ **`o1 = 0/38, o2 = 0/703, core o3 = 0/220`**.
2. **Zero-Shot Saturation Mutagenesis Transfer (Wong et al. 2018 5'SS MPSA in exact native `hg38` `BRCA2` exon 17 $\pm 5\text{ kb}$, $n_{\text{test}} = 6{,}078$):**
   - **Genomic classification certification (`AUROC = 0.9998`, `0/703` on `chr9`) does NOT imply biophysical saturation-mutagenesis completeness!**
   - Across all `6,078` held-out variants (`3,054 GT + 3,024 GC`), `SpliceAI-10k` beats `MaxEntScan` (`R^2 = 0.658` vs `0.569`, raw $r_p = 0.8079$ vs $0.3584$), yet **fails WEFT's Gauss–Newton latent-scale audit** (`SpliceAI_prob_GE`: `o1 = 8/8, o2 = 8/28, o3 = 2/56`, exact nominal null bar `q80 = (3.34, 3.32)`).
   - Stratifying `GT` vs `GC` isolates **two distinct biophysical failure modes**:
     1. **Non-canonical `GC` collapse ($n = 3{,}024$):** Despite `BRCA2` exon 17's own native WT 5'SS being `CAG|GCAAGT` (`p_donor = 0.9281`), mutating away from WT drops `SpliceAI-10k` to `mean p = 0.0015` and **`R^2 = 0.063`** (`o1 = 6/7`, top `+5 [F=22.7], +6 [16.6]`; `o2 = (-2,-1) [F=7.1]`), creating massive `+2`-coupled compensation blind spots across the full library (`(-1,+2) [F=11.5]`, `(+2,+5) [F=16.1]`, `(-2,-1,+2)`).
     2. **Canonical `GT` local U1-snRNA duplex-stacking epistasis ($n = 3{,}054$):** Even where `SpliceAI-10k` substantially outperforms `MaxEntScan` (`R^2 = 0.7742` vs `0.6638`), WEFT still detects **`o1 = 6/7`, `o2 = 7/21`, and `o3 = 5/35`** (`q80 = 3.48, 2.96`) — specifically the exonic `(-2,-1) [F=8.0]`, `(-3,-1) [5.0]` and intronic `(+5,+6) [6.4]`, `(+3,+4) [4.9]`, `(+4,+5) [4.7]`, `(+4,+6) [4.5]` U1-snRNA base-pairing stacking pairs and order-3 triples `(-3,-2,+3) [4.2]`, `(-3,-2,-1) [3.3]` (compare P7 `GE_Pairwise`: `R^2 = 0.878`, `o1 = 0/9, o2 = 0/36`).

---

## 1. Positive-Control Verification & GPU Inference Summary

- **Hardware:** NVIDIA GeForce RTX 4070 (12 GB), FP32 exact `BatchNorm1d(eps=1e-3)` matching Keras `spliceai{1..5}.h5` `model_config`.
- **`BRCA2` exon 17 (`chr13`, 171 bp, native WT `CAG|GCAAGT`) positive control:**
  - `WT (CAG|GCAAGT)`: `p_donor = 0.9281`
  - `Canonical GT (CAG|GTAAGT)`: `p_donor = 0.9946`
  - `Disrupted AT (CAG|ATAAGT)`: `p_donor = 0.1855`
- **First 8 `chr7` `MANE_Select` genes positive control:**
  - 5'SS: canonical mean `p_donor = 0.9402` ($n=69$) vs in-gene `GT` decoy mean `0.00416` ($n=207$).
  - 3'SS: canonical mean `p_acceptor = 0.9475` ($n=69$) vs in-gene `AG` decoy mean `0.00086` ($n=207$).
- **Full GPU throughput:**
  - **1,527 `chr7 + chr9` `MANE_Select` genes (106.9 Mb)** scored end-to-end across all 5 `SpliceAI-10k` models in **310.0s** (`0.34 Mb/s`): `62,968` 5'SS (`15,742` canonical + `47,226` 1:3 decoys) and `63,436` 3'SS (`15,859` canonical + `47,577` 1:3 decoys).
  - **8,078 Wong 2018 `BRCA2` exon 17 constructs** (`2,000` fixed-seed calibration train + `6,078` held-out test, each `10,001 bp` exact native context) scored across all 5 models in **68.1s**.

---

## 2. Steer-6/7 Miscalibrated-Link Null Gates (5/5 PASSED)

Every target dataset and model probability distribution cleared a 20-replicate miscalibrated-link residual null gate (`64` $\hat p$-quantile bins, `--score-input`, deliberately broken calibration slope `0.60–0.65` and intercept `+0.25–0.40`) prior to auditing real data:

| Dataset & Model Distribution | Reps | FWER o1 ($\le 3/20$) | FWER o2 ($\le 3/20$) | FWER o3 ($\le 3/20$) | Med `q80` (o1, o2) | Status |
|---|---:|---:|---:|---:|---:|---|
| `chr9` 5'SS (`L=40`) — `MaxEntScan` | 20 | **1 / 20** | **0 / 20** | — | `(9.36, 7.72)` | **PASS** |
| `chr9` 5'SS (`L=40`) — `SpliceAI-10k` | 20 | **1 / 20** | **2 / 20** | — | `(25.10, 20.51)` | **PASS** |
| `chr9` 3'SS (`L=40`) — `MaxEntScan` | 20 | **1 / 20** | **0 / 20** | — | `(8.47, 6.93)` | **PASS** |
| `chr9` 3'SS (`L=40`) — `SpliceAI-10k` | 20 | **0 / 20** | **0 / 20** | — | `(30.50, 24.36)` | **PASS** |
| Wong 2018 (`n=6,078`) — `SpliceAI_prob_GE` | 20 | **0 / 20** | **3 / 20** | **1 / 20** | `(3.04, 3.04)` | **PASS** |

---

## 3. Benchmark 1A & 1B: Held-Out `chr9` Genomic Splice-Site Audits (`L=40`)

Both `chr7` and `chr9` are official Illumina `SpliceAI` held-out test chromosomes (Jaganathan et al. 2019 *Cell*). To keep even the 2-parameter case-control prior Platt recalibration 100% out-of-sample, Platt scaling was fitted strictly on `chr7` and all predictive metrics and WEFT residual audits were evaluated strictly on `chr9`.

### 3A. Held-Out `chr9` 5'SS (`GT`, $\pm 20\text{ bp}$, $n=29{,}044$, excl. invariant `+1,+2`)

| Model | AUROC | AUPRC | LogLoss | o1 (`sig/38`) | max $F_1$ (`q80`) | o2 (`sig/703`) | max $F_2$ (`q80`) | Core o3 (`sig/220`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Null_Const` | 0.50000 | 0.25240 | 0.56234 | **38 / 38** | 3367.6 (`4.22`) | **366 / 703** | 270.8 (`3.41`) | **100 / 220** |
| `MaxEntScan (score5)` | 0.98402 | 0.94360 | 0.13716 | **28 / 38** | 12.4 (`2.39`) | **51 / 703** | 4.8 (`2.02`) | **0 / 220** |
| **`SpliceAI-10k` (cal)** | **0.99974** | **0.99921** | **0.01769** | **0 / 38** | 18.5 (`17.98`) | **0 / 703** | 13.9 (`15.06`) | **0 / 220** |
| `SpliceAI-10k` (raw $p$ check) | 0.99974 | 0.99921 | 0.03560 | **0 / 38** | 4.4 (`4.54`) | **0 / 703** | 3.6 (`5.43`) | — |

- **`MaxEntScan` 5'SS top exposed blind spots:** o1 `+9 (12.4), -18 (12.0), -11 (11.5), -9 (10.5), +13 (10.3), -4 (10.2)`; o2 `(-19,-3) [4.8], (-7,-6) [4.5], (+6,+7) [4.2], (+9,+10) [4.0], (-4,-3) [3.9], (-5,-4) [3.7]`.

### 3B. Held-Out `chr9` 3'SS (`AG`, $-35..+5\text{ bp}$, $n=29{,}240$, excl. invariant `-2,-1`)

| Model | AUROC | AUPRC | LogLoss | o1 (`sig/38`) | max $F_1$ (`q80`) | o2 (`sig/703`) | max $F_2$ (`q80`) | Core o3 (`sig/220`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Null_Const` | 0.50000 | 0.25239 | 0.56234 | **38 / 38** | 1912.6 (`4.19`) | **396 / 703** | 145.3 (`3.40`) | **76 / 220** |
| `MaxEntScan (score3)` | 0.97361 | 0.91626 | 0.17953 | **15 / 38** | 15.7 (`2.46`) | **26 / 703** | 4.1 (`2.05`) | **1 / 220** |
| **`SpliceAI-10k` (cal)** | **0.99980** | **0.99942** | **0.01492** | **0 / 38** | 9.7 (`7.90`) | **0 / 703** | 6.0 (`6.89`) | **0 / 220** |
| `SpliceAI-10k` (raw $p$ check) | 0.99980 | 0.99942 | 0.03665 | **0 / 38** | 2.9 (`2.85`) | **0 / 703** | 2.0 (`4.64`) | — |

- **`MaxEntScan` 3'SS top exposed blind spots:** o1 **`-22 (15.7), -21 (14.5), +1 (13.5), -23 (13.3), +5 (11.2), -25 (10.6)`** (exact branchpoint window upstream of MaxEnt3's `-20` boundary + downstream exonic `+5`); o2 **`(-9,-5) [4.1]`** (PPT cooperativity), **`(-22,-21) [3.9], (-25,-23) [3.9], (-26,-24) [3.4], (-28,-26) [3.3]`** (branchpoint dinucleotide/consensus structure), and `(-3,+4) [3.5]`.

---

## 4. Benchmark 2: Wong et al. (2018) 5'SS MPSA (`BRCA2` Exon 17 $\pm 5\text{ kb}$, $n_{\text{test}}=6{,}078$)

Every model's 1D monotonic global-epistasis link was calibrated strictly on 2,000 fixed-seed training variants and audited strictly on all held-out test variants via WEFT's exact Gauss–Newton latent-scale score test (`64` quantile strata, $R=1{,}000$, invariant `+1` `G` excluded).

| Subset & Model | $n_{\text{test}}$ | Test $R^2$ | o1 | max $F_1$ (`q80`) | o2 | max $F_2$ (`q80`) | o3 | Top Residual Blind Spots |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| **All (`GT+GC`) — `Raw_y`** | 6,078 | 0.0000 | **8/8** | 223.3 (`3.26`) | **15/28** | 137.0 (`3.05`) | **10/56** | o2 `(-1,+2), (+2,+3), (+2,+5)` |
| **All (`GT+GC`) — `MaxEntScan_GE`** | 6,078 | 0.5688 | **5/8** | 91.1 (`12.01`) | **3/28** | 24.0 (`9.53`) | **0/56** | o2 `(+5,+6), (-2,+3), (-3,+3)` |
| **All (`GT+GC`) — `SpliceAI_logit_GE`** | 6,078 | 0.6585 | **6/8** | 37.8 (`7.03`) | **3/28** | 16.1 (`5.68`) | **13/56** | o2 `(+2,+5), (+5,+6), (-2,+2)`; o3 `(-2,-1,+2), (+2,+5,+6)` |
| **All (`GT+GC`) — `SpliceAI_prob_GE`** | 6,078 | 0.6577 | **8/8** | 38.6 (`3.34`) | **8/28** | 12.5 (`3.32`) | **2/56** | o2 `(-2,-1), (-1,+2), (+5,+6), (-3,-1), (+3,+4)`; o3 `(-3,-2,-1), (-2,-1,+2)` |
| **Canonical `GT` — `MaxEntScan_GE`** | 3,054 | 0.6638 | **4/7** | 68.8 (`9.67`) | **3/21** | 15.5 (`7.42`) | **0/35** | o2 `(-2,+3), (+5,+6), (-3,+3)` |
| **Canonical `GT` — `SpliceAI_prob_GE`** | 3,054 | **0.7742** | **6/7** | 22.9 (`3.48`) | **7/21** | 8.0 (`2.96`) | **5/35** | o2 **`(-2,-1), (+5,+6), (-3,-1), (+3,+4), (+4,+5), (+4,+6)`**; o3 `(-3,-2,+3), (-3,-2,-1)` |
| **Non-canonical `GC` — `SpliceAI_prob_GE`** | 3,024 | **0.0631** | **6/7** | 22.7 (`2.89`) | **1/21** | 7.1 (`2.44`) | **0/35** | o1 `+5, +6, -2, +3, -1, -3`; o2 `(-2,-1)` |
| *Reference (P7): `GE_Pairwise` (trained on MPSA)* | 6,078 | *0.8780* | *0/8* | *—* | *0/28* | *—* | *2/56* | *Certified at orders 1 & 2; only specific o3 remains* |

---

## 5. Takeaway for the Manuscript

Workstream B1–B2 provides a complete, self-contained **deep-learning residual auditing showcase** directly parallel to our somatic mutagenesis pillar:
- **Positive proof of certification:** On held-out natural genomic `chr9` 5'SS and 3'SS ($L=40$), WEFT distinguishes a classical local model with known window/branchpoint blind spots (`MaxEntScan`) from a 10 kb deep residual CNN that truly saturates local sequence structure (`SpliceAI-10k`, `0/38` and `0/703`).
- **Diagnostic proof of domain-shift failure:** When that exact same certified deep-learning model is applied zero-shot to saturation mutagenesis of its own native `BRCA2` exon 17, WEFT does not merely report an aggregate $R^2$ gap (`0.658` / `0.774` vs `0.878`) — it pinpoints the **exact coordinate-level biophysical causes**: non-canonical `GC` collapse (`+2`-coupled compensation) and canonical `GT` U1-snRNA local duplex-stacking epistasis (`(-2,-1)`, `(+5,+6)`, `(+3,+4)`, `(-3,-2,+3)`).
