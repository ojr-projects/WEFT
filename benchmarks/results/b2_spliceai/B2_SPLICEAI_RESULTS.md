# Workstream B1–B2 Results: Official `SpliceAI-10k` (5-Model GPU Ensemble) vs `MaxEntScan` Head-to-Head Calibrated Residual Audit

*(Updated in Round 3 per Steers 11, 13, and 14: adds `total_weight`/`eff_n`/`top2_stratum_weight_frac` power diagnostics, planted-effect power gates, an unbiased shared-domain 5-chromosome hard-decoy benchmark, fixes the P7 `GE_Pairwise` reference $R^2$ typo `0.878 -> 0.707`, and replaces overstated genomic-certificate and Wong 2018 GC/U1 claims with accurate power-bounded conclusions.)*

**Engine:** WEFT Rust CLI (`--score-input`, exact Fisher / Gauss–Newton latent-scale score ANOVA, 64 $\hat p$-quantile strata with within-stratum weighted residual centering, $R = 1{,}000$ permutations, FWER $\le 0.05$)  
**Deep-Learning Model:** Official Illumina 5-model `SpliceAI-10k` ensemble loaded directly from Keras HDF5 weights (`spliceai{1..5}.h5`) via exact PyTorch CUDA port ([spliceai_torch.py](../../../python/spliceai_torch.py)) on NVIDIA GeForce RTX 4070 (12 GB)  
**Scripts:** [b1_build_splicing_datasets.py](../../b1_build_splicing_datasets.py), [b2_spliceai_audit.py](../../b2_spliceai_audit.py), [b2_hard_decoy_5chrom.py](../../b2_hard_decoy_5chrom.py), [b2_hard_decoy_shared_domain.py](../../b2_hard_decoy_shared_domain.py), [b2_wong_deepdive.py](../../b2_wong_deepdive.py)  
**Machine-Readable Artifacts:** [b2_summary.json](b2_summary.json), [b2_hard_decoy_5chrom.json](b2_hard_decoy_5chrom.json), [b2_wong_deepdive.json](b2_wong_deepdive.json)

---

## Executive Headline

Auditing `MaxEntScan` and `SpliceAI-10k` head-to-head illustrates **both the diagnostic precision of WEFT and a core statistical principle of residual auditing (Steer 11): a zero-hit audit is only as strong as its effective Fisher weight ($W_{\text{tot}} = \sum_i w_i$) and planted-effect detection power.**

1. **Held-Out Genomic Splice Sites (`chr9` random decoys & all-5-test-chrom `chr3+5+7+9` shared-domain hard decoys):**
   - **`MaxEntScan` (`W_tot = 1,262–2,965`, high power):**
     - On `chr9` random decoys (`L=40`), `MaxEntScan` clears core order-3 interactions (`100/220 -> 0/220` on 5'SS at adequate power), while WEFT flags **`28/38` o1 & `51/703` o2** on 5'SS and **`15/38` o1 & `26/703` o2** on 3'SS. *(Caveat per Steer 13: because random in-gene `GT`/`AG` decoys are predominantly intronic on both sides while real 5'SS have an upstream exon, 5'SS `-18..-4` and 3'SS `+5` mix exon-vs-intron composition with splicing regulatory motifs; by contrast, the 3'SS `-25..-21` branchpoint region is intronic-vs-intronic and persists cleanly on shared-domain hard decoys: `-21, -25, -22, -23` and `(-22,-21), (-25,-23), (-27,-25)`.)*
   - **`SpliceAI-10k` (`AUROC = 0.996–0.9998`, power-bounded clean audit — NOT an absolute zero-blind-spot certificate):**
     - On `chr9` random decoys, `SpliceAI-10k` (`AUROC = 0.99974 / 0.99980`) is so accurate that total Fisher weight collapses to **`W_tot = 166` (5'SS) and `122` (3'SS)** (~3% of constant, 76–83% in 2 strata). Our **planted-effect power gate** confirms directly that `0/38, 0/703` there has low power for moderate effects (`β = 0.5`: `1/20`, `β = 0.8`: `7/20`, `β = 1.2`: `18/20`).
     - Moving to **all 5 official SpliceAI held-out test chromosomes (`chr1` cal $\to$ `chr3+5+7+9` audit)** under a **Bayes-exact shared `x`-only hard-decoy domain** (`6.5 <= MaxEnt <= 9.2` applied identically to both canonical and decoys, zero collider bias) increases Fisher weight to **`W_tot = 266.2` (`effN = 1,779`, `top2 = 0.31`)** on 5'SS and **`213.0` (`effN = 1,415`, `top2 = 0.43`)** on 3'SS (`SpliceAI` still achieves `AUROC = 0.99623 / 0.99832`!).
     - Inside the uncertain boundary (`0.01 < p < 0.99`, exact nominal `q80 = (4.20, 4.15)` and `(3.97, 3.85)`), `SpliceAI-10k` remains clean (**`o1 = 0/38, o2 = 0/703`**), which our planted-effect gate quantifies precisely as **ruling out large local pairwise misses (`β >= 1.2`, 95% power on 5'SS / 60% on 3'SS)** while remaining underpowered for subtle local interactions (`β <= 0.8`).
2. **Zero-Shot Transfer to Experimental Saturation Mutagenesis (Wong et al. 2018 `BRCA2` exon 17 $\pm 5\text{ kb}$, $n_{\text{test}} = 6{,}078$):**
   - **Strong zero-shot quantitative accuracy on canonical `GT`:** Without any training on MPSA data, `SpliceAI-10k` embedded in native `BRCA2` exon 17 achieves **`R^2 = 0.7742`** on held-out canonical `GT` variants ($n=3{,}054$) — **outperforming `MaxEntScan_GE` (`0.6638`) and matching/exceeding an assay-trained pairwise model** (`~0.745` on `GT`; P7 `GE_Pairwise` overall `R^2 = 0.707`, across all `6,078` `GT+GC` variants).
   - **Assay-vs-genome single-position shift:** Because the continuous MPSA benchmark retains full power (`q80 = (3.48, 2.96)`), WEFT detects **`6/7` order-1 residuals** (`+6, +4, +5, -3, -1, +3`), showing where genomic `SpliceAI` and the minigene assay disagree on single-position weights. *(Note per Steer 14: because order-1 effects are shifted through a 1D link, accompanying order-2 hits reflect assay-vs-genome domain shift rather than isolated "U1 duplex stacking failure". Likewise, on non-canonical `GC` variants ($n=3{,}024$), only `0.6%` exceed `10%` PSI and assay-trained pairwise models reach only `R^2 = 0.05–0.13`, so `SpliceAI`'s `R^2 = 0.063` reflects the experimental noise floor rather than model collapse.)*

---

## 1. Positive-Control Verification & GPU Throughput

- **Hardware:** NVIDIA GeForce RTX 4070 (12 GB), FP32 exact `BatchNorm1d(eps=1e-3)` matching Keras `spliceai{1..5}.h5` `model_config`.
- **`BRCA2` exon 17 (`chr13`, 171 bp, native WT `CAG|GCAAGT`) positive control:** `WT (GC) = 0.9281`, `GT mutant = 0.9946`, `AT mutant = 0.1855`.
- **Scored datasets cached on RTX 4070:**
  - `1,527` `chr7 + chr9` `MANE_Select` genes (`106.9 Mb`) scored end-to-end in `310s` (`0.34 Mb/s`).
  - `56,000` hard-decoy `10,001 bp` windows across all 5 official test chromosomes (`chr1, chr3, chr5, chr7, chr9`; `5,222` genes) scored in `595s`.
  - `8,078` Wong 2018 `BRCA2` exon 17 constructs scored in `68s`.

---

## 2. Steer-6/7 Miscalibrated-Link Null Gates & Steer-11 Planted-Effect Power Curves

All null gates passed (`FWER <= 3/20` at `β = 0.0` under broken calibration `0.60*logit + 0.40`). Planted-effect curves inject a Watson–Crick pairwise logit shift `β * (I(WC) - 0.25)` into simulated outcomes and record empirical target-pair detection rate out of 20 replicates:

| Benchmark & Model Distribution | $W_{\text{tot}}$ | Null FWER (`β=0`: o1, o2) | Planted Pair Power (`β=0.5 / 0.8 / 1.2`) |
|---|---:|---:|---:|
| `chr9` random 5'SS — `MaxEntScan` | 1,262 | `1/20, 0/20` | — |
| `chr9` random 5'SS — `SpliceAI-10k` | **167.0** | `0/20, 2/20` | `1/20 (5%) / 7/20 (35%) / 18/20 (90%)` |
| `chr9` random 3'SS — `MaxEntScan` / `SpliceAI-10k` | 1,540 / **122.0** | `1/20, 0/20` / `0/20, 0/20` | — |
| **`chr3+5+7+9` Shared-Domain Hard 5'SS — `SpliceAI-10k`** | **266.2** | **`0/20, 0/20`** | `0/20 / 3/20 / 19/20 (95%)` |
| **`chr3+5+7+9` Shared-Domain Hard 3'SS — `SpliceAI-10k`** | **213.0** | **`1/20, 1/20`** | `0/20 / 0/20 / 12/20 (60%)` |
| Wong 2018 (`n=6,078`) — `SpliceAI_prob_GE` | high | `0/20, 3/20` (o3: `1/20`) | — |

---

## 3. Held-Out Genomic Audits: `chr9` Random Decoys & `chr3+5+7+9` Shared-Domain Hard Decoys

### 3A. `chr9` Random In-Gene Decoys (`L=40`, Platt-calibrated on `chr7`)

| Site Type (`n_audit`) | Model | AUROC | LogLoss | $W_{\text{tot}}$ (`effN` / `top2`) | o1 (`sig/38`) | o2 (`sig/703`) | Core o3 (`sig/220`) |
|---|---|---:|---:|---|---:|---:|---:|
| **5'SS (`29,044`)** | `Null_Const` | 0.50000 | 0.56234 | `5,446` | 38 / 38 | 366 / 703 | 100 / 220 |
| | `MaxEntScan` | 0.98402 | 0.13716 | `1,262` | **28 / 38** | **51 / 703** | **0 / 220** |
| | `SpliceAI-10k` | **0.99974** | **0.01769** | `166` *(low power)* | 0 / 38 | 0 / 703 | 0 / 220 |
| **3'SS (`29,240`)** | `Null_Const` | 0.50000 | 0.56234 | `5,482` | 38 / 38 | 396 / 703 | 76 / 220 |
| | `MaxEntScan` | 0.97361 | 0.17953 | `1,540` | **15 / 38** | **26 / 703** | 1 / 220 |
| | `SpliceAI-10k` | **0.99980** | **0.01492** | `122` *(low power)* | 0 / 38 | 0 / 703 | 0 / 220 |

### 3B. Unbiased Shared-Domain Hard Decoys Across All 5 Official Test Chromosomes (`chr1` cal $\to$ `chr3+5+7+9` audit)

Exact shared `x`-only domain applied identically to both canonical (`y=1`) and in-gene decoys (`y=0`) — zero collider/ascertainment bias (`5'SS`: `6.5 <= MaxEnt5 <= 9.2`, `+5=G`, `+3 in {A,G}`; `3'SS`: `6.5 <= MaxEnt3 <= 9.2`, `-3 in {C,T}`). Information is well-distributed across sites (the 10 largest residuals carry `4%` of squared residual vs `76–90%` on random `chr9` decoys; `316` 5'SS and `356` 3'SS sites have `|residual| > 0.5`). Decoys are sites absent from the `MANE_Select` transcript; checking against all other GENCODE transcripts shows minor alternative-isoform label noise (`17/79` high-scoring 5'SS decoys = `5%` of squared residual; `7/46` 3'SS = `2%`), which does not affect conclusions. Note that `MaxEntScan` 5'SS hard-decoy hits (`34/38, 120/703`) retain the exon-vs-intron caveat (`90%` of in-gene decoys are intronic), whereas `MaxEntScan` 3'SS branchpoint residuals (`-25..-21`) compare intronic-vs-intronic sequence. For `SpliceAI-10k`, the boundary-subset (`0.01 < p < 0.99`) rows have nominal thresholds (`q80 ≈ 4`) and are the primary reported figures:

| Site Type (`n_audit`) | Model | AUROC | LogLoss | $W_{\text{tot}}$ (`effN` / `top2`) | o1 (`sig/38`, `q80`) | o2 (`sig/703`, `q80`) |
|---|---|---:|---:|---|---:|---:|
| **Hard 5'SS (`11,240`)** | `Null_Const` | 0.50000 | 0.66269 | `2,636.9` (`11,240` / `1.00`) | 34 / 38 (`4.24`) | 203 / 703 (`4.11`) |
| | `MaxEntScan` | 0.64773 | 0.63133 | `2,457.6` (`10,997` / `0.05`) | **34 / 38** (`4.03`) | **120 / 703** (`4.09`) |
| | `SpliceAI-10k` (all) | **0.99623** | **0.07213** | `266.2` (`1,779` / `0.31`) | 0 / 38 (`1.41`) | 0 / 703 (`1.38`) |
| | `SpliceAI-10k` (`0.01<p<0.99`, `n=2,907`) | — | — | `255.4` (`1,640`) | **0 / 38** (`4.20`, `maxF=4.6`) | **0 / 703** (`4.15`, `maxF=3.1`) |
| **Hard 3'SS (`12,899`)** | `Null_Const` | 0.50000 | 0.68794 | `3,170.6` (`12,899` / `1.00`) | 29 / 38 (`4.24`) | 26 / 703 (`4.16`) |
| | `MaxEntScan` | 0.63666 | 0.66011 | `2,964.8` (`12,808` / `0.03`) | **30 / 38** (`4.33`) | **23 / 703** (`4.33`) |
| | `SpliceAI-10k` (all) | **0.99832** | **0.05144** | `213.0` (`1,415` / `0.43`) | 1 / 38 (`-35`, `9.57`) | 0 / 703 (`9.19`) |
| | `SpliceAI-10k` (`0.01<p<0.99`, `n=2,290`) | — | — | `202.4` (`1,280`) | **0 / 38** (`3.97`, `maxF=5.0`) | **0 / 703** (`3.85`, `maxF=3.9`) |

---

## 4. Zero-Shot Wong et al. (2018) 5'SS MPSA (`BRCA2` Exon 17 $\pm 5\text{ kb}$, $n_{\text{test}}=6{,}078$)

1D monotonic link calibrated on 2,000 fixed-seed training variants and audited on held-out test variants via WEFT's Gauss–Newton latent-scale score test (`64` bins, $R=1{,}000$, excl. invariant `+1` `G`):

| Subset & Model | $n_{\text{test}}$ | Test $R^2$ | o1 | o2 | o3 | Interpretation |
|---|---:|---:|---:|---:|---:|---|
| **All (`GT+GC`) — `MaxEntScan_GE`** | 6,078 | 0.5688 | 5 / 8 | 3 / 28 | 0 / 56 | Local 9-mer baseline |
| **All (`GT+GC`) — `SpliceAI_prob_GE`** | 6,078 | **0.6577** | 8 / 8 | 8 / 28 | 2 / 56 | Strong zero-shot; assay-vs-genome shift |
| **Canonical `GT` — `MaxEntScan_GE`** | 3,054 | 0.6638 | 4 / 7 | 3 / 21 | 0 / 35 | Local 9-mer baseline |
| **Canonical `GT` — `SpliceAI_prob_GE`** | 3,054 | **0.7742** | 6 / 7 | 7 / 21 | 5 / 35 | Matches assay-trained pairwise (`~0.745`); main-effect domain shift at `+6,+4,+5,-3,-1,+3` |
| **Non-canonical `GC` — `SpliceAI_prob_GE`** | 3,024 | 0.0631 | 6 / 7 | 1 / 21 | 0 / 35 | Assay noise floor (`0.6%` > 10% PSI; assay-trained pairwise gets `0.05–0.13`) |
| *Reference (P7): `GE_Pairwise` (trained on MPSA)* | 6,078 | ***0.707*** | *0 / 8* | *0 / 28* | *2 / 56* | *Assay-trained pairwise baseline (`p7_splicing_latent_audit.py`)* |
