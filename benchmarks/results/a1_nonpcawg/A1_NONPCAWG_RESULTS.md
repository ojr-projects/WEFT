# Workstream A1: External Independent-Caller WGS Replication (`nonPCAWG`) & `POLE` (`SBS10a/b`) Scan

*Completed 2026-11-28. Addresses Interim Audit Steer 4 (single-pipeline/caller confounding) and adds `POLE` (`SBS10a/b`), `SBS4` (tobacco smoking), and `SBS28`.*

---

## 1. Cohort Provenance & Zero-Overlap Safeguards

- **Data sources:** Open-access ICGC PCAWG7 `nonPCAWG` mutation catalogs (`WGS_Other.20180413.simple.gz`, 28.7M records across 29 independent WGS studies; `WES_Other.20180327.simple.gz`, 1.64M records) paired with SigProfiler sample exposures (`nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv`, `nonPCAWG_WES_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv`) and COSMIC v3 WGS reference signatures (`sigProfiler_SBS_signatures_2019_05_22.csv`).
- **Strict zero-donor-overlap exclusion against PCAWG:** Cross-checking every ID and donor prefix against `pcawg_donor_split_v1.tsv` and `pcawg_sample_sheet.tsv` identified and excluded **149** overlapping WGS samples (`145` exact + `4` donor-prefix) and **480** overlapping WES samples before extraction, leaving **1,529 strictly independent WGS tumors (29 studies)** and **2,342 independent `hg19` WES tumors (59 studies)**.
- **Exact Bayesian posterior assignment ($P \ge 0.70$):** $P(k \mid s, c) = E_{s,k} W_{c,k} / \sum_j E_{s,j} W_{c,j}$, verified against published SigProfiler PCAWG posterior tables (`max |Δp| = 0.00128` across 96 channels × 65 signatures).
- **On-the-fly reference base verification:**
  - `WGS_Other` (`GRCh37`/`hg19`): **11,898,373** uppercase repeat-masked SNVs matched `hg19.fa.gz` (`99.895%` exact ref match).
  - `WES_Other` (`GRCh37`/`hg19`): **750,887** uppercase SNVs matched `hg19.fa.gz` (`99.238%` exact ref match). Records labeled `GRCh38` in `WES_Other` showed only `55.3%` ref match (mis-lifted/legacy coordinates) and were strictly excluded before scanning.

---

## 2. Phase 0: Independent-Caller Null Calibration Gate — **PASS**

Control-vs-control WGS null cohorts (`1:2` locally matched `±500 bp` repeat-masked trinucleotide controls, `exclude_offsets = [-1, +1]`, `R = 1,000`):

- **Order-1 FWER ($\alpha = 0.05$):** **`0 / 17`** (`0.0%`)
- **Order-2 FWER ($\alpha = 0.05$):** **`0 / 17`** (`0.0%`), **median $\lambda_2 = 1.005$** (range `0.944–1.046`)
- **Order-3 FWER ($\alpha = 0.05$):** **`0 / 6`** (`0.0%`), $\lambda_3 \in [0.981, 0.998]$ (`SBS2`, `SBS13`, `SBS4`, `SBS5_C`, `SBS7a`, `SBS17b`)
- **Full-power stratified `dd` negative control (`SBS1 vs SBS5_C`, `58,720` vs `96,459` WGS mutations):** **`0` max-T hits, `0` min-P hits, $\lambda_2 = 0.986$, `perm_max_o2_q80 = 29.5`** (matching PCAWG `0/0`, $\lambda_2 = 1.000$).
- **WES `hg19` control-vs-control nulls (`±100 bp`):** Order-1 FWER **`0 / 6`**, Order-2 FWER **`1 / 6`** ($\lambda_2 \in [1.000, 1.044]$).

---

## 3. External `nonPCAWG` WGS Replication of PCAWG Features

Across the **14 shared WGS cohorts**, **`252 / 275` (`91.6%`)** of PCAWG discovery+validation confirmed order-2 pairs replicated independently in `nonPCAWG` WGS at genome-wide Westfall–Young FWER $\le 0.05$, with a **median 16-cell `LOR` Pearson correlation of `r = 0.9201`**.

| Cohort | `nonPCAWG` $n_{\text{fg}}$ | PCAWG Confirmed → `nonPCAWG` FWER $\le 0.05$ | Median 16-cell `LOR` $r$ | Order-1 28×4 `LOR` $r$ | Key Replicated / Discovered Features |
|---|---:|---:|---:|---:|---|
| **`SBS2`** | `98,283` | **`10 / 10` (`100%`)** | **`0.9682`** | **`0.9876`** | `(-4,+2)` $G^2=1,764.8$, `(-5,+2)` $G^2=316.2$; **o3 `(-4,-3,+2)` $G^2=401.7$ ($p=5.9\times 10^{-44}$)** |
| **`SBS13`** | `98,453` | **`14 / 14` (`100%`)** | **`0.9163`** | **`0.9920`** | `(-4,+2)` $G^2=1,261.3$, `(-5,+2)` $G^2=204.6$; **o3 `(-4,-3,+2)` $G^2=229.5$ ($p=3.9\times 10^{-24}$)** |
| **`SBS7a`** | `94,180` | **`32 / 35` (`91.4%`)** | **`0.9400`** | **`0.9963`** | `(-3,-2)` $G^2=2,184.8$, `(-4,-3)` $G^2=980.3$, `(-5,-4)` $G^2=796.0$; o3 `(-4,-3,-2)` $G^2=193.6$ |
| **`SBS17b`** | `99,280` | **`80 / 87` (`92.0%`)** | **`0.9468`** | **`0.9985`** | 10.3-bp nucleosome minor-groove wave (`o1 r = 0.9985`); o3 `(-4,-3,-2)` $G^2=389.1$ |
| **`SBS17a`** | `50,078` | **`70 / 79` (`88.6%`)** | **`0.9145`** | **`0.9956`** | Shared 10.3-bp nucleosome wave (`-3,-2` $G^2=2,970.8$; `-8,-7` $G^2=650.8$) |
| **`SBS18`** | `62,718` | **`10 / 10` (`100%`)** | **`0.8853`** | **`0.9478`** | `(+2,+3)` $G^2=766.1$, `(-3,-2)` $G^2=446.9$ |
| **`MMR_MSI_T`** | `64,437` | **`13 / 13` (`100%`)** | **`0.8169`** | **`0.7085`** | Alternating dinucleotides `(+2,+4)` $G^2=840.0$, `(-4,-2)` $G^2=575.7$ |
| **`SBS1`** | `58,720` | `6 / 7` (`85.7%`) | `0.9330` | `0.9646` | CpG background only; **`0/0` vs `SBS5_C` in stratified `dd`** |
| **`SBS4`** *(new)* | `94,681` | *(0 in public PCAWG)* | — | `0.6661` | **Smoking-specific `dd` vs `SBS5_C`:** `(-3,-2)` $G^2=176.6$ (`AA`), `(+2,+3)` $G^2=64.9$, `(-6,-5)` $G^2=40.7$; `0` o3 hits |
| **`SBS28`** *(new)* | `13,811` | *(new WGS)* | — | — | **Stomach `T>G` `dd` vs `SBS3_T`:** 9 pairs (`(-3,-2)` $G^2=119.3$, `(+5,+6)` $G^2=77.1$, `(-8,-7)` $G^2=53.6$) |

### Exact Stratified Factorial `dd` Replication — `SBS2 vs SBS13` (`q80 = 29.1`)

Our novel PCAWG finding that `SBS2` (C>T) and `SBS13` (C>G/C>A) share the upstream hairpin stem `(-4,+2)` yet diverge across downstream `+2..+7` pairs **replicates decisively** in independent `nonPCAWG` WGS (`8 / 9` PCAWG validation pairs replicate at genome-wide FWER $\le 0.05$, with 16-cell `lor_diff` correlation $|r_{16}| = 0.72\text{–}0.96$):

| Pair | PCAWG Val $G^2_{\text{dd}}$ ($p_{\text{adj}}$) | `nonPCAWG` WGS $G^2_{\text{dd}}$ ($p_{\text{adj}}$) | 16-cell $|r_{\text{PCAWG, nonPCAWG}}|$ | Top Differential Cells |
|---|---:|---:|---:|---|
| **`(+2, +3)`** | `465.9` (`5.4e-72`) | **`838.5` (`2.2e-139`)** | **`0.956`** | `TT (+0.349)`, `GT (-0.269)`, `AT (-0.191)` |
| **`(+2, +4)`** | `72.3` (`2.1e-08`) | **`177.2` (`1.2e-26`)** | **`0.942`** | `TG (+0.170)`, `GG (-0.154)`, `TC (-0.128)` |
| **`(-3, -2)`** | `63.4` (`5.7e-07`) | **`149.4` (`6.5e-22`)** | **`0.909`** | `AC (+0.114)`, `GA (-0.103)`, `AG (-0.099)` |
| **`(+3, +4)`** | `71.9` (`2.4e-08`) | **`134.7` (`2.1e-19`)** | **`0.946`** | `CC (-0.131)`, `TT (+0.114)`, `CG (+0.113)` |
| **`(+6, +7)`** | `87.5` (`7.3e-11`) | **`111.8` (`1.6e-15`)** | **`0.878`** | `AG (-0.115)`, `AT (+0.100)`, `CG (+0.091)` |
| **`(+5, +6)`** | `54.0` (`1.9e-05`) | **`96.5` (`6.8e-13`)** | **`0.752`** | `AA (-0.094)`, `TT (-0.087)`, `TG (+0.079)` |
| **`(+4, +7)`** | `43.6` (`9.0e-04`) | **`46.7` (`2.1e-04`)** | **`0.719`** | `CT (-0.055)`, `AT (+0.054)` |

*(Note: All 12 `nonPCAWG` WGS stratified `dd` contrasts achieved `perm_max_o2_q80` tightly between `28.9` and `29.6`, confirming zero Simpson pooling bias.)*

---

## 4. `POLE` (`SBS10a` / `SBS10b`) Scan in `nonPCAWG` `hg19` WES

To eliminate exon-capture and 3-bp codon-periodicity confounding in exome data, we evaluated `WES_SBS10a` (`n=15,386`) and `WES_SBS10b` (`n=1,727`) both directly (`±100 bp` controls) and via **exome-controlled stratified factorial `dd` against `WES_SBS5_C` (`n=77,722`)** (identical exome target and reading frames cancel identically):

- **Positive control (`WES_SBS2 vs WES_SBS5_C`, `n=9,925` vs `77,722`):** Cleanly recovers APOBEC hairpin stems `(-4,+2)` ($G^2_{\text{dd}}=64.4, p=4.5\times 10^{-7}$) and `(-5,+2)` ($G^2_{\text{dd}}=39.5, p=4.2\times 10^{-3}$), `q80 = 29.1`.
- **Negative control (`WES_SBS1 vs WES_SBS5_C`, `n=22,766` vs `77,722`):** $\lambda_2 = 1.048$, `q80 = 29.1` (only 1 borderline distal pair at $p=0.033$).
- **`POLE SBS10a` Order-1 Profile:** Recovers the canonical Pol-$\varepsilon$ exonuclease-domain hotspot extending across `±6 bp`: **`-2 C`** ($G^2=5,144$), **`+2 G`** ($G^2=3,644$), **`+3 A`** ($G^2=2,951$), **`-4 C`** ($G^2=2,076$), **`-3 C`** ($G^2=1,074$), **`+4 A/C`** ($G^2=675$), **`-6 G`** ($G^2=521$).
- **`POLE SBS10a vs WES_SBS5_C` Stratified `dd` (`q80 = 29.2`, 5 max-T / 11 min-P pairs):** Reveals a **striking 5'/3' mechanistic asymmetry**: while upstream `-6..-2` preferences are nearly pure order-1 additive (`(-3,-2)` `dd` $p=0.23$), **all 5 genome-wide significant pairwise epistatic interactions lie strictly on the 3' downstream (`+2..+6`) primer-template tract**:
  - `(+5, +6)`: $G^2_{\text{dd}} = 66.8$ ($p_{\text{adj}} = 1.01\times 10^{-7}$, `TT +0.231`, `TA -0.192`)
  - `(+2, +3)`: $G^2_{\text{dd}} = 65.0$ ($p_{\text{adj}} = 2.06\times 10^{-7}$, `AA -0.262`, `GT -0.253`, `GA +0.180`)
  - `(+3, +4)`: $G^2_{\text{dd}} = 57.7$ ($p_{\text{adj}} = 3.37\times 10^{-6}$, `TG +0.195`, `TC -0.177`)
  - `(+4, +5)`: $G^2_{\text{dd}} = 46.6$ ($p_{\text{adj}} = 2.44\times 10^{-4}$, `TA -0.229`, `CG -0.214`)
  - `(+2, +4)`: $G^2_{\text{dd}} = 37.3$ ($p_{\text{adj}} = 1.20\times 10^{-2}$, `GA +0.152`, `TG +0.152`)
- **`POLE SBS10b` (`n=1,727` `TCG>TTG`):** Order-1 confirms `-2` ($G^2=231.7$) and `-4` ($G^2=38.9$), with `0` order-2 `dd` pairs at current WES sample size (`n=1,727`, $\lambda_2 = 1.025$).

---

## 5. Artifacts Generated

- Extraction script: [`benchmarks/a1_nonpcawg_extract.py`](../../a1_nonpcawg_extract.py)
- Scan & replication script: [`benchmarks/a1_nonpcawg_scan.py`](../../a1_nonpcawg_scan.py)
- Machine-readable summary: [`benchmarks/results/a1_nonpcawg/a1_summary.json`](./a1_summary.json)
