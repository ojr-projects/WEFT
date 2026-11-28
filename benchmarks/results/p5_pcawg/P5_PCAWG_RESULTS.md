# P5 Locked 50/50 Pan-Cancer WGS Discovery & Confirmation Results (PCAWG)

*Open-access ICGC PCAWG WGS (`23.16M` consensus MAF records, `1,831` unique donors, `SHA256`-locked 50/50 split: `920` discovery / `911` held-out validation, `0` overlap; repeat-masked `hg19`, `±15 bp`, `R=2,000` stratified permutations, `--exclude-offsets -1,1`).*

## 1. Verdict: **P5 CLEAR PASS**

- **Pre-discovery WGS Null Calibration Gate (19 cohorts):** order-1 FWER `2/19`, order-2 FWER `1/19`, mean $\lambda_2 = 0.993$ (**PASS**).
- **Locked Order-2 Discovery → Validation Replication:** **`244/275` (88.7%)** confirmed on completely unseen held-out donors (`p_adj_val <= 0.05` AND `LOR` Pearson `r > 0.50`, typical `r = 0.85–0.996`).
- **Locked Order-3 Discovery → Validation Replication:** **`12/12` (100.0%)** pure 3-way interactions confirmed across **4 distinct signatures** (`SBS2`, `SBS7a`, `SBS17a`, `SBS17b`).
- **Non-APOBEC cohorts with confirmed interactions beyond `±2 bp`:** **`15` cohorts** (gate required `>= 3`; **`7` non-APOBEC cohorts** extend beyond `±4 bp`!).

## 2. Head-to-Head Comparator Ceilings (Same Locked WGS Splits)

| Method | Structural Scope | Confirmed WEFT Order-2 Hits Recovered | Blind Spot |
|---|---|---:|---:|
| **WEFT (`±15 bp`, $k=1..3$)** | Exhaustive $4^k$ IPF + stratified max-$T$ | **`244/244` (100%)** + `12` order-3 | — |
| **`pmsignature`** | Order-1 independent flanking positions | `0/244` (0.0%) | **100.0% blind** to all pairwise/higher-order interactions |
| **`mutation_motif`** | Joint log-linear table capped at `±2 bp` | `7/244` (2.9%) | **97.1% blind** (`237` confirmed hits > `±2 bp`) |
| **Contiguous 9-mer (`Baymer` `±4 bp`)** | Contiguous window up to `±4 bp` | `85/244` (34.8%) | **65.2% blind** (`159` confirmed hits > `±4 bp`) |

## 3. Signature-Specificity `2×2` Factorial `dd` (Cancelling Shared Baseline Mutability)

| Contrast (Signature vs. Baseline) | `dd` Confirmed (Disc→Val) | > `±2 bp` | > `±4 bp` | Val $\lambda_2$ | Top Confirmed Signature-Specific Pairs |
|---|---:|---:|---:|---:|---|
| `SBS2` vs `SBS5_C` | `1/1` | `1` | `0` | `1.18` | `(-4,+2)` ($G^2_{dd}=437$, $r=0.99$, WC `+0.22`) |
| `SBS13` vs `SBS5_C` | `2/2` | `2` | `0` | `1.16` | `(-4,+2)` ($G^2_{dd}=337$, $r=0.98$, WC `+0.21`); `(+2,+3)` ($G^2_{dd}=236$, $r=0.95$, WC `+0.01`) |
| `SBS2` vs `SBS13` | `6/6` | `6` | `2` | `1.05` | `(+2,+3)` ($G^2_{dd}=456$, $r=0.97$, WC `+0.05`); `(+6,+7)` ($G^2_{dd}=82$, $r=0.82$, WC `-0.06`); `(+3,+4)` ($G^2_{dd}=72$, $r=0.86$, WC `-0.01`) |
| `SBS7a` vs `SBS5_C` | `3/3` | `3` | `1` | `1.28` | `(-3,-2)` ($G^2_{dd}=1330$, $r=0.99$, WC `+0.00`); `(-4,-3)` ($G^2_{dd}=563$, $r=0.98$, WC `-0.04`); `(-5,-4)` ($G^2_{dd}=473$, $r=0.99$, WC `+0.03`) |
| `SBS18` vs `SBS5_C` | `3/3` | `2` | `0` | `1.17` | `(+2,+3)` ($G^2_{dd}=205$, $r=0.92$, WC `-0.06`); `(-3,-2)` ($G^2_{dd}=150$, $r=0.88$, WC `-0.12`); `(-2,+2)` ($G^2_{dd}=84$, $r=0.82$, WC `-0.03`) |
| `SBS1` vs `SBS5_C` | `0/0` | `0` | `0` | `1.17` | — |
| `SBS17b` vs `SBS3_T` | `2/2` | `2` | `0` | `1.59` | `(-3,-2)` ($G^2_{dd}=1033$, $r=0.99$, WC `-0.05`); `(+2,+3)` ($G^2_{dd}=626$, $r=0.98$, WC `-0.03`) |
| `SBS17a` vs `SBS3_T` | `1/1` | `1` | `0` | `1.60` | `(-3,-2)` ($G^2_{dd}=1370$, $r=0.99$, WC `-0.15`) |
| `SBS17b` vs `SBS17a` | `6/6` | `6` | `2` | `1.14` | `(+2,+3)` ($G^2_{dd}=598$, $r=0.94$, WC `-0.02`); `(-3,-2)` ($G^2_{dd}=267$, $r=0.83$, WC `+0.10`); `(+2,+4)` ($G^2_{dd}=152$, $r=0.91$, WC `+0.01`) |
| `MMR_MSI_T` vs `SBS3_T` | `4/7` | `4` | `1` | `1.29` | `(+2,+3)` ($G^2_{dd}=391$, $r=0.56$, WC `+0.13`); `(+3,+4)` ($G^2_{dd}=218$, $r=0.85$, WC `+0.12`); `(-3,-2)` ($G^2_{dd}=115$, $r=0.84$, WC `+0.00`) |
| `SBS9` vs `SBS3_T` | `3/4` | `3` | `0` | `1.04` | `(-3,-2)` ($G^2_{dd}=210$, $r=0.90$, WC `-0.09`); `(-4,-3)` ($G^2_{dd}=56$, $r=0.68$, WC `+0.00`); `(+2,+3)` ($G^2_{dd}=39$, $r=0.85$, WC `+0.05`) |
| `SBS22` vs `SBS3_T` | `1/1` | `1` | `0` | `1.13` | `(+2,+3)` ($G^2_{dd}=123$, $r=0.87$, WC `+0.02`) |

## 4. Confirmed Pure Order-3 Triples (`12/12 = 100%` Held-Out Replication)

| Cohort | Triple | $G^2_{\text{disc}}$ | $G^2_{\text{val}}$ | $p_{\text{adj,val}}$ | Top Pure 3-Way Enriched 3-mers (Validation) |
|---|---|---:|---:|---:|---|
| `SBS17a` | `(-4,-3,-2)` | `156.6` | `180.6` | `4.41e-18` | `AAA` (`+0.14`), `TAC` (`+0.13`), `TTT` (`+0.12`) |
| `SBS17a` | `(-6,-5,-4)` | `111.1` | `90.2` | `4.47e-05` | `CGG` (`+0.16`), `GTG` (`+0.10`), `GCC` (`+0.08`) |
| `SBS17b` | `(-4,-3,-2)` | `415.2` | `326.7` | `9.63e-36` | `AAA` (`+0.16`), `CTA` (`+0.11`), `TTT` (`+0.11`) |
| `SBS17b` | `(-5,-3,-2)` | `180.6` | `215.2` | `3.78e-21` | `GCG` (`+0.14`), `AAA` (`+0.14`), `ATT` (`+0.12`) |
| `SBS17b` | `(-5,-4,-2)` | `129.3` | `155.6` | `2.46e-13` | `AAA` (`+0.11`), `ATT` (`+0.10`), `CGT` (`+0.09`) |
| `SBS17b` | `(-5,-4,-3)` | `229.2` | `131.6` | `3.43e-10` | `CGA` (`+0.13`), `ATT` (`+0.11`), `AAA` (`+0.10`) |
| `SBS17b` | `(+2,+3,+4)` | `156.3` | `117.2` | `2.58e-08` | `CAA` (`+0.10`), `CTT` (`+0.10`), `ACA` (`+0.10`) |
| `SBS17b` | `(+3,+4,+5)` | `123.4` | `108.3` | `3.83e-07` | `AAG` (`+0.12`), `CCG` (`+0.12`), `CTT` (`+0.10`) |
| `SBS17b` | `(+7,+8,+9)` | `112.4` | `98.9` | `6.55e-06` | `CGT` (`+0.21`), `ACG` (`+0.09`), `ATT` (`+0.09`) |
| `SBS2` | `(-4,-3,+2)` | `199.2` | `145.0` | `5.68e-12` | `GTC` (`+0.20`), `CTG` (`+0.19`), `GCG` (`+0.16`) |
| `SBS7a` | `(-4,-3,-2)` | `180.2` | `223.1` | `1.63e-21` | `TTT` (`+0.17`), `CTG` (`+0.14`), `CAC` (`+0.14`) |
| `SBS7a` | `(-5,-4,-3)` | `127.3` | `148.4` | `4.58e-12` | `TGG` (`+0.09`), `ATT` (`+0.08`), `CTA` (`+0.08`) |
