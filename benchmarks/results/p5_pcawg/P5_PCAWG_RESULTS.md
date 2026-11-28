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

## 3. Signature-Specificity `2×2` Factorial `dd` (Repaired Exact Stratified $S \times 2 \times 2 \times 4^2$ IPF, Cross-Contrast BH)

*Updated after `docs/interim_audit.md` Steer 1: exact stratified $S \times 2 \times 2 \times 4^2$ common-interaction IPF (`9` df) eliminates Simpson/non-collapsibility pooling bias across mismatched trinucleotide spectra (`q80 = 28.8–29.4`, `perm_mean = 9.0` across all 12 contrasts; see `docs/INTERIM_AUDIT_RESPONSE.md`).*

| Contrast (Signature vs. Baseline) | Val `q80` | `dd` Confirmed (cross-BH) | > `±2 bp` | Distant ($\min|o|\ge 5$) | Val $\lambda_2$ | Top Confirmed Signature-Specific Pairs |
|---|---:|---:|---:|---:|---:|---|
| `SBS2` vs `SBS5_C` | `29.0` | `4/4` | `4` | `0` | `1.13` | `(-4,+2)` ($G^2_{dd}=202$, $r=0.95$, WC `+0.21`); `(+2,+3)` (`104`); `(+3,+4)` (`63`); `(-5,+2)` (`60`, WC `+0.10`) |
| `SBS13` vs `SBS5_C` | `29.1` | `3/4` | `3` | `0` | `1.12` | `(-4,+2)` ($G^2_{dd}=216$, $r=0.97$, WC `+0.23`); `(+2,+3)` (`99`); `(-5,+2)` (`52`, WC `+0.10`) |
| `SBS2` vs `SBS13` | `29.1` | `6/6` | `6` | `2` | `1.04` | `(+2,+3)` ($G^2_{dd}=466$, $r=0.97$); `(+6,+7)` (`88`); `(+2,+4)` (`72`); `(+3,+4)` (`72`) |
| `SBS7a` vs `SBS5_C` | `29.3` | `10/10` | `9` | `1` | `1.14` | `(-3,-2)` (`533`); `(-4,-3)` (`259`); `(-5,-4)` (`208`); `(-5,-3)` (`102`) |
| `SBS18` vs `SBS5_C` | `29.3` | `2/2` | `2` | `0` | `1.08` | `(+2,+3)` (`134`); `(-3,-2)` (`96`) |
| `SBS1` vs `SBS5_C` | `29.2` | **`0/0`** | `0` | `0` | **`1.00`** | *(Full-power negative control)* |
| `SBS17b` vs `SBS3_T` | `29.4` | `27/33` | `27` | `17` | `1.30` | `(-3,-2)` (`461`); `(+2,+3)` (`247`); `(+5,+6)` (`191`); `(-4,-3)` (`186`) — **10.3-bp nucleosome rotational phasing** |
| `SBS17a` vs `SBS3_T` | `29.3` | `16/20` | `15` | `9` | `1.30` | `(-3,-2)` (`533`); `(-4,-3)` (`211`); `(-8,-7)` (`112`); `(-4,-2)` (`95`) — **10.3-bp nucleosome rotational phasing** |
| `SBS17b` vs `SBS17a` | `29.3` | `14/15` | `13` | `4` | `1.19` | `(+2,+3)` (`407`); `(-3,-2)` (`249`); `(+2,+4)` (`157`); `(+4,+5)` (`156`) |
| `MMR_MSI_T` vs `SBS3_T` | `29.3` | `3/4` | `3` | `0` | `1.18` | `(+2,+3)` (`233`); `(+3,+4)` (`162`); `(-3,-2)` (`101`) |
| `SBS9` vs `SBS3_T` | `28.8` | `2/2` | `2` | `0` | `1.07` | `(-3,-2)` (`139`); `(-4,-3)` (`50`) |
| `SBS22` vs `SBS3_T` | `29.4` | `3/3` | `2` | `0` | `1.07` | `(+2,+3)` (`71`); `(-3,-2)` (`36`); `(-2,+2)` (`36`) |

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
