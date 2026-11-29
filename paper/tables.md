# Supplementary Tables for WEFT Manuscript

All main-text display items are the six composite figures ([fig1_method.pdf](figures/fig1_method.pdf) through [fig6_splicing.pdf](figures/fig6_splicing.pdf)); summary tables are provided below as Supplementary Tables 1–4 (and embedded directly in [weft_biorxiv.pdf](weft_biorxiv.pdf)). Every value traces directly to committed outputs under `benchmarks/results/`.

---

## Supplementary Table 1 | Noise-only calibration summary across 402 control screens

| Screen family | Screens (*n*) | Order-1 FWER | Order-2 FWER | Median / mean $\lambda_2$ |
|---|---:|---:|---:|---:|
| Synthetic discrete (null) | 100 | 2/100 (2.0%) | 1/100 (1.0%) | 1.00 |
| Synthetic stratified contrast (null) | 100 | 2/100 (2.0%) | 5/100 (5.0%) | 1.00 |
| Synthetic continuous residual (null) | 100 | 2/100 (2.0%) | 2/100 (2.0%) | 1.00 |
| PCAWG WGS control vs control | 19 | 2/19 (10.5%) | 1/19 (5.3%) | 0.993 (mean) |
| External non-PCAWG WGS control vs control | 17 | 0/17 (0.0%) | 0/17 (0.0%) | 1.005 (median) |
| External non-PCAWG WES control vs control | 6 | 0/6 (0.0%) | 1/6 (16.7%) | 1.023 (median) |
| Miscalibrated-link residual nulls (germline & splicing) | 60 | 1/60 (1.7%) | 2/60 (3.3%) | 1.00 |

---

## Supplementary Table 2 | External whole-genome and whole-exome stratified contrast summary and PCAWG replication

| Stratified contrast | $n_{\text{fg},A}$ | $n_{\text{fg},B}$ | $\lambda_2$ | Sig. pairs | PCAWG rep. (same-orient. *r*) | Leading pair ($G^2_{\text{dd}}$) |
|---|---:|---:|---:|---:|---:|---|
| SBS2 vs SBS5 (WGS) | 98,283 | 96,459 | 1.074 | 11 | 6/6 (*r* = 0.92) | (−4, +2) (275.8) |
| SBS13 vs SBS5 (WGS) | 98,453 | 96,459 | 1.100 | 7 | 5/7 (*r* = 0.82) | (−4, +2) (250.5) |
| SBS2 vs SBS13 (WGS) | 98,283 | 98,453 | 1.110 | 16 | 8/9 (*r* = 0.89) | (+2, +3) (838.5) |
| SBS7a vs SBS5 (WGS) | 94,180 | 96,459 | 1.174 | 15 | 13/15 (*r* = 0.83) | (−3, −2) (424.3) |
| SBS17b vs SBS3_T (WGS) | 99,280 | 98,745 | 1.533 | 58 | 35/37 (*r* = 0.91) | (−3, −2) (788.5) |
| SBS17a vs SBS3_T (WGS) | 50,078 | 98,745 | 1.274 | 34 | 22/29 (*r* = 0.84) | (−3, −2) (676.3) |
| SBS28 vs SBS3_T (WGS) | 13,811 | 98,745 | 1.133 | 9 | — | (−3, −2) (119.3) |
| SBS18 vs SBS5 (WGS) | 62,718 | 96,459 | 1.145 | 4 | 2/3 (*r* = 0.76) | (+2, +3) (177.2) |
| SBS4 vs SBS5 (WGS) | 94,681 | 96,459 | 1.128 | 4 | — | (−3, −2) (176.6) |
| SBS22 vs SBS3_T (WGS) | 61,648 | 98,745 | 1.032 | 5 | 5/5 (*r* = 0.50) | (+2, +3) (312.0) |
| MMR/MSI vs SBS3_T (WGS) | 64,437 | 98,745 | 1.470 | 48 | 12/13 (*r* = 0.68) | (+2, +4) (247.8) |
| POLE SBS10a vs SBS5 (WES) | 15,386 | 77,722 | 1.293 | 5 | — | (+5, +6) (66.8) |
| SBS1 vs SBS5 (WGS neg. ctrl) | 58,720 | 96,459 | 0.986 | 0 | 0/0 | None |
| SBS1 vs SBS5 (WES neg. ctrl) | 22,766 | 77,722 | 1.048 | 1 | — | (−8, +11) (33.7, *p*_adj = 0.033) |

---

## Supplementary Table 3 | Germline residual audit summary on held-out chromosomes 22, 20, and 18

| Chromosome | Class | Model | $n_{\text{test}}$ | $W_{\text{tot}}$ | AUROC | Order-1 (/20) | Order-2 (/190) |
|---|---|---|---:|---:|---:|---:|---:|
| chr22 (masked) | C>T CpG | Baymer 9-mer | 44,077 | 5,168 | 0.561 | 5 | 4 |
| chr22 (masked) | C>T CpG | Roulette v5.2 | 44,077 | 4,877 | 0.621 | 0 | 0 |
| chr22 (masked) | A>C | Baymer 9-mer | 49,310 | 9,395 | 0.608 | 1 | 0 |
| chr22 (unmasked) | A>C | Baymer 9-mer | 49,758 | 9,464 | — | 1 | 0 |
| chr20 (unmasked) | A>C | Baymer 9-mer | 85,468 | 15,903 | 0.611 | 3 | 0 |
| chr18 (unmasked) | A>C (all distal) | Baymer 9-mer | 142,004 | 25,999 | 0.605 | 16 | 12 |
| chr18 (unmasked) | A>C (GC < 36%) | Baymer 9-mer | 59,967 | 10,978 | — | 11 | 8 |
| chr18 (unmasked) | A>C (GC ≥ 41%) | Baymer 9-mer | 36,900 | 6,765 | — | 1 | 0 |

---

## Supplementary Table 4 | Splicing model audits across 5-chromosome hard decoys and Wong et al. *BRCA2* exon 17

| Benchmark | Model | $n_{\text{test}}$ | $W_{\text{tot}}$ | AUROC / $R^2$ | Order-1 hits | Order-2 hits | Planted OR = 3.32× |
|---|---|---:|---:|---:|---:|---:|---:|
| 5'SS hard decoys (chr3/5/7/9) | MaxEntScan | 11,240 | 2,458 | 0.648 | 34/37 | 116/666 | — |
| 5'SS hard decoys (chr3/5/7/9) | SpliceAI-10k | 11,240 | 266 | 0.996 | 0/37 | 0/666 | 19/20 (95%) |
| 3'SS hard decoys (chr3/5/7/9) | MaxEntScan | 12,899 | 2,965 | 0.637 | 30/38 | 24/703 | — |
| 3'SS hard decoys (chr3/5/7/9) | SpliceAI-10k | 12,899 | 213 | 0.998 | 1/38 | 0/703 | 12/20 (60%) |
| *BRCA2* GT donors | MaxEntScan + link | 3,054 | — | $R^2$ = 0.664 | 4/7 | 3/21 | — |
| *BRCA2* GT donors | SpliceAI-10k + link | 3,054 | — | $R^2$ = 0.774 | 6/7 | 7/21 | — |
| *BRCA2* GT donors | GE Pairwise | 3,054 | — | $R^2$ = 0.802 | — | — | — |
| *BRCA2* GC donors | MaxEntScan / SpliceAI / GE-2 | 3,024 | — | 0.00 / 0.06 / 0.22 | — | — | — |
