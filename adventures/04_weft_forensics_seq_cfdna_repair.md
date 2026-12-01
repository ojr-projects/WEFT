# Adventure 04 — `WEFT-Forensics`: Cross-Platform Sequencing-Error Forensics, Resolving the SBS5 Shared-Baseline Mystery, cfDNA Dual-Anchor Forensics & DNA Repair Branching

> **Overall Moonshot Score: 8.2 / 10 (Composite `WEFT-Forensics`)**  
> **Sub-Pillar Breakdown:** Seq-Error Forensics & `NanoSeq` Mystery (**8.9 / 10 — Lead Pillar**) · DNA Repair Branching `ΔUNG` (**7.8 / 10 — Separate Biology Paper**) · cfDNA Mechanistic/End-Repair Forensics (**7.0 / 10 — Strict Confounder Fence**)  
> **Standing Constraint Respected:** Zero CRISPR editing/cleavage/PAM analyses (isogenic repair-KO lines are used strictly for downstream endogenous somatic SNVs).

---

## 1. The Honest Competitive Landscape (2024–2026)

| Sub-Pillar | Incumbent SOTA (2024–2026) | Where Incumbents Eat Our Lunch (DO NOT COMPETE) | True Structural White Space Where WEFT Uniquely Wins |
|---|---|---|---|
| **A. Sequencing-Error & Caller Forensics *(Lead Pillar — 8.9/10)*** | `Picard`, `FastQC`, `Mutect2` (`F1R2/F2R1`), `hap.py`/`som.py`, `DeepVariant`, `DRAGEN`, `Dorado`; 2024–26 multi-platform GIAB papers (`NovaSeq X`, `Element AVITI`, `Ultima UG100`, `PacBio HiFi`, `ONT R10.4.1`) | End-to-end variant calling accuracy & basic 3-mer / homopolymer stratification. | 1. **Solves WEFT v1's open mystery (`docs/sense_audit.md` Finding #2):** WEFT v1 found 6 reproducible short-range interacting pairs ($G^2_{\max} = 69.7$) in clock-like `SBS5` (and `SBS1`) shared across *all* somatic signatures—origin unknown (universal DNA-shape biology vs. Illumina/caller artifact). Contrasting **`NanoSeq`** (`< 5\times 10^{-9}` duplex error) vs. standard WGS vs. **5-platform GIAB FPs** settles this definitively on Day 2!<br>2. **First Cross-Platform Order-2/3 Error-Interaction Atlas ($\pm 25\text{ bp}$)** across all 5 major chemistries.<br>3. **Calibrated Residual Auditing of `DeepVariant`/`Mutect2`/`DRAGEN` (`weft continuous --score-input`)** exposing higher-order sequence traps that violate calibrated GQ/VAF probabilities. |
| **B. cfDNA Fragmentomics & End-Repair *(Forensic Pillar — 7.0/10)*** | `DELFI`, `Fragle` (2024/25), Lo/Jiang 4-mer/6-mer end-motifs, MDS & F-profiles (*PNAS* 2023), DFT 6-mer spectra | **Raw clinical cancer-screening AUROC.** Claiming a "new liquid-biopsy classifier" on retrospective `FinaleDB` cohorts will be destroyed in review for pre-analytical batch confounding (EDTA vs. Streck tubes, spin speed, kit/end-repair). | 1. **Bilateral cut-site epistasis (`-25..+75 bp`, $k=1,2,3$):** Clinical end-motif tools inspect *only* `+1..+4/6` inside the read, discarding the cleaved upstream reference flank (`-20..-1`) and ~10.4 bp intra-nucleosomal phasing.<br>2. **Paired-end `5′↔3′` Dual-Anchor Coupling:** First exact $4^k$ test of **intra-molecular interactions between the 5' and 3' cuts** of the same cfDNA molecule.<br>3. **Within-sample length-stratified `dd` (`<150 bp` vs `160–175 bp`) + Klenow/T4 end-repair forensics**, cancelling blood-tube/kit batch bias. |
| **C. DNA Repair Pathway Branching *(Separate Biology Paper — 7.8/10)*** | `SigProfilerExtractor`, `MutationalPatterns`, `Signal`, `TensorSignatures`; `Kucab 2019`, `Zou 2021`, `Petljak 2022` | Clinical 96-channel signature decomposition. Also: single isogenic KO clones have modest $N$ ($500\text{–}15\text{k}$ SNVs), so blind genome-wide order-3 screens on single KOs will be underpowered. | 1. **Causal validation of WEFT v1's #1 novel biology (`sense_audit.md` Finding #1):** The hairpin-independent `SBS2 vs SBS13` `+2..+7` divergence in linear `TCA` DNA — directly testable via pre-registered targeted confirmation in **`Petljak 2022 ΔUNG`** and **`Zou 2021 ΔUNG`**!<br>2. **Two-stage High-$N$ Tumor Discovery → Isogenic KO Causal Confirmation** mapping $\pm 15\text{ bp}$ epistasis across BER, MMR, NER, HR, and TLS. |

---

## 2. Use WEFT As-Is vs. Specialized Engine (`WEFT-Forensics`)

### A. What Works Out-of-the-Box Today (`weft v1.0.0`)
- **`weft discrete`:** Single-end cfDNA cut-site scans ($\pm 25\text{ bp}$), GIAB FP vs. TP SNVs, `NanoSeq` vs. matched `hg38` controls, `Kucab`/`Zou`/`Petljak` KO SNVs.
- **`weft factorial`:** `Dnase1l3-/-` vs. WT cfDNA; cross-platform GIAB error `dd` (`Illumina` vs. `Element` vs. `Ultima` vs. `HiFi` vs. `ONT`); `Petljak ΔUNG` vs. WT; `MLH1/MSH2` vs. `PMS2` MMR `dd`.
- **`weft continuous --score-input`:** Auditing `DeepVariant`/`Mutect2`/`DRAGEN` calibrated GQ/posterior probabilities on GIAB `HG002`/`HG008`.

### B. Specialized `WEFT-Forensics` Extensions
1. **Paired-End Dual-Anchor Mode (`weft dual-anchor`):** Pack the 5' cut flank (`[-8,+8]`, 16 bp = 32 bits) into the upper 32 bits of `u64` and the inward-oriented 3' cut flank (`[-8,+8]`, 16 bp = 32 bits) of the **same cfDNA molecule** into the lower 32 bits; add `--cross-anchor-only` to test the $16 \times 16 = 256$ cross-end pairs stratified by `fragment_length × GC`.
2. **Native Rust BAM/CRAM Strand- & Mate-Asymmetric Extractor (`F1R2 vs F2R1` & `R1 vs R2` `dd`):** Automatic biology-vs-artifact separator! True biological mutations are R1/R2-symmetric, whereas **Element AVITI R2 short-fragment spikes, Illumina cycle-phasing, OxoG, and Klenow/T4 5'-vs-3' cfDNA end-repair fill-in artifacts** ignite huge orientation-asymmetric `dd`.
3. **Within-Sample Fragment-Length-Stratified `dd` (Batch-Cancelling cfDNA):** Contrast `short (90–145 bp)` vs. `mononucleosomal (160–175 bp)` *within each plasma library* so tube, extraction, and global end-repair biases cancel to first order.
4. **Wide `u128` Windows ($L \le 150\text{ bp}$):** Full 147-bp nucleosome core downstream of cfDNA ends.
5. **Homopolymer/STR-Boundary Anchor Mode:** Anchor at the 5' and 3' edges flanking a homopolymer tract (stratified by `tract_base × tract_length`) for Ultima UG100, ONT R10.4.1, and MMR KO indel forensics.
6. **Targeted Pre-Registered Mode (`--shape-subset`) + MDOR Power Pre-Check:** Tests pre-registered pairs (like PCAWG's 9 `SBS2 vs SBS13` `+2..+7` pairs in `ΔUNG`) without paying a 435-shape multiplicity penalty, paired with upfront Minimum Detectable Odds Ratio calculation.

---

## 3. Concrete Public Validation Datasets (100% Day-0 Open Access — No EGA Blockers!)

### A. Sequencing-Error Forensics & Shared-Baseline Resolution
- **NIST GIAB `HG002` (v4.2.1 & T2T/Q100-HG002, 5 Platforms Open Access):**
  - Illumina NovaSeq 6000/X (`ftp-trace.ncbi.nlm.nih.gov/giab/...`), ONT R10.4.1 Dorado v5.0.0 (`s3://ont-open-data/giab_2025.01/flowcells/HG002/`), PacBio HiFi (`s3://pacbio-hifi-human-wgs-reference/`), Element AVITI & Ultima UG100 (`s3://human-pangenomics/T2T/HG002/` & GIAB FTP).
- **NIST Cancer GIAB `HG008` (PDAC Tumor/Normal across 17 technologies, 2024–2025) & FDA SEQC2 `HCC1395` (`SRP162370`):** Somatic multi-platform ground truth!
- **`NanoSeq` Near-Zero-Error Duplex Somatic Reference (Abascal et al. 2021 *Nature*):** Openly published single-molecule duplex somatic calls (`< 5\times 10^{-9}` error, rich in SBS1/SBS5) in ***Nature* Supp Tables 4–5** & **Zenodo `4608828`** — directly settles WEFT v1's SBS5 shared-baseline mystery with zero EGA delay!

### B. cfDNA Nuclease & End-Repair Forensics
- **Murine `Dnase1l3-/-`, `Dnase1-/-`, `Dffb-/-` cfDNA WGS (Zhou, Jiang, Lo et al. 2023 *PNAS*):** **NCBI SRA `PRJNA842499`** (raw reads/BAMs open access — ultimate genetic nuclease oracle!).
- **`FinaleDB`** (`http://finaledb.research.cchmc.org`): Hundreds of open human cfDNA fragment BEDs across cancer types (`DELFI`) and multiple independent healthy centers (for cross-batch healthy-vs-healthy null gates).
- **dsDNA (Klenow/T4) vs. ssDNA-Ligation cfDNA Control:** Snyder et al. 2016 (*Cell*) — **GEO `GSE71378` / SRA `SRP061633`**.

### C. DNA Repair Pathway Branching
- **Petljak et al. 2022 (*Nature*) `APOBEC3A/B` + `ΔUNG` KO clones:** **NCBI SRA `PRJNA832427`** + open supplementary SNV call tables.
- **Zou et al. 2021 (*Nat Cancer*) 43 Isogenic Human iPSC Repair KOs:** Open processed calls via **Mendeley Data (`doi:10.17632/d58cv549v6.1`)** & `signal.mutationalsignatures.com`.
- **Kucab et al. 2019 (*Cell*) 79 Environmental Mutagens:** Open VCFs via **Mendeley Data (`doi:10.17632/m7r4msjb4c.2`)**.
- **High-$N$ Tumor Discovery:** PCAWG (`1,831` WGS) + non-PCAWG (`1,529` WGS) + Degasperi 2022 (*Science* / `Signal` Zenodo).

---

## 4. Repo Architecture Verdict: Split Cleanly into 1 Forensic Repo + 1 Biology Paper

1. **Dedicated Spin-Off Repo — `WEFT-Forensics` (Lead Pillar: Cross-Platform Seq-Error & Caller Forensics + `NanoSeq` Shared-Baseline Resolution; Secondary Module: Mechanistic & Pre-Analytical cfDNA Forensics):**
   - Both pillars operate on BAM/CRAM/BED read alignments, share the exact same new Rust engineering (`dual-anchor 5′↔3′`, `F1R2/F2R1` + `R1/R2` strand `dd`, `u128` windows, homopolymer-boundary anchoring), and share one razor-sharp thesis: *Exact Higher-Order Sequence Forensics of DNA Breakage, Enzymatic End-Repair, and Sequencing/Calling Errors.*
   - **Refuse** to claim retrospective `FinaleDB` cancer-screening AUROC wins; frame cfDNA squarely around nuclease cleavage geometry (`Dnase1l3`/`Dffb`), `5′↔3′` dual-anchor coupling, and Klenow/T4 pre-analytical QC!
2. **Separate Follow-Up Biology Study — `WEFT-Repair`:**
   - Pure VCF somatic-mutation biology (`Petljak ΔUNG`, `Zou 2021`, `Kucab 2019`, PCAWG/Hartwig) needing almost zero BAM-forensic code — cleanest as a focused biology follow-up once Day-2 `NanoSeq` certifies the somatic baseline and Day-2 `Petljak ΔUNG` tests `SBS2 vs SBS13` `+2..+7`.

---

## 5. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0:** Stage open-access data, hash-lock splits (`HG002` $\to$ `HG008`/`SEQC2`; `FinaleDB` leave-study-out), and compute upfront MDOR power tables for every repair KO.
- **Day 1 (Real-Data Null Gates):**
  - *cfDNA Cross-Batch Healthy Null:* Naive Healthy Cohort A vs. Healthy Cohort B **MUST FAIL** (proving power to catch batch/end-repair confounding), while within-cohort healthy splits & GIAB TP splits MUST hit **FWER $\le 0.05$, $\lambda \in [0.95, 1.05]$**, and GIAB TP `F1R2 vs F2R1` yields **0 false calls**.
- **Day 2 (Four Decisive Oracles on Unmodified `weft v1.0.0`):**
  1. **`NanoSeq` Shared-Baseline Verdict:** Resolves WEFT v1's 6 SBS5 pairs cleanly (present in `NanoSeq` = universal DNA-shape biology; absent in `NanoSeq` & present in GIAB FPs / `F1R2` = sequencing/caller artifact; absent in both = matching confounder).
  2. **5-Platform GIAB `HG002` FP vs. TP + `DeepVariant` GQ Residual Audit:** Recovers known AVITI R2/G4 & Ultima/ONT homopolymer artifacts and quantifies pure non-local order-2/3 signal.
  3. **`Dnase1l3-/-` vs. WT (`PRJNA842499`):** Recovers `5' CC` depletion at FWER $< 10^{-3}$ and measures exact % excess KL beyond 4-mers.
  4. **`Petljak ΔUNG` (`PRJNA832427`) Targeted Test:** Tests PCAWG's 9 `+2..+7` pairs with exact power CI.
- **Days 3–5:** Build specialized Rust forensic extensions *only for passing pillars*; confirm $\ge 75\%$ sign-concordant replication on untouched Cancer GIAB `HG008`, `SEQC2 HCC1395`, and unseen `FinaleDB` studies.

### Hard Kill Criteria
1. **cfDNA Beyond-4mer Kill:** If `Dnase1l3-/-` AND within-sample short-vs-long cancer cfDNA show $< 5\%$ excess Amari KL outside `[+1..+4]` (and zero replicating `5′↔3′` dual-anchor hits) $\implies$ **KILL biological cfDNA fragmentomics claims** and keep cfDNA strictly as pre-analytical end-repair QC.
2. **cfDNA Within-Sample Batch-Leakage Kill:** If cross-batch Healthy A vs. B still exceeds FWER $0.10$ under within-sample short-vs-long `dd` $\implies$ ban cross-kit pooling permanently.
3. **Seq-Forensics Non-Novelty Kill:** If multi-platform GIAB FP-vs-TP finds *only* trivial homopolymers / 3-mers with zero `DeepVariant`/`Mutect2` GQ-residual hits $\implies$ publish the `NanoSeq` verdict as a concise `WEFT v1.1` note instead of a standalone repo.
4. **Repair-KO Power Kill:** If Day-0 MDOR power on `Petljak ΔUNG`/`Zou 2021` is $< 50\%$ for PCAWG-scale effects $\implies$ restrict `WEFT-Repair` to High-$N$ tumors with KOs strictly as targeted confirmation.

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Pillar 1: cfDNA | Pillar 2: Seq-Error & `NanoSeq` | Pillar 3: DNA Repair | **Composite `WEFT-Forensics` (P2 Lead + P1 Forensic)** |
|---|---:|---:|---:|---:|
| **Feasibility** | 7.5 | **9.5** | 8.0 | **8.5 / 10** |
| **Novelty** | 7.5 | **8.5** | **8.5** | **8.0 / 10** |
| **Impact** | 8.5 | **8.5** | 8.0 | **8.5 / 10** |
| **Rigor Safety** *(higher = safer)* | 4.5 | **9.0** | 6.5 | **7.5 / 10** |
| **OVERALL SCORE** | **7.0 / 10** | **8.9 / 10** | **7.8 / 10** | **8.2 / 10 — STRONG GO** |
