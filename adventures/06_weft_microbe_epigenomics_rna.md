# Adventure 06 — `WEFT-Microbe`: Microbiome Epigenomics, Basecaller Auditing, Non-CRISPR Phage Defense Evasion & Bacterial RNA Structure

> **Overall Moonshot Score: 8.0 / 10 (Strongest Sovereign Peer-Reviewed Lead for Oliver — Home-Turf Microbiome Domain!)**  
> **Origin:** Comsequent's #1 winning real-data regime (`docs/DEV_INSIGHTS.md` §0: bacterial methylation) + Oliver's home-turf research domain (`docs/comms_strategy.md` line 95).  
> **Standing Constraint Respected:** **ZERO CRISPR-Cas analyses** (strictly non-CRISPR microbial/phage systems: RM Types I–IV, BREX, DISARM, CBASS, Thoeris, pAgo, `cos`/`pac`/`attB`, `Term-seq`/`Rend-seq`).

---

## 1. The Honest Competitive Landscape (2024–2026)

### A. Where Existing Tools Already Crush Us (DO NOT COMPETE HERE)
- **Vanilla Type II/III/I de novo consensus methylation calling in ONT/PacBio:** **`Nanomotif`** (Heidelbach & Albertsen 2024/2025; processes 490 MAG bins in minutes), **`MicrobeMod`** (v1.5+ down to 10× R10.4.1), **`modkit motif search`**, **`MultiMotifMaker`**. Do **not** compete on `GATC`/`CCWGG` F1 — sit *downstream* of `modkit`/`Nanomotif`.
- **Unanchored bacterial TF PWM discovery:** `STREME`/`MEME` (already proven a losing regime in `DEV_INSIGHTS.md` §0 & §8.1).
- **Single-sequence MFE terminator scoring:** `RNAfold`/`Infernal`/`BacTermFinder` — **audit them** with `weft continuous`, don't replace them.

### B. The #1 Hostile-Reviewer Trap — Turned into a Superpower!
> **Basecaller & Kinetics Sequence-Context Confound:** Both ONT Dorado (5–9-mer pore windows) and PacBio SMRT kinetics (IPD) carry strong ±4–5 bp flanking measurement bias. Naive `weft continuous` on raw `%mod` around `GATC` will be dismissed as basecaller artifact.

**Three ways ONLY WEFT defeats this trap:**
1. **Exact Stratified `dd` (`Native vs. WGA` & `Condition A vs. B` on the same genome):** Cancels static pore/polymerase k-mer bias identically inside $S \times 2 \times 2 \times 4^k$ IPF.
2. **Cross-Platform Biophysical Orthogonality (ONT R10.4.1 $\cap$ PacBio HiFi):** Pore ionic current and polymerase kinetics have orthogonal sequence artifacts; any flanking order-1/2/3 modifier replicating in sign across both platforms on the same strain is provably biological.
3. **Flip the Trap into Infrastructure (`weft-microbe audit-caller`):** Running `weft continuous` on WGA (0% mod) and *in vitro* M.SssI/M.EcoGII (100% mod) controls produces the **first FWER-calibrated higher-order error-interaction audit of Dorado/`modkit` and PacBio basecallers**!

### C. Four Things NO Existing Microbial Tool Can Do
1. **Continuous Flanking Epistasis & Non-Greedy Bipartite/Multi-MTase Deconvolution:** Lock a core (`--matched-offsets`) and test continuous read-depth-weighted `%mod` (stratified by `CDS_frame × GC × replichore`) to discover higher-order flanking modulators of partial/distributive methylation (Dam, Dcm, CcrM, inverting `hsdS`), cross-gap Type I `TRD1 ↔ TRD2` couplings across `N_4..N_9`, and negative log-OR mutual exclusivity deconvolving overlapping MTases in metagenomic bins.
2. **Exact Stratified `dd` for Non-CRISPR Phage–Host Defense Evasion (`IMG/VR` × `GTDB` × `DefenseFinder`):** Contrasts `(Phage vs. Cognate Host) × (Defense+ vs. Defense- Host)` stratified by taxon, GC, and CDS frame — isolating selective depletion of **Type I bipartite pairs, BREX, DISARM, and flanking cleavage contexts** invisible to 1D Markov $O/E$ ratios.
3. **Zero-Marginal Bacterial RNA Hairpins & `RNAfold` Residual Auditing (`Rend-seq`/`Term-seq`):** Anchored at exact 3'-OH termination sites, Rho-independent terminator stems light up as crisp Watson–Crick anti-diagonals ($i + j = c$) invisible to `STREME`, plus causal **`WT vs. ΔnusA` / `Δrho` `dd`**, cross-phylum (*E. coli* vs. *B. subtilis* vs. *Bacteroides*) `dd`, and `RNAfold`/`BacTermFinder` residual audits on quantitative termination efficiency (`TE`).
4. **Anchored Translation Initiation & SD-Less *Bacteroides* `dd`:** Start-codon-anchored cross-phylum `dd` contrasting canonical Shine–Dalgarno (*E. coli*/*B. subtilis*) against SD-independent gut anaerobes (*Bacteroides*), plus auditing `OSTIR`/RBS calculators.

---

## 2. Use WEFT As-Is vs. Specialized Engine (`WEFT-Microbe`)

### A. Works Out-of-the-Box Today (`weft v1.0.0`)
A 5 Mb bacterial genome (~20k–40k `GATC` sites, ~2k–5k `Term-seq` 3'-ends) runs in **milliseconds** on `weft v1.0.0` (`L <= 64` fits Type I bipartite motifs + ±20 bp flanks, phage `cos`/`pac`/`attB` junctions, TSS/RBS windows, and `Native vs. WGA` / `WT vs. ΔnusA` `dd`).

### B. Five Strictly Justified Extensions (`WEFT-Microbe`)
1. **`L <= 128` bp Packing (`[u64; 4]`) + Banded Order-3 (`--max-span 40`):** Needed for Rho-independent terminators + upstream A-tracts (`-55..+5`) and riboswitches (`70–110 nt`).
2. **Duplex Palindrome Collapse (`--rc-sym`) & Paired Hemimethylation Mode (`y_+ - y_-`):** Prevents duplicating `+` and `-` strands of palindromic `GATC`/`CCWGG` (which violates permutation independence!), doubles power, and isolates strand-specific replication-fork hemimethylation.
3. **Small-$N$ Tarone Guard (Orders 1–2) & Spatial-Block / Circular-Genome Permutations (`--block-col`):** Prevents HASTUR §8.1 small-$N$ blowups on rare Type I motifs / phages ($N = 25\text{–}150$) and kills `< 5 kb` circular-chromosome autocorrelation (*oriC–ter*, operons, prophages).
4. **Mandatory Bacterial CDS-Frame Stratifier (`extract-modkit`, `extract-3end`, `extract-phage-host`):** 85–90% of bacterial genomes are coding (intense 3-bp periodicity); auto-stratifies every site by `(CDS_frame ∈ {0,1,2,intergenic} × local_GC_bin × replichore)` + computes `DEV_INSIGHTS.md` §3.4 signal/drift pre-checks.
5. **Structural Graph Post-Processor (`cluster`):** Decomposes significant order-2 matrices into **bipartite Type I cliques (`TRD1–N_g–TRD2`)** and **Watson–Crick RNA stem anti-diagonals**.

---

## 3. Concrete Public Validation Datasets (Verified Accessions)

1. **`Nanomotif` Metagenome & Mock Benchmark (Heidelbach et al. 2024/2025):** ENA **`PRJEB74343`**; assemblies/bins/calls on **Zenodo `10.5281/zenodo.10964193`** (ZymoBIOMICS mocks + fecal/sludge ONT R10.4.1 metagenomes).
2. **`MicrobeMod` Prokaryotic Isolate Benchmark (Cultivarium 2024/2025):** NCBI **`PRJNA1037563`** + public AWS S3 POD5/FASTQ isolates.
3. **Native vs. WGA Unmethylated Controls (Tourancheau & Fang, *Nat Methods* 2021, `nanodisco`):** REBASE-verified isolates + ZymoBIOMICS with matched PCR/WGA controls (critical Gate-1 basecaller-artifact filter!).
4. **Paired ONT R10.4.1 + PacBio HiFi ZymoBIOMICS D6300/D6322 (8 strains) + REBASE** (spanning 25% GC *Mycoplasma*/*Clostridium* to 72% GC *Streptomyces*).
5. **`Rend-seq` Cross-Species Atlas (Lalanne et al., *Cell* 2018):** **GEO `GSE95211`** (*E. coli* & *B. subtilis* 1-nt 5'/3' ends + quantitative `TE`).
6. **`Term-seq` Perturbation & Gut Commensal Atlases:** Storz lab *E. coli* (**`GSE147611`**), Dar et al. (*Science* 2016) riboswitches, Babitzke lab *B. subtilis* **`WT vs. ΔnusA vs. Δrho`**, and *Bacteroides thetaiotaomicron* 3'-end / `BacTermFinder` atlases.
7. **Non-CRISPR Phage–Host Defense Evasion:** **IMG/VR v4** × **GTDB** × **DefenseFinder** (RM Types I–IV, BREX, DISARM, CBASS, Thoeris, pAgo — strictly excluding CRISPR-Cas) × **REBASE**.

---

## 4. Go-Mega-Nuts Deliverables & The "Domain-Ownership" Advantage

1. **Pillar 1 — Pan-Microbial Epigenomic Grammar & Basecaller Audit:**
   - Cross-platform-replicated (ONT $\cap$ PacBio, WGA-controlled) **Flanking Epistasis Atlas of Bacterial Methyltransferases**;
   - Drop-in **`weft-microbe audit-caller`** exposing Dorado/`modkit` & PacBio k-mer interaction biases on WGA/control DNA;
   - **Non-CRISPR Phage Epigenetic Evasion `dd` Atlas** (`IMG/VR` × `DefenseFinder`).
2. **Pillar 2 — Zero-Marginal Bacterial RNA Grammar & `RNAfold` Residual Audit:**
   - Cross-phylum & `ΔnusA`/`Δrho` perturbation terminator/RBS contact-map atlas (*E. coli*, *B. subtilis*, *Bacteroides*);
   - Calibrated `RNAfold` & `BacTermFinder` residual audit on continuous `Rend-seq` `TE`.
3. **Unique Strategic Advantage:** Unlike human oncology or splicing (`docs/comms_strategy.md`), **Oliver natively owns microbiome biology, metagenomic binning pitfalls, gut anaerobe physiology, and phage–host ecology** — enabling a sovereign, credibly led peer-reviewed *Nature Methods* / *Genome Biology* / *Genome Research* / *NAR* publication!

---

## 5. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0 (Anti-HASTUR Real Bacterial Null Panel):** Non-overlapping tiled windows across ***Streptomyces* (72% GC), *E. coli* (51% GC), *B. thetaiotaomicron* (43% GC), and *C. difficile*/*Mycoplasma* (25–29% GC)** at every $N \in \{25, 50, 100, 500, 2000, 20000\}$ with CDS-vs-intergenic imbalance + 5-kb clustering. Unstratified/Wald $z$ MUST fail (FWER $> 0.50$); `WEFT-Microbe` MUST achieve **FWER $\le 0.05$ across all GC extremes and all $N \ge 25$**.
- **Days 1–2 (Four Real-Data Smoke Gates on Unmodified `weft v1.0.0`):**
  1. **Gate 1 (MTase Biology vs. Basecaller Artifact):** Paired ONT $\cap$ PacBio ZymoBIOMICS + Tourancheau Native-vs-WGA `dd`. **Pass:** $\ge 3$ flanking loci replicate across ONT $\cap$ PacBio ($r > 0.5$) & survive WGA `dd`. **Pivot/Kill:** If $>90\%$ vanishes in WGA `dd`, KILL biological MTase-flank claims and **pivot Pillar 1A strictly into `weft-microbe audit-caller`!**
  2. **Gate 2 (Partial/Bipartite Value Over `Nanomotif`/`MicrobeMod`):** 10 dev MAG bins (`PRJEB74343`) downsampled to `10×–20×` / partial `30–60%` mod. If `Nanomotif` already hits $>95\%$ F1 and WEFT adds $<5\%$, KILL all de novo motif-calling claims and position strictly downstream.
  3. **Gate 3 (`Rend-seq`/`Term-seq` Hairpins + `ΔnusA` `dd` + `RNAfold` Audit):** Recover $\ge 10$ calibrated WC stem pairs where `STREME` finds 0; clean `WT vs ΔnusA` `dd` (0 hits on WT-vs-WT null); `RNAfold` residual hits add $\ge 3\%$ held-out $R^2$ (else drop `RNAfold` audit sub-claim).
  4. **Gate 4 (Non-CRISPR Phage Evasion `dd`):** Cognate depletion on `Defense+` hosts vs. 0 hits on `Defense-` hosts (signal/drift $> 1.0$; else KILL Pillar 1C).
- **Days 3–5:** Build `L <= 128`, `--rc-sym`, `--block-col` *only* for passing pillars; freeze and run **once** on held-out strains/bins/genomic blocks.

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Feasibility** | **8.5 / 10** | Millisecond Rust runtime on bacterial genomes; all datasets (`PRJEB74343`, `PRJNA1037563`, `GSE95211`, Tourancheau WGA, IMG/VR) are public today. |
| **Novelty** | **7.5 / 10** | De novo motif finding is crowded (`Nanomotif`/`MicrobeMod`), so novelty comes strictly from continuous flanking epistasis, exact `dd`, Dorado/`RNAfold` residual auditing, and non-CRISPR phage evasion. |
| **Impact & Publishability** | **8.0 / 10** | Boosted sharply by Oliver's **sovereign microbiome domain ownership** (direct path to peer-reviewed *Nature Methods*/*Genome Biology*/*NAR*). |
| **Rigor Risk** *(higher = safer)* | **6.5 / 10** | Four traps (Dorado/IPD bias, 85–90% CDS 3-bp codon frame, circular spatial autocorrelation, small-$N$) — all directly neutralized on Days 0–2. |
| **OVERALL SCORE** | **8.0 / 10** | **STRONG GO — Dedicated Spin-Off Repo (`weft-microbe`) if $\ge 2/4$ Day 1–2 Gates Pass.** |
