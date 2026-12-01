# Adventure 07 — `WEFT-RNA`: Model-Free Non-Homologous RNA Structure Discovery, Epitranscriptomics, Assay Forensics & Small-Molecule Splicing Modifiers

> **Overall Moonshot Score: 7.8 / 10 (Strong Conditional Go — Strictly Gated on 48h Smoke Panel K1–K3 Using Unmodified `weft v1.0.0`)**  
> **Origin:** Extending WEFT v1.0's zero-marginal APOBEC hairpin discovery (`(-4,+2)`) & splicing tracks to endogenous RNA modifications, endonucleases, and splicing therapeutics (`docs/THEORY_AND_PLAN.md` §2.1).  
> **Standing Constraint Respected:** Zero CRISPR/Cas13 real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 0. Mechanistic Domain Boundary (The #1 RNA Achilles' Heel)

- **What WEFT exploits:** Anchored $4^k$ ($k=1,2,3$) IPF + Amari KL recovers **zero-marginal RNA stems (`WC + G·U > 0`)**, **structural exclusion (`WC + G·U < 0`)**, and **non-canonical / drug / RBP epistasis** with exact Westfall–Young FWER and zero Turner folding priors.
- **What WEFT discards:** **Variable-register / variable-loop-length pairing.** When a pairing partner sits at a variable distance $d \in [10, 500]\text{ nt}$ (e.g., ADAR1 in inverted *Alu* duplexes, or long-range stems occluding `DRACH`), covariation smears by $\sim 1/d$.

| RNA Biophysical Regime | Register Geometry | Predicted WEFT Outcome |
|---|---|---|
| **Fixed-register catalytic hairpins** (TRUB1 $\Psi$, NSUN6 $\text{m}^5\text{C}$, Regnase-1/Roquin, Drosha pri-miRNA @ $L \ge 128$) | Rigid stem-loop anchor (0–1 nt jitter) | **STRONG WIN** |
| **Small-molecule RNA bulge/helix switches** (risdiplam vs. branaplam 5'ss MPSA & cryptic exons) | Fixed 5'ss coordinate ($A_{-1}$ bulge + U1 register) | **STRONG WIN** (`dd` separates dual binding modes cleanly!) |
| **Epitranscriptomic Assay & DRS Basecaller Audits** (eTAM-seq v1 vs GLORI; Dorado RNA004 vs IVT/GLORI) | Fixed steric / 5–9-mer nanopore current window | **STRONG WIN** (high-impact practical niche) |
| **RNA Structure Neural/MFE Residual Audits** (`RNAfold`, `RibonanzaNet`, `RiNALMo` vs DMS/2A3) | Fixed local motifs (non-canonical loops, G4, tandem G·A, RBP footprints) | **WIN** |
| **Local Structural Exclusion** (METTL3/GLORI $\text{m}^6\text{A}$ at `DRACH`, RNase L) | Variable-register blocking stems | **HIGH-VALUE TEST** (if local $\to$ negative `WC+GU`; if long-range $\to$ null) |
| **Long-Range Inverted-Repeat dsRNA** (ADAR1 in *Alu* duplexes) | Partner 50–2,000 nt away, variable register | **PREDICTED LOSS** (never fake wins via *Alu* paralogy!) |

---

## 1. The Honest Competitive Landscape (2024–2026)

| Tool Class (2024–2026 SOTA) | Representative Tools | Where They Eat Our Lunch | WEFT-RNA's True White Space |
|---|---|---|---|
| **Single-sequence thermodynamic folding** | `RNAfold`, `LinearFold`, `LinearPartition` | Predicts MFE / pairing probability $p_{ij}$ for any single RNA at arbitrary loop lengths ($>10\text{ kb}$). | Predicts what *can* fold in vitro, **not** what an enzyme, drug, or process *selects or excludes in vivo*; misses non-canonical / drug / RBP epistasis; no FWER `dd`. |
| **Evolutionary covariation (MSA-based)** | `R-scape` 2.0, `Infernal`, `RNAhub` (*NAR* 2025), **`CaCoFold-R3D`** (Karan & Rivas, *Nat Methods* 2025) | Gold standard for conserved ncRNA secondary + 3D motifs when homologous MSAs exist. | **FUNDAMENTAL ORTHOGONALITY:** `R-scape` / `CaCoFold-R3D` strictly require an **MSA of homologous RNAs**—they **cannot even take** 1,000 *non-homologous* human mRNA modification, cleavage, or drug-activated splice sites! WEFT discovers **de novo structural covariation across non-homologous sites in a single genome**, with zero phylogeny. |
| **DRS basecallers & mod callers** | ONT `Dorado` RNA004 ($\text{m}^6\text{A}/\Psi/\text{m}^5\text{C}/\text{I}$), `modkit`, `m6Anet` | Per-site modification calling & stoichiometry. WEFT is not a site caller. | 2024–25 benchmarks report **~40% FDR for $\text{m}^6\text{A}$ and up to 95% FDR for $\Psi$** in native Dorado RNA004 due to 5–9-mer context leakage; eTAM-seq v1 suffers steric dsRNA bias. `weft factorial dd` exposes exact basecaller/assay artifacts against IVT/GLORI. |
| **RNA foundation & probing nets** | `RibonanzaNet`, **`RiNALMo`** (650M, *Nat Methods* 2025), `SpliceAI`, `Pangolin` | Crushes WEFT on per-site predictive $R^2$/AUROC. | Black boxes with zero FWER interaction coordinates; prime `weft continuous` **residual-audit targets**! |

---

## 2. Use WEFT As-Is vs. Specialized Engine (`WEFT-RNA`)

### A. Runs As-Is on `weft v1.0.0` (`L <= 64 bp`)
Immediately executes the entire 48-hour smoke panel: TRUB1 $\Psi$ (`±20 bp`), NSUN6 `CUCCA` $\text{m}^5\text{C}$ (`±20 bp`), Regnase-1/Roquin (`±20 bp`), GLORI vs. eTAM-seq v1 `DRACH` (`±30 bp`), Dorado RNA004 vs. IVT/GLORI, and Ishigami/Kinney 2024 risdiplam vs. branaplam MPSA (`±20 bp`).

### B. Four Specialized `WEFT-RNA` Upgrades (Build ONLY After Day-2 Smoke Clears!)
1. **Wider Anchored Windows (`L <= 128` / `256 bp`, `[u64; 2..4]`):** Required for human pri-miRNA Drosha cleavage (5p cut to paired 3p arm sits at `+35..+65 nt`!) and long 3'UTR hairpins, paired with **stem-adjacent banded Order-3** `(i, j, i±1)` around significant order-2 rungs.
2. **Signed Orthogonal RNA Structural Projection Inside the 9-df IPF Table:**
   Decompose zero-marginal $\tilde\theta_{ab}^{(i,j)}$ inside the permutation loop into:
   - **Signed `WC` (4-cell) & `WC + GU` (6-cell):** `+` = stem targeting, `−` = **structural exclusion**.
   - **Strand-Specific RNA Smoking Gun (`GU - AC` asymmetry):** On genuine ssRNA helices, `G·U`/`U·G` are stable ($\tilde\theta > 0$) while their DNA complements `A·C`/`C·A` are mismatches ($\tilde\theta < 0$); on DNA palindromes or paralogy artifacts they behave symmetrically. A **1-df proof of authentic strand-specific RNA folding**!
   - **Orthogonal `Non-WC/GU` Residual:** Isolates sheared `G·A`, Hoogsteen, U-turns, and small-molecule/RBP cis-epistasis.
3. **Permutation-Calibrated Anti-Diagonal Stem-Ladder Scan (`--stem-scan`):**
   Pools signed `WC+GU` along anti-diagonal runs $(i,j), (i-1,j+1), \dots, (i-m+1,j+m-1)$ (optionally allowing a 1-nt bulge) **inside** the stratified Westfall–Young max-$T$ loop — unlike `R-scape`'s analytic Fisher/Lancaster combination which breaks under mRNA dinucleotide/codon autocorrelation — boosting power $\sim 3\text{–}10\times$ at small $N = 150\text{–}500$.
4. **Mandatory RNA Confounder & Paralogy Guardrails:**
   - **`mmseqs2` / `cd-hit` 80%-identity clustering** over the full window (max 1 representative per paralog/repeat cluster — kills *Alu*/histone/ZNF/pseudogene homology!).
   - **Default Stratification:** `{5'UTR, CDS_f0, CDS_f1, CDS_f2, 3'UTR, intron} × GC_bin × exon_junction_distance_bin` (kills CDS 3-bp periodicity & EJC exclusion bias!).

---

## 3. Concrete Public Validation Datasets (Verified Papers)

- **Positive-Control Hairpin Oracles:**
  1. **Drosha pri-miRNA (`L=128`):** Kim et al. (*Mol Cell* 2021, 1,881 in vitro pri-miRNAs + cleavage efficiency; *Mol Cell* 2017 fCLIP-seq).
  2. **TRUB1 vs. PUS7 $\Psi$ (`L<=64`):** **BID-seq** (Dai et al., *Nat Biotech* 2023) & **PRAISE** (Zhang et al., *Nat Chem Biol* 2023) + TRUB1-KO/PUS7-KO (TRUB1's rigid 5-bp stem / 7-nt T-loop is the cleanest endogenous RNA analog to APOBEC3A!).
  3. **NSUN6 vs. NSUN2 $\text{m}^5\text{C}$ (`L<=64`):** **UBS-seq** (Dai et al., *Nat Biotech* 2024) + NSUN2-KO/NSUN6-KO.
- **Epitranscriptomic Exclusion & Assay-Artifact Forensics:**
  4. **$\text{m}^6\text{A}$ (`GLORI` vs `eTAM-seq v1` vs `v2`):** Liu et al. (*Nat Biotech* 2023), Xiao et al. (*Nat Biotech* 2023 & 2025 v2), METTL3-KO/STM2457 — tests both biological structural exclusion (`WC+GU < 0` in GLORI) AND steric dsRNA artifacts (`WC+GU > 0` exclusively in eTAM-seq v1 via `dd`!).
  5. **Nanopore DRS Basecaller Audit:** Public 2024–25 ONT **Dorado RNA004** native HEK293T + **IVT modification-free** transcriptome paired with GLORI/BID-seq ground truth.
  6. **ADAR1 vs. ADAR2 (`REDIportal v3.0`, *NAR* 2024/25):** Strictly stratify `NONREP` separately from `ALU`; never pool unclustered *Alu* repeats!
- **Small-Molecule Splicing Drugs & Endonucleases:**
  7. **Risdiplam vs. Branaplam MPSA (FLAGSHIP BENCHMARK):** **Ishigami, Kinney & Krainer (*Nat Commun* Feb 2024)** — zero genomic repeat/codon confounders; `weft factorial dd` separates branaplam's dual binding modes from risdiplam's single $A_{-1}$ bulge-repair mode!
  8. **Regnase-1 vs. Roquin** (Mino et al., *Cell* 2015) & **RNase L** cleavage degradome (`UpA`/`UpU`).
- **RNA Structure Model Auditing:** **Ribonanza** (>2M DMS & 2A3 SHAPE profiles) + in vivo human DMS-MaPseq / icSHAPE auditing **`RNAfold`**, **`RibonanzaNet`**, and **`RiNALMo`**.

---

## 4. Go-Mega-Nuts Deliverables

***`WEFT-RNA` & The Structural Epitranscriptome Atlas***:
1. First calibrated single-genome **non-homologous** RNA stem-discovery framework (orthogonal to `R-scape`/`CaCoFold-R3D`) with the 1-df `GU-vs-AC` strandedness proof;
2. **Signed Structural Polarity Map** putting stem-targeting enzymes (`WC+GU > 0`) and single-strand-requiring enzymes (`WC+GU < 0`) on one scale;
3. **Epitranscriptomic Assay & Dorado RNA004 Forensic `dd` Suite**;
4. **Small-Molecule RNA Epistasis Fingerprinting** (risdiplam vs. branaplam);
5. **Calibrated Residual Audits** of `RNAfold`, `RibonanzaNet`, and `RiNALMo` on Ribonanza + in vivo DMS-MaPseq.

---

## 5. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0:** Lock even/odd chromosome & 80%-identity `mmseqs2` cluster splits; build **real-transcriptome exchangeable null panel** (CDS-frame-stratified `DRACH`, `U`, `C`, `A`, `GT` across $N \in \{100, 300, 1000, 5000\}$); benchmark trivial baseline (`RNAfold` `p_unpaired` + 5-mer PWM).
- **Days 1–2 (48-Hour Smoke Panel on Unmodified `weft v1.0.0`):** (1) TRUB1 $\Psi$, (2) NSUN6 $\text{m}^5\text{C}$, (3) GLORI vs. eTAM-seq v1 `DRACH`, (4) Ishigami/Kinney risdiplam vs. branaplam MPSA, plus tiny Python prototype of `L=128` on Kim 2021 Drosha & `NONREP` ADAR.
- **Days 3–5:** Build `L <= 256` + signed `WC+GU`/`GU-vs-AC` + `--stem-scan` ONLY if K1–K3 pass; run `RibonanzaNet`/`RNAfold` & Dorado audits; freeze and run **once** on untouched odd chroms & held-out MPSA variants.

### Hard Kill Criteria (Non-Negotiable)
1. **K1 (Real-Transcriptome Null Failure):** FWER $> 0.05$ on homology-deduplicated, CDS-frame-stratified human mRNA nulls at any $N \in [100, 5000]$ $\implies$ **HALT**.
2. **K2 (Oracle Failure):** Failure to recover `WC+GU` stems at FWER $< 0.01$ on TRUB1 $\Psi$, NSUN6 $\text{m}^5\text{C}$, or Drosha pri-miRNA ($L=128$) $\implies$ **KILL de novo structure claim**.
3. **K3 ("Just Run `RNAfold`" Triviality Gate):** If conditioning on `RNAfold` scalar `p_unpaired` + 5-mer PWM leaves **zero** WEFT-specific discoveries (no eTAM-seq/Dorado artifact separation, no risdiplam-vs-branaplam `dd`, no `GU-vs-AC`/non-canonical contacts, no `RibonanzaNet` DMS residuals) $\implies$ **ABORT standalone repo**.
4. **K4 (Variable-Register Anti-Hacking Guard):** If `NONREP` ADAR or GLORI $\text{m}^6\text{A}$ exclusion is null, report honestly as the variable-register boundary—never pool *Alu* repeats!

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Feasibility** | **8.0 / 10** | Clean public datasets fitting comfortably on local WSL2 + RTX 4070; strong reuse of `weft v1.0`. |
| **Novelty** | **8.5 / 10** | Non-homologous single-genome covariation, `GU-vs-AC` strandedness proof, permutation-calibrated `--stem-scan`, eTAM-seq/Dorado forensics, and `RibonanzaNet`/`RiNALMo` auditing are genuinely unclaimed. |
| **Impact** | **7.5 / 10** *(bi-modal: **8.5–9.0** if assay forensics + drug `dd` + `RibonanzaNet` audit hit; **5.5** if only known hairpins)* | High upside, clean falsification in 48 hours. |
| **Rigor Risk** *(higher = safer)* | **6.0 / 10** | High transcriptome confounder hazard (CDS 3-bp, *Alu* paralogy, EJC zones, variable loop lengths) — fully controllable via Day-0 guardrails. |
| **OVERALL SCORE** | **7.8 / 10** | **STRONG CONDITIONAL GO — Dedicated Repo (`weft-rna`) Gated Strictly on 48h Smoke Panel (K1–K3).** |
