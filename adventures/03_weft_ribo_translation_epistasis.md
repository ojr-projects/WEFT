# Adventure 03 — `WEFT-Ribo`: Multi-Compartment Ribosome Pausing, Collisions, Antibiotic `dd` & `Riboformer` Auditing

> **Overall Moonshot Score: 8.3 / 10 (Strong Conditional Go — Gated on 48h Real Ribo-seq Pilot)**  
> **Origin:** Explicitly noted in `docs/THEORY_AND_PLAN.md` §2.1 & §5.2 ("pause codon / Ribo-seq profiling") as an untested anchored regime.  
> **Standing Constraint Respected:** Zero CRISPR real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 1. The Honest Competitive Landscape (2024–2026)

First, clear two common misattributions: **`RiboNN`** (*Nat Biotechnol* 2024/2025) predicts *gene-level* Translation Efficiency (not codon pauses), and **`TranslationAI`** (2024) predicts TIS/TTS boundaries. Here is the real codon-resolution pausing landscape:

| Tool / Method | What It Computes | Where It Eats Our Lunch | Structural Limitation (**Our True White Space**) |
|---|---|---|---|
| **`RUST`** (O'Connor/Baranov 2016) | Order-1 KL relative entropy across $-40..+40$ codons | Fast marginal codon/AA/ligation-bias profiling | **Strictly Order-1**; no IPF removal of marginals, blind to zero-marginal $4^2$ RNA hairpins, no FWER max-$T$, no `dd`. |
| **`choros`** (Mok & Lareau 2023/2024) | NB GLM decoupling A/P/E codons from 5'/3' read-end nuclease/ligation bias | **SOTA single-sample nuclease/ligation scrubber — compose with it & audit it, don't replace it** | Strictly additive GLM; misses pairwise/triple epistasis and pairwise footprint-folding ligation artifacts. |
| **`iXnos`** (2018) & **`RiboMIMO`** (2021) | Local MLP ($\pm 15\text{ nt}$) & full-CDS Bi-GRU with Order-1 Codon Impact Score | Strong baseline density prediction | Truncated before $+15..+35\text{ nt}$ hairpins (`iXnos`); Order-1 marginal attribution (`RiboMIMO`); no FWER contact maps or `dd`. **Prime audit targets.** |
| **`Riboformer`** (Shao et al., *Nat Commun* 2024) | **2024 SOTA Transformer** for codon-resolution density + bias transfer + single-site ISM | **Biggest competitive threat** on raw density accuracy | Single-site ISM is **Order-1** (blind to zero-marginal compensatory base pairs; double-ISM has no FWER); no exact non-parametric `dd`; no residual completeness certificate. **Flagship audit target.** |
| **Inhibitory Dicodon Screens** (Gamble et al. 2016) | Exhaustive contiguous $61 \times 61$ P–A dicodon enrichment | **Beats 3,600-df omnibus IPF for sparse needles like yeast `CGA-CGA`** | Contiguous P–A only; blind to gapped exit-tunnel $\times$ PTC pairs, downstream hairpins, and orthogonal AA-vs-synonymous decomposition. |

### Why the Ribosome Is Arguably WEFT's Purest Physical Anchor (9.5/10 Mechanistic Fit)
A translating ribosome is a **60-nt multi-compartment physical machine locked to the exact A-site codon (`0`)**:
1. **Cross-Domain Multi-Site Coupling:** Simultaneously maps **Exit Tunnel** ($-12..-1$ codons) $\times$ **E/P/A-Site PTC/Decoding** ($-2..0$ codons) $\times$ **mRNA Entry-Channel Helicase** ($+12..+36\text{ nt}$ zero-marginal Watson–Crick + G–U hairpins/pseudoknots, *de novo without `RNAfold`*).
2. **Exact Read-Length-Stratified Perturbation `dd`:** In single-sample Ribo-seq, RNase I / ligation biases sit at $-15\text{ nt}$ and $+15\text{ nt}$—right on top of the tunnel and helicase! Contrasting `Drug vs. Vehicle` (chloramphenicol, linezolid, erythromycin), `KO vs. WT` ($\Delta efp$, eIF5A), or `21-nt vs. 28-nt` states cancels shared nuclease/ligation/transcript biases **identically**.
3. **Orthogonal Amari Separation of Nascent-Peptide Chemistry vs. Synonymous tRNA Epistasis:** Proves mathematically whether a stall is peptide-driven (e.g., `Pro-Pro`, Cam `-1 Ala/Ser/Thr`) or tRNA-driven (e.g., yeast `CGA-CGA`).

---

## 2. Use WEFT As-Is vs. Specialized Engine (`WEFT-Ribo`)

### A. What Runs As-Is on `weft v1.0.0`
- Window $[-27, +36]\text{ nt}$ relative to A-site base 0 ($L = 63 \le 64$) fits natively in `weft v1.0.0`!
- Immediately handles **downstream $+4..+36\text{ nt}$ zero-marginal RNA stem-loops**, **Mikl 2020 $-1$ PRF frameshifting MPRAs**, nucleotide-level `choros`/`iXnos`/`Riboformer` residual audits, and nucleotide-level antibiotic `dd`.

### B. The 10× Engine Upgrade — Mixed-Radix `WEFT-Ribo`
A single codon pair is 6 nucleotides (order-6 in $4^k$ space), and chemically equivalent residues (`Ala/Ser/Thr` or `Ser` `TCN`/`AGY`) share zero nucleotides. `WEFT-Ribo` solves this cleanly:
1. **Dual-Representation Mixed-Radix Packing:**
   - **Upstream ($-12..0$ codons):**
     - **Track U1 — 6-Class Physicochemical Alphabet (3 bits/codon):** `{P (rigid), G (flex), + (K/R), - (D/E), S (A/S/T/C/N/Q), H (V/I/L/M/F/Y/W/H)}`. Order-2 = $6^2 = \mathbf{36}$ cells (25 df); Order-3 = $6^3 = \mathbf{216}$ cells (125 df). Microsecond IPF directly pooling Cam `-1 Ala/Ser/Thr`, macrolide `R/K-X-R/K`, and `P/G` arrest!
     - **Track U2 — Exact 20-AA Alphabet (5 bits/codon):** Order-2 = $20^2 = 400$ cells (well-powered genome-wide at $N = 200\text{k–}2\text{M}$ covered codons with Tarone min-count masking + EB shrinkage; forbid $20^3$).
     - **Track U3 — Exact Amari Pythagorean Synonymous-vs-AA Split:**
       $$\operatorname{KL}_{\text{codon}}(c_1, c_2) = \underbrace{\operatorname{KL}_{\text{AA}}(c_1, c_2)}_{\text{nascent peptide chemistry}} + \underbrace{\operatorname{KL}_{\text{syn}\mid\text{AA}}(c_1, c_2)}_{\text{pure tRNA / mRNA epistasis}}$$
       computed trivially by stratifying codon/nucleotide tests strictly within exact `(AA_{c1}, AA_{c2})` strata.
   - **Downstream ($+4..+36\text{ nt}$):** Native 4-letter $4^k$ PEXT for frame-agnostic WC + G–U stem-loops/pseudoknots.
   - **Cross-Domain Bridge (`AA × nt_i × nt_j`):** $6 \times 16 = \mathbf{96}$ cells (45 df), testing whether upstream peptide/PTC slowing acts synergistically with downstream mRNA hairpins to trigger disome collisions.
2. **Engine-Native Ribo-seq Confounder Armor:**
   - **Read-Length-Shift Invariance Filter ("The Artifact Guillotine"):** Runs stratified by footprint length (`27` vs `28` vs `29` vs `30 nt`, or `21` vs `28 nt`). Any interaction whose peak coordinate shifts by $\Delta L\text{ nt}$ across read lengths is **read-end-locked (RNase/ligation artifact)** and auto-flagged; true biological pauses stay **A-site-locked ($\Delta = 0\text{ nt}$)**.
   - **Within-Transcript Circular-Shift / Block Permutation Null:** Eliminates ribosome-queueing spatial autocorrelation (~10-codon disome spacing) while stratifying on `(A-site_codon × transcript_expression_bin)`.

---

## 3. Concrete Public Validation Datasets (Verified Accessions)

| Role | Organism & Perturbation | Paper & Verified Accession | Known Oracle / Mechanistic Role |
|---|---|---|---|
| **Oracle 1 (`dd` Drug)** | *E. coli* Chloramphenicol & Linezolid vs. Untreated | Marks et al. 2016 (*PNAS*) — **`GSE86536`** | Cancels MNase/ligation bias; `-1 Ala/Ser/Thr × P/A-site` epistasis + Cam vs. Lzd structural `dd` |
| **Oracle 2 (`dd` Tunnel)** | *E. coli* Erythromycin & Telithromycin vs. Untreated | Kannan et al. 2014 (*PNAS*) — **`GSE61619`** | Exit-tunnel **`+X+` (`R/K-X-R/K`)** & `X-D-K` order-2/3 peptide epistasis (`-3..0` codons) |
| **Oracle 3 (`dd` KO)** | *E. coli* $\Delta efp$ vs. WT | Woolstenhulme et al. 2015 (*Cell Rep*) — **`GSE64488`** | Poly-proline (`PPP`, `XPPZ`) order-2/3 arrest + `-3/+1` modulators |
| **Oracle 4 (Clean Monosome)** | *S. cerevisiae* flash-frozen, no-CHX | Weinberg et al. 2016 (*Cell Rep*) — **`GSE75897`** (+ Gamble 2016 dicodons) | Tests **Synonymous-vs-AA split** (`CGA-CGA` in synonymous track vs `Pro-Pro` in AA track) + `choros` audit |
| **Oracle 5 (`dd` KO)** | *S. cerevisiae* eIF5A depletion vs. WT | Schuller et al. 2017 (*Mol Cell*) — **`GSE89704`** | Conserved eIF5A motifs (`PPP`, `DDP`, `PPG`, `RPP`) + stop-codon termination |
| **Oracle 6 (States)** | *S. cerevisiae* 21-nt vs. 28-nt footprints & stress | Wu et al. 2019 (*Mol Cell*) — **`GSE115162`** | Separates decoding-limited (21-nt) vs translocation/PTC (28-nt) pauses + length-shift control |
| **Discovery 1 (Yeast Disomes)** | *S. cerevisiae* Disome/Trisome vs. Monosome | Meydan & Guydosh 2020 — **`GSE145723`**; Zhao et al. 2021 — **`GSE158572`** | Leading-ribosome 5' cut shifts $-30\text{ nt}$ upstream, clearing 5' ligation bias from the exit tunnel! |
| **Discovery 2 (Human Disomes)** | Human HEK293T Disome vs. Monosome | Han, Iwasaki et al. 2020 (*Cell Rep*) — **`GSE141918` / `GSE141919`** | Cross-kingdom collision grammar + **`Riboformer` & `RiboMIMO` residual audit** (MANE Select isoforms) |
| **Oracle 7 (Zero-Bias MPRA)** | Viral & Human $-1/+1$ PRF MPRA ($>12\text{k}$ variants) | Mikl, Pilpel & Segal 2020 (*Nat Commun*) + Bhatt/Ban 2021 cryo-EM | Zero RNase/ligation bias; slippery-site $\times$ spacer $\times$ zero-marginal stem-loop/pseudoknot discovery |
| *(Boundary Control)* | Human selective PCSK9 staller **PF-06446846** | Lintner, Cate et al. 2017 — **`GSE94454`** | Explicit small-$N$ scope boundary (~20–50 stalled ORFs — too sparse for $20^2$ omnibus IPF) |

---

## 4. Go-Mega-Nuts Deliverables

**Working Paper:** *A Cross-Kingdom Epistatic Grammar of Translation Elongation, Ribosome Collisions, and Small-Molecule Stalling*
1. **Cross-Kingdom Multi-Compartment Contact Map (*E. coli* $\to$ *S. cerevisiae* $\to$ *H. sapiens*):** Strict 50/50 paralog-clustered gene-level discovery $\to$ validation split showing exit-tunnel AA epistasis, synonymous tRNA epistasis, downstream $+12..+36\text{ nt}$ entry-helicase hairpins, and cross-domain collision synergy.
2. **Antibiotic & Perturbation Stalling `dd` Atlas:** Exact read-length-stratified epistasis fingerprints for Cam, Lzd, Ery, Tel, $\Delta efp$, eIF5A-KO, and 21-vs-28-nt states — a plug-and-play statistical assay for pharma small-molecule translation modulators.
3. **Calibrated Residual Audits of `choros`, `iXnos`, `RiboMIMO`, and `Riboformer` (2024):** Certifying which higher-order peptide, tRNA, ligation-folding, or downstream-hairpin signals SOTA neural models capture vs. miss.
4. **Zero-Bias Viral & Human PRF MPRA Atlas (Mikl 2020):** Per-order $\Delta R^2$ ($k=1,2,3$) cross-validated against SARS-CoV-2 cryo-EM contacts.

---

## 5. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0:** Stage `GSE86536` (Cam/Lzd), `GSE75897` + `GSE145723` (yeast monosome/disome), and Mikl 2020 PRF MPRA. Lock 50/50 **paralog-clustered gene splits** (SHA256) and pass 3-nt periodicity QC ($\ge 75\%$).
- **Day 1 AM (Real-Transcriptome Nulls + Artifact Guillotine):**
  - *N1:* Untreated yeast gene-split circular-shift/block permutations (within-transcript × A-site stratified) $\implies$ **FWER $\le 0.05$, $\lambda \in [0.95, 1.05]$**.
  - *N2 (Oracle-Fail):* Unstratified global codon permutation MUST explode with false calls.
  - *N3 (Artifact Guillotine):* Compare 28-nt vs 30-nt footprints (`GSE75897`) $\implies$ read-end ligation biases MUST shift by $\Delta = +2\text{ nt}$.
- **Day 1 PM (Positive-Control Oracles):**
  - *P1:* `GSE86536` Cam vs Untreated `dd` recovers `-1 Ala/Ser/Thr × P/A-site` at FWER $< 10^{-3}$ with **zero** read-end-locked leakage.
  - *P2:* Yeast `CGA-CGA` lands cleanly in the **Synonymous-within-AA** track while `Pro-Pro` (`GSE89704`) lands in the **AA-chemistry** track.
  - *P3:* Mikl 2020 PRF MPRA recovers downstream WC stem anti-diagonal at FWER $< 10^{-3}$.
- **Day 2:** `choros` & `iXnos` held-out residual audit smoke test on yeast.
- **Days 3–5:** Build mixed-radix Rust `WEFT-Ribo` only after Days 1–2 clear; run full cross-kingdom & `Riboformer` audits; unseal held-out 50% gene splits **once**.

### Hard Kill Criteria
1. **Kill 1 (Ligation-Bias Leakage in `dd`):** If read-length-matched Cam/eIF5A `dd` still emits hits tracking 5'/3' read ends across read lengths $\implies$ **KILL bacterial MNase track** and restrict to RNase I eukaryotes + MPRAs.
2. **Kill 2 (Single-Sample Hairpin Artifact):** If *every* downstream $+12..+35\text{ nt}$ $4^2$ hit in monosome/disome Ribo-seq shifts with footprint length (100% RNase I ssRNA cleavage/ligation folding bias) $\implies$ **KILL single-sample hairpin discovery** and keep only perturbation `dd`, upstream peptide/tRNA epistasis, and PRF MPRAs.
3. **Kill 3 (Zero Value-Add Over Adjacent 6-mers / `Riboformer`):** If `WEFT-Ribo` finds zero reproducible non-local/gapped/cross-domain pairs beyond contiguous P–A dicodons AND `Riboformer` residuals are already white noise $\implies$ **DO NOT spin up a standalone repo**.

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Mechanistic Fit** | **9.5 / 10** | Purest multi-compartment biophysical anchor in molecular biology. |
| **Feasibility** | **8.0 / 10** | Clean public multi-kingdom Ribo-seq/disome/MPRA datasets; millisecond-to-second Rust runtime. |
| **Novelty** | **8.0 / 10** | Unique mixed-alphabet cross-domain (`AA × hairpin`), AA-vs-synonymous Pythagorean split, length-stratified drug `dd`, and `Riboformer` residual audits. |
| **Impact** | **8.5 / 10** | Reaches translation biology, mRNA therapeutics optimization, and pharma small-molecule stalling. |
| **Rigor Risk** *(higher = safer)* | **6.0 / 10** | RNase I / ligation biases collide directly with $-15/+15\text{ nt}$ coordinates — demands ironclad length-shift guillotines + circular-shift nulls. |
| **OVERALL SCORE** | **8.3 / 10** | **STRONG CONDITIONAL GO — Dedicated Spin-Off Repo (`weft-ribo`) AFTER 48h Pilot Clearance.** |
