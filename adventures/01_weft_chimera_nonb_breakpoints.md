# Adventure 01 — `WEFT-Chimera`: Two-Locus Breakpoint Loom, The Algebraic Non-B DNA Periodic Table & Polθ Interrupted Microhomology

> **Overall Moonshot Score: 9.0 / 10 (Wild-Card Champion — Strong Standalone Spin-Off)**  
> **Runner-Up Fallback Inside This Track:** `Intasome-WEFT` (Retroviral & Transposase Mechano-Epistasis, **8.0 / 10**)  
> **Standing Constraint Respected:** Zero CRISPR real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 0. Why This Track Won the Wild-Card Tournament

All other tracks operate on a **single-locus** window `[-W..+W]` around one point event. Structural variants (deletions, tandem duplications, inversions, translocations), complex indels, and **extrachromosomal circular DNA (eccDNA) circularization junctions** are **two-anchor events** joining a Left breakpoint $B_L$ and a Right breakpoint $B_R$ separated by $10^2\text{–}10^8\text{ bp}$.

By splitting WEFT v1.0's **already-supported $L = 64\text{ bp}$ window** into a **Two-Anchor Chimeric Loom** — concatenating `L[-16..+15]` (32 bp around $B_L$) $\Vert$ `R[-16..+15]` (32 bp around $B_R$) — a single bit-parallel WEFT pass evaluates all $\binom{64}{2} = 2{,}016$ exact $4^2$ IPF pairs across **three physically orthogonal regimes simultaneously**:

1. **Quadrants I & IV (`cis-L`: $i,j \in L$; `cis-R`: $i,j \in R$) — The Algebraic Non-B DNA Periodic Table (Zero-Marginal, Model-Free):**
   Every major Non-B DNA secondary structure leaves an **orthogonal algebraic signature in the centered $4 \times 4$ log-linear interaction matrix $\hat\theta_{i,j}(a,b)$**, recoverable without any folding prior (`RNAfold`) or motif regex (`Non-B DB` / `nBMST` / `G4Hunter` / `Triplexator`):
   - **Cruciform / Hairpin (Inverted Repeat):** Anti-diagonal $(-r, +r)$ enriched on **Watson–Crick complements** $\mathcal{P}_{\text{WC}} = \{\text{AT, TA, CG, GC}\}$ (zero-marginal).
   - **H-DNA Intramolecular Triplex (Mirror Repeat):** Anti-diagonal $(-r, +r)$ enriched on **homopurine/homopyrimidine IDENTITY** $\mathcal{P}_{\text{mirror}} = \{\text{AA, GG}\} \oplus \{\text{CC, TT}\}$ — **strictly zero-marginal when A/G or C/T are balanced, and 100% INVISIBLE to `RNAfold`!**
   - **Slipped-Strand / Direct Repeat:** Shifted diagonal $(i, i+d)$ enriched on **4-base identity** $\mathcal{P}_{\text{id}} = \{\text{AA, CC, GG, TT}\}$.
   - **Z-DNA (Alternating Purine–Pyrimidine):** Odd-distance parity pairs $(i, i+2m+1)$ enriched on $\mathcal{P}_{\text{Z}} = \{\text{GC, CG, GT, AC, TG, CA}\}$.
   - **G-Quadruplex (G4):** Multi-position `GG` enrichment at periodic loop spacings $d \in [3, 12]$.

2. **Quadrants II & III (`trans-LR`: $i \in L, j \in R$) — Model-Free Trans-Locus Annealing & Polθ Interrupted Microhomology:**
   - In **July 2025**, Li, Dang, ..., & Wood (*Nature Communications*, *"Pol θ-mediated end-joining uses microhomologies containing mismatches"*) proved biochemically that **DNA Polymerase $\theta$ (POLQ / TMEJ) overwhelmingly uses *interrupted* (mismatch-containing) microhomologies** anchored within ~6 nt of the 3' end, alongside **unimolecular snap-back stem-loop priming** right at the junction.
   - Every genomic SV/indel/eccDNA tool today (`SigProfiler ID83`, `MHcut`, `CircleBase V2` motif module) only counts **exact contiguous microhomology** or runs **Order-1 PWMs (`MEME`/`HOMER`)** — leaving them **structurally blind** to gapped/mismatched trans-annealing, 1-bp-bulge snap-back priming, and non-canonical base-pair tolerances.
   - By **trimming exact contiguous microhomology** and conditioning on MH length $m$, WEFT's `trans-(L, R)` block directly maps **gapped/interrupted microhomology matrices $(L_i, R_j)$** and `cis`-to-`trans` Order-3 coupling (`L-L-R` / `L-R-R` triples) across hundreds of thousands of human tumor SVs and millions of eccDNAs.

3. **Honest Boundary (What WEFT Discards):**
   WEFT discards variable-length loops $>32\text{ bp}$ (e.g., long G4 loops or 300-bp *Alu–Alu* NAHR homology) and requires sharp 1-bp breakpoint precision (fails on fuzzy SV callers with $\pm 20\text{ bp}$ confidence intervals).

---

## 1. The Honest Competitive Landscape (2024–2026)

| SOTA Tool / Resource | What It Does | Hard Structural Limitation (WEFT's Exact White Space) | Benchmark Role |
|---|---|---|---|
| **`Non-B DB` / `nBMST`** (NCI ABCC), **`G4Hunter`**, **`Triplexator`** | Rule/regex scanners for predefined canonical non-B motifs (cruciforms, H-DNA, G4, Z-DNA) | Hypothesis-driven & brittle: misses imperfect/mismatched stems, cannot measure empirical per-pair $\hat\theta_{i,j}$, no stratified `dd` across genotypes/tissues, no FWER control. | **Primary comparator + `weft continuous` residual-audit target** |
| **`RNAfold` / ViennaRNA** | Thermodynamic MFE secondary-structure folding | Models only WC/G–U hairpins; **100% blind to H-DNA mirror repeats, Z-DNA, direct repeats, and trans-junction annealing.** | Hairpin-only baseline |
| **`CircleBase V2` Motif Module** (Wei et al., *NAR* Jan 2026) & **`MEME` / `HOMER`** | Order-1 PWM discovery + exact contiguous MH length counting on 7.4M eccDNAs | **Order-1 PWMs yield $G^2 = 0$ on zero-marginal inverted/mirror repeats and trans-annealing.** Contiguous MH counters miss interrupted Polθ microhomology. | Direct eccDNA comparator |
| **`SigProfilerExtractor` (`ID83` / `SV32`)** | NMF on discrete indel/SV summary channels | Collapses all flanking sequence into coarse exact-MH length bins; zero base-pair-resolved `cis` or `trans` interaction maps. | Pan-cancer reference |
| **`DeepG4` / `FusionAI`** (2024–2025 ML) | Black-box CNN/ML classifiers of G4 activity or fusion breakpoints | Scalar black boxes; no calibrated per-pair interaction decomposition, no stratified `dd`, no residual completeness audit. | **`weft continuous` residual-audit target** |

---

## 2. Use WEFT As-Is vs. Specialized Engine (`WEFT-Chimera`)

### A. What Runs Literally on Day 1 Using Unmodified `weft v1.0.0`
- `weft v1.0.0` already supports $L = 64\text{ bp}$ anchored windows! Concatenating `L[-16..+15] || R[-16..+15]` ($L = 64$, $2{,}016$ pairs) feeds straight into `weft discrete` and `weft factorial` with **zero Rust modifications** for the entire Day 0–2 smoke test.

### B. Clean Specialized Extensions (`WEFT-Chimera`)
1. **4-Subspace Algebraic Non-B Decomposition:**
   For every significant centered $4 \times 4$ log-linear interaction matrix $\hat\theta_{i,j}(a,b)$ (9 df), compute exact orthogonal Frobenius projection onto the four non-B symmetry subspaces:
   $$\|\hat\theta_{i,j}\|_F^2 = E_{\text{WC}} + E_{\text{mirror}} + E_{\text{id}} + E_{\text{Z}} + E_{\text{resid}}$$
   outputting an interpretable **Non-B Structural Spectrum** per pair $(i, j)$ inside the permutation loop.
2. **Structured Order-3 Cross-Junction Bridge Scan:**
   Instead of all $\binom{64}{3} = 41{,}664$ triples, restrict Order-3 to cross-junction bridge triples `(L_i, L_j, R_k)` and `(L_i, R_j, R_k)` seeded on significant pairs ($>20\times$ lower multiplicity) to test whether `cis` snap-back hairpins cooperate synergistically with `trans` microhomology annealing.
3. **CRITICAL Hostile-Review Coordinate Canonicalization (Kills Left-Alignment Tautology!):**
   When a deletion or eccDNA junction has $m \ge 1\text{ bp}$ of exact contiguous microhomology, aligners left-align the breakpoint, making `L[0..m-1] == R[0..m-1]` **by mathematical tautology**.
   - **Mandatory Fix:** Compute exact contiguous microhomology span $[B_L^{\text{in}}, B_L^{\text{out}}]$ and $[B_R^{\text{in}}, B_R^{\text{out}}]$. Anchor `L` strictly at the **outer** left boundary $B_L^{\text{out}}$ (excluding the identical MH bases) and `R` at the **outer** right boundary $B_R^{\text{out}}$, AND pass **exact MH length $m \in \{0, 1, 2, 3, 4, 5+\}$** as a **required stratification variable (`--strata`)**.
   - **Result:** Exact contiguous MH contributes **literally zero** artifactual signal; every surviving `trans-(L, R)` FWER hit is guaranteed genuine **interrupted/mismatched microhomology, bulge-bridged annealing, or trans-structural pairing**.
4. **RepeatMasker, Deduplication & Span-Matched Two-Locus Controls:**
   - Stratify by `(RepeatClass_L, RepeatClass_R)` AND run a strict **RepeatMasker-masked, unique-mappability (`umap k50 == 1.0`) primary arm** so *Alu–Alu* NAHR never masquerades as general junction epistasis.
   - Deduplicate recurrent/clonal breakpoints (collapse junctions within $\pm 32\text{ bp}$ per sample to 1 event).
   - Sample background pairs $(B_L', B_R')$ matched on **chromosome, span $D \pm 10\%$, GC decile, RepeatMasker class, AND exact MH length $m$**.

---

## 3. Concrete Public Validation Datasets (Verified 2024–2026)

| Tier & Role | Dataset / Source | Scale ($N$ Independent Events) | Anchor & Contrast / Audit Design |
|---|---|---|---|
| **Tier 1: Day-1 Biophysical Positive-Control Oracle** | **S1-END-seq** in human cells (Matos-Rodrigues & Nussenzweig, **GEO `GSE204808`**) | $10^4\text{–}10^5$ 1-bp-resolved in vivo non-B DNA breaks (`H-DNA` & `cruciform`) | Single-locus `[-30..+30]` around 1-bp S1 cleavage; `dd` contrasting `MSI` (`(TA)_n` cruciforms) vs. `MSS` / `H-DNA`. Must recover **both** `WC` cruciform AND `mirror` H-DNA anti-diagonals model-free. |
| **Tier 2: Primary Cancer Discovery & `dd`** | **PCAWG Consensus SVs** (**Synapse `syn7596712`**) + **PCAWG Consensus Indels** (UCSC Xena) | **309,000+ consensus SVs** + **~1.5M+ somatic indels** (~2,658 WGS tumors) | Chimeric `L[-16..+15] \|\| R[-16..+15]` (MH-trimmed, $m$-stratified). **`dd` Contrast:** **HRD (`BRCA1/2`-deficient / `ID6`-high / `POLQ`-driven TMEJ)** vs. **HRP (c-NHEJ)**; **TOP1 (`ID4`)** vs. background; strict ICGC→TCGA (and Hartwig) held-out replication. |
| **Tier 3: Multi-Million Atlas + Long-Read Replication** | **CircleBase V2** (Wei et al., *NAR* Jan 2026, `http://circlebase2.maolab.org`) + **Long-Read Nanopore/PacBio CReSIL / ECCFP** eccDNA datasets | **7.4M eccDNAs** (**3.8M human**, **3.6M mouse**) + $10^4\text{–}10^5$ full-pass long-read junctions | **`dd` 1:** Within-study **Tumor vs. Matched Normal eccDNA** (cancels Circle-seq/Tn5/phi29 library artifacts). **`dd` 2:** **Human vs. Mouse** conservation. **Mandatory Replication:** Short-read Circle-seq hits MUST replicate in independent long-read CReSIL junctions. |
| **Tier 4: Residual Audit (`weft continuous`)** | Held-out `chr18`, `chr20`, `chr22` scored by **`Non-B DB` / `nBMST` + `Triplexator` + `G4Hunter` + `FusionAI`** | $10^5+$ breakpoints vs. matched random pairs | Fisher-weighted score residuals across 64 $\hat p$-quantile strata — measures exact imperfect non-B pairs & interrupted trans-MH missed by SOTA scanners. |

---

## 4. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0 (Locked Splits & Exchangeable Paired-Locus Null Panel):**
  - Hash-lock **Dev = odd chroms / ICGC-PCAWG** vs. **Held-Out Test = even chroms / TCGA-PCAWG + Mouse CircleBase V2 + Long-Read CReSIL**.
  - Build a **300-replicate exchangeable real-`hg38` paired-locus null panel** (non-overlapping, RepeatMasker-masked, matched on span $D$, GC, and exact MH length $m$) PLUS an **oracle-fail test** (untrimmed left-aligned MH and unstratified *Alu–Alu* pairs MUST trigger massive false calls).
  - **KILL GATE 0:** Canonicalized exchangeable paired-locus null FWER MUST be $\le 0.05$ with $\lambda_2 \in [0.95, 1.05]$.
- **Day 1 (Positive-Control Biophysical Oracle — S1-END-seq `GSE204808`):**
  - Run `weft discrete` + 4-subspace Non-B projection on S1-END-seq 1-bp breaks (excluding trivial pure `(TA)_n` tracts in a strict secondary arm).
  - **KILL GATE 1:** Must recover **BOTH** `WC` cruciform anti-diagonals ($E_{\text{WC}}$ dominant, FWER $< 0.01$) **AND** `H-DNA` mirror-repeat anti-diagonals ($E_{\text{mirror}}$ dominant, FWER $< 0.01$, while `RNAfold` scores near zero on the mirror-repeat subset). Otherwise **KILL the Non-B Periodic Table claim**.
- **Day 2 (Decisive Real-Data Smoke Panel — PCAWG HRD vs. HRP `dd` & CircleBase V2):**
  - Run `weft factorial` (`dd`) on Dev split for (i) PCAWG HRD vs. HRP SVs/deletions (RepeatMasker-masked, MH-trimmed, $m$-stratified) and (ii) within-study CircleBase V2 Tumor vs. Normal eccDNA.
  - **KILL GATE 2 (Go/No-Go):**
    1. PCAWG HRD vs. HRP `dd` MUST detect FWER $< 0.01$ **`trans-(L, R)` interrupted-microhomology pairs** (gapped $1\text{–}6\text{ bp}$ outside $B^{\text{out}}$) OR FWER $< 0.01$ `cis` snap-back/non-B pairs surviving RepeatMasker + $m$-stratification; AND
    2. $\ge 50\%$ of top short-read CircleBase V2 pairs MUST replicate in sign & direction ($r > 0.7$) inside independent **long-read CReSIL** junctions (killing phi29/Circle-seq artifacts).
    - If **both** fail after MH-trimming + RepeatMasker masking $\implies$ **STOP and pivot to Runner-Up (`Intasome-WEFT`)**.
- **Days 3–5:** Add Order-3 cross-junction bridge scans + `nBMST`/`FusionAI` residual audits; freeze and run **once** on untouched even chromosomes / TCGA-PCAWG / 3.6M mouse eccDNAs / held-out CReSIL.

---

## 5. Runner-Up Wild-Card Inside Track 9: `Intasome-WEFT` (8.0 / 10)

If `WEFT-Chimera` ever hit Kill Gate 2 (unlikely, given S1-END-seq & Polθ biochemistry), the clean fallback is **Retroviral Intasome & Mobile-Element Mechano-Epistasis**:
- **Anchor:** Exact 1-bp Target Site Duplication (TSD) midpoint (HIV-1 5-bp stagger; MLV/PFV/PiggyBac 4-bp; Sleeping Beauty `SB100X` 2-bp `TA`).
- **Datasets:** **Retrovirus Integration Database (RID v2.0)** ($>10^6$ HIV-1, MLV, HTLV-1 sites across *in vitro* naked DNA, WT, `LEDGF/p75-KO`, `CPSF6-KO`, and Engelman/Cherepanov `IN S119`/`R231` catalytic target-contact mutants) + **~1M Sleeping Beauty (`SB100X`/`H187V`/`K248R`) & PiggyBac** insertions.
- **Killer `dd` Contrasts:** (1) HIV-1 *in vivo* chromatin vs. *in vitro* naked DNA (cleanly decoupling 10.3-bp nucleosome wrapping from pure catalytic DNA bending—strong synergy with [Adventure 05: `WEFT-Phase`](05_weft_phase_nucleosome_tree_of_life.md)!), and (2) WT vs. catalytic target-contact mutants (`S119A`, `R231E`, `SB H187V`).
- **Why 8.0/10 vs. 9.0/10 (Day-2 Kill Gate):** Risk that target bendability is 85–95% captured by Order-1 + immediate adjacent $(i, i+1)$ steps. Pass only if **non-adjacent $|i-j| \ge 2$** cross-dyad `(-k, +k)` pairs contribute $\ge 15\%$ of $\text{KL}_2$ on naked DNA at FWER $< 0.01$ and shift in catalytic mutant `dd`.

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Feasibility** | **9.0 / 10** | Runs literally on `weft v1.0.0` (`L=64`) on Day 1; all datasets (`GSE204808`, PCAWG SVs/indels, CircleBase V2 7.4M, CReSIL) are public today. |
| **Novelty** | **9.5 / 10** | Only track introducing a **genuinely new mathematical geometry** (`L \|\| R` chimeric loom) + zero-marginal H-DNA mirror symmetry invisible to `RNAfold` + first genome-scale map of Polθ interrupted microhomology (*Nat Commun* Jul 2025). |
| **Impact** | **9.0 / 10** | Unifies cancer SV/HRD/POLQ biology (major oncology drug target!), Non-B DNA biophysics, and the exploding eccDNA field (*NAR* Jan 2026). |
| **Rigor Risk** *(higher = safer)* | **7.5 / 10** | Clear, well-characterized traps (left-alignment MH tautology, *Alu–Alu* NAHR, Circle-seq phi29 artifacts)—all cleanly neutralized by outer-MH anchoring, $m$-stratification, RepeatMasker masking, and long-read CReSIL replication. |
| **OVERALL SCORE** | **9.0 / 10** | **STRONG GO — Top Spin-Off Repo Candidate (`weft-chimera`).** |
