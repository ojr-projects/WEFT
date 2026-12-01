# Adventure 08 — `WEFT-TSS` (Salvaged Gem from `WEFT-Cis`): 1-bp Core Promoter Epistasis & Arbitrating Additive (`Puffin`) vs. Epistatic (`ProCapNet`) Initiation Models

> **Split Verdict:**
> - **Broad `WEFT-Cis` (TFBS / CAP-SELEX / Unaligned Enhancers): 4.5 / 10 — KILLED AS STANDALONE REPO.**
> - **Salvaged Gem — `WEFT-TSS` (1-bp Core Promoter Epistasis + `Puffin` vs. `ProCapNet` Residual Arbitration): 7.5 / 10 — SALVAGE (Focused Spin-Off or Merge into `WEFT-Audit` / RNA Track).**
> **Standing Constraint Respected:** Zero CRISPR real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 1. Why Broad `WEFT-Cis` Was Ruthlessly Killed (4.5/10) — And Why `WEFT-TSS` Survived (7.5/10)

Applying `docs/DEV_INSIGHTS.md` §0 & §3.3 ("write the mechanism first"), WEFT wins only with a **0-bp physical anchor**, **fixed strand**, **rigid structural coupling within $L \le 64\text{ bp}$**, and **clean natural `dd` contrasts**:

### A. Why TF-Anchored ChIP / HT-SELEX / CAP-SELEX / Enhancers FAIL (KILL!)
1. **PWM-Threshold Collider Bias (Berkson's Paradox):** Filtering sites by $\sum_j w_j(x_j) > \tau$ mathematically induces spurious negative pairwise epistasis across *all* core positions; even PWM-quantile stratification leaks collider bias when foreground and background have different within-bin slopes.
2. **2022–2025 Incumbents Eat 85–90% of This Lunch:**
   - **`ProBound`** (Rube/Bussemaker *Nat Biotech* 2022–2025) already solves sliding-frame multi-round SELEX thermodynamics, adjacent/non-adjacent dinucleotide interactions, and TF1–TF2 spacing/orientation $\Delta\Delta G$ without collider bias.
   - **Xie, Taipale et al. (*Nature* 2025)** screened **>58,000 CAP-SELEX pairs** (2,198 interacting pairs, 1,131 emergent composite motifs that reshape monomer TF1 specificity—meaning monomeric TF1 anchoring drops the best heterodimers!), preempting any "CAP-SELEX composite atlas".
   - **`ChromBPNet`**, **`DeepSTARR`**, **`Malinois` / `lentiMPRA`** (Agarwal *Nature* 2025, 680k cCREs), **`SQUID`**, **`SEAM`**, and **`CREME`** already own soft-syntax variable-distance (10–200 bp) enhancer cooperativity.
   - *(Actionable salvage: route `ChromBPNet`/`ProBound`/`Malinois`/`DeepSTARR` residual auditing directly into [Adventure 02: `WEFT-Audit`](02_weft_audit_bio_ai_models.md)!)*

### B. Why 1-bp Core Promoters (`WEFT-TSS`) PASS Every Win Condition (7.5/10!)
1. **Exact 1-bp physical anchor (`+1` RNA Pol II catalytic initiation nucleotide)** — zero PWM-threshold collider bias!
2. **Strict strand polarity** (confirmed in Agarwal et al. *Nature* 2025: promoters are strongly directional; enhancers are not).
3. **Rigid structural geometry natively inside WEFT v1.0's `L = 64 bp` window:** The TFIID/TFIIB/Pol II pre-initiation complex spans `[-35, +35]` (BREu, TATA `-31..-24`, Inr `-2..+4`, TCT `-2..+6`, MTE `+18..+27`, DPE/DPR `+17..+35`).
4. **Live High-Profile Scientific Debate Waiting for FWER Arbitration:** **`Puffin`** (Dudnyk et al., *Science* 2024) models 1-bp transcription initiation as **strictly additive** (motif effect curves + trinucleotide residuals), whereas **`ProCapNet`** (Cochran et al. 2024) and **`CLIPNET`** (He & Danko 2024) claim **strong non-additive epistasis** (TATA–DPR duality, Inr–DPR synergy, cryptic Inr). Nobody has run a **model-free, FWER-calibrated, base-pair-resolved $4^k$ ($k=1,2,3$) contact map & held-out residual completeness audit** settling *exactly* where `Puffin` misses epistasis and what even `ProCapNet` still misses!

---

## 2. Use WEFT As-Is vs. Minimal Extensions (`WEFT-TSS`)

### A. Runs Out-of-the-Box Today on `weft v1.0.0` (Zero Rust Changes!)
- `[-31, +33]` ($L = 64\text{ bp}$, `--drop-center`) covers TATA through DPE natively!
- `weft discrete --matched-offsets -1,1` conditions on `+1` Initiator (`CA`/`CG`/`TA`) $\times$ GC decile.
- `weft factorial` directly contrasts **Sharp vs. Broad TSS**, **Developmental vs. Housekeeping TSS**, **mRNA-Promoter vs. Enhancer-eRNA TSS**, and **Zebrafish Maternal vs. Zygotic (MZT) TSS** on the *exact same promoter loci*!
- `weft continuous --score-input` audits `Puffin`, `ProCapNet`, `CLIPNET`, and HARPE SVR residuals immediately.

### B. Minimal Optional Upgrades (Only If Day-2 Pilot Passes)
1. **Extend `pack.rs` to $L = 80\text{ bp}$ (`[-40, +40]`):** Covers upstream BREu (`-38..-32`) through downstream DPR (`+17..+35`) & early Pol II contacts, with `--order3-roi` focusing triples on TATA $\times$ Inr $\times$ DPR.
2. **Spacing-Lag Band Pooling Inside Permutations ($\delta \in \{1, 2\}\text{ bp}$):** Handles TATA's $\pm 2\text{ bp}$ positioning wobble (`-31..-28`) cleanly while preserving exact Westfall–Young max-$T$ FWER.

---

## 3. Concrete Public Validation Datasets & Oracles

1. **ENCODE Human 1-bp PRO-cap (`Puffin` & `ProCapNet` pretrained weights public!):** K562, GM12878, H1-hESC, HCT116, A673 — held-out chromosome residual arbitration + **mRNA-promoter vs. enhancer-eRNA TSS `dd`**.
2. **HARPE Synthetic Core Promoter Libraries (Vo Ngoc & Kadonaga, *Nature* 2020; *Genes Dev* 2023):** Hundreds of thousands of randomized human & *Drosophila* DPR (`+17..+35`) and TATA sequences anchored at fixed `+1` Inr — **zero genomic confounding**, exact continuous audit against HARPE SVR!
3. ***Drosophila* RAMPAGE / CAGE / PRO-cap (modENCODE; Haberle & Stark):** Textbook `dd` oracle contrasting **sharp developmental** (TATA+Inr+MTE+DPE) vs. **broad housekeeping** (Ohler1/6/7 + DRE) promoters.
4. **Zebrafish Maternal-to-Zygotic Transition (MZT) CAGE (Haberle et al., *Nature* 2014):** Same genomic promoter loci switch from sharp maternal W-box/TATA syntax to broad zygotic nucleosome-anchored syntax — cleanest natural temporal-rewiring `dd` in biology!
5. **Pan-Metazoan 1-bp TSS Compendium:** Yeast (TIF-seq/PRO-cap) $\to$ *C. elegans* (Cap-seq) $\to$ *Drosophila* (RAMPAGE) $\to$ Zebrafish (MZT CAGE) $\to$ Mouse & Human (FANTOM5 CAGE / ENCODE PRO-cap).

---

## 4. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0:** Lock chromosome splits; download K562 PRO-cap + pretrained `Puffin` & `ProCapNet`, *Drosophila* RAMPAGE, HARPE DPR table, and 5 `ProBound` HT-SELEX models (quick sanity confirmation of the TFBS kill!).
- **Day 1 AM (Null Calibration):** 50 random 50/50 K562 PRO-cap splits stratified by `[-1,+1]` dinucleotide $\times$ GC decile $\implies$ **FWER $\le 0.05$, $\lambda \in [0.95, 1.05]$** (unstratified control MUST fail).
- **Day 1 PM (PWM-Collider Acid Test):** Verify exact collider-bias leakage on unbound `hg38` PWM-thresholded `MAX`/`ETS1`/`CTCF` subsets to document the TFBS boundary empirically.
- **Day 2 (Oracles + Headline Showdown on Unmodified `weft v1.0.0`):**
  - *Drosophila* Sharp vs. Broad `dd` (recovers TATA–Inr–MTE–DPE couplings & TATA-vs-DPE exclusivity at FWER $< 10^{-3}$);
  - HARPE DPR continuous contact map & SVR residual audit;
  - Held-out chromosome **`Puffin` vs. `ProCapNet` residual audit** + **mRNA-promoter vs. eRNA-enhancer `dd`**.
- **Hard Kill Criteria:**
  - **Kill `WEFT-TSS` standalone spin-off** if human PRO-cap `Puffin` held-out residuals show **zero** FWER $< 0.05$ order-2/3 hits (meaning additive `Puffin` already passes WEFT's completeness audit!) AND pan-metazoan/eRNA `dd` only reproduces textbook TATA-vs-DPE exclusivity with zero new couplings.

---

## 5. Honest Scorecard & Portfolio Routing Verdict

| Dimension | Broad `WEFT-Cis` (TF / CAP-SELEX / Enhancers) | Salvaged **`WEFT-TSS`** (1-bp Core Promoters + `Puffin`/`ProCapNet`) |
|---|---:|---:|
| **Feasibility** | 6.5 / 10 | **9.0 / 10** (`weft v1.0.0` runs Day 1!) |
| **Novelty** | 3.5 / 10 *(saturated)* | **7.5 / 10** |
| **Impact** | 4.0 / 10 | **7.5 / 10** |
| **Rigor Safety** *(higher = safer)* | 3.0 / 10 *(collider bias + jitter)* | **7.5 / 10** |
| **OVERALL SCORE** | **4.5 / 10 — KILLED** | **7.5 / 10 — SALVAGE** |

**Portfolio Routing:** Run the **48-hour smoke test on unmodified `weft v1.0.0`**. If `Puffin` vs. `ProCapNet` + MZT/eRNA `dd` lights up rich epistasis, either launch a crisp **`weft-tss`** spin-off OR merge it cleanly as the flagship transcription-initiation chapter inside [Adventure 02 (`WEFT-Audit`)](02_weft_audit_bio_ai_models.md) or a unified Pol II Life-Cycle Atlas (Initiation `+1` $\to$ Splicing `GT`/`AG` $\to$ Cleavage/PolyA).
