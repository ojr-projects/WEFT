# Adventure 02 — `WEFT-Audit`: Universal Calibrated Statistical Auditor & Blind-Spot Leaderboard for Genomic, RNA & Protein Foundation Models

> **Overall Moonshot Score: 8.7 / 10 (Highest Strategic-ROI Standalone Package & Ecosystem Spin-Off)**  
> **Target Distribution:** Python-first, Rust-accelerated (`weft-core` + PyO3/maturin: `pip install weft-audit`) + Live Reproducible Bio-AI Blind-Spot Leaderboard  
> **Standing Constraint Respected:** Zero CRISPR real-data analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 1. The Honest Competitive Landscape: Who Eats Our Lunch vs. True White Space

Every Bio-AI interpretability tool (`SQUID`, `SEAM`, `TF-MoDISco-lite`, `CREME`, `SHAP-IQ`) is **self-referential**: it interrogates $\hat f(x)$ or $\nabla_x \hat f(x)$ to ask *"what did the model learn?"* If a foundation model misses non-canonical `GC` donor epistasis, branchpoints, 10.3-bp phasing, or cofactor spacing, gradient/surrogate XAI assigns those features **zero attribution**. Conversely, every benchmark (`DART-Eval`, `TraitGym`, `BEND 2.0`, `ProteinGym`) touches held-out ground truth $y$ but collapses errors into a **single scalar** (AUROC, AUPRC, $R^2$, Spearman $\rho$) that cannot separate biochemical blind spots from link miscalibration, regional genomic confounders, or underpowered saturation ($W \to 0$).

| Tool / Benchmark (2024–2026) | Object Audited | Scale & Coordinate Regime | Formal FWER & Power Certificate? | Where They Beat `WEFT-Audit` |
|---|---|---|---|---|
| **`SQUID`** (*Nat. Mach. Intell.* 2024) & **`SEAM`** (2025/26) | Predictions $\hat f(x)$ / attributions $\nabla \hat f(x)$ | Single locus / local mutant library | No held-out $y$; no cohort FWER | Single-locus biophysical surrogate extraction from $\hat f$ |
| **`TF-MoDISco-lite`** | Attributions $\nabla \hat f(x)$ | Cohort of peaks (unaligned) | Heuristic clustering; no residual $y - \hat f$ | Unaligned motif discovery of what a DNN *already learned* |
| **`CREME`** (*Nat. Genet.* 2024) & **`SHAP-IQ`** (NeurIPS 2024) | Predictions $\hat f(x)$ | Distal 100 kb CREs / single instance | No held-out residual FWER | Multi-scale *in silico* perturbation of $\hat f$ |
| **`DART-Eval`**, **`TraitGym`**, **`BEND 2.0`**, **`ProteinGym`** | Held-out $(y, \hat f)$, **scalar only** | Cohort | Aggregate AUROC/AUPRC/$r$ only | Curated multi-task / clinical variant testbeds |
| **`WEFT-Audit` (Proposed)** | **Held-out residuals $y - \hat f(x)$ & pairwise model contrasts $\ell_B - \ell_A$** | Cohort ($10^3$–$10^7$ sites), **anchored + motif-anchored + spaced-dyad** | **Exact cluster-aware Westfall–Young FWER + Fisher weight $W$ + `MDE_80%` Power Certificates** | **True white space** |

### Two Hostile-Reviewer Attacks We Must Preempt Directly
1. **Unaligned cis-regulatory enhancers (200 bp lentiMPRA / DeepSTARR):** Pure positional $(i, j)$ smears when motifs float freely. **Fix:** Ship both **Anchored Mode** (variants, splice junctions, TSS, PAS, Kozak, dyads, fixed-frame MPSAs) AND **Translation-Invariant Mode** (motif-anchored re-centering + shift-invariant $k$-mer & spaced-dyad residual score scans).
2. **Saturated binary tasks ($W \to 0$):** On easy random genomic decoys, `SpliceAI`/`AlphaGenome` hit AUROC $> 0.995$, collapsing Fisher weight $W$ to ~150–250. **Fix:** Target the **high-residual-information regimes where 2025–2026 FMs genuinely struggle** (continuous MPRA/MPSA/ATAC counts, **variant-effect $\Delta$-predictions**, zero-shot DNALMs like `Evo 2`, and unbiased shared-domain hard decoys) AND print an explicit **Power Certificate (`W`, `eff_n`, `top10_conc`, `MDE_80%`)** on every Audit Card.

---

## 2. Use WEFT As-Is vs. Specialized Engine (`WEFT-Audit`)

### A. What Works As-Is (`weft v1.0.0`)
- 2-bit DNA/RNA packing ($L \le 64$), exact weighted order-1/2/3 nested ANOVA (`hoeffding.rs`), 64-stratum $\hat p$-quantile centering, Bernoulli Fisher weights & Gauss–Newton global-epistasis weights, and $< 5 \times 10^{-9}$ numerical parity.

### B. Six Essential Mathematical & Engineering Upgrades for `WEFT-Audit`

#### 1. Generalized Exact GLM Score Residuals, Overdispersion & Cluster-Aware Permutations
For any model recalibrated on a disjoint calibration split, compute exact canonical score residual $u_i$ and Fisher weight $w_i$:

| Likelihood Family | Target Bio-AI Modalities | Score Residual $u_i$ | Exact Fisher Weight $w_i$ | Overdispersion / Leverage Guard |
|---|---|---|---|---|
| **Gaussian (+ Assay SE $s_i$)** | lentiMPRA, DeepSTARR, MPSA PSI, `DNAcycP2`, DMS | $\frac{y_i - \hat\mu_i}{\hat\sigma^2 + s_i^2}$ | $\frac{1}{\hat\sigma^2 + s_i^2}$ | Uses replicate SE $s_i$; trims leverage $> 1\%$ of $W$ |
| **Bernoulli (Logit)** | Splice hard decoys, TraitGym causal variants, mutation rates | $y_i - \hat p_i$ | $\hat p_i(1 - \hat p_i)$ | Clips $\hat p_i \in [\epsilon, 1-\epsilon]$; reports interior $W_{0.01\text{--}0.99}$ |
| **Poisson (Log link)** | Un-overdispersed single-base counts | $y_i - \hat\mu_i$ | $\hat\mu_i$ | Auto-tests $\hat\phi$; escalates to NB if $\hat\phi > 1.2$ |
| **Negative Binomial (disp. $\alpha$)** | ATAC-seq, DNase, ChIP, CAGE, RNA-seq (`Borzoi`, `Enformer`, `ChromBPNet`) | $\frac{y_i - \hat\mu_i}{1 + \alpha\hat\mu_i}$ | $\frac{\hat\mu_i}{1 + \alpha\hat\mu_i}$ | **Saturates $w_i \to 1/\alpha$ at high counts**, preventing top-10 site collapse! |
| **Binomial / Beta-Binomial** | Allelic imbalance, junction PSI read counts $(k_i, n_i)$, methylation | $\frac{k_i - n_i\hat p_i}{1 + (n_i-1)\rho}$ | $\frac{n_i\hat p_i(1-\hat p_i)}{1 + (n_i-1)\rho}$ | Prevents ultra-deep loci from dominating $W$ |

- **Cluster/Block-Aware Within-Stratum Permutations (`clusters=gene_id/ld_block`):** Permutes across genes, exons, or 1-Mb LD blocks so spatial/LD correlation never inflates FWER.
- **Automated Power Certificate (`MDE_80%`):** Computes the smallest missing single-base $\beta_1$ and pairwise $\beta_2$ / $\text{OR}$ detectable at 80% power, FWER $\le 0.05$.

#### 2. Variant-Effect ($\Delta$-Prediction) Auditing (`weft-audit delta`)
Anchor every variant at $0$, stratify jointly on `(ref>alt class, Δŷ-quantile bin)`, and audit **two distinct failure modes**:
- **Signed residual $u_i = \Delta y_i - \Delta\hat y_i$:** Exposes systematic *directional* misses (e.g., distal eQTL sign flips).
- **Absolute/squared error residual $u_i = |\Delta y_i - \Delta\hat y_i|$:** Exposes *variance/blind-spot pockets* where the model guesses randomly (zero mean signed error, huge squared error).

#### 3. Multi-Word Packing ($L \le 256/512$) + Unaligned Translation-Invariant Mode + Honest Tier-2 Protein Scope
- Extend `pack.rs` to `[u64; 4]` / `[u64; 8]` for 150–250 bp MPRA tiles and $\pm 128\text{ bp}$ windows.
- **Unaligned Enhancer Mode:** (i) Motif-anchored re-centering around JASPAR / TF-MoDISco seqlets; (ii) shift-invariant canonical $k$-mer ($k \le 6$) & spaced-dyad $(m_1, m_2, d)$ ($d \in [0, 50]$ bp) within-stratum weighted residual score scans.
- **Honest Tier-2 Protein Scope:** Order-1 AA/structural-context residual audits on single-mutant ProteinGym DMS + reduced-alphabet (`PhysChem-6/8`) pairwise audits strictly on high-$N$ multi-mutant libraries (see [Adventure 09](09_weft_prot_plm_auditing.md) for deep protein-specific machinery).

#### 4. Automated 4-Way Confounder & Attribution Triage
Automatically decomposes every FWER-significant residual hit (generalizing WEFT v1.0's manual `chr18 A>C` discovery):
1. **Regional Genomic Covariate Proxy (`chr18` test):** Residualizes $\tilde u_i$ against 1-Mb/10-kb GC%, replication timing, mappability, RepeatMasker, Hi-C A/B compartment, and re-runs WEFT — reporting `% of excess explained by regional covariates`.
2. **Zero-Marginal Secondary Structure:** Projects significant $4 \times 4$ $\Delta\theta_{ab}$ onto Watson–Crick (+ G–U for RNA) complementarity and tests for contiguous anti-diagonal stem ladders.
3. **10.3-bp Rotational Chromatin Periodicity:** Weighted harmonic periodogram ($P \in [6, 16]\text{ bp}$) on AT-vs-GC order-1 residuals.
4. **Certified Local Sequence / Epistatic Blind Spot:** Hits surviving all three filters.

#### 5. Closed-Loop Sparse Residual Booster (Proving Practical Value)
Automatically fits a nested-CV ridge-regularized **Sparse Residual Booster** $h_{\text{WEFT}}(x)$ using *only* FWER-flagged blind-spot features on top of the frozen FM's calibrated score ($\hat\eta_{\text{boost}} = \hat\eta_{\text{FM}} + h_{\text{WEFT}}$), reporting held-out **$\Delta\text{LL}$ (bits/site), $\Delta R^2$, $\Delta\text{AUPRC}$**, a **post-boost re-audit**, and per-site hard-negative fine-tuning weights.

#### 6. Multi-Model Head-to-Head Residual Contrast (`dd-audit`)
Recalibrates Models A and B independently on the same calibration split, then computes:
- **`dd-loss`:** Stratified WEFT on pointwise proper-scoring-rule advantage $\Delta\ell_i = \ell(y_i, \hat f_B^{\text{cal}}) - \ell(y_i, \hat f_A^{\text{cal}})$ (pinpointing *where* Model A beats Model B).
- **`dd-resid`:** Synchronized permutations (identical index $\pi^{(r)}$ for A and B within joint difficulty strata) on dispersion-normalized score contrasts $\Delta T_S = \tilde F_S^{(B)} - \tilde F_S^{(A)}$.

---

## 3. Concrete Public Validation Datasets & Model Targets

| Domain | Open Models to Audit | Held-Out Public Datasets | Mode & Likelihood | Key Blind Spots to Test |
|---|---|---|---|---|
| **1. RNA Splicing** *(Flagship)* | `SpliceAI-10k`, `Pangolin`, `Borzoi`, `AlphaGenome`, `MaxEntScan` | GENCODE hard decoys (`chr3/5/7/9`, cal `chr1`); Wong *BRCA2* ex17 MPSA; Rosenberg 2015 MPSA (~265k); Cheung **MFASS** (~27k); GTEx sQTLs & ClinVar | Anchored junction/variant ($L=40\text{--}100$); Bernoulli, Gaussian/Beta-Binomial, $\Delta$-audit | Non-canonical `GC` donors; $+4..+6$ U1 epistasis; branchpoints; `Pangolin` vs `SpliceAI` `dd-audit`; local RNA structure masking |
| **2. Cis-Reg & Variants** *(Flagship)* | `Borzoi`, `Enformer`, `ChromBPNet`, `Malinois`, `DeepSTARR`, `Evo 2` (7B/40B), `NT-v2` | **Agarwal 2025 *Nature*** lentiMPRA (~200k cCREs); **Gosai 2024 *Nature*** MPRA (776k); **DeepSTARR**; **TraitGym** (OMIM/UKBB/eQTLs); ENCODE ATAC/CAGE | Variant $\Delta$-audit; `+1` TSS anchored; motif-anchored + spaced-dyad (200 bp); NB GLM (counts) | Distal eQTL sign flips; `ChromBPNet` vs `Enformer` Tn5/syntax `dd-audit`; cofactor spacing & flank shape; `Evo 2` zero-shot misses |
| **3. Germline & Somatic Mutation** | `Roulette v5.2`, `MuRaL-snv/indel`, `Baymer`, `Evo 2` (zero-shot NLL) | 1000G 30× / gnomAD v4 rare singletons on held-out even chroms (`chr18, 20, 22, 2`); non-PCAWG WGS | Anchored ($L=20\text{--}150$); Bernoulli + Regional Covariate Triage | `MuRaL` (seq-only CNN) vs `Roulette` `dd-audit`; whether `Evo 2` NLL misses CpG methylation & megabase GC like `Baymer` |
| **4. Chromatin Mechanics** | `DNAcycP2`, `nuCpos`, `Evo 2` | Brogaard 2012 (yeast) & Voong 2016 (mESC) chemical dyads; held-out Loop-seq | Anchored dyad ($L=147$); Gaussian/NB + Periodogram Triage | 10.3-bp rotational phasing residuals; long-range bendability phase drift |
| **5. RNA & Proteins** *(Tier-2)* | `RiNALMo` (650M), `ESM-3` | Sample 2019 5'UTR MPRA (~280k); Griesemer 3'UTR MPRA; ProteinGym DMS | RNA anchored + WC/GU triage; Protein order-1 + `PhysChem-6` multi-mutant | uAUG/TIS RNA stem masking; `ESM-3` MSA-depth / buried-charge / proline residuals |

---

## 4. Go-Mega-Nuts Deliverables

1. **`weft-audit` (`pip install weft-audit`):** 3-line Python API wrapping `weft-core` (`weft_audit.audit(...)` and `weft_audit.contrast(...)`) emitting standardized JSON/HTML **Model Audit Cards** embeddable directly into HuggingFace Model Cards.
2. **Flagship Paper:** *"The Blind-Spot Atlas of Genomic Foundation Models: Calibrated Residual Auditing and Power Certificates Across Sequence-to-Function AI"* (*Nature Methods* / *Nature Machine Intelligence* + *NeurIPS Datasets & Benchmarks* companion) — auditing 10–12 flagship open models with the **Genomic FM Blind-Spot Matrix**.
3. **Live Reproducible Blind-Spot Leaderboard:** Static CI-verified leaderboard (GitHub Pages / HF Space) with cryptographically hashed test splits and automated head-to-head `dd-audit` diffs.

---

## 5. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0 — 5 Hostile Real-Genome Null Suites (All Must Pass FWER $\le 0.05$, $\lambda \in [0.95, 1.08]$):**
  1. Miscalibrated-link null across all 5 GLM families;
  2. Overdispersed ENCODE ATAC/CAGE NB count null (**oracle-fail check:** naive Poisson / Wald $z$ MUST fail with FWER $> 0.50$!);
  3. LD/gene-clustered real-genome null (**oracle-fail check:** naive i.i.d. perm MUST fail!);
  4. Refit-variance $1 + n_{\text{test}}/n_{\text{train}}$ bootstrap null;
  5. Correlated-model ($\rho = 0.85$) paired `dd-audit` null.
- **Days 1–2 — 4-Domain Real-Data Smoke Panel (Dev Split Only):**
  1. `SpliceAI-10k` vs `Pangolin` (Wong + MFASS dev);
  2. `Borzoi` vs `Enformer` (Agarwal lentiMPRA + TraitGym/eQTL dev);
  3. `MuRaL-snv` / `Evo 2 7B` vs `Roulette v5.2` (`chr22`/`chr18` dev);
  4. `DNAcycP2` on Brogaard/Voong chemical dyads dev.
  - **Exit Gate:** $\ge 3/4$ domains yield biologically interpretable, tight-`MDE_80%` blind spots with statistically significant held-out Sparse Booster gains.
- **Days 3–5:** Build `weft-core` + PyO3 `weft-audit` strictly in passing domains; freeze and run **once** on locked held-out chromosomes/assays.

### Hard Kill Criteria
1. **Calibration Kill:** If NB/Beta-Binomial or cluster-aware permutations exceed FWER $0.08$ on real exchangeable genomic nulls $\implies$ **STOP** (never ship an uncalibrated auditor).
2. **Saturation / No-Signal Kill:** If modern FMs (`Borzoi`, `ChromBPNet`, `Pangolin`, `Evo 2`) leave zero FWER-significant anchored or spaced-dyad residuals across *both* quantitative MPRA/MPSA and variant-$\Delta$ benchmarks despite $W \ge 2,000$ (or $>90\%$ collapse into trivial regional GC) $\implies$ **KILL the "Blind-Spot Atlas" framing**.
3. **Practical-Significance Kill (Booster Gate):** If FWER-flagged local misses yield held-out Sparse Booster gains $\Delta R^2 < 0.005$ and $\Delta\text{LL} < 0.002$ bits/site across all 4 Tier-1 domains $\implies$ **KILL standalone spin-off** (keep as a minor utility inside WEFT).

---

## 6. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Feasibility** | **8.5 / 10** | Direct extension of WEFT v1.0's verified Rust/ANOVA core; all Tier-1 models & datasets are public; 2–3 weeks of clean Rust+PyO3 engineering. |
| **Novelty** | **9.0 / 10** | Glaring white space in 2026 Bio-AI: cohort-scale FWER residual completeness + Fisher Power Certificates + automated confounder triage + paired `dd-audit` has zero direct competitor. |
| **Impact** | **9.0 / 10** | Peak timing in 2026 with `AlphaGenome 2`/`Evo 2`/`Borzoi`/`ChromBPNet` competing heavily; `pip install weft-audit` has genuine community-standard potential. |
| **Rigor Risk** *(higher = safer)* | **6.5 / 10** | Real hazards in NB overdispersion, LD/gene clustering, unaligned enhancer smearing, and saturated binary tasks—all directly fenced by Day-0 nulls and `MDE_80%` certificates. |
| **OVERALL SCORE** | **8.7 / 10** | **STRONG GO — Dedicated Python-First Repo (`weft-audit`) built on shared `weft-core`.** |
