# Adventure 09 — `WEFT-Prot` / `WEFT-Immuno`: Higher-Alphabet WEFT for Protein DMS Epistasis, PLM Residual Auditing & Adaptive Immune Repertoires

> **Overall Moonshot Score: 7.0 / 10 (Conditional Tier-2 — Defer Behind Stronger Native $A=4$ DNA/RNA Tracks)**  
> **Sub-Track Split:** **`WEFT-Prot` (3-Floor Global-Epistasis-Controlled PLM Residual Auditing): 7.5 / 10** · **`WEFT-Immuno` (Natural OAS/CoV-AbDab/VDJdb Repertoire `dd`): 5.5 / 10**  
> **Standing Constraint Respected:** Zero CRISPR/Cas protein-engineering analyses; `docs/DEV_INSIGHTS.md` rigor gates enforced.

---

## 1. The Honest Competitive Landscape (2024–2026)

Because WEFT tests each position pair $(i, j)$ **marginally** (conditioned on 1-way marginals and discrete strata $S$, *not* all other $L-2$ sites), the competitive boundary on proteins is razor-sharp:

| Competitor Class (2024–2026 SOTA) | Representative Tools | Where They Eat Our Lunch (DO NOT COMPETE) | Where True White Space Survives |
|---|---|---|---|
| **DCA / Global Potts Models** | `EVcouplings`, `plmDCA`, `adabmDCA` (2024 GPU), `GREMLIN` | **Single-MSA 3D contact prediction.** Marginal pairwise tests cannot separate direct contacts ($i\text{–}j$) from transitive chains ($i\text{–}k\text{–}j$). Never compete on evolutionary MSAs! | Exact two-condition stratified `dd` & finite-sample FWER (subtracting regularized Potts $\hat J^{(1)}_{ij} - \hat J^{(0)}_{ij}$ has no FWER calibration). |
| **Biophysical DMS Maps** | **`MoCHI`** (Faure & Lehner, *Genome Biol* 2024), `MAVE-NN`, `vcregression` | Fitting full generative $\Delta G$ genotype–phenotype maps from scratch (predicting unseen multi-mutants). | Fast (<5 s CPU) **FWER-calibrated residual auditing of *external* black-box PLMs** with explicit biophysical channel attribution (`MoCHI` trains non-convex GPU NNs without exact max-$T$ FWER; `vcregression` gives global order fractions, not contact maps). |
| **Protein & Antibody LMs** | `ESM-2`, `ESM-3`, `SaProt`, `ThermoMPNN`, `AbLang2` (2024), `AntiBERTy`, `IgLM` | Zero-shot ranking, structure-conditioned design, generative sampling. | **They are the *audit targets*!** 2024–26 benchmarks (Dieckhaus & Kuhlman on Tsuboyama double mutants; ProteinGym-MM; FLAb2) show PLMs systematically fail on double-mutant specific epistasis and germline bias—currently summarized only by coarse Spearman $\rho$. |
| **Immune Repertoire ML** | `soNNia`, `immuneML` (2024/25), `GLIPH2`, `TCRdist3`, `Immcantation` | Repertoire classification, $P_{\text{gen}}/P_{\text{post}}$ selection, contiguous CDR3 motif clustering. | Exact `(V, J, L_CDR3, SHM_bin)`-stratified long-range pairwise coupling (`soNNia` linear is additive; deep NN is uncalibrated; `GLIPH2` is contiguous-only) — **but heavily constrained by stratum fragmentation & batch hazards**. |

---

## 2. Mathematical Redesign Under the Hood: Solving the $20 \times 20 = 400$-Cell Wall

Naive $20 \times 20$ IPF (361 df) fails simultaneously via structural zeros ($>75\%$ cells have $E_{ab} < 1$), heterogeneous effective df across conserved vs. variable sites, $\sim 6.3\times$ $\sqrt{\text{df}}$ power dilution, and **strictly DOA $20^3 = 8,000$-cell (6,859 df) order-3 tables** (order-3 is permitted ONLY for binary/low-arity DMS like Phillips CR9114 $2^{16}$ or $A \le 6$ reduced alphabets).

### The 4-Pillar `weft-prot` Rust Redesign
1. **Biophysical Reduced Alphabets (`PhysChem-8` / `Charge-6`) with 3-Plane Bit-Sliced `_pext_u64`:**
   - Do *not* use Dayhoff-6 blindly (it lumps acidic `D,E` with neutral `N,Q`, blurring salt bridges!).
   - **`PhysChem-8` ($A = 8$, $8^2 = 64$ cells, 49 df, 3 bits):** `{D,E}`, `{K,R,H}`, `{F,W,Y}`, `{I,L,V,M}`, `{S,T,N,Q}`, `{A,G}`, `{P}`, `{C}`.
   - Stored as 3 bitboards per 64-position word (`plane0/1/2: u64`, supporting $L \le 256$ including paired $V_H + V_L$!). Microsecond exact $2 \times 64$ IPF in L1 cache.
2. **Exact Biophysical Bilinear / Low-Rank Interaction Projections (1–9 df, Maximum Power):**
   - Targeted 1-df channels: **charge product** $q_i q_j$ (salt bridges), **hydrophobicity** $h_i h_j$ (core packing / aggregation patches), **steric volume** $v_i v_j$ (knobs-into-holes), and **cation–$\pi$**; plus an omnibus **$d = 3$ Atchley/Kidera basis ($d^2 = 9\text{ df}$ — identical df to DNA $4 \times 4$!)**.
   - Computed across all $\binom{L}{2}$ pairs simultaneously via a single SIMD/BLAS Gram multiply in milliseconds, calibrated by exact within-stratum Westfall–Young max-$T$.
3. **Sparse Regularized `Ridge-20AA` Score Test (SKAT-ANOVA) + Mandatory Cross-Pair Studentization:**
   - Permutation-invariant active-support compression ($c_{\min} = 5\text{–}10$, pooling rare residues into `OTHER`), paired with an $L_2$-damped variance-component quadratic form:
     $$Q_{ij} = \sum_{a=1}^{m_i}\sum_{b=1}^{m_j} \frac{1}{\hat p_{i,a}\hat p_{j,b} + \lambda}\left(\sum_{n=1}^N w_n u_n\,\tilde{\mathbf{1}}_{i,a}(x_n)\tilde{\mathbf{1}}_{j,b}(x_n)\right)^2$$
     (eliminating HASTUR's small-count Wald pathology!) and **cross-pair studentization** $Z_{ij} = (Q_{ij} - \hat\mu_{0,ij})/\hat\sigma_{0,ij}$ so high-entropy CDR3 pairs don't drown out conserved framework/interface pairs.
4. **Solving the Two Deepest Domain-Specific Confounders:**
   - **In PLM Residual Auditing — The Global-Epistasis (Folding-Sigmoid Curvature) Trap:** If a PLM has imperfect *additive* weights ($\hat\phi = \phi - \delta$) under a nonlinear folding sigmoid $y = g(\phi)$, even **100% additive biophysics** leaks $g''(\hat\phi)\delta_i\delta_j$ into pairwise residuals!
     - **Fix — Strictly Nested 3-Floor Biophysical Skyscraper:**
       - *Floor 1:* Monotone 1D link recalibration $\hat g_1(\text{PLM}(x))$;
       - *Floor 2:* Additive site/germline bias isolation $\hat g_2(\alpha\cdot\text{PLM}(x) + \sum_i \delta_i(x_i))$ on a calibration fold;
       - *Floor 3:* Held-out specific-epistasis audit of $u_n = y_n - \hat g_2(\cdot)$, stratified strictly on `$(\hat y\text{-quantile bin}, \text{mutation\_count})$`!
   - **In Immune Repertoires — The Four-Headed Confounder Monster:** Mandatory clonotype collapsing (`Immcantation`/`Change-O`) + dynamic `u32` strata (`S <= 65,536`) keyed on **`(V_allele, J_gene, L_CDR3, SHM_bin)`** — adding **`SHM_bin`** is critical because mixing 0-SHM and 15-SHM clones creates massive Simpson's-paradox correlation across every pair of mutable positions!

---

## 3. Concrete Public Validation Datasets (Zero CRISPR)

### A. Flagship Core (`WEFT-Prot` — PLM Residual Auditing & Combinatorial Antibody DMS)
- **Olson et al. 2014 GB1** ($L=55$, 536,962 double mutants; PDB `2GI9` 3D contact oracle) & **Wu et al. 2016 GB1** ($20^4$, 149k variants — zero-sparsity alphabet-loss oracle).
- **Tsuboyama et al. 2023 (*Nature*) Mega-Scale Folding Stability** (~776k $\Delta G$ variants across 65 natural domains; Dieckhaus & Kuhlman 2024/25 double-mutant benchmark) — flagship audit of **`ESM-2`, `ESM-3`, `SaProt`, `ThermoMPNN`**.
- **ProteinGym-MM** (69 multi-mutant assays, incl. **Sarkisyan avGFP** sigmoid stress test, **AAV2**, **Faure GRB2-SH3 / PSD95-PDZ3 ddPCA** head-to-head vs. `MoCHI`).
- **Phillips et al. 2021 (*eLife*) CR9114 ($2^{16}=65{,}536$) & CR6261 ($2^{11}$):** Binary germline-to-mature bnAbs (zero 400-cell wall!) auditing **`AbLang2` / `AntiBERTy` / `ESM-3`**.
- **Makowski et al. 2022 (*Nat Commun*) Emibetuzumab:** Dual-trait combinatorial CDR library (**Target Affinity vs. Polyreactivity**) — textbook developability `dd` showcase!
- **Mason et al. 2021 Trastuzumab CDRH3** (~40k–50k multi-mutants). *(Note: Jain et al. 2017 clinical mAbs $N \approx 137\text{–}240$ is strictly too small for pairwise discovery — transfer-test only!)*

### B. Exploratory Secondary (`WEFT-Immuno` — High Confounder Risk)
- **Observed Antibody Space (OAS):** Mandatory Day-0 within-donor & cross-donor healthy-vs-healthy null oracle + within-donor Naive-vs-Memory & paired $V_H\text{–}V_L$ contrasts.
- **CoV-AbDab (~13k) & VDJdb:** Stress-tested for `(V, J, L_CDR3, SHM_bin)` stratum fragmentation against `soNNia` & `GLIPH2`.

---

## 4. Day-0 to Day-5 Validation Gates & Hard Kill Criteria

- **Day 0 (Two Adversarial Null Panels — Naive Methods MUST Fail Both!):**
  1. *Global-Epistasis Trap Null:* Strictly additive $\phi(x)$ + folding sigmoid + noisy additive PLM. Naive audit MUST fail (FWER $\ge 0.50$); **3-Floor `WEFT-Prot` MUST hold FWER $\le 0.05$**.
  2. *OAS Real-Repertoire Null:* Uncollapsed OAS MUST fail (FWER $\ge 0.80$); clonotype-collapsed + `(V, J, L_CDR3, SHM_bin)`-stratified within-donor OAS MUST hold FWER $\le 0.05$.
- **Days 1–2 (Real-Data Smoke Panel):** (1) Olson GB1 contact Precision@$L/5$ vs. `MoCHI` & `plmDCA`; (2) 10 dev Tsuboyama domains + Phillips CR9114 auditing `ESM-2`/`ThermoMPNN`/`AbLang2`; (3) within-donor OAS Naive-vs-Memory & VDJdb Flu M1 vs. `soNNia`.
- **Hard Kill Criteria:**
  - **Kill Gate A:** Floor-3 fails FWER $\le 0.08$ on additive-plus-sigmoid null OR loses $>50\%$ power on planted contacts $\implies$ **KILL `WEFT-Prot`**.
  - **Kill Gate B:** `PhysChem-8 + Bilinear + Ridge-20AA` gets $<80\%$ of `MoCHI`'s 3D-contact Precision@$L/5$ on GB1/Tsuboyama OR Floor-3 PLM residuals show $<3\times$ 3D-contact enrichment $\implies$ **KILL `WEFT-Prot`**.
  - **Kill Gate C:** Within-donor OAS exceeds FWER $0.10$ OR yields zero non-contiguous ($|i-j| > 2$) differential pairs beyond `soNNia`/k-mers $\implies$ **KILL natural repertoire `dd`** immediately.

---

## 5. Honest Scorecard & Repo Verdict

| Dimension | Score | Rationale |
|---|---:|---|
| **Feasibility** | **6.5 / 10** | Rust code is clean, but clearing both the global-epistasis sigmoid trap and OAS repertoire confounding without killing power is genuinely hard. |
| **Novelty** | **7.5 / 10** | 3-floor FWER-calibrated PLM residual auditing (`ESM-3`/`SaProt`/`AbLang2`/`ThermoMPNN`) with biophysical channels is an unoccupied niche. |
| **Impact** | **8.0 / 10** | High academic + biotech appeal *if* Day-1/2 gates pass. |
| **Rigor Risk** *(higher = safer)* | **3.5 / 10** *(HIGHEST risk of all 9 tracks!)* | Four lethal traps: 361-df sparsity, MSA transitive chains, sigmoid global-epistasis leakage, and V/J+clonality+SHM+donor confounding. |
| **OVERALL SCORE** | **7.0 / 10** | **DEFER TO TIER-2 (`WEFT-Prot` 7.5 / `WEFT-Immuno` 5.5) — Prioritize Native $A=4$ Tracks First; Spin Off Only If Day 0–2 Gates A & B Clear.** |
