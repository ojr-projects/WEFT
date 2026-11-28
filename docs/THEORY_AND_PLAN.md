# WEFT: Unified Theory, Novelty Audit, and Day-0 Plan

> **Purpose.** Spawn document for a new unified repository combining the salvageable mathematical and engineering cores of **Comsequent** (`v1.0-freeze`; see `docs/SALVAGE_AND_PIVOT_comsequent.md`) and **HASTUR** (`F2`; see `theory/THEORY.md`). Follows `docs/DEV_INSIGHTS.md` strictly: novelty audit and hostile-review pass first, mechanistic theory second, explicit benchmarks and kill criteria before writing production code.
>
> **Claim labels:** *Theorem/Proposition* (mathematical proof/identity), *Derivation* (argued here), *Prior Art* (published literature), *Prediction* (to be registered and tested), *Kill Criterion* (hard stop/pivot rule).
>
> **Status:** Day-0 design & novelty check (2026-11-28). No code written yet.

---

## 0. Executive Summary (One Page)

1. **Why unify Comsequent and HASTUR.** Both projects failed to beat established tools (STREME, HOMER, Nanomotif) on unaligned single-PWM motif discovery—for the same underlying reason: TF binding is mostly unaligned, graded, and order-1 additive, a near-saturated regime where composition drift dominates. Yet the surviving pieces of the two repos are **mathematically dual**:
   - **Comsequent** contributes anchored common-window counting (exact denominator $N$, zero sliding-window overlap inflation, $\lambda = 1$), $2 \times 2$ factorial difference-in-differences (`dd`) contrasts, full $4^k$ shape-table IPF I-projection / Amari per-order KL theory, and order-wise Empirical Bayes shrinkage.
   - **HASTUR** contributes the Rust PEXT bit-extract counting core, Hoeffding/Walsh–Hadamard $L^2(Q)$ linear ANOVA via $4 \times 4$ mode products, higher-order double-centred Markov contrasts, and additive Westfall–Young permutation max-$T$ calibration.
   Together, they form **one unified statistical primitive**: Amari's dual $(\eta, \theta)$ orthogonal decomposition of anchored DNA/RNA sequence tensors, calibrated by stratified permutation max-$T$.

2. **The multiplicity shift that changes everything.** Unaligned HASTUR tested $563{,}200$ binary cells ($k=5, w=13$), requiring extreme-tail accuracy at $p \approx 10^{-8}$. Switching to **anchored $4^k$ categorical shape tables** over a $\pm 15\text{ bp}$ window ($30$ flanking positions) collapses the search space by $\sim 1{,}000\times$:
   - **Order 1 (main effects):** $30$ shapes ($3$ df each);
   - **Order 2 (all gapped pairs):** $\binom{30}{2} = \mathbf{435}$ shapes ($9$ df each, $16$ cells/table);
   - **Order 3 (all gapped triples):** $\binom{30}{3} = \mathbf{4{,}060}$ shapes ($27$ df each, $64$ cells/table).
   Pooling all 4 nucleotides per position into a single $4^k$ shape test captures **zero-marginal structural covariation** (such as Watson–Crick hairpin base pairs `A-T`/`T-A`/`C-G`/`G-C`) in one 9-df test, makes exact IPF take microseconds per shape, and allows **$R = 1{,}000\text{–}5{,}000$ stratified permutations** in seconds—eliminating HASTUR's E6 deep-tail Gumbel failure.

3. **Novelty check verdict (genuine white space, with one key ancestor).**
   - Our **closest methodological ancestor** is **`mutation_motif`** (Zhu, Neeman, Yap & Huttley 2017, *Genetics*), which applied log-linear interaction models to flanking bases around point mutations—but fitted a single joint contingency table, hitting a hard wall at **$\pm 2\text{ bp}$ (5-mers)** (forcing their 2020 follow-up into black-box ML).
   - Every other incumbent hits a structural wall: **SigProfiler (SBS96/SBS1536)**, **Baymer**, **kmerPaPa**, and **Aggarwala/Carlson** stop at contiguous 3–9-mers; **pmsignature** assumes positional independence (order-1); **Buisson/Langenbucher** require hypothesis-driven hairpin folding (`RNAfold`); **MaxEntScan** uses a fixed 9-nt constraint set with no discovery or factorial mode; **Zhou & McCandlish (`vcregression`)** outputs global variance-by-order without position-resolved FWER maps; **SQUID / SHAP-IQ** operate per-locus rather than as a cohort-scale calibrated **residual completeness audit**.
   - **Nobody** combines: (i) exhaustive anchored $4^k$ shape-table IPF + Hoeffding decomposition across $\pm 15\text{–}25\text{ bp}$, (ii) $2 \times 2$ factorial `dd` interaction maps, (iii) continuous **model-residual auditing** ($r_i = y_i - \hat f(x_i)$), and (iv) stratified Westfall–Young permutation max-$T$ calibration in seconds.

4. **One vision, one paper.**
   - **Flagship (Discovery + Oracle):** *Higher-Order & Structural Somatic/Germline Mutational Contexts Beyond SBS96* — positive control recovering APOBEC3A DNA hairpin stem covariation $(-4,+1), (-5,+2), (-6,+3)$ *de novo without folding*; factorial `dd` contrasting APOBEC3A vs. APOBEC3B and MMR− vs. MMR+; plus a **locked pan-cancer discovery scan** across major mutational signatures (PCAWG/TCGA) to uncover unreported extended, gapped, or structural mutational interactions.
   - **Track 2 (Continuous Dual — Model Residual Auditing):** Auditing held-out prediction residuals $r_i = y_i - \hat f(x_i)$ of SOTA mutation-rate (`Baymer`, `Roulette`, `MuRaL`) and splicing (`MaxEntScan`, `SpliceAI`) models to measure exactly what higher-order/non-local sequence structure they capture vs. miss.
   - **Track 3 (Orthogonal Domain — RNA Splicing Epistasis):** Anchored 5'SS (`GT`) / 3'SS (`AG`) and differential splicing MPRAs (Wong et al. 2018 + drug/RBP perturbation libraries), benchmarked against `MaxEntScan` and `vcregression`.

5. **Day-1 falsification gate (before building Rust).** Build a ~150-line Python prototype and run (i) real-genome null calibration on locally trinucleotide-matched unmutated `C` splits (gate: FWER $\le 0.05$, $\lambda \approx 1.0$, while unmatched naive background *fails* as oracle), and (ii) APOBEC3A positive control (gate: exact stem anti-diagonal $(-4,+1), (-5,+2), (-6,+3)$ at FWER $\ll 0.01$ with near-zero order-1 marginal at stem bases).

---

## 1. Novelty Check & Competitive Landscape

Before writing any code, we audited the literature across all three target domains (somatic/germline mutation contexts, splicing epistasis, and deep-model interaction auditing) to confirm we are not re-inventing existing methods and to fix our benchmark comparators from Day 0.

### 1.1 Track 1: Somatic & Germline Mutational Sequence Contexts

| Method / Paper | What it computes | Span & Order | Calibration & Drift Control | Exact Structural Limitation (Our White Space) | Benchmark Role |
|---|---|---|---|---|---|
| **`mutation_motif`** (Zhu, Neeman, Yap & Huttley 2017, *Genetics*) | Log-linear models of flanking bases around point mutations; tests orders 1–4 | **Hard-capped at $\pm 2\text{ bp}$ (5-mer)** | Analytic $\chi^2$ / $G^2$ against local matched controls | Fits a *single joint $4^{2f}$ contingency table*—exponentially impossible beyond $\pm 2\text{ bp}$. Cannot see APOBEC3A hairpins ($\pm 4\text{–}8\text{ bp}$), polymerase footprints, or phasing. No factorial `dd` or max-$T$. | **Primary methodological ancestor & direct comparator on $\pm 2\text{ bp}$** |
| **Zhu, Ong & Huttley** (2020, *Genetics*); **Nov et al.** (2022/23, *Biochemistry*) | ML classifiers on wider flanking features to bypass `mutation_motif`'s window wall | Wider flanks, black-box | Cross-validation accuracy | Abandoned exact log-linear interaction tests for ML classification; loses explicit per-pair/per-triple interaction maps and Amari order decomposition. | Context citation |
| **`pmsignature`** (Shiraishi et al. 2015, *PLOS Genet*) | Extended-context mutational signature NMF (up to 5–9-mers) | Extended, **Order 1 only** | Parametric mixture | Assumes **complete positional independence** of flanking bases. Structurally 100% blind to all pairwise/higher-order interactions (e.g., hairpins, CpG×flank epistasis). | Order-1 baseline comparator |
| **`SigProfilerExtractor` (SBS96 / SBS1536)** & **`SigProfilerSimulator`** (Alexandrov lab; PCAWG 2020) | NMF on contiguous 3-mer (96) or 5-mer (1,536) mutation catalogs | Contiguous $\pm 1$ or $\pm 2\text{ bp}$ | Monte Carlo simulator | Contiguous channels only; explodes beyond 5-mers; conflates main effects with higher-order interactions. | Field-standard reference |
| **`TensorSignatures`** (Vöhringer et al. 2021, *Nat Commun*) | Tensor factorization of SBS96 × strand × replication × genomic state across PCAWG | $\pm 1\text{ bp}$ × covariates | Negative binomial likelihood | Decomposes *genomic-covariate* interactions with trinucleotides, not non-local *base-to-base* sequence interactions. | Context citation |
| **`MutPanning`** (Dietlein et al. 2020, *Nat Genet*) | Driver-gene discovery using unusual extended nucleotide contexts | Extended contiguous contexts | Empirical context model | Focuses on gene-level driver excess rather than discovering non-local base-pair interactions or structural motifs. | Context citation |
| **Aggarwala & Voight** (2016, *Nat Genet*); **Carlson et al.** (2018, *Nat Commun*) | Empirical germline 7-mer substitution-rate tables | Contiguous 7-mers ($\pm 3\text{ bp}$) | Empirical counts | Contiguous 7-mers suffer sparsity at 9-mers+; cannot pool zero-marginal non-local covariation across $\pm 15\text{ bp}$. | Prior art baseline |
| **`Baymer`** (Adams et al. 2023, *PLOS Genet*) | Regularized Bayesian hierarchical tree model of 9-mer polymorphism rates | Contiguous up to 9-mers ($\pm 4\text{ bp}$) | MCMC posterior shrinkage | Contiguous tree up to $\pm 4\text{ bp}$; no gapped/non-local interaction discovery, no factorial `dd`, no FWER interaction map. | **Direct comparator & Track 2 residual-audit target** |
| **`kmerPaPa`** (Besenbacher & Kong 2022, *Nat Commun*) | IUPAC pattern partitioning of contiguous $k$-mers for SNV/indel rates | Contiguous $k$-mers | Cross-validated partition | Groups contiguous words by IUPAC similarity; cannot express zero-marginal pairwise covariation (`A-T`/`C-G`). | Prior art comparator |
| **`Roulette`** (Seplyarskiy et al. 2023, *Nat Genet*) & **`MuRaL`** (Fang et al. 2022–2025) | Genome-wide base-resolution germline mutation-rate predictors (statistical / deep CNN) | Extended window (CNN / features) | Held-out likelihood | Black-box / predictive models—do not output calibrated higher-order interaction maps or factorial condition contrasts. | **Track 2 residual-audit targets** |
| **APOBEC3A Hairpin Studies** (Buisson et al. 2019, *Science*; Langenbucher et al. 2021, *Nat Commun*; Mas-Ponte & Supek 2020) | Hypothesis-driven DNA hairpin/inverted-repeat scanning (`RNAfold` / stem-loop rules) | Stem-loops around `C` | Binomial / permutation on predicted stems | **Hypothesis-driven:** requires knowing *in advance* to search for Watson–Crick hairpins. Cannot discover arbitrary non-local gapped contexts, non-canonical structural couplings, or systematic pan-signature interaction maps. | **Day-1 positive control (oracle)** |

### 1.2 Track 2: RNA Splicing Epistasis & Anchored Cis-Regulatory Grammar

| Method / Paper | What it computes | Span & Order | Exact Structural Limitation | Benchmark Role |
|---|---|---|---|---|
| **`MaxEntScan`** (Yeo & Burge 2004, *J Comput Biol*) | Maximum-entropy (IPF) model of 9-nt 5'SS (`GT`) and 23-nt 3'SS (`AG`) | Fixed 9-nt / 23-nt, hand-picked subsets | No exhaustive interaction discovery over wider flanks ($\pm 20\text{ bp}$), no FWER-calibrated contact maps, no $2 \times 2$ factorial condition shifts (drug/RBP/tissue). | **Direct comparator & residual-audit target** |
| **Wong, Kinney & Krainer** (2018, *Mol Cell*) & **`MAVE-NN`** (Tareen et al. 2022, *Genome Biol*) | Exhaustive MPSA of all $32{,}768$ 5'SS (`NNN/GYNNNN`); additive/pairwise biophysical G-P maps | Fixed 9-nt library | Fits parametric G-P maps on combinatorial libraries; not a genome-scale FWER-calibrated higher-order scanner or factorial contrast tool. | **Gold-standard quantitative benchmark dataset** |
| **Zhou, Wong, Chen & McCandlish** (2022, *PNAS*, `vcregression`) | Empirical-Bayes variance-component regression across interaction orders (1..8) by Hamming distance | Fixed 9-nt library | Estimates **global** variance by order aggregated across all positions—does *not* identify which specific offset pairs $(i,j)$ or triples $(i,j,k)$ drive epistasis with FWER control, nor does it handle sparse genomic cohorts. | **Direct comparator on per-order $R^2$ spectrum** |
| **`SpliceAI`** (Jaganathan et al. 2019) / **`Pangolin`** (Zeng & Li 2022) | Deep residual CNNs predicting splice-site usage from 10 kb sequence | 10 kb, black-box | No calibrated decomposition of what local/gapped interactions remain unexplained in held-out residuals. | **Track 2 residual-audit target** |

### 1.3 Track 3: Deep-Model Interaction Decomposition & Auditing

| Method / Paper | What it computes | Exact Structural Limitation | Benchmark Role |
|---|---|---|---|
| **`SQUID`** (Seitz, McCandlish, Kinney & Koo 2024, *Nat Mach Intell*) & **`SEAM`** (2025) | Local MAVE-NN additive/pairwise surrogate over $>10^5$ *in silico* mutations of **one** locus | Explains what a model learned at a single locus; expensive per locus; does **not** audit held-out prediction **residuals** ($y - \hat f(x)$) at cohort scale with FWER control. | Context & comparison |
| **`SHAP-IQ`** (Fumagalli et al. 2023/2024, *NeurIPS*) | Sampling approximation of any-order Shapley/Harsanyi interactions for one instance | Instance-level sampling; not built for cohort-scale anchored DNA tensors, composition-free nulls, or FWER residual auditing. | Prior art (game-theoretic link) |
| **`TF-MoDISco`** (Shrikumar et al. 2018) / **`F-MoDA`** (Yaish et al. 2025) | Clusters high-attribution seqlets into additive CWMs | Uncalibrated (no FWER $p$-values), misses zero-marginal pairwise interactions, audits *predictions* rather than *residuals*. | Context citation |

### 1.4 Honest Novelty Verdict (Hostile-Review Check)

- **What is NOT novel (do not claim):**
  - Log-linear modeling of mutation flanks per se (`mutation_motif`, Zhu et al. 2017);
  - IPF on 5'SS sequences per se (`MaxEntScan`, Yeo & Burge 2004);
  - Existence of APOBEC3A DNA hairpins (`Buisson et al. 2019`, `Langenbucher et al. 2021`);
  - Global Walsh–Hadamard / variance-component epistasis on 5'SS MPRAs (`Zhou & McCandlish 2022`).
- **What IS genuinely novel and defensible:**
  1. **Breaking the $\pm 2\text{ bp}$ joint-table wall of `mutation_motif` and the contiguous-$k$-mer wall of `Baymer`/`SigProfiler`:** Exhaustive anchored sparse $4^k$ shape-table IPF + Hoeffding decomposition over $\pm 15\text{–}25\text{ bp}$ (orders $k=1,2,3$) in a single PEXT pass—discovering non-local, zero-marginal structural interactions (hairpins, stems, phasing, active-site contacts) **model-free, without folding priors**.
  2. **Unified Amari $(\eta, \theta)$ Dual Engine:** Handling *both* discrete genomic events (IPF I-projection, Amari per-order KL, $2 \times 2$ factorial `dd`) *and* continuous functional outcomes / deep-model residuals (exact $Q$-orthonormal Hoeffding / Walsh–Hadamard mode products) on the exact same counted $4^k$ tensor.
  3. **Stratified Additive Westfall–Young Max-$T$ Calibration on Real Genomes:** Exact FWER control across all shapes and orders within trinucleotide $\times$ local-bin strata ($R \ge 1{,}000$ permutations in seconds), paired with order-wise Empirical Bayes effect-size ranking.
  4. **Two genuinely new empirical deliverables:** (a) a **systematic, FWER-calibrated pan-cancer atlas of extended & higher-order somatic mutational interactions beyond SBS96**, and (b) **calibrated residual-completeness audits** of SOTA mutation-rate (`Baymer`/`Roulette`/`MuRaL`) and splicing (`MaxEntScan`/`SpliceAI`) models.

---

## 2. Mathematical Unification: Amari's Dual $(\eta, \theta)$ Engine on Anchored Sparse Tensors

### 2.1 The Common Data Object: Anchored Sparse $4^k$ Shape Tensors

Let every observation $i \in \{1, \dots, N\}$ be a DNA/RNA window aligned to a fixed genomic anchor at offset $0$ (e.g., a mutated base, canonical/decoy splice dinucleotide `GT`/`AG`, cleavage cut site, modified base, or pause codon). Define the flanking coordinate set
$$\Omega = \{-W, \dots, -1, +1, \dots, +W\}, \qquad L = |\Omega| = 2W$$
(or asymmetric $[-W_L, +W_R]$; e.g., $W = 15 \implies L = 30$). Each sequence $x_i \in \{0,1,2,3\}^L$ is packed into a 64-bit integer (2 bits/base, valid up to $L = 32$ in a single `u64`, with a separate 32-bit `N`-mask).

For any offset subset (**shape**) $S = (o_1 < \dots < o_k) \subseteq \Omega$ of order $k \in \{1, 2, 3\}$:
- **Discrete contrast counts:** $N_S^A(b) = \sum_{i \in A} \mathbf{1}[x_{i,S} = b]$ and $N_S^B(b) = \sum_{i \in B} \mathbf{1}[x_{i,S} = b]$ for $b \in \{0,1,2,3\}^k$ (a contiguous $4^k$-entry histogram, extracted by one `PEXT_u64(code_i, mask_S)` instruction per sequence!).
- **Factorial $2 \times 2$ counts:** Four groups $(A_1, B_1, A_2, B_2)$ sharing the exact same shape index.
- **Continuous / residual weights:** For scalar targets $y_i \in \mathbb{R}$ (MPRA PSI, DMS fitness, or held-out model residual $r_i = y_i - \hat f(x_i)$), we accumulate both the count tensor $N_S(b)$ and the weighted sum tensor $Y_S(b) = \sum_{i: x_{i,S} = b} y_i$ (and $Y_S^{(2)}(b) = \sum_{i: x_{i,S} = b} y_i^2$ for heteroscedastic variance).

**Proposition 1 (Exact common-window validity).** *When sequences with `N` anywhere in $\Omega$ are excluded (or per-shape valid masks are applied symmetrically across subsets of $S$), every sub-shape $T \subseteq S$ shares the exact same sample population of size $N$. There are no mixed-denominator artifacts, no negative inclusion–exclusion cells, and no sliding-window overlap variance inflation ($\lambda = 1$ exact under exchangeability).*

### 2.2 Dual View A (Exponential-Family / Log-Linear Coordinates — Discrete Events)

For a foreground set $A$ (empirical distribution $\hat p_S^A$ on $4^k$ cells) and matched background $B$ ($\hat p_S^B$), we want the **pure order-$k$ excess of $A$ relative to $B$ that cannot be explained by any proper subset $T \subsetneq S$ of $A$'s marginals nor by $B$'s full joint structure**.

**Definition 1 (IPF I-Projection Null, Comsequent `theory_addendum` §3.2).** For shape $S$ of order $k$, define the minimum-discrimination-information (I-projection) distribution:
$$q_S^{(k-1)} = \arg\min_{q \in \Delta_{4^k}} \operatorname{KL}\!\left(q \,\|\, \hat p_S^B\right) \quad \text{subject to} \quad q_T = \hat p_T^A \quad \forall\, T \subsetneq S.$$
This is solved exactly to machine precision ($10^{-10}$) in 5–15 sweeps of Iterative Proportional Fitting (IPF) on a $16$-cell ($k=2$) or $64$-cell ($k=3$) table (with Jeffreys/Dirichlet pseudocount $\alpha$ when needed, or exact conditional testing for sparse cells).

**Theorem 1 (Amari Orthogonal Hierarchical Decomposition & Pure Order-$k$ Test).** *Let $q_S^{(0)} = \hat p_S^B$, let $q_S^{(m)}$ be the I-projection of $\hat p_S^B$ onto all order-$\le m$ marginals of $\hat p_S^A$, and $q_S^{(k)} = \hat p_S^A$. By Amari's Pythagorean theorem in dually flat $(\eta, \theta)$ coordinates:*
$$\operatorname{KL}\!\left(\hat p_S^A \,\|\, \hat p_S^B\right) = \sum_{m=1}^{k} \operatorname{KL}\!\left(q_S^{(m)} \,\|\, q_S^{(m-1)}\right),$$
*where the $m$-th term is strictly nonnegative and isolates the pure order-$m$ interaction divergence of $A$ over $B$. The corresponding likelihood-ratio (deviance) statistic*
$$G_S^2 = 2 N_A \operatorname{KL}\!\left(\hat p_S^A \,\|\, q_S^{(k-1)}\right)$$
*has asymptotic null distribution $\chi^2_{3^k}$ (3 df for $k=1$; 9 df for $k=2$; 27 df for $k=3$) when $B$ is large, or scaled by $N_B / (N_A + N_B)$ (exact two-sample log-linear deviance on the $2 \times 4^k$ table testing the $\text{Group} \times S$ $(k+1)$-way interaction!) when $N_B$ is finite.*

> **Critical Finite-$N_B$ Fix (from `DEV_INSIGHTS.md` §3.7).** Always compute the **exact two-sample log-linear deviance** $G_{S,\text{2-samp}}^2$ on the $2 \times 4^k$ contingency table (group $g \in \{A, B\} \times x_S \in \{0,1,2,3\}^k$), comparing the saturated model against the no-$(k+1)$-way-interaction model fitted by IPF on $2 \times 4^k$ ($32$ cells at $k=2$, $128$ cells at $k=3$). This automatically incorporates background sampling variance **exactly**—avoiding the `mobbg` zero-background-variance bug that broke early Comsequent.

**Why $4^k$ Shape Tables Solve Zero-Marginal Structural Covariation (Derivation).**
Consider an APOBEC3A hairpin stem pair at offsets $(o_1, o_2) = (-4, +1)$ where bound/mutated sites satisfy Watson–Crick pairing $x_{o_1} = \overline{x_{o_2}}$ equally across `A-T`, `T-A`, `C-G`, `G-C` (each at probability $1/4$ in sites vs. $1/16$ in background):
- Order-1 marginals at $o_1$ and $o_2$ are strictly uniform ($1/4$ each) $\implies$ **every PWM, `pmsignature`, and order-1 test gives $G^2 = 0$ identically.**
- Comsequent's binary match-indicator test for `A...T` puts `T...A`, `C...G`, and `G...C` into the mismatch reference cells, attenuating $\theta$ and splitting the signal across 4 separate tests.
- Our $2 \times 16$ shape-table IPF test pools **all 4 enriched Watson–Crick cells and all 12 depleted mismatch cells simultaneously into one 9-df test**, achieving full Neyman–Pearson efficiency against the $4 \times 4$ pairing matrix with **zero folding prior**.
- Furthermore, inspecting the standardized log-linear interaction residual matrix $\hat\theta_{o_1, o_2}(a, b)$ immediately reveals **which** base pairs drive the hit (e.g., Watson–Crick anti-diagonal vs. G-U wobble vs. homopolymer run vs. specific dinucleotide motif).

**Definition 2 ($2 \times 2$ Factorial Difference-in-Differences on $4^k$ Tables).**
Given two matched contrasts $(A_1, B_1)$ and $(A_2, B_2)$ (e.g., APOBEC3A vs. APOBEC3B tumors; MMR− vs. MMR+ tumors; splicing drug vs. DMSO), form the $2 \times 2 \times 4^k$ contingency table ($\text{Condition } c \in \{1,2\} \times \text{Case/Control } g \in \{A,B\} \times x_S \in \{0,1,2,3\}^k$, i.e., $64$ cells for $k=2$!).
- Fitting IPF with all lower-order margins **excluding** the single highest-order $c \times g \times S$ interaction tests **$H_0$: the pure order-$k$ sequence interaction is identical in Condition 1 and Condition 2** ($G^2_{\text{dd}}$, $3^k$ df)!
- Any shared genomic background bias, shared local chromatin effect, shared trinucleotide preference, or shared baseline structural bias **cancels identically**.

### 2.3 Dual View B (Linear $L^2(Q)$ / Hoeffding–Walsh–Hadamard Coordinates — Continuous Labels & Model Residuals)

Now consider a continuous outcome $y_i \in \mathbb{R}$ (MPRA PSI, DMS fitness, or **held-out deep-model residual** $r_i = y_i - \hat f(x_i)$) measured on anchored sequences $x_i$ with empirical position-wise base frequencies $q_j(a)$ ($a \in \{0,1,2,3\}$).

**Proposition 2 (Exact $Q$-Orthonormal Hoeffding / Generalized Walsh–Hadamard Mode Product).** *For each position $j$, construct the $4 \times 4$ matrix $U_j$ orthonormal in $L^2(q_j)$ whose first row is the constant vector $u_{j,0} = (1,1,1,1)$ and whose remaining three rows $u_{j,1}, u_{j,2}, u_{j,3}$ form an orthonormal basis of $\{v \in \mathbb{R}^4 : \sum_a q_j(a) v(a) = 0\}$ (e.g., $q_j$-weighted Helmert or Gram–Schmidt on the Walsh–Hadamard basis; when $q_j$ is uniform, $U_j$ is literally the $4 \times 4$ Walsh–Hadamard matrix).*

*For any shape $S = (o_1, \dots, o_k)$, let $\hat\mu_S(b) = Y_S(b) / N_S(b)$ be the cell mean of $y$ (or the weighted empirical projection when $x$ has non-product correlations, solved by tiny $4^k \times 4^k$ weighted least squares on the $16$- or $64$-cell table!). Applying the mode product*
$$\widehat{H}_S = \hat\mu_S \times_1 U_{o_1} \times_2 \cdots \times_k U_{o_k}$$
*extracts the pure order-$k$ Hoeffding / Harsanyi interaction block $\widehat{H}_S^{(1:3,\dots,1:3)} \in \mathbb{R}^{3^k}$ in $O(k \cdot 4^{k+1})$ flops—with zero recounting!*

**Handling Non-Product Real Genomic Backgrounds in Continuous Mode (Critical Caveat).**
On real genomes, adjacent bases are Markov-correlated ($Q \neq \otimes_j q_j$), so a naive product-basis projection can leak order-1 main effects into order-2 cells. The exact fix is cheap because $4^k$ is tiny ($16$ or $64$ cells!):
- For each shape $S$ of order $k$, fit the **exact weighted ANOVA / nested OLS** directly on the $4^k$ summary table $(N_S(b), Y_S(b), Y_S^{(2)}(b))$:
  $$F_S \text{ (or Wald } W_S\text{)} = \text{deviance reduction from adding the } 3^k \text{ pure order-}k \text{ interaction parameters on top of all lower-order marginals } T \subsetneq S.$$
- Notice: this requires solving a **$16 \times 16$** (at $k=2$) or **$64 \times 64$** (at $k=3$) weighted normal equation—microseconds per shape!—**is 100% invariant to arbitrary correlations in the genomic sequence distribution $Q$**, handles heteroscedastic errors via sandwich variance, and reduces identically to the Walsh–Hadamard / Hoeffding mode product when $Q$ is uniform!
- And its variance-explained decomposition directly outputs **per-shape and per-order $\Delta R^2$**, matching `Zhou & McCandlish (2022)` globally while adding position-resolved FWER maps!

**Connection Between Dual Views (Unification Identity).**
For binary $y_i \in \{0, 1\}$ (case vs. control), the linear Hoeffding interaction $\widehat{H}_S$ of $\ell(x) = P_A(x)/P_B(x)$ (`THEORY.md` Thms 1–2) and the log-linear IPF interaction $\hat\theta_S$ (`Comsequent`) are **first-order identical in the weak-signal regime** ($\theta_S \approx H_S$, `THEORY.md` Prop. 2), and represent Amari's dual $\eta$-projection (linear / $L^2$) and $\theta$-projection (exponential / KL) on the **exact same $4^k$ sufficient-statistic tensor**.

### 2.4 Multiplicity Collapse, Stratified Additive Max-$T$, and Empirical Bayes Ranking

| Window $\pm W$ | Order 1 shapes (3 df) | Order 2 shapes (9 df) | Order 3 shapes (27 df) | vs. HASTUR unaligned cells |
|---|---|---|---|---|
| $\pm 10\text{ bp}$ ($L=20$) | $20$ | $190$ | $1{,}140$ | $563{,}200$ ($>120\times$ smaller) |
| $\pm 15\text{ bp}$ ($L=30$) | $30$ | $435$ | $4{,}060$ | $563{,}200$ ($>120\times$ smaller) |
| $\pm 20\text{ bp}$ ($L=40$) | $40$ | $780$ | $9{,}880$ | — |

*(Optional Order-4 extension: rather than $\binom{30}{4} = 27{,}405$ shapes, test **structured 4-way stem-pair cooperativity**—pairs of top/significant order-2 shapes, e.g., testing whether two adjacent stem pairs $(-4,+1)$ and $(-5,+2)$ co-occur synergistically!)*

**Calibration by Stratified Additive Westfall–Young Permutation Max-$T$:**
1. **Stratification (kills composition & chromatin confounding):** Partition observations into strata $s \in \mathcal{S}$ defined *a priori* by the matched covariates—for somatic mutations: **exact trinucleotide (or pentanucleotide) $\times$ local genomic bin ($\pm 1\text{–}5\text{ kb}$ or replication-timing/GC decile)**.
2. **Additive permutation trick:** Pre-encode every sequence once as a `u64` (2-bit code) + `u32` (N-mask). For each permutation $r = 1, \dots, R$:
   - Shuffle case/control labels (or residual values $r_i$) **strictly within each stratum $s$**;
   - Count only the permuted foreground $A^{(r)}$ (`B^(r) = Pool - A^(r)`) via PEXT;
   - Compute $M_k^{(r)} = \max_{|S|=k} G_S^2$ (separately per order $k \in \{1, 2, 3\}$!).
3. **Fixing HASTUR's E6 Gumbel bug:** Because there are only $435$ order-2 shapes (not $563{,}200$ cells!), running **$R = 1{,}000\text{–}5{,}000$ permutations** takes seconds in Rust!
   - For $p_{\text{adj}} \ge 0.005$: use the **exact empirical permutation tail** $(1 + \#\{M_k^{(r)} \ge G_S^2\}) / (R + 1)$ — zero parametric tail extrapolation!
   - For deep tails ($p_{\text{adj}} < 0.005$, e.g., screen-wide BH across 60 COSMIC signatures): fit a **Generalized Pareto Distribution (GPD)** to the top $N_{\text{exc}} \ge 100$ permutation exceedances (Knijnenburg et al. 2009), validated directly on real-genome null screens (E6-style check!).
4. **Effect-size ranking (kills Comsequent's fragment/z-ranking bias):**
   - **Significance** comes from the permutation-calibrated $p_{\text{adj}}$ on $G_S^2$ (or $F_S$).
   - **Effect-size ranking & visualization** use **order-wise Empirical Bayes shrunk KL / partial-$R^2$** (shrinking noisy low-count shapes toward zero based on the empirical prior variance $\hat\tau_k^2$ across all shapes of order $k$, plus Tarone/LAMP pruning of untestable ultra-sparse order-3 cells).

### 2.5 What Happens to Unaligned Sequences? (Boundary of Scope)

This unified engine is **explicitly anchored-first**—we do *not* try to resurrect unaligned ChIP-seq PWM discovery. When an unaligned motif tool (STREME, MEME, Dimont, TF-MoDISco) has already located sites, our engine can sit **downstream** as a **beyond-PWM interaction layer** (`R-d` in Comsequent): align sites on the core hit, then run the anchored $4^k$ engine to quantify exact intra-site epistasis, flank interactions, and anchored cofactor cooperativity (e.g., TF1-anchored CAP-SELEX `dd`).

---

## 3. Architecture & Salvage Map (New Repo Blueprint)

**Keep `hastur` frozen (`F2`) and `comsequent` archived (`v1.0-freeze`).** Spawn a clean new repository (working name TBD) with a tiny, razor-sharp two-layer design:

```text
<new_repo>/
  rust/                  # Core compute engine (Rust + rayon + BMI2 PEXT + PyO3 or CLI)
    src/
      pack.rs            # 2-bit u64 anchored window encoding + N-mask (from HASTUR main.rs)
      count.rs           # Anchored PEXT counting: discrete, 2x2 factorial, and continuous weighted tensors
      ipf.rs             # Exact 2x4^k and 2x2x4^k IPF I-projection + Amari KL + G^2 (from Comsequent theory)
      hoeffding.rs       # Exact weighted ANOVA / Q-orthonormal Walsh-Hadamard mode products (from HASTUR THEORY)
      perm.rs            # Stratified additive Westfall-Young max-T (R=1000-5000) + Knijnenburg GPD tail
      eb.rs              # Order-wise EB shrinkage + Tarone pruning
  python/                # Data prep, statistical wrappers, plotting, & benchmarks
    viz.py               # Iconic 2D sequence-epistasis contact maps, Amari order spectra, base-pair chord/logo plots
    matched_null.py      # Locally trinucleotide/pentanucleotide-matched genomic control & stratum builder
    audit.py             # Residual-audit wrapper for Baymer / Roulette / MuRaL / MaxEntScan / SpliceAI
  benchmarks/            # DEV_INSIGHTS.md anti-self-deception harness
    splits/              # Registered protocols + SHA256SUMS + locked dev/test cohort & chromosome splits
    nulls/               # Real-genome matched nulls + naive-unmatched oracle-fail nulls
    eval/                # Shuffled-offset/label chance baselines + comparator runners
```

**Explicit "Do NOT Inherit" Checklist:**
- No unaligned sliding-window ChIP/SELEX motif-calling wrappers (`allinone.go`, HASTUR `represent.rs` EM/frame).
- No binary match-indicator collapse (`[x_i = b_i]`) or Kirkwood superposition (`E_mob`).
- No $R=20$ plug-in Gumbel tail extrapolation or unstratified global permutations on genomic loci.
- No unshrunk $z$-score multi-stream merging.
- No CRISPR real-data analyses (standing user rule).

---

## 4. The One-Paper Blueprint (3 Cohesive Tracks)

### Track 1 (Flagship): Somatic & Germline Mutational Contexts Beyond SBS96

1. **Positive Control (Oracle) — APOBEC3A DNA Hairpins:**
   - *Data:* Public APOBEC-enriched somatic mutations (PCAWG/TCGA breast, bladder, cervical, HNSCC; or public yeast/human APOBEC3A mutation datasets from Buisson et al. 2019 / Langenbucher et al. 2021).
   - *Control:* Locally matched unmutated `C` loci sampled from the exact same $\pm 2\text{ kb}$ genomic bins with identical **trinucleotide** (and secondarily **pentanucleotide**) context—cancelling regional mutation rate, chromatin state, GC content, and SBS96 composition by construction!
   - *Test:* Anchored $\pm 15\text{ bp}$ scan ($k=1,2,3$), stratified Westfall–Young max-$T$ ($R=2{,}000$).
   - *Expected readout:* 2D interaction contact map lights up the exact Watson–Crick stem anti-diagonal $(-4,+1), (-5,+2), (-6,+3)$ (and 3-nt vs. 4-nt loop shifts) **de novo without any folding algorithm**, while order-1 main effects at those stem offsets stay near zero.
2. **$2 \times 2$ Factorial `dd` Showcase:**
   - **APOBEC3A-dominant vs. APOBEC3B-dominant tumors** (isolating A3A's tighter 3-nt stem-loop geometry from A3B's preference cleanly via `dd`, cancelling shared `TC` and genomic background).
   - **MMR-deficient (MSI) vs. MMR-proficient tumors** (isolating mismatch-repair-specific extended sequence & homopolymer-boundary interactions).
3. **Locked Pan-Cancer Discovery Scan (The Paper's Headline Biological Finding):**
   - Split PCAWG / TCGA WGS cohorts **50/50 by donor (locked discovery vs. held-out validation hash-registered before running!)**.
   - Stratify mutations by dominant COSMIC SBS signature (e.g., SBS1 CpG clock, SBS2/13 APOBEC, SBS4 smoking, SBS7a/b UV, SBS10a/b POLE, SBS17a/b esophagus/stomach, SBS18 ROS, SBS22/40, MMR signatures, plus germline *de novo* mutations / gnomAD ultra-rare singletons).
   - Run the calibrated $\pm 15\text{ bp}$ ($k=1,2,3$) scan on the discovery half, control screen-wide FDR across signatures, and **confirm every novel extended/gapped/structural interaction on the locked held-out donor half**!
   - *Benchmarks:* Direct head-to-head against **`mutation_motif`** ($\pm 2\text{ bp}$ ceiling), **`pmsignature`** (order-1 blind to interactions), **`SigProfiler` SBS1536**, and **`Baymer`** (contiguous 9-mers).

### Track 2 (Continuous Dual): Calibrated Residual Auditing of SOTA Mutation & Splicing Models

- Take trained, published SOTA predictors:
  - **Mutation rate:** `Baymer` (9-mer tree) and/or `Roulette` / `MuRaL` (deep CNN / base-resolution model) on held-out germline/somatic chromosomes.
  - **Splicing:** `MaxEntScan` and `SpliceAI` on held-out 5'SS/3'SS variants or MPRA sequences.
- Compute held-out **prediction residuals** $r_i = y_i - \hat f(x_i)$ (e.g., Pearson/deviance residuals for mutation counts, or $\Psi_i - \widehat\Psi_i$ for splicing).
- Run Dual View B (weighted anchored $4^k$ ANOVA / Hoeffding mode product + stratified permutation max-$T$) directly on $r_i$ across $\pm 15\text{ bp}$!
- **Deliverable:** A model-agnostic **residual-completeness certificate** showing (a) which specific offset pairs/triples each SOTA model successfully captured (by comparing raw-$y$ vs. residual-$r$ interaction maps!), and (b) whether any statistically calibrated local/gapped/structural sequence signal remains systematically unexplained in its errors.

### Track 3 (Orthogonal Biological Domain): Anchored RNA Splicing Epistasis & Differential Switches

- **Dataset 3a (Quantitative Benchmark):** Wong, Kinney & Krainer (2018) exhaustive 5'SS MPSA (`BRCA2` and `SMN1` contexts, $32{,}768$ sequences each).
  - *Benchmarks:* Compare global per-order $R^2$ directly against **Zhou & McCandlish (2022) `vcregression`** and **`MaxEntScan`**, while showing our **position-resolved FWER contact map** AND **$2 \times 2$ factorial `dd` across the `BRCA2` vs. `SMN1` exon contexts** (directly pinpointing which intra-5'SS pairwise interactions shift between genomic contexts!).
- **Dataset 3b (Genomic / Differential Splicing):** Anchored canonical vs. decoy human 5'SS (`GT`) and 3'SS (`AG`) across $\pm 20\text{ bp}$ (showing Amari's exact %KL beyond order-1 PWM and beyond `MaxEntScan`'s fixed 9-nt window), plus a public **drug- or RBP-knockdown differential splicing MPRA** showcasing `dd` on splicing switches.

---

## 5. Day-0 Prediction Registry, Validation Rules & Kill Criteria

Following `docs/DEV_INSIGHTS.md` §2–§3, **no Rust code is written until the Day-1/2 Python smoke pilot clears its gates.**

### 5.1 Pre-Registered Predictions

| ID | Test | Prediction | Mechanism |
|---|---|---|---|
| **P1** | Real-genome null calibration (locally trinucleotide-matched unmutated `C` splits, $N = 10^4\text{–}10^5$, 50 replicates) | FWER $\le 0.05$ at $\alpha = 0.05$ across all 435 order-2 and 4,060 order-3 shapes; null $\lambda \in [0.95, 1.05]$ | Exact anchored common-window counts + stratified Westfall–Young max-$T$ |
| **P2** | Null oracle test (naive *unmatched* genome background vs. GC/chromatin-selected unmutated `C` sets) | Unmatched null *fails* calibration (high false-call rate); locally matched stratified null restores FWER $\le 0.05$ | Proves the null panel has real power to catch confounding (`DEV_INSIGHTS` §3.7) |
| **P3** | APOBEC3A positive control (public APOBEC-high tumors vs. locally trinucleotide-matched unmutated `C`s) | Recovers stem anti-diagonal $(-4,+1), (-5,+2), (-6,+3)$ at FWER $< 10^{-3}$; `pmsignature` & `mutation_motif` ($\pm 2\text{ bp}$) score 0 on the stem | Zero-marginal Watson–Crick covariation pooled into 9-df $4^2$ IPF tables |
| **P4** | APOBEC3A vs. APOBEC3B factorial `dd` | Separates 3-nt vs. 4-nt hairpin stem-loop offsets at FWER $< 0.01$ with zero spurious hits on shuffled-label splits | $2 \times 2 \times 4^2$ IPF cancels shared `TC` & genomic context |
| **P5** | Pan-cancer held-out confirmation (discovery half $\to$ locked validation half) | At least 3 non-APOBEC COSMIC signatures show reproducible (held-out FWER $< 0.05$) order-2/3 interactions beyond $\pm 2\text{ bp}$ (candidate targets: UV SBS7, POLE SBS10, MMR, SBS17) | Enzymatic active-site footprints, pyrimidine-run/phasing, & repair structure |
| **P6** | Residual audit of `Baymer` (contiguous 9-mer) on APOBEC / germline mutations | Residual map retains APOBEC hairpin offsets outside $\pm 4\text{ bp}$ (and any non-local germline structure) while cancelling local $\pm 2\text{ bp}$ structure | Continuous Hoeffding/ANOVA dual detects exactly what a contiguous 9-mer tree cannot express |
| **P7** | Wong et al. (2018) 5'SS MPSA (`BRCA2` vs. `SMN1`) | Recovers known U1-pairing & pairwise epistasis with global order-$R^2$ matching `vcregression` AND identifies context-dependent pairwise shifts via factorial `dd` | Exact weighted $4^k$ ANOVA + `dd` |

### 5.2 Hard Kill / Pivot Criteria

1. **Calibration Kill (Day 1 morning):** If stratified permutation max-$T$ on locally trinucleotide-matched real-genome null splits exceeds **0.10 FWER at $\alpha = 0.05$** (or if GPD deep-tail $p_{\text{adj}}$ fails screen-level BH on 100 null screens), **STOP** and diagnose the residual confounder (e.g., pentanucleotide vs. trinucleotide strata, repeat-masking, or mappability) before touching any positive data.
2. **Oracle Kill (Day 1 afternoon):** If the Day-1 Python prototype fails to recover APOBEC3A's known hairpin stem covariation $(-4,+1), (-5,+2), (-6,+3)$ cleanly above shuffled-offset/label controls—or if its sensitivity is worse than simple trinucleotide-matched inverted-repeat enrichment—**STOP** and inspect why.
3. **Novel-Biology Pivot (Day 3–4, discovery half only):** If the pan-cancer scan finds *only* APOBEC3A hairpins and **zero** reproducible higher-order/extended interactions in any other mutational signature (on the discovery split), **pivot the headline** from "pan-cancer discovery atlas" to **"calibrated multi-domain higher-order sequence interaction & deep-model residual auditing"** (elevating Tracks 2 & 3 + sequencing-error / cfDNA / Ribo-seq profiling to co-equal status rather than over-claiming cancer-wide prevalence).

### 5.3 Concrete Day-0 → Day-5 Execution Schedule

| Phase | Deliverable | Gate |
|---|---|---|
| **Day 0 (now)** | Finalize this doc; choose repo name; verify public data access (PCAWG/TCGA open-access APOBEC/somatic MAF/VCF or Buisson/Langenbucher public tables; Wong et al. 2018 5'SS table; hg38 FASTA already on box) | Data downloaded & dev/test splits SHA256-locked |
| **Day 1** | 150-line Python/NumPy prototype (`anchored_ipf_pilot.py`): $k=1,2$ over $\pm 12\text{ bp}$, $2 \times 4^2$ IPF, stratified permutations ($R=1{,}000$). Run **P1/P2 (real-genome nulls)** + **P3 (APOBEC3A oracle)** | P1, P2, P3 all pass |
| **Day 2** | Add continuous weighted ANOVA + factorial `dd` to prototype. Run **P4 (A3A vs. A3B `dd`)** + **P7 (Wong 2018 5'SS)** + first **2D contact map** plots | Crisp visual + numerical confirmation across two domains |
| **Day 3–4** | Build clean **Rust PEXT core** (orders $k=1,2,3$, $\pm 15\text{–}25\text{ bp}$, $R=5{,}000$ permutations + Knijnenburg GPD tail, byte-identical to Python prototype on test fixtures). Run **E6-style 100-null-screen BH audit** | Deep-tail BH FDR calibrated; $< 5\text{ s}$ per full dataset |
| **Day 5+** | Locked pan-cancer discovery → held-out confirmation (**P5**), comparator runs (`mutation_motif`, `pmsignature`, `Baymer`, `MaxEntScan`, `vcregression`), and **Track 2 residual audits** (`Baymer`/`Roulette`/`MuRaL` + `MaxEntScan`/`SpliceAI`) | Paper figures & tables locked |

---

## 6. Reference & Benchmark Bibliography

**Mutation Sequence Context & Somatic Signatures**
- **Zhu, Y., Neeman, T., Yap, V. B., & Huttley, G. A. (2017).** Statistical methods for identifying sequence motifs affecting point mutations (`mutation_motif`). *Genetics*, 205(2), 843–856. *(Primary methodological ancestor & direct $\pm 2\text{ bp}$ benchmark.)*
- **Zhu, Y., Ong, C. S., & Huttley, G. A. (2020).** Machine learning techniques for classifying the mutagenic origins of point mutations. *Genetics*, 215(1), 25–40.
- **Shiraishi, Y., Tremmel, S., Miyano, S., & Stephens, M. (2015).** A simple model-based approach to inferring and visualizing cancer mutation signatures (`pmsignature`). *PLOS Genetics*, 11(12), e1005657. *(Order-1 independent-position baseline.)*
- **Alexandrov, L. B., et al. (2020).** The repertoire of mutational signatures in human cancer (PCAWG / `SigProfiler`). *Nature*, 578, 94–101.
- **Vöhringer, H., Van Hoeck, A., Cuppen, E., & Gerstung, M. (2021).** Learning mutational signatures and their multidimensional genomic properties with `TensorSignatures`. *Nature Communications*, 12, 3628.
- **Dietlein, F., et al. (2020).** Identification of cancer driver genes based on nucleotide context (`MutPanning`). *Nature Genetics*, 52, 208–218.
- **Aggarwala, V., & Voight, B. F. (2016).** An expanded sequence context model broadly explains variability in polymorphism levels across the human genome. *Nature Genetics*, 48, 349–355.
- **Carlson, J., et al. (2018).** Extremely rare variants reveal patterns of germline mutation rate heterogeneity in humans. *Nature Communications*, 9, 3753.
- **Adams, C. J., Conery, M., Auerbach, B. J., Jensen, S. T., Mathieson, I., & Voight, B. F. (2023).** Regularized sequence-context mutational trees capture variation in mutation rates across the human genome (`Baymer`). *PLOS Genetics*, 19(7), e1010807. *(Contiguous 9-mer benchmark & residual-audit target.)*
- **Besenbacher, S., & Kong, A. (2022).** A method to build extended sequence context models of point mutations and indels (`kmerPaPa`). *Nature Communications*. *(Contiguous IUPAC-partition comparator.)*
- **Seplyarskiy, V. B., et al. (2023).** A mutation rate model at the basepair resolution identifies the mutagenic effect of polymerase III transcription (`Roulette`). *Nature Genetics*, 55, 1953–1963. *(Residual-audit target.)*
- **Fang, Y., et al. (2022–2025).** A generalizable deep learning framework for inferring fine-scale germline mutation rate maps (`MuRaL` / `MuRaL-indel`). *Nature Communications* / bioRxiv. *(Residual-audit target.)*
- **Buisson, R., Langenbucher, A., Bowen, D., et al. (2019).** Passenger hotspot mutations in cancer driven by APOBEC3A and mesoscale genomic features. *Science*, 364(6447), eaaw2872. *(Day-1 positive control / oracle.)*
- **Langenbucher, A., et al. (2021).** An extended APOBEC3A mutation signature in cancer. *Nature Communications*, 12, 1602. *(APOBEC3A vs. APOBEC3B hairpin preferences.)*

**Splicing Epistasis & Cis-Regulatory Grammar**
- **Yeo, G., & Burge, C. B. (2004).** Maximum entropy modeling of short sequence motifs with applications to RNA splicing signals (`MaxEntScan`). *Journal of Computational Biology*, 11(2–3), 377–394. *(Direct IPF benchmark.)*
- **Wong, M. S., Kinney, J. B., & Krainer, A. R. (2018).** Quantitative activity profile and context dependence of all human 5' splice sites. *Molecular Cell*, 71(6), 1012–1026. *(Quantitative & factorial benchmark dataset.)*
- **Zhou, J., Wong, M. S., Chen, W.-C., Krainer, A. R., Kinney, J. B., & McCandlish, D. M. (2022).** Higher-order epistasis and phenotypic prediction (`vcregression`). *PNAS*, 119(39), e2204233119. *(Per-order variance-component benchmark.)*
- **Tareen, A., et al. (2022).** `MAVE-NN`: learning genotype–phenotype maps from multiplex assays of variant effect. *Genome Biology*, 23, 98.
- **Jaganathan, K., et al. (2019).** Predicting splicing from primary sequence with deep learning (`SpliceAI`). *Cell*, 176(3), 535–548. *(Residual-audit target.)*

**Information Geometry, Calibration & Deep-Model Interaction Auditing**
- **Amari, S. (2001).** Information geometry on hierarchy of probability distributions. *IEEE Trans. Inf. Theory*, 47(5), 1701–1711.
- **Hoeffding, W. (1948); Efron, B., & Stein, C. (1981).** Orthogonal ANOVA / Efron–Stein decomposition. *Annals of Statistics*.
- **Westfall, P. H., & Young, S. S. (1993).** *Resampling-Based Multiple Testing*. Wiley.
- **Knijnenburg, T. A., Wessels, L. F. A., Reinders, M. J. T., & Shmulevich, I. (2009).** Fewer permutations, more accurate P-values (GPD tail approximation). *Bioinformatics*, 25(12), i161–i168.
- **Terada, A., Okada-Hatakeyama, M., Tsuda, K., & Sese, J. (2013).** Statistical significance of combinatorial regulations (`LAMP` / Tarone pruning). *PNAS*, 110(32), 12996–13001.
- **Brookes, D. H., Aghazadeh, A., & Listgarten, J. (2022).** On the sparsity of fitness functions and implications for learning (Walsh–Hadamard / background-averaged epistasis). *PNAS*, 119(1), e2109649118.
- **Seitz, E. E., McCandlish, D. M., Kinney, J. B., & Koo, P. K. (2024).** Interpreting cis-regulatory mechanisms from genomic deep neural networks using surrogate models (`SQUID`). *Nature Machine Intelligence*, 6, 701–713.
- **Fumagalli, F., Muschalik, M., Kolpaczki, P., Hüllermeier, E., & Hammer, B. (2023/2024).** `SHAP-IQ`: unified approximation of any-order Shapley interactions. *NeurIPS*.
