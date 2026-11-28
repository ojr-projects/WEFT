# WEFT

**W**indowed **E**pistasis with **F**actorial **T**ensors.

WEFT is an exact, drift-immune, permutation-calibrated engine for discovering **higher-order and non-local sequence interactions** (orders $k = 1, 2, 3$ across $\pm 15\text{–}25\text{ bp}$) around anchored genomic events—such as somatic/germline mutations, RNA splice junctions, nuclease cleavage sites, modification sites, and held-out prediction residuals of deep sequence models.

## Why WEFT exists

Sequence-context analysis in genomics still splits into two limited regimes:
- **Contiguous $k$-mers** (SBS96/SBS1536, Baymer, kmerPaPa) or **full joint log-linear tables** (`mutation_motif`, capped at $\pm 2\text{ bp}$) explode exponentially with window span and cannot detect non-local structural covariation (e.g. APOBEC3A DNA hairpin stems at offsets $\pm 4\text{–}8\text{ bp}$).
- **Additive order-1 models** (`pmsignature`, PWMs, STREME/HOMER) assume positional independence and are structurally blind to zero-marginal base-pair covariation (`A-T`, `T-A`, `C-G`, `G-C`).

WEFT unifies the surviving mathematical and computational cores of **Comsequent** and **HASTUR** into a single **Amari dual $(\eta, \theta)$ decomposition** over anchored $4^k$ sparse shape tables:
1. **Discrete genomic events (Dual View A):** Exact two-sample $2 \times 4^k$ IPF I-projection, Amari orthogonal per-order KL decomposition, and $2 \times 2 \times 4^k$ factorial difference-in-differences (`dd`) contrasts that cancel shared genomic drift.
2. **Continuous readouts & model residuals (Dual View B):** Exact weighted $4^k$ ANOVA / $Q$-orthonormal Hoeffding–Walsh–Hadamard decomposition of continuous outcomes (MPRA PSI, DMS fitness) and held-out prediction residuals $r_i = y_i - \hat f(x_i)$ of SOTA models (`Baymer`, `Roulette`, `MuRaL`, `MaxEntScan`, `SpliceAI`).
3. **Exact calibration:** Stratified additive Westfall–Young permutation max-$T$ ($R = 1{,}000\text{–}5{,}000$ within trinucleotide $\times$ local-genomic-bin strata + Knijnenburg GPD tail) and order-wise Empirical Bayes shrinkage.

## Status

**Day 1–2 Falsification Pilot PASSED (GO).** All real-genome null calibration (`P1`/`P2`) and biological pilot gates (`P3` TCGA-BLCA APOBEC3A hairpins, `P4` BLCA vs. SKCM 2×2 factorial `dd`, `P7` Wong 2018 5'SS residual audit) passed in Python (`pilot/PILOT_RESULTS.md`). Ready for Day 3+ Rust PEXT core and locked discovery scans — see `docs/HANDOFF.md`.

See `docs/THEORY_AND_PLAN.md` for the full novelty audit, mathematical unification, benchmark comparators, prediction registry, and kill criteria.
