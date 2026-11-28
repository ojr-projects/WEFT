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

## Quick Start (Standalone Rust CLI)

```bash
cd rust && cargo build --release
./target/release/weft --help

# Discrete 2x4^k IPF + Amari KL (orders 1..3, +-15 bp, stratified Westfall-Young max-T)
./target/release/weft discrete -i windows.tsv.gz -o results/run \
  --max-order 3 --n-perm 2000 --exclude-offsets -1,1

# 2x2x4^k factorial difference-in-differences (dd)
./target/release/weft factorial -i cohorts.tsv.gz -o results/dd --max-order 2 --n-perm 1000

# Continuous / deep-model residual audit (weighted 4^k ANOVA)
./target/release/weft continuous -i residuals.tsv.gz -o results/audit --max-order 3 --n-perm 1000
```

Supports plain `.tsv`, `.tsv.gz`, or stdin (`-`), anchored windows up to $L = 64\text{ bp}$ ($\pm 32\text{ bp}$), runtime BMI2 hardware `_pext_u64` dispatch, and a thin Python wrapper (`python/weft_cli.py`).

## Status

- **Day 1–2 Falsification Pilot PASSED (GO):** Real-genome null calibration (`P1`/`P2`) and biological pilots (`P3` TCGA-BLCA APOBEC3A hairpins, `P4` BLCA vs. SKCM 2×2 factorial `dd`, `P7` Wong 2018 5'SS residual audit) passed (`pilot/PILOT_RESULTS.md`).
- **Day 3 Production Rust PEXT CLI PASSED:** Standalone `weft` binary (`rust/`) verified to `< 5e-9` numerical parity against the Python pilot across discrete, factorial `dd`, continuous ANOVA, wide `L=40` windows, and order-3 oracles (`benchmarks/verify_rust_parity.py`); passed E6 300-null-screen real-`hg38` BH FDR & uniformity audit (`0` BH false discoveries at `q=0.05` across masked o1/o2/o3, hard-GC, and unmasked-with-repeats; `benchmarks/e6_null_screen_audit.py`); runs `500k` windows (`±15 bp`, `k≤2`, `R=1,000`) in **`1.20s` / `72 MB` RSS** and `100k` windows (`k≤3`, `R=1,000`) in **`2.50s` / `44 MB` RSS**.
- **Day 4 `P5` Locked 50/50 PCAWG WGS Pan-Cancer Discovery & Confirmation PASSED:** Across `1,831` open-access PCAWG WGS donors (`920` discovery / `911` held-out validation, SHA256-locked before data download, Phase 0 WGS null FWER `1/19` & $\lambda_2=0.993$), **`244/275` (`88.7%`)** order-2 interactions (`97.1%` invisible to `mutation_motif` $\pm 2\text{ bp}$, `65.2%` invisible to `Baymer` $\pm 4\text{ bp}$, `100%` invisible to `pmsignature`) and **`12/12` (`100%`)** pure order-3 triples (`SBS2` APOBEC3A hairpin stem-stacking `(-4,-3,+2)`, `SBS7a`, `SBS17a`, `SBS17b`) replicated on unseen donors; `2×2` factorial `dd` vs. matched baselines confirmed signature-specific beyond-`±2 bp` epistasis in **7 non-APOBEC signatures** plus `SBS13`-specific 3'-downstream (`+2..+7`) repair epistasis vs `SBS2` (`benchmarks/results/p5_pcawg/P5_PCAWG_RESULTS.md`).

See `docs/THEORY_AND_PLAN.md` for the full novelty audit, mathematical unification, benchmark comparators, prediction registry, and kill criteria, and `docs/HANDOFF.md` for next priorities (`P5` locked pan-cancer scan & `P6` Track 2 residual audits).
