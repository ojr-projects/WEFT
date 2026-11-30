# WEFT (`v1.0.0`)

**W**indowed **E**xact **F**actorial **T**esting (named for the cross-threads woven across a loom) — an exact, stratified, permutation-calibrated Rust + Python engine for **testing interacting sequence positions** and **calibrated residual auditing of genomic sequence models** across orders $k \in \{1, 2, 3\}$ and anchored windows up to $L = 64\text{ bp}$.

## What WEFT Does

WEFT operates over anchored $4^k$ sparse position-tuple tables using runtime BMI2 hardware `_pext_u64` extraction and unified Amari dual $(\eta, \theta)$ decompositions across three CLI subcommands:

1. **`weft discrete` — Two-Sample Epistasis Discovery ($2 \times 4^k$ IPF + Amari KL):** Exact iterative proportional fitting I-projection and orthogonal per-order KL decomposition for anchored discrete events (somatic/germline mutations, cleavage/modification sites), with `--matched-offsets` and `--exclude-offsets` support and stratified additive Westfall–Young max-$T$ + Knijnenburg GPD tail calibration.
2. **`weft factorial` — Exact Stratified Difference-in-Differences ($S \times 2 \times 2 \times 4^k$ IPF `dd`):** Cancels shared genomic composition and background drift across two conditions while controlling for stratum composition (`S <= 256` exact stratified IPF for orders $k = 1, 2, 3$, eliminating Simpson pooling bias).
3. **`weft continuous` — Calibrated Residual Auditing & Continuous Readouts (`--score-input`):** Exact weighted $4^k$ ANOVA / $Q$-orthonormal Hoeffding decomposition for continuous assays (MPRA/DMS) and binary/non-linear sequence-model residuals (`Baymer`, `Roulette`, `MaxEntScan`, `SpliceAI-10k`) via Fisher/Gauss–Newton score inputs $u_i = y_i - \hat p_i$, $w_i = \hat p_i(1-\hat p_i)$ with within-stratum weighted residual centering across $\hat p$-quantile bins and built-in Fisher power diagnostics (`total_weight`, `eff_n`, `top2_stratum_weight_frac`).

## Installation & Quickstart (`< 5 s` Demo)

Requires Rust (`cargo >= 1.75`) and Python 3 + `numpy` for the demo/wrappers:

```bash
# Build release binary (or install globally via `cargo install --path rust`)
cd rust && cargo build --release && cargo test --release && cd ..

# Run the < 5 s end-to-end demo covering all 3 modes (no downloads required)
python3 examples/run_demo.py
```

### Standalone CLI Usage

```bash
# 1. Discrete 2x4^k IPF + Amari KL (orders 1..3, stratified Westfall-Young max-T)
./rust/target/release/weft discrete -i windows.tsv.gz -o results/disc \
  --max-order 3 --n-perm 2000 --matched-offsets -1,1

# 2. Exact stratified Sx2x2x4^k factorial difference-in-differences (dd)
./rust/target/release/weft factorial -i cohorts.tsv.gz -o results/dd \
  --max-order 2 --n-perm 1000 --exclude-offsets -1,1

# 3. Calibrated latent-scale model-residual audit (Fisher score inputs + 64 p-quantile strata)
./rust/target/release/weft continuous -i scores.tsv.gz -o results/audit \
  --score-input --max-order 2 --n-perm 1000
```

Inputs accept plain `.tsv`, `.tsv.gz`, or stdin (`-`). Every `<prefix>.summary.json` records `weft_version`, `cli_args`, permutation calibration diagnostics (`perm_max_o1/o2_q80/q95`, `gpd_o1..o3`), and (in `continuous` mode) Fisher power diagnostics (`total_weight`, `eff_n`).

## Repository Layout & Key Results

- **`rust/`** — Standalone Rust CLI (`weft v1.0.0`, `< 5e-9` parity with Python reference, `500k` windows $\pm 15\text{ bp}$ in `1.20 s` / `72 MB` RSS, `100k` windows order-3 in `2.50 s` / `44 MB` RSS).
- **`python/`** — Thin CLI wrapper (`weft_cli.py`), PyTorch `SpliceAI-10k` port (`spliceai_torch.py`), and publication plotting scripts (`viz.py`, `viz_skyscraper.py`).
- **`examples/`** — Self-contained `< 5 s` 3-mode verification demo (`examples/run_demo.py`).
- **`benchmarks/`** — Full reproducible benchmark & audit suite:
  - **Null & Calibration Audits:** E6 300-null real-`hg38` screen (`0` BH false calls at $q = 0.05$), miscalibrated-link null gates, planted-effect power gates, and live 40-replicate parametric-bootstrap refit-with-selection nulls.
  - **Track 1 (Exploratory Somatic Discovery + Independent External Replication):** PCAWG (`1,831` WGS donors, `244/275` internal split replication) + zero-overlap `nonPCAWG` WGS (`1,529` donors, `252/275` [`91.6%`] external replication), APOBEC3A/B `(-3,+1)` stem-length titration (`1.00× → 4.13×`), `SBS2 vs SBS13` `+2..+7` divergence in `TCA` linear DNA, `SBS17a/b`/`SBS28` `10.29 bp` periodic `A/T` phasing, `POLE` `SBS10a` `+2..+6` asymmetry, and structural model-class comparisons (`A1`, `A2`, `A4`, `P5`).
  - **Track 2 (Mutation-Model Residual Auditing):** Strictly nested 6-floor `3→5→7→9→11-mer → WEFT` 3D skyscraper (`90:10` split + refit-bootstrap null) and held-out ODD-chrom-trained `Baymer` vs `Roulette v5.2` germline audits on `chr22` + pre-frozen confirmation on untouched `chr20` & `chr18` (`A3`, `P6`).
  - **Track 3 (Splicing Deep-Model Residual Auditing):** `MaxEntScan` vs official 5-model `SpliceAI-10k` GPU audits on held-out `chr7+chr9` and 5-chromosome shared-domain hard decoys + zero-shot Wong 2018 `BRCA2` exon 17 MPSA transfer (`B1–B2`, `P7`).
- **`paper/`** — Open Technical Report ([`paper/weft_technical_report.pdf`](paper/weft_technical_report.pdf), LaTeX source [`paper/manuscript.tex`](paper/manuscript.tex), markdown summary [`paper/manuscript.md`](paper/manuscript.md), Supplementary Tables [`paper/tables.md`](paper/tables.md)), 6 main figures, and 5 Extended Data figures.
- **`docs/`** — Mathematical specification (`THEORY_AND_PLAN.md`), master roadmap (`ROADMAP.md`), and audit records.

## AI-Assisted Development Disclosure

WEFT (`v1.0.0`) and its accompanying [Technical Report](paper/weft_technical_report.pdf) are released transparently as an open-source tool and technical report rather than a traditional solo-authored journal submission. The core problem was originated and directed by O.J.R. from prior sequence-analysis work, while large language model agents—orchestrated through iterative multi-model implementation and adversarial auditing—substantially assisted with the statistical/information-geometric formulation (including the Amari projection and residual-auditing calibration diagnostics), the Rust and Python codebases, benchmarking, figure generation, and prose drafting. Every claim is backed by runnable code, unit/CLI numerical-parity tests (`< 5e-9`), and reproducible benchmark artifacts in this repository so readers can verify results directly.

## License

MIT (`rust/Cargo.toml`).
