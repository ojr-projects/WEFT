# WEFT Adventures — Live Multi-Track Portfolio Status Dashboard

*Single-glance orchestration dashboard for O.J.R., governed by [`META_PLAN.md`](META_PLAN.md).*

> **Last Updated:** 2026-12-03 (Two-Speed `SANDBOX` governance active; open multi-track R&D sandbox **`weft-hillclimb`** launched with 8 agent-evaluated non-audit sequence hills.)
> **Publication Strategy:** **Main Published Paper** = Beefed-up **`weft-audit`** (4-Floor Sequence-Model Error-Benchmarking & Diagnostics Suite across 6 canonical genomic habitats) + **Biological Credibility Pillars** (`WEFT v1` somatic mutagenesis + **`weft-phase`** nucleosome rotational/jitter-invariant phasing positive controls & Steer-9 closure) — with a built-in strategic hedge to let **`weft-phase`** co-headline or spin out solo if its Stage-1/2 biology hits moonshot territory, plus **`weft-hillclimb`** as an open multi-track clever-stats R&D incubator!
> **Frozen Foundation:** `~/code/WEFT` (`v1.0.0`, binary symlinked at `~/data/weft_shared/weft_v1_bin`)
> **Shared Read-Only Data Vault:** `~/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `models/`, `wong2018_loci/`, `spliceai_bench/`)

---

## Active Flagship Engines (2) + Open Multi-Track R&D Sandbox (1)

| # | Repo (`~/code/...`) | Role in Portfolio | Updated Odds / Triage | Compute / Data Profile | Current Mode / Checkpoint | `VAULT_FINAL` | Status |
|---:|---|---|---:|---|---|---|---|
| **1** | **`weft-audit`** | **MAIN PUBLICATION CORE:** 4-Floor Error-Benchmarking Suite (`pip install weft-audit`), Standardized Audit Cards, `dd-audit` & 6-Habitat Cross-Domain Report | **~65–75%** | **Tier-1 `CP1` Local** (`5–15 GB`, Habitats #1, #2, #3, #5); **Tier-2 AWS GPU** (`g5`/`g6`, Habitats #4, #6) | Two-Speed `SANDBOX` (`DEV` / `CP1`) | `SEALED` | **`ACTIVE — BEEFED UP (ALL AUDITS FOLDED IN)`** |
| **2** | **`weft-phase`** | **BIOLOGICAL CREDIBILITY + MOONSHOT HEDGE:** Closes Steer 9 (`GSE296340`), proves jitter-invariant `S_cross(f)` on chemical maps & `SBS17/28`, feeds `weft-audit` Habitat #5; optional break/TE/Tree-of-Life moonshot | **~65–70%** | **Stage 1 Local** (`3–8 GB`); **Stage 2 AWS** (`806 GB` Zoonomia HAL + GTDB) | Two-Speed `SANDBOX` (`Pre-CP0` / `DEV`) | `SEALED` | **`ACTIVE — READY FOR SANDBOX / SCOPE REVIEW`** |
| **3** | **`weft-hillclimb`** | **OPEN MULTI-TRACK R&D SANDBOX (STRICTLY NON-AUDIT):** 8 evaluated sequence-science hills (`3 TIER-1 CLIMB NOW`: `WEFT-Skeleton`, `WEFT-Fiber`, `WEFT-Repair`; `4 TIER-2 48h TOY GATES`: `WEFT-ScaleFree`, `WEFT-Ribo`, `WEFT-ProtDD`, `WEFT-Radon`; `1 DEFERRED`: `WEFT-Spacer`) | **3 High-Conviction + 4 Toy Gates** | **100% Local Toy / `DEV`** (`< 1–5 GB`, pure CPU/NumPy/Rust) | Two-Speed Multi-Track `SANDBOX` (`TRIAGE.md`) | `SEALED` *(per-track)* | **`ACTIVE — READY FOR WAVE 1 CLIMBS`** |

*(Optional Half-Day Local Credibility Add-On for Main Paper's Mutation Pillar: run `NanoSeq` Shared-Baseline Verdict + `Petljak ΔUNG` 9-pair test of `SBS2 vs SBS13` `+2..+7` locally `< 1 GB` without reviving `weft-forensics` as a standalone repo.)*

---

## Cleanly Killed & Archived Tracks (3 — Fast-Kill Funnel Wins!)

| Repo (`~/code/...`) | Kill Gate & Date | Commit & Report | `VAULT_FINAL` | Key Empirical Lessons Absorbed into `META_PLAN.md` §3.7 |
|---|---|---|---|---|
| `weft-chimera` | **KILLED AT `CP1`** (2026-12-01, Fable Pass 4 Steers 19–24) | `7888654` · [`weft-chimera/KILL_REPORT.md`](../../weft-chimera/KILL_REPORT.md) | **`SEALED`** | 100× post-filter `N` collapse from double-splits; repeat/mappability saturation (`2,016/2,016`); 1-line 3-mer baseline; on-vs-off geometric gate; no vs-bg rescue of null `dd`; live download check in `CP0` |
| `weft-microbe` | **KILLED AT `CP1`** (2026-12-02, Fable Pass 3) | `34cff21` · [`weft-microbe/KILL_REPORT.md`](../../weft-microbe/KILL_REPORT.md) | **`SEALED`** | Fixed-offset jitter kills $4^2$ RNA stems (`Rend-seq` `p=0.086`); raw-scale order-2 illusion (`ΔR²=+0.443` collapsed to log-additive `0.457` + G-count cubic `0.373`); spatial ACF (`N_dev=201`); negative held-out `ΔR²=-0.015` on `RNAfold`; practical niche bar |
| `weft-epidemiology` | **KILLED AT `CP0`** (2026-12-02, Fable Pass 1 pre-`CP0`) | `bf54f82` · [`weft-epidemiology/KILL_REPORT.md`](../../weft-epidemiology/KILL_REPORT.md) | **`SEALED`** | Clonal/phylogenetic effective-$N$ & censoring collapse (`0/5` *N. go*, `0/3` *M. tb* masking controls); raw Tobit/LMM FWER blowup (`0.538`) under genotype-dependent variance; **proved huge value of `Pre-CP0` Fable scope audit!** |

---

## Parked / Folded Repositories (3 — Cleanly Preserved, Not Active Standalone)

| Repo (`~/code/...`) | Disposition (2026-12-02) | What Was Salvaged & Where It Lives Now |
|---|---|---|
| `weft-rna` | **`PARKED — FOLDED INTO weft-audit`** (`PARKED.md`) | **Ishigami/Kinney 2024 risdiplam/branaplam MPSA** → `weft-audit` Habitat #1; **`RNAfold` vs. `RibonanzaNet` / `RiNALMo` DMS audit** → `weft-audit` Habitat #6. Fixed-offset RNA stem discovery & Dorado-only QC dropped per `weft-microbe` lessons. |
| `weft-ribo` | **`PARKED — FOLDED INTO weft-audit`** (`PARKED.md`) | **`choros` vs. `iXnos` vs. `Riboformer` Ribo-seq residual auditing** → `weft-audit` Habitat #6. Standalone mixed-radix antibiotic `dd` repo parked unless revisited later. |
| `weft-forensics` | **`PARKED — HEAVY GIAB BAMS DEFERRED`** (`PARKED.md`) | Heavy 50–200 GB multi-platform GIAB BAM streaming parked (niche risk per `weft-microbe` Arm 1B). Fast `< 1 GB` local **`NanoSeq` + `Petljak ΔUNG`** checks kept as optional half-day add-ons for the main paper's mutation-credibility section. |

---

## Stage-3 Release & Publication Checklist (Post-`CP4`)

| Target | Technical Report / Manuscript | Process Report PDF | Interactive Pages Site | Linked in `WEFT` Master Hub |
|---|:-:|:-:|:-:|:-:|
| **`weft-audit` (+ Mutation & Phase Credibility — Main Published Paper)** | [ ] | [ ] | [ ] | [ ] |
| **`weft-phase` (Companion / Potential Co-Headline Paper)** | [ ] | [ ] | [ ] | [ ] |
