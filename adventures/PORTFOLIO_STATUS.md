# WEFT Adventures — Live Multi-Track Portfolio Status Dashboard

*Single-glance orchestration dashboard for O.J.R., governed by [`META_PLAN.md`](META_PLAN.md).*

> **Last Updated:** 2026-12-04 (Major portfolio milestone: **`eccdna_investigation`** cleared **`AUDIT 3`**, **`weft-phase`** cleared **`AUDIT 2`**, **`weft-audit`** cleanly killed at `CP1-T1` for \$0 AWS, **`weft-hillclimb`** went `7/7` on gates, and two new standalone repos — **`weft-scalefree`** and **`chromatin-repair`** — are scaffolded and staged!)
> **Frozen Foundation:** `~/code/WEFT` (`v1.0.0`, binary symlinked at `~/data/weft_shared/weft_v1_bin`)
> **Shared Read-Only Data Vault:** `~/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `models/`, `wong2018_loci/`, `spliceai_bench/`)

---

## Active Flagship Engines, Open Sandbox & Newly Staged Repos (5)

| # | Repo (`~/code/...`) | Role in Portfolio | Current Stage / Mode | `VAULT_FINAL` | Status |
|---:|---|---|---|---|---|
| **1** | **`eccdna_investigation`** (`juncmech`) | **CONFIRMED FLAGSHIP (Non-WEFT):** Per-junction `Polθ/TMEJ` vs `c-NHEJ` & `ecDNA` repair deconvolution (`svCapture` `0.917`, `PCAWG` `0.9843`, `MODEL_CARD.md`) | **`AUDIT 3 CLEARED`** (`17265f5`) + Option B (`1-mm TINS` / `MMBIR`) | **`CONFIRMED`** (`HMF` sealed) | **`ACTIVE — PREPRINT / HARTWIG DAR READY`** |
| **2** | **`weft-phase`** | **CONFIRMED FLAGSHIP:** Kirchhoff rank-12 `WEFT-Phase-MC` map-free rotational chromatin spectrometer (`10/12` Tier-1 + `3/9` Tier-2 replicated on `VAL_DEV`) | **`AUDIT 2 CLEARED`** (`766b81a`) → `AUDIT 3` (`+2` Snyder `cfDNA`) | `SEALED` | **`ACTIVE — HEADING INTO AUDIT 3`** |
| **3** | **`weft-hillclimb`** | **OPEN MULTI-TRACK R&D SANDBOX (8 Chats):** `01_weft_skeleton`, `03_weft_repair`, `04_weft_scalefree`, `06_weft_protdd` at `AUDIT 1`; `05_weft_ribo` & `07_weft_radon` promoted; `02_weft_fiber` `v0.3`; `09_weft_snapback` & `10_weft_dupguard` pending Tier-2 review | Multi-Track Two-Speed `SANDBOX` / `AUDIT 1` | `SEALED` *(per-track)* | **`ACTIVE — 7/7 GATES PASSED`** |
| **4** | **`weft-scalefree`** | **STAGED UNIFIED METHODS FLAGSHIP:** Unifies `04_weft_scalefree` + `01_weft_skeleton` + `06_weft_protdd` (`ScaleFree-Skeleton`, exact $4\times 4$/$4^3$/$2^3$ conjoint cones, Matched-Fisher `dd`, Harmonic/SKAT) | **`PRE-INTAKE`** *(awaiting `AUDIT 1` clearance of `01`, `04`, `06`)* | `SEALED` | **`STAGED — READY POST-AUDIT-1`** |
| **5** | **`chromatin-repair`** | **STAGED BIOLOGY FLAGSHIP:** Bridges `WEFT-Phase-MC` + `juncmech` + `03_weft_repair` (`TMEJ` vs `c-NHEJ` & `ecDNA` nucleosome phasing + `REV1` `SBS13 C>G` rotational phase) | **`ON HOLD`** *(awaiting `AUDIT 3` closeout of `weft-phase` & `eccdna_investigation`)* | `SEALED` | **`STAGED — READY POST-AUDIT-3`** |

---

## Cleanly Killed & Archived Tracks (4 — Fast-Kill Funnel Wins!)

| Repo (`~/code/...`) | Kill Gate & Date | Commit & Report | `VAULT_FINAL` | Key Empirical Lessons Absorbed into `META_PLAN.md` §3.7 |
|---|---|---|---|---|
| `weft-audit` | **KILLED AT `CP1-T1`** (2026-12-04, Gate B `1/3` + Fable Pass 7 + Steer 31) | `66a6621` · [`weft-audit/KILL_REPORT.md`](../../weft-audit/KILL_REPORT.md) | **`SEALED`** | In-domain deep models (`Pangolin`) saturate fixed-offset local syntax; HARPE's lone pass was `~40%` plasmid-junction (`+17`/`+35`) + shared domain-shift (`r=0.96` between models, zero endogenous transfer); \$0 AWS spend! |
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
