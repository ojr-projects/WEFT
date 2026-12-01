# WEFT Adventures — Live Multi-Track Portfolio Status Dashboard

*Single-glance orchestration dashboard for O.J.R. across all active and archived spin-off repositories, governed by [`META_PLAN.md`](META_PLAN.md).*

> **Last Updated:** 2026-12-01 (Post-`weft-chimera` `CP1` kill calibration: all 6 post-Chimera safeguards + targeted track restructures propagated to the 6 remaining repos before `CP0`.)
> **Frozen Foundation:** `~/code/WEFT` (`v1.0.0`, binary symlinked at `~/data/weft_shared/weft_v1_bin`)
> **Shared Read-Only Data Vault:** `~/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `models/`, `wong2018_loci/`, `spliceai_bench/`)

---

## Live Portfolio Matrix — Remaining Active Tracks (Ranked by Post-Chimera Success Odds)

| Odds Rank | Repo (`~/code/...`) | Prior Score | Updated Odds | Compute / Data Bottleneck Rank *(1 = Lightest, 6 = Heaviest)* | Stage-1 (`CP0`–`CP1`) Resource Profile | Stage-2 (`CP2`–`CP3`) Bottleneck | Current Checkpoint | `AUDIT_DEBT` | `VAULT_FINAL` | Status |
|---:|---|---:|---:|:---:|---|---|---|---|---|---|
| **1** | `weft-audit` | 8.7 | **~85%** | **4 / 6** *(Mixed Local + GPU)* | `5–15 GB`; SpliceAI/Wong/germline/DNAcycP2 local; `Borzoi`/`Evo 2 7B` needs AWS GPU (or precomputed) | **Heavy GPU (AWS `g5`/`g6`):** 10–12 FMs (`Evo 2`, `Borzoi`, `Enformer`, `AlphaGenome`, `RiNALMo`) | `CP0` | `GREEN` | `SEALED` | `ACTIVE (Restructured)` |
| **2** | `weft-microbe` | 8.0 | **~70–75%** | **2 / 6** *(Very Light Local)* | **`2–6 GB`, 100% Local (`<= 12T / 1h`):** compact bacterial genomes, `Rend-seq`, `Term-seq`, Zenodo bedMethyl | Moderate AWS CPU/GPU only for raw ONT POD5 re-calling or bulk `IMG/VR`×`GTDB` | `CP0` | `GREEN` | `SEALED` | `ACTIVE (Restructured)` |
| **3** | `weft-ribo` | 8.3 | **~65–70%** | **3 / 6** *(Light-Mod Local)* | **`3–10 GB`, Mostly Local (`<= 12T / 1h`):** *E. coli* `GSE86536`, yeast `GSE75897`/`145723`, Mikl PRF MPRA | Mod-Heavy AWS CPU/GPU: human disome-seq (`GSE141918`) alignments + `Riboformer` inference | `CP0` | `GREEN` | `SEALED` | `ACTIVE (Restructured)` |
| **4** | `weft-forensics` | 8.2 | **~75–80%** *(Seq-Error)*<br>**~40%** *(Repair/cfDNA)* | **5 / 6** *(Heavy Raw BAM I/O)* | **Split:** `NanoSeq` + `Petljak ΔUNG` `< 1 GB` Local; 5-platform GIAB `HG002` + `PRJNA842499` BAMs (`50–200 GB` streamed on **AWS**) | **Heavy AWS Disk/Network:** Cancer GIAB `HG008` (17 techs) + `SEQC2 HCC1395` BAM streaming | `CP0` | `GREEN` | `SEALED` | `ACTIVE (Restructured)` |
| **5** | `weft-phase` | 8.0 | **~60–65%** | **6 / 6** *(Light S1 → Heaviest S2)* | **`3–8 GB`, 100% Local (`<= 12T / 1h`):** yeast/mouse/human chemical dyads, cached PCAWG, 20 prokaryotes | **HEAVIEST (Mandatory AWS):** **Zoonomia 806 GB HAL** `hal2maf` + full GTDB Tree-of-Life + `AlphaGenome` GPU | `CP0` | `GREEN` | `SEALED` | `ACTIVE (Restructured)` |
| **6** | `weft-rna` | 7.8 | **~50–55%** | **1 / 6** *(Lightest Overall!)* | **`< 2 GB`, 100% Local (minutes!):** GLORI/eTAM-seq/BID-seq/UBS-seq/Ishigami MPSA compact tables + cached `hg38` | Moderate AWS GPU (`g5`/`g6`): `RibonanzaNet` / `RiNALMo 650M` bulk Ribonanza/DMS inference | `CP0` | `GREEN` | `SEALED` | `ACTIVE (Restructured)` |

---

## Archived / Killed Tracks (Clean Negative Results)

| Repo (`~/code/...`) | Prior Score | Kill Gate & Date | Commit & Report | `VAULT_FINAL` | Key Lessons Fed Back to Portfolio |
|---|---:|---|---|---|---|
| `weft-chimera` | 9.0 | **KILLED AT `CP1`** (2026-12-01, Fable Pass 4 Steers 19–24; `Intasome-WEFT` pivot declined) | Frozen @ `7888654` · [`weft-chimera/KILL_REPORT.md`](../../weft-chimera/KILL_REPORT.md) | **`SEALED (UNTOUCHED)`** | 100× post-filter `N` collapse from double-disjoint splits; repeat/mappability saturation (`2,016/2,016` on S1-END-seq); 1-line 3-mer baseline; on-vs-off geometric gate; no vs-background rescue of null `dd`; live download check in `CP0` |

### Parked / Secondary Tracks (Not Spawned as Separate Repos)
- **Track 8 — `WEFT-TSS` (`7.5 / 10`, salvaged from killed `WEFT-Cis` `4.5 / 10`):** Rolled into `weft-audit` as optional Domain #5 (`Puffin` vs. `ProCapNet` on K562 PRO-cap).
- **Track 9 — `WEFT-Prot` / `WEFT-Immuno` (`7.0 / 10`, PLM `7.5` / Repertoire `5.5`):** Deferred to Tier-2 until the native $A = 4$ wave clears `CP1`.

---

## Stage-2 Shared Infrastructure Trigger
- **`~/code/weft-core` (NOT CREATED YET):** Spawn **only after** `CP1` results identify which Class-A repos (`weft-audit`, `weft-forensics`, `weft-microbe`, `weft-rna`) survive the 48-hour kill funnel.
- **Sovereign Specialized Crates (NOT CREATED YET):** Build Rust crates inside `weft-phase` and/or `weft-ribo` **only after** their respective `CP1` audits clear.

---

## Release Trio & Master Hub Checklist (Stage 3 — Post-`CP4`, Survivors Only)

| Track | Technical Report PDF | Process Report PDF | Interactive Pages Site | Linked in `WEFT` Master Hub |
|---|:-:|:-:|:-:|:-:|
| `weft-audit` | [ ] | [ ] | [ ] | [ ] |
| `weft-microbe` | [ ] | [ ] | [ ] | [ ] |
| `weft-ribo` | [ ] | [ ] | [ ] | [ ] |
| `weft-forensics` | [ ] | [ ] | [ ] | [ ] |
| `weft-phase` | [ ] | [ ] | [ ] | [ ] |
| `weft-rna` | [ ] | [ ] | [ ] | [ ] |
| `weft-chimera` | *N/A (`KILL_REPORT.md`)* | *N/A* | *N/A* | *Archived* |
