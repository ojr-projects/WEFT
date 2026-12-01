# WEFT Adventures — Live Multi-Track Portfolio Status Dashboard

*Single-glance orchestration dashboard for O.J.R. across all 7 active Stage-1 spin-off repositories, governed by [`META_PLAN.md`](META_PLAN.md).*

> **Last Updated:** 2026-12-01 (Initial 7-repo scaffold complete; all tracks ready for `CP0`.)
> **Frozen Foundation:** `~/code/WEFT` (`v1.0.0`, binary symlinked at `~/data/weft_shared/weft_v1_bin`)
> **Shared Read-Only Data Vault:** `~/data/weft_shared/` (`hg38.fa.gz`, `pcawg/`, `nonpcawg/`, `models/`, `wong2018_loci/`, `spliceai_bench/`)

---

## Live Portfolio Matrix (Tracks 01–07)

| # | Repo (`~/code/...`) | Blueprint Score | Stage-1 Engine (`CP0`–`CP1`) | Current Checkpoint | `AUDIT_DEBT` | Open Steers | `VAULT_FINAL` | Compute Target | Track Status |
|---:|---|---:|---|---|---|---|---|---|---|
| **1** | `weft-chimera` | **9.0 / 10** | Frozen `weft v1.0` (`L=64` split `32 \|\| 32`) + Python | `CP0` | `GREEN` | `0` | `SEALED` | Local (Stage 1) | `ACTIVE — READY FOR CP0` |
| **2** | `weft-audit` | **8.7 / 10** | Frozen `weft v1.0` + Python GLM/cluster/dyad prototype | `CP0` | `GREEN` | `0` | `SEALED` | Local + AWS GPU (`Evo 2`/`Borzoi`) | `ACTIVE — READY FOR CP0` |
| **3** | `weft-ribo` | **8.3 / 10** | Python mixed-radix prototype + frozen `weft v1.0` | `CP0` | `GREEN` | `0` | `SEALED` | Local (Stage 1) / AWS (Stage 2) | `ACTIVE — READY FOR CP0` |
| **4** | `weft-forensics` | **8.2 / 10** *(8.9 Lead)* | Frozen `weft v1.0` + Python extractors | `CP0` | `GREEN` | `0` | `SEALED` | Local (`NanoSeq`/`Petljak`) + AWS (GIAB BAMs) | `ACTIVE — READY FOR CP0` |
| **5** | `weft-phase` | **8.0 / 10** | Python Slepian/DSP prototype + frozen `weft v1.0` | `CP0` | `GREEN` | `0` | `SEALED` | Local (Stage 1) / AWS (HAL & GTDB) | `ACTIVE — READY FOR CP0` |
| **6** | `weft-microbe` | **8.0 / 10** | Frozen `weft v1.0` + Python CDS-frame extractors | `CP0` | `GREEN` | `0` | `SEALED` | Local (Stage 1) / AWS (POD5 & IMG/VR) | `ACTIVE — READY FOR CP0` |
| **7** | `weft-rna` | **7.8 / 10** | Frozen `weft v1.0` + Python `L=128` `WC+GU` prototype | `CP0` | `GREEN` | `0` | `SEALED` | Local (Stage 1) / AWS GPU (`RiNALMo`) | `ACTIVE — READY FOR CP0` |

### Parked / Secondary Tracks (Not Spawned as Separate Repos)
- **Track 8 — `WEFT-TSS` (`7.5 / 10`, salvaged from killed `WEFT-Cis` `4.5 / 10`):** Optional ride-along benchmark inside `weft-audit` (`Puffin` vs. `ProCapNet` on K562 PRO-cap) if desired.
- **Track 9 — `WEFT-Prot` / `WEFT-Immuno` (`7.0 / 10`, PLM `7.5` / Repertoire `5.5`):** Deferred to Tier-2 until the native $A = 4$ wave clears `CP1`.

---

## Stage-2 Shared Infrastructure Trigger
- **`~/code/weft-core` (NOT CREATED YET):** Spawn **only after** `CP1` results identify which Class-A repos (`weft-chimera`, `weft-audit`, `weft-forensics`, `weft-microbe`, `weft-rna`) survive the 48-hour kill funnel.
- **Sovereign Specialized Crates (NOT CREATED YET):** Build Rust crates inside `weft-phase` and/or `weft-ribo` **only after** their respective `CP1` audits clear.

---

## Release Trio & Master Hub Checklist (Stage 3 — Post-`CP4`)
*(Check off each survivor as it ships all 3 release artifacts before expanding `WEFT/explainer/` into the Master Hub and launching publicity.)*

| Track | Technical Report PDF | Process Report PDF | Interactive Pages Site | Linked in `WEFT` Master Hub |
|---|:-:|:-:|:-:|:-:|
| `weft-chimera` | [ ] | [ ] | [ ] | [ ] |
| `weft-audit` | [ ] | [ ] | [ ] | [ ] |
| `weft-ribo` | [ ] | [ ] | [ ] | [ ] |
| `weft-forensics` | [ ] | [ ] | [ ] | [ ] |
| `weft-phase` | [ ] | [ ] | [ ] | [ ] |
| `weft-microbe` | [ ] | [ ] | [ ] | [ ] |
| `weft-rna` | [ ] | [ ] | [ ] | [ ] |
