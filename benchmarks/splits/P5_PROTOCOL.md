# P5 Pre-Registered Protocol: Locked 50/50 Pan-Cancer WGS Discovery & Confirmation Scan

*Registered 2026-11-28 BEFORE inspecting any PCAWG somatic mutation windows (while MAF download is in progress).*

## 1. Cohort & Locked Donor Split
- **Dataset:** Open-access ICGC PCAWG whole-genome consensus SNVs (`final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz`, GRCh37/`hg19`) paired with official Alexandrov et al. (2020, *Nature*) SigProfiler SBS per-sample per-trinucleotide posterior probabilities (`SigProfilier_PCAWG_WGS_probabilities_SBS.csv`).
- **Locked split:** `benchmarks/splits/pcawg_donor_split_v1.tsv` (`SHA256: 854ecdf287326dc16b7497f35b71e8d12a55a9299a8a95473eb7e37902631e2c`), created by `benchmarks/splits/register_pcawg_split.py` (`seed=20261128`) strictly from sample-sheet & signature-summary metadata.
  - **Discovery:** `920` unique donors
  - **Held-out Validation:** `911` unique donors
  - **Donor overlap:** `0`

## 2. Pre-Specified Signature Panel (14 Mutational Processes)
For each signature/family below, within each split (`discovery` or `validation`) independently, we assign a somatic SNV to signature $S$ if:
1. It is a single-nucleotide substitution (`Variant_Type == "SNP"`) on autosomes `chr1..chr22` or `chrX` matching `hg19` reference.
2. Its posterior probability $P(S \mid \text{sample}, \text{96-channel}) \ge 0.70$ (summed across member signatures for multi-SBS families such as `MMR_MSI`, `SBS7`, `SBS17`).
3. It matches the signature's primary pyrimidine reference base (`C` or `T`, reverse-complementing `G` or `A` so offset `0` is always the mutated pyrimidine).
4. **Deduplication:** At most ONE observation per unique `(chrom, pos)` within each `(split, signature)` cohort, eliminating recurrent hotspot or multi-specimen duplication.
5. **Cap per cohort (if huge):** To keep wall time fast and balanced across discovery/validation while retaining massive power, cap at `N_fg <= 100,000` unique loci (randomly subsampled with fixed tuple seed `SeedSequence([20261128, sig_id, split_id])` if a signature exceeds 100k unique loci, e.g. `SBS7a` UV).

Target signature cohorts (14):
| Cohort | COSMIC SBS Member(s) | Primary Pyrimidine | Biology / Expected Mechanism |
|---|---|---|---|
| `SBS1` | `SBS1` | `C` | 5mC deamination clock (CpG) |
| `SBS2` | `SBS2` | `C` | APOBEC3A/B `TpC>T` (positive control: 3/4-nt hairpin stems!) |
| `SBS13` | `SBS13` | `C` | APOBEC3A/B `TpC>G/A` (positive control: hairpin stems + UNG/REV1!) |
| `SBS3` | `SBS3` | `C` & `T` (run separately or `C`) | HRD / BRCA1/2 |
| `SBS4` | `SBS4` | `C` | Tobacco smoke benzo[a]pyrene (`C>A`) |
| `SBS5` | `SBS5` | `C` | Clock-like background |
| `SBS7a` | `SBS7a` | `C` | UV CPD (`TpC>T` / `CpC>T`) |
| `SBS7b` | `SBS7b` | `C` | UV CPD (`CpC>T` / extended dipyrimidine) |
| `SBS9` | `SBS9` | `T` | POLH somatic hypermutation (`T>G/C` in lymphoma) |
| `SBS12` | `SBS12` | `T` | Liver `T>C` signature (unknown etiology) |
| `SBS17a` | `SBS17a` | `T` | Esophageal/stomach `T>C` |
| `SBS17b` | `SBS17b` | `T` | Esophageal/stomach `T>G` (5-FU / ROS / T-run?) |
| `SBS18` | `SBS18` | `C` | ROS / 8-oxo-G (`C>A`) |
| `MMR_MSI` | `SBS6,SBS15,SBS21,SBS26,SBS44` | `C` | Mismatch repair deficiency (MSI) |
| `SBS22` | `SBS22` | `T` | Aristolochic acid (`T>A`) |
| `SBS40` | `SBS40` | `C` | Clock-like background |

*(Plus `SBS36` MUTYH if >= 2,000 unique loci per split!)*

## 3. Matched Local Controls & Pre-Discovery Null Calibration Gate
- **Window:** $\pm 15\text{ bp}$ flanking the mutated pyrimidine ($L = 30$, offsets `[-15..-1, +1..+15]`, $435$ order-2 pairs, $4{,}060$ order-3 triples).
- **Repeat-masking (primary):** Strictly uppercase (non-repeat) `hg19` across the full `31 bp` window for BOTH mutations and matched controls (eliminating microsatellite/Alu misalignment artifacts).
- **Matched local controls (`1:3` ratio):** For each mutated locus `(chrom, pos)`, search `±500 bp` (excluding `±32 bp` around `pos` and all mutated positions in that signature/split) for uppercase non-repeat `C`/`G` (or `T`/`A`) sites with **identical pyrimidine-oriented trinucleotide** `(-1, 0, +1)` and no `N`/lowercase in the `31 bp` window. Require at least `3` matched controls per locus (sampling exactly `3` without replacement).
- **WEFT permutation strata:** `(exact_trinucleotide × chrom)` with **`--exclude-offsets -1,1`**, `R = 2,000` stratified permutations (`k = 1, 2` across all cohorts, plus `k = 3` on cohorts with `N_fg >= 10,000`).
- **Pre-discovery null gate:** Before inspecting discovery hits, form matched WGS nulls directly from the extracted PCAWG controls (control #1 vs controls #2–#3 for every signature cohort) and verify `FWER <= 0.10` and `lambda_2 in [0.95, 1.05]`.

## 4. Discovery → Locked Validation Decision Rules (Pre-Registered)
1. **Discovery call threshold (discovery split ONLY):**
   - Within-signature FWER `p_adj <= 0.01` AND screen-wide BH FDR `q <= 0.05` across all tested `(signature, shape)` hypotheses of that order, AND **non-trivial distance beyond `mutation_motif`'s $\pm 2\text{ bp}$ ceiling** (`max(|off1|, |off2|) >= 3`) for the P5 beyond-$\pm 2\text{ bp}$ claim.
2. **Locked held-out validation confirmation (run ONCE after discovery freeze):**
   - A discovery hit `(sig, o1, o2)` is **CONFIRMED** if on the held-out validation donors:
     - Held-out within-signature FWER `p_adj_val <= 0.05` (and also report strict Bonferroni across the frozen discovery set), AND
     - Positive direction concordance: Pearson correlation $r(\text{LOR}_{\text{disc}}, \text{LOR}_{\text{val}}) > 0.50$ across the 16 double-centred $4 \times 4$ log-OR cells!
3. **Pre-registered `P5` success criterion (from `docs/THEORY_AND_PLAN.md` §5.1):**
   - At least **3 non-APOBEC COSMIC signatures** show reproducible (held-out FWER `p_adj <= 0.05` + LOR concordance) order-2 (or order-3) interactions extending beyond $\pm 2\text{ bp}$!
   - If fewer than 3 non-APOBEC signatures replicate beyond $\pm 2\text{ bp}$, report honestly and pivot headline per Kill Criterion #3 (`docs/THEORY_AND_PLAN.md` §5.2).

## 5. Head-to-Head Comparator Benchmarks (Same Locked Splits)
Compare WEFT directly against:
1. **`mutation_motif` ($\pm 2\text{ bp}$ ceiling):** Full 5-mer log-linear interaction span (`offsets in {-2, -1, +1, +2}`) — quantifies exact fraction of confirmed WEFT interactions strictly invisible beyond `±2 bp`.
2. **`pmsignature` (order-1 positional-independence model):** Fits independent position-wise flanking distributions across the exact same `±15 bp` window — quantifies exact Amari pure order-2 KL ($\operatorname{KL}_2$) and pure pairwise/structural hits (`WC_LOR`, zero-marginal couplings) invisible to order-1 models.
3. **Contiguous 9-mer span (`Baymer` $\pm 4\text{ bp}$ ceiling):** Quantifies confirmed interactions with `max(|o1|, |o2|) >= 5` or gapped couplings outside contiguous 9-mers.
