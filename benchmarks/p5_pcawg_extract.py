"""P5 PCAWG WGS cohort extractor with fast vectorized repeat-masked +-500 bp
trinucleotide-matched control builder.

Verifies SHA256 of benchmarks/splits/pcawg_donor_split_v1.tsv before running.
Outputs compact WEFT TSV.GZ files per (split, cohort) plus matched control-vs-control
WGS null files for the pre-discovery calibration gate.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2] if False else Path(__file__).resolve().parents[1]
PCAWG_DIR = REPO_ROOT / "data" / "pcawg"
OUT_DIR = PCAWG_DIR / "cohorts"
SPLIT_TSV = REPO_ROOT / "benchmarks" / "splits" / "pcawg_donor_split_v1.tsv"
SHA_FILE = REPO_ROOT / "benchmarks" / "splits" / "SHA256SUMS"

W = 15  # +-15 bp flanking -> L = 30
HALF_WIN = 500
MIN_SEP = 32
N_CTRL = 3
PROB_THR = 0.70
MAX_FG_PER_COHORT = 100_000

# Pre-registered 16 cohorts (name -> (list of SBS columns, primary pyrimidine base 'C' or 'T'))
COHORT_SPECS: dict[str, tuple[list[str], str]] = {
    "SBS1": (["SBS1"], "C"),
    "SBS2": (["SBS2"], "C"),
    "SBS13": (["SBS13"], "C"),
    "SBS3_C": (["SBS3"], "C"),
    "SBS3_T": (["SBS3"], "T"),
    "SBS4": (["SBS4"], "C"),
    "SBS5_C": (["SBS5"], "C"),
    "SBS7a": (["SBS7a"], "C"),
    "SBS7b": (["SBS7b"], "C"),
    "SBS9": (["SBS9"], "T"),
    "SBS12": (["SBS12"], "T"),
    "SBS17a": (["SBS17a"], "T"),
    "SBS17b": (["SBS17b"], "T"),
    "SBS18": (["SBS18"], "C"),
    "SBS22": (["SBS22"], "T"),
    "SBS36": (["SBS36"], "C"),
    "SBS40_C": (["SBS40"], "C"),
    "MMR_MSI_C": (["SBS6", "SBS15", "SBS21", "SBS26", "SBS44"], "C"),
    "MMR_MSI_T": (["SBS6", "SBS15", "SBS21", "SBS26", "SBS44"], "T"),
}

VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
COMP_STR = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# Uppercase-only LUT: A=0, C=1, G=2, T=3, everything else (incl. lowercase repeats & N) = 4
LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
CHAR_LUT = np.frombuffer(b"ACGTN", dtype=np.uint8)


def verify_locked_split() -> pd.DataFrame:
    expected = SHA_FILE.read_text().strip().split()[0]
    h = hashlib.sha256()
    with open(SPLIT_TSV, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    actual = h.hexdigest()
    assert actual == expected, f"SPLIT SHA256 MISMATCH! expected={expected}, actual={actual}"
    print(f"[OK] Verified locked donor split SHA256: {actual}", flush=True)
    return pd.read_csv(SPLIT_TSV, sep="\t")


def build_prob_lookup(split_df: pd.DataFrame) -> tuple[dict[str, tuple[str, str]], dict[tuple[str, str, str], str]]:
    """Return:
      aliquot_map: aliquot_id -> (specimen_id, split)
      assign_map: (specimen_id, channel_6, tri_3mer) -> cohort_name (only when P >= PROB_THR)
    """
    t0 = time.time()
    aliquot_map: dict[str, tuple[str, str]] = {}
    valid_specs: set[str] = set()
    for row in split_df.itertuples(index=False):
        spec = str(row.icgc_specimen_id)
        sp = str(row.split)
        valid_specs.add(spec)
        for aid in str(row.aliquot_ids).split(","):
            aid = aid.strip()
            if aid:
                aliquot_map[aid] = (spec, sp)

    prob_path = PCAWG_DIR / "SigProfilier_PCAWG_WGS_probabilities_SBS.csv"
    df = pd.read_csv(prob_path)
    df = df[df["Sample"].isin(valid_specs)].reset_index(drop=True)
    print(f"Loaded SBS posterior probabilities: {len(df):,} rows for {df['Sample'].nunique():,} ICGC specimens ({time.time()-t0:.1f}s)", flush=True)

    # Compute matrix of cohort probabilities (n_rows, n_cohorts)
    cohort_names = list(COHORT_SPECS.keys())
    pyr_req = [COHORT_SPECS[c][1] for c in cohort_names]
    mut_pyr = df["Mutation Type"].str[0].to_numpy()
    pmat = np.zeros((len(df), len(cohort_names)), dtype=np.float32)
    for j, cname in enumerate(cohort_names):
        cols = [c for c in COHORT_SPECS[cname][0] if c in df.columns]
        if cols:
            vals = df[cols].sum(axis=1).to_numpy(dtype=np.float32)
            # Zero out rows whose pyrimidine base doesn't match cohort's primary pyrimidine
            vals[mut_pyr != pyr_req[j]] = 0.0
            pmat[:, j] = vals

    best_j = np.argmax(pmat, axis=1)
    best_p = pmat[np.arange(len(df)), best_j]
    keep = best_p >= PROB_THR

    assign_map: dict[tuple[str, str, str], str] = {}
    samples = df["Sample"].to_numpy()
    mtypes = df["Mutation Type"].to_numpy()
    msubs = df["Mutation Subtype"].to_numpy()
    for idx in np.flatnonzero(keep):
        assign_map[(samples[idx], mtypes[idx], msubs[idx])] = cohort_names[best_j[idx]]

    print(f"Built O(1) signature-assignment table: {len(assign_map):,} (specimen, 96-channel) entries at P >= {PROB_THR:.2f}", flush=True)
    return aliquot_map, assign_map


def stream_pcawg_maf(
    aliquot_map: dict[str, tuple[str, str]],
    assign_map: dict[tuple[str, str, str], str],
) -> dict[tuple[str, str], dict[str, set[int]]]:
    """Single-pass stream over PCAWG public MAF -> deduplicated (chrom -> set of 0-based pos) per (split, cohort)."""
    t0 = time.time()
    maf_path = PCAWG_DIR / "final_consensus_passonly.snv_mnv_indel.icgc.public.maf.gz"
    loci: dict[tuple[str, str], dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))

    # Use external gzip -dc for ~3x faster decompression than Python gzip
    proc = subprocess.Popen(["gzip", "-dc", str(maf_path)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    header_line = proc.stdout.readline().rstrip("\n").split("\t")
    col = {name: i for i, name in enumerate(header_line)}
    i_chr = col["Chromosome"]
    i_pos = col["Start_position"]
    i_vtype = col["Variant_Type"]
    i_ref = col["Reference_Allele"]
    i_alt = col["Tumor_Seq_Allele2"]
    i_tsb = col["Tumor_Sample_Barcode"]
    i_ctx = col["ref_context"]
    i_oxog = col["i_OXOGFAIL"]
    i_remap = col["i_REMAPFAIL"]
    i_near = col["i_snv_near_indel"]

    n_total = 0
    n_kept = 0
    for line in proc.stdout:
        n_total += 1
        parts = line.split("\t")
        if parts[i_vtype] != "SNP":
            continue
        if parts[i_oxog] == "True" or parts[i_remap] == "True" or parts[i_near] == "True":
            continue
        tsb = parts[i_tsb]
        info = aliquot_map.get(tsb)
        if info is None:
            continue
        chrom_raw = parts[i_chr]
        chrom = chrom_raw if chrom_raw.startswith("chr") else f"chr{chrom_raw}"
        if chrom not in VALID_CHROMS:
            continue
        ref = parts[i_ref]
        alt = parts[i_alt]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        ctx = parts[i_ctx]
        if len(ctx) < 12:
            continue
        tri_raw = ctx[9:12].upper()
        if "N" in tri_raw:
            continue

        # Orient to pyrimidine (C or T)
        if ref in ("C", "T"):
            mtype = f"{ref}>{alt}"
            tri = tri_raw
        elif ref in ("G", "A"):
            mtype = f"{ref.translate(COMP_STR)}>{alt.translate(COMP_STR)}"
            tri = tri_raw[::-1].translate(COMP_STR)
        else:
            continue

        spec, split = info
        cohort = assign_map.get((spec, mtype, tri))
        if cohort is None:
            continue
        pos0 = int(parts[i_pos]) - 1
        loci[(split, cohort)][chrom].add(pos0)
        n_kept += 1

    proc.wait()
    assert proc.returncode == 0, f"gzip -dc failed with code {proc.returncode}"
    print(f"Streamed {n_total:,} MAF records in {time.time()-t0:.1f}s -> {n_kept:,} high-purity signature SNV assignments", flush=True)
    return loci


def load_hg19_chroms(path: Path) -> dict[str, np.ndarray]:
    t0 = time.time()
    chroms: dict[str, np.ndarray] = {}
    cur = None
    chunks: list[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(path)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw_line in proc.stdout:
        if raw_line.startswith(b">"):
            if cur is not None and cur in VALID_CHROMS:
                chroms[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
            cur = raw_line[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in VALID_CHROMS:
            chunks.append(raw_line.rstrip(b"\r\n"))
    if cur is not None and cur in VALID_CHROMS and cur not in chroms:
        chroms[cur] = LUT_UPPER[np.frombuffer(b"".join(chunks), dtype=np.uint8)]
    proc.wait()
    print(f"Loaded {len(chroms)} hg19 chromosomes (repeat-masked uppercase) in {time.time()-t0:.1f}s", flush=True)
    return chroms


def compute_valid31(arr: np.ndarray) -> np.ndarray:
    """Boolean array where valid31[p] is True iff all bases in [p-W .. p+W] are uppercase ACGT (<4)."""
    ok = (arr < 4).astype(np.int32)
    cs = np.empty(len(arr) + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(ok, out=cs[1:])
    win_len = 2 * W + 1
    out = np.zeros(len(arr), dtype=bool)
    out[W : len(arr) - W] = (cs[win_len:] - cs[:-win_len]) == win_len
    return out


def extract_cohort(
    split: str,
    cohort: str,
    pyr_base: str,
    chr_pos_map: dict[str, set[int]],
    chroms: dict[str, np.ndarray],
    valid31_map: dict[str, np.ndarray],
    cohort_idx: int,
) -> dict:
    t0 = time.time()
    ref_b = 1 if pyr_base == "C" else 3  # C=1, T=3
    rc_b = 3 - ref_b                     # G=2, A=0
    split_id = 0 if split == "discovery" else 1
    rng = np.random.default_rng(np.random.SeedSequence([20261128, 500 + cohort_idx, split_id]))

    # Flatten all unique (chrom, pos) and subsample if > MAX_FG_PER_COHORT * 1.4 (before uppercase filter)
    all_pts = []
    for ch in sorted(chr_pos_map.keys()):
        if ch not in chroms:
            continue
        arr = chroms[ch]
        v31 = valid31_map[ch]
        lim = len(arr) - HALF_WIN - W - 2
        for p in sorted(chr_pos_map[ch]):
            if p > HALF_WIN + W + 2 and p < lim and v31[p]:
                b0 = arr[p]
                if b0 == ref_b or b0 == rc_b:
                    all_pts.append((ch, p, b0 == rc_b))

    n_upper_unique = len(all_pts)
    if n_upper_unique > MAX_FG_PER_COHORT:
        sel = rng.choice(n_upper_unique, size=MAX_FG_PER_COHORT, replace=False)
        sel.sort()
        all_pts = [all_pts[i] for i in sel]

    # Group selected loci by chromosome for fast vectorized lookup
    by_chr: dict[str, list[tuple[int, bool]]] = defaultdict(list)
    for ch, p, is_rc in all_pts:
        by_chr[ch].append((p, is_rc))

    rel = np.array(list(range(-W, 0)) + list(range(1, W + 1)), dtype=np.intp)
    fg_rows: list[str] = []
    bg_rows: list[str] = []
    null_fg_rows: list[str] = []
    null_bg_rows: list[str] = []
    make_null = (split == "discovery")

    for ch in sorted(by_chr.keys()):
        arr = chroms[ch]
        v31 = valid31_map[ch]
        # Fast mask of all mutated positions in this cohort on this chromosome
        mut_mask = np.zeros(len(arr), dtype=bool)
        for p_all in chr_pos_map[ch]:
            if 0 <= p_all < len(arr):
                mut_mask[p_all] = True

        for p, is_rc in by_chr[ch]:
            win = arr[p + rel]
            if is_rc:
                win = (3 - win[::-1]).astype(np.uint8)
            b_m1 = int(win[W - 1])
            b_p1 = int(win[W])
            tri_id = b_m1 * 4 + b_p1
            strat = f"{ch}_{tri_id}"

            lo = p - HALF_WIN
            hi = p + HALF_WIN + 1
            sub = arr[lo:hi]
            vsub = v31[lo:hi]
            msub = mut_mask[lo:hi]

            # Vectorized candidate search in +-500 bp (excluding +-MIN_SEP and mutated positions)
            mid_valid = vsub[1:-1] & (~msub[1:-1])
            c_fwd = np.flatnonzero(
                mid_valid & (sub[1:-1] == ref_b) & (sub[:-2] == b_m1) & (sub[2:] == b_p1)
            ) + 1
            c_rc = np.flatnonzero(
                mid_valid & (sub[1:-1] == rc_b) & (sub[2:] == (3 - b_m1)) & (sub[:-2] == (3 - b_p1))
            ) + 1

            c_fwd = c_fwd[np.abs(c_fwd - HALF_WIN) >= MIN_SEP]
            c_rc = c_rc[np.abs(c_rc - HALF_WIN) >= MIN_SEP]
            n_tot_cands = len(c_fwd) + len(c_rc)
            if n_tot_cands < N_CTRL:
                continue

            picks = rng.choice(n_tot_cands, size=N_CTRL, replace=False)
            ctrl_seqs = []
            nf = len(c_fwd)
            for pk in picks:
                if pk < nf:
                    cp = lo + int(c_fwd[pk])
                    cw = arr[cp + rel]
                else:
                    cp = lo + int(c_rc[pk - nf])
                    cw = (3 - arr[cp + rel][::-1]).astype(np.uint8)
                ctrl_seqs.append(CHAR_LUT[cw].tobytes().decode("ascii"))

            fg_seq = CHAR_LUT[win].tobytes().decode("ascii")
            fg_rows.append(f"{fg_seq}\t1\t{strat}\n")
            for cs in ctrl_seqs:
                bg_rows.append(f"{cs}\t0\t{strat}\n")
            if make_null:
                null_fg_rows.append(f"{ctrl_seqs[0]}\t1\t{strat}\n")
                null_bg_rows.append(f"{ctrl_seqs[1]}\t0\t{strat}\n")
                null_bg_rows.append(f"{ctrl_seqs[2]}\t0\t{strat}\n")

    n_matched = len(fg_rows)
    out_dir = OUT_DIR / split
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{cohort}.tsv.gz"
    with gzip.open(out_path, "wt", compresslevel=3) as gz:
        gz.writelines(fg_rows)
        gz.writelines(bg_rows)

    if make_null and n_matched > 0:
        null_dir = OUT_DIR / "null"
        null_dir.mkdir(parents=True, exist_ok=True)
        with gzip.open(null_dir / f"{cohort}_ctrl_null.tsv.gz", "wt", compresslevel=3) as gz:
            gz.writelines(null_fg_rows)
            gz.writelines(null_bg_rows)

    dt = time.time() - t0
    print(
        f"  [{split:10s}] {cohort:10s} ({pyr_base}): unique_upper={n_upper_unique:7,d} -> matched_fg={n_matched:6,d} (1:{N_CTRL}) [{dt:.1f}s]",
        flush=True,
    )
    return {
        "split": split,
        "cohort": cohort,
        "pyr": pyr_base,
        "n_unique_upper": n_upper_unique,
        "n_matched_fg": n_matched,
        "n_bg": len(bg_rows),
        "path": str(out_path),
    }


def main() -> None:
    t0 = time.time()
    split_df = verify_locked_split()
    aliquot_map, assign_map = build_prob_lookup(split_df)
    loci = stream_pcawg_maf(aliquot_map, assign_map)
    chroms = load_hg19_chroms(PCAWG_DIR / "hg19.fa.gz")
    print("Precomputing valid-31bp repeat-masked lookup arrays...", flush=True)
    valid31_map = {ch: compute_valid31(arr) for ch, arr in chroms.items()}

    manifest = []
    for c_idx, (cohort, (_, pyr)) in enumerate(COHORT_SPECS.items()):
        for split in ("discovery", "validation"):
            cmap = loci.get((split, cohort), {})
            row = extract_cohort(split, cohort, pyr, cmap, chroms, valid31_map, c_idx)
            manifest.append(row)

    man_path = OUT_DIR / "manifest.json"
    man_path.write_text(json.dumps(manifest, indent=2))
    print(f"\nExtraction complete in {time.time()-t0:.1f}s! Manifest saved to {man_path}", flush=True)


if __name__ == "__main__":
    main()
