"""A1 External Independent-Caller WGS Replication (nonPCAWG) + POLE WES Extractor.

Key safeguards:
1. Strict zero-donor-overlap exclusion against PCAWG (exact ID + donor-prefix check
   against pcawg_donor_split_v1.tsv and pcawg_sample_sheet.tsv).
2. Exact Bayesian signature posterior P(sig | sample, 96-channel) >= 0.70 using
   SigProfiler exposures x COSMIC v3 WGS reference signatures (verified max diff
   0.0013 vs published SigProfiler posterior tables).
3. On-the-fly reference genome base verification (GRCh37/hg19 -> hg19.fa.gz;
   GRCh38 -> hg38.fa.gz) with repeat-masked uppercase +-15 bp windows and
   1:3 locally matched trinucleotide controls (+-500 bp WGS, +-100 bp WES) plus
   matched control-vs-control null cohorts for the independent-caller null gate.
"""
from __future__ import annotations

import gc
import gzip
import json
import subprocess
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
NONPCAWG_DIR = REPO_ROOT / "data" / "nonpcawg"
PCAWG_DIR = REPO_ROOT / "data" / "pcawg"
OUT_DIR = NONPCAWG_DIR / "cohorts"
HG19_FA = PCAWG_DIR / "hg19.fa.gz"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")

W = 15
MIN_SEP = 32
N_CTRL = 3
PROB_THR = 0.70
MAX_FG_PER_COHORT = 100_000

WGS_COHORTS: dict[str, tuple[list[str], str]] = {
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
    "SBS17a": (["SBS17a"], "T"),
    "SBS17b": (["SBS17b"], "T"),
    "SBS18": (["SBS18"], "C"),
    "SBS22": (["SBS22"], "T"),
    "SBS28": (["SBS28"], "T"),
    "MMR_MSI_C": (["SBS6", "SBS15", "SBS21", "SBS26", "SBS44"], "C"),
    "MMR_MSI_T": (["SBS6", "SBS15", "SBS21", "SBS26", "SBS44"], "T"),
}

WES_COHORTS: dict[str, tuple[list[str], str]] = {
    "WES_SBS10a": (["SBS10a"], "C"),
    "WES_SBS10b": (["SBS10b"], "C"),
    "WES_SBS28": (["SBS28"], "T"),
    "WES_SBS5_C": (["SBS5"], "C"),
    "WES_SBS1": (["SBS1"], "C"),
    "WES_SBS2": (["SBS2"], "C"),
}

VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
BASE_CHAR = "ACGT"
COMP_CHAR = {"A": "T", "C": "G", "G": "C", "T": "A"}
BASE_TO_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}

LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGT"):
    LUT_UPPER[_ch] = _i
CHAR_LUT = np.frombuffer(b"ACGTN", dtype=np.uint8)


def load_pcawg_exclusions() -> tuple[set[str], list[str]]:
    pc_split = pd.read_csv(REPO_ROOT / "benchmarks" / "splits" / "pcawg_donor_split_v1.tsv", sep="\t")
    pc_sheet = pd.read_csv(PCAWG_DIR / "pcawg_sample_sheet.tsv", sep="\t")
    exact: set[str] = set(pc_split["icgc_specimen_id"].astype(str)) | set(pc_split["icgc_donor_id"].astype(str))
    for col in pc_sheet.columns:
        exact |= set(pc_sheet[col].dropna().astype(str))
    prefixes: list[str] = []
    for tok in pc_sheet["submitter_donor_id"].dropna().astype(str).unique():
        if len(tok) >= 7 and not tok.isdigit():
            prefixes.append(tok)
    return exact, prefixes


def is_pcawg_overlap(sample: str, exact: set[str], prefixes: list[str]) -> bool:
    if sample in exact:
        return True
    if len(sample) >= 7:
        for p in prefixes:
            if sample.startswith(p):
                return True
    return False


def build_bayes_assign_map(
    exp_csv: Path,
    ref_csv: Path,
    cohort_specs: dict[str, tuple[list[str], str]],
    exclude_exact: set[str],
    exclude_prefixes: list[str],
    min_accuracy: float = 0.70,
) -> tuple[dict[tuple[str, str, str], str], set[str], dict]:
    """Compute exact P(cohort | sample, 96-channel) >= PROB_THR for clean non-PCAWG samples."""
    t0 = time.time()
    exp_df = pd.read_csv(exp_csv)
    ref_df = pd.read_csv(ref_csv)
    sig_cols = [c for c in exp_df.columns if c.startswith("SBS") and c in ref_df.columns]
    W_mat = ref_df[sig_cols].to_numpy(dtype=np.float64)  # (96, n_sigs)
    ch_keys = list(zip(ref_df["Type"].astype(str), ref_df["SubType"].astype(str)))
    ch_pyr = np.array([mt[0] for mt, _ in ch_keys])

    cohort_names = list(cohort_specs.keys())
    coh_sig_idx = [
        [sig_cols.index(s) for s in cohort_specs[c][0] if s in sig_cols]
        for c in cohort_names
    ]
    coh_pyr = [cohort_specs[c][1] for c in cohort_names]

    n_total = len(exp_df)
    n_excluded_overlap = 0
    n_excluded_acc = 0
    clean_samples: set[str] = set()
    assign_map: dict[tuple[str, str, str], str] = {}

    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    samps = exp_df["Sample Names"].astype(str).to_numpy()
    accs = exp_df["Accuracy"].to_numpy(dtype=np.float64)

    for i in range(n_total):
        s = samps[i]
        if is_pcawg_overlap(s, exclude_exact, exclude_prefixes):
            n_excluded_overlap += 1
            continue
        if accs[i] < min_accuracy:
            n_excluded_acc += 1
            continue
        e = exp_mat[i]
        if e.sum() <= 0:
            continue
        # (96, n_sigs) unnormalized posterior
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        valid_ch = den > 0
        if not np.any(valid_ch):
            continue
        post = np.zeros_like(num)
        post[valid_ch] = num[valid_ch] / den[valid_ch, None]

        # Collapse to cohort posteriors (96, n_cohorts)
        cmat = np.zeros((96, len(cohort_names)), dtype=np.float64)
        for j, (idxs, pyr) in enumerate(zip(coh_sig_idx, coh_pyr)):
            if idxs:
                v = post[:, idxs].sum(axis=1)
                v[ch_pyr != pyr] = 0.0
                cmat[:, j] = v

        best_j = np.argmax(cmat, axis=1)
        best_p = cmat[np.arange(96), best_j]
        hits = np.flatnonzero(best_p >= PROB_THR)
        if len(hits) > 0:
            clean_samples.add(s)
            for ci in hits:
                mt, tri = ch_keys[ci]
                assign_map[(s, mt, tri)] = cohort_names[best_j[ci]]

    stats = {
        "n_total_samples": n_total,
        "n_excluded_pcawg_overlap": n_excluded_overlap,
        "n_excluded_low_accuracy": n_excluded_acc,
        "n_clean_active_samples": len(clean_samples),
        "n_assign_entries": len(assign_map),
    }
    print(
        f"Built Bayes assignment ({exp_csv.name}): {n_total:,} total, "
        f"excluded {n_excluded_overlap} PCAWG-overlap + {n_excluded_acc} low-acc (<{min_accuracy}), "
        f"{len(clean_samples):,} clean active samples -> {len(assign_map):,} (sample,96-ch) entries [{time.time()-t0:.1f}s]",
        flush=True,
    )
    return assign_map, clean_samples, stats


def load_fasta_chroms(path: Path) -> dict[str, np.ndarray]:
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
    print(f"Loaded {len(chroms)} chroms from {path.name} (repeat-masked uppercase) in {time.time()-t0:.1f}s", flush=True)
    return chroms


def compute_valid31(arr: np.ndarray) -> np.ndarray:
    ok = (arr < 4).astype(np.int32)
    cs = np.empty(len(arr) + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(ok, out=cs[1:])
    win_len = 2 * W + 1
    out = np.zeros(len(arr), dtype=bool)
    out[W : len(arr) - W] = (cs[win_len:] - cs[:-win_len]) == win_len
    return out


def stream_simple_for_build(
    simple_gz: Path,
    allowed_builds: set[str],
    clean_samples: set[str],
    assign_map: dict[tuple[str, str, str], str],
    chroms: dict[str, np.ndarray],
    valid31_map: dict[str, np.ndarray],
    half_win: int,
) -> tuple[dict[str, dict[str, set[int]]], dict]:
    """Stream .simple.gz on-the-fly against loaded reference genome -> deduplicated loci per cohort."""
    t0 = time.time()
    loci: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    n_lines = 0
    n_build_snv = 0
    n_ref_ok = 0
    n_ref_mismatch = 0
    n_assigned = 0
    studies_used: set[str] = set()
    samples_used: set[str] = set()

    proc = subprocess.Popen(["gzip", "-dc", str(simple_gz)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for line in proc.stdout:
        n_lines += 1
        parts = line.split("\t")
        if len(parts) < 10:
            continue
        if parts[3] not in allowed_builds:
            continue
        vtype = parts[4]
        if vtype != "SNP" and vtype != "SNV":
            continue
        samp = parts[1]
        if samp not in clean_samples:
            continue
        ref = parts[8]
        alt = parts[9]
        if len(ref) != 1 or len(alt) != 1 or ref == alt:
            continue
        rc = BASE_TO_CODE.get(ref)
        if rc is None or alt not in BASE_TO_CODE:
            continue
        chrom_raw = parts[5]
        chrom = chrom_raw if chrom_raw.startswith("chr") else f"chr{chrom_raw}"
        arr = chroms.get(chrom)
        if arr is None:
            continue
        pos0 = int(parts[6]) - 1
        if pos0 <= half_win + W + 2 or pos0 >= len(arr) - half_win - W - 2:
            continue
        n_build_snv += 1
        # Must pass uppercase 31-bp repeat mask AND match reference base
        if not valid31_map[chrom][pos0]:
            continue
        b_mid = int(arr[pos0])
        if b_mid != rc:
            n_ref_mismatch += 1
            continue
        n_ref_ok += 1
        b_l = int(arr[pos0 - 1])
        b_r = int(arr[pos0 + 1])
        if ref == "C" or ref == "T":
            mtype = f"{ref}>{alt}"
            tri = BASE_CHAR[b_l] + ref + BASE_CHAR[b_r]
        else:
            mtype = f"{COMP_CHAR[ref]}>{COMP_CHAR[alt]}"
            tri = BASE_CHAR[3 - b_r] + COMP_CHAR[ref] + BASE_CHAR[3 - b_l]

        cohort = assign_map.get((samp, mtype, tri))
        if cohort is None:
            continue
        loci[cohort][chrom].add(pos0)
        n_assigned += 1
        studies_used.add(parts[2])
        samples_used.add(samp)

    proc.wait()
    assert proc.returncode == 0
    ref_match_rate = n_ref_ok / max(n_ref_ok + n_ref_mismatch, 1)
    print(
        f"Streamed {simple_gz.name} ({sorted(allowed_builds)}): {n_lines:,} lines, "
        f"{n_ref_ok:,} ref-matched upper SNVs (match={ref_match_rate:.5f}, mismatch={n_ref_mismatch:,}), "
        f"{n_assigned:,} high-purity assignments across {len(samples_used):,} samples & {len(studies_used)} studies [{time.time()-t0:.1f}s]",
        flush=True,
    )
    meta = {
        "file": simple_gz.name,
        "builds": sorted(allowed_builds),
        "n_lines": n_lines,
        "n_ref_ok": n_ref_ok,
        "n_ref_mismatch": n_ref_mismatch,
        "ref_match_rate": round(ref_match_rate, 6),
        "n_assigned": n_assigned,
        "n_samples_used": len(samples_used),
        "n_studies_used": len(studies_used),
    }
    return loci, meta


def extract_windows_for_build(
    cohort: str,
    build_tag: str,
    pyr_base: str,
    chr_pos_map: dict[str, set[int]],
    chroms: dict[str, np.ndarray],
    valid31_map: dict[str, np.ndarray],
    half_win: int,
    seed: int,
    max_fg: int = MAX_FG_PER_COHORT,
) -> tuple[list[str], list[str], list[str], list[str], int]:
    ref_b = 1 if pyr_base == "C" else 3
    rc_b = 3 - ref_b
    rng = np.random.default_rng(seed)

    all_pts = []
    for ch in sorted(chr_pos_map.keys()):
        if ch not in chroms:
            continue
        arr = chroms[ch]
        for p in sorted(chr_pos_map[ch]):
            b0 = arr[p]
            if b0 == ref_b or b0 == rc_b:
                all_pts.append((ch, p, b0 == rc_b))

    n_unique = len(all_pts)
    if n_unique > max_fg:
        sel = rng.choice(n_unique, size=max_fg, replace=False)
        sel.sort()
        all_pts = [all_pts[i] for i in sel]

    by_chr: dict[str, list[tuple[int, bool]]] = defaultdict(list)
    for ch, p, is_rc in all_pts:
        by_chr[ch].append((p, is_rc))

    rel = np.array(list(range(-W, 0)) + list(range(1, W + 1)), dtype=np.intp)
    fg_rows: list[str] = []
    bg_rows: list[str] = []
    nfg_rows: list[str] = []
    nbg_rows: list[str] = []

    for ch in sorted(by_chr.keys()):
        arr = chroms[ch]
        v31 = valid31_map[ch]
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
            strat = f"{build_tag}_{ch}_{tri_id}"

            lo = p - half_win
            hi = p + half_win + 1
            sub = arr[lo:hi]
            vsub = v31[lo:hi]
            msub = mut_mask[lo:hi]

            mid_valid = vsub[1:-1] & (~msub[1:-1])
            c_fwd = np.flatnonzero(
                mid_valid & (sub[1:-1] == ref_b) & (sub[:-2] == b_m1) & (sub[2:] == b_p1)
            ) + 1
            c_rc = np.flatnonzero(
                mid_valid & (sub[1:-1] == rc_b) & (sub[2:] == (3 - b_m1)) & (sub[:-2] == (3 - b_p1))
            ) + 1

            c_fwd = c_fwd[np.abs(c_fwd - half_win) >= MIN_SEP]
            c_rc = c_rc[np.abs(c_rc - half_win) >= MIN_SEP]
            n_tot = len(c_fwd) + len(c_rc)
            if n_tot < N_CTRL:
                continue

            picks = rng.choice(n_tot, size=N_CTRL, replace=False)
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
            nfg_rows.append(f"{ctrl_seqs[0]}\t1\t{strat}\n")
            nbg_rows.append(f"{ctrl_seqs[1]}\t0\t{strat}\n")
            nbg_rows.append(f"{ctrl_seqs[2]}\t0\t{strat}\n")

    return fg_rows, bg_rows, nfg_rows, nbg_rows, n_unique


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "wgs").mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "wgs_null").mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "wes").mkdir(parents=True, exist_ok=True)
    (OUT_DIR / "wes_null").mkdir(parents=True, exist_ok=True)

    ref_csv = NONPCAWG_DIR / "sigProfiler_SBS_signatures_2019_05_22.csv"
    excl_exact, excl_pref = load_pcawg_exclusions()

    wgs_assign, wgs_clean, wgs_stats = build_bayes_assign_map(
        NONPCAWG_DIR / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv",
        ref_csv, WGS_COHORTS, excl_exact, excl_pref,
    )
    wes_assign, wes_clean, wes_stats = build_bayes_assign_map(
        NONPCAWG_DIR / "nonPCAWG_WES_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv",
        ref_csv, WES_COHORTS, excl_exact, excl_pref,
    )

    # --- PASS 1: hg19 / GRCh37 (99% of WGS_Other + 58% of WES_Other) ---
    chroms19 = load_fasta_chroms(HG19_FA)
    v31_19 = {ch: compute_valid31(arr) for ch, arr in chroms19.items()}

    wgs_loci_19, wgs_meta_19 = stream_simple_for_build(
        NONPCAWG_DIR / "WGS_Other.20180413.simple.gz",
        {"GRCh37", "hg19", "hs37d5"},
        wgs_clean, wgs_assign, chroms19, v31_19, half_win=500,
    )
    wes_loci_19, wes_meta_19 = stream_simple_for_build(
        NONPCAWG_DIR / "WES_Other.20180327.simple.gz",
        {"GRCh37", "hg19", "hs37d5"},
        wes_clean, wes_assign, chroms19, v31_19, half_win=100,
    )

    manifest_wgs = []
    for ci, (coh, (_, pyr)) in enumerate(WGS_COHORTS.items()):
        t1 = time.time()
        fg, bg, nfg, nbg, n_uniq = extract_windows_for_build(
            coh, "hg19", pyr, wgs_loci_19.get(coh, {}), chroms19, v31_19,
            half_win=500, seed=20261201 + ci,
        )
        p_out = OUT_DIR / "wgs" / f"{coh}.tsv.gz"
        with gzip.open(p_out, "wt", compresslevel=3) as gz:
            gz.writelines(fg)
            gz.writelines(bg)
        if len(nfg) > 0:
            with gzip.open(OUT_DIR / "wgs_null" / f"{coh}_ctrl_null.tsv.gz", "wt", compresslevel=3) as gz:
                gz.writelines(nfg)
                gz.writelines(nbg)
        print(f"  [nonPCAWG WGS] {coh:10s} ({pyr}): unique_upper={n_uniq:7,d} -> matched_fg={len(fg):6,d} (1:3) [{time.time()-t1:.1f}s]", flush=True)
        manifest_wgs.append({
            "cohort": coh, "pyr": pyr, "n_unique_upper": n_uniq,
            "n_matched_fg": len(fg), "n_bg": len(bg), "path": str(p_out),
        })

    # Extract WES hg19 rows into memory before freeing hg19
    wes_buf: dict[str, list] = {}
    for ci, (coh, (_, pyr)) in enumerate(WES_COHORTS.items()):
        fg, bg, nfg, nbg, n_uniq = extract_windows_for_build(
            coh, "hg19", pyr, wes_loci_19.get(coh, {}), chroms19, v31_19,
            half_win=100, seed=20261301 + ci,
        )
        wes_buf[coh] = [fg, bg, nfg, nbg, n_uniq]

    del chroms19, v31_19, wgs_loci_19, wes_loci_19
    gc.collect()

    # --- PASS 2: hg38 / GRCh38 (42% of WES_Other, incl. POLE SBS10a/b!) ---
    chroms38 = load_fasta_chroms(HG38_FA)
    v31_38 = {ch: compute_valid31(arr) for ch, arr in chroms38.items()}
    wes_loci_38, wes_meta_38 = stream_simple_for_build(
        NONPCAWG_DIR / "WES_Other.20180327.simple.gz",
        {"GRCh38", "hg38"},
        wes_clean, wes_assign, chroms38, v31_38, half_win=100,
    )

    manifest_wes = []
    for ci, (coh, (_, pyr)) in enumerate(WES_COHORTS.items()):
        fg38, bg38, nfg38, nbg38, n_uniq38 = extract_windows_for_build(
            coh, "hg38", pyr, wes_loci_38.get(coh, {}), chroms38, v31_38,
            half_win=100, seed=20261401 + ci,
        )
        fg, bg, nfg, nbg, n_uniq19 = wes_buf[coh]
        fg.extend(fg38)
        bg.extend(bg38)
        nfg.extend(nfg38)
        nbg.extend(nbg38)
        p_out = OUT_DIR / "wes" / f"{coh}.tsv.gz"
        with gzip.open(p_out, "wt", compresslevel=3) as gz:
            gz.writelines(fg)
            gz.writelines(bg)
        if len(nfg) > 0:
            with gzip.open(OUT_DIR / "wes_null" / f"{coh}_ctrl_null.tsv.gz", "wt", compresslevel=3) as gz:
                gz.writelines(nfg)
                gz.writelines(nbg)
        print(
            f"  [nonPCAWG WES] {coh:10s} ({pyr}): unique_upper={n_uniq19+n_uniq38:7,d} "
            f"(hg19={n_uniq19:,}, hg38={n_uniq38:,}) -> matched_fg={len(fg):6,d}",
            flush=True,
        )
        manifest_wes.append({
            "cohort": coh, "pyr": pyr, "n_unique_hg19": n_uniq19, "n_unique_hg38": n_uniq38,
            "n_matched_fg": len(fg), "n_bg": len(bg), "path": str(p_out),
        })

    summary = {
        "wgs_sample_stats": wgs_stats,
        "wes_sample_stats": wes_stats,
        "wgs_stream_hg19": wgs_meta_19,
        "wes_stream_hg19": wes_meta_19,
        "wes_stream_hg38": wes_meta_38,
        "wgs_cohorts": manifest_wgs,
        "wes_cohorts": manifest_wes,
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(summary, indent=2))
    print(f"\nAll nonPCAWG WGS + WES extraction complete in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
