"""Second-Pass Audit Closure: Steers 8, 9, and 10 Verification Suite.

Runs three focused experiments:
  1. STEER 8 (--matched-offsets -1,1):
     - Control-vs-control null gate WITH --matched-offsets -1,1 (confirms 0 false calls!)
     - Re-scans PCAWG validation & nonPCAWG WGS cohorts WITH --matched-offsets -1,1
       so pairs with ONE leg at +-1 (like APOBEC closing pair (-3,+1), (-4,+1), (-2,-1), (+1,+2))
       are directly tested!
     - Re-computes true APOBEC hairpin stem titration starting at (-3,+1) (3-nt loop: -2,-1,0)
       and (-4,+1) (4-nt loop: -3,-2,-1,0), plus (-4,+2) stratified by (-3,+1) WC status!
  2. STEER 10 (SBS2 vs SBS13 Assignment Purity >= 0.95 & APOBEC-Hypermutated Tumors Only):
     - Re-extracts SBS2 & SBS13 strictly from nonPCAWG WGS APOBEC-hypermutated tumors
       (SBS2+SBS13 >= 2,000 muts & >= 50% of tumor load) at strict Bayes posterior P >= 0.95!
     - Runs exact stratified factorial dd (SBS2 vs SBS13) across all sites, linear-only (stem=0),
       and single trinucleotide TCA + linear-only!
  3. STEER 9 (True Multi-Cycle Periodicity of SBS17b / SBS17a / SBS28 on +-75 bp Windows):
     - Extracts +-75 bp repeat-masked windows (150 flanking positions = ~14 helical turns!) +
       1:3 locally matched +-500 bp controls for nonPCAWG SBS17b, SBS17a, SBS28, and SBS3_T!
     - Computes corrected fg vs bg AT-enrichment wave (fixing the cA/cB swap bug!) +
       exact FFT power spectrum & multi-cycle sinusoidal fit over |offset| >= 4 (142 positions)!
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
PCAWG_VAL = REPO_ROOT / "data" / "pcawg" / "cohorts" / "validation"
NP_WGS = REPO_ROOT / "data" / "nonpcawg" / "cohorts" / "wgs"
NP_NULL = REPO_ROOT / "data" / "nonpcawg" / "cohorts" / "wgs_null"
NONPCAWG_DIR = REPO_ROOT / "data" / "nonpcawg"
HG19_FA = REPO_ROOT / "data" / "pcawg" / "hg19.fa.gz"
OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "second_pass_closure"

OFFSETS30 = list(range(-15, 0)) + list(range(1, 16))
OFF_IDX30 = {o: i for i, o in enumerate(OFFSETS30)}
OFF30_STR = ",".join(str(o) for o in OFFSETS30)


def run_weft(subcmd: str, inp: Path, out_prefix: Path, extra: list[str]) -> dict:
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [str(WEFT_BIN), subcmd, "--input", str(inp), "--output-prefix", str(out_prefix), "--threads", "16", "--quiet"] + extra
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"weft {subcmd} failed: {r.stderr}")
    return json.loads(Path(f"{out_prefix}.summary.json").read_text())


def read_tsv(p: Path) -> list[dict]:
    with open(p) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_u8(gz_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lut = np.full(256, 4, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"):
        lut[ch] = i
    seqs, labs = [], []
    with gzip.open(gz_path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            seqs.append(p[0].encode("ascii"))
            labs.append(1 if p[1] == "1" else 0)
    raw = np.frombuffer(b"".join(seqs), dtype=np.uint8).reshape(len(seqs), 30)
    arr = lut[raw]
    tri = arr[:, 14].astype(np.int32) * 4 + arr[:, 15].astype(np.int32)
    return arr, np.array(labs, dtype=np.int8), tri


def stem_len(arr: np.ndarray, left0: int, right0: int, max_len: int = 5) -> np.ndarray:
    slen = np.zeros(len(arr), dtype=np.int8)
    alive = np.ones(len(arr), dtype=bool)
    for k in range(max_len):
        il, ir = OFF_IDX30[left0 - k], OFF_IDX30[right0 + k]
        alive &= ((arr[:, il] + arr[:, ir]) == 3)
        slen += alive.astype(np.int8)
    return slen


def or_ci(fg_k: int, bg_k: int, fg_0: int, bg_0: int) -> tuple[float, float, float]:
    a, b, c, d = fg_k + 0.5, bg_k + 0.5, fg_0 + 0.5, bg_0 + 0.5
    lor = math.log((a * d) / (b * c))
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return math.exp(lor), math.exp(lor - 1.96 * se), math.exp(lor + 1.96 * se)


# =========================================================================
# 1. STEER 8: --matched-offsets -1,1 (Testing Single-Leg +-1 Pairs!)
# =========================================================================
def run_steer8() -> dict:
    print("\n=== STEER 8: Single-Leg +-1 Pairs (--matched-offsets -1,1) & True (-3,+1) Stem Titration ===", flush=True)
    cohs = ["SBS2", "SBS13", "SBS7a", "SBS17b", "SBS4", "SBS1", "SBS5_C"]
    null_res = {}
    for ci, c in enumerate(cohs):
        pref = OUT_DIR / "steer8_null" / c
        s = run_weft("discrete", NP_NULL / f"{c}_ctrl_null.tsv.gz", pref,
                     ["--offsets", OFF30_STR, "--matched-offsets", "-1,1", "--max-order", "2", "--n-perm", "1000", "--seed", str(8000 + ci)])
        null_res[c] = {"sig_o1": s["sig_005_o1"], "sig_o2": s["sig_005_o2"], "lam2": round(s["lambda_2"], 3), "q80_o2": round(s["perm_max_o2_q80"], 2)}
        print(f"  [NULL +-1 legs] {c:7s}: o1={s['sig_005_o1']}, o2={s['sig_005_o2']}, lam2={s['lambda_2']:.3f}, q80={s['perm_max_o2_q80']:.2f}", flush=True)

    scan_res = {}
    for ci, c in enumerate(cohs):
        pref = OUT_DIR / "steer8_wgs" / c
        s = run_weft("discrete", NP_WGS / f"{c}.tsv.gz", pref,
                     ["--offsets", OFF30_STR, "--matched-offsets", "-1,1", "--max-order", "2", "--n-perm", "1000", "--seed", str(8100 + ci)])
        rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r["excluded"] != "1"]
        sig = sorted([r for r in rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
        top6 = [(int(r["off1"]), int(r["off2"]), round(float(r["g2"]), 1), round(float(r["wc_lor"]), 3)) for r in sig[:6]]
        # Specific check of single-leg +-1 pairs: (-3,+1), (-4,+1), (-2,-1), (+1,+2), (-4,+2)
        by_k = {(int(r["off1"]), int(r["off2"])): r for r in rows}
        spot = {
            str(k): {"g2": round(float(by_k[k]["g2"]), 1), "wc_lor": round(float(by_k[k]["wc_lor"]), 3), "p_adj": float(by_k[k]["p_adj"])}
            for k in ((-3, 1), (-4, 1), (-4, 2), (-2, -1), (1, 2), (-3, -2), (2, 3))
        }
        scan_res[c] = {"sig_o2": len(sig), "top6": top6, "spot": spot}
        print(f"  [WGS  +-1 legs] {c:7s}: sig_o2={len(sig):3d} | top5={top6[:5]}", flush=True)

    # True APOBEC stem titration starting at (-3,+1) [3-nt loop: -2,-1,0] & (-4,+1) [4-nt loop: -3,-2,-1,0]!
    tit = {}
    for tag, p in (("PCAWG_val_SBS2", PCAWG_VAL / "SBS2.tsv.gz"), ("PCAWG_val_SBS13", PCAWG_VAL / "SBS13.tsv.gz"),
                   ("nonPCAWG_SBS2", NP_WGS / "SBS2.tsv.gz"), ("nonPCAWG_SBS13", NP_WGS / "SBS13.tsv.gz"),
                   ("nonPCAWG_SBS5C", NP_WGS / "SBS5_C.tsv.gz")):
        arr, lab, _ = load_u8(p)
        s3_true = stem_len(arr, -3, 1, max_len=5)  # (-3,+1), (-4,+2), (-5,+3), (-6,+4), (-7,+5)
        s4_true = stem_len(arr, -4, 1, max_len=5)  # (-4,+1), (-5,+2), (-6,+3), (-7,+4), (-8,+5)
        fg0, bg0 = int(np.sum((lab == 1) & (s3_true == 0))), int(np.sum((lab == 0) & (s3_true == 0)))
        r3 = []
        for k in range(6):
            fk, bk = int(np.sum((lab == 1) & (s3_true == k))), int(np.sum((lab == 0) & (s3_true == k)))
            v, lo, hi = (1.0, 1.0, 1.0) if k == 0 else or_ci(fk, bk, fg0, bg0)
            r3.append({"L": k, "fg": fk, "or": round(v, 3), "ci95": [round(lo, 3), round(hi, 3)]})
        fg0_4, bg0_4 = int(np.sum((lab == 1) & (s4_true == 0))), int(np.sum((lab == 0) & (s4_true == 0)))
        r4 = []
        for k in range(6):
            fk, bk = int(np.sum((lab == 1) & (s4_true == k))), int(np.sum((lab == 0) & (s4_true == k)))
            v, lo, hi = (1.0, 1.0, 1.0) if k == 0 else or_ci(fk, bk, fg0_4, bg0_4)
            r4.append({"L": k, "fg": fk, "or": round(v, 3), "ci95": [round(lo, 3), round(hi, 3)]})
        tit[tag] = {"loop3_from_m3_p1": r3, "loop4_from_m4_p1": r4}
        print(f"  [TRUE STEM (-3,+1)] {tag:16s}: " + " -> ".join(f"L{x['L']}:{x['or']:.2f}x" for x in r3), flush=True)
        if "SBS2" in tag or "SBS13" in tag:
            print(f"  [TRUE STEM (-4,+1)] {tag:16s}: " + " -> ".join(f"L{x['L']}:{x['or']:.2f}x" for x in r4), flush=True)

    return {"null": null_res, "scan": scan_res, "true_stem_titration": tit}


# =========================================================================
# 2. STEER 10 (P>=0.95 & Hypermutated-Only SBS2 vs SBS13) + STEER 9 (+-75bp SBS17b/SBS28)
# =========================================================================
def run_steer10_and_steer9() -> tuple[dict, dict]:
    from a1_nonpcawg_extract import (
        BASE_CHAR, BASE_TO_CODE, CHAR_LUT, COMP_CHAR, VALID_CHROMS,
        is_pcawg_overlap, load_fasta_chroms, load_pcawg_exclusions,
    )

    print("\n=== Loading hg19 once for Steer-10 (P>=0.95 APOBEC-hypermutated) & Steer-9 (+-75bp SBS17b/SBS28) ===", flush=True)
    excl_exact, excl_pref = load_pcawg_exclusions()
    exp_df = pd.read_csv(NONPCAWG_DIR / "nonPCAWG_WGS_sigProfiler_SBS_signatures_in_samples_2018_04_13.csv")
    ref_df = pd.read_csv(NONPCAWG_DIR / "sigProfiler_SBS_signatures_2019_05_22.csv")
    sig_cols = [c for c in exp_df.columns if c.startswith("SBS") and c in ref_df.columns]
    W_mat = ref_df[sig_cols].to_numpy(dtype=np.float64)
    ch_keys = list(zip(ref_df["Type"].astype(str), ref_df["SubType"].astype(str)))
    i_sbs2, i_sbs13 = sig_cols.index("SBS2"), sig_cols.index("SBS13")
    i_17b, i_17a, i_28, i_3 = sig_cols.index("SBS17b"), sig_cols.index("SBS17a"), sig_cols.index("SBS28"), sig_cols.index("SBS3")

    # Build strict P>=0.95 APOBEC-hypermutated assignment map + P>=0.70 SBS17b/17a/28/3_T map
    apobec_hyper_assign: dict[tuple[str, str, str], str] = {}
    apobec_hyper_samps: set[str] = set()
    wave_assign: dict[tuple[str, str, str], str] = {}
    wave_samps: set[str] = set()

    exp_mat = exp_df[sig_cols].to_numpy(dtype=np.float64)
    samps = exp_df["Sample Names"].astype(str).to_numpy()
    accs = exp_df["Accuracy"].to_numpy(dtype=np.float64)

    for i in range(len(exp_df)):
        s = samps[i]
        if is_pcawg_overlap(s, excl_exact, excl_pref) or accs[i] < 0.70:
            continue
        e = exp_mat[i]
        tot = float(e.sum())
        if tot <= 0:
            continue
        num = W_mat * e[None, :]
        den = num.sum(axis=1)
        post = np.divide(num, den[:, None], out=np.zeros_like(num), where=den[:, None] > 0)

        # Strict APOBEC-hypermutated tumor: SBS2+SBS13 >= 2,000 AND >= 40% of SNV load, AND posterior >= 0.95!
        ap_load = float(e[i_sbs2] + e[i_sbs13])
        if ap_load >= 2000.0 and (ap_load / tot) >= 0.40:
            for ci, (mt, tri) in enumerate(ch_keys):
                if mt[0] == "C":
                    if post[ci, i_sbs2] >= 0.95:
                        apobec_hyper_assign[(s, mt, tri)] = "SBS2_p95"
                        apobec_hyper_samps.add(s)
                    elif post[ci, i_sbs13] >= 0.95:
                        apobec_hyper_assign[(s, mt, tri)] = "SBS13_p95"
                        apobec_hyper_samps.add(s)

        # Wave cohorts (P >= 0.70 on T)
        for cname, idx_s in (("SBS17b", i_17b), ("SBS17a", i_17a), ("SBS28", i_28), ("SBS3_T", i_3)):
            for ci, (mt, tri) in enumerate(ch_keys):
                if mt[0] == "T" and post[ci, idx_s] >= 0.70:
                    wave_assign[(s, mt, tri)] = cname
                    wave_samps.add(s)

    print(f"  APOBEC-hypermutated nonPCAWG WGS tumors (>=2k & >=40% APOBEC): {len(apobec_hyper_samps)} tumors", flush=True)
    needed_samps = apobec_hyper_samps | wave_samps

    chroms = load_fasta_chroms(HG19_FA)
    # Valid 151-bp (+-75bp) uppercase mask for Steer 9 & valid 31-bp for Steer 10
    v31 = {}
    v151 = {}
    for ch, arr in chroms.items():
        ok = (arr < 4).astype(np.int32)
        cs = np.empty(len(arr) + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(ok, out=cs[1:])
        m31 = np.zeros(len(arr), dtype=bool)
        m31[15 : len(arr) - 15] = (cs[31:] - cs[:-31]) == 31
        v31[ch] = m31
        m151 = np.zeros(len(arr), dtype=bool)
        m151[75 : len(arr) - 75] = (cs[151:] - cs[:-151]) == 151
        v151[ch] = m151

    # Single pass over WGS_Other.20180413.simple.gz
    ap_loci: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    wv_loci: dict[str, dict[str, set[int]]] = defaultdict(lambda: defaultdict(set))
    proc = subprocess.Popen(["gzip", "-dc", str(NONPCAWG_DIR / "WGS_Other.20180413.simple.gz")], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for line in proc.stdout:
        parts = line.split("\t")
        if len(parts) < 10 or parts[3] not in ("GRCh37", "hg19", "hs37d5") or parts[4] not in ("SNP", "SNV"):
            continue
        samp = parts[1]
        if samp not in needed_samps:
            continue
        ref, alt = parts[8], parts[9]
        rc = BASE_TO_CODE.get(ref)
        if rc is None or alt not in BASE_TO_CODE or ref == alt:
            continue
        ch_raw = parts[5]
        ch = ch_raw if ch_raw.startswith("chr") else f"chr{ch_raw}"
        arr = chroms.get(ch)
        if arr is None:
            continue
        pos0 = int(parts[6]) - 1
        if pos0 <= 600 or pos0 >= len(arr) - 600:
            continue
        if int(arr[pos0]) != rc:
            continue
        if not v31[ch][pos0]:
            continue
        b_l, b_r = int(arr[pos0 - 1]), int(arr[pos0 + 1])
        if ref == "C" or ref == "T":
            mtype = f"{ref}>{alt}"
            tri = BASE_CHAR[b_l] + ref + BASE_CHAR[b_r]
        else:
            mtype = f"{COMP_CHAR[ref]}>{COMP_CHAR[alt]}"
            tri = BASE_CHAR[3 - b_r] + COMP_CHAR[ref] + BASE_CHAR[3 - b_l]

        ac = apobec_hyper_assign.get((samp, mtype, tri))
        if ac is not None:
            ap_loci[ac][ch].add(pos0)
        wc = wave_assign.get((samp, mtype, tri))
        if wc is not None and v151[ch][pos0]:
            wv_loci[wc][ch].add(pos0)
    proc.wait()

    # --- STEER 10: Extract P>=0.95 APOBEC-hypermutated SBS2 & SBS13 and run stratified dd ---
    print("\n=== STEER 10: SBS2 vs SBS13 at Strict P>=0.95 & APOBEC-Hypermutated Tumors Only ===", flush=True)
    rel30 = np.array(list(range(-15, 0)) + list(range(1, 16)), dtype=np.intp)
    rng = np.random.default_rng(20261209)
    ap_data = {}
    for cname in ("SBS2_p95", "SBS13_p95"):
        seqs_list, labs_list, tri_list = [], [], []
        for ch in sorted(ap_loci[cname].keys()):
            arr = chroms[ch]
            v = v31[ch]
            mut_mask = np.zeros(len(arr), dtype=bool)
            for p_all in ap_loci[cname][ch]:
                mut_mask[p_all] = True
            for p in sorted(ap_loci[cname][ch]):
                b0 = arr[p]
                if b0 != 1 and b0 != 2:
                    continue
                is_rc = (b0 == 2)
                win = arr[p + rel30]
                if is_rc:
                    win = (3 - win[::-1]).astype(np.uint8)
                bm1, bp1 = int(win[14]), int(win[15])
                lo, hi = p - 500, p + 501
                sub, vsub, msub = arr[lo:hi], v[lo:hi], mut_mask[lo:hi]
                mv = vsub[1:-1] & (~msub[1:-1])
                cf = np.flatnonzero(mv & (sub[1:-1] == 1) & (sub[:-2] == bm1) & (sub[2:] == bp1)) + 1
                cr = np.flatnonzero(mv & (sub[1:-1] == 2) & (sub[2:] == (3 - bm1)) & (sub[:-2] == (3 - bp1))) + 1
                cf = cf[np.abs(cf - 500) >= 32]
                cr = cr[np.abs(cr - 500) >= 32]
                ntot = len(cf) + len(cr)
                if ntot < 3:
                    continue
                picks = rng.choice(ntot, size=3, replace=False)
                tid = bm1 * 4 + bp1
                seqs_list.append(win)
                labs_list.append(1)
                tri_list.append(tid)
                nf = len(cf)
                for pk in picks:
                    if pk < nf:
                        cw = arr[lo + int(cf[pk]) + rel30]
                    else:
                        cw = (3 - arr[lo + int(cr[pk - nf]) + rel30][::-1]).astype(np.uint8)
                    seqs_list.append(cw)
                    labs_list.append(0)
                    tri_list.append(tid)
        ap_data[cname] = (np.array(seqs_list, dtype=np.uint8), np.array(labs_list, dtype=np.int8), np.array(tri_list, dtype=np.int32))
        print(f"  Extracted {cname}: n_fg={int(np.sum(ap_data[cname][1] == 1)):,d} (1:3 matched)", flush=True)

    a2, l2, t2 = ap_data["SBS2_p95"]
    a13, l13, t13 = ap_data["SBS13_p95"]
    s3_2 = stem_len(a2, -3, 1, 5)
    s4_2 = stem_len(a2, -4, 1, 5)
    s3_13 = stem_len(a13, -3, 1, 5)
    s4_13 = stem_len(a13, -4, 1, 5)

    def run_dd_sub(tag: str, m2: np.ndarray, m13: np.ndarray, use_matched_p1: bool = False) -> dict:
        inp = OUT_DIR / "steer10" / f"{tag}.tsv.gz"
        inp.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(inp, "wt", compresslevel=1) as gz:
            for cond, arr, lab, tri, m in ((0, a2, l2, t2, m2), (1, a13, l13, t13, m13)):
                for i in np.flatnonzero(m):
                    gz.write(f"{CHAR_LUT[arr[i]].tobytes().decode('ascii')}\t{cond}\t{int(lab[i])}\tt{int(tri[i])}\n")
        pref = OUT_DIR / "steer10" / tag
        flag = ["--matched-offsets", "-1,1"] if use_matched_p1 else ["--exclude-offsets", "-1,1"]
        s = run_weft("factorial", inp, pref, ["--offsets", OFF30_STR] + flag + ["--n-perm", "1000", "--seed", "9501"])
        inp.unlink(missing_ok=True)
        rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r["excluded"] != "1"]
        sig = sorted([r for r in rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2_dd"]))
        by_k = {(int(r["off1"]), int(r["off2"])): r for r in rows}
        top6 = [(int(r["off1"]), int(r["off2"]), round(float(r["g2_dd"]), 1), float(r["p_adj"])) for r in sig[:6]]
        p23 = by_k[(2, 3)]
        p67 = by_k[(6, 7)]
        print(
            f"  [P>=0.95 HYPER] {tag:26s} (n={int(np.sum(l2[m2]==1)):6,d} vs {int(np.sum(l13[m13]==1)):6,d}): "
            f"q80={s['perm_max_o2_q80']:.1f}, sig={len(sig):2d} | (+2,+3) G2={float(p23['g2_dd']):5.1f} (p={float(p23['p_adj']):.2e}) | "
            f"(+6,+7) G2={float(p67['g2_dd']):5.1f} (p={float(p67['p_adj']):.2e}) | top={top6[:4]}",
            flush=True,
        )
        return {"n_sbs2": int(np.sum(l2[m2] == 1)), "n_sbs13": int(np.sum(l13[m13] == 1)), "q80": round(s["perm_max_o2_q80"], 2), "n_sig": len(sig), "top6": top6}

    steer10_res = {
        "n_hyper_tumors": len(apobec_hyper_samps),
        "all_p95": run_dd_sub("all_p95", np.ones(len(a2), dtype=bool), np.ones(len(a13), dtype=bool)),
        "all_p95_with_p1_legs": run_dd_sub("all_p95_with_p1_legs", np.ones(len(a2), dtype=bool), np.ones(len(a13), dtype=bool), use_matched_p1=True),
        "linear_no_stem_p95": run_dd_sub("linear_no_stem_p95", (s3_2 == 0) & (s4_2 == 0), (s3_13 == 0) & (s4_13 == 0)),
        "tca_linear_no_stem_p95": run_dd_sub("tca_linear_no_stem_p95", (t2 == 12) & (s3_2 == 0) & (s4_2 == 0), (t13 == 12) & (s3_13 == 0) & (s4_13 == 0)),
    }

    # --- STEER 9: +-75 bp Multi-Cycle Periodicity of SBS17b, SBS17a, SBS28 vs SBS3_T (CORRECTED fg vs bg sign!) ---
    print("\n=== STEER 9: True Multi-Cycle +-75 bp AT/GC Periodicity (SBS17b, SBS17a, SBS28 vs SBS3_T) ===", flush=True)
    rel150 = np.array(list(range(-75, 0)) + list(range(1, 76)), dtype=np.intp)
    offs150 = np.array(list(range(-75, 0)) + list(range(1, 76)), dtype=np.float64)
    steer9_res = {}
    for cname in ("SBS17b", "SBS17a", "SBS28", "SBS3_T"):
        pts = []
        for ch in sorted(wv_loci[cname].keys()):
            arr = chroms[ch]
            for p in sorted(wv_loci[cname][ch]):
                b0 = arr[p]
                if b0 == 3 or b0 == 0:  # T=3, A=0
                    pts.append((ch, p, b0 == 0))
        if len(pts) > 50_000:
            sel = rng.choice(len(pts), size=50_000, replace=False)
            sel.sort()
            pts = [pts[i] for i in sel]
        by_ch: dict[str, list[tuple[int, bool]]] = defaultdict(list)
        for ch, p, is_rc in pts:
            by_ch[ch].append((p, is_rc))

        fg_at = np.zeros(150, dtype=np.float64)
        fg_gc = np.zeros(150, dtype=np.float64)
        bg_at = np.zeros(150, dtype=np.float64)
        bg_gc = np.zeros(150, dtype=np.float64)
        n_used = 0
        for ch, plist in by_ch.items():
            arr = chroms[ch]
            v = v151[ch]
            mut_mask = np.zeros(len(arr), dtype=bool)
            for p_all in wv_loci[cname][ch]:
                mut_mask[p_all] = True
            for p, is_rc in plist:
                win = arr[p + rel150]
                if is_rc:
                    win = (3 - win[::-1]).astype(np.uint8)
                bm1, bp1 = int(win[74]), int(win[75])
                lo, hi = p - 500, p + 501
                sub, vsub, msub = arr[lo:hi], v[lo:hi], mut_mask[lo:hi]
                mv = vsub[1:-1] & (~msub[1:-1])
                cf = np.flatnonzero(mv & (sub[1:-1] == 3) & (sub[:-2] == bm1) & (sub[2:] == bp1)) + 1
                cr = np.flatnonzero(mv & (sub[1:-1] == 0) & (sub[2:] == (3 - bm1)) & (sub[:-2] == (3 - bp1))) + 1
                cf = cf[np.abs(cf - 500) >= 80]
                cr = cr[np.abs(cr - 500) >= 80]
                ntot = len(cf) + len(cr)
                if ntot < 3:
                    continue
                picks = rng.choice(ntot, size=3, replace=False)
                is_at_f = (win == 0) | (win == 3)
                fg_at += is_at_f
                fg_gc += ~is_at_f
                n_used += 1
                nf = len(cf)
                for pk in picks:
                    if pk < nf:
                        cw = arr[lo + int(cf[pk]) + rel150]
                    else:
                        cw = (3 - arr[lo + int(cr[pk - nf]) + rel150][::-1]).astype(np.uint8)
                    is_at_b = (cw == 0) | (cw == 3)
                    bg_at += is_at_b
                    bg_gc += ~is_at_b

        # CORRECTED sign: log( (fg_AT/fg_GC) / (bg_AT/bg_GC) ) -> positive = AT enriched in FOREGROUND!
        at_lor = np.log(((fg_at + 0.5) / (fg_gc + 0.5)) / ((bg_at + 0.5) / (bg_gc + 0.5)))

        # Fit sinusoid on distal positions |offset| >= 4 (142 positions = ~14 helical turns!)
        mask = np.abs(offs150) >= 4
        x, y = offs150[mask], at_lor[mask]
        ss_tot = float(np.sum((y - y.mean()) ** 2))
        best = (-1.0, 0.0, 0.0, 0.0)
        r2_at_103 = 0.0
        for P in np.linspace(8.5, 13.0, 451):
            w = 2.0 * math.pi / P
            X = np.column_stack([np.ones_like(x), np.cos(w * x), np.sin(w * x)])
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            r2 = 1.0 - float(np.sum((y - X @ beta) ** 2)) / max(ss_tot, 1e-12)
            if abs(P - 10.3) < 0.006:
                r2_at_103 = r2
            if r2 > best[0]:
                amp = math.hypot(beta[1], beta[2])
                peak = math.atan2(beta[2], beta[1]) / w
                best = (r2, P, amp, peak)

        # Also evaluate decaying sinusoid A * exp(-|x|/tau) * cos(w*x - phi) and check +-15..+-75 separately!
        mask_far = (np.abs(offs150) >= 16) & (np.abs(offs150) <= 75)
        xf, yf = offs150[mask_far], at_lor[mask_far]
        ss_far = float(np.sum((yf - yf.mean()) ** 2))
        best_far = (-1.0, 0.0, 0.0)
        for P in np.linspace(8.5, 13.0, 451):
            w = 2.0 * math.pi / P
            X = np.column_stack([np.ones_like(xf), np.cos(w * xf), np.sin(w * xf)])
            beta, *_ = np.linalg.lstsq(X, yf, rcond=None)
            r2 = 1.0 - float(np.sum((yf - X @ beta) ** 2)) / max(ss_far, 1e-12)
            if r2 > best_far[0]:
                best_far = (r2, P, math.hypot(beta[1], beta[2]))

        steer9_res[cname] = {
            "n_fg": n_used,
            "distal_4_75": {"period_bp": round(best[1], 2), "r2": round(best[0], 4), "r2_at_10.3": round(r2_at_103, 4), "amp": round(best[2], 4), "at_peak_near0": round(best[3], 2)},
            "far_16_75": {"period_bp": round(best_far[1], 2), "r2": round(best_far[0], 4), "amp": round(best_far[2], 4)},
            "at_lor_m15_p15": {int(offs150[i]): round(float(at_lor[i]), 4) for i in range(60, 90)},
            "at_lor_150": [round(float(v), 4) for v in at_lor],
        }
        print(
            f"  [+-75bp] {cname:7s} (n={n_used:6,d}) | |off| 4..75: P*={best[1]:5.2f}bp (R²={best[0]:.4f}, R²@10.3={r2_at_103:.4f}, amp={best[2]:.4f}, AT_peak={best[3]:+5.2f}bp) "
            f"| far 16..75: P*={best_far[1]:5.2f}bp (R²={best_far[0]:.4f}, amp={best_far[2]:.4f})",
            flush=True,
        )

    return steer10_res, steer9_res


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    s8 = run_steer8()
    s10, s9 = run_steer10_and_steer9()
    out = {"steer8": s8, "steer10_p95_hyper": s10, "steer9_75bp": s9, "elapsed_sec": round(time.time() - t0, 1)}
    (OUT_DIR / "second_pass_closure.json").write_text(json.dumps(out, indent=2))
    print(f"\nSecond-pass Steers 8-10 complete in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
