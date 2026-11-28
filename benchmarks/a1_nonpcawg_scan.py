"""A1 External Independent-Caller WGS Replication (nonPCAWG) + POLE WES Scan.

Runs:
  Phase 0: Independent-caller WGS (+ WES) control-vs-control null calibration gate (o1, o2, o3).
  Phase 1: External nonPCAWG WGS discrete scan across 17 cohorts + exact replication vs PCAWG.
  Phase 2: External nonPCAWG WGS order-3 replication (SBS2 (-4,-3,+2), SBS13, SBS7a, SBS17b, SBS4, SBS28).
  Phase 3: External nonPCAWG WGS exact stratified factorial dd contrasts (incl. SBS2 vs SBS13, SBS1 vs SBS5_C, SBS4 vs SBS5_C).
  Phase 4: POLE (SBS10a / SBS10b) scan in nonPCAWG WES with exome-controlled stratified factorial dd vs WES_SBS5_C.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np
from scipy.stats import chi2

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
NP_DIR = REPO_ROOT / "data" / "nonpcawg" / "cohorts"
PCAWG_RES = REPO_ROOT / "benchmarks" / "results" / "p5_pcawg"
OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "a1_nonpcawg"

OFFSETS = ",".join(str(o) for o in (list(range(-15, 0)) + list(range(1, 16))))
EXCL = "-1,1"
THREADS = "16"


def run_weft_discrete(inp: Path, out_prefix: Path, max_order: int = 2, n_perm: int = 1000, seed: int = 101) -> dict:
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    sum_p = Path(f"{out_prefix}.summary.json")
    if sum_p.exists():
        s = json.loads(sum_p.read_text())
        if int(s.get("max_order", 0)) >= max_order:
            return s
    cmd = [
        str(WEFT_BIN), "discrete",
        "--input", str(inp),
        "--offsets", OFFSETS,
        "--exclude-offsets", EXCL,
        "--max-order", str(max_order),
        "--n-perm", str(n_perm),
        "--seed", str(seed),
        "--threads", THREADS,
        "--min-exp", "1.0",
        "--output-prefix", str(out_prefix),
        "--quiet",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"weft discrete failed on {inp}: {r.stderr}")
    return json.loads(sum_p.read_text())


def run_weft_factorial(inp: Path, out_prefix: Path, n_perm: int = 1000, seed: int = 201) -> dict:
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    sum_p = Path(f"{out_prefix}.summary.json")
    if sum_p.exists():
        return json.loads(sum_p.read_text())
    cmd = [
        str(WEFT_BIN), "factorial",
        "--input", str(inp),
        "--offsets", OFFSETS,
        "--exclude-offsets", EXCL,
        "--n-perm", str(n_perm),
        "--seed", str(seed),
        "--threads", THREADS,
        "--output-prefix", str(out_prefix),
        "--quiet",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"weft factorial failed on {inp}: {r.stderr}")
    return json.loads(sum_p.read_text())


def read_tsv(path: Path) -> list[dict]:
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def median_lambda(rows: list[dict], stat_col: str, df: int) -> float:
    vals = [float(r[stat_col]) for r in rows if r.get("excluded", "0") != "1"]
    if not vals:
        return float("nan")
    return float(np.median(vals) / chi2.ppf(0.5, df=df))


def filter_hg19_tsv(src: Path, dst: Path) -> int:
    dst.parent.mkdir(parents=True, exist_ok=True)
    n_fg = 0
    with gzip.open(src, "rt") as fin, gzip.open(dst, "wt", compresslevel=3) as fout:
        for line in fin:
            if "\thg19_" in line:
                fout.write(line)
                if "\t1\t" in line:
                    n_fg += 1
    return n_fg


def build_factorial_tsv(path_a: Path, path_b: Path, out_gz: Path, only_hg19: bool = False) -> tuple[int, int]:
    """Combine two cohort TSV.GZ files into factorial format: seq, cond(0=A,1=B), group(0=bg,1=fg), tri_stratum (16 strata)."""
    out_gz.parent.mkdir(parents=True, exist_ok=True)
    n_a = n_b = 0
    with gzip.open(out_gz, "wt", compresslevel=3) as out:
        for cond, p in ((0, path_a), (1, path_b)):
            with gzip.open(p, "rt") as gz:
                for line in gz:
                    if only_hg19 and "\thg19_" not in line:
                        continue
                    parts = line.rstrip("\n").split("\t")
                    tri_st = parts[2].split("_")[-1]
                    out.write(f"{parts[0]}\t{cond}\t{parts[1]}\t{tri_st}\n")
                    if parts[1] == "1":
                        if cond == 0:
                            n_a += 1
                        else:
                            n_b += 1
    return n_a, n_b


def o1_lor_vec(row: dict) -> np.ndarray:
    ca = np.array([float(row[f"cA_{b}"]) for b in "ACGT"], dtype=np.float64) + 0.5
    cb = np.array([float(row[f"cB_{b}"]) for b in "ACGT"], dtype=np.float64) + 0.5
    v = np.log(cb / cb.sum()) - np.log(ca / ca.sum())
    return v - v.mean()


def bh_adjust(pvals: list[float]) -> list[float]:
    m = len(pvals)
    if m == 0:
        return []
    order = np.argsort(pvals)
    q = np.empty(m, dtype=np.float64)
    prev = 1.0
    for rank in range(m - 1, -1, -1):
        i = order[rank]
        val = min(prev, pvals[i] * m / (rank + 1))
        q[i] = val
        prev = val
    return q.tolist()


def parse_vec(s: str) -> np.ndarray:
    return np.array([float(x) for x in s.split(",")], dtype=np.float64)


def corr_safe(a: np.ndarray, b: np.ndarray) -> float:
    if len(a) < 2 or np.std(a) < 1e-12 or np.std(b) < 1e-12:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads((NP_DIR / "manifest.json").read_text())

    # =========================================================================
    # PHASE 0: Independent-Caller WGS (+ WES) Control-vs-Control Null Gate
    # =========================================================================
    print("\n=== PHASE 0: Independent-Caller nonPCAWG WGS Control-vs-Control Null Gate ===", flush=True)
    wgs_null_results = []
    o3_null_targets = {"SBS2", "SBS13", "SBS7a", "SBS17b", "SBS4", "SBS5_C"}
    for ci, item in enumerate(manifest["wgs_cohorts"]):
        coh = item["cohort"]
        if item["n_matched_fg"] < 1000:
            continue
        np_path = NP_DIR / "wgs_null" / f"{coh}_ctrl_null.tsv.gz"
        mo = 3 if coh in o3_null_targets else 2
        pref = OUT_DIR / "wgs_null" / coh
        s = run_weft_discrete(np_path, pref, max_order=mo, n_perm=1000, seed=1000 + ci)
        o1_rows = read_tsv(Path(f"{pref}.order1.tsv"))
        o2_rows = read_tsv(Path(f"{pref}.order2.tsv"))
        lam1 = median_lambda(o1_rows, "g2", df=3)
        lam2 = median_lambda(o2_rows, "g2", df=9)
        sig1 = sum(1 for r in o1_rows if r.get("excluded") != "1" and float(r["p_adj"]) <= 0.05)
        sig2 = sum(1 for r in o2_rows if r.get("excluded") != "1" and float(r["p_adj"]) <= 0.05)
        rec = {
            "cohort": coh, "n_fg": item["n_matched_fg"], "max_order": mo,
            "lam1": round(lam1, 3), "lam2": round(lam2, 3), "sig_o1": sig1, "sig_o2": sig2,
        }
        if mo == 3:
            o3_rows = read_tsv(Path(f"{pref}.order3.tsv"))
            lam3 = median_lambda(o3_rows, "g2", df=27)
            sig3 = sum(1 for r in o3_rows if r.get("excluded") != "1" and float(r["p_adj"]) <= 0.05)
            rec["lam3"] = round(lam3, 3)
            rec["sig_o3"] = sig3
            print(f"  [NULL WGS] {coh:10s} (n={item['n_matched_fg']:6,d}): o1={sig1} (λ1={lam1:.3f}), o2={sig2} (λ2={lam2:.3f}), o3={sig3} (λ3={lam3:.3f})", flush=True)
        else:
            print(f"  [NULL WGS] {coh:10s} (n={item['n_matched_fg']:6,d}): o1={sig1} (λ1={lam1:.3f}), o2={sig2} (λ2={lam2:.3f})", flush=True)
        wgs_null_results.append(rec)

    fwer_o1 = sum(1 for r in wgs_null_results if r["sig_o1"] > 0)
    fwer_o2 = sum(1 for r in wgs_null_results if r["sig_o2"] > 0)
    fwer_o3 = sum(1 for r in wgs_null_results if r.get("sig_o3", 0) > 0)
    med_lam2 = float(np.median([r["lam2"] for r in wgs_null_results]))
    print(f"  -> WGS NULL GATE: o1 FWER={fwer_o1}/{len(wgs_null_results)}, o2 FWER={fwer_o2}/{len(wgs_null_results)} (median λ2={med_lam2:.3f}), o3 FWER={fwer_o3}/{len(o3_null_targets)}", flush=True)

    # =========================================================================
    # PHASE 1: External nonPCAWG WGS Discrete Scan + Exact PCAWG Replication
    # =========================================================================
    print("\n=== PHASE 1: External nonPCAWG WGS Discrete Scan (Order 1 & 2) + PCAWG Replication ===", flush=True)
    wgs_scan_results = []
    o3_bio_targets = {"SBS2", "SBS13", "SBS7a", "SBS17b", "SBS4", "SBS28"}
    for ci, item in enumerate(manifest["wgs_cohorts"]):
        coh = item["cohort"]
        if item["n_matched_fg"] < 1000:
            continue
        mo = 3 if coh in o3_bio_targets else 2
        pref = OUT_DIR / "wgs_scan" / coh
        s = run_weft_discrete(Path(item["path"]), pref, max_order=mo, n_perm=1000, seed=2000 + ci)
        o1_rows = [r for r in read_tsv(Path(f"{pref}.order1.tsv")) if r.get("excluded") != "1"]
        o2_rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r.get("excluded") != "1"]
        sig1 = [r for r in o1_rows if float(r["p_adj"]) <= 0.05]
        sig2 = sorted([r for r in o2_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
        top3 = [(int(r["off1"]), int(r["off2"]), round(float(r["g2"]), 1)) for r in sig2[:5]]

        # Compare against PCAWG confirmed pairs if cohort existed in PCAWG
        pc_disc_p = PCAWG_RES / "discovery" / f"{coh}.order2.tsv"
        pc_val_p = PCAWG_RES / "validation" / f"{coh}.order2.tsv"
        rep_info = {}
        if pc_disc_p.exists() and pc_val_p.exists():
            d_rows = {(int(r["off1"]), int(r["off2"])): r for r in read_tsv(pc_disc_p) if r.get("excluded") != "1"}
            v_rows = {(int(r["off1"]), int(r["off2"])): r for r in read_tsv(pc_val_p) if r.get("excluded") != "1"}
            np_map = {(int(r["off1"]), int(r["off2"])): r for r in o2_rows}
            # Pairs confirmed in PCAWG (disc p_adj<=0.05 & val p_adj<=0.05)
            pc_disc_sig = [k for k, r in d_rows.items() if float(r["p_adj"]) <= 0.05]
            pc_conf = [k for k in pc_disc_sig if k in v_rows and float(v_rows[k]["p_adj"]) <= 0.05]
            # Replicate in nonPCAWG (Bonferroni over pc_conf via p_emp AND genome-wide FWER<=0.05)
            bonf_thr = 0.05 / max(len(pc_conf), 1)
            np_rep_bonf = [k for k in pc_conf if k in np_map and float(np_map[k]["p_emp"]) <= bonf_thr]
            np_rep_fwer = [k for k in pc_conf if k in np_map and float(np_map[k]["p_adj"]) <= 0.05]
            # LOR correlation on replicated pairs
            lor_corrs = []
            for k in np_rep_bonf:
                if "lor_16" in v_rows[k] and "lor_16" in np_map[k]:
                    lor_corrs.append(corr_safe(parse_vec(v_rows[k]["lor_16"]), parse_vec(np_map[k]["lor_16"])))
            # Order-1 28x4 log-odds profile correlation!
            pc_o1_p = PCAWG_RES / "validation" / f"{coh}.order1.tsv"
            o1_r = float("nan")
            if pc_o1_p.exists():
                pc_o1 = {int(r["offset"]): o1_lor_vec(r) for r in read_tsv(pc_o1_p) if r.get("excluded") != "1"}
                np_o1 = {int(r["offset"]): o1_lor_vec(r) for r in o1_rows}
                common_o = sorted(set(pc_o1) & set(np_o1))
                if common_o:
                    v1 = np.concatenate([pc_o1[o] for o in common_o])
                    v2 = np.concatenate([np_o1[o] for o in common_o])
                    o1_r = corr_safe(v1, v2)
            rep_info = {
                "pcawg_confirmed": len(pc_conf),
                "nonpcawg_rep_bonf": len(np_rep_bonf),
                "nonpcawg_rep_fwer": len(np_rep_fwer),
                "median_lor16_r": round(float(np.nanmedian(lor_corrs)), 4) if lor_corrs else None,
                "o1_lor4_r": round(o1_r, 4) if not math.isnan(o1_r) else None,
            }

        o3_summary = None
        if mo == 3:
            o3_rows = [r for r in read_tsv(Path(f"{pref}.order3.tsv")) if r.get("excluded") != "1"]
            sig3 = sorted([r for r in o3_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
            o3_top = [(int(r["off1"]), int(r["off2"]), int(r["off3"]), round(float(r["g2"]), 1), float(r["p_adj"])) for r in sig3[:6]]
            o3_rep = {}
            pc_o3_val = PCAWG_RES / "validation" / f"{coh}.order3.tsv"
            if pc_o3_val.exists() and sig3:
                pv3 = {(int(r["off1"]), int(r["off2"]), int(r["off3"])): r for r in read_tsv(pc_o3_val) if r.get("excluded") != "1"}
                for r in sig3[:5]:
                    key = (int(r["off1"]), int(r["off2"]), int(r["off3"]))
                    if key in pv3:
                        o3_rep[str(key)] = {
                            "g2_nonpcawg": round(float(r["g2"]), 2),
                            "g2_pcawg_val": round(float(pv3[key]["g2"]), 2),
                            "p_adj_nonpcawg": float(r["p_adj"]),
                        }
            o3_summary = {"n_sig_o3": len(sig3), "top_o3": o3_top, "pcawg_o3_rep": o3_rep}

        rec = {
            "cohort": coh, "n_fg": item["n_matched_fg"],
            "n_sig_o1": len(sig1), "n_sig_o2": len(sig2),
            "top_o2": top3, "pcawg_rep": rep_info, "o3": o3_summary,
        }
        wgs_scan_results.append(rec)
        rep_str = ""
        if rep_info:
            rep_str = f" | PCAWG rep={rep_info['nonpcawg_rep_bonf']}/{rep_info['pcawg_confirmed']} (FWER={rep_info['nonpcawg_rep_fwer']}, med_r16={rep_info['median_lor16_r']}, o1_r={rep_info['o1_lor4_r']})"
        o3_str = f" | o3={o3_summary['n_sig_o3']} {o3_summary['top_o3'][:2]}" if o3_summary else ""
        print(f"  [WGS] {coh:10s} (n={item['n_matched_fg']:6,d}): o1={len(sig1):2d}, o2={len(sig2):3d} top={top3[:3]}{rep_str}{o3_str}", flush=True)

    # =========================================================================
    # PHASE 3: External nonPCAWG WGS Stratified Factorial dd Contrasts
    # =========================================================================
    print("\n=== PHASE 3: External nonPCAWG WGS Stratified Factorial dd Contrasts ===", flush=True)
    dd_pairs = [
        ("SBS2_vs_SBS5_C", "SBS2", "SBS5_C"),
        ("SBS13_vs_SBS5_C", "SBS13", "SBS5_C"),
        ("SBS2_vs_SBS13", "SBS2", "SBS13"),
        ("SBS1_vs_SBS5_C", "SBS1", "SBS5_C"),
        ("SBS7a_vs_SBS5_C", "SBS7a", "SBS5_C"),
        ("SBS4_vs_SBS5_C", "SBS4", "SBS5_C"),
        ("SBS18_vs_SBS5_C", "SBS18", "SBS5_C"),
        ("SBS17b_vs_SBS3_T", "SBS17b", "SBS3_T"),
        ("SBS17a_vs_SBS3_T", "SBS17a", "SBS3_T"),
        ("SBS22_vs_SBS3_T", "SBS22", "SBS3_T"),
        ("SBS28_vs_SBS3_T", "SBS28", "SBS3_T"),
        ("MMR_MSI_T_vs_SBS3_T", "MMR_MSI_T", "SBS3_T"),
    ]
    dd_results = []
    for di, (name, ca, cb) in enumerate(dd_pairs):
        pa = NP_DIR / "wgs" / f"{ca}.tsv.gz"
        pb = NP_DIR / "wgs" / f"{cb}.tsv.gz"
        comb = OUT_DIR / "dd_inputs" / f"{name}.tsv.gz"
        na, nb = build_factorial_tsv(pa, pb, comb)
        if na < 1000 or nb < 1000:
            continue
        pref = OUT_DIR / "wgs_dd" / name
        s = run_weft_factorial(comb, pref, n_perm=1000, seed=3000 + di)
        o2_rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r.get("excluded") != "1"]
        sig_maxt = sorted([r for r in o2_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2_dd"]))
        sig_minp = sorted([r for r in o2_rows if float(r["p_adj_minp"]) <= 0.05], key=lambda x: -float(x["g2_dd"]))
        lam2 = median_lambda(o2_rows, "g2_dd", df=9)
        top_hits = [(int(r["off1"]), int(r["off2"]), round(float(r["g2_dd"]), 1), float(r["p_adj"])) for r in sig_maxt[:6]]

        # Compare SBS2 vs SBS13 (and all contrasts) against PCAWG stratified dd!
        pc_dd_p = PCAWG_RES / "audit_followups" / "stratified_dd" / "validation" / f"{name}.order2.tsv"
        dd_rep = {}
        if pc_dd_p.exists():
            pc_rows = {(int(r["off1"]), int(r["off2"])): r for r in read_tsv(pc_dd_p) if r.get("excluded") != "1"}
            np_rows = {(int(r["off1"]), int(r["off2"])): r for r in o2_rows}
            pc_sig = [k for k, r in pc_rows.items() if float(r["p_adj"]) <= 0.05]
            rep_k = [k for k in pc_sig if k in np_rows and float(np_rows[k]["p_adj"]) <= 0.05]
            r_list = []
            for k in rep_k:
                if "lor_diff_16" in pc_rows[k] and "lor_diff_16" in np_rows[k]:
                    r_list.append(corr_safe(parse_vec(pc_rows[k]["lor_diff_16"]), parse_vec(np_rows[k]["lor_diff_16"])))
            dd_rep = {
                "pcawg_val_sig": len(pc_sig),
                "nonpcawg_rep_fwer": len(rep_k),
                "med_lor_diff_r": round(float(np.nanmedian(r_list)), 4) if r_list else None,
            }

        rec = {
            "contrast": name, "n_a": na, "n_b": nb,
            "q80": round(float(s.get("perm_max_o2_q80", float("nan"))), 2),
            "lam2": round(lam2, 3),
            "sig_maxt": len(sig_maxt), "sig_minp": len(sig_minp),
            "top_o2": top_hits, "pcawg_dd_rep": dd_rep,
        }
        dd_results.append(rec)
        print(
            f"  [DD WGS] {name:20s} (n={na:6,d} vs {nb:6,d}): q80={rec['q80']:5.1f}, λ2={lam2:.3f}, "
            f"maxT={len(sig_maxt):2d}, minP={len(sig_minp):2d} | top={top_hits[:3]} | pcawg_rep={dd_rep}",
            flush=True,
        )

    # =========================================================================
    # PHASE 4: POLE (SBS10a / SBS10b) Scan in nonPCAWG WES (clean hg19-only, 99.24% ref-match)
    # =========================================================================
    print("\n=== PHASE 4: POLE (SBS10a / SBS10b) Scan in nonPCAWG WES (hg19-only, 99.24% ref-match) ===", flush=True)
    wes_null_res = []
    for ci, item in enumerate(manifest["wes_cohorts"]):
        coh = item["cohort"]
        np_path = OUT_DIR / "wes_hg19_tmp" / f"{coh}_ctrl_null.tsv.gz"
        n_fg_19 = filter_hg19_tsv(NP_DIR / "wes_null" / f"{coh}_ctrl_null.tsv.gz", np_path)
        if n_fg_19 < 500:
            continue
        pref = OUT_DIR / "wes_null" / coh
        run_weft_discrete(np_path, pref, max_order=2, n_perm=1000, seed=4000 + ci)
        o1_rows = [r for r in read_tsv(Path(f"{pref}.order1.tsv")) if r.get("excluded") != "1"]
        o2_rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r.get("excluded") != "1"]
        lam2 = median_lambda(o2_rows, "g2", df=9)
        sig1 = sum(1 for r in o1_rows if float(r["p_adj"]) <= 0.05)
        sig2 = sum(1 for r in o2_rows if float(r["p_adj"]) <= 0.05)
        wes_null_res.append({"cohort": coh, "n_fg": n_fg_19, "sig_o1": sig1, "sig_o2": sig2, "lam2": round(lam2, 3)})
        print(f"  [NULL WES] {coh:12s} (n={n_fg_19:6,d}): o1={sig1}, o2={sig2} (λ2={lam2:.3f})", flush=True)

    wes_scan_res = []
    for ci, item in enumerate(manifest["wes_cohorts"]):
        coh = item["cohort"]
        clean_p = OUT_DIR / "wes_hg19_tmp" / f"{coh}.tsv.gz"
        n_fg_19 = filter_hg19_tsv(Path(item["path"]), clean_p)
        if n_fg_19 < 500:
            continue
        mo = 3 if coh in ("WES_SBS10a", "WES_SBS10b") else 2
        pref = OUT_DIR / "wes_scan" / coh
        run_weft_discrete(clean_p, pref, max_order=mo, n_perm=1000, seed=4500 + ci)
        o1_rows = [r for r in read_tsv(Path(f"{pref}.order1.tsv")) if r.get("excluded") != "1"]
        o2_rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r.get("excluded") != "1"]
        sig1 = sorted([r for r in o1_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
        sig2 = sorted([r for r in o2_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
        top1 = [(int(r["offset"]), round(float(r["g2"]), 1)) for r in sig1[:6]]
        top2 = [(int(r["off1"]), int(r["off2"]), round(float(r["g2"]), 1), float(r["p_adj"])) for r in sig2[:8]]
        o3_top = []
        if mo == 3:
            o3_rows = [r for r in read_tsv(Path(f"{pref}.order3.tsv")) if r.get("excluded") != "1"]
            sig3 = sorted([r for r in o3_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
            o3_top = [(int(r["off1"]), int(r["off2"]), int(r["off3"]), round(float(r["g2"]), 1), float(r["p_adj"])) for r in sig3[:6]]
        wes_scan_res.append({
            "cohort": coh, "n_fg": n_fg_19,
            "n_sig_o1": len(sig1), "n_sig_o2": len(sig2),
            "top_o1": top1, "top_o2": top2, "top_o3": o3_top,
        })
        print(f"  [WES] {coh:12s} (n={n_fg_19:6,d}): o1={len(sig1):2d} {top1[:4]} | o2={len(sig2):2d} {top2[:4]} | o3={len(o3_top)} {o3_top[:2]}", flush=True)

    wes_dd_pairs = [
        ("WES_SBS10a_vs_SBS5_C", "WES_SBS10a", "WES_SBS5_C"),
        ("WES_SBS10b_vs_SBS5_C", "WES_SBS10b", "WES_SBS5_C"),
        ("WES_SBS10a_vs_SBS10b", "WES_SBS10a", "WES_SBS10b"),
        ("WES_SBS2_vs_SBS5_C", "WES_SBS2", "WES_SBS5_C"),
        ("WES_SBS1_vs_SBS5_C", "WES_SBS1", "WES_SBS5_C"),
    ]
    wes_dd_res = []
    for di, (name, ca, cb) in enumerate(wes_dd_pairs):
        pa = NP_DIR / "wes" / f"{ca}.tsv.gz"
        pb = NP_DIR / "wes" / f"{cb}.tsv.gz"
        comb = OUT_DIR / "dd_inputs" / f"{name}.tsv.gz"
        na, nb = build_factorial_tsv(pa, pb, comb, only_hg19=True)
        if na < 500 or nb < 500:
            continue
        pref = OUT_DIR / "wes_dd" / name
        s = run_weft_factorial(comb, pref, n_perm=1000, seed=5000 + di)
        o2_rows = [r for r in read_tsv(Path(f"{pref}.order2.tsv")) if r.get("excluded") != "1"]
        sig_maxt = sorted([r for r in o2_rows if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2_dd"]))
        sig_minp = sorted([r for r in o2_rows if float(r["p_adj_minp"]) <= 0.05], key=lambda x: -float(x["g2_dd"]))
        lam2 = median_lambda(o2_rows, "g2_dd", df=9)
        top_hits = [(int(r["off1"]), int(r["off2"]), round(float(r["g2_dd"]), 1), float(r["p_adj"])) for r in sig_maxt[:8]]
        rec = {
            "contrast": name, "n_a": na, "n_b": nb,
            "q80": round(float(s.get("perm_max_o2_q80", float("nan"))), 2),
            "lam2": round(lam2, 3),
            "sig_maxt": len(sig_maxt), "sig_minp": len(sig_minp),
            "top_o2": top_hits,
        }
        wes_dd_res.append(rec)
        print(
            f"  [DD WES] {name:22s} (n={na:5,d} vs {nb:6,d}): q80={rec['q80']:5.1f}, λ2={lam2:.3f}, "
            f"maxT={len(sig_maxt):2d}, minP={len(sig_minp):2d} | top={top_hits[:4]}",
            flush=True,
        )

    out_summary = {
        "wgs_null": wgs_null_results,
        "wgs_scan": wgs_scan_results,
        "wgs_dd": dd_results,
        "wes_null": wes_null_res,
        "wes_scan": wes_scan_res,
        "wes_dd": wes_dd_res,
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (OUT_DIR / "a1_summary.json").write_text(json.dumps(out_summary, indent=2))
    print(f"\nA1 scan complete in {time.time()-t0:.1f}s! Summary saved to {OUT_DIR / 'a1_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
