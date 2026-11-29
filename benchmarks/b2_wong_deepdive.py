"""Deep-dive follow-up on Benchmark 2 (Wong 2018 BRCA2 exon 17):
1. Compare 1D monotonic link on raw p_donor vs logit(p_donor) (ensure SpliceAI gets its highest possible R^2!).
2. Stratify Wong 2018 held-out test audit by all variants (n=6,078) vs canonical GT-only (+2 == T) vs non-canonical GC (+2 == C)
   to separate SpliceAI's canonical GT accuracy from non-canonical +2 U1-compensation epistasis!
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logit

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from b2_spliceai_audit import (
    OFFSETS_WONG_9,
    extract_top_hits,
    fit_1d_monotonic_link,
    make_quant_strata,
    r2_score,
)
from weft_cli import run_continuous_cli

DATA_DIR = REPO_ROOT / "data" / "spliceai_bench"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "b2_spliceai"


def audit_subset(label: str, seqs: list[str], y: np.ndarray, yhat: np.ndarray, slope: np.ndarray, exclude: list[int], seed: int) -> dict:
    u = slope * (y - yhat)
    w = slope * slope
    st = make_quant_strata(yhat, n_bins=min(64, max(8, len(y) // 40)))
    rs = run_continuous_cli(
        seqs, u, strata=st, weights=w, score_input=True,
        max_order=3, n_perm=1000, seed=seed, offsets=OFFSETS_WONG_9, exclude_offsets=exclude,
    )
    s = rs["summary"]
    h = extract_top_hits(rs, top_k=8)
    r2 = r2_score(y, yhat)
    print(
        f"  {label:28s} (n={len(y):4d}): R^2={r2:+.4f} | "
        f"o1={s['sig_005_o1']}/{h['n_o1']} (maxF={h['max_F1']:5.1f}, q80={s['perm_max_o1_q80']:.2f}) | "
        f"o2={s['sig_005_o2']:2d}/{h['n_o2']} (maxF={h['max_F2']:5.1f}, q80={s['perm_max_o2_q80']:.2f}) | "
        f"o3={s['sig_005_o3']:2d}/{h['n_o3']} (maxF={h['max_F3']:4.1f})",
        flush=True,
    )
    if s["sig_005_o1"] > 0:
        print("    o1:", ", ".join(f"{x['pos']}({x['F']:.1f})" for x in h["top_o1"][:6] if x["p_adj"] <= 0.05))
    if s["sig_005_o2"] > 0:
        print("    o2:", ", ".join(f"({x['pos1']},{x['pos2']})[{x['F']:.1f}]" for x in h["top_o2"][:6] if x["p_adj"] <= 0.05))
    if s["sig_005_o3"] > 0:
        print("    o3:", ", ".join(f"({x['pos1']},{x['pos2']},{x['pos3']})[{x['F']:.1f}]" for x in h["top_o3"][:5] if x["p_adj"] <= 0.05))
    return {
        "n": int(len(y)),
        "r2": round(r2, 5),
        "sig_o1": int(s["sig_005_o1"]), "sig_o2": int(s["sig_005_o2"]), "sig_o3": int(s["sig_005_o3"]),
        "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
        "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
        **h,
    }


def main() -> None:
    sub = pd.read_csv(DATA_DIR / "wong2018_spliceai_scores.tsv.gz", sep="\t")
    tr = sub[sub["split"] == "cal_train"].reset_index(drop=True)
    te = sub[sub["split"] == "test"].reset_index(drop=True)
    y_tr = tr["y"].to_numpy(dtype=np.float64)
    y_te = te["y"].to_numpy(dtype=np.float64)
    seqs_te = te["dna9"].astype(str).tolist()
    pos2_te = np.array([s[4] for s in seqs_te])
    print("Wong 2018 test composition at position +2:", {b: int((pos2_te == b).sum()) for b in "ACGT"})
    for b in "TGCA":
        m = pos2_te == b
        print(f"  +2={b} (n={m.sum():4d}): mean y={y_te[m].mean():.3f} | mean SpliceAI_p={te['spliceai_p'].to_numpy()[m].mean():.4f} | mean MaxEnt5={te['maxent5'].to_numpy()[m].mean():.2f}")

    # Compare calibration on raw p_donor vs logit(p_donor) vs MaxEnt5
    p_tr = tr["spliceai_p"].to_numpy(dtype=np.float64)
    p_te = te["spliceai_p"].to_numpy(dtype=np.float64)
    _, sa_p_yhat, sa_p_slope = fit_1d_monotonic_link(p_tr, y_tr, p_te)

    sa_l_tr = logit(np.clip(p_tr, 1e-6, 1.0 - 1e-6))
    sa_l_te = logit(np.clip(p_te, 1e-6, 1.0 - 1e-6))
    _, sa_l_yhat, sa_l_slope = fit_1d_monotonic_link(sa_l_tr, y_tr, sa_l_te)

    me_tr = tr["maxent5"].to_numpy(dtype=np.float64)
    me_te = te["maxent5"].to_numpy(dtype=np.float64)
    _, me_yhat, me_slope = fit_1d_monotonic_link(me_tr, y_tr, me_te)

    # Also fit SpliceAI_p and MaxEnt5 specifically on GT-only training variants for GT-only audit!
    tr_pos2 = np.array([s[4] for s in tr["dna9"].astype(str)])
    m_tr_gt = tr_pos2 == "T"
    m_te_gt = pos2_te == "T"
    m_tr_gc = tr_pos2 == "C"
    m_te_gc = pos2_te == "C"

    _, me_gt_yhat, me_gt_slope = fit_1d_monotonic_link(me_tr[m_tr_gt], y_tr[m_tr_gt], me_te[m_te_gt])
    _, sa_gt_yhat, sa_gt_slope = fit_1d_monotonic_link(p_tr[m_tr_gt], y_tr[m_tr_gt], p_te[m_te_gt])
    _, sa_gc_yhat, sa_gc_slope = fit_1d_monotonic_link(p_tr[m_tr_gc], y_tr[m_tr_gc], p_te[m_te_gc])

    print("\n--- ALL WONG 2018 TEST VARIANTS (n=6,078, excl +1 invariant G) ---")
    out = {}
    out["all_maxent_ge"] = audit_subset("MaxEntScan_GE (all)", seqs_te, y_te, me_yhat, me_slope, [1], 71001)
    out["all_spliceai_logit_ge"] = audit_subset("SpliceAI_logit_GE (all)", seqs_te, y_te, sa_l_yhat, sa_l_slope, [1], 71002)
    out["all_spliceai_prob_ge"] = audit_subset("SpliceAI_prob_GE (all)", seqs_te, y_te, sa_p_yhat, sa_p_slope, [1], 71003)

    print("\n--- CANONICAL GT-ONLY WONG 2018 TEST VARIANTS (+2 == T, excl +1,+2) ---")
    seqs_gt = [s for s, m in zip(seqs_te, m_te_gt) if m]
    out["gt_maxent_ge"] = audit_subset("MaxEntScan_GE (GT only)", seqs_gt, y_te[m_te_gt], me_gt_yhat, me_gt_slope, [1, 2], 71011)
    out["gt_spliceai_prob_ge"] = audit_subset("SpliceAI_prob_GE (GT only)", seqs_gt, y_te[m_te_gt], sa_gt_yhat, sa_gt_slope, [1, 2], 71012)

    print("\n--- NON-CANONICAL GC-ONLY WONG 2018 TEST VARIANTS (+2 == C, excl +1,+2) ---")
    seqs_gc = [s for s, m in zip(seqs_te, m_te_gc) if m]
    out["gc_spliceai_prob_ge"] = audit_subset("SpliceAI_prob_GE (GC only)", seqs_gc, y_te[m_te_gc], sa_gc_yhat, sa_gc_slope, [1, 2], 71021)

    # Steer-6/7 heteroscedastic + miscalibrated-link null gate directly on SpliceAI_prob_GE (all 6,078)
    print("\n--- STEER-6/7 MISCALIBRATED-LINK NULL GATE ON WONG 2018 SPLICEAI_PROB_GE (20 REPS) ---")
    sa_p_tr_yhat, _, _ = fit_1d_monotonic_link(p_tr, y_tr, p_tr)
    edges = np.quantile(sa_p_tr_yhat, np.linspace(0.0, 1.0, 25))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    tr_b = np.searchsorted(edges[1:-1], sa_p_tr_yhat, side="right")
    te_b = np.searchsorted(edges[1:-1], sa_p_yhat, side="right")
    tr_r = y_tr - sa_p_tr_yhat
    pools = [tr_r[tr_b == b] if np.any(tr_b == b) else tr_r for b in range(24)]

    yhat_bad = 0.65 * sa_p_yhat + 0.25
    slope_bad = np.maximum(0.65 * sa_p_slope, 1e-4)
    w_bad = slope_bad * slope_bad
    st_bad = make_quant_strata(yhat_bad, n_bins=64)
    rng = np.random.default_rng(72000)
    fp1 = fp2 = fp3 = 0
    q1l, q2l = [], []
    for rep in range(20):
        r_null = np.empty(len(sa_p_yhat), dtype=np.float64)
        for b in range(24):
            mask = te_b == b
            if np.any(mask):
                r_null[mask] = rng.choice(pools[b], size=int(mask.sum()), replace=True)
        y_sim = sa_p_yhat + r_null
        u_bad = slope_bad * (y_sim - yhat_bad)
        rs = run_continuous_cli(
            seqs_te, u_bad, strata=st_bad, weights=w_bad, score_input=True,
            max_order=3, n_perm=500, seed=72000 + rep, offsets=OFFSETS_WONG_9, exclude_offsets=[1],
        )
        s = rs["summary"]
        fp1 += int(s["sig_005_o1"] > 0)
        fp2 += int(s["sig_005_o2"] > 0)
        fp3 += int(s["sig_005_o3"] > 0)
        q1l.append(s["perm_max_o1_q80"])
        q2l.append(s["perm_max_o2_q80"])
    print(f"  Wong2018 SpliceAI_prob_GE null (20 reps): FWER o1={fp1}/20, o2={fp2}/20, o3={fp3}/20 | med q80=({np.median(q1l):.2f}, {np.median(q2l):.2f})", flush=True)
    assert fp1 <= 3 and fp2 <= 3 and fp3 <= 3, f"Wong SpliceAI null gate failed: {(fp1, fp2, fp3)}"
    out["wong_spliceai_null_gate"] = {
        "n_reps": 20, "fwer_o1": fp1, "fwer_o2": fp2, "fwer_o3": fp3,
        "med_q80_o1": round(float(np.median(q1l)), 3), "med_q80_o2": round(float(np.median(q2l)), 3),
    }

    # Save enriched Wong 2018 follow-up into b2_wong_deepdive.json
    (RES_DIR / "b2_wong_deepdive.json").write_text(json.dumps(out, indent=2))
    print("\nSaved b2_wong_deepdive.json", flush=True)


if __name__ == "__main__":
    main()
