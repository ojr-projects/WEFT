"""Steer 19 Diagnostic: Locate the chr18 A>C (o1=16/20, o2=12/190) and persistent
order-1 residuals (chr18 A>C, chr18 C>T_nonCpG, chr20 C>T_nonCpG) on Baymer_9mer.

Outputs: benchmarks/results/a3_germline/a3_chr18_diagnostic.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from a3_confirm_even_chroms import build_chrom_df, load_hg38_chroms
from a3_germline_chr22_audit import (
    OFFSETS_20,
    RES_DIR,
    fit_platt_2param,
    load_baymer_odd_tables,
    make_quant_strata,
)
from weft_cli import run_continuous_cli


def seq_gc_frac(seqs: list[str]) -> np.ndarray:
    arr = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), 20)
    return ((arr == ord("G")) | (arr == ord("C"))).mean(axis=1)


def diagnose_class(chrom: str, label: str, sub: pd.DataFrame, seed: int) -> dict:
    sub = sub.reset_index(drop=True)
    med_pos = float(np.median(sub["pos"].to_numpy()))
    tr = sub[sub["pos"] <= med_pos].reset_index(drop=True)
    te = sub[sub["pos"] > med_pos].reset_index(drop=True)

    y_tr = tr["y"].to_numpy(dtype=np.float64)
    y_te = te["y"].to_numpy(dtype=np.float64)
    x_tr = np.log(np.clip(tr["baymer9"].to_numpy(dtype=np.float64), 1e-7, None))
    x_te = np.log(np.clip(te["baymer9"].to_numpy(dtype=np.float64), 1e-7, None))
    p_te, _, _ = fit_platt_2param(x_tr, y_tr, x_te)
    # Also reverse split (calibrate on distal, audit on proximal) to check arm symmetry
    p_tr_rev, _, _ = fit_platt_2param(x_te, y_te, x_tr)

    r_te = y_te - p_te
    w_te = p_te * (1.0 - p_te)
    seqs_te = te["seq20"].astype(str).tolist()
    gc_te = seq_gc_frac(seqs_te)
    pos_te = te["pos"].to_numpy(dtype=np.int64)
    mb_te = pos_te // 1_000_000

    # 1. Baseline audit (exact Steer 18 run) + inspect top o1/o2 hits
    st_base = make_quant_strata(p_te, n_bins=64)
    rs_base = run_continuous_cli(
        seqs_te, r_te, strata=st_base, weights=w_te, score_input=True,
        max_order=2, n_perm=1000, seed=seed, offsets=OFFSETS_20,
    )
    o1 = rs_base["order1"].sort_values("f1", ascending=False)
    o2 = rs_base["order2"].sort_values("f2", ascending=False)

    # Check direction of residual vs base identity at each offset (GC vs AT)
    seq_mat = np.frombuffer("".join(seqs_te).encode("ascii"), dtype=np.uint8).reshape(len(seqs_te), 20)
    is_gc_mat = (seq_mat == ord("G")) | (seq_mat == ord("C"))
    # Weighted mean residual for GC vs AT at each of the 20 offsets (centered within strata)
    r_cent = r_te.copy()
    for s_id in np.unique(st_base):
        m = st_base == s_id
        r_cent[m] -= np.sum(r_te[m]) / np.maximum(np.sum(w_te[m]), 1e-12) * w_te[m]
    per_pos_gc_shift = {}
    for j, off in enumerate(OFFSETS_20):
        m_gc = is_gc_mat[:, j]
        # delta logit approx = sum(r_cent)/sum(w) in GC minus AT
        d_gc = float(r_cent[m_gc].sum() / max(w_te[m_gc].sum(), 1e-12))
        d_at = float(r_cent[~m_gc].sum() / max(w_te[~m_gc].sum(), 1e-12))
        per_pos_gc_shift[int(off)] = round(d_gc - d_at, 4)

    # 2. Per-1Mb profile on distal half
    mb_rows = []
    for mb in sorted(np.unique(mb_te)):
        m = mb_te == mb
        n_tot = int(m.sum())
        n_fg = int(y_te[m].sum())
        n_bg = n_tot - n_fg
        mean_r = float(r_te[m].mean())
        w_resid = float(r_te[m].sum() / max(w_te[m].sum(), 1e-12))
        z_mb = float(r_te[m].sum() / np.sqrt(max(w_te[m].sum(), 1e-12)))
        gc_all = float(gc_te[m].mean())
        gc_fg = float(gc_te[m & (y_te == 1)].mean()) if n_fg > 0 else float("nan")
        gc_bg = float(gc_te[m & (y_te == 0)].mean()) if n_bg > 0 else float("nan")
        mb_rows.append({
            "mb": int(mb),
            "n_tot": n_tot,
            "n_fg": n_fg,
            "n_bg": n_bg,
            "fg_rate": round(n_fg / max(n_tot, 1), 4),
            "mean_p": round(float(p_te[m].mean()), 4),
            "w_logit_shift": round(w_resid, 4),
            "z_score": round(z_mb, 2),
            "gc_all": round(gc_all, 4),
            "gc_fg_minus_bg": round(gc_fg - gc_bg, 4) if (n_fg > 0 and n_bg > 0) else None,
        })
    mb_df = pd.DataFrame(mb_rows)
    corr_gc_z = float(np.corrcoef(mb_df["gc_all"], mb_df["w_logit_shift"])[0, 1])

    # 3. Check proximal half (reverse split)
    rs_prox = run_continuous_cli(
        tr["seq20"].astype(str).tolist(),
        y_tr - p_tr_rev,
        strata=make_quant_strata(p_tr_rev, n_bins=64),
        weights=p_tr_rev * (1.0 - p_tr_rev),
        score_input=True,
        max_order=2,
        n_perm=1000,
        seed=seed + 10,
        offsets=OFFSETS_20,
    )

    # 4. Ablation A: 1-Mb regional rate stratification: (1-Mb bin) x (4 p-quartiles)
    # This removes regional Mb-scale mutation-rate & callability variation while preserving local sequence variation!
    p_q4 = make_quant_strata(p_te, n_bins=4)
    mb_idx = np.searchsorted(np.unique(mb_te), mb_te)
    st_mb_p = (mb_idx * 4 + p_q4).astype(np.int32)
    rs_mb = run_continuous_cli(
        seqs_te, r_te, strata=st_mb_p, weights=w_te, score_input=True,
        max_order=2, n_perm=1000, seed=seed + 20, offsets=OFFSETS_20,
    )

    # 5. Ablation B: 100-kb regional rate stratification: (100-kb bin) x (2 p-halves)
    kb100 = pos_te // 100_000
    kb_idx = np.searchsorted(np.unique(kb100), kb100)
    p_q2 = make_quant_strata(p_te, n_bins=2)
    st_kb_p = (kb_idx * 2 + p_q2).astype(np.int32)
    rs_kb = run_continuous_cli(
        seqs_te, r_te, strata=st_kb_p, weights=w_te, score_input=True,
        max_order=2, n_perm=1000, seed=seed + 30, offsets=OFFSETS_20,
    )

    # 6. Ablation C: Callability proxy — keep only 10-kb bins containing >= 1 foreground SNV in this class
    kb10_fg = set((pos_te[y_te == 1] // 10_000).tolist())
    m_call = np.array([(p // 10_000) in kb10_fg for p in pos_te], dtype=bool)
    p_call = p_te[m_call]
    rs_call = run_continuous_cli(
        [s for s, keep in zip(seqs_te, m_call) if keep],
        (y_te[m_call] - p_call),
        strata=make_quant_strata(p_call, n_bins=64),
        weights=p_call * (1.0 - p_call),
        score_input=True,
        max_order=2,
        n_perm=1000,
        seed=seed + 40,
        offsets=OFFSETS_20,
    )

    # 7. Ablation D: Drop the most extreme megabases (|z| > 5) — e.g. subtelomeric / pericentromeric hotspots
    extreme_mbs = set(mb_df.loc[mb_df["z_score"].abs() > 5.0, "mb"].tolist())
    m_noext = np.array([m not in extreme_mbs for m in mb_te], dtype=bool)
    p_ne = p_te[m_noext]
    rs_noext = run_continuous_cli(
        [s for s, keep in zip(seqs_te, m_noext) if keep],
        (y_te[m_noext] - p_ne),
        strata=make_quant_strata(p_ne, n_bins=64),
        weights=p_ne * (1.0 - p_ne),
        score_input=True,
        max_order=2,
        n_perm=1000,
        seed=seed + 50,
        offsets=OFFSETS_20,
    )

    # 8. Ablation E: Specifically drop distal-most 5 Mb (subtelomeric tail, max_mb - 4 .. max_mb)
    max_mb = int(mb_te.max())
    m_nosub = mb_te <= (max_mb - 5)
    p_ns = p_te[m_nosub]
    rs_nosub = run_continuous_cli(
        [s for s, keep in zip(seqs_te, m_nosub) if keep],
        (y_te[m_nosub] - p_ns),
        strata=make_quant_strata(p_ns, n_bins=64),
        weights=p_ns * (1.0 - p_ns),
        score_input=True,
        max_order=2,
        n_perm=1000,
        seed=seed + 60,
        offsets=OFFSETS_20,
    )

    # 9. Ablation F: Split distal audit by 1-Mb mean GC domain (<0.36, 0.36-0.41, >=0.41)
    mb_gc_map = dict(zip(mb_df["mb"].tolist(), mb_df["gc_all"].tolist()))
    site_mb_gc = np.array([mb_gc_map[int(m)] for m in mb_te], dtype=np.float64)
    tris_te = np.array([s[9] + label[0] + s[10] for s in seqs_te])
    gc_splits = {}
    for gname, gmask in [
        ("low_gc_lt_0.36", site_mb_gc < 0.36),
        ("mid_gc_0.36_0.41", (site_mb_gc >= 0.36) & (site_mb_gc < 0.41)),
        ("high_gc_ge_0.41", site_mb_gc >= 0.41),
    ]:
        n_g = int(gmask.sum())
        if n_g < 1000:
            gc_splits[gname] = {"n": n_g, "skipped": True}
            continue
        p_g = p_te[gmask]
        r_g = r_te[gmask]
        w_g = w_te[gmask]
        rs_g = run_continuous_cli(
            [s for s, k in zip(seqs_te, gmask) if k],
            r_g,
            strata=make_quant_strata(p_g, n_bins=64),
            weights=w_g,
            score_input=True,
            max_order=2,
            n_perm=1000,
            seed=seed + 70 + len(gc_splits),
            offsets=OFFSETS_20,
        )
        dom_shift = float(r_g.sum() / max(w_g.sum(), 1e-12))
        r_cent_g = r_g - dom_shift * w_g
        tri_z = {}
        for tri in sorted(np.unique(tris_te[gmask])):
            tm = tris_te[gmask] == tri
            tri_z[str(tri)] = round(float(r_cent_g[tm].sum() / np.sqrt(max(w_g[tm].sum(), 1e-12))), 2)
        top_tri = sorted(tri_z.items(), key=lambda kv: kv[1], reverse=True)[:4]
        bot_tri = sorted(tri_z.items(), key=lambda kv: kv[1])[:4]
        s_g = rs_g["summary"]
        gc_splits[gname] = {
            "n": n_g,
            "n_mbs": int(len(np.unique(mb_te[gmask]))),
            "fg_rate": round(float(y_te[gmask].mean()), 4),
            "dom_logit_shift": round(dom_shift, 4),
            "W": round(float(s_g["total_weight"]), 1),
            "sig_o1": int(s_g["sig_005_o1"]),
            "sig_o2": int(s_g["sig_005_o2"]),
            "max_F1": round(float(rs_g["order1"]["f1"].max()), 2),
            "max_F2": round(float(rs_g["order2"]["f2"].max()), 2),
            "top_3mer_z": top_tri,
            "bot_3mer_z": bot_tri,
        }

    mb_r_sum = mb_df["z_score"].pow(2).sum()

    def pack(rs: dict, n_val: int) -> dict:
        s = rs["summary"]
        return {
            "n": int(n_val),
            "W": round(float(s["total_weight"]), 1),
            "sig_o1": int(s["sig_005_o1"]),
            "sig_o2": int(s["sig_005_o2"]),
            "max_F1": round(float(rs["order1"]["f1"].max()), 2),
            "max_F2": round(float(rs["order2"]["f2"].max()), 2),
            "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
            "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
        }

    top_o1 = [
        {"offset": int(r["offset"]), "f1": round(float(r["f1"]), 2), "p_adj": round(float(r["p_adj"]), 4)}
        for _, r in o1.head(8).iterrows()
    ]
    top_o2 = [
        {"off1": int(r["off1"]), "off2": int(r["off2"]), "f2": round(float(r["f2"]), 2), "p_adj": round(float(r["p_adj"]), 4)}
        for _, r in o2.head(12).iterrows()
    ]
    top_mbs = mb_df.reindex(mb_df["z_score"].abs().sort_values(ascending=False).index).head(10).to_dict("records")

    p_base = pack(rs_base, len(te))
    p_prox = pack(rs_prox, len(tr))
    p_mb = pack(rs_mb, len(te))
    p_kb = pack(rs_kb, len(te))
    p_call_r = pack(rs_call, int(m_call.sum()))
    p_noext = pack(rs_noext, int(m_noext.sum()))
    p_nosub = pack(rs_nosub, int(m_nosub.sum()))

    print(f"\n=== {chrom} {label} (Baymer_9mer, distal med_pos={med_pos/1e6:.2f} Mb .. {pos_te.max()/1e6:.2f} Mb) ===", flush=True)
    print(f"  Baseline distal:  {p_base}", flush=True)
    print(f"  Proximal half:    {p_prox}", flush=True)
    print(f"  1-Mb x p_q4:      {p_mb}", flush=True)
    print(f"  100-kb x p_q2:    {p_kb}", flush=True)
    print(f"  10-kb callable:   {p_call_r} (kept {100*m_call.mean():.1f}%)", flush=True)
    print(f"  Drop |z|>5 Mbs:   {p_noext} (dropped {sorted(extreme_mbs)}, kept {100*m_noext.mean():.1f}%)", flush=True)
    print(f"  Drop last 5 Mb:   {p_nosub} (kept <= {max_mb-5} Mb, {100*m_nosub.mean():.1f}%)", flush=True)
    print(f"  Per-Mb corr(GC, logit_resid) = {corr_gc_z:+.3f} | sum(z_mb^2) = {mb_r_sum:.1f} across {len(mb_df)} Mbs", flush=True)
    print(f"  Per-pos GC-AT delta logit: {per_pos_gc_shift}", flush=True)
    print(f"  Top o1: {top_o1[:5]}", flush=True)
    print(f"  Top o2: {top_o2[:6]}", flush=True)
    print("  Top 8 extreme 1-Mb bins (sorted by |z|):", flush=True)
    for row in top_mbs[:8]:
        print(
            f"    {row['mb']:2d}-{row['mb']+1:2d} Mb: n={row['n_tot']:4d} (fg={row['n_fg']:4d}, rate={row['fg_rate']:.3f}, "
            f"p_hat={row['mean_p']:.3f}) | shift={row['w_logit_shift']:+.3f} (z={row['z_score']:+6.2f}) | "
            f"GC={row['gc_all']:.3f} (fg-bg={row['gc_fg_minus_bg']})",
            flush=True,
        )

    return {
        "med_pos_mb": round(med_pos / 1e6, 2),
        "max_pos_mb": round(float(pos_te.max()) / 1e6, 2),
        "baseline_distal": p_base,
        "proximal_half": p_prox,
        "strat_1mb_pq4": p_mb,
        "strat_100kb_pq2": p_kb,
        "callable_10kb_only": {**p_call_r, "kept_frac": round(float(m_call.mean()), 4)},
        "drop_abs_z_gt_5_mbs": {
            **p_noext,
            "dropped_mbs": sorted(extreme_mbs),
            "kept_frac": round(float(m_noext.mean()), 4),
        },
        "drop_last_5mb": {**p_nosub, "cutoff_mb": max_mb - 5, "kept_frac": round(float(m_nosub.mean()), 4)},
        "gc_domain_split": gc_splits,
        "corr_mb_gc_vs_resid": round(corr_gc_z, 4),
        "sum_mb_z2": round(float(mb_r_sum), 1),
        "n_mbs": int(len(mb_df)),
        "per_pos_gc_minus_at_logit": per_pos_gc_shift,
        "top_o1": top_o1,
        "top_o2": top_o2,
        "top_10_mbs_by_abs_z": top_mbs,
        "all_mbs": mb_rows,
    }


def main() -> None:
    t0 = time.time()
    baymer = load_baymer_odd_tables()
    chroms = load_hg38_chroms({"chr18", "chr20"})
    df18 = build_chrom_df("chr18", chroms["chr18"], baymer, seed=20261202)
    df20 = build_chrom_df("chr20", chroms["chr20"], baymer, seed=20261201)

    res = {
        "chr18_A>C": diagnose_class("chr18", "A>C", df18[df18["mut_type"] == "A>C"], seed=700100),
        "chr18_C>T_nonCpG": diagnose_class(
            "chr18", "C>T_nonCpG", df18[(df18["mut_type"] == "C>T") & (df18["is_cpg"] == 0)], seed=700200
        ),
        "chr20_C>T_nonCpG": diagnose_class(
            "chr20", "C>T_nonCpG", df20[(df20["mut_type"] == "C>T") & (df20["is_cpg"] == 0)], seed=700300
        ),
        "chr20_A>C": diagnose_class("chr20", "A>C", df20[df20["mut_type"] == "A>C"], seed=700400),
    }
    res["elapsed_sec"] = round(time.time() - t0, 1)
    out_p = RES_DIR / "a3_chr18_diagnostic.json"
    out_p.write_text(json.dumps(res, indent=2))
    print(f"\nSaved {out_p} in {res['elapsed_sec']}s", flush=True)


if __name__ == "__main__":
    main()
