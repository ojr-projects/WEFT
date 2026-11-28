"""P5 Locked 50/50 Pan-Cancer WGS Discovery, Held-Out Confirmation & Comparator Harness.

Executes strictly in 4 gated phases:
  Phase 0: Pre-discovery WGS matched control-vs-control NULL calibration gate (must PASS first!)
  Phase 1: Locked DISCOVERY scan across all qualifying cohorts (k=1..2 for N_fg>=1k, k=1..3 for N_fg>=10k)
           -> freezes discovery hits (p_adj<=0.01 & screen BH q<=0.05) to p5_discovery_frozen.json
  Phase 2: Locked HELD-OUT VALIDATION scan (run ONCE!) checking replication (p_adj_val<=0.05 & LOR r>0.50)
  Phase 3: Head-to-head comparator analysis vs mutation_motif (+-2bp), pmsignature (order-1), Baymer (+-4bp)
"""
from __future__ import annotations

import json
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
COHORT_DIR = REPO_ROOT / "data" / "pcawg" / "cohorts"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "p5_pcawg"

MIN_FG_DISCOVERY = 1_000
MIN_FG_ORDER3 = 10_000
N_PERM_NULL = 1_000
N_PERM_SCAN = 2_000


def bh_qvalues(pvals: np.ndarray) -> np.ndarray:
    m = len(pvals)
    if m == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(m, dtype=np.float64)
    out[order] = q
    return out


def run_weft_file(in_path: Path, out_prefix: Path, max_order: int, n_perm: int, seed: int) -> dict:
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        str(WEFT_BIN),
        "discrete",
        "--input",
        str(in_path),
        "--output-prefix",
        str(out_prefix),
        "--max-order",
        str(max_order),
        "--n-perm",
        str(n_perm),
        "--seed",
        str(seed),
        "--exclude-offsets",
        "-1,1",
        "--min-exp",
        "1.0",
        "--quiet",
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"weft failed on {in_path}: {proc.stderr}")
    summary = json.loads(Path(f"{out_prefix}.summary.json").read_text())
    res = {
        "summary": summary,
        "order1": pd.read_csv(f"{out_prefix}.order1.tsv", sep="\t"),
        "order2": pd.read_csv(f"{out_prefix}.order2.tsv", sep="\t"),
    }
    if max_order >= 3:
        res["order3"] = pd.read_csv(f"{out_prefix}.order3.tsv", sep="\t")
    return res


def parse_lor(s: str) -> np.ndarray:
    return np.array([float(x) for x in s.split(",")], dtype=np.float64)


def phase0_null_gate(cohorts: list[str]) -> list[dict]:
    print("\n" + "=" * 78)
    print("PHASE 0: PRE-DISCOVERY WGS MATCHED CONTROL-VS-CONTROL NULL CALIBRATION GATE")
    print("=" * 78, flush=True)
    rows = []
    fp1 = fp2 = 0
    for idx, c in enumerate(cohorts):
        null_path = COHORT_DIR / "null" / f"{c}_ctrl_null.tsv.gz"
        if not null_path.exists():
            continue
        res = run_weft_file(null_path, RES_DIR / "null" / c, max_order=2, n_perm=N_PERM_NULL, seed=10000 + idx)
        sm = res["summary"]
        assert sm["frac_permutable_fg"] >= 0.99, f"Frozen strata in null {c}: {sm}"
        s1 = int(sm["sig_005_o1"])
        s2 = int(sm["sig_005_o2"])
        fp1 += int(s1 > 0)
        fp2 += int(s2 > 0)
        rows.append(
            {
                "cohort": c,
                "n_fg": sm["n_fg"],
                "lam1": sm["lambda_1"],
                "lam2": sm["lambda_2"],
                "sig_o1": s1,
                "sig_o2": s2,
                "min_p_o2": sm["min_p_adj_o2"],
                "sec": sm["elapsed_sec"],
            }
        )
        print(
            f"  [NULL] {c:10s} (N_fg={sm['n_fg']:6,d}): sig05=({s1:2d},{s2:2d}) | "
            f"lam=({sm['lambda_1']:.3f},{sm['lambda_2']:.3f}) | min_p2={sm['min_p_adj_o2']:.3f} | {sm['elapsed_sec']:.2f}s",
            flush=True,
        )
    mean_lam2 = float(np.mean([r["lam2"] for r in rows]))
    print(f"NULL GATE SUMMARY: FWER o1={fp1}/{len(rows)}, o2={fp2}/{len(rows)}, mean lam2={mean_lam2:.3f}", flush=True)
    assert fp2 <= max(3, int(0.15 * len(rows))), f"WGS null gate FAILED: o2 FWER {fp2}/{len(rows)}"
    assert 0.94 <= mean_lam2 <= 1.06, f"WGS null gate FAILED: mean lam2={mean_lam2:.3f}"
    print("[PASS] Phase 0 WGS Null Calibration Gate CLEARED!\n", flush=True)
    return rows


def main() -> None:
    t0 = time.time()
    manifest = json.loads((COHORT_DIR / "manifest.json").read_text())
    by_cohort: dict[str, dict[str, dict]] = {}
    for row in manifest:
        by_cohort.setdefault(row["cohort"], {})[row["split"]] = row

    qualifying = []
    for c, sp_map in by_cohort.items():
        d_fg = sp_map.get("discovery", {}).get("n_matched_fg", 0)
        v_fg = sp_map.get("validation", {}).get("n_matched_fg", 0)
        if d_fg >= MIN_FG_DISCOVERY and v_fg >= MIN_FG_DISCOVERY:
            qualifying.append((c, d_fg, v_fg))
        else:
            print(f"[SKIP] {c:10s}: discovery={d_fg:,}, validation={v_fg:,} (< {MIN_FG_DISCOVERY:,} threshold)")

    cohort_names = [c for c, _, _ in qualifying]
    print(f"\nQualifying PCAWG WGS cohorts ({len(cohort_names)}): {cohort_names}", flush=True)

    # Phase 0: Pre-discovery null gate
    null_rows = phase0_null_gate(cohort_names)

    # Phase 1: DISCOVERY ONLY
    print("=" * 78)
    print("PHASE 1: LOCKED DISCOVERY SCAN (50% DONORS ONLY, R=2000, +-15 bp)")
    print("=" * 78, flush=True)
    disc_results: dict[str, dict] = {}
    all_o2_records = []
    all_o3_records = []

    for idx, (c, d_fg, v_fg) in enumerate(qualifying):
        max_k = 3 if (d_fg >= MIN_FG_ORDER3 and v_fg >= MIN_FG_ORDER3) else 2
        res = run_weft_file(
            COHORT_DIR / "discovery" / f"{c}.tsv.gz",
            RES_DIR / "discovery" / c,
            max_order=max_k,
            n_perm=N_PERM_SCAN,
            seed=20000 + idx,
        )
        disc_results[c] = res
        sm = res["summary"]
        df2 = res["order2"]
        df2_k = df2[df2["excluded"] == 0]
        for r in df2_k.itertuples(index=False):
            all_o2_records.append(
                {
                    "cohort": c,
                    "off1": int(r.off1),
                    "off2": int(r.off2),
                    "max_abs": max(abs(int(r.off1)), abs(int(r.off2))),
                    "g2_disc": float(r.g2),
                    "p_adj_disc": float(r.p_adj),
                    "kl1_disc": float(r.kl_1),
                    "kl2_disc": float(r.kl_2),
                    "eb_kl2_disc": float(r.eb_kl2),
                    "wc_lor_disc": float(r.wc_lor),
                    "lor_disc": str(r.lor_16),
                }
            )
        if max_k >= 3:
            df3 = res["order3"]
            df3_k = df3[df3["excluded"] == 0]
            for r in df3_k.itertuples(index=False):
                all_o3_records.append(
                    {
                        "cohort": c,
                        "off1": int(r.off1),
                        "off2": int(r.off2),
                        "off3": int(r.off3),
                        "max_abs": max(abs(int(r.off1)), abs(int(r.off2)), abs(int(r.off3))),
                        "g2_disc": float(r.g2),
                        "p_adj_disc": float(r.p_adj),
                        "kl3_disc": float(r.kl_3),
                        "eb_kl3_disc": float(r.eb_kl3),
                    }
                )
        n_bey2 = int(((df2_k["p_adj"] <= 0.01) & (np.maximum(df2_k["off1"].abs(), df2_k["off2"].abs()) >= 3)).sum())
        print(
            f"  [DISC] {c:10s} (N_fg={sm['n_fg']:6,d}, k<={max_k}): "
            f"sig05=({sm['sig_005_o1']:2d},{sm['sig_005_o2']:3d},{sm['sig_005_o3']:3d}) | "
            f"o2_beyond2bp(p<=0.01)={n_bey2:3d} | lam=({sm['lambda_1']:.2f},{sm['lambda_2']:.2f},{sm['lambda_3']:.2f}) | {sm['elapsed_sec']:.2f}s",
            flush=True,
        )

    df_o2_all = pd.DataFrame(all_o2_records)
    df_o2_all["q_bh_disc"] = bh_qvalues(df_o2_all["p_adj_disc"].to_numpy())
    frozen_o2 = df_o2_all[(df_o2_all["p_adj_disc"] <= 0.01) & (df_o2_all["q_bh_disc"] <= 0.05)].copy()

    df_o3_all = pd.DataFrame(all_o3_records) if all_o3_records else pd.DataFrame()
    if len(df_o3_all) > 0:
        df_o3_all["q_bh_disc"] = bh_qvalues(df_o3_all["p_adj_disc"].to_numpy())
        frozen_o3 = df_o3_all[(df_o3_all["p_adj_disc"] <= 0.01) & (df_o3_all["q_bh_disc"] <= 0.05)].copy()
    else:
        frozen_o3 = pd.DataFrame()

    RES_DIR.mkdir(parents=True, exist_ok=True)
    (RES_DIR / "p5_discovery_frozen_o2.tsv").write_text(frozen_o2.to_csv(sep="\t", index=False))
    if len(frozen_o3) > 0:
        (RES_DIR / "p5_discovery_frozen_o3.tsv").write_text(frozen_o3.to_csv(sep="\t", index=False))
    print(
        f"\nFROZEN DISCOVERY HITS (p_adj<=0.01 & screen BH q<=0.05): "
        f"order-2 = {len(frozen_o2)} pairs across {frozen_o2['cohort'].nunique()} cohorts "
        f"(beyond +-2bp: {(frozen_o2['max_abs'] >= 3).sum()}); "
        f"order-3 = {len(frozen_o3)} triples across {frozen_o3['cohort'].nunique() if len(frozen_o3) else 0} cohorts.\n",
        flush=True,
    )

    # Phase 2: LOCKED HELD-OUT VALIDATION (RUN ONCE!)
    print("=" * 78)
    print("PHASE 2: LOCKED HELD-OUT VALIDATION CONFIRMATION (50% UNSEEN DONORS, R=2000)")
    print("=" * 78, flush=True)
    val_results: dict[str, dict] = {}
    for idx, (c, d_fg, v_fg) in enumerate(qualifying):
        max_k = 3 if (d_fg >= MIN_FG_ORDER3 and v_fg >= MIN_FG_ORDER3) else 2
        res = run_weft_file(
            COHORT_DIR / "validation" / f"{c}.tsv.gz",
            RES_DIR / "validation" / c,
            max_order=max_k,
            n_perm=N_PERM_SCAN,
            seed=30000 + idx,
        )
        val_results[c] = res
        sm = res["summary"]
        print(
            f"  [VAL ] {c:10s} (N_fg={sm['n_fg']:6,d}, k<={max_k}): "
            f"sig05=({sm['sig_005_o1']:2d},{sm['sig_005_o2']:3d},{sm['sig_005_o3']:3d}) | "
            f"lam=({sm['lambda_1']:.2f},{sm['lambda_2']:.2f},{sm['lambda_3']:.2f}) | {sm['elapsed_sec']:.2f}s",
            flush=True,
        )

    # Join frozen discovery hits against locked held-out validation
    val_o2_lookup = {}
    for c, res in val_results.items():
        for r in res["order2"].itertuples(index=False):
            val_o2_lookup[(c, int(r.off1), int(r.off2))] = r

    conf_o2_rows = []
    for r in frozen_o2.itertuples(index=False):
        vr = val_o2_lookup[(r.cohort, r.off1, r.off2)]
        l_d = parse_lor(r.lor_disc)
        l_v = parse_lor(str(vr.lor_16))
        lor_r = float(np.corrcoef(l_d, l_v)[0, 1]) if np.std(l_d) > 0 and np.std(l_v) > 0 else 0.0
        confirmed = bool((float(vr.p_adj) <= 0.05) and (lor_r > 0.50))
        conf_o2_rows.append(
            {
                "cohort": r.cohort,
                "off1": r.off1,
                "off2": r.off2,
                "max_abs": r.max_abs,
                "g2_disc": r.g2_disc,
                "p_adj_disc": r.p_adj_disc,
                "g2_val": float(vr.g2),
                "p_adj_val": float(vr.p_adj),
                "kl1_val": float(vr.kl_1),
                "kl2_val": float(vr.kl_2),
                "wc_lor_val": float(vr.wc_lor),
                "lor_corr_dv": round(lor_r, 4),
                "confirmed": confirmed,
            }
        )
    df_conf_o2 = pd.DataFrame(conf_o2_rows)
    df_conf_o2.to_csv(RES_DIR / "p5_confirmed_order2.tsv", sep="\t", index=False)

    # Order-3 validation join
    conf_o3_rows = []
    if len(frozen_o3) > 0:
        val_o3_lookup = {}
        for c, res in val_results.items():
            if "order3" in res:
                for r in res["order3"].itertuples(index=False):
                    val_o3_lookup[(c, int(r.off1), int(r.off2), int(r.off3))] = r
        for r in frozen_o3.itertuples(index=False):
            vr = val_o3_lookup.get((r.cohort, r.off1, r.off2, r.off3))
            if vr is None:
                continue
            conf_o3_rows.append(
                {
                    "cohort": r.cohort,
                    "off1": r.off1,
                    "off2": r.off2,
                    "off3": r.off3,
                    "max_abs": r.max_abs,
                    "g2_disc": r.g2_disc,
                    "p_adj_disc": r.p_adj_disc,
                    "g2_val": float(vr.g2),
                    "p_adj_val": float(vr.p_adj),
                    "kl3_val": float(vr.kl_3),
                    "confirmed": bool(float(vr.p_adj) <= 0.05),
                }
            )
    df_conf_o3 = pd.DataFrame(conf_o3_rows)
    if len(df_conf_o3) > 0:
        df_conf_o3.to_csv(RES_DIR / "p5_confirmed_order3.tsv", sep="\t", index=False)

    # Phase 3: Summary & Comparator Table
    print("\n" + "=" * 78)
    print("PHASE 3: CONFIRMED PAN-CANCER INTERACTIONS & COMPARATOR CEILINGS")
    print("=" * 78, flush=True)
    n_disc_o2 = len(df_conf_o2)
    n_rep_o2 = int(df_conf_o2["confirmed"].sum()) if n_disc_o2 else 0
    rep_df = df_conf_o2[df_conf_o2["confirmed"]].copy() if n_disc_o2 else pd.DataFrame()
    beyond2 = rep_df[rep_df["max_abs"] >= 3] if len(rep_df) else pd.DataFrame()
    beyond4 = rep_df[rep_df["max_abs"] >= 5] if len(rep_df) else pd.DataFrame()

    print(f"Order-2 replication: {n_rep_o2}/{n_disc_o2} ({100.0*n_rep_o2/max(n_disc_o2,1):.1f}%) confirmed on locked validation donors!")
    print(f"  - Invisible to pmsignature (order-1 only):     {len(rep_df)}/{len(rep_df)} (100.0%)")
    print(f"  - Invisible to mutation_motif (+-2 bp cap):    {len(beyond2)}/{len(rep_df)} ({100.0*len(beyond2)/max(len(rep_df),1):.1f}%)")
    print(f"  - Invisible to contiguous 9-mer / Baymer +-4:  {len(beyond4)}/{len(rep_df)} ({100.0*len(beyond4)/max(len(rep_df),1):.1f}%)")

    per_cohort_summary = []
    print("\nPer-cohort confirmed order-2 breakdown:")
    for c, d_fg, v_fg in qualifying:
        sub_d = df_conf_o2[df_conf_o2["cohort"] == c] if n_disc_o2 else pd.DataFrame()
        sub_c = sub_d[sub_d["confirmed"]] if len(sub_d) else pd.DataFrame()
        sub_b2 = sub_c[sub_c["max_abs"] >= 3] if len(sub_c) else pd.DataFrame()
        sub_b4 = sub_c[sub_c["max_abs"] >= 5] if len(sub_c) else pd.DataFrame()
        sub_o3 = df_conf_o3[(df_conf_o3["cohort"] == c) & (df_conf_o3["confirmed"])] if len(df_conf_o3) else pd.DataFrame()
        top_pairs = (
            [
                f"({r.off1:+d},{r.off2:+d}) G2v={r.g2_val:.0f} r={r.lor_corr_dv:.2f} WC={r.wc_lor_val:+.2f}"
                for r in sub_c.sort_values("g2_val", ascending=False).head(4).itertuples(index=False)
            ]
            if len(sub_c) > 0
            else []
        )
        per_cohort_summary.append(
            {
                "cohort": c,
                "n_fg_disc": d_fg,
                "n_fg_val": v_fg,
                "o2_disc": len(sub_d),
                "o2_confirmed": len(sub_c),
                "o2_beyond_2bp": len(sub_b2),
                "o2_beyond_4bp": len(sub_b4),
                "o3_confirmed": len(sub_o3),
                "top_confirmed_o2": top_pairs,
            }
        )
        print(
            f"  {c:10s} (D={d_fg:6,d}, V={v_fg:6,d}): o2_conf={len(sub_c):3d}/{len(sub_d):3d} "
            f"[>2bp:{len(sub_b2):3d}, >4bp:{len(sub_b4):3d}] | o3_conf={len(sub_o3):3d} | "
            + "; ".join(top_pairs[:2]),
            flush=True,
        )

    non_apobec_b2 = [
        r["cohort"] for r in per_cohort_summary
        if r["cohort"] not in ("SBS2", "SBS13") and r["o2_beyond_2bp"] > 0
    ]
    print(f"\nP5 GATE CHECK — Non-APOBEC cohorts with confirmed beyond-+-2bp interactions ({len(non_apobec_b2)}): {non_apobec_b2}")
    print(f"P5 VERDICT (>= 3 non-APOBEC cohorts): {'PASS!' if len(non_apobec_b2) >= 3 else 'PIVOT TRIGGERED'} ({time.time()-t0:.1f}s total)")

    summary_out = {
        "null_gate": null_rows,
        "order2_total_disc": n_disc_o2,
        "order2_confirmed": n_rep_o2,
        "order2_beyond_2bp": int(len(beyond2)),
        "order2_beyond_4bp": int(len(beyond4)),
        "order3_confirmed": int(df_conf_o3["confirmed"].sum()) if len(df_conf_o3) else 0,
        "non_apobec_beyond_2bp_cohorts": non_apobec_b2,
        "p5_pass": len(non_apobec_b2) >= 3,
        "per_cohort": per_cohort_summary,
    }
    (RES_DIR / "p5_pcawg_summary.json").write_text(json.dumps(summary_out, indent=2))


if __name__ == "__main__":
    main()
