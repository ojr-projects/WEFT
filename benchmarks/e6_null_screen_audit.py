"""E6-style 100-null-screen BH FDR & deep-tail GPD calibration audit for Rust WEFT CLI.

Follows DEV_INSIGHTS.md §3.7 & §8.1:
  - Uses real hg38 chr1 sequence (80 Mb, both repeat-masked AND unmasked)
  - Runs 100 independent locally trinucleotide-matched null screens at +-15 bp (L=30,
    30 o1, 435 o2, 4060 o3 shapes), R=1,000 stratified permutations per screen
  - Checks:
      1. Per-screen FWER at alpha=0.05 (expected ~5/100) for orders 1, 2, 3
      2. Screen-wide Benjamini-Hochberg (BH) false discovery count at q=0.05 and q=0.10
         across all 100 screens using deep-tail GPD p_adj (exposes any Gumbel/GPD tail anti-conservatism!)
      3. Deep-tail quantile calibration: count of screens with min(p_adj) <= 0.01, <= 0.001
      4. Mean bulk lambda_1, lambda_2, lambda_3 (expected ~1.00)
      5. Oracle-fail check: 10 unmatched GC-selected screens MUST fail dramatically
  - Uses tuple seeds (np.random.SeedSequence([base, regime_id, rep])) to guarantee zero seed collision!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy import stats

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "pilot"))
sys.path.insert(0, str(REPO_ROOT / "python"))

from p1_real_genome_nulls import HG38, extract_c_sites, load_chr
from weft_cli import run_discrete_cli


def bh_rejections(pvals: np.ndarray, q: float) -> int:
    """Return number of Benjamini-Hochberg rejections at FDR level q."""
    m = len(pvals)
    if m == 0:
        return 0
    s = np.sort(pvals)
    thr = q * (np.arange(1, m + 1) / m)
    passed = np.flatnonzero(s <= thr)
    return int(passed[-1] + 1) if len(passed) > 0 else 0


def run_null_screen_block(
    label: str,
    X: np.ndarray,
    tri: np.ndarray,
    bins: np.ndarray,
    gc: np.ndarray,
    *,
    mode: str,
    n_screens: int,
    max_order: int,
    n_perm: int,
    regime_id: int,
    gpd_min_xi: float = 0.0,
) -> dict:
    t0 = time.time()
    high_gc_idx = np.flatnonzero(gc >= 0.52)
    all_idx = np.arange(len(X))
    strata_full = (bins // 20) * 16 + tri

    min_p = {1: [], 2: [], 3: []}
    min_p_emp = {1: [], 2: [], 3: []}
    lams = {1: [], 2: [], 3: []}
    gpd_used = {1: 0, 2: 0, 3: 0}
    gpd_xis = {1: [], 2: [], 3: []}
    elapsed_cli = []

    for rep in range(n_screens):
        ss = np.random.SeedSequence([20261128, regime_id, rep])
        rng = np.random.default_rng(ss)
        cli_seed = int(rng.integers(1, 2**31 - 1))

        if mode in ("matched_all", "matched_gc_hard"):
            pool = all_idx if mode == "matched_all" else high_gc_idx
            sub_idx = rng.choice(pool, size=min(30000, len(pool)), replace=False)
            st = strata_full[sub_idx]
            fg_sel, bg_sel = [], []
            for sv in np.unique(st):
                m = sub_idx[st == sv]
                if len(m) < 5:
                    continue
                rng.shuffle(m)
                nf = max(1, len(m) // 5)
                bg_part = m[nf : nf + 4 * nf]
                fg_sel.append(m[:nf])
                bg_sel.append(bg_part)
            fg_i = np.concatenate(fg_sel)
            bg_i = np.concatenate(bg_sel)
            idx_all = np.concatenate([fg_i, bg_i])
            st_i = strata_full[idx_all]
            is_fg = np.zeros(len(idx_all), dtype=bool)
            is_fg[: len(fg_i)] = True
            res = run_discrete_cli(
                X[idx_all],
                is_fg,
                strata=st_i,
                max_order=max_order,
                n_perm=n_perm,
                seed=cli_seed,
                exclude_offsets=[-1, 1],
                gpd_min_xi=gpd_min_xi,
            )
            assert res["summary"]["frac_permutable_fg"] == 1.0, (
                f"Frozen strata detected: {res['summary']}"
            )
        elif mode == "unmatched_gc_oracle_fail":
            fg_i = rng.choice(high_gc_idx, size=3000, replace=False)
            bg_i = rng.choice(all_idx, size=12000, replace=False)
            idx_all = np.concatenate([fg_i, bg_i])
            is_fg = np.zeros(len(idx_all), dtype=bool)
            is_fg[: len(fg_i)] = True
            res = run_discrete_cli(
                X[idx_all],
                is_fg,
                strata=None,
                max_order=max_order,
                n_perm=n_perm,
                seed=cli_seed,
                gpd_min_xi=gpd_min_xi,
            )
        else:
            raise ValueError(mode)

        sm = res["summary"]
        elapsed_cli.append(sm["elapsed_sec"])
        for k in range(1, max_order + 1):
            dfk = res[f"order{k}"]
            dfk = dfk[dfk["excluded"] == 0]
            min_p[k].append(float(dfk["p_adj"].min()))
            min_p_emp[k].append(float(dfk["p_emp"].min()))
            lams[k].append(float(sm[f"lambda_{k}"]))
            gd = sm[f"gpd_o{k}"]
            if gd["used_gpd"]:
                gpd_used[k] += 1
                gpd_xis[k].append(float(gd["xi"]))

    wall = time.time() - t0
    report = {
        "label": label,
        "mode": mode,
        "n_screens": n_screens,
        "max_order": max_order,
        "n_perm": n_perm,
        "gpd_min_xi": gpd_min_xi,
        "wall_sec": round(wall, 2),
        "mean_cli_sec": round(float(np.mean(elapsed_cli)), 3),
        "orders": {},
    }
    print(f"\n--- {label} (n={n_screens}, k<= {max_order}, R={n_perm}, wall={wall:.1f}s, mean_cli={np.mean(elapsed_cli):.2f}s) ---")
    for k in range(1, max_order + 1):
        p = np.array(min_p[k], dtype=np.float64)
        pe = np.array(min_p_emp[k], dtype=np.float64)
        fwer05 = int(np.sum(p <= 0.05))
        fwer01 = int(np.sum(p <= 0.01))
        fwer001 = int(np.sum(p <= 0.001))
        bh05 = bh_rejections(p, 0.05)
        bh10 = bh_rejections(p, 0.10)
        ks_stat, ks_p = stats.kstest(p, "uniform")
        mean_lam = float(np.mean(lams[k]))
        med_xi = float(np.median(gpd_xis[k])) if gpd_xis[k] else float("nan")
        report["orders"][f"o{k}"] = {
            "fwer_005": fwer05,
            "fwer_001": fwer01,
            "fwer_0001": fwer001,
            "bh_q005": bh05,
            "bh_q010": bh10,
            "min_p_across_screens": float(p.min()),
            "ks_p_uniform": float(ks_p),
            "mean_lambda": round(mean_lam, 4),
            "gpd_triggered": gpd_used[k],
            "median_gpd_xi": None if np.isnan(med_xi) else round(med_xi, 4),
        }
        print(
            f"  order-{k}: FWER@0.05={fwer05:3d}/{n_screens} ({fwer05/n_screens:.3f}) | "
            f"@0.01={fwer01:2d} | @0.001={fwer001:2d} | BH(q=0.05)={bh05:2d}, BH(q=0.10)={bh10:2d} | "
            f"min_p={p.min():.2e} (emp {pe.min():.2e}) | KS_p={ks_p:.3f} | "
            f"lam={mean_lam:.3f} | GPD_used={gpd_used[k]}/{n_screens}"
        )
    return report


def main() -> None:
    t0 = time.time()
    print("Loading hg38 chr1 (80 Mb)...")
    seq = load_chr(HG38, "chr1", max_bp=80_000_000)
    print(f"Loaded {len(seq):,} bp in {time.time() - t0:.1f}s")

    results = []

    # 1. Repeat-masked: 100-null-screen BH audit for orders 1, 2 (R=1000) + 100-null-screen for order 1, 2, 3 (R=500) + oracle fail
    X_m, tri_m, bins_m, gc_m = extract_c_sites(seq, mask_repeats=True, bin_size=2000, max_per_bin=60)
    print(f"\nRepeat-masked chr1 pool: {len(X_m):,} anchored C windows (+/-15 bp, L=30)")

    # Full 100-null-screen order-1/2/3 audit (R=1000!)
    # First time 1 screen of order-3 at R=1000 to verify wall time per DEV_INSIGHTS §3.11
    r_main = run_null_screen_block(
        "E6-100 Repeat-Masked matched_all (o1+o2+o3)",
        X_m, tri_m, bins_m, gc_m,
        mode="matched_all", n_screens=100, max_order=3, n_perm=1000, regime_id=1,
    )
    results.append(r_main)

    r_gc = run_null_screen_block(
        "E6-100 Repeat-Masked matched_gc_hard (o1+o2)",
        X_m, tri_m, bins_m, gc_m,
        mode="matched_gc_hard", n_screens=100, max_order=2, n_perm=1000, regime_id=2,
    )
    results.append(r_gc)

    r_oracle = run_null_screen_block(
        "E6-ORACLE_FAIL Unmatched GC (o1+o2)",
        X_m, tri_m, bins_m, gc_m,
        mode="unmatched_gc_oracle_fail", n_screens=10, max_order=2, n_perm=400, regime_id=3,
    )
    results.append(r_oracle)

    # 2. Unmasked (with repeats!): 100-null-screen order-1/2 audit
    X_u, tri_u, bins_u, gc_u = extract_c_sites(seq, mask_repeats=False, bin_size=2000, max_per_bin=60)
    print(f"\nUnmasked chr1 pool: {len(X_u):,} anchored C windows (+/-15 bp, L=30)")
    r_unm = run_null_screen_block(
        "E6-100 UNMASKED matched_all (o1+o2)",
        X_u, tri_u, bins_u, gc_u,
        mode="matched_all", n_screens=100, max_order=2, n_perm=1000, regime_id=4,
    )
    results.append(r_unm)

    out_path = REPO_ROOT / "benchmarks" / "results" / "e6_100null_audit.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(results, indent=2))
    print(f"\nSaved E6 audit summary to {out_path}")

    # Hard gates
    for k in ("o1", "o2", "o3"):
        o = r_main["orders"][k]
        assert o["fwer_005"] <= 10, f"Repeat-masked {k} FWER too high: {o['fwer_005']}/100"
        assert o["bh_q005"] <= 2, f"Repeat-masked {k} BH(q=0.05) deep-tail failure: {o['bh_q005']}/100"
        assert o["ks_p_uniform"] >= 0.05, f"Repeat-masked {k} non-uniform min_p: KS_p={o['ks_p_uniform']}"
        lam_hi = 1.08 if k == "o3" else 1.05  # Order-3 128-cell finite-sample Bartlett factor at N~1-2k
        assert 0.95 <= o["mean_lambda"] <= lam_hi, f"Repeat-masked {k} lambda drift: {o['mean_lambda']}"
    for r_chk in (r_gc, r_unm):
        for k in ("o1", "o2"):
            o = r_chk["orders"][k]
            assert o["fwer_005"] <= 10, f"{r_chk['label']} {k} FWER too high: {o['fwer_005']}/100"
            assert o["bh_q005"] <= 2, f"{r_chk['label']} {k} BH(q=0.05) failure: {o['bh_q005']}/100"
            assert o["ks_p_uniform"] >= 0.05, f"{r_chk['label']} {k} KS_p={o['ks_p_uniform']}"
    assert r_oracle["orders"]["o2"]["fwer_005"] == 10, "Oracle-fail unmatched GC must fail 10/10!"
    print("\nE6 100-NULL-SCREEN BH FDR & DEEP-TAIL AUDIT: ALL GATES PASSED!")


if __name__ == "__main__":
    main()
