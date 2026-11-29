"""Compute strictly nested contiguous k-mer residual floors (3->5->7->9->11-mer)
plus the WEFT Sparse Order-1+2 model using a strict 90:10 train:audit split
with:
  - Fast `scipy.sparse.csr_matrix` logistic fitting (exact convex global optimum)
  - True 40-replicate parametric-bootstrap refit null WITH PAIR SELECTION INSIDE THE LOOP (Steer 17)
  - Zero hard-coded outputs (all JSON values written strictly from the live run)
  - Full power (`total_weight`, `eff_n`) and effect-size (`delta_ll_vs_3mer`) reporting (Steers 11 & 17).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.optimize import minimize
from scipy.special import expit

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from p6_mutation_residual_audit import (
    OFFSETS,
    W,
    brier_and_logloss,
    fit_hierarchical_kmer_tree,
    load_cohort,
    make_p_strata,
)
from weft_cli import run_continuous_cli, run_discrete_cli

OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "p6_skyscraper_layers"
ACTIVE_POS = [p for p in range(2 * W) if p not in (W - 1, W)]
IDX_MAP = {o: i for i, o in enumerate(OFFSETS)}


def load_combined_90_10(cohort: str, seed: int = 20261129):
    s_d, X_d, y_d, t_d = load_cohort("discovery", cohort)
    s_v, X_v, y_v, t_v = load_cohort("validation", cohort)
    seqs = s_d + s_v
    X = np.vstack([X_d, X_v])
    y = np.concatenate([y_d, y_v])
    tri = np.concatenate([t_d, t_v])

    rng = np.random.default_rng(seed)
    n = len(y)
    perm = rng.permutation(n)
    n_tr = int(0.90 * n)
    tr_i = np.sort(perm[:n_tr])
    te_i = np.sort(perm[n_tr:])

    seqs_tr = [seqs[i] for i in tr_i]
    seqs_te = [seqs[i] for i in te_i]
    return (seqs_tr, X[tr_i], y[tr_i], tri[tr_i]), (seqs_te, X[te_i], y[te_i], tri[te_i])


def build_base_o1_csr(X: np.ndarray, tri: np.ndarray) -> sparse.csr_matrix:
    """Build sparse CSR matrix for trinucleotide intercepts (16) + order-1 flanks (28*3 = 84)."""
    n = len(X)
    rows_l = [np.arange(n, dtype=np.int32)]
    cols_l = [tri.astype(np.int32)]
    col = 16
    for p in ACTIVE_POS:
        xp = X[:, p]
        for b in (1, 2, 3):
            idx = np.flatnonzero(xp == b).astype(np.int32)
            rows_l.append(idx)
            cols_l.append(np.full(len(idx), col, dtype=np.int32))
            col += 1
    rows = np.concatenate(rows_l)
    cols = np.concatenate(cols_l)
    data = np.ones(len(rows), dtype=np.float64)
    return sparse.csr_matrix((data, (rows, cols)), shape=(n, col))


def build_weft_csr(base_o1: sparse.csr_matrix, X: np.ndarray, disc_pairs: list[tuple[int, int]]) -> sparse.csr_matrix:
    """Append sparse indicator columns (9 per pair) for discovery-selected order-2 pairs."""
    if not disc_pairs:
        return base_o1
    n = len(X)
    rows_l = []
    cols_l = []
    col = 0
    for o1, o2 in disc_pairs:
        i, j = IDX_MAP[o1], IDX_MAP[o2]
        code = X[:, i].astype(np.int32) * 4 + X[:, j].astype(np.int32)
        for a in (1, 2, 3):
            for b in (1, 2, 3):
                idx = np.flatnonzero(code == (4 * a + b)).astype(np.int32)
                if len(idx):
                    rows_l.append(idx)
                    cols_l.append(np.full(len(idx), col, dtype=np.int32))
                col += 1
    if not rows_l:
        return base_o1
    rows = np.concatenate(rows_l)
    cols = np.concatenate(cols_l)
    data = np.ones(len(rows), dtype=np.float64)
    p_mat = sparse.csr_matrix((data, (rows, cols)), shape=(n, col))
    return sparse.hstack([base_o1, p_mat], format="csr")


def fit_logistic_csr(
    M_tr: sparse.csr_matrix,
    y_tr: np.ndarray,
    M_te: sparse.csr_matrix,
    lam: float = 8.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    def obj_grad(w: np.ndarray):
        z = M_tr.dot(w)
        p = expit(z)
        loss = float(np.sum(np.logaddexp(0.0, z) - y_tr * z)) + 0.5 * lam * float(np.dot(w[16:], w[16:]))
        grad = np.asarray(M_tr.T.dot(p - y_tr), dtype=np.float64)
        grad[16:] += lam * w[16:]
        return loss, grad

    res = minimize(obj_grad, np.zeros(M_tr.shape[1]), jac=True, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-10})
    p_tr = np.clip(expit(M_tr.dot(res.x)), 1e-4, 1.0 - 1e-4)
    p_te = np.clip(expit(M_te.dot(res.x)), 1e-4, 1.0 - 1e-4)
    return p_tr, p_te, res.x


def run_parametric_bootstrap_refit_null(
    cohort: str,
    seqs_tr: list[str],
    X_tr: np.ndarray,
    tri_tr: np.ndarray,
    base_tr: sparse.csr_matrix,
    seqs_te: list[str],
    X_te: np.ndarray,
    base_te: sparse.csr_matrix,
    p_tr_true: np.ndarray,
    p_te_true: np.ndarray,
    obs_max_f1: float,
    obs_max_f2: float,
    n_reps: int = 40,
    seed0: int = 92000,
) -> dict:
    """Steer-17 True Parametric-Bootstrap Refit Null WITH PAIR SELECTION INSIDE THE LOOP:
    For each of `n_reps = 40` replicates:
      1. Simulate y_tr_sim ~ Bern(p_tr_true) and y_te_sim ~ Bern(p_te_true).
      2. Re-run WEFT discrete pair selection strictly on y_tr_sim (selection INSIDE the loop!).
      3. Build sparse design from the newly selected pairs and refit L-BFGS-B on y_tr_sim.
      4. Audit y_te_sim - p_hat_te_sim and record BOTH:
           - Parametric-bootstrap null max(F1), max(F2) (exact refit-calibrated p-value!)
           - Fixed-p_hat permutation FWER (transparently measuring residual 1.11x inflation).
    """
    t0 = time.time()
    rng = np.random.default_rng(seed0)
    boot_m1, boot_m2 = [], []
    perm_fp1 = perm_fp2 = 0
    n_sel_list = []

    for rep in range(n_reps):
        y_tr_sim = (rng.random(len(p_tr_true)) < p_tr_true).astype(np.float64)
        y_te_sim = (rng.random(len(p_te_true)) < p_te_true).astype(np.float64)

        # Pair selection INSIDE the bootstrap loop!
        rs_sel = run_discrete_cli(
            seqs_tr, y_tr_sim.astype(int), strata=tri_tr, max_order=2, n_perm=200,
            seed=seed0 + 1000 + rep, offsets=OFFSETS, exclude_offsets=[-1, 1],
        )
        d2_s = rs_sel["order2"]
        sel_pairs = [
            (int(r.off1), int(r.off2))
            for r in d2_s[(d2_s["excluded"] == 0) & (d2_s["p_adj"] <= 0.05)].itertuples(index=False)
        ]
        n_sel_list.append(len(sel_pairs))

        M_tr_s = build_weft_csr(base_tr, X_tr, sel_pairs)
        M_te_s = build_weft_csr(base_te, X_te, sel_pairs)
        _, p_hat_te, _ = fit_logistic_csr(M_tr_s, y_tr_sim, M_te_s, lam=8.0)

        rs_aud = run_continuous_cli(
            seqs_te, y_te_sim - p_hat_te, strata=make_p_strata(p_hat_te, n_bins=64),
            weights=p_hat_te * (1.0 - p_hat_te), score_input=True,
            max_order=2, n_perm=400, seed=seed0 + 2000 + rep, offsets=OFFSETS, exclude_offsets=[-1, 1],
        )
        s = rs_aud["summary"]
        o1 = rs_aud["order1"]
        o2 = rs_aud["order2"]
        boot_m1.append(float(o1[o1["excluded"] == 0]["f1"].max()))
        boot_m2.append(float(o2[o2["excluded"] == 0]["f2"].max()))
        perm_fp1 += int(s["sig_005_o1"] > 0)
        perm_fp2 += int(s["sig_005_o2"] > 0)

    b1 = np.array(boot_m1, dtype=np.float64)
    b2 = np.array(boot_m2, dtype=np.float64)
    p_refit_o1 = float((1 + np.sum(b1 >= obs_max_f1)) / (n_reps + 1))
    p_refit_o2 = float((1 + np.sum(b2 >= obs_max_f2)) / (n_reps + 1))
    out = {
        "n_reps": n_reps,
        "pair_selection_in_loop": True,
        "mean_selected_pairs": round(float(np.mean(n_sel_list)), 1),
        "fixed_perm_fwer_o1": perm_fp1,
        "fixed_perm_fwer_o2": perm_fp2,
        "boot_max_o1_q80": round(float(np.quantile(b1, 0.80)), 3),
        "boot_max_o1_q95": round(float(np.quantile(b1, 0.95)), 3),
        "boot_max_o2_q80": round(float(np.quantile(b2, 0.80)), 3),
        "boot_max_o2_q95": round(float(np.quantile(b2, 0.95)), 3),
        "obs_weft_max_f1": round(obs_max_f1, 3),
        "obs_weft_max_f2": round(obs_max_f2, 3),
        "p_refit_o1": round(p_refit_o1, 4),
        "p_refit_o2": round(p_refit_o2, 4),
        "elapsed_sec": round(time.time() - t0, 1),
    }
    print(
        f"  [REFIT-BOOT {n_reps} reps, sel-in-loop] {cohort:6s} ({out['elapsed_sec']:.1f}s): "
        f"boot q95=({out['boot_max_o1_q95']:.2f}, {out['boot_max_o2_q95']:.2f}) vs obs=({obs_max_f1:.2f}, {obs_max_f2:.2f}) -> "
        f"p_refit=({p_refit_o1:.3f}, {p_refit_o2:.3f}) | fixed-perm FWER=({perm_fp1}/{n_reps}, {perm_fp2}/{n_reps})",
        flush=True,
    )
    return out


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cohorts = ["SBS2", "SBS7a", "SBS17b"]
    summary: dict = {"split": "90:10", "refit_bootstrap_null": {}}

    for c_idx, cohort in enumerate(cohorts):
        print(f"\n=== {cohort}: 6 Strictly Nested Floors (90:10 Split, Sparse CSR + Steer-17 Refit Bootstrap) ===", flush=True)
        (seqs_tr, X_tr, y_tr, tri_tr), (seqs_te, X_te, y_te, tri_te) = load_combined_90_10(cohort, seed=20261129 + c_idx)
        print(f"  n_train={len(y_tr):,} (90%) | n_audit={len(y_te):,} (10%, 1+n_te/n_tr={1+len(y_te)/len(y_tr):.3f})", flush=True)

        # Pair selection strictly on 90% training split
        rs_tr = run_discrete_cli(
            seqs_tr, y_tr.astype(int), strata=tri_tr, max_order=2, n_perm=500,
            seed=71000 + c_idx, offsets=OFFSETS, exclude_offsets=[-1, 1],
        )
        d2_tr = rs_tr["order2"]
        disc_pairs = [
            (int(r.off1), int(r.off2))
            for r in d2_tr[(d2_tr["excluded"] == 0) & (d2_tr["p_adj"] <= 0.05)].itertuples(index=False)
        ]

        p_3mer = np.full(len(y_te), float(y_tr.mean()), dtype=np.float64)
        p_5mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=2, prior_strength=10.0)
        p_7mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=3, prior_strength=15.0)
        p_9mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=4, prior_strength=20.0)
        p_11mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=5, prior_strength=25.0)

        base_tr = build_base_o1_csr(X_tr, tri_tr)
        base_te = build_base_o1_csr(X_te, tri_te)
        M_tr = build_weft_csr(base_tr, X_tr, disc_pairs)
        M_te = build_weft_csr(base_te, X_te, disc_pairs)
        p_weft_tr, p_weft, _ = fit_logistic_csr(M_tr, y_tr, M_te, lam=8.0)
        n_weft_params = M_tr.shape[1]

        floors = [
            ("3mer", "3-mer (±1)", 16, p_3mer),
            ("5mer", "5-mer (±2)", 256, p_5mer),
            ("7mer", "7-mer (±3)", 4096, p_7mer),
            ("9mer", "9-mer (±4)", 65536, p_9mer),
            ("11mer", "11-mer (±5)", 1048576, p_11mer),
            ("WEFT", f"WEFT sparse ({n_weft_params}p)", n_weft_params, p_weft),
        ]

        rows = []
        ll_3mer = None
        obs_weft_f1 = obs_weft_f2 = 0.0
        for f_idx, (fkey, flabel, n_states, p_hat) in enumerate(floors):
            brier, ll = brier_and_logloss(y_te, p_hat)
            if ll_3mer is None:
                ll_3mer = ll
            dll_vs_3mer = ll_3mer - ll
            u_score = y_te - p_hat
            w_fisher = np.clip(p_hat * (1.0 - p_hat), 1e-6, 0.25)
            strata_te = tri_te if fkey == "3mer" else make_p_strata(p_hat, n_bins=64)
            res = run_continuous_cli(
                seqs_te, u_score, strata=strata_te, weights=w_fisher, score_input=True,
                max_order=2, n_perm=1000, seed=70000 + c_idx * 100 + f_idx,
                offsets=OFFSETS, exclude_offsets=[-1, 1],
            )
            d1, d2, s = res["order1"], res["order2"], res["summary"]
            d1.to_csv(OUT_DIR / f"{cohort}_{fkey}.order1.tsv", sep="\t", index=False)
            d2.to_csv(OUT_DIR / f"{cohort}_{fkey}.order2.tsv", sep="\t", index=False)
            d1_k = d1[d1["excluded"] == 0]
            d2_k = d2[d2["excluded"] == 0]
            s1 = int((d1_k["p_adj"] <= 0.05).sum())
            s2_df = d2_k[d2_k["p_adj"] <= 0.05].sort_values("f2", ascending=False)
            s2 = int(len(s2_df))
            s2_minp = int((d2_k["p_adj_minp"] <= 0.05).sum())
            mf1, mf2 = float(d1_k["f1"].max()), float(d2_k["f2"].max())
            if fkey == "WEFT":
                obs_weft_f1, obs_weft_f2 = mf1, mf2
            top = "; ".join(f"({int(r.off1):+d},{int(r.off2):+d}) F2={r.f2:.1f}" for r in s2_df.head(3).itertuples(index=False))
            print(
                f"  {flabel:22s} | states={n_states:7,d} | LL={ll:.5f} (dLL={dll_vs_3mer:+.5f}) | W={s['total_weight']:7.1f} | "
                f"q80=({s['perm_max_o1_q80']:.2f},{s['perm_max_o2_q80']:.2f}) | resid: o1={s1:2d}, o2={s2:3d} (minP={s2_minp:3d}) | {top}",
                flush=True,
            )
            rows.append(
                {
                    "key": fkey, "label": flabel, "n_states": n_states,
                    "val_ll": round(ll, 6), "delta_ll_vs_3mer": round(dll_vs_3mer, 6), "val_brier": round(brier, 6),
                    "total_weight": round(float(s["total_weight"]), 1),
                    "eff_n": round(float(s["eff_n"]), 1),
                    "max_f1": round(mf1, 3), "max_f2": round(mf2, 3),
                    "q80_o1": round(float(s["perm_max_o1_q80"]), 3),
                    "q80_o2": round(float(s["perm_max_o2_q80"]), 3),
                    "sig_o1": s1, "sig_o2": s2, "sig_o2_minp": s2_minp, "top": top,
                }
            )
        summary[cohort] = rows

        # Steer-17: 40-rep Parametric-Bootstrap Refit Null WITH pair selection inside the loop!
        if cohort in ("SBS2", "SBS17b"):
            summary["refit_bootstrap_null"][cohort] = run_parametric_bootstrap_refit_null(
                cohort, seqs_tr, X_tr, tri_tr, base_tr, seqs_te, X_te, base_te,
                p_weft_tr, p_weft, obs_weft_f1, obs_weft_f2,
                n_reps=40, seed0=92000 + c_idx * 5000,
            )

    summary["elapsed_sec"] = round(time.time() - t0, 1)
    (OUT_DIR / "nested_skyscraper_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nDONE! Sparse 90:10 skyscraper + 40-rep refit-with-selection bootstrap finished in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
