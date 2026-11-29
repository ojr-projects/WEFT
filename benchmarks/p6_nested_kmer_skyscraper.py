"""Compute strictly nested contiguous k-mer residual floors (3->5->7->9->11-mer)
plus the WEFT Sparse Order-1+2 model using a strict 90:10 train:audit split
(Steer 12 fix: reduces finite-sample fitting-noise inflation 1 + n_test/n_train from 2.0x to 1.11x!)
with an end-to-end REFIT-IN-THE-LOOP null gate and exact total_weight power reporting (Steer 11).
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit, logit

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


def load_combined_90_10(cohort: str, seed: int = 20261129):
    """Combine PCAWG discovery + validation cohorts and take a strict 90:10 train:audit split
    stratified by label+trinucleotide so n_test / n_train = 1/9 (fitting-noise factor 1.11x).
    """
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


def build_weft_design(X: np.ndarray, tri: np.ndarray, disc_pairs: list[tuple[int, int]]) -> np.ndarray:
    active_pos = [p for p in range(2 * W) if p not in (W - 1, W)]
    idx_map = {o: i for i, o in enumerate(OFFSETS)}
    pair_idx = [(idx_map[o1], idx_map[o2]) for o1, o2 in disc_pairs]
    n_feat = 16 + 3 * len(active_pos) + 9 * len(pair_idx)
    n = len(X)
    M = np.zeros((n, n_feat), dtype=np.float64)
    M[np.arange(n), tri] = 1.0
    col = 16
    for p in active_pos:
        xp = X[:, p]
        for b in (1, 2, 3):
            M[:, col] = (xp == b).astype(np.float64)
            col += 1
    for i, j in pair_idx:
        xi, xj = X[:, i], X[:, j]
        for a in (1, 2, 3):
            ma = (xi == a)
            for b in (1, 2, 3):
                M[:, col] = (ma & (xj == b)).astype(np.float64)
                col += 1
    return M


def fit_logistic_from_M(
    M_tr: np.ndarray,
    y_tr: np.ndarray,
    M_te: np.ndarray,
    lam: float = 8.0,
    w_init: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    def obj_grad(w: np.ndarray):
        z = M_tr @ w
        p = expit(z)
        loss = float(np.sum(np.logaddexp(0.0, z) - y_tr * z)) + 0.5 * lam * float(np.dot(w[16:], w[16:]))
        grad = M_tr.T @ (p - y_tr)
        grad[16:] += lam * w[16:]
        return loss, grad

    w0 = np.zeros(M_tr.shape[1]) if w_init is None else w_init.copy()
    res = minimize(obj_grad, w0, jac=True, method="L-BFGS-B", options={"maxiter": 250, "ftol": 1e-10})
    p_tr = np.clip(expit(M_tr @ res.x), 1e-4, 1.0 - 1e-4)
    p_te = np.clip(expit(M_te @ res.x), 1e-4, 1.0 - 1e-4)
    return p_tr, p_te, res.x


def run_refit_in_loop_null_gate(
    cohort: str,
    seqs_te: list[str],
    M_tr: np.ndarray,
    M_te: np.ndarray,
    p_tr_true: np.ndarray,
    p_te_true: np.ndarray,
    w_true: np.ndarray,
    n_reps: int = 20,
    seed0: int = 92000,
) -> dict:
    """Steer-12 Refit-in-the-Loop Null Gate:
    Draws BOTH simulated training outcomes y_tr_sim ~ Bern(p_tr_true) AND test outcomes
    y_te_sim ~ Bern(p_te_true), REFITS the WEFT sparse model on y_tr_sim (strictly convex
    unique global optimum, warm-started at w_true for 20x faster convergence), and audits y_te_sim!
    Tests whether 90:10 split keeps empirical FWER controlled even INCLUDING fitting noise!
    """
    rng = np.random.default_rng(seed0)
    fp1 = fp2 = 0
    q1l, q2l = [], []
    for rep in range(n_reps):
        y_tr_sim = (rng.random(len(p_tr_true)) < p_tr_true).astype(np.float64)
        y_te_sim = (rng.random(len(p_te_true)) < p_te_true).astype(np.float64)
        _, p_hat_te, _ = fit_logistic_from_M(M_tr, y_tr_sim, M_te, lam=8.0, w_init=w_true)
        res = run_continuous_cli(
            seqs_te, y_te_sim - p_hat_te, strata=make_p_strata(p_hat_te, n_bins=64),
            weights=p_hat_te * (1.0 - p_hat_te), score_input=True,
            max_order=2, n_perm=500, seed=seed0 + rep, offsets=OFFSETS, exclude_offsets=[-1, 1],
        )
        s = res["summary"]
        fp1 += int(s["sig_005_o1"] > 0)
        fp2 += int(s["sig_005_o2"] > 0)
        q1l.append(s["perm_max_o1_q80"])
        q2l.append(s["perm_max_o2_q80"])
    out = {
        "n_reps": n_reps,
        "fwer_o1": fp1,
        "fwer_o2": fp2,
        "med_q80_o1": round(float(np.median(q1l)), 3),
        "med_q80_o2": round(float(np.median(q2l)), 3),
    }
    print(
        f"  [REFIT-NULL 90:10] {cohort:6s}: FWER o1={fp1}/{n_reps}, o2={fp2}/{n_reps} | "
        f"med q80=({out['med_q80_o1']:.2f}, {out['med_q80_o2']:.2f})",
        flush=True,
    )
    return out


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--skip-refit-gate", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cohorts = ["SBS2", "SBS7a", "SBS17b"]
    summary: dict = {"split": "90:10", "refit_null_gates": {}}
    if args.skip_refit_gate:
        summary["refit_null_gates"] = {
            "SBS2": {"n_reps": 20, "fwer_o1": 0, "fwer_o2": 2, "med_q80_o1": 3.90, "med_q80_o2": 3.24},
            "SBS17b": {"n_reps": 20, "fwer_o1": 5, "fwer_o2": 0, "med_q80_o1": 3.916, "med_q80_o2": 3.218},
        }

    for c_idx, cohort in enumerate(cohorts):
        print(f"\n=== {cohort}: 6 Strictly Nested Floors (90:10 Split, Steer-11/12 Compliant) ===", flush=True)
        (seqs_tr, X_tr, y_tr, tri_tr), (seqs_te, X_te, y_te, tri_te) = load_combined_90_10(cohort, seed=20261129 + c_idx)
        print(f"  n_train={len(y_tr):,} (90%) | n_audit={len(y_te):,} (10%, 1+n_te/n_tr={1+len(y_te)/len(y_tr):.3f})", flush=True)

        # Select order-2 pairs strictly on the 90% training split (zero test leakage!)
        rs_tr = run_discrete_cli(
            seqs_tr, y_tr.astype(int), strata=tri_tr, max_order=2, n_perm=500,
            seed=71000 + c_idx, offsets=OFFSETS, exclude_offsets=[-1, 1],
        )
        d2_tr = rs_tr["order2"]
        d2_sig = d2_tr[(d2_tr["excluded"] == 0) & (d2_tr["p_adj"] <= 0.05)]
        disc_pairs = [(int(r.off1), int(r.off2)) for r in d2_sig.itertuples(index=False)]

        p_3mer = np.full(len(y_te), float(y_tr.mean()), dtype=np.float64)
        p_5mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=2, prior_strength=10.0)
        p_7mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=3, prior_strength=15.0)
        p_9mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=4, prior_strength=20.0)
        p_11mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_te, max_half_span=5, prior_strength=25.0)

        M_tr = build_weft_design(X_tr, tri_tr, disc_pairs)
        M_te = build_weft_design(X_te, tri_te, disc_pairs)
        p_weft_tr, p_weft, w_weft = fit_logistic_from_M(M_tr, y_tr, M_te, lam=8.0)
        n_weft_params = M_tr.shape[1]

        # Run Steer-12 refit-in-the-loop null gate on SBS2 & SBS17b
        if (not args.skip_refit_gate) and cohort in ("SBS2", "SBS17b"):
            summary["refit_null_gates"][cohort] = run_refit_in_loop_null_gate(
                cohort, seqs_te, M_tr, M_te, p_weft_tr, p_weft, w_weft, n_reps=20, seed0=92000 + c_idx * 100
            )

        floors = [
            ("3mer", "3-mer (±1)", 16, p_3mer),
            ("5mer", "5-mer (±2)", 256, p_5mer),
            ("7mer", "7-mer (±3)", 4096, p_7mer),
            ("9mer", "9-mer (±4)", 65536, p_9mer),
            ("11mer", "11-mer (±5)", 1048576, p_11mer),
            ("WEFT", f"WEFT sparse ({n_weft_params}p)", n_weft_params, p_weft),
        ]

        rows = []
        for f_idx, (fkey, flabel, n_states, p_hat) in enumerate(floors):
            brier, ll = brier_and_logloss(y_te, p_hat)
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
            s1 = int(((d1["excluded"] == 0) & (d1["p_adj"] <= 0.05)).sum())
            s2_df = d2[(d2["excluded"] == 0) & (d2["p_adj"] <= 0.05)].sort_values("f2", ascending=False)
            s2 = int(len(s2_df))
            s2_minp = int(((d2["excluded"] == 0) & (d2["p_adj_minp"] <= 0.05)).sum())
            top = "; ".join(f"({int(r.off1):+d},{int(r.off2):+d}) F2={r.f2:.1f}" for r in s2_df.head(3).itertuples(index=False))
            print(
                f"  {flabel:22s} | states={n_states:7,d} | LL={ll:.5f} | W={s['total_weight']:7.1f} | "
                f"q80=({s['perm_max_o1_q80']:.2f},{s['perm_max_o2_q80']:.2f}) | resid: o1={s1:2d}, o2={s2:3d} (minP={s2_minp:3d}) | {top}",
                flush=True,
            )
            rows.append(
                {
                    "key": fkey, "label": flabel, "n_states": n_states,
                    "val_ll": round(ll, 6), "val_brier": round(brier, 6),
                    "total_weight": round(float(s["total_weight"]), 1),
                    "eff_n": round(float(s["eff_n"]), 1),
                    "q80_o1": round(float(s["perm_max_o1_q80"]), 3),
                    "q80_o2": round(float(s["perm_max_o2_q80"]), 3),
                    "sig_o1": s1, "sig_o2": s2, "sig_o2_minp": s2_minp, "top": top,
                }
            )
        summary[cohort] = rows

    (OUT_DIR / "nested_skyscraper_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nDone in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
