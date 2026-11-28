"""Compute strictly nested contiguous k-mer residual floors (3->5->7->9->11-mer)
plus the WEFT Sparse Order-1+2 model (all fitted strictly on 50% discovery donors,
audited on 50% locked held-out validation donors) for the 6-floor 3D skyscraper.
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
    fit_order1_logistic,
    load_cohort,
    make_p_strata,
)
from weft_cli import run_continuous_cli

P5_DISC_DIR = REPO_ROOT / "benchmarks" / "results" / "p5_pcawg" / "discovery"
OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "p6_skyscraper_layers"


def run_miscalibrated_score_null_gate(n_reps: int = 20) -> dict:
    """Steer-6/7 null gate: simulate y ~ Bernoulli(p_true), then deliberately distort
    the model's calibration via a broken monotonic link p_bad = sigmoid(0.55*logit(p_true) + 0.45).
    Require BOTH nominal FWER AND flat, uninflated perm_max q80 thresholds!
    """
    print("\n=== STEER-6/7 MISCALIBRATED-LINK SCORE-TEST NULL GATE (20 SBS2 + 20 SBS17b REPS) ===", flush=True)
    rng = np.random.default_rng(20261205)
    out = {}
    for ci, cohort in enumerate(("SBS2", "SBS17b")):
        _, X_tr, y_tr, tri_tr = load_cohort("discovery", cohort)
        seqs_va, X_va, _, tri_va = load_cohort("validation", cohort)
        p_true = fit_order1_logistic(X_tr, y_tr, tri_tr, X_va, tri_va)
        # Deliberately break calibration (slope 0.55, intercept +0.45) — huge non-zero stratum residual means!
        p_bad = np.clip(expit(0.55 * logit(np.clip(p_true, 1e-4, 1 - 1e-4)) + 0.45), 1e-4, 1 - 1e-4)
        w_bad = p_bad * (1.0 - p_bad)
        st_bad = make_p_strata(p_bad, n_bins=64)

        fp1 = fp2 = 0
        q80_1, q80_2 = [], []
        for rep in range(n_reps):
            y_sim = (rng.random(len(p_true)) < p_true).astype(np.float64)
            u_score = y_sim - p_bad
            res = run_continuous_cli(
                seqs_va, u_score, strata=st_bad, weights=w_bad, score_input=True,
                max_order=2, n_perm=500, seed=91000 + ci * 100 + rep,
                offsets=OFFSETS, exclude_offsets=[-1, 1],
            )
            s = res["summary"]
            fp1 += int(s["sig_005_o1"] > 0)
            fp2 += int(s["sig_005_o2"] > 0)
            q80_1.append(s["perm_max_o1_q80"])
            q80_2.append(s["perm_max_o2_q80"])
        out[cohort] = {
            "n_reps": n_reps, "fwer_o1": fp1, "fwer_o2": fp2,
            "med_q80_o1": round(float(np.median(q80_1)), 3),
            "med_q80_o2": round(float(np.median(q80_2)), 3),
        }
        print(
            f"  [MISCAL-NULL] {cohort:6s}: FWER o1={fp1}/{n_reps}, o2={fp2}/{n_reps} | "
            f"median q80=({out[cohort]['med_q80_o1']:.2f}, {out[cohort]['med_q80_o2']:.2f})",
            flush=True,
        )
        assert fp1 <= 3 and fp2 <= 3, f"Miscalibrated score null gate FAILED on {cohort}: {out[cohort]}"
        assert out[cohort]["med_q80_o1"] < 8.0 and out[cohort]["med_q80_o2"] < 5.0, (
            f"Miscalibrated threshold inflated on {cohort}: {out[cohort]}"
        )
    print("  [PASS] Miscalibrated-link score-test null gate CLEARED with nominal thresholds!\n", flush=True)
    return out


def fit_weft_sparse_order12(
    X_tr: np.ndarray,
    y_tr: np.ndarray,
    tri_tr: np.ndarray,
    X_va: np.ndarray,
    tri_va: np.ndarray,
    disc_pairs: list[tuple[int, int]],
    lam: float = 5.0,
) -> tuple[np.ndarray, int]:
    """Fit L2-regularized sparse logistic model on discovery:
    trinuc intercepts (16) + order-1 flanks (28*3) + 9 interaction terms per discovery-selected pair.
    """
    active_pos = [p for p in range(2 * W) if p not in (W - 1, W)]
    idx_map = {o: i for i, o in enumerate(OFFSETS)}
    pair_idx = [(idx_map[o1], idx_map[o2]) for o1, o2 in disc_pairs]
    n_feat = 16 + 3 * len(active_pos) + 9 * len(pair_idx)

    def make_mat(X: np.ndarray, tri: np.ndarray) -> np.ndarray:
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

    M_tr = make_mat(X_tr, tri_tr)
    M_va = make_mat(X_va, tri_va)

    def obj_grad(w: np.ndarray):
        z = M_tr @ w
        p = expit(z)
        loss = float(np.sum(np.logaddexp(0.0, z) - y_tr * z)) + 0.5 * lam * float(np.dot(w[16:], w[16:]))
        grad = M_tr.T @ (p - y_tr)
        grad[16:] += lam * w[16:]
        return loss, grad

    res = minimize(obj_grad, np.zeros(n_feat), jac=True, method="L-BFGS-B", options={"maxiter": 250})
    p_va = np.clip(expit(M_va @ res.x), 1e-4, 1.0 - 1e-4)
    return p_va, n_feat


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    miscal_gate = run_miscalibrated_score_null_gate(n_reps=20)
    cohorts = ["SBS2", "SBS7a", "SBS17b"]
    summary: dict = {"miscalibrated_null_gate": miscal_gate}

    for c_idx, cohort in enumerate(cohorts):
        print(f"\n=== {cohort}: 6 Strictly Nested Floors (Exact Stratified Logit-Scale Score Test) ===", flush=True)
        _, X_tr, y_tr, tri_tr = load_cohort("discovery", cohort)
        seqs_va, X_va, y_va, tri_va = load_cohort("validation", cohort)

        # Load discovery-only significant order-2 pairs (zero validation leakage!)
        d2_disc = pd.read_csv(P5_DISC_DIR / f"{cohort}.order2.tsv", sep="\t")
        d2_sig = d2_disc[(d2_disc["excluded"] == 0) & (d2_disc["p_adj"] <= 0.05)]
        disc_pairs = [(int(r.off1), int(r.off2)) for r in d2_sig.itertuples(index=False)]

        p_3mer = np.full(len(y_va), float(y_tr.mean()), dtype=np.float64)
        p_5mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_va, max_half_span=2, prior_strength=10.0)
        p_7mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_va, max_half_span=3, prior_strength=15.0)
        p_9mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_va, max_half_span=4, prior_strength=20.0)
        p_11mer = fit_hierarchical_kmer_tree(X_tr, y_tr, X_va, max_half_span=5, prior_strength=25.0)
        p_weft, n_weft_params = fit_weft_sparse_order12(X_tr, y_tr, tri_tr, X_va, tri_va, disc_pairs, lam=8.0)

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
            brier, ll = brier_and_logloss(y_va, p_hat)
            u_score = y_va - p_hat
            w_fisher = np.clip(p_hat * (1.0 - p_hat), 1e-6, 0.25)
            strata_va = tri_va if fkey == "3mer" else make_p_strata(p_hat, n_bins=64)
            res = run_continuous_cli(
                seqs_va, u_score, strata=strata_va, weights=w_fisher, score_input=True,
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
                f"  {flabel:22s} | states={n_states:7,d} | val_LL={ll:.5f} | q80=({s['perm_max_o1_q80']:.2f},{s['perm_max_o2_q80']:.2f}) | "
                f"resid: o1={s1:2d}, o2={s2:3d} (minP={s2_minp:3d}) | {top}",
                flush=True,
            )
            rows.append(
                {
                    "key": fkey, "label": flabel, "n_states": n_states,
                    "val_ll": round(ll, 6), "val_brier": round(brier, 6),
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
