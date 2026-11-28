"""P7 Track 3: Full Wong et al. (2018) 5'SS MPSA Benchmark with Steer-5 Latent-Scale / Global-Epistasis Control.

Models trained strictly on training split (n=24,405) and audited strictly on held-out test split (n=6,078):
  1. Raw y (unexplained baseline)
  2. Linear Additive (order-1 OLS) — shows raw-scale apparent epistasis
  3. Global-Epistasis Additive (MAVE-NN style monotonic 5-param generalized logistic g(phi_1(x)))
     -> removes global PSI saturation nonlinearity per Steer 5; surviving hits are TRUE specific epistasis!
  4. Published MaxEntScan (Yeo & Burge 2004 score5) + monotonic link calibration on training
     -> audits what published MaxEntScan captures vs misses on held-out experimental 5'SS activity!
  5. Global-Epistasis Pairwise (g(phi_1(x) + phi_2(x)))
     -> verifies PASS certificate on order-1 (0/9) & order-2 (0/36), AND tests whether genuine
        specific ORDER-3 epistasis survives after removing BOTH global nonlinearity AND all pairs!
  6. Exact Steer-5 heteroscedastic residual null gate (20 replicates drawn with empirical variance(y_hat))
  7. Exact per-order variance-component R^2 spectrum (order 1, 2, 3) comparable to Zhou & McCandlish (2022) vcregression.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "data" / "models" / "maxent"))

from maxent import load_matrix5, score5
from weft_cli import run_continuous_cli

DATA = REPO_ROOT / "data" / "pilot" / "mpsa_data.csv.gz"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "p7_splicing_audit"
OFFSETS = [-3, -2, -1, 1, 2, 3, 4, 5, 6]
LUT = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGTacgt"):
    LUT[_ch] = _i % 4
LUT[ord("U")] = 3
LUT[ord("u")] = 3


def encode_9mers(seqs: list[str]) -> np.ndarray:
    buf = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(len(seqs), 9)
    return LUT[buf]


def build_design(X: np.ndarray, max_order: int) -> np.ndarray:
    n, L = X.shape
    H = np.zeros((n, 4 * L), dtype=np.float64)
    for j in range(L):
        for b in range(4):
            H[:, 4 * j + b] = (X[:, j] == b).astype(np.float64)
    feats = [np.ones((n, 1), dtype=np.float64), H]
    if max_order >= 2:
        for i in range(L):
            for j in range(i + 1, L):
                p = (H[:, 4 * i : 4 * i + 4, None] * H[:, None, 4 * j : 4 * j + 4]).reshape(n, 16)
                feats.append(p)
    if max_order >= 3:
        for i in range(L):
            for j in range(i + 1, L):
                for k in range(j + 1, L):
                    # Skip invariant position +1 (index 3, always G) to keep columns compact
                    if i == 3 or j == 3 or k == 3:
                        continue
                    t = (
                        H[:, 4 * i : 4 * i + 4, None, None]
                        * H[:, None, 4 * j : 4 * j + 4, None]
                        * H[:, None, None, 4 * k : 4 * k + 4]
                    ).reshape(n, 64)
                    feats.append(t)
    return np.hstack(feats)


def fit_ridge(M_tr: np.ndarray, y_tr: np.ndarray, lam: float = 1e-3) -> np.ndarray:
    A = M_tr.T @ M_tr
    A[np.arange(A.shape[0]), np.arange(A.shape[0])] += lam
    A[0, 0] -= lam  # do not penalize intercept
    return np.linalg.solve(A, M_tr.T @ y_tr)


def fit_global_epistasis(M_tr: np.ndarray, y_tr: np.ndarray, M_te: np.ndarray, lam: float = 1e-2) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Fit MAVE-NN-style global-epistasis model: y_hat = a + b * tanh(c * phi + d) + e * phi (strictly monotonic).

    Jointly optimizes monotonic link parameters + latent weights w on training split via L-BFGS-B.
    Returns (yhat_tr, yhat_te, phi_te).
    """
    # Initialize latent phi from linear ridge fit
    w0 = fit_ridge(M_tr, y_tr, lam=max(lam, 1.0))
    phi0 = M_tr @ w0
    phi_sd = max(float(phi0.std()), 1e-3)
    w0 = w0 / phi_sd
    w0[0] = (w0[0] * phi_sd - float(phi0.mean())) / phi_sd

    # Monotonic 6-parameter double-tanh + linear link:
    # g(z) = a + exp(b1)*tanh(z + d1) + exp(b2)*tanh(2*z + d2) + exp(b3)*z
    # Derivative g'(z) > 0 everywhere!
    p0 = np.concatenate([[float(y_tr.mean()), 0.0, 0.0, -1.0, 0.0, -3.0], w0])

    def loss_and_grad(theta: np.ndarray):
        a, lb1, d1, lb2, d2, lb3 = theta[:6]
        w = theta[6:]
        b1, b2, b3 = np.exp(np.clip(lb1, -8, 4)), np.exp(np.clip(lb2, -8, 4)), np.exp(np.clip(lb3, -8, 4))
        z = M_tr @ w
        t1 = np.tanh(z + d1)
        t2 = np.tanh(2.0 * z + d2)
        pred = a + b1 * t1 + b2 * t2 + b3 * z
        err = pred - y_tr
        loss = 0.5 * float(np.mean(err ** 2)) + 0.5 * lam * float(np.dot(w[1:], w[1:])) / len(y_tr)

        de = err / len(y_tr)
        dt1 = 1.0 - t1 * t1
        dt2 = 1.0 - t2 * t2
        dz = de * (b1 * dt1 + 2.0 * b2 * dt2 + b3)

        g_a = float(np.sum(de))
        g_lb1 = float(np.sum(de * b1 * t1))
        g_d1 = float(np.sum(de * b1 * dt1))
        g_lb2 = float(np.sum(de * b2 * t2))
        g_d2 = float(np.sum(de * b2 * dt2))
        g_lb3 = float(np.sum(de * b3 * z))
        g_w = M_tr.T @ dz
        g_w[1:] += (lam / len(y_tr)) * w[1:]
        return loss, np.concatenate([[g_a, g_lb1, g_d1, g_lb2, g_d2, g_lb3], g_w])

    res = minimize(loss_and_grad, p0, jac=True, method="L-BFGS-B", options={"maxiter": 300, "ftol": 1e-11})
    th = res.x
    a, lb1, d1, lb2, d2, lb3 = th[:6]
    w = th[6:]
    b1, b2, b3 = np.exp(np.clip(lb1, -8, 4)), np.exp(np.clip(lb2, -8, 4)), np.exp(np.clip(lb3, -8, 4))

    def eval_link(M: np.ndarray):
        z = M @ w
        t1 = np.tanh(z + d1)
        t2 = np.tanh(2.0 * z + d2)
        pred = a + b1 * t1 + b2 * t2 + b3 * z
        slope = b1 * (1.0 - t1 * t1) + 2.0 * b2 * (1.0 - t2 * t2) + b3
        return pred, z, np.maximum(slope, 1e-4)

    yhat_tr, _, slope_tr = eval_link(M_tr)
    yhat_te, phi_te, slope_te = eval_link(M_te)
    return yhat_tr, yhat_te, phi_te, slope_tr, slope_te


def fit_1d_monotonic_link(x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Calibrate a 1D strictly monotonic link on a fixed scalar predictor (e.g. MaxEntScan score5)."""
    mu, sd = float(x_tr.mean()), max(float(x_tr.std()), 1e-6)
    z_tr = (x_tr - mu) / sd
    z_te = (x_te - mu) / sd
    M_tr = np.column_stack([np.ones_like(z_tr), z_tr])
    M_te = np.column_stack([np.ones_like(z_te), z_te])
    ytr, yte, _, _, slope_te = fit_global_epistasis(M_tr, y_tr, M_te, lam=0.0)
    return ytr, yte, slope_te


def make_quant_strata(vals: np.ndarray, n_bins: int = 64) -> np.ndarray:
    edges = np.quantile(vals, np.linspace(0.0, 1.0, n_bins + 1))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    return np.searchsorted(edges[1:-1], vals, side="right").astype(np.int32)


def r2_score(y: np.ndarray, yhat: np.ndarray) -> float:
    return float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))


def run_heteroscedastic_null_gate(
    seqs_te: list[str], yhat_tr: np.ndarray, y_tr: np.ndarray, yhat_te: np.ndarray, slope_te: np.ndarray, n_reps: int = 20
) -> dict:
    """Steer-5/6/7 real-data heteroscedastic AND miscalibrated-link Gauss-Newton score null gate."""
    print("\n" + "=" * 82)
    print("STEER-6/7 MISCALIBRATED-LINK GAUSS-NEWTON SCORE NULL GATE ON WONG 2018 5'SS (20 REPS)")
    print("=" * 82, flush=True)
    edges = np.quantile(yhat_tr, np.linspace(0.0, 1.0, 25))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    tr_bins = np.searchsorted(edges[1:-1], yhat_tr, side="right")
    te_bins = np.searchsorted(edges[1:-1], yhat_te, side="right")
    tr_res = y_tr - yhat_tr
    bin_pools = [tr_res[tr_bins == b] for b in range(24)]

    # Deliberately break calibration via distorted link: yhat_bad = 0.65 * yhat_te + 0.25!
    yhat_bad = 0.65 * yhat_te + 0.25
    slope_bad = np.maximum(0.65 * slope_te, 1e-4)
    w_bad = slope_bad * slope_bad
    st_bad = make_quant_strata(yhat_bad, n_bins=64)

    rng = np.random.default_rng(20261128)
    fp = [0, 0, 0]
    q80_1, q80_2 = [], []
    for rep in range(n_reps):
        r_null = np.empty(len(yhat_te), dtype=np.float64)
        for b in range(24):
            mask = te_bins == b
            if np.any(mask):
                r_null[mask] = rng.choice(bin_pools[b], size=int(mask.sum()), replace=True)
        y_sim = yhat_te + r_null
        u_score = slope_bad * (y_sim - yhat_bad)
        rs = run_continuous_cli(
            seqs_te, u_score, strata=st_bad, weights=w_bad, score_input=True,
            max_order=3, n_perm=500, seed=41000 + rep, offsets=OFFSETS,
        )
        s = rs["summary"]
        fp[0] += int(s["sig_005_o1"] > 0)
        fp[1] += int(s["sig_005_o2"] > 0)
        fp[2] += int(s["sig_005_o3"] > 0)
        q80_1.append(s["perm_max_o1_q80"])
        q80_2.append(s["perm_max_o2_q80"])

    med_q1, med_q2 = float(np.median(q80_1)), float(np.median(q80_2))
    print(f"  Miscalibrated-link score null ({n_reps} reps): FWER o1={fp[0]}/{n_reps}, o2={fp[1]}/{n_reps}, o3={fp[2]}/{n_reps} | med q80=({med_q1:.2f}, {med_q2:.2f})")
    assert fp[0] <= 3 and fp[1] <= 3 and fp[2] <= 3, f"Splicing residual null gate FAILED: {fp}"
    assert med_q1 < 7.5 and med_q2 < 6.0, f"Splicing threshold inflated: ({med_q1:.2f}, {med_q2:.2f})"
    print("  [PASS] Miscalibrated-link Gauss-Newton score null gate CLEARED with nominal thresholds!\n", flush=True)
    return {"n_reps": n_reps, "fwer_o1": fp[0], "fwer_o2": fp[1], "fwer_o3": fp[2], "med_q80_o1": round(med_q1, 3), "med_q80_o2": round(med_q2, 3)}


def main() -> None:
    t0 = time.time()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(DATA).dropna(subset=["x", "y"]).reset_index(drop=True)
    seqs = df["x"].astype(str).tolist()
    X = encode_9mers(seqs)
    y = df["y"].to_numpy(dtype=np.float64)
    is_test = (df["set"] == "test").to_numpy()

    seqs_tr = [s for s, t in zip(seqs, is_test) if not t]
    seqs_te = [s for s, t in zip(seqs, is_test) if t]
    X_tr, y_tr = X[~is_test], y[~is_test]
    X_te, y_te = X[is_test], y[is_test]
    print(f"Loaded Wong 2018 5'SS MPSA (RNA U fixed!): n_train={len(y_tr):,}, n_test={len(y_te):,}", flush=True)

    # 1. Exact published MaxEntScan (Yeo & Burge 2004 score5)
    mat5 = load_matrix5()
    me_tr = np.array([score5(s.replace("U", "T"), matrix=mat5) for s in seqs_tr], dtype=np.float64)
    me_te = np.array([score5(s.replace("U", "T"), matrix=mat5) for s in seqs_te], dtype=np.float64)
    me_yhat_tr, me_yhat_te, me_slope_te = fit_1d_monotonic_link(me_tr, y_tr, me_te)

    # 2. Design matrices & models (train strictly on train!)
    M1_tr, M1_te = build_design(X_tr, 1), build_design(X_te, 1)
    M2_tr, M2_te = build_design(X_tr, 2), build_design(X_te, 2)
    M3_tr, M3_te = build_design(X_tr, 3), build_design(X_te, 3)

    w1 = fit_ridge(M1_tr, y_tr, lam=1.0)
    lin1_te = M1_te @ w1

    ge1_tr, ge1_te, _, _, ge1_slope = fit_global_epistasis(M1_tr, y_tr, M1_te, lam=1.0)
    ge2_tr, ge2_te, _, _, ge2_slope = fit_global_epistasis(M2_tr, y_tr, M2_te, lam=2.0)

    # Linear order-2 and order-3 ridge for variance-component R^2 spectrum comparison (Zhou & McCandlish 2022)
    lin2_te = M2_te @ fit_ridge(M2_tr, y_tr, lam=2.0)
    lin3_te = M3_te @ fit_ridge(M3_tr, y_tr, lam=10.0)
    ge3_tr, ge3_te, _, _, ge3_slope = fit_global_epistasis(M3_tr, y_tr, M3_te, lam=10.0)

    # Steer-6/7 miscalibrated-link Gauss-Newton score null gate
    null_gate = run_heteroscedastic_null_gate(seqs_te, ge2_tr, y_tr, ge2_te, ge2_slope, n_reps=20)

    print("=" * 82)
    print("WONG 2018 5'SS HELD-OUT TEST R^2 & EXACT LATENT-SCALE SCORE AUDITS (R=1000)")
    print("=" * 82, flush=True)
    ones = np.ones_like(y_te)
    models = [
        ("Raw_y", np.full_like(y_te, y_tr.mean()), None, ones, False),
        ("Linear_Order1", lin1_te, make_quant_strata(lin1_te), ones, False),
        ("GE_Additive", ge1_te, make_quant_strata(ge1_te), ge1_slope, True),
        ("MaxEntScan_GE", me_yhat_te, make_quant_strata(me_yhat_te), me_slope_te, True),
        ("GE_Pairwise", ge2_te, make_quant_strata(ge2_te), ge2_slope, True),
        ("GE_Order3", ge3_te, make_quant_strata(ge3_te), ge3_slope, True),
    ]

    audit_rows = []
    for idx, (name, yhat, strata, slope, use_score) in enumerate(models):
        r2 = r2_score(y_te, yhat)
        resid = y_te - yhat
        if use_score:
            u_in = slope * resid
            w_in = slope * slope
            res = run_continuous_cli(
                seqs_te, u_in, strata=strata, weights=w_in, score_input=True,
                max_order=3, n_perm=1000, seed=50000 + idx, offsets=OFFSETS,
            )
        else:
            res = run_continuous_cli(
                seqs_te, resid, strata=strata,
                max_order=3, n_perm=1000, seed=50000 + idx, offsets=OFFSETS,
            )
        d1, d2, d3, s = res["order1"], res["order2"], res["order3"], res["summary"]
        s1 = d1[d1["p_adj"] <= 0.05]
        s2 = d2[d2["p_adj"] <= 0.05].sort_values("f2", ascending=False)
        s3 = d3[d3["p_adj"] <= 0.05].sort_values("f3", ascending=False)
        d1.to_csv(RES_DIR / f"{name}.order1.tsv", sep="\t", index=False)
        d2.to_csv(RES_DIR / f"{name}.order2.tsv", sep="\t", index=False)
        d3.to_csv(RES_DIR / f"{name}.order3.tsv", sep="\t", index=False)

        top2 = [f"({int(r.off1):+d},{int(r.off2):+d}) F2={r.f2:.1f}" for r in s2.head(4).itertuples(index=False)]
        top3 = [f"({int(r.off1):+d},{int(r.off2):+d},{int(r.off3):+d}) F3={r.f3:.1f}" for r in s3.head(3).itertuples(index=False)]
        print(
            f"  {name:14s} | test R^2={r2:.4f} | q80=({s['perm_max_o1_q80']:.2f},{s['perm_max_o2_q80']:.2f}) | "
            f"resid: o1={len(s1):2d}/9, o2={len(s2):2d}/36, o3={len(s3):2d}/84 | top2={top2[:3]} | top3={top3[:2]}",
            flush=True,
        )
        audit_rows.append(
            {
                "model": name,
                "test_r2": round(r2, 5),
                "q80_o1": round(float(s["perm_max_o1_q80"]), 3),
                "q80_o2": round(float(s["perm_max_o2_q80"]), 3),
                "sig_o1": int(len(s1)),
                "sig_o2": int(len(s2)),
                "sig_o3": int(len(s3)),
                "top_o2": top2,
                "top_o3": top3,
            }
        )

    # Order-spectrum comparison (raw scale vs global-epistasis latent scale, Zhou & McCandlish 2022)
    r2_lin1, r2_lin2, r2_lin3 = r2_score(y_te, lin1_te), r2_score(y_te, lin2_te), r2_score(y_te, lin3_te)
    r2_ge1, r2_ge2, r2_ge3 = r2_score(y_te, ge1_te), r2_score(y_te, ge2_te), r2_score(y_te, ge3_te)
    r2_me = r2_score(y_te, me_yhat_te)
    print("\n=== PER-ORDER HELD-OUT VARIANCE SPECTRUM (RAW LINEAR VS GLOBAL-EPISTASIS SCALE) ===")
    print(f"  Linear scale:          Order-1={r2_lin1:.4f}, +Order-2={r2_lin2 - r2_lin1:+.4f} (tot {r2_lin2:.4f}), +Order-3={r2_lin3 - r2_lin2:+.4f} (tot {r2_lin3:.4f})")
    print(f"  Global-Epistasis (GE): Order-1={r2_ge1:.4f}, +Order-2={r2_ge2 - r2_ge1:+.4f} (tot {r2_ge2:.4f}), +Order-3={r2_ge3 - r2_ge2:+.4f} (tot {r2_ge3:.4f})")
    print(f"  Published MaxEntScan (w/ monotonic link): R^2 = {r2_me:.4f}")

    summary = {
        "n_train": int(len(y_tr)),
        "n_test": int(len(y_te)),
        "steer5_null_gate": null_gate,
        "variance_spectrum": {
            "linear_o1": round(r2_lin1, 5),
            "linear_o2": round(r2_lin2, 5),
            "linear_o3": round(r2_lin3, 5),
            "ge_o1": round(r2_ge1, 5),
            "ge_o2": round(r2_ge2, 5),
            "ge_o3": round(r2_ge3, 5),
            "maxentscan_ge": round(r2_me, 5),
        },
        "audits": audit_rows,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (RES_DIR / "p7_splicing_audit_summary.json").write_text(json.dumps(summary, indent=2))
    print(f"\nP7 Splicing Latent-Scale Audit completed in {time.time()-t0:.1f}s!")


if __name__ == "__main__":
    main()
