"""P7 Pilot: Wong, Kinney & Krainer (2018) 5' splice site MPSA (BRCA2).
Demonstrates:
  1. Continuous weighted ANOVA order-1 & order-2 interaction contact map across all 9 nt of 5'SS
  2. Residual Audit of an additive (PWM / order-1) model: r = y - y_hat_additive
  3. Replicate-consistency check on held-out / replicate data
"""
import time
import numpy as np
import pandas as pd
from weft_pilot import encode_seqs, one_hot_flat, pair_indices, run_continuous_weft

DATA = "/home/oliver/code/WEFT/data/pilot/mpsa_data.csv.gz"


def main():
    df = pd.read_csv(DATA)
    print(f"Loaded MPSA dataset: {len(df):,} rows, columns={list(df.columns)}")
    # Filter clean 9-mers with valid y
    df = df.dropna(subset=["x", "y"]).copy()
    seqs = df["x"].astype(str).tolist()
    X = encode_seqs(seqs)
    y = df["y"].to_numpy(dtype=np.float64)
    # 5'SS positions: -3, -2, -1, +1(G), +2(U/C), +3, +4, +5, +6
    pos_labels = ["-3", "-2", "-1", "+1", "+2", "+3", "+4", "+5", "+6"]
    L = X.shape[1]
    ii, jj = pair_indices(L)

    # Fit an order-1 additive linear model on training split, audit residuals on TEST split!
    is_test = (df["set"] == "test").to_numpy() if "set" in df.columns else (np.arange(len(df)) % 5 == 0)
    H = one_hot_flat(X).astype(np.float64)
    X_tr, y_tr = H[~is_test], y[~is_test]
    X_te, y_te = H[is_test], y[is_test]
    # Ridge/OLS additive model with intercept
    A_tr = np.hstack([np.ones((len(X_tr), 1)), X_tr])
    A_te = np.hstack([np.ones((len(X_te), 1)), X_te])
    beta, *_ = np.linalg.lstsq(A_tr, y_tr, rcond=None)
    yhat_te = A_te @ beta
    resid_te = y_te - yhat_te
    r2_add_te = 1.0 - np.var(resid_te) / np.var(y_te)
    print(f"Additive order-1 model held-out R^2 (n_test={is_test.sum():,}): {r2_add_te:.4f}")

    # 1. WEFT continuous scan on RAW y (test split)
    t0 = time.time()
    res_raw = run_continuous_weft(X[is_test], y_te, n_perm=1000, seed=701)
    print(f"\n=== RAW 5'SS PSI on held-out test set ({time.time()-t0:.2f}s, R=1000) ===")
    print("Order-1 R^2 by position:")
    for k in range(L):
        print(f"  pos {pos_labels[k]:>2s}: R^2={res_raw['r2_1'][k]:.4f}  F={res_raw['f1'][k]:7.1f}  p_adj={res_raw['p_adj_1'][k]:.2e}")
    sig_raw = sorted(
        [(float(res_raw["dr2_2"][p]), float(res_raw["f2"][p]), float(res_raw["p_adj_2"][p]), pos_labels[ii[p]], pos_labels[jj[p]])
         for p in range(len(ii)) if res_raw["p_adj_2"][p] <= 0.05],
        reverse=True,
    )
    print(f"Order-2 significant pairs (FWER <= 0.05): {len(sig_raw)} / {len(ii)}")
    for dr2, f2, pa, a, b in sig_raw[:12]:
        print(f"  ({a:>2s}, {b:>2s}): delta_R^2={dr2:.4f}  F={f2:6.1f}  p_adj={pa:.2e}")

    # 2. WEFT RESIDUAL AUDIT on r = y - y_hat_additive (held-out test split!)
    t1 = time.time()
    res_aud = run_continuous_weft(X[is_test], resid_te, n_perm=1000, seed=702)
    print(f"\n=== RESIDUAL AUDIT of Additive Model on held-out test set ({time.time()-t1:.2f}s, R=1000) ===")
    sig_aud1 = [(pos_labels[k], float(res_aud["r2_1"][k]), float(res_aud["p_adj_1"][k]))
                for k in range(L) if res_aud["p_adj_1"][k] <= 0.05]
    sig_aud2 = sorted(
        [(float(res_aud["dr2_2"][p]), float(res_aud["f2"][p]), float(res_aud["p_adj_2"][p]), pos_labels[ii[p]], pos_labels[jj[p]])
         for p in range(len(ii)) if res_aud["p_adj_2"][p] <= 0.05],
        reverse=True,
    )
    print(f"Residual Order-1 hits (expect 0 since additive model removed main effects): {sig_aud1}")
    print(f"Residual Order-2 hits (unexplained epistasis caught by audit): {len(sig_aud2)} / {len(ii)}")
    for dr2, f2, pa, a, b in sig_aud2[:12]:
        print(f"  ({a:>2s}, {b:>2s}): resid_delta_R^2={dr2:.4f}  F={f2:6.1f}  p_adj={pa:.2e}")

    # 3. Now fit a PAIRWISE model (all order-1 + order-2) on train and audit ITS held-out residuals!
    feats_tr = [np.ones((len(X_tr), 1)), X_tr]
    feats_te = [np.ones((len(X_te), 1)), X_te]
    for a, b in zip(ii, jj):
        # 16 pairwise indicators per pair
        pa_tr = (X_tr[:, 4 * a : 4 * a + 4, None] * X_tr[:, None, 4 * b : 4 * b + 4]).reshape(len(X_tr), 16)
        pa_te = (X_te[:, 4 * a : 4 * a + 4, None] * X_te[:, None, 4 * b : 4 * b + 4]).reshape(len(X_te), 16)
        feats_tr.append(pa_tr)
        feats_te.append(pa_te)
    M_tr = np.hstack(feats_tr)
    M_te = np.hstack(feats_te)
    beta2, *_ = np.linalg.lstsq(M_tr, y_tr, rcond=None)
    resid2_te = y_te - (M_te @ beta2)
    r2_pair_te = 1.0 - np.var(resid2_te) / np.var(y_te)
    res_aud2 = run_continuous_weft(X[is_test], resid2_te, n_perm=1000, seed=703)
    n_rem1 = int((res_aud2["p_adj_1"] <= 0.05).sum())
    n_rem2 = int((res_aud2["p_adj_2"] <= 0.05).sum())
    print(f"\n=== RESIDUAL AUDIT of Pairwise Model (held-out R^2={r2_pair_te:.4f}) ===")
    print(f"Remaining residual hits (expect 0/0 -> PASS certificate!): order-1={n_rem1}/{L}, order-2={n_rem2}/{len(ii)}")


if __name__ == "__main__":
    main()
