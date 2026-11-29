"""Workstream A4 (Round 3 Steer-12/15 Compliant): Structural Model-Class Comparators & Splicing Floor Diagnostic.

1. Structural `mutation_motif`-class (+-2 bp saturated 5-mer log-linear model) &
   `pmsignature`-class (30-bp independent-position additive logistic model) on external nonPCAWG WGS:
   - Uses strict 90:10 train:audit split (Steer 12: eliminates 50:50 fitting-noise doubling!).
   - Reports exact share of WEFT order-2 G^2 lying outside +-2 bp (the meaningful quantity vs
     the 429/434 = 98.8% geometric pair baseline) AND exact total_weight power metrics (Steer 11).
2. `vcregression`-class per-order R^2 spectrum & Wong et al. (2018) SMN1 Floor Diagnostic (Steer 15):
   - Reproduces the published per-order R^2 spectrum on SMN1 exon 7 (complete 32,768 5'SS table).
   - Explicitly quantifies the severe floor-clipping artifact in SMN1 (17% at <=0.01% PSI floor,
     61% < 1%) and IKBKAP (26% at floor, 99% < 1%), comparing floor-clipped SMN1 against the
     uncensored active regime (PSI >= 1.0%) to demonstrate directly why floor-clipped log-PSI
     inflates apparent order-3 residuals unless modeled with a censored/count likelihood!
"""
from __future__ import annotations

import gzip
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from p7_splicing_latent_audit import (
    OFFSETS as OFFSETS_9,
    build_design,
    encode_9mers,
    fit_global_epistasis,
    fit_ridge,
    make_quant_strata,
    r2_score,
)
from weft_cli import run_continuous_cli, run_discrete_cli

NONPCAWG_DIR = REPO_ROOT / "data" / "nonpcawg" / "cohorts" / "wgs"
WONG_LOCI_TXT = REPO_ROOT / "data" / "wong2018_loci" / "psi_9nt.txt"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "a4_comparators"

OFFSETS_30 = list(range(-15, 0)) + list(range(1, 16))
LUT = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGTacgt"):
    LUT[_ch] = _i % 4
LUT[ord("U")] = 3
LUT[ord("u")] = 3


def load_nonpcawg_cohort(sig: str, max_per_group: int = 120000) -> tuple[list[str], np.ndarray, list[str]]:
    path = NONPCAWG_DIR / f"{sig}.tsv.gz"
    seqs, grps, strata = [], [], []
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3 or len(p[0]) != 30:
                continue
            seqs.append(p[0])
            grps.append(int(p[1]))
            strata.append(p[2])
    grps_arr = np.array(grps, dtype=np.int8)
    rng = np.random.default_rng(20261129)
    fg_idx = np.flatnonzero(grps_arr == 1)
    bg_idx = np.flatnonzero(grps_arr == 0)
    if len(fg_idx) > max_per_group:
        fg_idx = np.sort(rng.choice(fg_idx, size=max_per_group, replace=False))
    if len(bg_idx) > max_per_group:
        bg_idx = np.sort(rng.choice(bg_idx, size=max_per_group, replace=False))
    keep = np.sort(np.concatenate([fg_idx, bg_idx]))
    return [seqs[i] for i in keep], grps_arr[keep], [strata[i] for i in keep]


def fit_logistic_l2(X_tr: np.ndarray, y_tr: np.ndarray, X_te: np.ndarray, lam: float = 1.0) -> np.ndarray:
    n, d = X_tr.shape
    w0 = np.zeros(d, dtype=np.float64)
    w0[0] = np.log(max(y_tr.mean(), 1e-4) / max(1.0 - y_tr.mean(), 1e-4))

    def loss_grad(w: np.ndarray):
        eta = np.clip(X_tr @ w, -25.0, 25.0)
        p = expit(eta)
        loss = float(np.mean(np.logaddexp(0.0, eta) - y_tr * eta)) + 0.5 * (lam / n) * float(np.dot(w[1:], w[1:]))
        diff = (p - y_tr) / n
        g = X_tr.T @ diff
        g[1:] += (lam / n) * w[1:]
        return loss, g

    res = minimize(loss_grad, w0, jac=True, method="L-BFGS-B", options={"maxiter": 200, "ftol": 1e-11})
    return np.clip(expit(np.clip(X_te @ res.x, -25.0, 25.0)), 1e-4, 1.0 - 1e-4)


def bernoulli_ll(y: np.ndarray, p: np.ndarray) -> float:
    p = np.clip(p, 1e-6, 1.0 - 1e-6)
    return float(-np.mean(y * np.log(p) + (1.0 - y) * np.log(1.0 - p)))


def run_structural_model_class_controls() -> dict:
    print("=" * 88)
    print("A4 PART 1 & 2: STRUCTURAL +-2bp (mutation_motif-class) & INDEP-30 (pmsignature-class) [90:10 SPLIT]")
    print("=" * 88, flush=True)
    results = {}
    for sig in ["SBS2", "SBS7a", "SBS17b", "SBS4"]:
        seqs, y, strata = load_nonpcawg_cohort(sig, max_per_group=120000)
        n = len(y)
        rs_full = run_discrete_cli(
            seqs, y, strata=strata, max_order=2, n_perm=500, seed=81000,
            offsets=OFFSETS_30, matched_offsets=[-1, 1],
        )
        o2 = rs_full["order2"]
        o2_sig = o2[(o2["excluded"] == 0) & (o2["p_adj_minp"] <= 0.05)]
        out_5mer = o2_sig[(o2_sig["off1"].abs() > 2) | (o2_sig["off2"].abs() > 2)]
        tot_g2 = float(o2_sig["g2"].sum()) if len(o2_sig) else 0.0
        out_g2 = float(out_5mer["g2"].sum()) if len(out_5mer) else 0.0
        pct_g2_outside = 100.0 * out_g2 / max(tot_g2, 1e-9)

        # Strict 90:10 train:audit split (Steer 12: fitting-noise factor 1.11x instead of 2.0x!)
        rng = np.random.default_rng(82000)
        perm = rng.permutation(n)
        n_tr = int(0.90 * n)
        tr_i, te_i = perm[:n_tr], perm[n_tr:]
        seqs_tr = [seqs[i] for i in tr_i]
        seqs_te = [seqs[i] for i in te_i]
        y_tr = y[tr_i].astype(np.float64)
        y_te = y[te_i].astype(np.float64)

        # (a) Exact saturated +-2bp 5-mer log-linear model (`mutation_motif` model class)
        k5_tr = [s[13:17] for s in seqs_tr]
        k5_te = [s[13:17] for s in seqs_te]
        fg_c, tot_c = {}, {}
        for k, yi in zip(k5_tr, y_tr):
            tot_c[k] = tot_c.get(k, 0) + 1
            if yi > 0.5:
                fg_c[k] = fg_c.get(k, 0) + 1
        p0 = float(y_tr.mean())
        p_mm_te = np.clip(
            np.array([(fg_c.get(k, 0) + 1.0 * p0) / (tot_c.get(k, 0) + 1.0) for k in k5_te], dtype=np.float64),
            1e-4, 1.0 - 1e-4,
        )
        st_mm = make_quant_strata(p_mm_te, n_bins=64)
        rs_mm_home = run_continuous_cli(
            k5_te, y_te - p_mm_te, strata=st_mm, weights=p_mm_te * (1.0 - p_mm_te), score_input=True,
            max_order=2, n_perm=500, seed=82100, offsets=[-2, -1, 1, 2], matched_offsets=[-1, 1],
        )
        rs_mm_full = run_continuous_cli(
            seqs_te, y_te - p_mm_te, strata=st_mm, weights=p_mm_te * (1.0 - p_mm_te), score_input=True,
            max_order=2, n_perm=500, seed=82200, offsets=OFFSETS_30, matched_offsets=[-1, 1],
        )

        # (b) Exact 30-bp independent-position additive model (`pmsignature` model class)
        buf_tr = LUT[np.frombuffer("".join(seqs_tr).encode("ascii"), dtype=np.uint8).reshape(len(seqs_tr), 30)]
        buf_te = LUT[np.frombuffer("".join(seqs_te).encode("ascii"), dtype=np.uint8).reshape(len(seqs_te), 30)]
        H_tr = np.zeros((len(seqs_tr), 1 + 30 * 3), dtype=np.float64)
        H_te = np.zeros((len(seqs_te), 1 + 30 * 3), dtype=np.float64)
        H_tr[:, 0] = 1.0
        H_te[:, 0] = 1.0
        for j in range(30):
            for b in range(3):
                H_tr[:, 1 + 3 * j + b] = (buf_tr[:, j] == b).astype(np.float64)
                H_te[:, 1 + 3 * j + b] = (buf_te[:, j] == b).astype(np.float64)
        p_pm_te = fit_logistic_l2(H_tr, y_tr, H_te, lam=1.0)
        st_pm = make_quant_strata(p_pm_te, n_bins=64)
        rs_pm_full = run_continuous_cli(
            seqs_te, y_te - p_pm_te, strata=st_pm, weights=p_pm_te * (1.0 - p_pm_te), score_input=True,
            max_order=2, n_perm=500, seed=82300, offsets=OFFSETS_30, matched_offsets=[-1, 1],
        )

        ll_null = bernoulli_ll(y_te, np.full_like(y_te, p0))
        ll_mm = bernoulli_ll(y_te, p_mm_te)
        ll_pm = bernoulli_ll(y_te, p_pm_te)
        smh, smf, spf = rs_mm_home["summary"], rs_mm_full["summary"], rs_pm_full["summary"]

        entry = {
            "n_total": int(n),
            "n_train_90": int(len(tr_i)),
            "n_audit_10": int(len(te_i)),
            "weft_full_sig_o2": int(len(o2_sig)),
            "pct_g2_outside_5mer": round(pct_g2_outside, 1),
            "test_ll_null": round(ll_null, 5),
            "test_ll_5mer_class": round(ll_mm, 5),
            "test_ll_indep30_class": round(ll_pm, 5),
            "5mer_total_weight": round(float(smf["total_weight"]), 1),
            "5mer_home_pm2bp_o1": int(smh["sig_005_o1"]),
            "5mer_home_pm2bp_o2": int(smh["sig_005_o2"]),
            "5mer_full30_o1": int(smf["sig_005_o1"]),
            "5mer_full30_o2": int(smf["sig_005_o2"]),
            "indep30_total_weight": round(float(spf["total_weight"]), 1),
            "indep30_home_o1": int(spf["sig_005_o1"]),
            "indep30_missed_o2": int(spf["sig_005_o2"]),
        }
        results[sig] = entry
        print(
            f"  {sig:7s} (n_tr={len(tr_i):6,d}, n_te={len(te_i):5,d}): share of o2 G^2 outside +-2bp = {pct_g2_outside:5.1f}%\n"
            f"    5-mer class (W={smf['total_weight']:6.1f}): LL={ll_mm:.5f} | home +-2bp=(o1:{smh['sig_005_o1']}/2, o2:{smh['sig_005_o2']}/5) | full +-15bp=(o1:{smf['sig_005_o1']}/28, o2:{smf['sig_005_o2']}/434)\n"
            f"    Indep-30    (W={spf['total_weight']:6.1f}): LL={ll_pm:.5f} | home o1={spf['sig_005_o1']}/28 | missed o2={spf['sig_005_o2']}/434",
            flush=True,
        )
    return results


def run_smn1_floor_diagnostic() -> dict:
    print("\n" + "=" * 88)
    print("A4 PART 3: SMN1 ORDER SPECTRUM & FLOOR-CLIPPING DIAGNOSTIC (STEER 15)")
    print("=" * 88, flush=True)
    df = pd.read_csv(WONG_LOCI_TXT, sep="\t").dropna(subset=["ss", "smn1_9nt", "ikbkap_9nt", "brca2_9nt"]).reset_index(drop=True)
    smn = df["smn1_9nt"].to_numpy(dtype=np.float64)
    ikb = df["ikbkap_9nt"].to_numpy(dtype=np.float64)
    brc = df["brca2_9nt"].to_numpy(dtype=np.float64)
    print(f"  Floor-censoring fractions (n={len(df):,} shared 9-mers):")
    for nm, arr in [("BRCA2_ex17", brc), ("SMN1_ex7", smn), ("IKBKAP_ex20", ikb)]:
        print(f"    {nm:12s}: PSI<=0.01% = {100*np.mean(arr<=0.01):5.1f}% | PSI<1.0% = {100*np.mean(arr<1.0):5.1f}% | PSI>=1.0% = {100*np.mean(arr>=1.0):5.1f}%")

    # Audit SMN1 on BOTH full floor-clipped set AND uncensored active regime (PSI >= 1.0%, where log10(PSI) has no floor spike!)
    out = {}
    for tag, mask in [("SMN1_all_floor_clipped", np.ones(len(df), dtype=bool)), ("SMN1_active_PSI_ge_1pct", smn >= 1.0)]:
        sub = df[mask].reset_index(drop=True)
        seqs = [s.upper().replace("U", "T") for s in sub["ss"].astype(str)]
        X = encode_9mers(seqs)
        y = np.log10(np.clip(sub["smn1_9nt"].to_numpy(dtype=np.float64), 1e-2, 200.0))
        rng = np.random.default_rng(20261129)
        perm = rng.permutation(len(y))
        n_tr = int(0.85 * len(y))
        tr_i, te_i = np.sort(perm[:n_tr]), np.sort(perm[n_tr:])
        seqs_te = [seqs[i] for i in te_i]
        y_tr, y_te = y[tr_i], y[te_i]

        M1_tr, M1_te = build_design(X[tr_i], 1), build_design(X[te_i], 1)
        M2_tr, M2_te = build_design(X[tr_i], 2), build_design(X[te_i], 2)
        M3_tr, M3_te = build_design(X[tr_i], 3), build_design(X[te_i], 3)
        r2_1 = r2_score(y_te, M1_te @ fit_ridge(M1_tr, y_tr, lam=1.0))
        r2_2 = r2_score(y_te, M2_te @ fit_ridge(M2_tr, y_tr, lam=2.0))
        r2_3 = r2_score(y_te, M3_te @ fit_ridge(M3_tr, y_tr, lam=10.0))

        _, ge1_te, _, _, ge1_sl = fit_global_epistasis(M1_tr, y_tr, M1_te, lam=1.0)
        _, ge2_te, _, _, ge2_sl = fit_global_epistasis(M2_tr, y_tr, M2_te, lam=2.0)
        r2_ge1, r2_ge2 = r2_score(y_te, ge1_te), r2_score(y_te, ge2_te)

        audits = {}
        for mname, yhat, sl, sd in [("GE_Additive", ge1_te, ge1_sl, 86100), ("GE_Pairwise", ge2_te, ge2_sl, 86200)]:
            rs = run_continuous_cli(
                seqs_te, sl * (y_te - yhat), strata=make_quant_strata(yhat, min(64, max(16, len(y_te) // 60))),
                weights=sl * sl, score_input=True, max_order=3, n_perm=1000,
                seed=sd, offsets=OFFSETS_9, exclude_offsets=[1],
            )
            s = rs["summary"]
            o3 = rs["order3"]
            o3s = o3[(o3["excluded"] == 0) & (o3["p_adj"] <= 0.05)].sort_values("f3", ascending=False)
            audits[mname] = {
                "total_weight": round(float(s["total_weight"]), 1),
                "sig_o1": int(s["sig_005_o1"]), "sig_o2": int(s["sig_005_o2"]), "sig_o3": int(s["sig_005_o3"]),
                "q80": [round(s["perm_max_o1_q80"], 2), round(s["perm_max_o2_q80"], 2)],
                "top_o3": [f"({int(r.off1)},{int(r.off2)},{int(r.off3)})[{r.f3:.1f}]" for r in o3s.head(5).itertuples()],
            }
        out[tag] = {
            "n_total": int(len(y)), "n_test": int(len(te_i)),
            "linear_r2": [round(r2_1, 4), round(r2_2, 4), round(r2_3, 4)],
            "ge_r2": [round(r2_ge1, 4), round(r2_ge2, 4)],
            "audits": audits,
        }
        a1, a2 = audits["GE_Additive"], audits["GE_Pairwise"]
        print(
            f"  {tag:25s} (n_te={len(te_i):4d}): Lin R^2=({r2_1:.4f}/{r2_2:.4f}/{r2_3:.4f}) | GE=({r2_ge1:.4f}->{r2_ge2:.4f})\n"
            f"    GE_Additive: o1={a1['sig_o1']}/8, o2={a1['sig_o2']}/28, o3={a1['sig_o3']}/56 | q80={a1['q80']}\n"
            f"    GE_Pairwise: o1={a2['sig_o1']}/8, o2={a2['sig_o2']}/28, o3={a2['sig_o3']}/56 {a2['top_o3'][:4]} | q80={a2['q80']}",
            flush=True,
        )
    return out


def main() -> None:
    t0 = time.time()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    p12 = run_structural_model_class_controls()
    p3 = run_smn1_floor_diagnostic()
    summary = {"elapsed_sec": round(time.time() - t0, 1), "split": "90:10", "structural_controls": p12, "smn1_floor_diagnostic": p3}
    out = RES_DIR / "a4_summary.json"
    out.write_text(json.dumps(summary, indent=2))
    print(f"\nDONE! Round-3 A4 completed in {time.time()-t0:.1f}s -> {out}", flush=True)


if __name__ == "__main__":
    main()
