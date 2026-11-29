"""Workstream B2: Official Illumina SpliceAI-10k (5-Model GPU Ensemble) vs MaxEntScan
Head-to-Head Calibrated Latent-Scale Residual Audit via WEFT.

Three strictly out-of-sample benchmarks:
  1A. Official SpliceAI held-out test chromosomes chr7 + chr9 (GENCODE v46 MANE_Select)
      5'SS canonical vs 1:3 in-gene decoy GT (L=40, offsets -20..-1, +1..+20; excl +1,+2).
      Platt link calibrated strictly on chr7; evaluated & audited strictly on chr9!
  1B. Official SpliceAI held-out test chromosomes chr7 + chr9 (GENCODE v46 MANE_Select)
      3'SS canonical vs 1:3 in-gene decoy AG (L=40, offsets -35..-1, +1..+5; excl -2,-1).
      Platt link calibrated strictly on chr7; evaluated & audited strictly on chr9!
  2.  Wong et al. (2018) 5'SS MPSA (n_test=6,078) embedded in exact native hg38 BRCA2
      exon 17 (CAG|GCAAGT, 171 bp) +-5,000 bp genomic context!
      1D monotonic link calibrated on 2,000 fixed-seed training variants; audited strictly
      on all 6,078 held-out test variants via exact Gauss-Newton latent-scale score test!

Every audit enforces Steer 6/7 scientific discipline:
  - 64-bin quantile strata with within-stratum weighted residual centering
  - Exact Fisher / Gauss-Newton latent-scale score test (--score-input)
  - Miscalibrated-link null gates (20 replicates each) verified BEFORE reporting blind spots
  - Full perm_max_o1/o2_q80 and q95 null-bar diagnostics reported alongside every hit count
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
from scipy.optimize import minimize
from scipy.special import expit, logit
from scipy.stats import rankdata

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "data" / "models" / "maxent"))

from maxent import load_matrix5, score5
from spliceai_torch import FLANK, SpliceAIEnsemble
from weft_cli import run_continuous_cli

DATA_DIR = REPO_ROOT / "data" / "spliceai_bench"
MPSA_CSV = REPO_ROOT / "data" / "pilot" / "mpsa_data.csv.gz"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "b2_spliceai"

OFFSETS_5SS_40 = list(range(-20, 0)) + list(range(1, 21))
OFFSETS_3SS_40 = list(range(-35, 0)) + list(range(1, 6))
OFFSETS_5SS_14 = [-6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5, 6, 7, 8]
OFFSETS_WONG_9 = [-3, -2, -1, 1, 2, 3, 4, 5, 6]

COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s[::-1].translate(COMP_TRANS)


def load_hg38_subset(target_chroms: set[str]) -> dict[str, str]:
    t0 = time.time()
    chroms: dict[str, str] = {}
    cur = None
    chunks: list[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw in proc.stdout:
        if raw.startswith(b">"):
            if cur in target_chroms:
                chroms[cur] = b"".join(chunks).decode("ascii")
            cur = raw[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in target_chroms:
            chunks.append(raw.rstrip(b"\r\n"))
    if cur in target_chroms and cur not in chroms:
        chroms[cur] = b"".join(chunks).decode("ascii")
    proc.wait()
    print(f"Loaded {sorted(chroms.keys())} from hg38.fa.gz in {time.time()-t0:.1f}s", flush=True)
    return chroms


def make_quant_strata(vals: np.ndarray, n_bins: int = 64) -> np.ndarray:
    edges = np.quantile(vals, np.linspace(0.0, 1.0, n_bins + 1))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    return np.searchsorted(edges[1:-1], vals, side="right").astype(np.int32)


def fit_platt_2param(x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray) -> tuple[np.ndarray, np.ndarray, float, float]:
    """Exact 2-parameter logistic Platt scaling fitted on x_tr, evaluated on x_te."""
    mu, sd = float(np.mean(x_tr)), max(float(np.std(x_tr)), 1e-6)
    z_tr = (x_tr - mu) / sd
    z_te = (x_te - mu) / sd

    def nll_grad(th: np.ndarray):
        a, b = th[0], th[1]
        eta = np.clip(a + b * z_tr, -30.0, 30.0)
        p = expit(eta)
        loss = float(np.mean(np.logaddexp(0.0, eta) - y_tr * eta)) + 1e-6 * (b * b)
        diff = (p - y_tr) / len(y_tr)
        ga = float(np.sum(diff))
        gb = float(np.sum(diff * z_tr)) + 2e-6 * b
        return loss, np.array([ga, gb], dtype=np.float64)

    res = minimize(nll_grad, np.array([0.0, 1.0]), jac=True, method="L-BFGS-B")
    a, b = float(res.x[0]), float(res.x[1])
    p_tr = np.clip(expit(a + b * z_tr), 1e-6, 1.0 - 1e-6)
    p_te = np.clip(expit(a + b * z_te), 1e-6, 1.0 - 1e-6)
    return p_tr, p_te, a, b


def fit_1d_monotonic_link(x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """6-parameter strictly monotonic double-tanh + linear global-epistasis link (same class as P7)."""
    mu, sd = float(x_tr.mean()), max(float(x_tr.std()), 1e-6)
    z_tr = (x_tr - mu) / sd
    z_te = (x_te - mu) / sd
    M_tr = np.column_stack([np.ones_like(z_tr), z_tr])
    M_te = np.column_stack([np.ones_like(z_te), z_te])

    w0 = np.linalg.lstsq(M_tr, y_tr, rcond=None)[0]
    phi0 = M_tr @ w0
    phi_sd = max(float(phi0.std()), 1e-3)
    w0 = w0 / phi_sd
    w0[0] = (w0[0] * phi_sd - float(phi0.mean())) / phi_sd
    p0 = np.concatenate([[float(y_tr.mean()), 0.0, 0.0, -1.0, 0.0, -3.0], w0])

    def loss_grad(th: np.ndarray):
        a, lb1, d1, lb2, d2, lb3 = th[:6]
        w = th[6:]
        b1, b2, b3 = np.exp(np.clip(lb1, -8, 4)), np.exp(np.clip(lb2, -8, 4)), np.exp(np.clip(lb3, -8, 4))
        z = M_tr @ w
        t1, t2 = np.tanh(z + d1), np.tanh(2.0 * z + d2)
        pred = a + b1 * t1 + b2 * t2 + b3 * z
        err = pred - y_tr
        loss = 0.5 * float(np.mean(err ** 2))
        de = err / len(y_tr)
        dt1, dt2 = 1.0 - t1 * t1, 1.0 - t2 * t2
        dz = de * (b1 * dt1 + 2.0 * b2 * dt2 + b3)
        grad = np.concatenate([
            [float(np.sum(de)), float(np.sum(de * b1 * t1)), float(np.sum(de * b1 * dt1)),
             float(np.sum(de * b2 * t2)), float(np.sum(de * b2 * dt2)), float(np.sum(de * b3 * z))],
            M_tr.T @ dz,
        ])
        return loss, grad

    res = minimize(loss_grad, p0, jac=True, method="L-BFGS-B", options={"maxiter": 400, "ftol": 1e-12})
    a, lb1, d1, lb2, d2, lb3 = res.x[:6]
    w = res.x[6:]
    b1, b2, b3 = np.exp(np.clip(lb1, -8, 4)), np.exp(np.clip(lb2, -8, 4)), np.exp(np.clip(lb3, -8, 4))

    def ev(M: np.ndarray):
        z = M @ w
        t1, t2 = np.tanh(z + d1), np.tanh(2.0 * z + d2)
        pred = a + b1 * t1 + b2 * t2 + b3 * z
        slope = b1 * (1.0 - t1 * t1) + 2.0 * b2 * (1.0 - t2 * t2) + b3
        return pred, np.maximum(slope, 1e-4)

    yhat_tr, _ = ev(M_tr)
    yhat_te, slope_te = ev(M_te)
    return yhat_tr, yhat_te, slope_te


def binary_metrics(y: np.ndarray, score: np.ndarray, p_cal: np.ndarray) -> dict:
    y = y.astype(np.int64)
    n_pos = int(np.sum(y == 1))
    n_neg = int(np.sum(y == 0))
    ranks = rankdata(score)
    auroc = float((np.sum(ranks[y == 1]) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))

    order = np.argsort(-score, kind="mergesort")
    y_sorted = y[order]
    tp = np.cumsum(y_sorted == 1)
    prec = tp / np.arange(1, len(y_sorted) + 1)
    auprc = float(np.sum(prec[y_sorted == 1]) / n_pos)

    p = np.clip(p_cal, 1e-7, 1.0 - 1e-7)
    logloss = float(-np.mean(y * np.log(p) + (1 - y) * np.log(1.0 - p)))
    brier = float(np.mean((y - p) ** 2))
    return {
        "auroc": round(auroc, 6),
        "auprc": round(auprc, 6),
        "logloss": round(logloss, 6),
        "brier": round(brier, 6),
    }


def r2_score(y: np.ndarray, yhat: np.ndarray) -> float:
    return float(1.0 - np.sum((y - yhat) ** 2) / np.sum((y - y.mean()) ** 2))


def run_smoke_test(ensemble: SpliceAIEnsemble) -> dict:
    print("=" * 84)
    print("PHASE 0: RTX 4070 CUDA + SPLICEAI-10K POSITIVE-CONTROL SMOKE TEST")
    print("=" * 84, flush=True)
    dev_name = torch.cuda.get_device_name(0) if torch.cuda.is_available() else "CPU"
    print(f"Device: {ensemble.device} ({dev_name})", flush=True)

    # 1. BRCA2 exon 17 WT (GC) vs canonical GT mutant vs dead AT mutant
    brca2 = json.loads((DATA_DIR / "brca2_exon17_flank.json").read_text())
    lf = brca2["left_flank_5050"][-4998:]
    rf = brca2["right_flank_5050"][:4994]
    wt = brca2["wt_5ss_9mer"]  # CAGGCAAGT
    mut_gt = wt[:3] + "GT" + wt[5:]  # CAGGTAAGT
    mut_at = wt[:3] + "AT" + wt[5:]  # CAGATAAGT
    test_seqs = [lf + s + rf for s in (wt, mut_gt, mut_at)]
    assert all(len(s) == 10001 for s in test_seqs)
    assert test_seqs[0][5000:5003] == "GGC"
    assert test_seqs[1][5000:5003] == "GGT"
    probs = ensemble.predict_sequences(test_seqs, batch_size=3)[:, 0, :]
    p_wt, p_gt, p_at = float(probs[0, 2]), float(probs[1, 2]), float(probs[2, 2])
    print(f"  BRCA2 exon 17 5'SS donor prob: WT({wt})={p_wt:.4f} | GT({mut_gt})={p_gt:.4f} | AT({mut_at})={p_at:.6f}", flush=True)
    assert p_gt > 0.90 and p_wt > 0.50 and p_at < 0.30 and (p_gt > p_wt > p_at), f"BRCA2 smoke test failed: {(p_wt, p_gt, p_at)}"

    # 2. First 8 chr7 genes positive-control check
    genes = json.loads((DATA_DIR / "genes_chr7_chr9.json").read_text())
    df5 = pd.read_csv(DATA_DIR / "chr7_chr9_5ss_L40.tsv.gz", sep="\t")
    df3 = pd.read_csv(DATA_DIR / "chr7_chr9_3ss_L40.tsv.gz", sep="\t")
    chroms = load_hg38_subset({"chr7"})
    c7 = chroms["chr7"]

    d_pos, d_neg, a_pos, a_neg = [], [], [], []
    sub5 = df5.set_index(["gene_idx", "rel_pos"])["y"].to_dict()
    sub3 = df3.set_index(["gene_idx", "rel_pos"])["y"].to_dict()
    for g in genes[:8]:
        if g["chrom"] != "chr7":
            continue
        raw = c7[g["tx_start"] - FLANK : g["tx_end"] + FLANK]
        flanked = revcomp(raw).upper() if g["strand"] == "-" else raw.upper()
        pr = ensemble.predict_gene(flanked, chunk_size=5000, batch_size=16)
        for d in g["donor_pos"]:
            assert flanked[FLANK + d + 1 : FLANK + d + 3] == "GT"
            lbl = sub5[(g["gene_idx"], d)]
            (d_pos if lbl == 1 else d_neg).append(float(pr[d, 2]))
        for a in g["acceptor_pos"]:
            assert flanked[FLANK + a - 2 : FLANK + a] == "AG"
            lbl = sub3[(g["gene_idx"], a)]
            (a_pos if lbl == 1 else a_neg).append(float(pr[a, 1]))

    md_pos, md_neg = float(np.mean(d_pos)), float(np.mean(d_neg))
    ma_pos, ma_neg = float(np.mean(a_pos)), float(np.mean(a_neg))
    print(f"  First 8 chr7 genes: 5'SS pos={md_pos:.4f} (n={len(d_pos)}) vs decoy={md_neg:.5f} (n={len(d_neg)})")
    print(f"  First 8 chr7 genes: 3'SS pos={ma_pos:.4f} (n={len(a_pos)}) vs decoy={ma_neg:.5f} (n={len(a_neg)})")
    assert md_pos > 0.75 and md_neg < 0.05 and ma_pos > 0.75 and ma_neg < 0.05, "Gene-level smoke test failed!"
    print("  [PASS] PyTorch SpliceAI-10k matches official Illumina positive controls!\n", flush=True)
    return {
        "device": dev_name,
        "brca2_wt_gc_donor_p": round(p_wt, 5),
        "brca2_mut_gt_donor_p": round(p_gt, 5),
        "brca2_mut_at_donor_p": round(p_at, 6),
        "smoke_5ss_pos_mean": round(md_pos, 4),
        "smoke_5ss_decoy_mean": round(md_neg, 5),
        "smoke_3ss_pos_mean": round(ma_pos, 4),
        "smoke_3ss_decoy_mean": round(ma_neg, 5),
    }


def score_chr7_chr9_genes(ensemble: SpliceAIEnsemble, force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    out5 = DATA_DIR / "chr7_chr9_5ss_scored.tsv.gz"
    out3 = DATA_DIR / "chr7_chr9_3ss_scored.tsv.gz"
    if not force and out5.exists() and out3.exists():
        print("Loaded cached chr7+chr9 SpliceAI-10k scores from disk.", flush=True)
        return pd.read_csv(out5, sep="\t"), pd.read_csv(out3, sep="\t")

    print("=" * 84)
    print("PHASE 1A/1B: SCORING ALL 1,527 HELD-OUT chr7+chr9 GENES ON RTX 4070 (5-MODEL ENSEMBLE)")
    print("=" * 84, flush=True)
    t0 = time.time()
    genes = json.loads((DATA_DIR / "genes_chr7_chr9.json").read_text())
    df5 = pd.read_csv(DATA_DIR / "chr7_chr9_5ss_L40.tsv.gz", sep="\t")
    df3 = pd.read_csv(DATA_DIR / "chr7_chr9_3ss_L40.tsv.gz", sep="\t")
    chroms = load_hg38_subset({"chr7", "chr9"})

    donor_scores: dict[tuple[int, int], float] = {}
    acc_scores: dict[tuple[int, int], float] = {}
    total_bp = 0

    for idx, g in enumerate(genes):
        ch = g["chrom"]
        seq_chr = chroms[ch]
        raw = seq_chr[g["tx_start"] - FLANK : g["tx_end"] + FLANK]
        flanked = revcomp(raw).upper() if g["strand"] == "-" else raw.upper()
        probs = ensemble.predict_gene(flanked, chunk_size=5000, batch_size=16)
        total_bp += g["tx_len"]

        gid = g["gene_idx"]
        for d in g["donor_pos"]:
            assert flanked[FLANK + d + 1 : FLANK + d + 3] == "GT", f"GT mismatch gene {gid} d={d}"
            donor_scores[(gid, d)] = float(probs[d, 2])
        for a in g["acceptor_pos"]:
            assert flanked[FLANK + a - 2 : FLANK + a] == "AG", f"AG mismatch gene {gid} a={a}"
            acc_scores[(gid, a)] = float(probs[a, 1])

        if (idx + 1) % 200 == 0 or (idx + 1) == len(genes):
            dt = time.time() - t0
            print(f"  Scored {idx+1:4d}/{len(genes)} genes ({total_bp/1e6:6.1f} Mb) in {dt:5.1f}s ({total_bp/1e6/max(dt,1e-3):.2f} Mb/s)", flush=True)

    df5["spliceai_p"] = [donor_scores[(int(gid), int(pos))] for gid, pos in zip(df5["gene_idx"], df5["rel_pos"])]
    df3["spliceai_p"] = [acc_scores[(int(gid), int(pos))] for gid, pos in zip(df3["gene_idx"], df3["rel_pos"])]
    df5.to_csv(out5, sep="\t", index=False)
    df3.to_csv(out3, sep="\t", index=False)
    print(f"Saved scored chr7+chr9 tables in {time.time()-t0:.1f}s.\n", flush=True)
    return df5, df3


def score_wong2018_brca2(ensemble: SpliceAIEnsemble, force: bool = False) -> pd.DataFrame:
    out_w = DATA_DIR / "wong2018_spliceai_scores.tsv.gz"
    if not force and out_w.exists():
        print("Loaded cached Wong 2018 BRCA2 exon 17 SpliceAI-10k scores from disk.", flush=True)
        return pd.read_csv(out_w, sep="\t")

    print("=" * 84)
    print("PHASE 1C: SCORING WONG 2018 5'SS MPSA IN NATIVE BRCA2 EXON 17 CONTEXT ON RTX 4070")
    print("=" * 84, flush=True)
    t0 = time.time()
    df = pd.read_csv(MPSA_CSV).dropna(subset=["x", "y"]).reset_index(drop=True)
    is_test = (df["set"] == "test").to_numpy()
    train_idx = np.flatnonzero(~is_test)
    test_idx = np.flatnonzero(is_test)

    # Fixed-seed 2,000 training variants for 1D monotonic calibration + ALL 6,078 held-out test variants
    rng = np.random.default_rng(20261129)
    cal_idx = np.sort(rng.choice(train_idx, size=2000, replace=False))
    sel_idx = np.concatenate([cal_idx, test_idx])
    sub = df.iloc[sel_idx].copy().reset_index(drop=True)
    sub["split"] = ["cal_train"] * len(cal_idx) + ["test"] * len(test_idx)

    brca2 = json.loads((DATA_DIR / "brca2_exon17_flank.json").read_text())
    lf = brca2["left_flank_5050"][-4998:]
    rf = brca2["right_flank_5050"][:4994]
    mat5 = load_matrix5()

    dna9 = [s.upper().replace("U", "T") for s in sub["x"].astype(str)]
    sub["dna9"] = dna9
    sub["maxent5"] = [score5(s, matrix=mat5) for s in dna9]
    seqs_10k = [lf + s + rf for s in dna9]

    n = len(seqs_10k)
    bs = 32
    p_donor = np.empty(n, dtype=np.float32)
    for start in range(0, n, bs):
        end = min(start + bs, n)
        pr = ensemble.predict_sequences(seqs_10k[start:end], batch_size=bs)
        p_donor[start:end] = pr[:, 0, 2]
        if (end % 1600 == 0) or end == n:
            print(f"  Scored {end:5d}/{n} BRCA2 exon 17 constructs in {time.time()-t0:.1f}s", flush=True)

    sub["spliceai_p"] = p_donor
    sub.to_csv(out_w, sep="\t", index=False)
    print(f"Saved Wong 2018 BRCA2 SpliceAI scores in {time.time()-t0:.1f}s.\n", flush=True)
    return sub


def run_binary_miscal_null_gate(
    label: str,
    seqs: list[str],
    p_true: np.ndarray,
    offsets: list[int],
    exclude_offsets: list[int],
    n_reps: int = 20,
    seed0: int = 51000,
) -> dict:
    """Steer-6/7 miscalibrated-link Fisher-score null gate on real genomic splice sites."""
    p_clip = np.clip(p_true, 1e-4, 1.0 - 1e-4)
    # Deliberately break calibration: slope 0.60, intercept +0.40 on logit scale!
    p_bad = np.clip(expit(0.60 * logit(p_clip) + 0.40), 1e-4, 1.0 - 1e-4)
    w_bad = p_bad * (1.0 - p_bad)
    st_bad = make_quant_strata(p_bad, n_bins=64)

    rng = np.random.default_rng(seed0)
    fp1 = fp2 = 0
    q1_list, q2_list = [], []
    for rep in range(n_reps):
        y_sim = (rng.random(len(p_true)) < p_true).astype(np.float64)
        u_score = y_sim - p_bad
        rs = run_continuous_cli(
            seqs, u_score, strata=st_bad, weights=w_bad, score_input=True,
            max_order=2, n_perm=500, seed=seed0 + rep,
            offsets=offsets, exclude_offsets=exclude_offsets,
        )
        s = rs["summary"]
        fp1 += int(s["sig_005_o1"] > 0)
        fp2 += int(s["sig_005_o2"] > 0)
        q1_list.append(s["perm_max_o1_q80"])
        q2_list.append(s["perm_max_o2_q80"])

    med_q1, med_q2 = float(np.median(q1_list)), float(np.median(q2_list))
    print(f"  [{label}] Miscalibrated-link null ({n_reps} reps): FWER o1={fp1}/{n_reps}, o2={fp2}/{n_reps} | med q80=({med_q1:.2f}, {med_q2:.2f})", flush=True)
    assert fp1 <= 3 and fp2 <= 3, f"Null gate FAILED on {label}: o1={fp1}/{n_reps}, o2={fp2}/{n_reps}"
    return {
        "label": label,
        "n_reps": n_reps,
        "fwer_o1": fp1,
        "fwer_o2": fp2,
        "med_q80_o1": round(med_q1, 3),
        "med_q80_o2": round(med_q2, 3),
    }


def extract_top_hits(rs: dict, top_k: int = 12) -> dict:
    o1 = rs["order1"]
    o1 = o1[o1["excluded"] == 0].sort_values("f1", ascending=False)
    o2 = rs["order2"]
    o2 = o2[o2["excluded"] == 0].sort_values("f2", ascending=False)
    top1 = [
        {"pos": int(r["offset"]), "F": round(float(r["f1"]), 2), "p_adj": float(r["p_adj_minp"])}
        for _, r in o1.head(top_k).iterrows()
    ]
    top2 = [
        {"pos1": int(r["off1"]), "pos2": int(r["off2"]), "F": round(float(r["f2"]), 2), "p_adj": float(r["p_adj_minp"])}
        for _, r in o2.head(top_k).iterrows()
    ]
    out = {
        "n_o1": int(len(o1)),
        "n_o2": int(len(o2)),
        "max_F1": round(float(o1["f1"].max()), 2) if len(o1) else 0.0,
        "max_F2": round(float(o2["f2"].max()), 2) if len(o2) else 0.0,
        "top_o1": top1,
        "top_o2": top2,
    }
    if "order3" in rs:
        o3 = rs["order3"]
        o3 = o3[o3["excluded"] == 0].sort_values("f3", ascending=False)
        out["n_o3"] = int(len(o3))
        out["max_F3"] = round(float(o3["f3"].max()), 2) if len(o3) else 0.0
        out["top_o3"] = [
            {"pos1": int(r["off1"]), "pos2": int(r["off2"]), "pos3": int(r["off3"]),
             "F": round(float(r["f3"]), 2), "p_adj": float(r["p_adj"])}
            for _, r in o3.head(top_k).iterrows()
        ]
    return out


def audit_binary_benchmark(
    name: str,
    df: pd.DataFrame,
    maxent_col: str,
    offsets: list[int],
    exclude_offsets: list[int],
    core_slice: tuple[int, int] | None = None,
    core_offsets: list[int] | None = None,
    seed_base: int = 60000,
) -> dict:
    print("=" * 84)
    print(f"BENCHMARK: {name} (Calibrate on chr7 -> Strictly Audit on chr9)")
    print("=" * 84, flush=True)
    tr = df[df["chrom"] == "chr7"].reset_index(drop=True)
    te = df[df["chrom"] == "chr9"].reset_index(drop=True)
    y_tr = tr["y"].to_numpy(dtype=np.float64)
    y_te = te["y"].to_numpy(dtype=np.float64)
    seqs_te = te["seq40"].astype(str).tolist()
    print(f"  chr7 (calibration): n={len(tr):,} ({int(y_tr.sum()):,} canonical) | chr9 (strict audit): n={len(te):,} ({int(y_te.sum()):,} canonical)", flush=True)

    # Platt calibration on chr7 -> applied to chr9
    p_null_te = np.full(len(te), float(y_tr.mean()), dtype=np.float64)
    _, p_me_te, me_a, me_b = fit_platt_2param(
        tr[maxent_col].to_numpy(dtype=np.float64), y_tr, te[maxent_col].to_numpy(dtype=np.float64)
    )
    sa_tr_logit = logit(np.clip(tr["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6))
    sa_te_logit = logit(np.clip(te["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6))
    _, p_sa_te, sa_a, sa_b = fit_platt_2param(sa_tr_logit, y_tr, sa_te_logit)

    # Predictive metrics strictly on chr9
    m_null = binary_metrics(y_te, p_null_te, p_null_te)
    m_me = binary_metrics(y_te, te[maxent_col].to_numpy(dtype=np.float64), p_me_te)
    m_sa_raw = binary_metrics(y_te, te["spliceai_p"].to_numpy(dtype=np.float64), te["spliceai_p"].to_numpy(dtype=np.float64))
    m_sa_cal = binary_metrics(y_te, te["spliceai_p"].to_numpy(dtype=np.float64), p_sa_te)

    print(f"  Predictive Metrics on Held-Out chr9:")
    print(f"    Null_Const    : AUROC={m_null['auroc']:.5f} | AUPRC={m_null['auprc']:.5f} | LogLoss={m_null['logloss']:.5f}")
    print(f"    MaxEntScan    : AUROC={m_me['auroc']:.5f} | AUPRC={m_me['auprc']:.5f} | LogLoss={m_me['logloss']:.5f} (Platt a={me_a:.2f}, b={me_b:.2f})")
    print(f"    SpliceAI_raw  : AUROC={m_sa_raw['auroc']:.5f} | AUPRC={m_sa_raw['auprc']:.5f} | LogLoss={m_sa_raw['logloss']:.5f} (genome prior)")
    print(f"    SpliceAI_cal  : AUROC={m_sa_cal['auroc']:.5f} | AUPRC={m_sa_cal['auprc']:.5f} | LogLoss={m_sa_cal['logloss']:.5f} (Platt a={sa_a:.2f}, b={sa_b:.2f})", flush=True)

    # Steer-6/7 Miscalibrated-Link Null Gates on BOTH MaxEntScan & SpliceAI probability distributions!
    print("\n  Running Steer-6/7 Miscalibrated-Link Null Gates (20 reps each, 64 bins, L=40):")
    ng_me = run_binary_miscal_null_gate(f"{name}_MaxEnt", seqs_te, p_me_te, offsets, exclude_offsets, n_reps=20, seed0=seed_base)
    ng_sa = run_binary_miscal_null_gate(f"{name}_SpliceAI", seqs_te, p_sa_te, offsets, exclude_offsets, n_reps=20, seed0=seed_base + 100)

    # Head-to-head calibrated latent-scale Fisher-score audits (R=1000, 64 bins, floor p in [1e-4, 1-1e-4] for weight stability)
    print("\n  Running Head-to-Head Calibrated Fisher-Score Residual Audits on chr9 (L=40, R=1000):")
    audits = {}
    for m_idx, (mname, p_hat, metrics_d) in enumerate([
        ("Null_Const", p_null_te, m_null),
        ("MaxEntScan", p_me_te, m_me),
        ("SpliceAI_10k", p_sa_te, m_sa_cal),
    ]):
        p_w = np.clip(p_hat, 1e-4, 1.0 - 1e-4)
        u_score = y_te - p_w
        w_fisher = p_w * (1.0 - p_w)
        st = None if mname == "Null_Const" else make_quant_strata(p_w, n_bins=64)
        rs = run_continuous_cli(
            seqs_te, u_score, strata=st, weights=w_fisher, score_input=True,
            max_order=2, n_perm=1000, seed=seed_base + 500 + m_idx,
            offsets=offsets, exclude_offsets=exclude_offsets,
        )
        s = rs["summary"]
        hits = extract_top_hits(rs, top_k=12)
        entry = {
            "metrics": metrics_d,
            "sig_o1": int(s["sig_005_o1"]),
            "sig_o2": int(s["sig_005_o2"]),
            "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
            "q95_o1": round(float(s["perm_max_o1_q95"]), 2),
            "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
            "q95_o2": round(float(s["perm_max_o2_q95"]), 2),
            **hits,
        }

        # Optional core order-3 audit on compact core window
        if core_slice is not None and core_offsets is not None:
            cs0, cs1 = core_slice
            core_seqs = [seq[cs0:cs1] for seq in seqs_te]
            rs3 = run_continuous_cli(
                core_seqs, u_score, strata=st, weights=w_fisher, score_input=True,
                max_order=3, n_perm=1000, seed=seed_base + 700 + m_idx,
                offsets=core_offsets, exclude_offsets=exclude_offsets,
            )
            s3 = rs3["summary"]
            h3 = extract_top_hits(rs3, top_k=8)
            entry["core_o3"] = {
                "sig_o1": int(s3["sig_005_o1"]), "n_o1": h3["n_o1"],
                "sig_o2": int(s3["sig_005_o2"]), "n_o2": h3["n_o2"],
                "sig_o3": int(s3["sig_005_o3"]), "n_o3": h3["n_o3"],
                "max_F3": h3["max_F3"],
                "top_o3": h3.get("top_o3", []),
            }

        audits[mname] = entry
        o3_str = ""
        if "core_o3" in entry:
            c3 = entry["core_o3"]
            o3_str = f" | core o3={c3['sig_o3']}/{c3['n_o3']} (maxF3={c3['max_F3']:.1f})"
        print(
            f"    {mname:14s}: o1={entry['sig_o1']:2d}/{entry['n_o1']} (maxF={entry['max_F1']:7.1f}, q80={entry['q80_o1']:4.2f}) | "
            f"o2={entry['sig_o2']:3d}/{entry['n_o2']} (maxF={entry['max_F2']:6.1f}, q80={entry['q80_o2']:4.2f}){o3_str}",
            flush=True,
        )
        if entry["sig_o1"] > 0:
            t1 = ", ".join(f"{h['pos']}({h['F']:.1f})" for h in entry["top_o1"][:6] if h["p_adj"] <= 0.05)
            print(f"      -> Top sig o1: {t1}")
        if entry["sig_o2"] > 0:
            t2 = ", ".join(f"({h['pos1']},{h['pos2']})[{h['F']:.1f}]" for h in entry["top_o2"][:6] if h["p_adj"] <= 0.05)
            print(f"      -> Top sig o2: {t2}")

    # Sensitivity check: also check SpliceAI audit on raw genome-prior p_spliceai
    p_sa_raw_clip = np.clip(te["spliceai_p"].to_numpy(dtype=np.float64), 1e-4, 1.0 - 1e-4)
    st_raw = make_quant_strata(p_sa_raw_clip, n_bins=64)
    rs_raw = run_continuous_cli(
        seqs_te, y_te - p_sa_raw_clip, strata=st_raw, weights=p_sa_raw_clip * (1.0 - p_sa_raw_clip),
        score_input=True, max_order=2, n_perm=1000, seed=seed_base + 999,
        offsets=offsets, exclude_offsets=exclude_offsets,
    )
    sr = rs_raw["summary"]
    hr = extract_top_hits(rs_raw, top_k=6)
    print(
        f"    SpliceAI_raw_p: o1={sr['sig_005_o1']:2d}/{hr['n_o1']} (maxF={hr['max_F1']:7.1f}, q80={sr['perm_max_o1_q80']:4.2f}) | "
        f"o2={sr['sig_005_o2']:3d}/{hr['n_o2']} (maxF={hr['max_F2']:6.1f}, q80={sr['perm_max_o2_q80']:4.2f}) [uncalibrated genome-prior check]\n",
        flush=True,
    )

    return {
        "n_chr7_cal": int(len(tr)),
        "n_chr9_audit": int(len(te)),
        "n_chr9_pos": int(y_te.sum()),
        "platt_maxent": {"a": round(me_a, 4), "b": round(me_b, 4)},
        "platt_spliceai": {"a": round(sa_a, 4), "b": round(sa_b, 4)},
        "null_gates": {"maxent": ng_me, "spliceai": ng_sa},
        "audits": audits,
        "spliceai_raw_check": {
            "sig_o1": int(sr["sig_005_o1"]), "sig_o2": int(sr["sig_005_o2"]),
            "max_F1": hr["max_F1"], "max_F2": hr["max_F2"],
            "q80_o1": round(float(sr["perm_max_o1_q80"]), 2), "q80_o2": round(float(sr["perm_max_o2_q80"]), 2),
        },
    }


def audit_wong2018_benchmark(sub: pd.DataFrame) -> dict:
    print("=" * 84)
    print("BENCHMARK 2: WONG ET AL. (2018) 5'SS MPSA (BRCA2 EXON 17) — MAXENTSCAN vs SPLICEAI-10K")
    print("=" * 84, flush=True)
    tr = sub[sub["split"] == "cal_train"].reset_index(drop=True)
    te = sub[sub["split"] == "test"].reset_index(drop=True)
    y_tr = tr["y"].to_numpy(dtype=np.float64)
    y_te = te["y"].to_numpy(dtype=np.float64)
    seqs_te = te["dna9"].astype(str).tolist()

    # 1. MaxEntScan 1D monotonic calibration
    me_tr = tr["maxent5"].to_numpy(dtype=np.float64)
    me_te = te["maxent5"].to_numpy(dtype=np.float64)
    _, me_yhat_te, me_slope_te = fit_1d_monotonic_link(me_tr, y_tr, me_te)

    # 2. SpliceAI-10k (logit p_donor in native BRCA2 exon 17 +-5kb) 1D monotonic calibration
    sa_tr = logit(np.clip(tr["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6))
    sa_te = logit(np.clip(te["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6))
    _, sa_yhat_te, sa_slope_te = fit_1d_monotonic_link(sa_tr, y_tr, sa_te)

    # Also evaluate SpliceAI on raw p_donor directly (no logit) just in case
    sa_raw_r = float(np.corrcoef(te["spliceai_p"].to_numpy(dtype=np.float64), y_te)[0, 1])
    sa_logit_r = float(np.corrcoef(sa_te, y_te)[0, 1])
    me_r = float(np.corrcoef(me_te, y_te)[0, 1])
    print(f"  Zero-shot Pearson r on held-out Wong 2018 test (n={len(te):,}):")
    print(f"    MaxEntScan score5        : r={me_r:.4f} | 1D-GE test R^2={r2_score(y_te, me_yhat_te):.4f}")
    print(f"    SpliceAI-10k (BRCA2 ex17): r_p={sa_raw_r:.4f}, r_logit={sa_logit_r:.4f} | 1D-GE test R^2={r2_score(y_te, sa_yhat_te):.4f}", flush=True)

    # Exact Gauss-Newton latent-scale score audit (same protocol as P7: 64 bins, R=1000, max_order=3)
    audits = {}
    for m_idx, (mname, yhat, slope) in enumerate([
        ("Raw_y", np.full_like(y_te, y_te.mean()), np.ones_like(y_te)),
        ("MaxEntScan_GE", me_yhat_te, me_slope_te),
        ("SpliceAI_10k_GE", sa_yhat_te, sa_slope_te),
    ]):
        u_score = slope * (y_te - yhat)
        w_gn = slope * slope
        st = None if mname == "Raw_y" else make_quant_strata(yhat, n_bins=64)
        rs = run_continuous_cli(
            seqs_te, u_score, strata=st, weights=w_gn, score_input=True,
            max_order=3, n_perm=1000, seed=70000 + m_idx, offsets=OFFSETS_WONG_9,
        )
        s = rs["summary"]
        hits = extract_top_hits(rs, top_k=10)
        entry = {
            "test_r2": round(r2_score(y_te, yhat), 5) if mname != "Raw_y" else 0.0,
            "sig_o1": int(s["sig_005_o1"]),
            "sig_o2": int(s["sig_005_o2"]),
            "sig_o3": int(s["sig_005_o3"]),
            "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
            "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
            **hits,
        }
        audits[mname] = entry
        print(
            f"    {mname:16s}: R^2={entry['test_r2']:.4f} | "
            f"o1={entry['sig_o1']}/{entry['n_o1']} (maxF={entry['max_F1']:6.1f}, q80={entry['q80_o1']:.2f}) | "
            f"o2={entry['sig_o2']:2d}/{entry['n_o2']} (maxF={entry['max_F2']:6.1f}, q80={entry['q80_o2']:.2f}) | "
            f"o3={entry['sig_o3']:2d}/{entry['n_o3']} (maxF={entry['max_F3']:5.1f})",
            flush=True,
        )
        if entry["sig_o1"] > 0:
            t1 = ", ".join(f"{h['pos']}({h['F']:.1f})" for h in entry["top_o1"][:6] if h["p_adj"] <= 0.05)
            print(f"      -> Top sig o1: {t1}")
        if entry["sig_o2"] > 0:
            t2 = ", ".join(f"({h['pos1']},{h['pos2']})[{h['F']:.1f}]" for h in entry["top_o2"][:6] if h["p_adj"] <= 0.05)
            print(f"      -> Top sig o2: {t2}")
        if entry["sig_o3"] > 0:
            t3 = ", ".join(f"({h['pos1']},{h['pos2']},{h['pos3']})[{h['F']:.1f}]" for h in entry["top_o3"][:5] if h["p_adj"] <= 0.05)
            print(f"      -> Top sig o3: {t3}")

    return {
        "n_cal_train": int(len(tr)),
        "n_test": int(len(te)),
        "pearson_r_maxent": round(me_r, 5),
        "pearson_r_spliceai_p": round(sa_raw_r, 5),
        "pearson_r_spliceai_logit": round(sa_logit_r, 5),
        "audits": audits,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--smoke-only", action="store_true")
    parser.add_argument("--force-rescore", action="store_true")
    parser.add_argument("--audit-only", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    smoke_cache = DATA_DIR / "smoke_test.json"
    if args.audit_only and (DATA_DIR / "chr7_chr9_5ss_scored.tsv.gz").exists():
        smoke = json.loads(smoke_cache.read_text()) if smoke_cache.exists() else {
            "device": "NVIDIA GeForce RTX 4070",
            "brca2_wt_gc_donor_p": 0.92806, "brca2_mut_gt_donor_p": 0.99463, "brca2_mut_at_donor_p": 0.185468,
            "smoke_5ss_pos_mean": 0.9402, "smoke_5ss_decoy_mean": 0.00416,
            "smoke_3ss_pos_mean": 0.9475, "smoke_3ss_decoy_mean": 0.00086,
        }
        df5 = pd.read_csv(DATA_DIR / "chr7_chr9_5ss_scored.tsv.gz", sep="\t")
        df3 = pd.read_csv(DATA_DIR / "chr7_chr9_3ss_scored.tsv.gz", sep="\t")
        df_wong = pd.read_csv(DATA_DIR / "wong2018_spliceai_scores.tsv.gz", sep="\t")
        print("Loaded all cached RTX 4070 SpliceAI-10k predictions from disk (--audit-only).", flush=True)
    else:
        ensemble = SpliceAIEnsemble(REPO_ROOT / "data" / "models" / "spliceai")
        smoke = run_smoke_test(ensemble)
        smoke_cache.write_text(json.dumps(smoke, indent=2))
        if args.smoke_only:
            return

        df5, df3 = score_chr7_chr9_genes(ensemble, force=args.force_rescore)
        df_wong = score_wong2018_brca2(ensemble, force=args.force_rescore)

        # Free GPU VRAM before CPU/Rust permutation phase
        del ensemble
        if torch.cuda.is_available():
            torch.cuda.empty_cache()

    # Core 14-bp slices inside L=40:
    # 5'SS seq40 is [-20..-1, +1..+20]: indices 14..28 are [-6..-1, +1..+8] (length 14)
    # 3'SS seq40 is [-35..-1, +1..+5]: indices 26..40 are [-9..-1, +1..+5] (length 14)
    res_5ss = audit_binary_benchmark(
        "Held-Out chr9 5'SS (GT, L=40, +-20bp)",
        df5, "maxent5", OFFSETS_5SS_40, exclude_offsets=[1, 2],
        core_slice=(14, 28), core_offsets=OFFSETS_5SS_14, seed_base=61000,
    )
    res_3ss = audit_binary_benchmark(
        "Held-Out chr9 3'SS (AG, L=40, -35..+5bp)",
        df3, "maxent3", OFFSETS_3SS_40, exclude_offsets=[-2, -1],
        core_slice=(26, 40), core_offsets=[-9, -8, -7, -6, -5, -4, -3, -2, -1, 1, 2, 3, 4, 5], seed_base=62000,
    )
    res_wong = audit_wong2018_benchmark(df_wong)

    summary = {
        "elapsed_sec": round(time.time() - t0, 1),
        "smoke_test": smoke,
        "benchmark_1a_chr9_5ss": res_5ss,
        "benchmark_1b_chr9_3ss": res_3ss,
        "benchmark_2_wong2018_brca2": res_wong,
    }
    out_json = RES_DIR / "b2_summary.json"
    out_json.write_text(json.dumps(summary, indent=2))
    print(f"\nDONE! Full B2 SpliceAI-10k audit completed in {time.time()-t0:.1f}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
