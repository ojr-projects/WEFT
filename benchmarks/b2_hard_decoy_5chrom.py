"""Round 3 Steer 11 Closure: High-Power Hard-Decoy SpliceAI-10k Audit Across ALL FIVE
Official Held-Out Test Chromosomes (chr1, chr3, chr5, chr7, chr9) + Planted-Effect Power Gate.

Addresses Steer 11 directly:
  1. Diagnoses low power on random chr9 decoys (W_eff = 166 / 122) via planted-effect power test.
  2. Constructs a HARD-DECOY benchmark across all 5 official SpliceAI held-out test chromosomes
     (chr1, chr3, chr5, chr7, chr9; GENCODE v46 MANE_Select):
       - Canonical splice sites (preferring challenging MaxEnt <= 9.5) vs STRONG-MOTIF in-gene
         decoys (MaxEnt >= 6.5) that already fool MaxEntScan!
       - Calibrates 2-parameter Platt link strictly on chr1; audits strictly on chr3+chr5+chr7+chr9.
  3. Reports exact total_weight (sum w_i), eff_n, top2_stratum_weight_frac, AND planted-effect
     detection power (beta = 0.0 [null], 0.4, 0.7, 1.0 on planted WC pair) alongside every audit!
"""
from __future__ import annotations

import argparse
import json
import re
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

from maxent import load_matrix3, load_matrix5, score3, score5
from spliceai_torch import FLANK, SpliceAIEnsemble
from weft_cli import run_continuous_cli

GTF_GZ = REPO_ROOT / "data" / "gencode" / "gencode.v46.basic.annotation.gtf.gz"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
DATA_DIR = REPO_ROOT / "data" / "spliceai_bench"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "b2_spliceai"

TEST_CHROMS = {"chr1", "chr3", "chr5", "chr7", "chr9"}
OFFSETS_5SS_40 = list(range(-20, 0)) + list(range(1, 21))
OFFSETS_3SS_40 = list(range(-35, 0)) + list(range(1, 6))
COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
MIN_SEP = 32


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


def parse_mane_5chrom() -> dict[str, dict]:
    re_tid = re.compile(r'transcript_id "([^"]+)"')
    re_gn = re.compile(r'gene_name "([^"]+)"')
    txs: dict[str, dict] = {}
    proc = subprocess.Popen(["gzip", "-dc", str(GTF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for line in proc.stdout:
        if line.startswith("#"):
            continue
        p = line.split("\t")
        ch = p[0]
        if ch not in TEST_CHROMS or p[2] != "exon":
            continue
        attr = p[8]
        if 'gene_type "protein_coding"' not in attr or 'tag "MANE_Select"' not in attr:
            continue
        m1, m2 = re_tid.search(attr), re_gn.search(attr)
        if not m1 or not m2:
            continue
        tid = m1.group(1)
        if tid not in txs:
            txs[tid] = {"tid": tid, "gene": m2.group(1), "chrom": ch, "strand": p[6], "exons": []}
        txs[tid]["exons"].append((int(p[3]) - 1, int(p[4])))
    proc.wait()
    txs = {k: v for k, v in txs.items() if len(v["exons"]) >= 2}
    for v in txs.values():
        v["exons"].sort()
    print(f"Parsed {len(txs):,} multi-exon MANE_Select genes across all 5 SpliceAI test chroms.", flush=True)
    return txs


def build_and_score_hard_decoys(force: bool = False) -> tuple[pd.DataFrame, pd.DataFrame]:
    out5 = DATA_DIR / "hard5chrom_5ss_scored.tsv.gz"
    out3 = DATA_DIR / "hard5chrom_3ss_scored.tsv.gz"
    if not force and out5.exists() and out3.exists():
        print("Loaded cached 5-chrom hard-decoy SpliceAI-10k datasets from disk.", flush=True)
        return pd.read_csv(out5, sep="\t"), pd.read_csv(out3, sep="\t")

    t0 = time.time()
    chroms = load_hg38_subset(TEST_CHROMS)
    txs = parse_mane_5chrom()
    mat5 = load_matrix5()
    mat3 = load_matrix3()
    rng = np.random.default_rng(20261129)

    # Collect challenging canonical sites (MaxEnt <= 9.0) + strong-motif hard decoys (MaxEnt >= 6.5)!
    # Also retain centered 10,001-bp windows for direct single-pass batched RTX 4070 scoring!
    pos5_rows, dec5_rows = [], []
    pos3_rows, dec3_rows = [], []

    for tid, info in sorted(txs.items()):
        ch = info["chrom"]
        strand = info["strand"]
        exons = info["exons"]
        seq_chr = chroms[ch]
        chr_len = len(seq_chr)
        tx_start, tx_end = exons[0][0], exons[-1][1]
        if tx_start < FLANK + 50 or tx_end > chr_len - FLANK - 50:
            continue
        tx_len = tx_end - tx_start
        if tx_len > 1_200_000:
            continue

        raw_flanked = seq_chr[tx_start - FLANK : tx_end + FLANK]
        flanked = revcomp(raw_flanked).upper() if strand == "-" else raw_flanked.upper()
        tx_upper = flanked[FLANK : FLANK + tx_len]

        if strand == "+":
            ex_rel = [(s - tx_start, e - tx_start) for s, e in exons]
        else:
            ex_rel = sorted([(tx_end - e, tx_end - s) for s, e in exons])

        # Mark exonic intervals and +-MIN_SEP around all annotated splice sites
        is_exon = np.zeros(tx_len, dtype=bool)
        all_ss = set()
        for ei, (es, ee) in enumerate(ex_rel):
            is_exon[es:ee] = True
            if ei < len(ex_rel) - 1:
                all_ss.add(ee - 1)
            if ei > 0:
                all_ss.add(es)
        near_ss = np.zeros(tx_len, dtype=bool)
        for ss in all_ss:
            near_ss[max(0, ss - MIN_SEP) : min(tx_len, ss + MIN_SEP + 1)] = True

        arr_u8 = np.frombuffer(tx_upper.encode("ascii"), dtype=np.uint8)
        is_acgt = (arr_u8 == ord("A")) | (arr_u8 == ord("C")) | (arr_u8 == ord("G")) | (arr_u8 == ord("T"))
        cs = np.empty(tx_len + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(is_acgt, out=cs[1:])

        # Canonical 5'SS & 3'SS
        for ei, (es, ee) in enumerate(ex_rel):
            if ei < len(ex_rel) - 1:
                d = ee - 1
                if 25 <= d <= tx_len - 25 and tx_upper[d + 1 : d + 3] == "GT" and (cs[d + 21] - cs[d - 19]) == 40:
                    me5 = score5(tx_upper[d - 2 : d + 7], matrix=mat5)
                    if me5 <= 9.2:  # focus budget on challenging canonical donors
                        w40 = tx_upper[d - 19 : d + 21]
                        s10k = flanked[d : d + 2 * FLANK + 1]
                        pos5_rows.append((ch, info["gene"], 1, 1, w40, round(me5, 4), s10k))
            if ei > 0:
                a = es
                if 40 <= a <= tx_len - 15 and tx_upper[a - 2 : a] == "AG" and (cs[a + 5] - cs[a - 35]) == 40:
                    me3 = score3(tx_upper[a - 20 : a + 3], matrix=mat3)
                    if me3 <= 9.2:  # challenging canonical acceptors
                        w40 = tx_upper[a - 35 : a + 5]
                        s10k = flanked[a : a + 2 * FLANK + 1]
                        pos3_rows.append((ch, info["gene"], 1, 1, w40, round(me3, 4), s10k))

        # Fast pre-filter for STRONG-MOTIF hard decoys:
        # 5'SS: G at d+1, T at d+2, and strong consensus G at d+5 or A/G at d+3 (massive speedup!)
        cand_d = np.flatnonzero(
            (arr_u8[1:-5] == ord("G"))
            & (arr_u8[2:-4] == ord("T"))
            & (arr_u8[5:-1] == ord("G"))
            & ((arr_u8[3:-3] == ord("A")) | (arr_u8[3:-3] == ord("G")))
        )
        cand_d = cand_d[(cand_d >= 25) & (cand_d <= tx_len - 25)]
        cand_d = cand_d[~near_ss[cand_d]]
        cand_d = cand_d[(cs[cand_d + 21] - cs[cand_d - 19]) == 40]
        if len(cand_d) > 80:
            cand_d = rng.choice(cand_d, size=80, replace=False)
        for d in cand_d:
            d = int(d)
            me5 = score5(tx_upper[d - 2 : d + 7], matrix=mat5)
            if me5 >= 6.5:
                w40 = tx_upper[d - 19 : d + 21]
                s10k = flanked[d : d + 2 * FLANK + 1]
                dec5_rows.append((ch, info["gene"], 0, int(is_exon[d]), w40, round(me5, 4), s10k))

        # 3'SS: A at a-2, G at a-1, C/T at a-3 (YAG consensus)
        cand_a = np.flatnonzero(
            ((arr_u8[:-3] == ord("C")) | (arr_u8[:-3] == ord("T")))
            & (arr_u8[1:-2] == ord("A"))
            & (arr_u8[2:-1] == ord("G"))
        ) + 3
        cand_a = cand_a[(cand_a >= 40) & (cand_a <= tx_len - 15)]
        cand_a = cand_a[~near_ss[cand_a]]
        cand_a = cand_a[(cs[cand_a + 5] - cs[cand_a - 35]) == 40]
        if len(cand_a) > 80:
            cand_a = rng.choice(cand_a, size=80, replace=False)
        for a in cand_a:
            a = int(a)
            me3 = score3(tx_upper[a - 20 : a + 3], matrix=mat3)
            if me3 >= 6.5:
                w40 = tx_upper[a - 35 : a + 5]
                s10k = flanked[a : a + 2 * FLANK + 1]
                dec3_rows.append((ch, info["gene"], 0, int(is_exon[a]), w40, round(me3, 4), s10k))

    print(
        f"Candidate pool across 5 chroms in {time.time()-t0:.1f}s:\n"
        f"  5'SS: {len(pos5_rows):,} canonical (MaxEnt<=9.2) + {len(dec5_rows):,} hard decoys (MaxEnt>=6.5)\n"
        f"  3'SS: {len(pos3_rows):,} canonical (MaxEnt<=9.2) + {len(dec3_rows):,} hard decoys (MaxEnt>=6.5)",
        flush=True,
    )

    # Cap at 14,000 pos + 14,000 hard decoys each (~28k per site type) for ~4 min RTX 4070 scoring
    def cap_list(lst, cap):
        if len(lst) <= cap:
            return lst
        idx = np.sort(rng.choice(len(lst), size=cap, replace=False))
        return [lst[i] for i in idx]

    sel5 = cap_list(pos5_rows, 14000) + cap_list(dec5_rows, 14000)
    sel3 = cap_list(pos3_rows, 14000) + cap_list(dec3_rows, 14000)

    ensemble = SpliceAIEnsemble(REPO_ROOT / "data" / "models" / "spliceai")

    def score_pack(rows, channel_idx: int, label: str) -> pd.DataFrame:
        ts = time.time()
        seqs10k = [r[6] for r in rows]
        n = len(seqs10k)
        probs = np.empty(n, dtype=np.float32)
        bs = 64
        for i in range(0, n, bs):
            j = min(i + bs, n)
            pr = ensemble.predict_sequences(seqs10k[i:j], batch_size=bs)
            probs[i:j] = pr[:, 0, channel_idx]
            if (j % 4096 == 0) or j == n:
                print(f"  [{label}] Scored {j:5d}/{n} hard windows on RTX 4070 in {time.time()-ts:.1f}s", flush=True)
        df = pd.DataFrame(
            [(r[0], r[1], r[2], r[3], r[4], r[5], float(p)) for r, p in zip(rows, probs)],
            columns=["chrom", "gene", "y", "is_exon_site", "seq40", "maxent", "spliceai_p"],
        )
        return df

    df5 = score_pack(sel5, 2, "5'SS Hard-5Chrom")
    df3 = score_pack(sel3, 1, "3'SS Hard-5Chrom")
    del ensemble
    if torch.cuda.is_available():
        torch.cuda.empty_cache()

    df5.to_csv(out5, sep="\t", index=False)
    df3.to_csv(out3, sep="\t", index=False)
    print(f"Saved scored 5-chrom hard-decoy tables in {time.time()-t0:.1f}s.\n", flush=True)
    return df5, df3


def make_quant_strata(vals: np.ndarray, n_bins: int = 64) -> np.ndarray:
    edges = np.quantile(vals, np.linspace(0.0, 1.0, n_bins + 1))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    return np.searchsorted(edges[1:-1], vals, side="right").astype(np.int32)


def fit_platt_2param(x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray) -> np.ndarray:
    mu, sd = float(np.mean(x_tr)), max(float(np.std(x_tr)), 1e-6)
    z_tr, z_te = (x_tr - mu) / sd, (x_te - mu) / sd

    def nll_grad(th: np.ndarray):
        a, b = th[0], th[1]
        eta = np.clip(a + b * z_tr, -25.0, 25.0)
        p = expit(eta)
        loss = float(np.mean(np.logaddexp(0.0, eta) - y_tr * eta)) + 1e-6 * (b * b)
        diff = (p - y_tr) / len(y_tr)
        return loss, np.array([float(np.sum(diff)), float(np.sum(diff * z_tr)) + 2e-6 * b], dtype=np.float64)

    res = minimize(nll_grad, np.array([0.0, 1.0]), jac=True, method="L-BFGS-B")
    return np.clip(expit(res.x[0] + res.x[1] * z_te), 1e-4, 1.0 - 1e-4)


def binary_metrics(y: np.ndarray, score: np.ndarray, p_cal: np.ndarray) -> dict:
    y = y.astype(np.int64)
    n_pos, n_neg = int(np.sum(y == 1)), int(np.sum(y == 0))
    ranks = rankdata(score)
    auroc = float((np.sum(ranks[y == 1]) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))
    p = np.clip(p_cal, 1e-6, 1.0 - 1e-6)
    ll = float(-np.mean(y * np.log(p) + (1 - y) * np.log(1.0 - p)))
    return {"auroc": round(auroc, 5), "logloss": round(ll, 5)}


def run_planted_effect_power_gate(
    label: str,
    seqs: list[str],
    p_true: np.ndarray,
    offsets: list[int],
    exclude_offsets: list[int],
    plant_idx: tuple[int, int],
    betas: tuple[float, ...] = (0.0, 0.5, 0.8, 1.2),
    n_reps: int = 20,
    seed0: int = 95000,
) -> dict:
    """Steer 11 Planted-Effect Power & FWER Gate:
    Injects a known Watson-Crick pairwise logit effect `beta * (I(WC) - 0.25)` at `plant_idx`
    into simulated outcomes under miscalibrated scoring (`0.60*logit + 0.40`).
    Reports FWER at beta=0.0 AND empirical target-pair detection power at beta > 0!
    """
    i1, i2 = plant_idx
    o1_tgt, o2_tgt = offsets[i1], offsets[i2]
    wc_vec = np.array(
        [1.0 if (s[i1] + s[i2]) in ("AT", "TA", "CG", "GC") else 0.0 for s in seqs],
        dtype=np.float64,
    )
    wc_centered = wc_vec - wc_vec.mean()

    p_c = np.clip(p_true, 1e-4, 1.0 - 1e-4)
    eta_true = logit(p_c)
    p_bad = np.clip(expit(0.60 * eta_true + 0.40), 1e-4, 1.0 - 1e-4)
    w_bad = p_bad * (1.0 - p_bad)
    st_bad = make_quant_strata(p_bad, n_bins=64)

    out = {"target_pair": [o1_tgt, o2_tgt], "total_weight_true": round(float(np.sum(p_c * (1.0 - p_c))), 1), "curves": {}}
    for bi, beta in enumerate(betas):
        rng = np.random.default_rng(seed0 + 100 * bi)
        p_gen = expit(eta_true + beta * wc_centered) if beta > 0 else p_true
        any_o1 = any_o2 = hit_tgt = 0
        for rep in range(n_reps):
            y_sim = (rng.random(len(p_gen)) < p_gen).astype(np.float64)
            rs = run_continuous_cli(
                seqs, y_sim - p_bad, strata=st_bad, weights=w_bad, score_input=True,
                max_order=2, n_perm=500, seed=seed0 + 100 * bi + rep,
                offsets=offsets, exclude_offsets=exclude_offsets,
            )
            s = rs["summary"]
            any_o1 += int(s["sig_005_o1"] > 0)
            any_o2 += int(s["sig_005_o2"] > 0)
            if beta > 0:
                df2 = rs["order2"]
                row = df2[(df2["off1"] == o1_tgt) & (df2["off2"] == o2_tgt)]
                if len(row) == 1 and float(row["p_adj"].iloc[0]) <= 0.05:
                    hit_tgt += 1
        out["curves"][f"beta_{beta:.1f}"] = {
            "any_o1": any_o1, "any_o2": any_o2, "target_pair_hits": hit_tgt, "n_reps": n_reps,
        }
    c = out["curves"]
    print(
        f"  [{label:26s}] W_true={out['total_weight_true']:6.1f} | "
        f"null(b=0): FWER=({c['beta_0.0']['any_o1']}/20, {c['beta_0.0']['any_o2']}/20) | "
        f"planted ({o1_tgt},{o2_tgt}) power: b=0.5->{c['beta_0.5']['target_pair_hits']}/20, "
        f"b=0.8->{c['beta_0.8']['target_pair_hits']}/20, b=1.2->{c['beta_1.2']['target_pair_hits']}/20",
        flush=True,
    )
    return out


def audit_hard_benchmark(name: str, df: pd.DataFrame, offsets: list[int], excl: list[int], plant_idx: tuple[int, int], seed0: int) -> dict:
    print("=" * 88)
    print(f"HARD-DECOY 5-CHROM AUDIT: {name} (Calibrate on chr1 -> Strictly Audit on chr3+5+7+9)")
    print("=" * 88, flush=True)
    tr = df[df["chrom"] == "chr1"].reset_index(drop=True)
    te = df[df["chrom"] != "chr1"].reset_index(drop=True)
    y_tr, y_te = tr["y"].to_numpy(dtype=np.float64), te["y"].to_numpy(dtype=np.float64)
    seqs_te = te["seq40"].astype(str).tolist()
    print(f"  chr1 cal: n={len(tr):,} (pos={int(y_tr.sum()):,}) | chr3+5+7+9 audit: n={len(te):,} (pos={int(y_te.sum()):,})", flush=True)

    p_null = np.full(len(te), float(y_tr.mean()), dtype=np.float64)
    p_me = fit_platt_2param(tr["maxent"].to_numpy(dtype=np.float64), y_tr, te["maxent"].to_numpy(dtype=np.float64))
    p_sa = fit_platt_2param(
        logit(np.clip(tr["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6)),
        y_tr,
        logit(np.clip(te["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6)),
    )

    # Planted-effect power & FWER gate on SpliceAI hard-decoy distribution!
    power_sa = run_planted_effect_power_gate(f"{name}_SpliceAI", seqs_te, p_sa, offsets, excl, plant_idx, seed0=seed0)

    audits = {}
    for m_idx, (mname, sc, phat) in enumerate([
        ("Null_Const", p_null, p_null),
        ("MaxEntScan", te["maxent"].to_numpy(dtype=np.float64), p_me),
        ("SpliceAI_10k", te["spliceai_p"].to_numpy(dtype=np.float64), p_sa),
    ]):
        met = binary_metrics(y_te, sc, phat)
        st = None if mname == "Null_Const" else make_quant_strata(phat, n_bins=64)
        rs = run_continuous_cli(
            seqs_te, y_te - phat, strata=st, weights=phat * (1.0 - phat), score_input=True,
            max_order=2, n_perm=1000, seed=seed0 + 600 + m_idx, offsets=offsets, exclude_offsets=excl,
        )
        s = rs["summary"]
        o1 = rs["order1"]
        o1 = o1[o1["excluded"] == 0].sort_values("f1", ascending=False)
        o2 = rs["order2"]
        o2 = o2[o2["excluded"] == 0].sort_values("f2", ascending=False)
        o1_sig = o1[o1["p_adj"] <= 0.05]
        o2_sig = o2[o2["p_adj"] <= 0.05]
        n_mid = int(((phat > 0.05) & (phat < 0.95)).sum())
        entry = {
            **met,
            "total_weight": round(float(s["total_weight"]), 1),
            "eff_n": round(float(s["eff_n"]), 1),
            "top2_stratum_weight_frac": round(float(s["top2_stratum_weight_frac"]), 4),
            "n_mid_005_095": n_mid,
            "sig_o1": int(s["sig_005_o1"]),
            "sig_o2": int(s["sig_005_o2"]),
            "max_F1": round(float(o1["f1"].max()), 2),
            "max_F2": round(float(o2["f2"].max()), 2),
            "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
            "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
            "top_o1": [f"{int(r.offset)}({r.f1:.1f})" for r in o1_sig.head(8).itertuples()],
            "top_o2": [f"({int(r.off1)},{int(r.off2)})[{r.f2:.1f}]" for r in o2_sig.head(8).itertuples()],
        }
        audits[mname] = entry
        print(
            f"  {mname:13s}: AUROC={met['auroc']:.5f} | LL={met['logloss']:.5f} | "
            f"W_tot={entry['total_weight']:6.1f} (effN={entry['eff_n']:6.1f}, mid={n_mid:5d}, top2={entry['top2_stratum_weight_frac']:.2f}) | "
            f"o1={entry['sig_o1']:2d}/38 (maxF={entry['max_F1']:6.1f}, q80={entry['q80_o1']:5.2f}) | "
            f"o2={entry['sig_o2']:3d}/703 (maxF={entry['max_F2']:5.1f}, q80={entry['q80_o2']:5.2f})",
            flush=True,
        )
        if entry["top_o1"]:
            print(f"    -> sig o1: {', '.join(entry['top_o1'])}")
        if entry["top_o2"]:
            print(f"    -> sig o2: {', '.join(entry['top_o2'])}")

    # Also test SpliceAI strictly inside the uncertain boundary regime (0.01 < p_sa < 0.99) where power is concentrated!
    mid_mask = (p_sa > 0.01) & (p_sa < 0.99)
    mid_res = None
    if int(mid_mask.sum()) >= 500:
        seqs_m = [s for s, m in zip(seqs_te, mid_mask) if m]
        y_m, p_m = y_te[mid_mask], p_sa[mid_mask]
        rs_m = run_continuous_cli(
            seqs_m, y_m - p_m, strata=make_quant_strata(p_m, n_bins=32), weights=p_m * (1.0 - p_m),
            score_input=True, max_order=2, n_perm=1000, seed=seed0 + 900, offsets=offsets, exclude_offsets=excl,
        )
        sm = rs_m["summary"]
        o1m = rs_m["order1"]
        o1m = o1m[o1m["excluded"] == 0].sort_values("f1", ascending=False)
        o2m = rs_m["order2"]
        o2m = o2m[o2m["excluded"] == 0].sort_values("f2", ascending=False)
        mid_res = {
            "n_boundary": int(mid_mask.sum()),
            "total_weight": round(float(sm["total_weight"]), 1),
            "eff_n": round(float(sm["eff_n"]), 1),
            "sig_o1": int(sm["sig_005_o1"]),
            "sig_o2": int(sm["sig_005_o2"]),
            "max_F1": round(float(o1m["f1"].max()), 2),
            "max_F2": round(float(o2m["f2"].max()), 2),
            "q80_o1": round(float(sm["perm_max_o1_q80"]), 2),
            "q80_o2": round(float(sm["perm_max_o2_q80"]), 2),
            "top_o1": [f"{int(r.offset)}({r.f1:.1f})" for r in o1m[o1m["p_adj"] <= 0.05].head(8).itertuples()],
            "top_o2": [f"({int(r.off1)},{int(r.off2)})[{r.f2:.1f}]" for r in o2m[o2m["p_adj"] <= 0.05].head(8).itertuples()],
        }
        print(
            f"  SpliceAI_mid : n={mid_res['n_boundary']:5d} (0.01<p<0.99) | W_tot={mid_res['total_weight']:6.1f} (effN={mid_res['eff_n']:6.1f}) | "
            f"o1={mid_res['sig_o1']:2d}/38 (maxF={mid_res['max_F1']:5.1f}, q80={mid_res['q80_o1']:4.2f}) | "
            f"o2={mid_res['sig_o2']:3d}/703 (maxF={mid_res['max_F2']:5.1f}, q80={mid_res['q80_o2']:4.2f})",
            flush=True,
        )
        if mid_res["top_o1"]:
            print(f"    -> mid sig o1: {', '.join(mid_res['top_o1'])}")
        if mid_res["top_o2"]:
            print(f"    -> mid sig o2: {', '.join(mid_res['top_o2'])}")

    return {"power_gate": power_sa, "audits": audits, "boundary_spliceai": mid_res}


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--force-rescore", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    RES_DIR.mkdir(parents=True, exist_ok=True)

    # 1. First verify Steer 11 directly on the OLD chr9 random-decoy SpliceAI table (planted-effect power check!)
    print("=" * 88)
    print("STEP 1: PLANTED-EFFECT POWER DIAGNOSTIC ON OLD RANDOM-DECOY chr9 SPLICEAI (STEER 11)")
    print("=" * 88, flush=True)
    old5 = pd.read_csv(DATA_DIR / "chr7_chr9_5ss_scored.tsv.gz", sep="\t")
    tr_old = old5[old5["chrom"] == "chr7"]
    te_old = old5[old5["chrom"] == "chr9"].reset_index(drop=True)
    p_old_sa = fit_platt_2param(
        logit(np.clip(tr_old["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6)),
        tr_old["y"].to_numpy(dtype=np.float64),
        logit(np.clip(te_old["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6)),
    )
    old_power = run_planted_effect_power_gate(
        "OLD_chr9_random_5SS_SA", te_old["seq40"].astype(str).tolist(), p_old_sa,
        OFFSETS_5SS_40, [1, 2], plant_idx=(16, 25), seed0=94000,
    )

    # 2. Build & score 5-chrom hard-decoy benchmark on RTX 4070
    df5, df3 = build_and_score_hard_decoys(force=args.force_rescore)
    res5 = audit_hard_benchmark("5'SS_Hard5Chrom", df5, OFFSETS_5SS_40, [1, 2], plant_idx=(16, 25), seed0=95000)
    res3 = audit_hard_benchmark("3'SS_Hard5Chrom", df3, OFFSETS_3SS_40, [-2, -1], plant_idx=(12, 27), seed0=96000)

    out = {
        "elapsed_sec": round(time.time() - t0, 1),
        "old_chr9_random_power_diagnostic": old_power,
        "hard5chrom_5ss": res5,
        "hard5chrom_3ss": res3,
    }
    out_p = RES_DIR / "b2_hard_decoy_5chrom.json"
    out_p.write_text(json.dumps(out, indent=2))
    print(f"\nDONE! Hard-decoy 5-chrom SpliceAI audit completed in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
