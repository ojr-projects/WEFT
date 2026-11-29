"""Workstream A3: Published `Baymer` (Zenodo 7843023, ODD-Chrom Trained) & `Roulette v5.2`
Base-Resolution Germline Residual Audit on Strictly Held-Out `chr22` (1000G 30x NYGC, GRCh38).

Zero-leakage, Steer-6/7 certified benchmark:
  - Published `Baymer` 3/5/7/9-mer posterior rates trained strictly on ODD chromosomes
    (`ODD.nfe_min_ac_2.nc_accessibility_mask.summary_json_converted.csv`) -> 100% held-out on EVEN `chr22`!
  - Published `Roulette v5.2` base-resolution rates (`22_rate_v5.2_TFBS_correction_all.tsv.gz`,
    7-mer + chromatin/epigenetics + TFBS + CpG methylation) on `GRCh38` `chr22`.
  - Real rare human germline variants from 1000 Genomes 30x NYGC `chr22` (`PASS`, biallelic SNV,
    `AN >= 5000`, rare `AC <= 2`, non-RepeatMasker unique uppercase `ACGT` `+-10 bp`, `L=20`)
    vs 1:3 callable non-polymorphic `chr22` controls from the exact same `Roulette` domain.
  - Spatial 50/50 split on `chr22` (proximal half for 2-param case-control prior Platt calibration ->
    distal half strictly held out for predictive metrics, null gates, and WEFT residual audits).
  - Audits `C>T` (All, CpG, non-CpG), `A>G`, `C>A`, `C>G`, `A>T`, `A>C` across `Null_Const`,
    `Baymer_3mer`, `Baymer_5mer`, `Baymer_7mer`, `Baymer_9mer`, and `Roulette_v5.2` (`L=20`,
    `64` p-quantile strata, `--score-input`, `R=1000`).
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
from scipy.optimize import minimize
from scipy.special import expit, logit
from scipy.stats import rankdata

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

from weft_cli import run_continuous_cli

GERM_DIR = REPO_ROOT / "data" / "germline"
BAYMER_ODD_CSV = (
    GERM_DIR
    / "AdamsEA_Bayer_model_data"
    / "NFE_min_ac_2"
    / "ODD.nfe_min_ac_2.nc_accessibility_mask.summary_json_converted.csv"
)
ROULETTE_GZ = GERM_DIR / "roulette_chr22.tsv.gz"
VCF_1000G_GZ = GERM_DIR / "1000g_30x_chr22.annotated.vcf.gz"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
CACHE_TSV = GERM_DIR / "chr22_a3_bench.tsv.gz"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "a3_germline"

OFFSETS_20 = list(range(-10, 0)) + list(range(1, 11))
COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
COMP_BASE = {"A": "T", "C": "G", "G": "C", "T": "A"}
MUT_TYPES = ["C>T", "A>G", "C>A", "C>G", "A>T", "A>C"]


def revcomp(s: str) -> str:
    return s[::-1].translate(COMP_TRANS)


def load_chr22_hg38() -> str:
    t0 = time.time()
    chunks: list[bytes] = []
    in_c22 = False
    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw in proc.stdout:
        if raw.startswith(b">"):
            if in_c22:
                break
            name = raw[1:].split()[0].decode("ascii")
            if name == "chr22":
                in_c22 = True
            continue
        if in_c22:
            chunks.append(raw.rstrip(b"\r\n"))
    proc.terminate()
    proc.wait()
    seq = b"".join(chunks).decode("ascii")
    print(f"Loaded chr22 ({len(seq):,} bp) from hg38.fa.gz in {time.time()-t0:.1f}s", flush=True)
    return seq


def load_baymer_odd_tables() -> dict[int, dict[str, float]]:
    t0 = time.time()
    df = pd.read_csv(BAYMER_ODD_CSV, usecols=["mer_size", "context_mutation", "p"])
    tables: dict[int, dict[str, float]] = {}
    for k in (3, 5, 7, 9):
        sub = df[df["mer_size"] == k]
        tables[k] = dict(zip(sub["context_mutation"], sub["p"].astype(float)))
    print(
        f"Loaded published ODD-chrom Baymer tables in {time.time()-t0:.1f}s: "
        + ", ".join(f"{k}-mer={len(tables[k]):,}" for k in (3, 5, 7, 9)),
        flush=True,
    )
    return tables


def parse_1000g_chr22() -> tuple[dict[tuple[int, str, str], int], set[int]]:
    """Parse 1000G 30x NYGC chr22 PASS biallelic SNVs: rare (AC<=2, AN>=5000) & all polymorphic positions."""
    t0 = time.time()
    rare_snvs: dict[tuple[int, str, str], int] = {}
    all_poly_pos: set[int] = set()
    n_pass_snv = 0
    n_ac1 = 0

    proc = subprocess.Popen(["gzip", "-dc", str(VCF_1000G_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for line in proc.stdout:
        if line.startswith("#"):
            continue
        p = line.split("\t", 8)
        if p[6] != "PASS":
            continue
        pos = int(p[1])
        ref, alt = p[3], p[4]
        all_poly_pos.add(pos)
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
            continue
        n_pass_snv += 1
        info = p[7]
        # Fast parse AC= and AN= at start of INFO field
        ac = -1
        an = -1
        for tok in info.split(";", 4):
            if tok.startswith("AC="):
                v = tok[3:]
                if "," in v:
                    ac = -1
                    break
                ac = int(v)
            elif tok.startswith("AN="):
                an = int(tok[3:])
            if ac >= 0 and an >= 0:
                break
        if an >= 5000 and 1 <= ac <= 2:
            rare_snvs[(pos, ref, alt)] = ac
            if ac == 1:
                n_ac1 += 1
    proc.wait()
    print(
        f"Parsed 1000G 30x chr22 in {time.time()-t0:.1f}s: {n_pass_snv:,} PASS biallelic SNVs | "
        f"{len(rare_snvs):,} rare (AC<=2, AN>=5000; {n_ac1:,} AC=1) | {len(all_poly_pos):,} polymorphic sites",
        flush=True,
    )
    return rare_snvs, all_poly_pos


def build_chr22_benchmark(force: bool = False) -> pd.DataFrame:
    if not force and CACHE_TSV.exists():
        print(f"Loaded cached chr22 A3 benchmark from {CACHE_TSV}", flush=True)
        return pd.read_csv(CACHE_TSV, sep="\t")

    t0 = time.time()
    chr22 = load_chr22_hg38()
    baymer = load_baymer_odd_tables()
    rare_snvs, all_poly_pos = parse_1000g_chr22()

    # Single streaming pass over Roulette chr22 TSV:
    # Keep all rare SNVs (y=1) + deterministic ~3x non-polymorphic callable controls (y=0) per mut_type!
    # Restrict strictly to non-RepeatMasker uppercase ACGT +-10bp windows!
    rng = np.random.default_rng(20261129)
    fg_rows: list[tuple] = []
    bg_rows_by_type: dict[str, list[tuple]] = {m: [] for m in MUT_TYPES}
    # Expected ~17M unique uppercase bases -> ~1.7% thinning (~300k/type) then exact 3x downsample per type
    bg_keep_prob = 0.025
    n_total = 0
    n_ref_match = 0
    n_uniq_acgt = 0
    upper_acgt = {"A", "C", "G", "T"}

    proc = subprocess.Popen(["gzip", "-dc", str(ROULETTE_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    chr_len = len(chr22)
    for line in proc.stdout:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 5:
            continue
        pos = int(p[1])
        ref, alt = p[2], p[3]
        n_total += 1
        idx0 = pos - 1
        if idx0 < 12 or idx0 >= chr_len - 12:
            continue
        w21 = chr22[idx0 - 10 : idx0 + 11]
        # Strict uppercase ACGT check (excludes RepeatMasker lowercase repeats + N)
        if w21[10] != ref:
            if w21[10].upper() == ref:
                n_ref_match += 1
            continue
        n_ref_match += 1
        if not (set(w21) <= upper_acgt):
            continue
        n_uniq_acgt += 1

        is_fg = (pos, ref, alt) in rare_snvs
        if not is_fg:
            if pos in all_poly_pos:
                continue
            if rng.random() >= bg_keep_prob:
                continue

        mr = float(p[4])
        # Fold to Baymer canonical central base (A or C)
        if ref in ("A", "C"):
            c_w21 = w21
            c_alt = alt
            mtype = f"{ref}>{alt}"
        else:
            c_w21 = revcomp(w21)
            c_alt = COMP_BASE[alt]
            mtype = f"{COMP_BASE[ref]}>{c_alt}"

        seq20 = c_w21[:10] + c_w21[11:]  # offsets -10..-1, +1..+10 (center dropped)
        b3 = baymer[3][f"{c_w21[9:12]}>{c_alt}"]
        b5 = baymer[5][f"{c_w21[8:13]}>{c_alt}"]
        b7 = baymer[7][f"{c_w21[7:14]}>{c_alt}"]
        b9 = baymer[9][f"{c_w21[6:15]}>{c_alt}"]
        is_cpg = 1 if (mtype == "C>T" and c_w21[11] == "G") else 0
        ac = rare_snvs.get((pos, ref, alt), 0) if is_fg else 0
        rec = (pos, mtype, is_cpg, 1 if is_fg else 0, ac, seq20, b3, b5, b7, b9, mr)
        if is_fg:
            fg_rows.append(rec)
        else:
            bg_rows_by_type[mtype].append(rec)
    proc.wait()

    # Exact 1:3 matching of background controls per mutation type
    fg_df = pd.DataFrame(
        fg_rows,
        columns=["pos", "mut_type", "is_cpg", "y", "ac", "seq20", "baymer3", "baymer5", "baymer7", "baymer9", "roulette_mr"],
    )
    bg_parts = []
    for m in MUT_TYPES:
        n_fg = int((fg_df["mut_type"] == m).sum())
        pool = bg_rows_by_type[m]
        n_need = min(len(pool), 3 * n_fg)
        picks = np.sort(rng.choice(len(pool), size=n_need, replace=False))
        bg_parts.append(
            pd.DataFrame(
                [pool[i] for i in picks],
                columns=["pos", "mut_type", "is_cpg", "y", "ac", "seq20", "baymer3", "baymer5", "baymer7", "baymer9", "roulette_mr"],
            )
        )
    df = pd.concat([fg_df] + bg_parts, ignore_index=True)
    df.sort_values(["mut_type", "pos"], inplace=True, ignore_index=True)
    df.to_csv(CACHE_TSV, sep="\t", index=False)
    print(
        f"Built chr22 A3 germline benchmark in {time.time()-t0:.1f}s (Roulette rows={n_total:,}, "
        f"ref_match={100.0*n_ref_match/max(n_total,1):.2f}%, unique_nonrepeat={n_uniq_acgt:,}):\n"
        f"  Total rows: {len(df):,} ({int((df.y==1).sum()):,} rare AC<=2 SNVs + {int((df.y==0).sum()):,} 1:3 callable controls)",
        flush=True,
    )
    for m in MUT_TYPES:
        sub = df[df["mut_type"] == m]
        print(f"    {m}: fg={int((sub.y==1).sum()):6,d} (AC=1: {int(((sub.y==1)&(sub.ac==1)).sum()):6,d}), bg={int((sub.y==0).sum()):6,d}")
    return df


def make_quant_strata(vals: np.ndarray, n_bins: int = 64) -> np.ndarray:
    edges = np.quantile(vals, np.linspace(0.0, 1.0, n_bins + 1))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    return np.searchsorted(edges[1:-1], vals, side="right").astype(np.int32)


def fit_platt_2param(x_tr: np.ndarray, y_tr: np.ndarray, x_te: np.ndarray) -> tuple[np.ndarray, float, float]:
    mu, sd = float(np.mean(x_tr)), max(float(np.std(x_tr)), 1e-6)
    z_tr = (x_tr - mu) / sd
    z_te = (x_te - mu) / sd

    def nll_grad(th: np.ndarray):
        a, b = th[0], th[1]
        eta = np.clip(a + b * z_tr, -25.0, 25.0)
        p = expit(eta)
        loss = float(np.mean(np.logaddexp(0.0, eta) - y_tr * eta)) + 1e-6 * (b * b)
        diff = (p - y_tr) / len(y_tr)
        return loss, np.array([float(np.sum(diff)), float(np.sum(diff * z_tr)) + 2e-6 * b], dtype=np.float64)

    res = minimize(nll_grad, np.array([0.0, 1.0]), jac=True, method="L-BFGS-B")
    a, b = float(res.x[0]), float(res.x[1])
    p_te = np.clip(expit(a + b * z_te), 1e-4, 1.0 - 1e-4)
    return p_te, a, b


def binary_metrics(y: np.ndarray, score: np.ndarray, p_cal: np.ndarray) -> dict:
    y = y.astype(np.int64)
    n_pos = int(np.sum(y == 1))
    n_neg = int(np.sum(y == 0))
    ranks = rankdata(score)
    auroc = float((np.sum(ranks[y == 1]) - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))
    p = np.clip(p_cal, 1e-6, 1.0 - 1e-6)
    ll = float(-np.mean(y * np.log(p) + (1 - y) * np.log(1.0 - p)))
    return {"auroc": round(auroc, 5), "logloss": round(ll, 5)}


def run_null_gate(label: str, seqs: list[str], p_true: np.ndarray, n_reps: int = 20, seed0: int = 91000) -> dict:
    p_c = np.clip(p_true, 1e-4, 1.0 - 1e-4)
    p_bad = np.clip(expit(0.60 * logit(p_c) + 0.40), 1e-4, 1.0 - 1e-4)
    w_bad = p_bad * (1.0 - p_bad)
    st_bad = make_quant_strata(p_bad, n_bins=64)
    rng = np.random.default_rng(seed0)
    fp1 = fp2 = 0
    q1l, q2l = [], []
    for rep in range(n_reps):
        y_sim = (rng.random(len(p_true)) < p_true).astype(np.float64)
        rs = run_continuous_cli(
            seqs, y_sim - p_bad, strata=st_bad, weights=w_bad, score_input=True,
            max_order=2, n_perm=500, seed=seed0 + rep, offsets=OFFSETS_20,
        )
        s = rs["summary"]
        fp1 += int(s["sig_005_o1"] > 0)
        fp2 += int(s["sig_005_o2"] > 0)
        q1l.append(s["perm_max_o1_q80"])
        q2l.append(s["perm_max_o2_q80"])
    mq1, mq2 = float(np.median(q1l)), float(np.median(q2l))
    print(f"  [{label:20s}] Miscalibrated-link null ({n_reps} reps): FWER o1={fp1}/{n_reps}, o2={fp2}/{n_reps} | med q80=({mq1:.2f}, {mq2:.2f})", flush=True)
    assert fp1 <= 3 and fp2 <= 3, f"Null gate FAILED on {label}: o1={fp1}, o2={fp2}"
    return {"fwer_o1": fp1, "fwer_o2": fp2, "med_q80_o1": round(mq1, 3), "med_q80_o2": round(mq2, 3)}


def audit_class(label: str, sub: pd.DataFrame, seed_base: int, run_gates: bool = False) -> dict:
    # Strict spatial 50/50 split on chr22: proximal half calibrates 2-param Platt prior -> distal half audited!
    med_pos = float(np.median(sub["pos"].to_numpy()))
    tr = sub[sub["pos"] <= med_pos].reset_index(drop=True)
    te = sub[sub["pos"] > med_pos].reset_index(drop=True)
    y_tr = tr["y"].to_numpy(dtype=np.float64)
    y_te = te["y"].to_numpy(dtype=np.float64)
    seqs_te = te["seq20"].astype(str).tolist()
    print(f"\n--- {label} (proximal cal n={len(tr):,} -> distal strict audit n={len(te):,}, fg={int(y_te.sum()):,}) ---", flush=True)

    models = [
        ("Null_Const", None),
        ("Baymer_3mer", "baymer3"),
        ("Baymer_5mer", "baymer5"),
        ("Baymer_7mer", "baymer7"),
        ("Baymer_9mer", "baymer9"),
        ("Roulette_v5.2", "roulette_mr"),
    ]

    p_map: dict[str, np.ndarray] = {}
    metrics_map: dict[str, dict] = {}
    p0 = float(y_tr.mean())
    for mname, col in models:
        if col is None:
            p_te = np.full(len(te), p0, dtype=np.float64)
            sc_te = p_te
        else:
            x_tr = np.log(np.clip(tr[col].to_numpy(dtype=np.float64), 1e-7, None))
            x_te = np.log(np.clip(te[col].to_numpy(dtype=np.float64), 1e-7, None))
            p_te, _, _ = fit_platt_2param(x_tr, y_tr, x_te)
            sc_te = x_te
        p_map[mname] = p_te
        metrics_map[mname] = binary_metrics(y_te, sc_te, p_te)

    null_gates = {}
    if run_gates:
        null_gates["Baymer_9mer"] = run_null_gate(f"{label}_Baymer9", seqs_te, p_map["Baymer_9mer"], n_reps=20, seed0=seed_base)
        null_gates["Roulette_v5.2"] = run_null_gate(f"{label}_Roulette", seqs_te, p_map["Roulette_v5.2"], n_reps=20, seed0=seed_base + 100)

    ll_null = metrics_map["Null_Const"]["logloss"]
    audits = {}
    for m_idx, (mname, _) in enumerate(models):
        p_hat = p_map[mname]
        st = None if mname == "Null_Const" else make_quant_strata(p_hat, n_bins=64)
        rs = run_continuous_cli(
            seqs_te, y_te - p_hat, strata=st, weights=p_hat * (1.0 - p_hat), score_input=True,
            max_order=2, n_perm=1000, seed=seed_base + 500 + m_idx, offsets=OFFSETS_20,
        )
        s = rs["summary"]
        o1 = rs["order1"].sort_values("f1", ascending=False)
        o2 = rs["order2"].sort_values("f2", ascending=False)
        o1_sig = o1[o1["p_adj_minp"] <= 0.05]
        o2_sig = o2[o2["p_adj_minp"] <= 0.05]

        # Horizon breakdown: inside +-3bp (7-mer), at +-4bp (9-mer ring), distal +-5..10bp
        o1_in3 = int((o1_sig["offset"].abs() <= 3).sum())
        o1_at4 = int((o1_sig["offset"].abs() == 4).sum())
        o1_gt4 = int((o1_sig["offset"].abs() > 4).sum())
        o2_in3 = int(((o2_sig["off1"].abs() <= 3) & (o2_sig["off2"].abs() <= 3)).sum())
        o2_in4 = int(((o2_sig["off1"].abs() <= 4) & (o2_sig["off2"].abs() <= 4)).sum()) - o2_in3
        o2_gt4 = int(((o2_sig["off1"].abs() > 4) | (o2_sig["off2"].abs() > 4)).sum())

        dll = round(ll_null - metrics_map[mname]["logloss"], 5)
        entry = {
            "auroc": metrics_map[mname]["auroc"],
            "logloss": metrics_map[mname]["logloss"],
            "delta_ll_vs_null": dll,
            "sig_o1": int(s["sig_005_o1"]),
            "sig_o2": int(s["sig_005_o2"]),
            "o1_rings_3_4_gt4": [o1_in3, o1_at4, o1_gt4],
            "o2_rings_3_4_gt4": [o2_in3, o2_in4, o2_gt4],
            "max_F1": round(float(o1["f1"].max()), 2),
            "max_F2": round(float(o2["f2"].max()), 2),
            "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
            "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
            "top_o1": [f"{int(r.offset)}({r.f1:.1f})" for r in o1_sig.head(6).itertuples()],
            "top_o2": [f"({int(r.off1)},{int(r.off2)})[{r.f2:.1f}]" for r in o2_sig.head(6).itertuples()],
        }
        audits[mname] = entry
        print(
            f"  {mname:14s}: AUROC={entry['auroc']:.5f} | dLL={dll:+.5f} | "
            f"o1={entry['sig_o1']:2d}/20 (<=3:{o1_in3}, 4:{o1_at4}, >4:{o1_gt4}; maxF={entry['max_F1']:6.1f}, q80={entry['q80_o1']:.2f}) | "
            f"o2={entry['sig_o2']:3d}/190 (<=3:{o2_in3}, 4:{o2_in4}, >4:{o2_gt4}; maxF={entry['max_F2']:5.1f}, q80={entry['q80_o2']:.2f})",
            flush=True,
        )
        if mname in ("Baymer_9mer", "Roulette_v5.2") and (entry["sig_o1"] > 0 or entry["sig_o2"] > 0):
            if entry["top_o1"]:
                print(f"      -> {mname} sig o1: {', '.join(entry['top_o1'])}")
            if entry["top_o2"]:
                print(f"      -> {mname} sig o2: {', '.join(entry['top_o2'])}")

    return {
        "n_cal": int(len(tr)),
        "n_audit": int(len(te)),
        "n_audit_fg": int(y_te.sum()),
        "null_gates": null_gates,
        "audits": audits,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--force-rebuild", action="store_true")
    args = parser.parse_args()

    t0 = time.time()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    df = build_chr22_benchmark(force=args.force_rebuild)

    results = {}
    classes = [
        ("C>T_all", df[df["mut_type"] == "C>T"], 91000, True),
        ("C>T_CpG", df[(df["mut_type"] == "C>T") & (df["is_cpg"] == 1)], 92000, False),
        ("C>T_nonCpG", df[(df["mut_type"] == "C>T") & (df["is_cpg"] == 0)], 93000, False),
        ("A>G", df[df["mut_type"] == "A>G"], 94000, True),
        ("C>A", df[df["mut_type"] == "C>A"], 95000, False),
        ("C>G", df[df["mut_type"] == "C>G"], 96000, False),
        ("A>T", df[df["mut_type"] == "A>T"], 97000, False),
        ("A>C", df[df["mut_type"] == "A>C"], 98000, False),
    ]
    for label, sub, sb, do_gate in classes:
        results[label] = audit_class(label, sub.reset_index(drop=True), seed_base=sb, run_gates=do_gate)

    out = {"elapsed_sec": round(time.time() - t0, 1), "classes": results}
    out_json = RES_DIR / "a3_summary.json"
    out_json.write_text(json.dumps(out, indent=2))
    print(f"\nDONE! Workstream A3 completed in {time.time()-t0:.1f}s -> {out_json}", flush=True)


if __name__ == "__main__":
    main()
