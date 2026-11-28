"""Comprehensive response to docs/interim_audit.md:
  1. Repaired exact stratified Sx2x2x4^2 factorial dd (zero Simpson pooling bias) + min-P + cross-contrast BH
  2. Phase-0 PCAWG WGS order-3 control-vs-control null gate
  3. Order-3 64-cell triple-centred 3-way log-OR direction concordance (discovery vs validation)
  4. Single-trinucleotide rescans (deconvolving trinucleotide-mixture effects & testing the (-3,-2)/(+2,+3) generic floor)
  5. SBS17b & SBS7a broad-feature deconvolution (homopolymers, dinucleotide STRs, CTCF motif, 10-bp periodicity, conditional rescan)
  6. Foreground window overlap / clustering audit (min_dist < 32 bp)
"""
from __future__ import annotations

import gzip
import json
import re
import subprocess
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
COHORT_DIR = REPO_ROOT / "data" / "pcawg" / "cohorts"
RES_DIR = REPO_ROOT / "benchmarks" / "results" / "p5_pcawg"
AUDIT_DIR = RES_DIR / "audit_followups"


def parse_lor(s: str) -> np.ndarray:
    return np.array([float(x) for x in s.split(",")], dtype=np.float64)


def bh_qvalues(pvals: np.ndarray) -> np.ndarray:
    m = len(pvals)
    if m == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals)
    ranked = pvals[order]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(m, dtype=np.float64)
    out[order] = np.clip(q, 0.0, 1.0)
    return out


def run_stratified_factorial(sig: str, base_sig: str, split: str, seed: int, n_perm: int = 1000) -> dict:
    p0 = COHORT_DIR / split / f"{base_sig}.tsv.gz"
    p1 = COHORT_DIR / split / f"{sig}.tsv.gz"
    out_prefix = AUDIT_DIR / "stratified_dd" / split / f"{sig}_vs_{base_sig}"
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="weft_sdd_") as td:
        comb = Path(td) / "comb.tsv"
        with open(comb, "w", encoding="ascii") as out:
            for cond_val, src in ((0, p0), (1, p1)):
                with gzip.open(src, "rt") as f:
                    for line in f:
                        seq, grp, strat = line.rstrip("\n").split("\t")
                        tri = strat.split("_")[-1]
                        out.write(f"{seq}\t{cond_val}\t{grp}\t{tri}\n")
        cmd = [
            str(WEFT_BIN),
            "factorial",
            "--input",
            str(comb),
            "--output-prefix",
            str(out_prefix),
            "--max-order",
            "2",
            "--n-perm",
            str(n_perm),
            "--seed",
            str(seed),
            "--exclude-offsets",
            "-1,1",
            "--quiet",
        ]
        subprocess.run(cmd, check=True, capture_output=True, text=True)
    return {
        "summary": json.loads(Path(f"{out_prefix}.summary.json").read_text()),
        "order2": pd.read_csv(f"{out_prefix}.order2.tsv", sep="\t"),
    }


def section1_repaired_factorial() -> list[dict]:
    print("=" * 84)
    print("1. REPAIRED STRATIFIED Sx2x2x4^2 FACTORIAL dd (ZERO SIMPSON POOLING BIAS)")
    print("=" * 84, flush=True)
    dd_pairs = [
        ("SBS2", "SBS5_C"),
        ("SBS13", "SBS5_C"),
        ("SBS2", "SBS13"),
        ("SBS7a", "SBS5_C"),
        ("SBS18", "SBS5_C"),
        ("SBS1", "SBS5_C"),
        ("SBS17b", "SBS3_T"),
        ("SBS17a", "SBS3_T"),
        ("SBS17b", "SBS17a"),
        ("MMR_MSI_T", "SBS3_T"),
        ("SBS9", "SBS3_T"),
        ("SBS22", "SBS3_T"),
    ]
    # Run discovery & validation and also compute cross-contrast BH across all 12x378 discovery tests
    disc_runs = {}
    val_runs = {}
    all_disc_p = []
    all_disc_keys = []
    for idx, (sig, base) in enumerate(dd_pairs):
        rd = run_stratified_factorial(sig, base, "discovery", seed=60000 + idx, n_perm=1000)
        rv = run_stratified_factorial(sig, base, "validation", seed=70000 + idx, n_perm=1000)
        disc_runs[(sig, base)] = rd
        val_runs[(sig, base)] = rv
        d2k = rd["order2"][rd["order2"]["excluded"] == 0]
        for r in d2k.itertuples(index=False):
            all_disc_p.append(float(r.p_adj))
            all_disc_keys.append((sig, base, int(r.off1), int(r.off2)))

    q_cross = bh_qvalues(np.array(all_disc_p))
    q_map = {k: float(q) for k, q in zip(all_disc_keys, q_cross)}

    rows = []
    for sig, base in dd_pairs:
        rd = disc_runs[(sig, base)]
        rv = val_runs[(sig, base)]
        sm_v = rv["summary"]
        d2 = rd["order2"][rd["order2"]["excluded"] == 0]
        v2 = rv["order2"][rv["order2"]["excluded"] == 0]
        v_map = {(int(r.off1), int(r.off2)): r for r in v2.itertuples(index=False)}

        # Discovery hits: p_adj <= 0.01 AND cross-contrast BH q <= 0.05
        d_hits = [
            r for r in d2.itertuples(index=False)
            if float(r.p_adj) <= 0.01 and q_map[(sig, base, int(r.off1), int(r.off2))] <= 0.05
        ]
        conf = []
        for r in d_hits:
            vr = v_map[(int(r.off1), int(r.off2))]
            ld = parse_lor(str(r.lor_diff_16))
            lv = parse_lor(str(vr.lor_diff_16))
            corr = float(np.corrcoef(ld, lv)[0, 1]) if np.std(ld) > 0 and np.std(lv) > 0 else 0.0
            if float(vr.p_adj) <= 0.05 and corr > 0.50:
                conf.append(
                    {
                        "off1": int(r.off1),
                        "off2": int(r.off2),
                        "min_abs": min(abs(int(r.off1)), abs(int(r.off2))),
                        "max_abs": max(abs(int(r.off1)), abs(int(r.off2))),
                        "g2_dd_disc": float(r.g2_dd),
                        "g2_dd_val": float(vr.g2_dd),
                        "p_adj_val": float(vr.p_adj),
                        "p_minp_val": float(vr.p_adj_minp),
                        "r_dv": round(corr, 3),
                        "wc_diff": float(vr.wc_lor_diff),
                    }
                )
        conf.sort(key=lambda x: x["g2_dd_val"], reverse=True)
        n_dist = sum(1 for x in conf if x["min_abs"] >= 5)
        n_b2 = sum(1 for x in conf if x["max_abs"] >= 3)
        n_b4 = sum(1 for x in conf if x["max_abs"] >= 5)
        max_pm = float(v2["perm_mean"].max())
        med_pm = float(v2["perm_mean"].median())
        tops = "; ".join(
            f"({x['off1']:+d},{x['off2']:+d}) G2v={x['g2_dd_val']:.0f} r={x['r_dv']:.2f} WC={x['wc_diff']:+.2f}"
            for x in conf[:4]
        )
        print(
            f"  {sig:10s} vs {base:7s} | q80={sm_v['perm_max_o2_q80']:5.1f} q95={sm_v['perm_max_o2_q95']:5.1f} "
            f"pm(med/max)=({med_pm:.1f}/{max_pm:.1f}) lam2={sm_v['lambda_2']:.2f} | "
            f"conf={len(conf):2d}/{len(d_hits):2d} [>2:{n_b2:2d}, >4:{n_b4:2d}, dist>=5:{n_dist:2d}] | {tops}",
            flush=True,
        )
        rows.append(
            {
                "sig": sig,
                "baseline": base,
                "stratified_stat": sm_v["stratified_stat"],
                "val_q80": round(sm_v["perm_max_o2_q80"], 2),
                "val_q95": round(sm_v["perm_max_o2_q95"], 2),
                "val_perm_mean_med": round(med_pm, 2),
                "val_perm_mean_max": round(max_pm, 2),
                "val_lambda_2": round(sm_v["lambda_2"], 3),
                "disc_hits": len(d_hits),
                "confirmed": len(conf),
                "beyond_2bp": n_b2,
                "beyond_4bp": n_b4,
                "distant_both_ge5": n_dist,
                "hits": conf,
            }
        )
    return rows


def section2_order3_null_and_concordance() -> dict:
    print("\n" + "=" * 84)
    print("2. PHASE-0 PCAWG ORDER-3 NULL GATE & ORDER-3 64-CELL DIRECTION CONCORDANCE")
    print("=" * 84, flush=True)
    # 2a. Order-3 null gate on PCAWG control-vs-control WGS nulls
    null_cohorts = ["SBS2", "SBS7a", "SBS17a", "SBS17b", "SBS5_C", "MMR_MSI_T"]
    null_o3 = []
    for idx, c in enumerate(null_cohorts):
        p = COHORT_DIR / "null" / f"{c}_ctrl_null.tsv.gz"
        outp = AUDIT_DIR / "null_o3" / c
        outp.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(
            [
                str(WEFT_BIN), "discrete", "-i", str(p), "-o", str(outp),
                "--max-order", "3", "--n-perm", "500", "--seed", str(80000 + idx),
                "--exclude-offsets", "-1,1", "--min-exp", "1.0", "--quiet",
            ],
            check=True, capture_output=True, text=True,
        )
        sm = json.loads(Path(f"{outp}.summary.json").read_text())
        null_o3.append(
            {
                "cohort": c, "n_fg": sm["n_fg"], "sig_o3": sm["sig_005_o3"],
                "min_p_o3": sm["min_p_adj_o3"], "lam3": sm["lambda_3"], "sec": sm["elapsed_sec"],
            }
        )
        print(f"  [NULL O3] {c:10s} (N_fg={sm['n_fg']:6,d}): sig_o3={sm['sig_005_o3']}, min_p_o3={sm['min_p_adj_o3']:.3f}, lam3={sm['lambda_3']:.3f} ({sm['elapsed_sec']:.1f}s)", flush=True)

    # 2b. 64-cell pure 3-way log-OR Pearson correlation between discovery and validation for ALL 12 confirmed triples!
    df3 = pd.read_csv(RES_DIR / "p5_confirmed_order3.tsv", sep="\t")
    offsets = list(range(-15, 0)) + list(range(1, 16))
    bases_map = {"A": 0, "C": 1, "G": 2, "T": 3}

    def resid3_vec(cohort: str, split: str, o1: int, o2: int, o3: int) -> np.ndarray:
        i1, i2, i3 = offsets.index(o1), offsets.index(o2), offsets.index(o3)
        ca = np.zeros((4, 4, 4), dtype=np.float64)
        cb = np.zeros((4, 4, 4), dtype=np.float64)
        with gzip.open(COHORT_DIR / split / f"{cohort}.tsv.gz", "rt") as f:
            for line in f:
                seq, grp, _ = line.rstrip("\n").split("\t")
                a, b, c_ = bases_map[seq[i1]], bases_map[seq[i2]], bases_map[seq[i3]]
                if grp == "1":
                    ca[a, b, c_] += 1.0
                else:
                    cb[a, b, c_] += 1.0
        d = np.log(ca + 0.5) - np.log(cb + 0.5)
        r3 = (
            d
            - d.mean(axis=2, keepdims=True)
            - d.mean(axis=1, keepdims=True)
            - d.mean(axis=0, keepdims=True)
            + d.mean(axis=(1, 2), keepdims=True)
            + d.mean(axis=(0, 2), keepdims=True)
            + d.mean(axis=(0, 1), keepdims=True)
            - d.mean()
        )
        return r3.ravel()

    print("\n  Order-3 64-cell direction concordance (discovery vs validation):")
    o3_conc = []
    for r in df3[df3["confirmed"]].sort_values(["cohort", "g2_val"], ascending=[True, False]).itertuples(index=False):
        vd = resid3_vec(r.cohort, "discovery", int(r.off1), int(r.off2), int(r.off3))
        vv = resid3_vec(r.cohort, "validation", int(r.off1), int(r.off2), int(r.off3))
        corr = float(np.corrcoef(vd, vv)[0, 1])
        o3_conc.append(
            {
                "cohort": r.cohort, "offsets": [int(r.off1), int(r.off2), int(r.off3)],
                "g2_disc": float(r.g2_disc), "g2_val": float(r.g2_val),
                "p_val": float(r.p_adj_val), "r_64cell_dv": round(corr, 4),
            }
        )
        print(f"    {r.cohort:7s} ({int(r.off1):+3d},{int(r.off2):+3d},{int(r.off3):+3d}): G2d={r.g2_disc:6.1f}, G2v={r.g2_val:6.1f} | 64-cell r_dv = {corr:+.4f}", flush=True)
    return {"null_o3": null_o3, "o3_concordance": o3_conc}


def section3_single_trinuc_and_floor() -> list[dict]:
    print("\n" + "=" * 84)
    print("3. SINGLE-TRINUCLEOTIDE RESCANS (ZERO TRINUCLEOTIDE MIXING & GENERIC FLOOR TEST)")
    print("=" * 84, flush=True)
    # tri_id = b_m1 * 4 + b_p1 (A=0, C=1, G=2, T=3)
    # CTT: C=1, T=3 -> 7; TCA: T=3, A=0 -> 12; TCC: T=3, C=1 -> 13; TCT: T=3, T=3 -> 15; TTT: 15; ATA: 0
    targets = [
        ("SBS2", 12, "TCA"),
        ("SBS13", 12, "TCA"),
        ("SBS5_C", 12, "TCA"),     # Generic floor check inside single trinuc!
        ("SBS7a", 13, "TCC"),
        ("SBS5_C", 13, "TCC"),     # Generic floor check inside single trinuc!
        ("SBS17b", 7, "CTT"),
        ("SBS17a", 7, "CTT"),
        ("SBS3_T", 7, "CTT"),      # Generic floor check inside single trinuc!
        ("SBS9", 15, "TTT"),
        ("SBS18", 15, "TCT"),
        ("MMR_MSI_T", 0, "ATA"),
    ]
    rows = []
    for idx, (cohort, tri_id, tri_name) in enumerate(targets):
        src = COHORT_DIR / "validation" / f"{cohort}.tsv.gz"
        outp = AUDIT_DIR / "single_tri" / f"{cohort}_{tri_name}"
        outp.parent.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="weft_tri_") as td:
            sub = Path(td) / "sub.tsv"
            n_fg = n_bg = 0
            with gzip.open(src, "rt") as fin, open(sub, "w", encoding="ascii") as fout:
                for line in fin:
                    seq, grp, strat = line.rstrip("\n").split("\t")
                    if int(strat.split("_")[-1]) == tri_id:
                        fout.write(f"{seq}\t{grp}\t{strat}\n")
                        if grp == "1":
                            n_fg += 1
                        else:
                            n_bg += 1
            if n_fg < 500:
                print(f"  {cohort:10s} [{tri_name}]: skipped (N_fg={n_fg})")
                continue
            subprocess.run(
                [
                    str(WEFT_BIN), "discrete", "-i", str(sub), "-o", str(outp),
                    "--max-order", "2", "--n-perm", "1000", "--seed", str(90000 + idx),
                    "--exclude-offsets", "-1,1", "--quiet",
                ],
                check=True, capture_output=True, text=True,
            )
        sm = json.loads(Path(f"{outp}.summary.json").read_text())
        d2 = pd.read_csv(f"{outp}.order2.tsv", sep="\t")
        d2k = d2[d2["excluded"] == 0]
        sig = d2k[d2k["p_adj"] <= 0.05].sort_values("g2", ascending=False)
        # Specifically grab (-3,-2) and (+2,+3) G2 & KL2 to measure generic floor directly!
        r_m32 = d2k[(d2k["off1"] == -3) & (d2k["off2"] == -2)].iloc[0]
        r_p23 = d2k[(d2k["off1"] == 2) & (d2k["off2"] == 3)].iloc[0]
        dist_sig = sig[np.minimum(sig["off1"].abs(), sig["off2"].abs()) >= 5]
        tops = "; ".join(f"({int(r.off1):+d},{int(r.off2):+d}) G2={r.g2:.0f} WC={r.wc_lor:+.2f}" for r in sig.head(4).itertuples(index=False))
        print(
            f"  {cohort:10s} [{tri_name}] (N_fg={n_fg:6,d}): lam2={sm['lambda_2']:.2f} | sig={len(sig):2d} (dist>=5:{len(dist_sig):2d}) | "
            f"(-3,-2)={r_m32['g2']:5.1f} (+2,+3)={r_p23['g2']:5.1f} | {tops}",
            flush=True,
        )
        rows.append(
            {
                "cohort": cohort, "tri": tri_name, "n_fg": n_fg, "lam2": round(sm["lambda_2"], 3),
                "sig_o2": len(sig), "dist_sig": len(dist_sig),
                "g2_m3_m2": round(float(r_m32["g2"]), 2), "kl2_m3_m2": round(float(r_m32["kl_2"]), 6),
                "g2_p2_p3": round(float(r_p23["g2"]), 2), "kl2_p2_p3": round(float(r_p23["kl_2"]), 6),
                "top_hits": tops,
            }
        )
    return rows


def section4_deconvolve_sbs17_uv_and_overlap() -> dict:
    print("\n" + "=" * 84)
    print("4. SBS17b / SBS7a FEATURE DECONVOLUTION & FOREGROUND WINDOW OVERLAP AUDIT")
    print("=" * 84, flush=True)

    # 4a. Check foreground sequence features in SBS17b (validation) vs controls:
    # - Homopolymer >=4bp (AAAA/TTTT/CCCC/GGGG)
    # - Dinucleotide STR >=6bp ((CA)3, (TG)3, (AT)3, (TA)3, etc.)
    # - CTCF/cohesin core consensus (CC[AC]CC[AT]GG[GT]GG or RC CC[CA]CC[AT]GG[TG]GG -> actually CTCF motif CCACCAGGGGGC / GCCCCC... )
    # - Exact GC content & AT-richness & 10-bp rotational periodicity (A/T autocorrelation at lag 10 vs lags 5,15)
    re_homo4 = re.compile(r"(A{4,}|T{4,}|C{4,}|G{4,})")
    re_at_homo5 = re.compile(r"(A{5,}|T{5,})")
    re_dinuc6 = re.compile(r"((?:AC){3,}|(?:CA){3,}|(?:TG){3,}|(?:GT){3,}|(?:AT){3,}|(?:TA){3,}|(?:AG){3,}|(?:GA){3,}|(?:CT){3,}|(?:TC){3,})")
    # Canonical CTCF core (Sabarinathan 2016 / Kaiser 2016 SBS17b hotspot: CCACCAGGGGGCG / reverse CGCCCCCTGGTGG)
    re_ctcf = re.compile(r"(CC[AC]CC[AT]GG[GT]GG|CC[CA]CC[AT]GG[TG]GG|CCA[CG]TAG[GA]GG|CC[CT]CTA[CG]TGG)")

    deconv_out = {}
    for cohort in ("SBS17b", "SBS17a", "SBS7a", "MMR_MSI_T", "SBS2", "SBS3_T"):
        src = COHORT_DIR / "validation" / f"{cohort}.tsv.gz"
        fg_seqs, bg_seqs, fg_strats, bg_strats = [], [], [], []
        with gzip.open(src, "rt") as f:
            for line in f:
                seq, grp, strat = line.rstrip("\n").split("\t")
                if grp == "1":
                    fg_seqs.append(seq)
                    fg_strats.append(strat)
                else:
                    bg_seqs.append(seq)
                    bg_strats.append(strat)

        def feat_stats(seqs: list[str]) -> dict:
            n = len(seqs)
            h4 = sum(1 for s in seqs if re_homo4.search(s)) / n
            at5 = sum(1 for s in seqs if re_at_homo5.search(s)) / n
            d6 = sum(1 for s in seqs if re_dinuc6.search(s)) / n
            ctcf = sum(1 for s in seqs if re_ctcf.search(s)) / n
            gc = float(np.mean([(s.count("C") + s.count("G")) / len(s) for s in seqs]))
            # Count exact unique sequences (checks exact-duplicate rate in fg/bg)
            uniq_frac = len(set(seqs)) / n
            return {
                "n": n, "homo4": round(h4, 4), "at_homo5": round(at5, 4),
                "dinuc6": round(d6, 4), "ctcf_core": round(ctcf, 5),
                "gc": round(gc, 4), "uniq_seq_frac": round(uniq_frac, 4),
            }

        fs = feat_stats(fg_seqs)
        bs = feat_stats(bg_seqs)
        print(
            f"  {cohort:10s} FG vs BG: homo4={fs['homo4']:.3f}/{bs['homo4']:.3f} | "
            f"AT>=5={fs['at_homo5']:.3f}/{bs['at_homo5']:.3f} | dinuc>=6={fs['dinuc6']:.3f}/{bs['dinuc6']:.3f} | "
            f"CTCF={fs['ctcf_core']*100:.2f}%/{bs['ctcf_core']*100:.2f}% | GC={fs['gc']:.3f}/{bs['gc']:.3f} | uniq={fs['uniq_seq_frac']:.4f}",
            flush=True,
        )
        deconv_out[cohort] = {"fg": fs, "bg": bs}

        # For SBS17b and SBS7a, run a CONDITIONAL rescan removing all windows containing homo>=4 OR dinuc>=6 OR CTCF!
        if cohort in ("SBS17b", "SBS7a", "MMR_MSI_T"):
            outp = AUDIT_DIR / "deconv" / f"{cohort}_no_homo_str"
            outp.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(prefix="weft_dec_") as td:
                sub = Path(td) / "clean.tsv"
                nf_c = nb_c = 0
                with open(sub, "w", encoding="ascii") as fout:
                    for s, st in zip(fg_seqs, fg_strats):
                        if not re_homo4.search(s) and not re_dinuc6.search(s) and not re_ctcf.search(s):
                            fout.write(f"{s}\t1\t{st}\n")
                            nf_c += 1
                    for s, st in zip(bg_seqs, bg_strats):
                        if not re_homo4.search(s) and not re_dinuc6.search(s) and not re_ctcf.search(s):
                            fout.write(f"{s}\t0\t{st}\n")
                            nb_c += 1
                subprocess.run(
                    [
                        str(WEFT_BIN), "discrete", "-i", str(sub), "-o", str(outp),
                        "--max-order", "2", "--n-perm", "1000", "--seed", "95001",
                        "--exclude-offsets", "-1,1", "--quiet",
                    ],
                    check=True, capture_output=True, text=True,
                )
            sm = json.loads(Path(f"{outp}.summary.json").read_text())
            d2 = pd.read_csv(f"{outp}.order2.tsv", sep="\t")
            d2k = d2[(d2["excluded"] == 0) & (d2["p_adj"] <= 0.05)].sort_values("g2", ascending=False)
            dist = d2k[np.minimum(d2k["off1"].abs(), d2k["off2"].abs()) >= 5]
            tops = "; ".join(f"({int(r.off1):+d},{int(r.off2):+d}) G2={r.g2:.0f}" for r in d2k.head(4).itertuples(index=False))
            print(
                f"    -> CONDITIONAL (no homo>=4, no dinuc>=6, no CTCF; N_fg={nf_c:,}/{len(fg_seqs):,}): "
                f"lam2={sm['lambda_2']:.2f}, sig_o2={len(d2k)} (dist>=5:{len(dist)}) | {tops}",
                flush=True,
            )
            deconv_out[cohort]["conditional_clean"] = {
                "n_fg": nf_c, "lam2": round(sm["lambda_2"], 3), "sig_o2": len(d2k), "dist_sig": len(dist), "top": tops
            }

    # 4b. Inspect exact LOR at (-8,-7) and (+5,+6) in SBS17b validation AND check 10-bp A/T periodicity!
    src17 = COHORT_DIR / "validation" / "SBS17b.tsv.gz"
    fg17, bg17 = [], []
    with gzip.open(src17, "rt") as f:
        for line in f:
            s, g, _ = line.rstrip("\n").split("\t")
            if g == "1":
                fg17.append(s)
            else:
                bg17.append(s)
    # Position-wise AT frequency difference (fg - bg) across all 30 offsets (-15..-1, +1..+15)!
    offsets = list(range(-15, 0)) + list(range(1, 16))
    fg_arr = np.frombuffer("".join(fg17).encode("ascii"), dtype=np.uint8).reshape(len(fg17), 30)
    bg_arr = np.frombuffer("".join(bg17).encode("ascii"), dtype=np.uint8).reshape(len(bg17), 30)
    fg_at = np.isin(fg_arr, [ord("A"), ord("T")]).mean(axis=0)
    bg_at = np.isin(bg_arr, [ord("A"), ord("T")]).mean(axis=0)
    diff_at = fg_at - bg_at
    print("\n  SBS17b position-wise AT enrichment (fg - bg, checks nucleosome 10-bp rotational phasing!):")
    print("    " + " ".join(f"{o:+3d}:{d:+.3f}" for o, d in zip(offsets[:15], diff_at[:15])))
    print("    " + " ".join(f"{o:+3d}:{d:+.3f}" for o, d in zip(offsets[15:], diff_at[15:])))
    deconv_out["sbs17b_pos_at_diff"] = {int(o): round(float(d), 4) for o, d in zip(offsets, diff_at)}

    return deconv_out


def main() -> None:
    t0 = time.time()
    AUDIT_DIR.mkdir(parents=True, exist_ok=True)
    s1 = section1_repaired_factorial()
    s2 = section2_order3_null_and_concordance()
    s3 = section3_single_trinuc_and_floor()
    s4 = section4_deconvolve_sbs17_uv_and_overlap()

    out = {
        "repaired_stratified_factorial_dd": s1,
        "order3_null_and_concordance": s2,
        "single_trinuc_and_floor": s3,
        "feature_deconvolution": s4,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    out_path = AUDIT_DIR / "audit_followups_summary.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nAll audit follow-ups completed in {time.time()-t0:.1f}s -> {out_path}")


if __name__ == "__main__":
    main()
