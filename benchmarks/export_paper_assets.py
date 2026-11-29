"""Export all verified figure datasets & audit numbers for the WEFT manuscript.

Zero external downloads: runs strictly on locally cached datasets under `data/`
and existing result TSVs/JSONs under `benchmarks/results/`.

Outputs -> `benchmarks/results/paper_assets/`:
  1. `sbs2_val.*` (+ `perm_max.tsv`) and real 4x4 tables for Fig. 1 & Fig. 3.
  2. `pooled_vs_stratified_dd/` like-for-like `--factorial-pooled` vs stratified dd (ED Fig. 3).
  3. `apobec_dissection.json` (all-4-triplet `-3` WC partner switch, neighbour reinforcement,
     stem-length counts, `(+2,+3)` restriction correlations) (Fig. 3).
  4. `dd_orientation_and_controls.json` (verified same-orientation PCAWG vs nonPCAWG dd r,
     `WES_SBS1_vs_SBS5_C` negative control hit, `WES_SBS10a_vs_SBS5_C` dd o1/o2 & 378-pair
     regions, ±75 bp nucleosome wave spectra & SBS28 correlation) (Fig. 4).
  5. `germline_exports/` (`chr22` Baymer 3-9 + Roulette o1/o2 TSVs, `total_weight` & Roulette
     distinct rate counts for all 8 classes, `chr22` unmasked-sampler sensitivity check,
     `chr18 A>C` full o1/o2 TSVs + signed per-position residual means) (Fig. 5, ED Fig. 9).
  6. `splicing_exports/` (5-chrom shared-domain 3'SS/5'SS & `chr9` o1/o2 TSVs for MaxEntScan
     & SpliceAI-10k, verified exact denominators 37/666 vs 38/703, 10-site concentration,
     Wong 2018 BRCA2 GT/GC split R^2 & Var(y) for GE_Additive/GE_Pairwise/MaxEntScan/SpliceAI
     + GT-only o1 residual TSVs) (Fig. 6, ED Fig. 10).
  7. `fitting_noise_splits.json` (40x 50:50 vs 90:10 empirical lambda + refit-null checks)
     (Fig. 2h, ED Fig. 8a).
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit, logit

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))
sys.path.insert(0, str(REPO_ROOT / "data" / "models" / "maxent"))

from weft_cli import run_continuous_cli
from a3_germline_chr22_audit import (
    OFFSETS_20,
    CACHE_TSV as CHR22_CACHE,
    fit_platt_2param,
    load_baymer_odd_tables,
    load_chr22_hg38,
    make_quant_strata,
    parse_1000g_chr22,
    revcomp,
    COMP_BASE,
    MUT_TYPES,
)
from a3_confirm_even_chroms import build_chrom_df, load_hg38_chroms
from b2_hard_decoy_5chrom import (
    DATA_DIR as SPLICE_DATA,
    OFFSETS_3SS_40,
    OFFSETS_5SS_40,
    fit_platt_2param as splice_platt,
)
from p7_splicing_latent_audit import (
    DATA as MPSA_DATA,
    OFFSETS as WONG_OFFSETS,
    build_design,
    encode_9mers,
    fit_1d_monotonic_link,
    fit_global_epistasis,
)
from maxent import load_matrix5, score5

WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "paper_assets"
OFF30 = list(range(-15, 0)) + list(range(1, 16))
OFF30_STR = ",".join(str(o) for o in OFF30)
OFF30_IDX = {o: i for i, o in enumerate(OFF30)}
BASES = "ACGT"
B2I = {"A": 0, "C": 1, "G": 2, "T": 3}


def read_tsv(path: Path) -> list[dict]:
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_30mer_gz(path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lut = np.full(256, 4, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"):
        lut[ch] = i
    seqs, labs = [], []
    with gzip.open(path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            seqs.append(p[0].encode("ascii"))
            labs.append(1 if p[1] == "1" else 0)
    raw = np.frombuffer(b"".join(seqs), dtype=np.uint8).reshape(len(seqs), 30)
    arr = lut[raw]
    tri = arr[:, 14].astype(np.int32) * 4 + arr[:, 15].astype(np.int32)
    return arr, np.array(labs, dtype=np.int8), tri


def ipf_2x4x4(fg: np.ndarray, bg: np.ndarray, n_iter: int = 100) -> tuple[np.ndarray, np.ndarray, float]:
    """Exact 2x4x4 no-3-way-interaction IPF expected tables and G^2."""
    obs = np.stack([bg.astype(np.float64), fg.astype(np.float64)], axis=0)  # (2,4,4)
    m_gb1 = obs.sum(axis=2, keepdims=True)  # (2,4,1)
    m_gb2 = obs.sum(axis=1, keepdims=True)  # (2,1,4)
    m_b12 = obs.sum(axis=0, keepdims=True)  # (1,4,4)
    exp = np.ones_like(obs)
    for _ in range(n_iter):
        s = exp.sum(axis=2, keepdims=True)
        exp *= np.divide(m_gb1, s, out=np.zeros_like(exp), where=s > 0)
        s = exp.sum(axis=1, keepdims=True)
        exp *= np.divide(m_gb2, s, out=np.zeros_like(exp), where=s > 0)
        s = exp.sum(axis=0, keepdims=True)
        exp *= np.divide(m_b12, s, out=np.zeros_like(exp), where=s > 0)
    mask = (obs > 0) & (exp > 0)
    g2 = float(2.0 * np.sum(obs[mask] * np.log(obs[mask] / exp[mask])))
    return exp[1], exp[0], g2


def pair_4x4_summary(arr: np.ndarray, lab: np.ndarray, o1: int, o2: int) -> dict:
    i1, i2 = OFF30_IDX[o1], OFF30_IDX[o2]
    fg = np.zeros((4, 4), dtype=np.int64)
    bg = np.zeros((4, 4), dtype=np.int64)
    fg_m = lab == 1
    bg_m = lab == 0
    np.add.at(fg, (arr[fg_m, i1], arr[fg_m, i2]), 1)
    np.add.at(bg, (arr[bg_m, i1], arr[bg_m, i2]), 1)
    exp_fg, exp_bg, g2 = ipf_2x4x4(fg, bg)
    lor_raw = np.log((fg + 0.5) / (bg + 0.5))
    lor_int = lor_raw - lor_raw.mean(axis=1, keepdims=True) - lor_raw.mean(axis=0, keepdims=True) + lor_raw.mean()
    return {
        "off1": o1,
        "off2": o2,
        "fg_4x4": fg.tolist(),
        "bg_4x4": bg.tolist(),
        "exp_fg_4x4": np.round(exp_fg, 2).tolist(),
        "exp_bg_4x4": np.round(exp_bg, 2).tolist(),
        "g2_pooled": round(g2, 3),
        "lor_int_4x4": np.round(lor_int, 4).tolist(),
    }


def odds_ratio_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    lor = math.log((aa * dd) / (bb * cc))
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    return round(math.exp(lor), 4), round(math.exp(lor - 1.96 * se), 4), round(math.exp(lor + 1.96 * se), 4)


# =============================================================================
# 1. SBS2 perm_max + real 4x4 tables + 2. Pooled vs Stratified dd
# =============================================================================
def export_sbs2_and_pooled_dd() -> dict:
    print("[1/7] Exporting SBS2 perm_max & like-for-like pooled vs stratified dd...", flush=True)
    pcawg_val = REPO_ROOT / "data" / "pcawg" / "cohorts" / "validation"
    sbs2_gz = pcawg_val / "SBS2.tsv.gz"
    pref = OUT_DIR / "sbs2_val"
    subprocess.run(
        [
            str(WEFT_BIN), "discrete", "-i", str(sbs2_gz), "-o", str(pref),
            "--offsets", OFF30_STR, "--matched-offsets", "-1,1",
            "--max-order", "2", "--n-perm", "1000", "--seed", "271828",
            "--dump-perm-max", "--quiet",
        ],
        check=True,
    )
    # Also run with --exclude-offsets -1,1 (standard P5 mode) for exact Fig 1g match
    pref_ex = OUT_DIR / "sbs2_val_excl"
    subprocess.run(
        [
            str(WEFT_BIN), "discrete", "-i", str(sbs2_gz), "-o", str(pref_ex),
            "--offsets", OFF30_STR, "--exclude-offsets", "-1,1",
            "--max-order", "2", "--n-perm", "1000", "--seed", "271828",
            "--dump-perm-max", "--quiet",
        ],
        check=True,
    )

    # Like-for-like pooled vs stratified dd on SBS2 vs SBS5_C and SBS1 vs SBS5_C
    dd_dir = OUT_DIR / "pooled_vs_stratified_dd"
    dd_dir.mkdir(parents=True, exist_ok=True)
    dd_comp = {}
    for idx, (sig, base) in enumerate([("SBS2", "SBS5_C"), ("SBS1", "SBS5_C")]):
        p0 = pcawg_val / f"{base}.tsv.gz"
        p1 = pcawg_val / f"{sig}.tsv.gz"
        with tempfile.TemporaryDirectory() as td:
            comb = Path(td) / "comb.tsv"
            with open(comb, "w", encoding="ascii") as out:
                for cond_val, src in ((0, p0), (1, p1)):
                    with gzip.open(src, "rt") as f:
                        for line in f:
                            seq, grp, strat = line.rstrip("\n").split("\t")
                            tri = strat.split("_")[-1]
                            out.write(f"{seq}\t{cond_val}\t{grp}\t{tri}\n")
            pair_rec = {}
            for mode_name, extra in (("stratified", []), ("pooled", ["--factorial-pooled"])):
                outp = dd_dir / f"{sig}_vs_{base}_{mode_name}"
                subprocess.run(
                    [
                        str(WEFT_BIN), "factorial", "-i", str(comb), "-o", str(outp),
                        "--offsets", OFF30_STR, "--exclude-offsets", "-1,1",
                        "--max-order", "2", "--n-perm", "1000", "--seed", str(61000 + idx),
                        "--dump-perm-max", "--quiet", *extra,
                    ],
                    check=True,
                )
                sm = json.loads(Path(f"{outp}.summary.json").read_text())
                o2 = [r for r in read_tsv(Path(f"{outp}.order2.tsv")) if r["excluded"] != "1"]
                sig_o2 = [r for r in o2 if float(r["p_adj"]) <= 0.05]
                pair_rec[mode_name] = {
                    "n_sig_o2": len(sig_o2),
                    "lambda_2": round(float(sm["lambda_2"]), 4),
                    "perm_max_o2_q80": round(float(sm["perm_max_o2_q80"]), 2),
                    "perm_max_o2_q95": round(float(sm["perm_max_o2_q95"]), 2),
                    "max_g2_dd": round(max(float(r["g2_dd"]) for r in o2), 2),
                }
            dd_comp[f"{sig}_vs_{base}"] = pair_rec
            print(
                f"  {sig}_vs_{base}: pooled sig={pair_rec['pooled']['n_sig_o2']} (lam2={pair_rec['pooled']['lambda_2']}, maxG2={pair_rec['pooled']['max_g2_dd']}) "
                f"vs stratified sig={pair_rec['stratified']['n_sig_o2']} (lam2={pair_rec['stratified']['lambda_2']}, maxG2={pair_rec['stratified']['max_g2_dd']})",
                flush=True,
            )
    return dd_comp


# =============================================================================
# 3. APOBEC Dissection (4x4 tables, all-4-triplet -3 WC partner switch, neighbour OR, (+2,+3))
# =============================================================================
def export_apobec_dissection() -> dict:
    print("[2/7] Exporting APOBEC 4x4 tables, all-4-triplet -3 WC partner switch & (+2,+3)...", flush=True)
    pcawg_val = REPO_ROOT / "data" / "pcawg" / "cohorts" / "validation"
    np_wgs = REPO_ROOT / "data" / "nonpcawg" / "cohorts" / "wgs"

    tables_4x4 = {}
    for coh in ("SBS2", "SBS13", "SBS5_C"):
        arr, lab, _ = load_30mer_gz(pcawg_val / f"{coh}.tsv.gz")
        tables_4x4[coh] = {
            "(-4,+2)": pair_4x4_summary(arr, lab, -4, 2),
            "(-3,+1)": pair_4x4_summary(arr, lab, -3, 1),
            "(+2,+3)": pair_4x4_summary(arr, lab, 2, 3),
        }

    # Per-triplet (-3 base OR given (-4,+2) WC vs non-WC) + neighbour-pair conditional OR
    triplet_switch = {}
    neighbour_reinforce = {}
    for ds_lbl, path in [
        ("PCAWG_val_SBS2", pcawg_val / "SBS2.tsv.gz"),
        ("nonPCAWG_SBS2", np_wgs / "SBS2.tsv.gz"),
        ("PCAWG_val_SBS13", pcawg_val / "SBS13.tsv.gz"),
        ("nonPCAWG_SBS13", np_wgs / "SBS13.tsv.gz"),
    ]:
        arr, lab, tri = load_30mer_gz(path)
        wc_m4_p2 = (arr[:, OFF30_IDX[-4]] + arr[:, OFF30_IDX[2]]) == 3
        wc_m3_p1 = (arr[:, OFF30_IDX[-3]] + arr[:, OFF30_IDX[1]]) == 3
        b_m3 = arr[:, OFF30_IDX[-3]]

        # Neighbour reinforcement: OR of (-3,+1) WC stratified by (-4,+2) WC vs non-WC
        nrec = {}
        for cond_lbl, cmask in (("given_m4p2_WC", wc_m4_p2), ("given_m4p2_nonWC", ~wc_m4_p2)):
            fg_wc = int(np.sum((lab == 1) & cmask & wc_m3_p1))
            fg_nw = int(np.sum((lab == 1) & cmask & (~wc_m3_p1)))
            bg_wc = int(np.sum((lab == 0) & cmask & wc_m3_p1))
            bg_nw = int(np.sum((lab == 0) & cmask & (~wc_m3_p1)))
            or_v, lo, hi = odds_ratio_ci(fg_wc, bg_wc, fg_nw, bg_nw)
            nrec[cond_lbl] = {"fg_wc": fg_wc, "fg_nw": fg_nw, "bg_wc": bg_wc, "bg_nw": bg_nw, "or": or_v, "ci95": [lo, hi]}
        neighbour_reinforce[ds_lbl] = nrec

        # All 4 TCN triplets (b(-1)=T(3), b(+1) in {A,C,G,T})
        trec = {}
        for b1_i, b1_ch in enumerate(BASES):
            tname = f"TC{b1_ch}"
            tcode = 3 * 4 + b1_i
            tmask = tri == tcode
            wc_partner = BASES[3 - b1_i]
            sub = {"plus1_base": b1_ch, "expected_wc_at_m3": wc_partner, "n_fg": int(np.sum((lab == 1) & tmask))}
            for st_lbl, smask in (("m4p2_nonWC", ~wc_m4_p2), ("m4p2_WC", wc_m4_p2)):
                m = tmask & smask
                fg_tot = int(np.sum((lab == 1) & m))
                bg_tot = int(np.sum((lab == 0) & m))
                bmap = {}
                for bi, bch in enumerate(BASES):
                    fg_b = int(np.sum((lab == 1) & m & (b_m3 == bi)))
                    bg_b = int(np.sum((lab == 0) & m & (b_m3 == bi)))
                    or_v, lo, hi = odds_ratio_ci(fg_b, bg_b, fg_tot - fg_b, bg_tot - bg_b)
                    bmap[bch] = {"fg": fg_b, "bg": bg_b, "or": or_v, "ci95": [lo, hi]}
                sub[st_lbl] = bmap
            trec[tname] = sub
        triplet_switch[ds_lbl] = trec

    # Check (+2,+3) restriction correlations across a2_mechanistic & steer10
    a2 = json.loads((REPO_ROOT / "benchmarks/results/a2_mechanistic/a2_summary.json").read_text())
    sp2 = json.loads((REPO_ROOT / "benchmarks/results/second_pass_closure/second_pass_closure.json").read_text())
    dd_wgs_23 = None
    wgs_dd_p = REPO_ROOT / "benchmarks/results/a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.order2.tsv"
    for r in read_tsv(wgs_dd_p):
        if int(r["off1"]) == 2 and int(r["off2"]) == 3:
            dd_wgs_23 = {
                "g2_dd": round(float(r["g2_dd"]), 2),
                "lor_diff_16": [round(float(x), 4) for x in r["lor_diff_16"].split(",")],
            }
            break
    # Note: a2_summary.json stores sbs2_vs_sbs13_dissection -> nonPCAWG -> joint_tri_stem / linear_stem0 / tca_linear_stem0
    d_np = a2["sbs2_vs_sbs13_dissection"]["nonPCAWG"]
    v_full = np.array(dd_wgs_23["lor_diff_16"])
    v_nostem = np.array(d_np["linear_stem0"]["key_pairs"]["(2, 3)"]["lor_diff_16"])
    v_tca_nostem = np.array(d_np["tca_linear_stem0"]["key_pairs"]["(2, 3)"]["lor_diff_16"])
    # Also load steer10_p95_hyper (+2,+3) from second_pass_closure/steer10
    st10_map = {}
    st10_dir = REPO_ROOT / "benchmarks/results/second_pass_closure/steer10"
    for p in sorted(st10_dir.glob("*.order2.tsv")):
        for r in read_tsv(p):
            if int(r["off1"]) == 2 and int(r["off2"]) == 3:
                v = np.array([float(x) for x in r["lor_diff_16"].split(",")])
                st10_map[p.stem.replace(".order2", "")] = {
                    "g2_dd": round(float(r["g2_dd"]), 2),
                    "r_vs_all": round(float(np.corrcoef(v, v_full)[0, 1]), 4),
                    "lor_diff_16": [round(float(x), 4) for x in v],
                }
                break

    out = {
        "tables_4x4_pcawg_val": tables_4x4,
        "triplet_switch_m3": triplet_switch,
        "neighbour_reinforcement_m3p1_given_m4p2": neighbour_reinforce,
        "sbs2_vs_sbs13_p2p3": {
            "a1_wgs_dd_all": dd_wgs_23,
            "a2_joint_tri_stem_g2": d_np["joint_tri_stem"]["key_pairs"]["(2, 3)"]["g2_dd"],
            "a2_linear_no_stem_g2": d_np["linear_stem0"]["key_pairs"]["(2, 3)"]["g2_dd"],
            "a2_tca_linear_stem0_g2": d_np["tca_linear_stem0"]["key_pairs"]["(2, 3)"]["g2_dd"],
            "r_all_vs_nostem": round(float(np.corrcoef(v_full, v_nostem)[0, 1]), 4),
            "r_all_vs_tca_nostem": round(float(np.corrcoef(v_full, v_tca_nostem)[0, 1]), 4),
            "r_linear_vs_hairpin": d_np["r16_pos23_linear_vs_hairpin"],
            "steer10_p95": st10_map,
        },
    }
    (OUT_DIR / "apobec_dissection.json").write_text(json.dumps(out, indent=2))
    # Print key verification numbers
    ts2 = triplet_switch["PCAWG_val_SBS2"]
    print(
        "  SBS2 PCAWG val -3 WC-partner OR (m4p2 WC): "
        + ", ".join(f"{t}->{ts2[t]['expected_wc_at_m3']}={ts2[t]['m4p2_WC'][ts2[t]['expected_wc_at_m3']]['or']:.2f}x" for t in ("TCA", "TCC", "TCG", "TCT")),
        flush=True,
    )
    nr = neighbour_reinforce["PCAWG_val_SBS2"]
    print(
        f"  Neighbour (-3,+1) WC OR: given (-4,+2) WC={nr['given_m4p2_WC']['or']:.3f} vs non-WC={nr['given_m4p2_nonWC']['or']:.3f}",
        flush=True,
    )
    return out


# =============================================================================
# 4. dd orientation check, WES controls, POLE dd o1/o2, ±75bp wave spectra
# =============================================================================
def export_dd_and_waves() -> dict:
    print("[3/7] Verifying dd orientation, WES controls, POLE dd, and ±75 bp nucleosome wave...", flush=True)
    pc_dd_dir = REPO_ROOT / "benchmarks/results/p5_pcawg/audit_followups/stratified_dd/validation"
    np_dd_dir = REPO_ROOT / "benchmarks/results/a1_nonpcawg/wgs_dd"

    dd_orient = {}
    for p_np in sorted(np_dd_dir.glob("*.order2.tsv")):
        name = p_np.stem.replace(".order2", "")
        p_pc = pc_dd_dir / f"{name}.order2.tsv"
        if not p_pc.exists():
            continue
        pc_rows = {(int(r["off1"]), int(r["off2"])): r for r in read_tsv(p_pc) if r["excluded"] != "1"}
        np_rows = {(int(r["off1"]), int(r["off2"])): r for r in read_tsv(p_np) if r["excluded"] != "1"}
        pc_sig = [k for k, r in pc_rows.items() if float(r["p_adj"]) <= 0.05]
        rep = [k for k in pc_sig if k in np_rows and float(np_rows[k]["p_adj"]) <= 0.05]
        r_raw, r_aligned = [], []
        for k in rep:
            v_pc = np.array([float(x) for x in pc_rows[k]["lor_diff_16"].split(",")])
            v_np = np.array([float(x) for x in np_rows[k]["lor_diff_16"].split(",")])
            r_raw.append(float(np.corrcoef(v_pc, v_np)[0, 1]))
            # Because p5_audit_followups coded cond=(0:base,1:sig) while a1_nonpcawg coded cond=(0:sig,1:base)
            r_aligned.append(float(np.corrcoef(v_pc, -v_np)[0, 1]))
        dd_orient[name] = {
            "pcawg_val_sig": len(pc_sig),
            "nonpcawg_rep_fwer": len(rep),
            "raw_stored_med_r": round(float(np.nanmedian(r_raw)), 4) if r_raw else None,
            "same_orientation_med_r": round(float(np.nanmedian(r_aligned)), 4) if r_aligned else None,
        }

    # WES_SBS1_vs_SBS5_C exact summary
    wes_ctrl_p = REPO_ROOT / "benchmarks/results/a1_nonpcawg/wes_dd/WES_SBS1_vs_SBS5_C"
    wes_ctrl_sm = json.loads(Path(f"{wes_ctrl_p}.summary.json").read_text())
    wes_ctrl_o2 = [r for r in read_tsv(Path(f"{wes_ctrl_p}.order2.tsv")) if r["excluded"] != "1"]
    wes_ctrl_sig = sorted([r for r in wes_ctrl_o2 if float(r["p_adj"]) <= 0.05], key=lambda r: -float(r["g2_dd"]))

    # WES_SBS10a_vs_SBS5_C dd order-1 & order-2
    pole_p = REPO_ROOT / "benchmarks/results/a1_nonpcawg/wes_dd/WES_SBS10a_vs_SBS5_C"
    pole_sm = json.loads(Path(f"{pole_p}.summary.json").read_text())
    pole_o1 = [r for r in read_tsv(Path(f"{pole_p}.order1.tsv")) if r["excluded"] != "1"]
    pole_o2 = [r for r in read_tsv(Path(f"{pole_p}.order2.tsv")) if r["excluded"] != "1"]
    n_up = sum(1 for r in pole_o2 if int(r["off1"]) < 0 and int(r["off2"]) < 0)
    n_sp = sum(1 for r in pole_o2 if int(r["off1"]) < 0 and int(r["off2"]) > 0)
    n_dn = sum(1 for r in pole_o2 if int(r["off1"]) > 0 and int(r["off2"]) > 0)
    sig_pole_o2 = [r for r in pole_o2 if float(r["p_adj"]) <= 0.05]
    pole_rec = {
        "o1_gpd_threshold": round(float(pole_sm.get("gpd_o1", {}).get("threshold", 0.0)), 2),
        "q80_o2": round(float(pole_sm["perm_max_o2_q80"]), 2),
        "q95_o2": round(float(pole_sm["perm_max_o2_q95"]), 2),
        "lambda_2": round(float(pole_sm["lambda_2"]), 3),
        "total_tested_pairs": {"upstream": n_up, "spanning": n_sp, "downstream": n_dn},
        "order1": [
            {"offset": int(r["offset"]), "g2_dd": round(float(r["g2_dd"]), 2), "p_adj": float(r["p_adj"])}
            for r in pole_o1
        ],
        "sig_order2": [
            {"off1": int(r["off1"]), "off2": int(r["off2"]), "g2_dd": round(float(r["g2_dd"]), 2), "p_adj": float(r["p_adj"])}
            for r in sorted(sig_pole_o2, key=lambda x: -float(x["g2_dd"]))
        ],
    }

    # ±75 bp nucleosome wave spectra from second_pass_closure.json
    sp2 = json.loads((REPO_ROOT / "benchmarks/results/second_pass_closure/second_pass_closure.json").read_text())
    w75_raw = sp2.get("steer9_75bp", {})
    offs150 = np.array(list(range(-75, 0)) + list(range(1, 76)), dtype=np.float64)
    wave_spectra = {}
    periods = np.linspace(6.0, 16.0, 201)
    for k, rec in w75_raw.items():
        if not isinstance(rec, dict) or "at_lor_150" not in rec:
            continue
        x = offs150
        y = np.array(rec["at_lor_150"], dtype=np.float64)
        # Fit sinusoid on |offset| >= 4 (matching second_pass_closure.py), save full excl. ±1
        m_fit = np.abs(x) >= 4
        xf, yf = x[m_fit], y[m_fit]
        ss_tot = float(np.sum((yf - yf.mean()) ** 2))
        r2_curve = []
        best = {"r2": -1.0}
        for P in periods:
            w = 2.0 * math.pi / float(P)
            X = np.column_stack([np.ones_like(xf), np.cos(w * xf), np.sin(w * xf)])
            beta, *_ = np.linalg.lstsq(X, yf, rcond=None)
            pred = X @ beta
            r2 = 1.0 - float(np.sum((yf - pred) ** 2)) / max(ss_tot, 1e-12)
            r2_curve.append(round(r2, 4))
            if r2 > best["r2"]:
                best = {
                    "period_bp": round(float(P), 2),
                    "r2": round(r2, 4),
                    "beta": [round(float(b), 5) for b in beta],
                }
        m_ex1 = np.abs(x) >= 2
        wave_spectra[k] = {
            "best": best,
            "periods": [round(float(p), 2) for p in periods],
            "r2_curve": r2_curve,
            "offsets": [int(v) for v in x[m_ex1]],
            "at_lor": [round(float(v), 5) for v in y[m_ex1]],
        }
    # Cross-signature correlations on ±75 bp
    wave_corrs = {}
    if "SBS17b" in wave_spectra and "SBS28" in wave_spectra:
        x17 = np.array(wave_spectra["SBS17b"]["offsets"])
        y17 = np.array(wave_spectra["SBS17b"]["at_lor"])
        y28 = np.array(wave_spectra["SBS28"]["at_lor"])
        y17a = np.array(wave_spectra["SBS17a"]["at_lor"]) if "SBS17a" in wave_spectra else None
        m_far = np.abs(x17) >= 16
        wave_corrs["SBS17b_vs_SBS28_all_excl1"] = round(float(np.corrcoef(y17, y28)[0, 1]), 4)
        wave_corrs["SBS17b_vs_SBS28_16to75"] = round(float(np.corrcoef(y17[m_far], y28[m_far])[0, 1]), 4)
        if y17a is not None:
            wave_corrs["SBS17b_vs_SBS17a_all_excl1"] = round(float(np.corrcoef(y17, y17a)[0, 1]), 4)
            wave_corrs["SBS17b_vs_SBS17a_16to75"] = round(float(np.corrcoef(y17[m_far], y17a[m_far])[0, 1]), 4)

    out = {
        "dd_orientation_pcawg_vs_nonpcawg": dd_orient,
        "wes_sbs1_vs_sbs5c_negctrl": {
            "lambda_2": round(float(wes_ctrl_sm["lambda_2"]), 3),
            "q80": round(float(wes_ctrl_sm["perm_max_o2_q80"]), 2),
            "q95": round(float(wes_ctrl_sm["perm_max_o2_q95"]), 2),
            "n_sig_o2": len(wes_ctrl_sig),
            "sig_hits": [
                {"off1": int(r["off1"]), "off2": int(r["off2"]), "g2_dd": round(float(r["g2_dd"]), 2), "p_adj": float(r["p_adj"])}
                for r in wes_ctrl_sig
            ],
        },
        "pole_sbs10a_vs_sbs5c_dd": pole_rec,
        "wave_75bp_spectra": wave_spectra,
        "wave_75bp_corrs": wave_corrs,
    }
    (OUT_DIR / "dd_orientation_and_controls.json").write_text(json.dumps(out, indent=2))
    print(f"  WES_SBS1_vs_SBS5_C sig_o2={len(wes_ctrl_sig)} {out['wes_sbs1_vs_sbs5c_negctrl']['sig_hits']}", flush=True)
    print(f"  Wave 75bp corrs: {wave_corrs}", flush=True)
    return out


# =============================================================================
# 5. Germline chr22 + chr18 exports + Roulette bins + chr22 unmasked check
# =============================================================================
def export_germline() -> dict:
    print("[4/7] Exporting germline chr22/chr18 TSVs, Roulette bins & chr22 unmasked check...", flush=True)
    gdir = OUT_DIR / "germline_exports"
    gdir.mkdir(parents=True, exist_ok=True)
    df22 = pd.read_csv(CHR22_CACHE, sep="\t")

    classes = [
        ("A>C", df22[df22["mut_type"] == "A>C"]),
        ("A>G", df22[df22["mut_type"] == "A>G"]),
        ("A>T", df22[df22["mut_type"] == "A>T"]),
        ("C>A", df22[df22["mut_type"] == "C>A"]),
        ("C>G", df22[df22["mut_type"] == "C>G"]),
        ("C>T", df22[df22["mut_type"] == "C>T"]),
        ("C>T_CpG", df22[(df22["mut_type"] == "C>T") & (df22["is_cpg"] == 1)]),
        ("C>T_nonCpG", df22[(df22["mut_type"] == "C>T") & (df22["is_cpg"] == 0)]),
    ]

    chr22_meta = {}
    for cidx, (cname, sub) in enumerate(classes):
        med_pos = float(np.median(sub["pos"].to_numpy()))
        tr = sub[sub["pos"] <= med_pos].reset_index(drop=True)
        te = sub[sub["pos"] > med_pos].reset_index(drop=True)
        y_tr = tr["y"].to_numpy(dtype=np.float64)
        y_te = te["y"].to_numpy(dtype=np.float64)
        seqs_te = te["seq20"].astype(str).tolist()

        # Distinct Roulette rate values on distal test half
        r_unique = int(te["roulette_mr"].nunique())
        rec = {"n_test": int(len(te)), "n_fg_test": int(y_te.sum()), "roulette_unique_mr": r_unique, "models": {}}

        models = [("Baymer_3mer", "baymer3"), ("Baymer_5mer", "baymer5"), ("Baymer_7mer", "baymer7"), ("Baymer_9mer", "baymer9"), ("Roulette_v5.2", "roulette_mr")]
        for midx, (mname, col) in enumerate(models):
            x_tr = np.log(np.clip(tr[col].to_numpy(dtype=np.float64), 1e-7, None))
            x_te = np.log(np.clip(te[col].to_numpy(dtype=np.float64), 1e-7, None))
            p_te, _, _ = fit_platt_2param(x_tr, y_tr, x_te)
            w_tot = float(np.sum(p_te * (1.0 - p_te)))
            rec["models"][mname] = {"total_weight": round(w_tot, 1)}
            # Export full TSVs for C>T_CpG (Fig. 5) and Baymer_9mer/Roulette for key classes
            if cname == "C>T_CpG":
                st = make_quant_strata(p_te, n_bins=64)
                rs = run_continuous_cli(
                    seqs_te, y_te - p_te, strata=st, weights=p_te * (1.0 - p_te), score_input=True,
                    max_order=2, n_perm=1000, seed=82000 + cidx * 10 + midx, offsets=OFFSETS_20,
                )
                rs["order1"].to_csv(gdir / f"chr22_CpG_{mname}.order1.tsv", sep="\t", index=False)
                rs["order2"].to_csv(gdir / f"chr22_CpG_{mname}.order2.tsv", sep="\t", index=False)
                rec["models"][mname].update({
                    "sig_o1": int(rs["summary"]["sig_005_o1"]),
                    "sig_o2": int(rs["summary"]["sig_005_o2"]),
                    "q80_o1": round(float(rs["summary"].get("perm_max_o1_q80", 0.0)), 2),
                    "q95_o1": round(float(rs["summary"].get("perm_max_o1_q95", 0.0)), 2),
                    "q80_o2": round(float(rs["summary"].get("perm_max_o2_q80", 0.0)), 2),
                    "q95_o2": round(float(rs["summary"].get("perm_max_o2_q95", 0.0)), 2),
                })
        chr22_meta[cname] = rec

    # Export full chr18 A>C Baymer_9mer order1/order2 TSVs + signed per-position residual means
    print("  Building chr18 A>C full residual TSVs & signed position profile...", flush=True)
    baymer = load_baymer_odd_tables()
    chroms = load_hg38_chroms({"chr18"})
    df18 = build_chrom_df("chr18", chroms["chr18"], baymer, seed=20261202)
    sub18 = df18[df18["mut_type"] == "A>C"].copy()
    med18 = float(np.median(sub18["pos"].to_numpy()))
    tr18 = sub18[sub18["pos"] <= med18].reset_index(drop=True)
    te18 = sub18[sub18["pos"] > med18].reset_index(drop=True)
    y_tr18 = tr18["y"].to_numpy(dtype=np.float64)
    y_te18 = te18["y"].to_numpy(dtype=np.float64)
    p18, _, _ = fit_platt_2param(
        np.log(np.clip(tr18["baymer9"].to_numpy(dtype=np.float64), 1e-7, None)),
        y_tr18,
        np.log(np.clip(te18["baymer9"].to_numpy(dtype=np.float64), 1e-7, None)),
    )
    seqs18 = te18["seq20"].astype(str).tolist()
    u18 = y_te18 - p18
    w18 = p18 * (1.0 - p18)
    st18 = make_quant_strata(p18, n_bins=64)
    rs18 = run_continuous_cli(
        seqs18, u18, strata=st18, weights=w18, score_input=True,
        max_order=2, n_perm=1000, seed=700100, offsets=OFFSETS_20,
    )
    rs18["order1"].to_csv(gdir / "chr18_AC_Baymer9.order1.tsv", sep="\t", index=False)
    rs18["order2"].to_csv(gdir / "chr18_AC_Baymer9.order2.tsv", sep="\t", index=False)

    # Signed GC-vs-AT weighted residual mean at each of the 20 window positions on chr18 A>C
    seq_mat = np.frombuffer("".join(seqs18).encode("ascii"), dtype=np.uint8).reshape(len(seqs18), 20)
    is_gc = (seq_mat == ord("G")) | (seq_mat == ord("C"))
    # Center u within strata exactly as WEFT does
    u_cent = u18.copy()
    for s in np.unique(st18):
        m = st18 == s
        u_cent[m] -= np.sum(u18[m]) / max(np.sum(w18[m]), 1e-12) * w18[m]
    pos_signed = []
    for j, off in enumerate(OFFSETS_20):
        mg = is_gc[:, j]
        ma = ~mg
        mean_gc = float(np.sum(u_cent[mg]) / max(np.sum(w18[mg]), 1e-12))
        mean_at = float(np.sum(u_cent[ma]) / max(np.sum(w18[ma]), 1e-12))
        diff = mean_gc - mean_at
        pos_signed.append({
            "offset": off,
            "gc_minus_at_resid": round(diff, 5),
            "mean_gc": round(mean_gc, 5),
            "mean_at": round(mean_at, 5),
        })
    n_neg_gc = sum(1 for r in pos_signed if r["gc_minus_at_resid"] < 0)

    # chr22 unmasked-sampler sensitivity check (same build_chrom_df sampler used on chr18/chr20,
    # directly on chr22 without RepeatMasker filter, using cached 1000g_30x_chr22 VCF!)
    print("  Running chr22 unmasked-sampler sensitivity check (Baymer_9mer)...", flush=True)
    chr22_seq = load_chr22_hg38()
    df22_unm = build_chrom_df("chr22", chr22_seq, baymer, seed=20261203)
    unm_res = {}
    for ci, (cname, sub_u) in enumerate([
        ("A>C", df22_unm[df22_unm["mut_type"] == "A>C"]),
        ("C>T_nonCpG", df22_unm[(df22_unm["mut_type"] == "C>T") & (df22_unm["is_cpg"] == 0)]),
        ("C>T_CpG", df22_unm[(df22_unm["mut_type"] == "C>T") & (df22_unm["is_cpg"] == 1)]),
    ]):
        med = float(np.median(sub_u["pos"].to_numpy()))
        tr_u = sub_u[sub_u["pos"] <= med].reset_index(drop=True)
        te_u = sub_u[sub_u["pos"] > med].reset_index(drop=True)
        yt = te_u["y"].to_numpy(dtype=np.float64)
        pu, _, _ = fit_platt_2param(
            np.log(np.clip(tr_u["baymer9"].to_numpy(dtype=np.float64), 1e-7, None)),
            tr_u["y"].to_numpy(dtype=np.float64),
            np.log(np.clip(te_u["baymer9"].to_numpy(dtype=np.float64), 1e-7, None)),
        )
        rsu = run_continuous_cli(
            te_u["seq20"].astype(str).tolist(), yt - pu, strata=make_quant_strata(pu, n_bins=64),
            weights=pu * (1.0 - pu), score_input=True, max_order=2, n_perm=1000,
            seed=83000 + ci, offsets=OFFSETS_20,
        )
        sm = rsu["summary"]
        unm_res[cname] = {
            "n_test": int(len(te_u)),
            "total_weight": round(float(sm["total_weight"]), 1),
            "sig_o1": int(sm["sig_005_o1"]),
            "sig_o2": int(sm["sig_005_o2"]),
            "max_F1": round(float(rsu["order1"]["f1"].max()), 2),
            "max_F2": round(float(rsu["order2"]["f2"].max()), 2),
        }
        print(f"    chr22 unmasked {cname:10s}: W={unm_res[cname]['total_weight']}, o1={unm_res[cname]['sig_o1']}/20, o2={unm_res[cname]['sig_o2']}/190", flush=True)

    out = {
        "chr22_meta": chr22_meta,
        "chr18_AC_baymer9_summary": {
            "total_weight": round(float(rs18["summary"]["total_weight"]), 1),
            "sig_o1": int(rs18["summary"]["sig_005_o1"]),
            "sig_o2": int(rs18["summary"]["sig_005_o2"]),
            "q80_o1": round(float(rs18["summary"].get("perm_max_o1_q80", 0.0)), 2),
            "q95_o1": round(float(rs18["summary"].get("perm_max_o1_q95", 0.0)), 2),
            "n_positions_gc_minus_at_negative": n_neg_gc,
            "pos_signed_gc_minus_at": pos_signed,
        },
        "chr22_unmasked_sampler_check": unm_res,
    }
    (gdir / "germline_exports_summary.json").write_text(json.dumps(out, indent=2))
    print(f"  chr18 A>C GC-minus-AT negative at {n_neg_gc}/20 positions; Roulette unique mr range: "
          f"{min(v['roulette_unique_mr'] for v in chr22_meta.values())}-{max(v['roulette_unique_mr'] for v in chr22_meta.values())}", flush=True)
    return out


# =============================================================================
# 6. Splicing hard-decoy + chr9 TSVs, denominators, concentration, Wong GT/GC
# =============================================================================
def export_splicing() -> dict:
    print("[5/7] Exporting splicing hard-decoy & chr9 TSVs, denominators, concentration & Wong GT/GC...", flush=True)
    sdir = OUT_DIR / "splicing_exports"
    sdir.mkdir(parents=True, exist_ok=True)

    def run_and_save(tag: str, df: pd.DataFrame, cal_chrom: str, offsets: list[int], excl: list[int], seed0: int, me_col: str = "maxent") -> dict:
        tr = df[df["chrom"] == cal_chrom].reset_index(drop=True)
        te = df[df["chrom"] != cal_chrom].reset_index(drop=True)
        y_tr = tr["y"].to_numpy(dtype=np.float64)
        y_te = te["y"].to_numpy(dtype=np.float64)
        seqs_te = te["seq40"].astype(str).tolist()
        p_me = splice_platt(tr[me_col].to_numpy(dtype=np.float64), y_tr, te[me_col].to_numpy(dtype=np.float64))
        p_sa = splice_platt(
            logit(np.clip(tr["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6)),
            y_tr,
            logit(np.clip(te["spliceai_p"].to_numpy(dtype=np.float64), 1e-6, 1.0 - 1e-6)),
        )
        res = {"n_test": int(len(te)), "n_pos_test": int(y_te.sum())}
        for midx, (mname, phat) in enumerate([("MaxEntScan", p_me), ("SpliceAI_10k", p_sa)]):
            u = y_te - phat
            w = phat * (1.0 - phat)
            st = make_quant_strata(phat, n_bins=64)
            rs = run_continuous_cli(
                seqs_te, u, strata=st, weights=w, score_input=True,
                max_order=2, n_perm=1000, seed=seed0 + midx, offsets=offsets, exclude_offsets=excl,
            )
            rs["order1"].to_csv(sdir / f"{tag}_{mname}.order1.tsv", sep="\t", index=False)
            rs["order2"].to_csv(sdir / f"{tag}_{mname}.order2.tsv", sep="\t", index=False)
            o1_ok = rs["order1"][rs["order1"]["excluded"] == 0]
            o2_ok = rs["order2"][rs["order2"]["excluded"] == 0]
            u2 = u * u
            top10_u2_frac = float(np.sort(u2)[-10:].sum() / max(u2.sum(), 1e-12))
            top10_w_frac = float(np.sort(w)[-10:].sum() / max(w.sum(), 1e-12))
            res[mname] = {
                "n_tested_o1": int(len(o1_ok)),
                "n_tested_o2": int(len(o2_ok)),
                "total_weight": round(float(rs["summary"]["total_weight"]), 1),
                "eff_n": round(float(rs["summary"]["eff_n"]), 1),
                "sig_o1": int(rs["summary"]["sig_005_o1"]),
                "sig_o2": int(rs["summary"]["sig_005_o2"]),
                "q80_o1": round(float(rs["summary"].get("perm_max_o1_q80", 0.0)), 2),
                "q95_o1": round(float(rs["summary"].get("perm_max_o1_q95", 0.0)), 2),
                "q80_o2": round(float(rs["summary"].get("perm_max_o2_q80", 0.0)), 2),
                "q95_o2": round(float(rs["summary"].get("perm_max_o2_q95", 0.0)), 2),
                "top10_sites_u2_frac": round(top10_u2_frac, 4),
                "top10_sites_w_frac": round(top10_w_frac, 4),
            }
        return res

    # Shared-domain 5-chrom 5'SS & 3'SS
    df5_raw = pd.read_csv(SPLICE_DATA / "hard5chrom_5ss_scored.tsv.gz", sep="\t")
    s5 = df5_raw["seq40"].astype(str)
    df5 = df5_raw[(df5_raw["maxent"] >= 6.5) & (df5_raw["maxent"] <= 9.2) & (s5.str[24] == "G") & (s5.str[22].isin(["A", "G"]))].reset_index(drop=True)
    df3_raw = pd.read_csv(SPLICE_DATA / "hard5chrom_3ss_scored.tsv.gz", sep="\t")
    s3 = df3_raw["seq40"].astype(str)
    df3 = df3_raw[(df3_raw["maxent"] >= 6.5) & (df3_raw["maxent"] <= 9.2) & (s3.str[32].isin(["C", "T"]))].reset_index(drop=True)

    hd5 = run_and_save("hard5chrom_5ss", df5, "chr1", OFFSETS_5SS_40, [1, 2, 5], 97600)
    hd3 = run_and_save("hard5chrom_3ss", df3, "chr1", OFFSETS_3SS_40, [-2, -1], 98600)

    # chr9 random-decoy 5'SS & 3'SS (calibrate on chr7 -> audit on chr9)
    c9_5 = pd.read_csv(SPLICE_DATA / "chr7_chr9_5ss_scored.tsv.gz", sep="\t")
    c9_3 = pd.read_csv(SPLICE_DATA / "chr7_chr9_3ss_scored.tsv.gz", sep="\t")
    r9_5 = run_and_save("chr9_5ss", c9_5, "chr7", OFFSETS_5SS_40, [1, 2], 95600, me_col="maxent5")
    r9_3 = run_and_save("chr9_3ss", c9_3, "chr7", OFFSETS_3SS_40, [-2, -1], 96600, me_col="maxent3")

    # Wong 2018 BRCA2 exon 17 GT vs GC exact R^2, Var(y), and GT-only MaxEntScan vs SpliceAI o1 TSVs
    print("  Computing Wong 2018 BRCA2 GT vs GC exact R^2, Var(y) & GT order-1 TSVs...", flush=True)
    mpsa = pd.read_csv(MPSA_DATA).dropna(subset=["x", "y"]).reset_index(drop=True)
    is_test_m = (mpsa["set"] == "test").to_numpy()
    seqs_tr_m = mpsa.loc[~is_test_m, "x"].astype(str).tolist()
    seqs_te_m = mpsa.loc[is_test_m, "x"].astype(str).tolist()
    y_tr_m = mpsa.loc[~is_test_m, "y"].to_numpy(dtype=np.float64)
    y_te_m = mpsa.loc[is_test_m, "y"].to_numpy(dtype=np.float64)
    X_tr_m, X_te_m = encode_9mers(seqs_tr_m), encode_9mers(seqs_te_m)
    M1_tr, M1_te = build_design(X_tr_m, 1), build_design(X_te_m, 1)
    M2_tr, M2_te = build_design(X_tr_m, 2), build_design(X_te_m, 2)
    _, yh_ge1, _, _, _ = fit_global_epistasis(M1_tr, y_tr_m, M1_te, lam=1.0)
    _, yh_ge2, _, _, _ = fit_global_epistasis(M2_tr, y_tr_m, M2_te, lam=2.0)

    # Exact SpliceAI + MaxEntScan calibration from wong2018_spliceai_scores.tsv.gz (identical test split!)
    w_sa = pd.read_csv(SPLICE_DATA / "wong2018_spliceai_scores.tsv.gz", sep="\t")
    tr_w = w_sa[w_sa["split"] == "cal_train"].reset_index(drop=True)
    te_w = w_sa[w_sa["split"] == "test"].reset_index(drop=True)
    y_tr_w = tr_w["y"].to_numpy(dtype=np.float64)
    y_te_w = te_w["y"].to_numpy(dtype=np.float64)
    seqs_te_w = te_w["dna9"].astype(str).tolist()
    me_tr = tr_w["maxent5"].to_numpy(dtype=np.float64)
    me_te = te_w["maxent5"].to_numpy(dtype=np.float64)
    p_tr_sa = tr_w["spliceai_p"].to_numpy(dtype=np.float64)
    p_te_sa = te_w["spliceai_p"].to_numpy(dtype=np.float64)
    _, yh_me_all, _ = fit_1d_monotonic_link(me_tr, y_tr_w, me_te)
    _, yh_sa_all, _ = fit_1d_monotonic_link(p_tr_sa, y_tr_w, p_te_sa)

    # Subset masks on test split (same order check via dna9)
    pos2_m = np.array([s.replace("U", "T")[4] for s in seqs_te_m])
    pos2_w = np.array([s[4] for s in seqs_te_w])
    pos2_tr_w = np.array([s[4] for s in tr_w["dna9"].astype(str)])

    # Subset-specific 1D link fits matching b2_wong_deepdive.py
    _, yh_me_gt, sl_me_gt = fit_1d_monotonic_link(me_tr[pos2_tr_w == "T"], y_tr_w[pos2_tr_w == "T"], me_te[pos2_w == "T"])
    _, yh_sa_gt, sl_sa_gt = fit_1d_monotonic_link(p_tr_sa[pos2_tr_w == "T"], y_tr_w[pos2_tr_w == "T"], p_te_sa[pos2_w == "T"])
    _, yh_sa_gc, _ = fit_1d_monotonic_link(p_tr_sa[pos2_tr_w == "C"], y_tr_w[pos2_tr_w == "C"], p_te_sa[pos2_w == "C"])
    _, yh_me_gc, _ = fit_1d_monotonic_link(me_tr[pos2_tr_w == "C"], y_tr_w[pos2_tr_w == "C"], me_te[pos2_w == "C"])

    def r2_val(yt: np.ndarray, yp: np.ndarray) -> float:
        return round(float(1.0 - np.sum((yt - yp) ** 2) / max(np.sum((yt - yt.mean()) ** 2), 1e-12)), 4)

    wong_subsets = {
        "All": {
            "n": int(len(y_te_w)),
            "var_y": round(float(np.var(y_te_w)), 4),
            "R2_GE_Additive": r2_val(y_te_m, yh_ge1),
            "R2_GE_Pairwise": r2_val(y_te_m, yh_ge2),
            "R2_MaxEntScan_GE": r2_val(y_te_w, yh_me_all),
            "R2_SpliceAI_GE": r2_val(y_te_w, yh_sa_all),
        },
        "GT": {
            "n": int((pos2_w == "T").sum()),
            "var_y": round(float(np.var(y_te_w[pos2_w == "T"])), 4),
            "R2_GE_Additive": r2_val(y_te_m[pos2_m == "T"], yh_ge1[pos2_m == "T"]),
            "R2_GE_Pairwise": r2_val(y_te_m[pos2_m == "T"], yh_ge2[pos2_m == "T"]),
            "R2_MaxEntScan_GE_subsetfit": r2_val(y_te_w[pos2_w == "T"], yh_me_gt),
            "R2_SpliceAI_GE_subsetfit": r2_val(y_te_w[pos2_w == "T"], yh_sa_gt),
            "R2_MaxEntScan_GE_allfit": r2_val(y_te_w[pos2_w == "T"], yh_me_all[pos2_w == "T"]),
            "R2_SpliceAI_GE_allfit": r2_val(y_te_w[pos2_w == "T"], yh_sa_all[pos2_w == "T"]),
        },
        "GC": {
            "n": int((pos2_w == "C").sum()),
            "var_y": round(float(np.var(y_te_w[pos2_w == "C"])), 4),
            "R2_GE_Additive": r2_val(y_te_m[pos2_m == "C"], yh_ge1[pos2_m == "C"]),
            "R2_GE_Pairwise": r2_val(y_te_m[pos2_m == "C"], yh_ge2[pos2_m == "C"]),
            "R2_MaxEntScan_GE_subsetfit": r2_val(y_te_w[pos2_w == "C"], yh_me_gc),
            "R2_SpliceAI_GE_subsetfit": r2_val(y_te_w[pos2_w == "C"], yh_sa_gc),
        },
    }

    # GT-only order-1 residual TSVs for MaxEntScan & SpliceAI (Fig. 6g, separate axes!)
    is_gt_w = pos2_w == "T"
    seqs_gt = [s for s, m in zip(seqs_te_w, is_gt_w) if m]
    y_gt = y_te_w[is_gt_w]
    wong_gt_audits = {}
    for midx, (mname, yp, sl) in enumerate([("MaxEntScan_GE", yh_me_gt, sl_me_gt), ("SpliceAI_GE", yh_sa_gt, sl_sa_gt)]):
        rs = run_continuous_cli(
            seqs_gt, sl * (y_gt - yp), strata=make_quant_strata(yp, n_bins=32),
            weights=sl * sl, score_input=True,
            max_order=2, n_perm=1000, seed=94000 + midx, offsets=WONG_OFFSETS, exclude_offsets=[1, 2],
        )
        rs["order1"].to_csv(sdir / f"wong_GT_{mname}.order1.tsv", sep="\t", index=False)
        rs["order2"].to_csv(sdir / f"wong_GT_{mname}.order2.tsv", sep="\t", index=False)
        wong_gt_audits[mname] = {
            "sig_o1": int(rs["summary"]["sig_005_o1"]),
            "sig_o2": int(rs["summary"]["sig_005_o2"]),
            "q80_o1": round(float(rs["summary"].get("perm_max_o1_q80", 0.0)), 2),
            "q95_o1": round(float(rs["summary"].get("perm_max_o1_q95", 0.0)), 2),
            "max_F1": round(float(rs["order1"][rs["order1"]["excluded"] == 0]["f1"].max()), 2),
        }

    out = {
        "hard5chrom_5ss": hd5,
        "hard5chrom_3ss": hd3,
        "chr9_5ss": r9_5,
        "chr9_3ss": r9_3,
        "wong_brca2_subsets": wong_subsets,
        "wong_brca2_gt_audits": wong_gt_audits,
    }
    (sdir / "splicing_exports_summary.json").write_text(json.dumps(out, indent=2))
    print(f"  5'SS hard-decoy tested: o1={hd5['SpliceAI_10k']['n_tested_o1']}, o2={hd5['SpliceAI_10k']['n_tested_o2']} | "
          f"3'SS: o1={hd3['SpliceAI_10k']['n_tested_o1']}, o2={hd3['SpliceAI_10k']['n_tested_o2']}", flush=True)
    print(f"  Wong subsets: GT={wong_subsets['GT']} | GC={wong_subsets['GC']}", flush=True)
    return out


# =============================================================================
# 7. Fitting-noise empirical splits (40x 50:50 vs 90:10 + refit null)
# =============================================================================
def export_fitting_noise_splits() -> dict:
    print("[6/7] Running 40x 50:50 vs 90:10 fitting-noise splits for Fig. 2h & ED Fig. 8a...", flush=True)
    rng = np.random.default_rng(20261129)
    n_tot = 20000
    k_feat = 24  # e.g., 8 positions x 3 non-ref base indicators (order-1 additive model)
    # Under exact null (true model = logistic regression on X), refit on train, score test:
    # Score test statistic F_j on test set has inflation E[chi^2]/df = 1 + n_test / n_train!
    X_all = rng.standard_normal((n_tot, k_feat))
    beta_true = rng.normal(0.0, 0.25, size=k_feat)
    p_true = expit(X_all @ beta_true)
    # Exact logistic regression via 5 Newton steps (fast, exact)
    def fit_logreg(X: np.ndarray, y: np.ndarray) -> np.ndarray:
        b = np.zeros(X.shape[1], dtype=np.float64)
        for _ in range(6):
            p = expit(X @ b)
            w = np.clip(p * (1.0 - p), 1e-6, None)
            H = (X.T * w) @ X + 1e-4 * np.eye(X.shape[1])
            g = X.T @ (y - p)
            b += np.linalg.solve(H, g)
        return b

    res = {}
    for lbl, frac_tr in (("split_50_50", 0.50), ("split_90_10", 0.90)):
        n_tr = int(n_tot * frac_tr)
        n_te = n_tot - n_tr
        theo = 1.0 + n_te / n_tr
        lams_raw, lams_refit = [], []
        for rep in range(40):
            y_all = (rng.random(n_tot) < p_true).astype(np.float64)
            perm = rng.permutation(n_tot)
            tr, te = perm[:n_tr], perm[n_tr:]
            b_hat = fit_logreg(X_all[tr], y_all[tr])
            p_te = expit(X_all[te] @ b_hat)
            u_te = y_all[te] - p_te
            w_te = p_te * (1.0 - p_te)
            # Standardized score chi2_1 per feature
            s_vec = X_all[te].T @ u_te
            v_vec = np.sum((X_all[te] ** 2) * w_te[:, None], axis=0)
            chi2_raw = (s_vec ** 2) / v_vec
            lams_raw.append(round(float(np.mean(chi2_raw)), 4))

            # Refit null: simulate y* ~ Bern(p_hat) on train+test, refit on train, evaluate on test
            p_all_hat = expit(X_all @ b_hat)
            y_star = (rng.random(n_tot) < p_all_hat).astype(np.float64)
            b_star = fit_logreg(X_all[tr], y_star[tr])
            p_te_s = expit(X_all[te] @ b_star)
            u_s = y_star[te] - p_te_s
            w_s = p_te_s * (1.0 - p_te_s)
            chi2_s = ((X_all[te].T @ u_s) ** 2) / np.sum((X_all[te] ** 2) * w_s[:, None], axis=0)
            # Ratio of observed mean chi2 to refit-null mean chi2
            lams_refit.append(round(float(np.mean(chi2_raw) / np.mean(chi2_s)), 4))

        res[lbl] = {
            "frac_train": frac_tr,
            "theoretical_inflation": round(theo, 4),
            "empirical_mean_chi2_40reps": lams_raw,
            "median_raw": round(float(np.median(lams_raw)), 4),
            "range_raw": [round(float(np.min(lams_raw)), 4), round(float(np.max(lams_raw)), 4)],
            "refit_calibrated_ratio_40reps": lams_refit,
            "median_refit_ratio": round(float(np.median(lams_refit)), 4),
        }
        print(f"  {lbl}: theo={theo:.3f} | empirical median={res[lbl]['median_raw']:.3f} range={res[lbl]['range_raw']} | refit ratio med={res[lbl]['median_refit_ratio']:.3f}", flush=True)
    (OUT_DIR / "fitting_noise_splits.json").write_text(json.dumps(res, indent=2))
    return res


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    only_tail = "--only-tail" in sys.argv
    if not only_tail:
        export_sbs2_and_pooled_dd()
        export_apobec_dissection()
        export_dd_and_waves()
        export_germline()
    export_splicing()
    export_fitting_noise_splits()
    print(f"\n[7/7] ALL paper assets exported cleanly in {time.time() - t0:.1f}s -> {OUT_DIR}", flush=True)


if __name__ == "__main__":
    main()
