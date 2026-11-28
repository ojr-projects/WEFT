"""Workstream A2: Mechanistic Dose-Response & Specificity Dissection.

Three pre-registered mechanistic tests across BOTH PCAWG validation and independent nonPCAWG WGS:
  1. APOBEC3A/B Hairpin Stem-Length Monotonic Dose-Response:
     - 3-nt loop stem starting at (-4,+2) -> (-5,+3) -> (-6,+4) -> (-7,+5) -> (-8,+6)
     - 4-nt loop stem starting at (-5,+2) -> (-6,+3) -> (-7,+4) -> (-8,+5)
     - Tested on SBS2, SBS13, and negative controls SBS1 & SBS5_C (plus single-trinucleotide TCA).
     - Also dissects the order-3 (-4,-3,+2) synergy by stratifying loop base -3 on stem=0 vs stem>=1.
  2. Hairpin-Independence Test of SBS2 vs SBS13 Downstream (+2..+7) Divergence:
     - Stratified factorial dd (SBS2 vs SBS13) restricted strictly to:
       (a) single trinucleotide TCA only,
       (b) non-hairpin linear DNA only (stem3==0 AND stem4==0),
       (c) joint TCA + non-hairpin (stem3==0 & stem4==0),
       (d) jointly stratified by (trinucleotide x stem3_len).
  3. 10.3-bp Nucleosome Minor-Groove Rotational Phasing Fit (SBS17b, SBS17a, SBS28 vs SBS3_T):
     - Exact sinusoidal period P* and phase phi* fit to 28-position AT vs GC log-OR wave
       in both PCAWG validation and nonPCAWG WGS, plus cross-signature phase & dinucleotide checks.
"""
from __future__ import annotations

import csv
import gzip
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
PCAWG_VAL = REPO_ROOT / "data" / "pcawg" / "cohorts" / "validation"
NONPCAWG_WGS = REPO_ROOT / "data" / "nonpcawg" / "cohorts" / "wgs"
OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "a2_mechanistic"

OFFSETS = list(range(-15, 0)) + list(range(1, 16))
OFF_IDX = {o: i for i, o in enumerate(OFFSETS)}
OFF_STR = ",".join(str(o) for o in OFFSETS)
WC_PAIR = {(0, 3), (3, 0), (1, 2), (2, 1)}  # A-T, T-A, C-G, G-C
B2I = {"A": 0, "C": 1, "G": 2, "T": 3}


def load_cohort_arrays(gz_path: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (seqs_u8 [N,30], labels [N], tri_ids [N]) where tri_id = b(-1)*4 + b(+1)."""
    seqs = []
    labs = []
    lut = np.full(256, 4, dtype=np.uint8)
    for i, ch in enumerate(b"ACGT"):
        lut[ch] = i
    with gzip.open(gz_path, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            seqs.append(p[0].encode("ascii"))
            labs.append(1 if p[1] == "1" else 0)
    raw = np.frombuffer(b"".join(seqs), dtype=np.uint8).reshape(len(seqs), 30)
    arr = lut[raw]
    tri = arr[:, 14].astype(np.int32) * 4 + arr[:, 15].astype(np.int32)
    return arr, np.array(labs, dtype=np.int8), tri


def stem_lengths(arr: np.ndarray, left0: int, right0: int, max_len: int = 5) -> np.ndarray:
    """Contiguous WC stem length starting at (left0, right0) extending outward (-k, +k)."""
    n = len(arr)
    slen = np.zeros(n, dtype=np.int8)
    alive = np.ones(n, dtype=bool)
    for k in range(max_len):
        il = OFF_IDX[left0 - k]
        ir = OFF_IDX[right0 + k]
        wc = (arr[:, il] + arr[:, ir]) == 3  # A(0)+T(3)=3, C(1)+G(2)=3!
        alive &= wc
        slen += alive.astype(np.int8)
    return slen


def odds_ratio_ci(fg_k: int, bg_k: int, fg_0: int, bg_0: int) -> tuple[float, float, float]:
    a, b, c, d = fg_k + 0.5, bg_k + 0.5, fg_0 + 0.5, bg_0 + 0.5
    lor = math.log((a * d) / (b * c))
    se = math.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return math.exp(lor), math.exp(lor - 1.96 * se), math.exp(lor + 1.96 * se)


def run_stem_titration(name: str, gz_path: Path, tca_only: bool = False) -> dict:
    arr, lab, tri = load_cohort_arrays(gz_path)
    if tca_only:
        # TCA -> b(-1)=T(3), b(+1)=A(0) -> tri = 3*4 + 0 = 12
        mask = tri == 12
        arr, lab = arr[mask], lab[mask]
    s3 = stem_lengths(arr, -4, 2, max_len=5)
    s4 = stem_lengths(arr, -5, 2, max_len=5)

    def summarize(sl: np.ndarray) -> list[dict]:
        rows = []
        fg0 = int(np.sum((lab == 1) & (sl == 0)))
        bg0 = int(np.sum((lab == 0) & (sl == 0)))
        for k in range(6):
            fgk = int(np.sum((lab == 1) & (sl == k)))
            bgk = int(np.sum((lab == 0) & (sl == k)))
            or_v, lo, hi = (1.0, 1.0, 1.0) if k == 0 else odds_ratio_ci(fgk, bgk, fg0, bg0)
            rows.append({
                "stem_len": k, "fg": fgk, "bg": bgk,
                "fg_pct": round(100.0 * fgk / max(int(np.sum(lab == 1)), 1), 3),
                "or": round(or_v, 3), "ci95": [round(lo, 3), round(hi, 3)],
            })
        return rows

    # Dissect order-3 (-4,-3,+2): base at loop pos -3 stratified by stem3==0 vs stem3>=1
    b_m3 = arr[:, OFF_IDX[-3]]
    loop_m3 = {}
    for st_lbl, st_mask in (("non_wc_stem0", s3 == 0), ("wc_stem1plus", s3 >= 1), ("wc_stem3plus", s3 >= 3)):
        sub = {}
        fg_tot = int(np.sum((lab == 1) & st_mask))
        bg_tot = int(np.sum((lab == 0) & st_mask))
        for bi, bch in enumerate("ACGT"):
            fg_b = int(np.sum((lab == 1) & st_mask & (b_m3 == bi)))
            bg_b = int(np.sum((lab == 0) & st_mask & (b_m3 == bi)))
            or_v, lo, hi = odds_ratio_ci(fg_b, bg_b, fg_tot - fg_b, bg_tot - bg_b)
            sub[bch] = {"fg": fg_b, "or": round(or_v, 3), "ci95": [round(lo, 3), round(hi, 3)]}
        loop_m3[st_lbl] = sub

    return {
        "name": name, "tca_only": tca_only,
        "n_fg": int(np.sum(lab == 1)), "n_bg": int(np.sum(lab == 0)),
        "loop3_stem": summarize(s3),
        "loop4_stem": summarize(s4),
        "loop_m3_by_stem3": loop_m3,
    }


def run_weft_factorial_arrays(
    arr_a: np.ndarray, lab_a: np.ndarray, st_a: np.ndarray,
    arr_b: np.ndarray, lab_b: np.ndarray, st_b: np.ndarray,
    out_prefix: Path, seed: int = 777,
) -> dict:
    out_prefix.parent.mkdir(parents=True, exist_ok=True)
    tmp_gz = out_prefix.with_suffix(".input.tsv.gz")
    chars = np.frombuffer(b"ACGTN", dtype=np.uint8)
    with gzip.open(tmp_gz, "wt", compresslevel=1) as gz:
        for cond, arr, lab, st in ((0, arr_a, lab_a, st_a), (1, arr_b, lab_b, st_b)):
            for i in range(len(arr)):
                s = chars[arr[i]].tobytes().decode("ascii")
                gz.write(f"{s}\t{cond}\t{int(lab[i])}\t{st[i]}\n")

    cmd = [
        str(WEFT_BIN), "factorial",
        "--input", str(tmp_gz),
        "--offsets", OFF_STR,
        "--exclude-offsets", "-1,1",
        "--n-perm", "1000",
        "--seed", str(seed),
        "--threads", "16",
        "--output-prefix", str(out_prefix),
        "--quiet",
    ]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"weft factorial failed: {r.stderr}")
    tmp_gz.unlink(missing_ok=True)

    summary = json.loads(Path(f"{out_prefix}.summary.json").read_text())
    with open(f"{out_prefix}.order2.tsv") as f:
        rows = [x for x in csv.DictReader(f, delimiter="\t") if x["excluded"] != "1"]
    sig = sorted([x for x in rows if float(x["p_adj"]) <= 0.05], key=lambda x: -float(x["g2_dd"]))
    by_k = {(int(x["off1"]), int(x["off2"])): x for x in rows}
    key_pairs = {}
    for kp in ((2, 3), (2, 4), (3, 4), (5, 6), (6, 7), (-3, -2), (-4, 2)):
        if kp in by_k:
            key_pairs[str(kp)] = {
                "g2_dd": round(float(by_k[kp]["g2_dd"]), 2),
                "p_adj": float(by_k[kp]["p_adj"]),
                "lor_diff_16": [round(float(v), 4) for v in by_k[kp]["lor_diff_16"].split(",")],
            }
    return {
        "n_a_fg": int(np.sum(lab_a == 1)), "n_b_fg": int(np.sum(lab_b == 1)),
        "n_strata": summary["n_strata"],
        "q80": round(float(summary["perm_max_o2_q80"]), 2),
        "lam2": round(float(summary["lambda_2"]), 3),
        "n_sig_o2": len(sig),
        "top_o2": [(int(x["off1"]), int(x["off2"]), round(float(x["g2_dd"]), 1), float(x["p_adj"])) for x in sig[:8]],
        "key_pairs": key_pairs,
    }


def fit_nucleosome_wave(o1_tsv: Path) -> dict:
    """Fit AT-enrichment log-OR across 28 flanking offsets (-15..-2, +2..+15) to sinusoid."""
    offs = []
    at_lor = []
    with open(o1_tsv) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["excluded"] == "1":
                continue
            off = int(r["offset"])
            # Note: in weft discrete order1.tsv, cA_* = foreground (group=1), cB_* = background (group=0)!
            fg_at = float(r["cA_A"]) + float(r["cA_T"]) + 0.5
            fg_gc = float(r["cA_C"]) + float(r["cA_G"]) + 0.5
            bg_at = float(r["cB_A"]) + float(r["cB_T"]) + 0.5
            bg_gc = float(r["cB_C"]) + float(r["cB_G"]) + 0.5
            offs.append(off)
            at_lor.append(math.log((fg_at / fg_gc) / (bg_at / bg_gc)))
    x = np.array(offs, dtype=np.float64)
    y = np.array(at_lor, dtype=np.float64)

    # Scan period P in [7.5, 14.0] step 0.05 bp via exact linear least squares [1, cos(wx), sin(wx)]
    best = {"r2": -1.0}
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    for P in np.linspace(7.5, 14.0, 131):
        w = 2.0 * math.pi / P
        X = np.column_stack([np.ones_like(x), np.cos(w * x), np.sin(w * x)])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        pred = X @ beta
        ss_res = float(np.sum((y - pred) ** 2))
        r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
        if r2 > best["r2"]:
            amp = math.hypot(beta[1], beta[2])
            # phase such that cos(w*x - phi) peaks at x = phi/w
            phi = math.atan2(beta[2], beta[1])
            peak_pos = phi / w
            best = {
                "period_bp": round(float(P), 2),
                "r2": round(float(r2), 4),
                "amplitude_lor": round(float(amp), 4),
                "mean_lor": round(float(beta[0]), 4),
                "peak_offset_near0_bp": round(float(peak_pos), 2),
                "phase_rad": round(float(phi), 3),
                "offsets": [int(v) for v in offs],
                "at_lor": [round(float(v), 4) for v in at_lor],
            }
    return best


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # =========================================================================
    # TEST 1: APOBEC Hairpin Stem-Length Monotonic Dose-Response
    # =========================================================================
    print("\n=== TEST 1: APOBEC Hairpin Stem-Length Monotonic Dose-Response ===", flush=True)
    titration = {}
    targets = [
        ("PCAWG_val_SBS2", PCAWG_VAL / "SBS2.tsv.gz", False),
        ("PCAWG_val_SBS13", PCAWG_VAL / "SBS13.tsv.gz", False),
        ("PCAWG_val_SBS1_negctrl", PCAWG_VAL / "SBS1.tsv.gz", False),
        ("PCAWG_val_SBS5C_negctrl", PCAWG_VAL / "SBS5_C.tsv.gz", False),
        ("nonPCAWG_SBS2", NONPCAWG_WGS / "SBS2.tsv.gz", False),
        ("nonPCAWG_SBS13", NONPCAWG_WGS / "SBS13.tsv.gz", False),
        ("nonPCAWG_SBS2_TCA", NONPCAWG_WGS / "SBS2.tsv.gz", True),
        ("nonPCAWG_SBS13_TCA", NONPCAWG_WGS / "SBS13.tsv.gz", True),
        ("nonPCAWG_SBS1_negctrl", NONPCAWG_WGS / "SBS1.tsv.gz", False),
        ("nonPCAWG_SBS5C_negctrl", NONPCAWG_WGS / "SBS5_C.tsv.gz", False),
    ]
    for name, path, tca in targets:
        res = run_stem_titration(name, path, tca_only=tca)
        titration[name] = res
        ors3 = " -> ".join(f"L{r['stem_len']}:{r['or']:.2f}x" for r in res["loop3_stem"])
        ors4 = " -> ".join(f"L{r['stem_len']}:{r['or']:.2f}x" for r in res["loop4_stem"])
        print(f"  {name:25s} (n={res['n_fg']:6,d}) | 3nt-loop: {ors3}", flush=True)
        if "SBS2" in name or "SBS13" in name:
            print(f"  {'':25s}              | 4nt-loop: {ors4}", flush=True)
            m0 = res["loop_m3_by_stem3"]["non_wc_stem0"]
            m3 = res["loop_m3_by_stem3"]["wc_stem3plus"]
            print(
                f"  {'':25s}              | loop(-3) OR | stem=0: A={m0['A']['or']:.2f} C={m0['C']['or']:.2f} G={m0['G']['or']:.2f} T={m0['T']['or']:.2f} "
                f"| stem>=3: A={m3['A']['or']:.2f} C={m3['C']['or']:.2f} G={m3['G']['or']:.2f} T={m3['T']['or']:.2f}",
                flush=True,
            )

    # =========================================================================
    # TEST 2: Hairpin-Independence Test of SBS2 vs SBS13 Downstream Divergence
    # =========================================================================
    print("\n=== TEST 2: SBS2 vs SBS13 Downstream Divergence Inside Fixed Stem Length & Single Trinucleotide TCA ===", flush=True)
    dd_dissect = {}
    for tag, p2, p13 in (
        ("PCAWG_val", PCAWG_VAL / "SBS2.tsv.gz", PCAWG_VAL / "SBS13.tsv.gz"),
        ("nonPCAWG", NONPCAWG_WGS / "SBS2.tsv.gz", NONPCAWG_WGS / "SBS13.tsv.gz"),
    ):
        a2, l2, t2 = load_cohort_arrays(p2)
        a13, l13, t13 = load_cohort_arrays(p13)
        s3_2 = stem_lengths(a2, -4, 2, max_len=5)
        s4_2 = stem_lengths(a2, -5, 2, max_len=5)
        s3_13 = stem_lengths(a13, -4, 2, max_len=5)
        s4_13 = stem_lengths(a13, -5, 2, max_len=5)

        # (a) Jointly stratified by (trinucleotide x min(stem3, 3))
        st_joint_2 = np.array([f"t{t2[i]}_s{min(int(s3_2[i]), 3)}" for i in range(len(a2))])
        st_joint_13 = np.array([f"t{t13[i]}_s{min(int(s3_13[i]), 3)}" for i in range(len(a13))])
        r_joint = run_weft_factorial_arrays(
            a2, l2, st_joint_2, a13, l13, st_joint_13,
            OUT_DIR / "dd_dissect" / f"{tag}_SBS2_vs_SBS13_joint_tri_stem", seed=810,
        )

        # (b) Strictly non-hairpin linear DNA: stem3 == 0 AND stem4 == 0
        m2_lin = (s3_2 == 0) & (s4_2 == 0)
        m13_lin = (s3_13 == 0) & (s4_13 == 0)
        r_lin = run_weft_factorial_arrays(
            a2[m2_lin], l2[m2_lin], np.array([f"t{v}" for v in t2[m2_lin]]),
            a13[m13_lin], l13[m13_lin], np.array([f"t{v}" for v in t13[m13_lin]]),
            OUT_DIR / "dd_dissect" / f"{tag}_SBS2_vs_SBS13_linear_stem0", seed=811,
        )

        # (c) Single trinucleotide TCA AND strictly non-hairpin (stem3 == 0 & stem4 == 0)!
        m2_tca_lin = m2_lin & (t2 == 12)
        m13_tca_lin = m13_lin & (t13 == 12)
        r_tca_lin = run_weft_factorial_arrays(
            a2[m2_tca_lin], l2[m2_tca_lin], np.full(int(np.sum(m2_tca_lin)), "TCA"),
            a13[m13_tca_lin], l13[m13_tca_lin], np.full(int(np.sum(m13_tca_lin)), "TCA"),
            OUT_DIR / "dd_dissect" / f"{tag}_SBS2_vs_SBS13_TCA_stem0", seed=812,
        )

        # (d) Strictly strong hairpin only: stem3 >= 2
        m2_hp = s3_2 >= 2
        m13_hp = s3_13 >= 2
        r_hp = run_weft_factorial_arrays(
            a2[m2_hp], l2[m2_hp], np.array([f"t{t2[i]}_s{min(int(s3_2[i]), 4)}" for i in np.flatnonzero(m2_hp)]),
            a13[m13_hp], l13[m13_hp], np.array([f"t{t13[i]}_s{min(int(s3_13[i]), 4)}" for i in np.flatnonzero(m13_hp)]),
            OUT_DIR / "dd_dissect" / f"{tag}_SBS2_vs_SBS13_hairpin_stem2plus", seed=813,
        )

        # Compare (+2,+3) lor_diff_16 between linear stem=0 and hairpin stem>=2!
        v_lin = np.array(r_lin["key_pairs"]["(2, 3)"]["lor_diff_16"])
        v_hp = np.array(r_hp["key_pairs"]["(2, 3)"]["lor_diff_16"])
        r_lin_vs_hp = float(np.corrcoef(v_lin, v_hp)[0, 1])

        dd_dissect[tag] = {
            "joint_tri_stem": r_joint,
            "linear_stem0": r_lin,
            "tca_linear_stem0": r_tca_lin,
            "hairpin_stem2plus": r_hp,
            "r16_pos23_linear_vs_hairpin": round(r_lin_vs_hp, 4),
        }
        for sub_name, sub_r in (
            ("joint (tri x stem)", r_joint),
            ("linear (stem3=0 & stem4=0)", r_lin),
            ("TCA + linear (stem=0)", r_tca_lin),
            ("hairpin (stem3>=2)", r_hp),
        ):
            p23 = sub_r["key_pairs"]["(2, 3)"]
            p67 = sub_r["key_pairs"]["(6, 7)"]
            print(
                f"  [{tag:9s}] {sub_name:28s} (n={sub_r['n_a_fg']:5,d} vs {sub_r['n_b_fg']:5,d}): "
                f"q80={sub_r['q80']:4.1f}, sig={sub_r['n_sig_o2']:2d} | (+2,+3) G2={p23['g2_dd']:5.1f} (p={p23['p_adj']:.2e}) | (+6,+7) G2={p67['g2_dd']:4.1f} (p={p67['p_adj']:.2e})",
                flush=True,
            )
        print(f"  [{tag:9s}] (+2,+3) 16-cell lor_diff correlation (linear stem=0 vs hairpin stem>=2): r = {r_lin_vs_hp:+.4f}", flush=True)

    # =========================================================================
    # TEST 3: 10.3-bp Nucleosome Minor-Groove Rotational Phasing Fit
    # =========================================================================
    print("\n=== TEST 3: 10.3-bp Nucleosome Rotational Phasing Fit (SBS17b, SBS17a, SBS28 vs SBS3_T) ===", flush=True)
    wave_targets = [
        ("PCAWG_val_SBS17b", REPO_ROOT / "benchmarks/results/p5_pcawg/validation/SBS17b.order1.tsv"),
        ("PCAWG_val_SBS17a", REPO_ROOT / "benchmarks/results/p5_pcawg/validation/SBS17a.order1.tsv"),
        ("PCAWG_val_SBS3_T_ctrl", REPO_ROOT / "benchmarks/results/p5_pcawg/validation/SBS3_T.order1.tsv"),
        ("nonPCAWG_SBS17b", REPO_ROOT / "benchmarks/results/a1_nonpcawg/wgs_scan/SBS17b.order1.tsv"),
        ("nonPCAWG_SBS17a", REPO_ROOT / "benchmarks/results/a1_nonpcawg/wgs_scan/SBS17a.order1.tsv"),
        ("nonPCAWG_SBS28", REPO_ROOT / "benchmarks/results/a1_nonpcawg/wgs_scan/SBS28.order1.tsv"),
        ("nonPCAWG_SBS3_T_ctrl", REPO_ROOT / "benchmarks/results/a1_nonpcawg/wgs_scan/SBS3_T.order1.tsv"),
    ]
    waves = {}
    for wname, wpath in wave_targets:
        w = fit_nucleosome_wave(wpath)
        waves[wname] = w
        print(
            f"  {wname:24s} | P*={w['period_bp']:5.2f} bp | R²={w['r2']:.4f} | amp={w['amplitude_lor']:.4f} LOR | peak_near_0={w['peak_offset_near0_bp']:+5.2f} bp",
            flush=True,
        )

    # Cross-correlations of 28-pos AT-enrichment waves
    r_17b_pc_np = float(np.corrcoef(waves["PCAWG_val_SBS17b"]["at_lor"], waves["nonPCAWG_SBS17b"]["at_lor"])[0, 1])
    r_17b_17a = float(np.corrcoef(waves["nonPCAWG_SBS17b"]["at_lor"], waves["nonPCAWG_SBS17a"]["at_lor"])[0, 1])
    r_17b_28 = float(np.corrcoef(waves["nonPCAWG_SBS17b"]["at_lor"], waves["nonPCAWG_SBS28"]["at_lor"])[0, 1])
    print(f"  -> AT-wave cross-corr: PCAWG vs nonPCAWG SBS17b r={r_17b_pc_np:+.4f} | SBS17b vs SBS17a r={r_17b_17a:+.4f} | SBS17b vs SBS28 r={r_17b_28:+.4f}", flush=True)

    out = {
        "stem_titration": titration,
        "sbs2_vs_sbs13_dissection": dd_dissect,
        "nucleosome_waves": waves,
        "wave_corrs": {
            "pcawg_vs_nonpcawg_sbs17b": round(r_17b_pc_np, 4),
            "nonpcawg_sbs17b_vs_sbs17a": round(r_17b_17a, 4),
            "nonpcawg_sbs17b_vs_sbs28": round(r_17b_28, 4),
        },
        "elapsed_sec": round(time.time() - t0, 1),
    }
    (OUT_DIR / "a2_summary.json").write_text(json.dumps(out, indent=2))
    print(f"\nWorkstream A2 complete in {time.time()-t0:.1f}s! Saved to {OUT_DIR / 'a2_summary.json'}", flush=True)


if __name__ == "__main__":
    main()
