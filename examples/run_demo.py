#!/usr/bin/env python3
"""WEFT v1.0.0 Reproducible <5-Second Quickstart Demo (all 3 modes).

Generates three compact synthetic DNA benchmarks with known ground truth and runs the
compiled `weft` Rust CLI across all three modes:
  1. `discrete`  — detects a zero-marginal Watson-Crick hairpin pair (-4, +2) that
                   order-1 additive models (PWMs / pmsignature) are blind to.
  2. `factorial` — exact stratified S x 2 x 2 x 4^k difference-in-differences (`dd`)
                   cancels a shared background pair (-3, +3) and isolates condition-
                   specific epistasis (+2, +4).
  3. `continuous --score-input` — calibrated latent-scale Fisher score residual audit
                   of a deliberately miscalibrated binary model across 64 p-quantile
                   strata, isolating a single omitted interaction (-2, +2).

Usage:
  python examples/run_demo.py
"""
from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
BASES = np.array(list("ACGT"))


def rand_seqs(rng: np.random.Generator, n: int, length: int) -> np.ndarray:
    return rng.integers(0, 4, size=(n, length), dtype=np.int8)


def arr_to_strs(arr: np.ndarray) -> list[str]:
    return ["".join(row) for row in BASES[arr]]


def run_weft(args: list[str]) -> dict:
    proc = subprocess.run([str(WEFT_BIN), *args], capture_output=True, text=True, check=True)
    if proc.stderr.strip():
        print(" ", proc.stderr.strip())
    out_idx = args.index("-o") + 1
    prefix = Path(args[out_idx])
    return json.loads(Path(f"{prefix}.summary.json").read_text())


def main() -> None:
    if not WEFT_BIN.exists():
        print(f"ERROR: {WEFT_BIN} not found. Build first with: cd rust && cargo build --release", file=sys.stderr)
        sys.exit(1)

    t0 = time.time()
    rng = np.random.default_rng(20261129)

    with tempfile.TemporaryDirectory(prefix="weft_demo_") as tmp:
        tmp_p = Path(tmp)

        # ------------------------------------------------------------------
        # 1. DISCRETE MODE: zero-marginal Watson-Crick pair (-4, +2) in L=16
        # ------------------------------------------------------------------
        print("\n[1/3] Discrete 2x4^k IPF + Amari KL (planted zero-marginal WC pair (-4, +2))")
        n_half = 5000
        bg = rand_seqs(rng, n_half, 16)
        fg = rand_seqs(rng, n_half, 16)
        # Offsets for L=16 are -8..-1, +1..+8 -> -4 is idx 4, +2 is idx 9
        flip = rng.random(n_half) < 0.35
        fg[flip, 9] = 3 - fg[flip, 4]  # A<->T, C<->G exact zero-marginal WC pairing
        inp1 = tmp_p / "discrete.tsv"
        with inp1.open("w") as f:
            f.write("seq\tgroup\tstratum\n")
            for s in arr_to_strs(bg):
                f.write(f"{s}\t0\ts0\n")
            for s in arr_to_strs(fg):
                f.write(f"{s}\t1\ts0\n")
        pref1 = tmp_p / "discrete_out"
        s1 = run_weft(["discrete", "-i", str(inp1), "-o", str(pref1), "--max-order", "2", "--n-perm", "500", "--seed", "1"])
        o2_lines = Path(f"{pref1}.order2.tsv").read_text().splitlines()
        hits1 = [ln.split("\t") for ln in o2_lines[1:] if float(ln.split("\t")[6]) <= 0.05]
        print(f"  weft_version={s1['weft_version']} | o1_hits={s1['sig_005_o1']}/16 | o2_hits={s1['sig_005_o2']}/120")
        assert s1["sig_005_o1"] == 0, f"Expected 0 order-1 hits, got {s1['sig_005_o1']}"
        assert any(c[2] == "-4" and c[3] == "2" for c in hits1), "Failed to recover (-4, +2) WC pair"
        top = next(c for c in hits1 if c[2] == "-4" and c[3] == "2")
        print(f"  Recovered (-4, +2): G2={float(top[4]):.1f}, p_adj={float(top[6]):.4g}, wc_lor={float(top[14]):+.3f}")

        # ------------------------------------------------------------------
        # 2. FACTORIAL DD MODE: cancel shared (-3,+3), isolate cond-1 (+2,+4)
        # ------------------------------------------------------------------
        print("\n[2/3] Stratified Factorial Sx2x2x4^k dd (shared (-3,+3) cancels; cond-1 (+2,+4) isolated)")
        n_cell = 4000
        # L=12 -> offsets -6..-1, +1..+6 -> -3 is idx 3, +3 is idx 8, +2 is idx 7, +4 is idx 9
        inp2 = tmp_p / "factorial.tsv"
        with inp2.open("w") as f:
            f.write("seq\tcond\tgroup\tstratum\n")
            for cond in (0, 1):
                for grp in (0, 1):
                    arr = rand_seqs(rng, n_cell, 12)
                    if grp == 1:
                        m_shared = rng.random(n_cell) < 0.35
                        arr[m_shared, 8] = 3 - arr[m_shared, 3]  # shared across both conditions
                        if cond == 1:
                            m_spec = rng.random(n_cell) < 0.40
                            arr[m_spec, 9] = arr[m_spec, 7]  # homotypic (+2, +4) in cond 1 only
                    for row, s in zip(arr, arr_to_strs(arr)):
                        tri = int(row[5]) * 4 + int(row[6])  # (-1, +1) stratum
                        f.write(f"{s}\t{cond}\t{grp}\tt{tri}\n")
        pref2 = tmp_p / "factorial_out"
        s2 = run_weft([
            "factorial", "-i", str(inp2), "-o", str(pref2),
            "--max-order", "2", "--n-perm", "500", "--exclude-offsets", "-1,1", "--seed", "2",
        ])
        o2_dd = Path(f"{pref2}.order2.tsv").read_text().splitlines()
        hits2 = [ln.split("\t") for ln in o2_dd[1:] if ln.split("\t")[12] == "0" and float(ln.split("\t")[6]) <= 0.05]
        print(f"  stratified_stat={s2['stratified_stat']} | o1_dd={s2['sig_005_o1']} | o2_dd={s2['sig_005_o2']}")
        assert any(c[2] == "2" and c[3] == "4" for c in hits2), "Failed to isolate (+2, +4)"
        assert not any(c[2] == "-3" and c[3] == "3" for c in hits2), "Shared (-3, +3) should have cancelled"
        top2 = next(c for c in hits2 if c[2] == "2" and c[3] == "4")
        print(f"  Isolated (+2, +4): G2_dd={float(top2[4]):.1f}, p_adj={float(top2[6]):.4g} | shared (-3, +3) cleanly cancelled")

        # ------------------------------------------------------------------
        # 3. CONTINUOUS SCORE-INPUT MODE: miscalibrated binary residual audit
        # ------------------------------------------------------------------
        print("\n[3/3] Calibrated Latent-Scale Fisher Score Audit (--score-input, 64 p-quantile strata)")
        n_aud = 12000
        arr3 = rand_seqs(rng, n_aud, 12)  # offsets -6..-1, +1..+6; -2 is idx 4, +2 is idx 7
        eta_model = -0.8 + 0.9 * (arr3[:, 5] == 0) - 0.7 * (arr3[:, 6] == 2)
        eta_true = eta_model + 1.1 * ((arr3[:, 4] + arr3[:, 7]) == 3)  # omitted (-2, +2) WC term
        p_true = 1.0 / (1.0 + np.exp(-eta_true))
        y_obs = (rng.random(n_aud) < p_true).astype(np.float64)
        # Deliberately miscalibrated predicted probability (wrong slope & intercept)
        p_hat = 1.0 / (1.0 + np.exp(-(0.6 * eta_model + 0.4)))
        u_score = y_obs - p_hat
        w_fisher = p_hat * (1.0 - p_hat)
        edges = np.quantile(p_hat, np.linspace(0.0, 1.0, 65))
        strata = np.clip(np.searchsorted(edges[1:-1], p_hat, side="right"), 0, 63)
        inp3 = tmp_p / "audit.tsv"
        with inp3.open("w") as f:
            f.write("seq\tscore\tstratum\tweight\n")
            for s, u, st, w in zip(arr_to_strs(arr3), u_score, strata, w_fisher):
                f.write(f"{s}\t{u:.6f}\tq{int(st)}\t{w:.6f}\n")
        pref3 = tmp_p / "audit_out"
        s3 = run_weft([
            "continuous", "-i", str(inp3), "-o", str(pref3),
            "--score-input", "--max-order", "2", "--n-perm", "500", "--seed", "3",
        ])
        o2_aud = Path(f"{pref3}.order2.tsv").read_text().splitlines()
        hits3 = [ln.split("\t") for ln in o2_aud[1:] if float(ln.split("\t")[7]) <= 0.05]
        print(
            f"  W_tot={s3['total_weight']:.1f} | eff_n={s3['eff_n']:.0f} | q80=({s3['perm_max_o1_q80']:.2f},{s3['perm_max_o2_q80']:.2f}) | "
            f"o1_hits={s3['sig_005_o1']}/12 | o2_hits={s3['sig_005_o2']}/66"
        )
        assert s3["sig_005_o1"] == 0, f"Miscalibration leaked into o1: {s3['sig_005_o1']}"
        assert len(hits3) == 1 and hits3[0][2] == "-2" and hits3[0][3] == "2", f"Unexpected o2 hits: {hits3}"
        print(f"  Isolated omitted (-2, +2): F2={float(hits3[0][4]):.2f}, p_adj={float(hits3[0][7]):.4g} (0 false calls despite broken link)")

    print(f"\nALL 3 DEMO MODES PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
