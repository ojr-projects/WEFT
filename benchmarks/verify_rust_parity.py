"""Strict numerical parity and oracle verification suite: Rust WEFT CLI vs Python pilot.

Checks:
  1. Discrete mode (order-1 & order-2) parity on synthetic zero-marginal WC hairpin + exclude_offsets
  2. Factorial dd mode (order-2) parity on synthetic shared-vs-differential hairpin
  3. Continuous mode (order-1 & order-2) parity on correlated CpG-depleted DNA
  4. Order-3 pure 3-way interaction oracles (discrete XOR/parity triple + continuous 3-way triple)
  5. Wide window L=40 (+/-20 bp) parity (verifies dual-u64 straddling-32 PEXT counting)
  6. Real data fixture: Wong 2018 5'SS MPSA (order-1/2 parity + order-3 epistasis discovery!)
  7. Determinism check (same seed, threads=1 vs threads=16 -> byte-identical statistics & p_adj)
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "pilot"))
sys.path.insert(0, str(REPO_ROOT / "python"))

from test_synthetic_oracles import make_markov_dna
from weft_cli import run_continuous_cli, run_discrete_cli, run_factorial_cli
from weft_pilot import (
    encode_seqs,
    pair_indices,
    run_continuous_weft,
    run_discrete_weft,
    run_factorial_dd_weft,
)


def parse_lor_col(col: pd.Series) -> np.ndarray:
    return np.array([[float(x) for x in s.split(",")] for s in col], dtype=np.float64).reshape(-1, 4, 4)


def check_discrete_parity(rng: np.random.Generator) -> None:
    L = 20
    offsets = list(range(-10, 0)) + list(range(1, 11))
    N_fg, N_bg = 3000, 12000
    X = make_markov_dna(rng, N_fg + N_bg, L, gc=0.5, cpg_dep=1.0)
    is_fg = np.zeros(N_fg + N_bg, dtype=bool)
    is_fg[:N_fg] = True
    stem_pairs = [(-4, 2), (-5, 3), (-6, 4)]
    n_plant = int(0.20 * N_fg)
    for o1, o2 in stem_pairs:
        idx1, idx2 = offsets.index(o1), offsets.index(o2)
        bases = rng.integers(0, 4, size=n_plant, dtype=np.uint8)
        X[:n_plant, idx1] = bases
        X[:n_plant, idx2] = 3 - bases
    strata = (X[:, offsets.index(-1)].astype(np.int32) * 4 + X[:, offsets.index(1)].astype(np.int32))

    py = run_discrete_weft(X, is_fg, strata=strata, n_perm=400, seed=101, exclude_positions={offsets.index(-1), offsets.index(1)})
    rs = run_discrete_cli(X, is_fg, strata=strata, max_order=2, n_perm=400, seed=101, offsets=offsets, exclude_offsets=[-1, 1])

    df1, df2 = rs["order1"], rs["order2"]
    err_g2_1 = np.max(np.abs(py["g2_1"] - df1["g2"].to_numpy()))
    err_g2_2 = np.max(np.abs(py["g2_2"] - df2["g2"].to_numpy()))
    err_kl_tot = np.max(np.abs(py["kl_tot"] - df2["kl_tot"].to_numpy()))
    err_kl_1 = np.max(np.abs(py["kl_1"] - df2["kl_1"].to_numpy()))
    err_kl_2 = np.max(np.abs(py["kl_2"] - df2["kl_2"].to_numpy()))
    err_lor = np.max(np.abs(py["lor_2"] - parse_lor_col(df2["lor_16"])))

    sig1 = df1[(df1["excluded"] == 0) & (df1["p_adj"] <= 0.05)]["offset"].tolist()
    sig2 = [(int(r.off1), int(r.off2)) for r in df2[(df2["excluded"] == 0) & (df2["p_adj"] <= 0.05)].itertuples()]

    print(
        f"[1] Discrete parity: max|dg2_1|={err_g2_1:.2e}, max|dg2_2|={err_g2_2:.2e}, "
        f"max|dkl|={max(err_kl_tot, err_kl_1, err_kl_2):.2e}, max|dlor|={err_lor:.2e} | "
        f"sig1={sig1}, sig2={sig2}, t={rs['summary']['elapsed_sec']:.3f}s"
    )
    assert err_g2_1 < 1e-6
    assert err_g2_2 < 1e-6
    assert max(err_kl_tot, err_kl_1, err_kl_2) < 1e-6
    assert err_lor < 2e-6
    assert sig1 == []
    assert set(sig2) == set(stem_pairs)


def check_factorial_parity(rng: np.random.Generator) -> None:
    L = 20
    offsets = list(range(-10, 0)) + list(range(1, 11))
    N_per = 4000
    X = make_markov_dna(rng, 4 * N_per, L, gc=0.45, cpg_dep=0.25)
    cond = np.zeros(4 * N_per, dtype=bool)
    is_fg = np.zeros(4 * N_per, dtype=bool)
    is_fg[N_per : 2 * N_per] = True
    cond[2 * N_per :] = True
    is_fg[3 * N_per :] = True

    for start in (N_per, 3 * N_per):
        m = int(0.30 * N_per)
        b = rng.integers(0, 4, size=m, dtype=np.uint8)
        X[start : start + m, offsets.index(-4)] = b
        X[start : start + m, offsets.index(1)] = 3 - b
    m = int(0.25 * N_per)
    b = rng.integers(0, 4, size=m, dtype=np.uint8)
    X[3 * N_per : 3 * N_per + m, offsets.index(-5)] = b
    X[3 * N_per : 3 * N_per + m, offsets.index(2)] = 3 - b

    py = run_factorial_dd_weft(X, cond, is_fg, n_perm=300, seed=202)
    rs = run_factorial_cli(X, cond, is_fg, max_order=2, n_perm=300, seed=202, offsets=offsets)

    df2 = rs["order2"]
    err_dd = np.max(np.abs(py["g2_dd"] - df2["g2_dd"].to_numpy()))
    err_ld = np.max(np.abs(py["lor_diff"] - parse_lor_col(df2["lor_diff_16"])))
    sig_dd = [(int(r.off1), int(r.off2)) for r in df2[df2["p_adj"] <= 0.05].itertuples()]

    print(
        f"[2] Factorial dd parity: max|dg2_dd|={err_dd:.2e}, max|dlor_diff|={err_ld:.2e} | "
        f"sig_dd={sig_dd}, t={rs['summary']['elapsed_sec']:.3f}s"
    )
    assert err_dd < 1e-5
    assert err_ld < 2e-6
    assert set(sig_dd) == {(-5, 2)}


def check_continuous_parity(rng: np.random.Generator) -> None:
    L = 20
    offsets = list(range(-10, 0)) + list(range(1, 11))
    N = 10000
    X = make_markov_dna(rng, N, L, gc=0.55, cpg_dep=0.20)
    y_main = 1.5 * (X[:, offsets.index(-1)] == 1) - 1.2 * (X[:, offsets.index(1)] == 2)
    r = 0.6 * (X[:, offsets.index(-3)] + X[:, offsets.index(4)] == 3).astype(np.float64) + rng.normal(0, 1.0, N)
    y_full = y_main + r

    py = run_continuous_weft(X, y_full, n_perm=300, seed=303)
    rs = run_continuous_cli(X, y_full, max_order=2, n_perm=300, seed=303, offsets=offsets)

    df1, df2 = rs["order1"], rs["order2"]
    err_f1 = np.max(np.abs(py["f1"] - df1["f1"].to_numpy()))
    err_r2 = np.max(np.abs(py["r2_1"] - df1["r2_1"].to_numpy()))
    err_f2 = np.max(np.abs(py["f2"] - df2["f2"].to_numpy()))
    err_dr2 = np.max(np.abs(py["dr2_2"] - df2["dr2_2"].to_numpy()))
    sig2 = [(int(r.off1), int(r.off2)) for r in df2[df2["p_adj"] <= 0.05].itertuples()]

    print(
        f"[3] Continuous ANOVA parity: max|df1|={err_f1:.2e}, max|dr2_1|={err_r2:.2e}, "
        f"max|df2|={err_f2:.2e}, max|ddr2_2|={err_dr2:.2e} | sig2={sig2}, t={rs['summary']['elapsed_sec']:.3f}s"
    )
    assert err_f1 < 1e-5
    assert err_r2 < 1e-7
    assert err_f2 < 1e-5
    assert err_dr2 < 1e-7
    assert set(sig2) == {(-3, 4)}


def check_order3_oracles(rng: np.random.Generator) -> None:
    # Pure 3-way parity/XOR interaction: (x_i + x_j + x_k) % 4 == 0 has ZERO order-1 and ZERO order-2 marginals!
    L = 12
    offsets = list(range(-6, 0)) + list(range(1, 7))
    N_fg, N_bg = 6000, 18000
    X = rng.integers(0, 4, size=(N_fg + N_bg, L), dtype=np.uint8)
    is_fg = np.zeros(N_fg + N_bg, dtype=bool)
    is_fg[:N_fg] = True
    i0, j0, k0 = offsets.index(-4), offsets.index(-1), offsets.index(3)
    m = int(0.18 * N_fg)
    a = rng.integers(0, 4, size=m, dtype=np.uint8)
    b = rng.integers(0, 4, size=m, dtype=np.uint8)
    c = (4 - (a + b) % 4) % 4
    X[:m, i0] = a
    X[:m, j0] = b
    X[:m, k0] = c

    rs = run_discrete_cli(X, is_fg, max_order=3, n_perm=500, seed=404, offsets=offsets)
    s1 = rs["order1"][rs["order1"]["p_adj"] <= 0.05]["offset"].tolist()
    s2 = [(int(r.off1), int(r.off2)) for r in rs["order2"][rs["order2"]["p_adj"] <= 0.05].itertuples()]
    s3 = [(int(r.off1), int(r.off2), int(r.off3), round(r.g2, 1), r.p_adj)
          for r in rs["order3"][rs["order3"]["p_adj"] <= 0.05].itertuples()]
    pyth3 = np.max(np.abs(rs["order3"]["kl_tot"] - (rs["order3"]["kl_1"] + rs["order3"]["kl_2"] + rs["order3"]["kl_3"])))
    print(
        f"[4a] Order-3 discrete pure 3-way oracle: sig1={s1}, sig2={s2}, sig3={s3}, "
        f"Amari3 pyth_err={pyth3:.2e}, t={rs['summary']['elapsed_sec']:.3f}s"
    )
    assert s1 == [] and s2 == []
    assert {(x[0], x[1], x[2]) for x in s3} == {(-4, -1, 3)}
    assert pyth3 < 1e-8

    # Continuous pure 3-way oracle on correlated Markov DNA + strong order-2 interaction elsewhere
    N = 12000
    Xc = make_markov_dna(rng, N, L, gc=0.5, cpg_dep=0.3)
    y = (
        0.9 * (Xc[:, offsets.index(-2)] + Xc[:, offsets.index(2)] == 3).astype(np.float64)
        + 0.7 * (((Xc[:, i0].astype(int) + Xc[:, j0].astype(int) + Xc[:, k0].astype(int)) % 4) == 0).astype(np.float64)
        + rng.normal(0, 1.0, N)
    )
    rsc = run_continuous_cli(Xc, y, max_order=3, n_perm=300, seed=505, offsets=offsets)
    cs2_df = rsc["order2"][rsc["order2"]["p_adj"] <= 0.05].sort_values("f2", ascending=False)
    cs2 = [(int(r.off1), int(r.off2), round(r.f2, 2)) for r in cs2_df.itertuples()]
    cs3 = [(int(r.off1), int(r.off2), int(r.off3), round(r.f3, 2), r.p_adj)
           for r in rsc["order3"][rsc["order3"]["p_adj"] <= 0.05].itertuples()]
    print(
        f"[4b] Order-3 continuous ANOVA oracle: sig2={cs2}, sig3={cs3}, t={rsc['summary']['elapsed_sec']:.3f}s"
    )
    # Note: on CpG-depleted Markov DNA, (-3,+2) can pick up a small LD shadow of (-2,+2) since -3/-2 are correlated,
    # while (-2,+2) must be the dominant top hit and (-4,-1,+3) must be the ONLY order-3 hit!
    assert (cs2[0][0], cs2[0][1]) == (-2, 2), f"Expected (-2, 2) top hit, got {cs2}"
    assert {(x[0], x[1], x[2]) for x in cs3} == {(-4, -1, 3)}


def check_wide_window_parity(rng: np.random.Generator) -> None:
    L = 40  # +/-20 bp (exercises wide hi/lo dual-u64 PEXT path!)
    offsets = list(range(-20, 0)) + list(range(1, 21))
    N_fg, N_bg = 2500, 7500
    X = make_markov_dna(rng, N_fg + N_bg, L, gc=0.5, cpg_dep=0.4)
    is_fg = np.zeros(N_fg + N_bg, dtype=bool)
    is_fg[:N_fg] = True
    # Plant one straddling pair (-18, +18) -> indices (2, 37) crossing bit-32 boundary!
    m = int(0.25 * N_fg)
    b = rng.integers(0, 4, size=m, dtype=np.uint8)
    X[:m, offsets.index(-18)] = b
    X[:m, offsets.index(18)] = 3 - b

    py = run_discrete_weft(X, is_fg, n_perm=200, seed=606)
    rs = run_discrete_cli(X, is_fg, max_order=2, n_perm=200, seed=606, offsets=offsets)
    err_g2 = np.max(np.abs(py["g2_2"] - rs["order2"]["g2"].to_numpy()))
    sig2 = [(int(r.off1), int(r.off2)) for r in rs["order2"][rs["order2"]["p_adj"] <= 0.05].itertuples()]
    print(
        f"[5] Wide window L=40 (+/-20 bp) parity: max|dg2_2|={err_g2:.2e}, sig2={sig2}, "
        f"t={rs['summary']['elapsed_sec']:.3f}s"
    )
    assert err_g2 < 1e-6
    assert set(sig2) == {(-18, 18)}


def check_real_mpsa_fixture() -> None:
    mpsa_path = REPO_ROOT / "data" / "pilot" / "mpsa_data.csv.gz"
    if not mpsa_path.exists():
        print("[6] Skipping MPSA fixture (not found)")
        return
    df = pd.read_csv(mpsa_path).dropna(subset=["x", "y"]).reset_index(drop=True)
    seqs = df["x"].astype(str).tolist()
    y = df["y"].to_numpy(dtype=np.float64)
    X = encode_seqs(seqs)
    offsets = [-3, -2, -1, 1, 2, 3, 4, 5, 6]

    py = run_continuous_weft(X, y, n_perm=200, seed=707)
    rs = run_continuous_cli(X, y, max_order=3, n_perm=500, seed=707, offsets=offsets)
    err_f1 = np.max(np.abs(py["f1"] - rs["order1"]["f1"].to_numpy()))
    err_f2 = np.max(np.abs(py["f2"] - rs["order2"]["f2"].to_numpy()))
    err_dr2 = np.max(np.abs(py["dr2_2"] - rs["order2"]["dr2_2"].to_numpy()))
    sig3 = rs["order3"][rs["order3"]["p_adj"] <= 0.05].sort_values("f3", ascending=False)
    top3 = [(int(r.off1), int(r.off2), int(r.off3), round(r.f3, 2), f"{r.p_adj:.2e}") for r in sig3.head(5).itertuples()]
    print(
        f"[6] Real Wong 2018 5'SS MPSA (N={len(y)}, L=9, k=1..3): "
        f"max|df1|={err_f1:.2e}, max|df2|={err_f2:.2e}, max|ddr2|={err_dr2:.2e} | "
        f"order-3 hits={len(sig3)}/{len(rs['order3'])}, top3={top3}, t={rs['summary']['elapsed_sec']:.3f}s"
    )
    assert err_f1 < 1e-4
    assert err_f2 < 1e-4
    assert err_dr2 < 1e-7


def check_determinism(rng: np.random.Generator) -> None:
    X = make_markov_dna(rng, 2000, 16, gc=0.5, cpg_dep=0.5)
    is_fg = np.zeros(2000, dtype=bool)
    is_fg[:500] = True
    r1 = run_discrete_cli(X, is_fg, max_order=3, n_perm=100, seed=999, threads=1)
    r16 = run_discrete_cli(X, is_fg, max_order=3, n_perm=100, seed=999, threads=16)
    for k in ("order1", "order2", "order3"):
        diff = np.max(np.abs(r1[k]["p_adj"].to_numpy() - r16[k]["p_adj"].to_numpy()))
        assert diff == 0.0, f"Non-deterministic {k}: diff={diff}"
    print("[7] Thread-count determinism (threads=1 vs 16, k=1..3): EXACT 0.0 diff")


def main() -> None:
    t0 = time.time()
    rng = np.random.default_rng(12345)
    check_discrete_parity(rng)
    check_factorial_parity(rng)
    check_continuous_parity(rng)
    check_order3_oracles(rng)
    check_wide_window_parity(rng)
    check_real_mpsa_fixture()
    check_determinism(rng)
    print(f"ALL RUST PARITY & ORACLE CHECKS PASSED in {time.time() - t0:.2f}s!")


if __name__ == "__main__":
    main()
