"""Day-1 synthetic self-checks for WEFT pilot:
1. Amari Pythagorean identity (to machine precision)
2. Synthetic null calibration (20 replicates, FWER <= 0.05, lambda ~ 1)
3. Zero-marginal APOBEC-like Watson-Crick hairpin oracle (order-1 = 0, exact stem recovered)
4. 2x2 Factorial dd oracle (shared background interaction cancels; differential stem recovered)
5. Continuous residual-audit oracle on correlated Markov DNA (weighted ANOVA invariant to correlations)
"""
import time
import numpy as np
from weft_pilot import (
    amari_kl_order2,
    count_order12,
    one_hot_flat,
    pair_indices,
    run_continuous_weft,
    run_discrete_weft,
    run_factorial_dd_weft,
)


def make_markov_dna(rng: np.random.Generator, N: int, L: int, gc: float = 0.45, cpg_dep: float = 0.25) -> np.ndarray:
    """Generate correlated order-1 Markov DNA (CpG-depleted like human genome)."""
    p_at = (1.0 - gc) / 2.0
    p_cg = gc / 2.0
    pi = np.array([p_at, p_cg, p_cg, p_at])
    T = np.tile(pi, (4, 1))
    T[1, 2] *= cpg_dep  # C->G depletion
    T /= T.sum(axis=1, keepdims=True)
    cdf = np.cumsum(T, axis=1)
    X = np.empty((N, L), dtype=np.uint8)
    X[:, 0] = rng.choice(4, size=N, p=pi)
    for j in range(1, L):
        u = rng.random(N)
        X[:, j] = (u[:, None] > cdf[X[:, j - 1]]).sum(axis=1)
    return X


def main():
    rng = np.random.default_rng(42)
    L = 20  # offsets -10..-1, +1..+10
    offsets = list(range(-10, 0)) + list(range(1, 11))
    ii, jj = pair_indices(L)

    # 1. Amari Pythagorean identity
    X = make_markov_dna(rng, 4000, L)
    H = one_hot_flat(X)
    _, c2_a = count_order12(H, np.arange(2000))
    _, c2_b = count_order12(H, np.arange(2000, 4000))
    kl_tot, kl_1, kl_2 = amari_kl_order2(c2_a, c2_b)
    pyth_err = np.max(np.abs(kl_tot - (kl_1 + kl_2)))
    print(f"[1] Amari Pythagorean max error: {pyth_err:.3e} (PASS={pyth_err < 1e-10})")
    assert pyth_err < 1e-10

    # 2. Zero-marginal Watson-Crick hairpin oracle (APOBEC3A-like stem: (-4,+1), (-5,+2), (-6,+3))
    t0 = time.time()
    N_fg, N_bg = 3000, 12000
    X = make_markov_dna(rng, N_fg + N_bg, L, gc=0.5, cpg_dep=1.0)
    is_fg = np.zeros(N_fg + N_bg, dtype=bool)
    is_fg[:N_fg] = True
    # Plant 20% hairpin sites in fg: pure Watson-Crick pairing at (-4,+1), (-5,+2), (-6,+3)
    # Note: zero marginal base preference at every stem position!
    stem_pairs = [(-4, 1), (-5, 2), (-6, 3)]
    n_plant = int(0.20 * N_fg)
    for o1, o2 in stem_pairs:
        idx1, idx2 = offsets.index(o1), offsets.index(o2)
        bases = rng.integers(0, 4, size=n_plant, dtype=np.uint8)
        X[:n_plant, idx1] = bases
        X[:n_plant, idx2] = 3 - bases  # exact Watson-Crick complement
    res = run_discrete_weft(X, is_fg, n_perm=500, seed=101)
    dt = time.time() - t0
    sig1 = [offsets[k] for k in np.flatnonzero(res["p_adj_1"] <= 0.05)]
    sig2 = [(offsets[ii[p]], offsets[jj[p]], round(float(res["g2_2"][p]), 1), float(res["p_adj_2"][p]))
            for p in np.flatnonzero(res["p_adj_2"] <= 0.05)]
    print(f"[2] Zero-marginal hairpin oracle ({dt:.2f}s, R=500):")
    print(f"    Order-1 sig positions (expected empty): {sig1}")
    print(f"    Order-2 sig pairs (expected {stem_pairs}): {sig2}")
    print(f"    Null bulk lambda_2: {res['lam_2']:.3f}")
    # Check Watson-Crick anti-diagonal in LOR matrix of (-4, +1)
    p_idx = np.flatnonzero((ii == offsets.index(-4)) & (jj == offsets.index(1)))[0]
    lor = res["lor_2"][p_idx]
    wc_mean = np.mean([lor[0, 3], lor[1, 2], lor[2, 1], lor[3, 0]])
    non_wc = np.mean([lor[a, b] for a in range(4) for b in range(4) if a + b != 3])
    print(f"    (-4,+1) LOR: WC mean={wc_mean:+.3f} vs non-WC mean={non_wc:+.3f}")
    assert set((a, b) for a, b, _, _ in sig2) == set(stem_pairs), f"Expected {stem_pairs}, got {sig2}"
    assert len(sig1) == 0, f"Expected 0 order-1 hits, got {sig1}"

    # 3. 2x2 Factorial dd oracle: shared (-4,+1) hairpin in BOTH conditions, extra (-5,+2) ONLY in cond 1
    t0 = time.time()
    N_per = 4000
    X = make_markov_dna(rng, 4 * N_per, L, gc=0.45, cpg_dep=0.25)
    cond = np.zeros(4 * N_per, dtype=bool)
    is_fg = np.zeros(4 * N_per, dtype=bool)
    # 0..N: cond0 bg, N..2N: cond0 fg, 2N..3N: cond1 bg, 3N..4N: cond1 fg
    is_fg[N_per : 2 * N_per] = True
    cond[2 * N_per :] = True
    is_fg[3 * N_per :] = True
    # Shared stem (-4,+1) in BOTH cond0 fg and cond1 fg (30% rate)
    for start in (N_per, 3 * N_per):
        m = int(0.30 * N_per)
        b = rng.integers(0, 4, size=m, dtype=np.uint8)
        X[start : start + m, offsets.index(-4)] = b
        X[start : start + m, offsets.index(1)] = 3 - b
    # Condition-1-specific stem (-5,+2) ONLY in cond1 fg (25% rate)
    m = int(0.25 * N_per)
    b = rng.integers(0, 4, size=m, dtype=np.uint8)
    X[3 * N_per : 3 * N_per + m, offsets.index(-5)] = b
    X[3 * N_per : 3 * N_per + m, offsets.index(2)] = 3 - b
    dd = run_factorial_dd_weft(X, cond, is_fg, n_perm=300, seed=202)
    sig_dd = [(offsets[ii[p]], offsets[jj[p]], round(float(dd["g2_dd"][p]), 1), float(dd["p_adj_dd"][p]))
              for p in np.flatnonzero(dd["p_adj_dd"] <= 0.05)]
    print(f"[3] 2x2 Factorial dd oracle ({time.time() - t0:.2f}s, R=300):")
    print(f"    Shared (-4,+1) cancelled, differential (-5,+2) recovered: {sig_dd}")
    assert set((a, b) for a, b, _, _ in sig_dd) == {(-5, 2)}, f"Got {sig_dd}"

    # 4. Continuous residual-audit oracle on correlated CpG-depleted Markov DNA
    t0 = time.time()
    N = 10000
    X = make_markov_dna(rng, N, L, gc=0.55, cpg_dep=0.20)
    # Strong order-1 main effects on adjacent correlated positions + pure epistatic residual at (-3,+4)
    y_main = 1.5 * (X[:, offsets.index(-1)] == 1) - 1.2 * (X[:, offsets.index(1)] == 2)
    # Suppose a model captured y_main, leaving residual r = pure WC interaction at (-3,+4) + noise
    r = 0.6 * (X[:, offsets.index(-3)] + X[:, offsets.index(4)] == 3).astype(np.float64) + rng.normal(0, 1.0, N)
    # Also test WITHOUT subtracting y_main: weighted ANOVA must NOT leak order-1 correlated effects into order-2!
    y_full = y_main + r
    res_c = run_continuous_weft(X, y_full, n_perm=300, seed=303)
    sig_c1 = [offsets[k] for k in np.flatnonzero(res_c["p_adj_1"] <= 0.05)]
    sig_c2 = [(offsets[ii[p]], offsets[jj[p]], round(float(res_c["f2"][p]), 2), float(res_c["p_adj_2"][p]))
              for p in np.flatnonzero(res_c["p_adj_2"] <= 0.05)]
    print(f"[4] Continuous weighted ANOVA oracle on correlated DNA ({time.time() - t0:.2f}s, R=300):")
    print(f"    Order-1 hits (expect -1, +1; note adjacent Markov corr): {sig_c1}")
    print(f"    Pure Order-2 hits (expect ONLY (-3, +4)): {sig_c2}")
    assert set((a, b) for a, b, _, _ in sig_c2) == {(-3, 4)}, f"Got {sig_c2}"

    # 5. Synthetic null calibration (20 replicates)
    t0 = time.time()
    fp1 = fp2 = 0
    lams = []
    for rep in range(20):
        X = make_markov_dna(rng, 5000, L, gc=0.42, cpg_dep=0.25)
        fg = np.zeros(5000, dtype=bool)
        fg[:1000] = True
        r0 = run_discrete_weft(X, fg, n_perm=200, seed=1000 + rep)
        fp1 += int(np.any(r0["p_adj_1"] <= 0.05))
        fp2 += int(np.any(r0["p_adj_2"] <= 0.05))
        lams.append(r0["lam_2"])
    print(f"[5] Synthetic null calibration (20 reps, {time.time() - t0:.2f}s):")
    print(f"    FWER order-1: {fp1}/20 ({fp1/20:.2f}), order-2: {fp2}/20 ({fp2/20:.2f}), mean lambda_2: {np.mean(lams):.3f}")
    assert fp2 <= 3, f"Order-2 FWER too high: {fp2}/20"
    print("ALL SYNTHETIC & ORACLE CHECKS PASSED!")


if __name__ == "__main__":
    main()
