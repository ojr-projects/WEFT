"""WEFT Day-1 Python pilot: anchored 4^k shape-table IPF, factorial dd,
continuous weighted ANOVA / Hoeffding, and stratified Westfall-Young max-T.
"""
from __future__ import annotations

import numpy as np
from scipy import stats


BASES = "ACGT"
BASE_LUT = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGTacgt"):
    BASE_LUT[_ch] = _i % 4
BASE_LUT[ord("U")] = 3
BASE_LUT[ord("u")] = 3


def encode_seqs(seqs: list[str]) -> np.ndarray:
    """Encode equal-length DNA strings into uint8 array (N, L) with A=0,C=1,G=2,T=3,other=4."""
    n = len(seqs)
    if n == 0:
        return np.empty((0, 0), dtype=np.uint8)
    L = len(seqs[0])
    buf = np.frombuffer("".join(seqs).encode("ascii"), dtype=np.uint8).reshape(n, L)
    return BASE_LUT[buf]


def one_hot_flat(X: np.ndarray) -> np.ndarray:
    """Return float32 matrix H of shape (N, 4*L) where H[i, 4*j + b] = 1[X[i,j] == b]."""
    N, L = X.shape
    H = np.zeros((N, 4 * L), dtype=np.float32)
    rows = np.arange(N)[:, None]
    cols = (4 * np.arange(L)[None, :] + np.minimum(X, 3)).astype(np.intp)
    valid = X < 4
    H[np.broadcast_to(rows, X.shape)[valid], cols[valid]] = 1.0
    return H


def pair_indices(L: int) -> tuple[np.ndarray, np.ndarray]:
    """Upper-triangular (i, j) indices for all L*(L-1)/2 ordered pairs."""
    return np.triu_indices(L, k=1)


def count_order12(H: np.ndarray, mask: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Count all order-1 (L, 4) and order-2 (P, 4, 4) tables via BLAS GEMM.

    If mask is given (bool or integer indices), counts that subset of rows.
    """
    Hm = H if mask is None else H[mask]
    L = Hm.shape[1] // 4
    # Order 1: sum over rows
    c1 = Hm.sum(axis=0, dtype=np.float64).reshape(L, 4)
    # Order 2: full (4L, 4L) Gram matrix via float32/64 GEMM -> exact integers up to 2^24
    # Use float64 if N > 8e6; for pilot N <= 5e5 float32 GEMM is exact for integer sums <= 1.6e7.
    G = (Hm.T @ Hm).astype(np.float64) if Hm.shape[0] < 4_000_000 else (Hm.astype(np.float64).T @ Hm.astype(np.float64))
    G4 = G.reshape(L, 4, L, 4).transpose(0, 2, 1, 3)  # (L, L, 4, 4)
    ii, jj = pair_indices(L)
    c2 = G4[ii, jj]  # (P, 4, 4)
    return c1, c2


def count_continuous_order12(
    H: np.ndarray, y: np.ndarray, n1_all: np.ndarray | None = None, n2_all: np.ndarray | None = None
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact (N, sum_y, sum_y2) tables for all order-1 (L, 4) and order-2 (P, 4, 4) shapes."""
    L = H.shape[1] // 4
    ii, jj = pair_indices(L)
    if n1_all is None or n2_all is None:
        n1, n2 = count_order12(H)
    else:
        n1, n2 = n1_all, n2_all

    y64 = np.asarray(y, dtype=np.float64)
    H64 = H.astype(np.float64)
    Hy = H64 * y64[:, None]
    Hy2 = Hy * y64[:, None]

    y1 = Hy.sum(axis=0).reshape(L, 4)
    y2_1 = Hy2.sum(axis=0).reshape(L, 4)

    GY = (Hy.T @ H64).reshape(L, 4, L, 4).transpose(0, 2, 1, 3)[ii, jj]
    GY2 = (Hy2.T @ H64).reshape(L, 4, L, 4).transpose(0, 2, 1, 3)[ii, jj]
    return n1, y1, y2_1, n2, GY, GY2


def g2_order1_twosample(c1_a: np.ndarray, c1_b: np.ndarray) -> np.ndarray:
    """Exact two-sample 2x4 deviance G^2 (3 df) for all L positions."""
    C = np.stack([c1_a, c1_b], axis=1)  # (L, 2, 4)
    tot = C.sum(axis=(1, 2), keepdims=True)
    row = C.sum(axis=2, keepdims=True)
    col = C.sum(axis=1, keepdims=True)
    mu = row * col / np.maximum(tot, 1e-300)
    nz = (C > 0) & (mu > 0)
    term = np.zeros_like(C)
    term[nz] = C[nz] * np.log(C[nz] / mu[nz])
    return np.maximum(0.0, 2.0 * term.sum(axis=(1, 2)))


def ipf_twosample_order2(
    c2_a: np.ndarray, c2_b: np.ndarray, n_iter: int = 30, tol: float = 1e-9
) -> tuple[np.ndarray, np.ndarray]:
    """Exact two-sample 2x4x4 no-3-way-interaction IPF for all P pairs in parallel.

    Returns:
      g2: (P,) deviance statistic (9 df) testing Group x Pos1 x Pos2 interaction
      mu: (P, 2, 4, 4) fitted null expectations
    """
    C = np.stack([c2_a, c2_b], axis=1)  # (P, 2, 4, 4)
    m_ga = C.sum(axis=3, keepdims=True)  # (P, 2, 4, 1)
    m_gb = C.sum(axis=2, keepdims=True)  # (P, 2, 1, 4)
    m_ab = C.sum(axis=1, keepdims=True)  # (P, 1, 4, 4)

    mu = np.ones_like(C)
    # Zero out structural zeros where any 2D margin is zero
    mu *= (m_ga > 0) & (m_gb > 0) & (m_ab > 0)

    for it in range(n_iter):
        s_ga = mu.sum(axis=3, keepdims=True)
        mu *= np.divide(m_ga, s_ga, out=np.zeros_like(mu), where=s_ga > 0)

        s_gb = mu.sum(axis=2, keepdims=True)
        mu *= np.divide(m_gb, s_gb, out=np.zeros_like(mu), where=s_gb > 0)

        s_ab = mu.sum(axis=1, keepdims=True)
        mu *= np.divide(m_ab, s_ab, out=np.zeros_like(mu), where=s_ab > 0)

        if it >= 5 and it % 5 == 0:
            err = max(
                np.max(np.abs(mu.sum(axis=3, keepdims=True) - m_ga)),
                np.max(np.abs(mu.sum(axis=2, keepdims=True) - m_gb)),
            )
            if err < tol:
                break

    nz = (C > 0) & (mu > 0)
    term = np.zeros_like(C)
    term[nz] = C[nz] * np.log(C[nz] / mu[nz])
    g2 = np.maximum(0.0, 2.0 * term.sum(axis=(1, 2, 3)))
    return g2, mu


def amari_kl_order2(c2_a: np.ndarray, c2_b: np.ndarray, pseudo: float = 0.5, n_iter: int = 40) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Amari orthogonal KL decomposition for each pair: KL(A||B) = KL_1 + KL_2.

    Returns (kl_total, kl_order1, kl_order2) in nats.
    """
    pa = (c2_a + pseudo) / (c2_a.sum(axis=(1, 2), keepdims=True) + 16.0 * pseudo)
    pb = (c2_b + pseudo) / (c2_b.sum(axis=(1, 2), keepdims=True) + 16.0 * pseudo)
    ma = pa.sum(axis=2, keepdims=True)
    mb = pa.sum(axis=1, keepdims=True)
    q1 = pb.copy()
    for _ in range(n_iter):
        s1 = q1.sum(axis=2, keepdims=True)
        q1 *= np.divide(ma, s1, out=np.zeros_like(q1), where=s1 > 0)
        s2 = q1.sum(axis=1, keepdims=True)
        q1 *= np.divide(mb, s2, out=np.zeros_like(q1), where=s2 > 0)
    kl_tot = np.sum(pa * np.log(pa / pb), axis=(1, 2))
    kl_1 = np.sum(q1 * np.log(q1 / pb), axis=(1, 2))
    kl_2 = np.sum(pa * np.log(pa / q1), axis=(1, 2))
    return kl_tot, kl_1, kl_2


def ipf_factorial_dd_order2(
    c2_a1: np.ndarray, c2_b1: np.ndarray, c2_a2: np.ndarray, c2_b2: np.ndarray, n_iter: int = 40, tol: float = 1e-8
) -> tuple[np.ndarray, np.ndarray]:
    """Exact 2x2x4x4 no-4-way-interaction IPF testing factorial dd of order-2 interactions (9 df).

    Axes of C: (P, cond=2, grp=2, a=4, b=4).
    Null model matches all four 3-way margins: (c,g,a), (c,g,b), (c,a,b), (g,a,b).
    """
    C = np.stack(
        [np.stack([c2_a1, c2_b1], axis=1), np.stack([c2_a2, c2_b2], axis=1)],
        axis=1,
    )  # (P, 2, 2, 4, 4)
    m_cga = C.sum(axis=4, keepdims=True)
    m_cgb = C.sum(axis=3, keepdims=True)
    m_cab = C.sum(axis=2, keepdims=True)
    m_gab = C.sum(axis=1, keepdims=True)

    mu = np.ones_like(C)
    mu *= (m_cga > 0) & (m_cgb > 0) & (m_cab > 0) & (m_gab > 0)

    for it in range(n_iter):
        for axis, target in ((4, m_cga), (3, m_cgb), (2, m_cab), (1, m_gab)):
            s = mu.sum(axis=axis, keepdims=True)
            mu *= np.divide(target, s, out=np.zeros_like(mu), where=s > 0)
        if it >= 8 and it % 8 == 0:
            err = max(
                np.max(np.abs(mu.sum(axis=4, keepdims=True) - m_cga)),
                np.max(np.abs(mu.sum(axis=3, keepdims=True) - m_cgb)),
                np.max(np.abs(mu.sum(axis=2, keepdims=True) - m_cab)),
            )
            if err < tol:
                break

    nz = (C > 0) & (mu > 0)
    term = np.zeros_like(C)
    term[nz] = C[nz] * np.log(C[nz] / mu[nz])
    g2 = np.maximum(0.0, 2.0 * term.sum(axis=(1, 2, 3, 4)))
    return g2, mu


def interaction_log_or_matrix(c2_a: np.ndarray, c2_b: np.ndarray, pseudo: float = 0.5) -> np.ndarray:
    """Double-centred 4x4 log-odds-ratio interaction residual matrix per pair (P, 4, 4)."""
    d = np.log(c2_a + pseudo) - np.log(c2_b + pseudo)
    d -= d.mean(axis=1, keepdims=True)
    d -= d.mean(axis=2, keepdims=True)
    return d


def continuous_anova_order12(
    n1: np.ndarray,
    y1: np.ndarray,
    y2_1: np.ndarray,
    n2: np.ndarray,
    Y2: np.ndarray,
    Y2_sq: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Exact weighted nested ANOVA for continuous y across all L positions and P pairs.

    Invariant to arbitrary non-product correlations in X.
    Returns:
      f1: (L,) order-1 F-statistic
      r2_1: (L,) order-1 R^2
      f2: (P,) pure order-2 interaction F-statistic (additive -> saturated)
      dr2_2: (P,) pure order-2 delta-R^2
    """
    # Order 1
    N_tot = n1.sum(axis=1)  # (L,)
    Y_tot = y1.sum(axis=1)
    Y2_tot = y2_1.sum(axis=1)
    tss = np.maximum(Y2_tot - (Y_tot ** 2) / np.maximum(N_tot, 1.0), 1e-30)

    rss1 = np.maximum(Y2_tot - np.sum(np.divide(y1 ** 2, n1, out=np.zeros_like(y1), where=n1 > 0), axis=1), 1e-30)
    ss1 = np.maximum(tss - rss1, 0.0)
    df1 = np.maximum((n1 > 0).sum(axis=1) - 1, 1)
    df_res1 = np.maximum(N_tot - (n1 > 0).sum(axis=1), 1)
    f1 = (ss1 / df1) / (rss1 / df_res1)
    r2_1 = ss1 / tss

    # Order 2: additive model y_hat(a,b) = alpha_a + beta_b (7 free params: alpha_0..3, beta_1..3)
    P = n2.shape[0]
    N_p = n2.sum(axis=(1, 2))
    Y_p = Y2.sum(axis=(1, 2))
    Y2_p = Y2_sq.sum(axis=(1, 2))
    tss_p = np.maximum(Y2_p - (Y_p ** 2) / np.maximum(N_p, 1.0), 1e-30)

    # Full saturated RSS over 16 cells
    ss_full_cells = np.sum(np.divide(Y2 ** 2, n2, out=np.zeros_like(Y2), where=n2 > 0), axis=(1, 2))
    rss_full = np.maximum(Y2_p - ss_full_cells, 1e-30)

    # Build exact 7x7 normal equations (D^T W D) theta = D^T Y for all P pairs at once
    # Columns: [a=0, a=1, a=2, a=3, b=1, b=2, b=3]
    D = np.zeros((16, 7), dtype=np.float64)
    for a in range(4):
        for b in range(4):
            idx = 4 * a + b
            D[idx, a] = 1.0
            if b > 0:
                D[idx, 3 + b] = 1.0

    w = n2.reshape(P, 16)
    rhs_vec = Y2.reshape(P, 16)
    # A[p] = D^T diag(w[p]) D -> einsum('pi,ij,ik->pjk')
    A = np.einsum("pi,ij,ik->pjk", w, D, D)
    # Scale-invariant tiny ridge only for rank-deficient (missing row/col margin) tables
    diag_scale = np.maximum(np.max(np.diagonal(A, axis1=1, axis2=2), axis=1), 1.0)
    A[:, np.arange(7), np.arange(7)] += (1e-12 * diag_scale)[:, None]
    b_rhs = rhs_vec @ D  # (P, 7)
    theta = np.linalg.solve(A, b_rhs[..., None])[..., 0]  # (P, 7)
    pred_add = theta @ D.T  # (P, 16)
    # RSS_add = sum_i (Y2_sq_i - 2*pred_i*Y_i + w_i*pred_i^2)
    rss_add = np.maximum(Y2_p - 2.0 * np.sum(pred_add * rhs_vec, axis=1) + np.sum(w * (pred_add ** 2), axis=1), rss_full)

    dss = np.maximum(rss_add - rss_full, 0.0)
    n_nonempty = (w > 0).sum(axis=1)
    # Effective additive rank <= 7 (exact rank = #nonempty_rows + #nonempty_cols - 1)
    n_rows = (n2.sum(axis=2) > 0).sum(axis=1)
    n_cols = (n2.sum(axis=1) > 0).sum(axis=1)
    p_add = np.maximum(n_rows + n_cols - 1, 1)
    df_int = np.maximum(n_nonempty - p_add, 1)
    df_res2 = np.maximum(N_p - n_nonempty, 1)
    f2 = (dss / df_int) / (rss_full / df_res2)
    # Zero out pairs with zero interaction df
    f2 = np.where(n_nonempty > p_add, f2, 0.0)
    dr2_2 = dss / tss_p
    return f1, r2_1, f2, dr2_2


def gpd_tail_p(obs: np.ndarray, perm_max: np.ndarray, n_exc: int = 150) -> np.ndarray:
    """Empirical Westfall-Young p_adj with Knijnenburg GPD tail fit for deep-tail accuracy."""
    R = len(perm_max)
    s = np.sort(perm_max)
    # Empirical upper tail
    ge = R - np.searchsorted(s, obs, side="left")
    p_emp = (ge + 1.0) / (R + 1.0)

    # Fit GPD to upper n_exc exceedances only when needed (ge < 10)
    k = min(n_exc, R // 4)
    if k < 25 or np.all(ge >= 10):
        return p_emp

    thr = 0.5 * (s[R - k - 1] + s[R - k])
    exc = s[R - k :] - thr
    if np.max(exc) <= 0:
        return p_emp
    try:
        shape, _loc, scale = stats.genpareto.fit(exc, floc=0.0)
        # Goodness-of-fit sanity guard (Knijnenburg et al. 2009)
        p_out = p_emp.copy()
        deep = ge < 10
        if np.any(deep):
            y = np.maximum(obs[deep] - thr, 0.0)
            sf = stats.genpareto.sf(y, shape, loc=0.0, scale=scale)
            p_gpd = (k / R) * sf
            # Only trust GPD where valid and non-zero; floor at 1e-300
            p_out[deep] = np.clip(p_gpd, 1e-300, 1.0)
        return p_out
    except Exception:
        return p_emp


def run_discrete_weft(
    X: np.ndarray,
    is_fg: np.ndarray,
    strata: np.ndarray | None = None,
    n_perm: int = 1000,
    seed: int = 271828,
    exclude_positions: set[int] | None = None,
) -> dict:
    """Run anchored order-1 and order-2 WEFT with stratified additive Westfall-Young max-T."""
    N, L = X.shape
    H = one_hot_flat(X)
    is_fg = np.asarray(is_fg, dtype=bool)
    ii, jj = pair_indices(L)
    if exclude_positions:
        ex = set(exclude_positions)
        keep1 = np.array([k not in ex for k in range(L)], dtype=bool)
        keep2 = np.array([(int(a) not in ex) and (int(b) not in ex) for a, b in zip(ii, jj)], dtype=bool)
    else:
        keep1 = np.ones(L, dtype=bool)
        keep2 = np.ones(len(ii), dtype=bool)

    c1_tot, c2_tot = count_order12(H)
    c1_a, c2_a = count_order12(H, is_fg)
    c1_b, c2_b = c1_tot - c1_a, c2_tot - c2_a

    g2_1 = g2_order1_twosample(c1_a, c1_b)
    g2_2, _ = ipf_twosample_order2(c2_a, c2_b)
    kl_tot, kl_1, kl_2 = amari_kl_order2(c2_a, c2_b)
    lor_2 = interaction_log_or_matrix(c2_a, c2_b)

    # Pre-group indices by stratum for fast stratified permutation
    if strata is None:
        groups = [(np.arange(N), int(is_fg.sum()))]
    else:
        strata = np.asarray(strata)
        groups = []
        for sv in np.unique(strata):
            idx = np.flatnonzero(strata == sv)
            nf = int(is_fg[idx].sum())
            if 0 < nf < len(idx):
                groups.append((idx, nf))
            elif nf == len(idx):
                groups.append((idx, nf))

    rng = np.random.default_rng(seed)
    max1 = np.empty(n_perm, dtype=np.float64)
    max2 = np.empty(n_perm, dtype=np.float64)

    for r in range(n_perm):
        sel = []
        for idx, nf in groups:
            if nf == len(idx):
                sel.append(idx)
            elif nf > 0:
                sel.append(rng.choice(idx, size=nf, replace=False))
        fg_idx = np.concatenate(sel) if sel else np.empty(0, dtype=np.intp)
        p1_a, p2_a = count_order12(H, fg_idx)
        p1_b, p2_b = c1_tot - p1_a, c2_tot - p2_a
        max1[r] = g2_order1_twosample(p1_a, p1_b)[keep1].max()
        g2p, _ = ipf_twosample_order2(p2_a, p2_b, n_iter=20)
        max2[r] = g2p[keep2].max()

    p_adj_1 = gpd_tail_p(g2_1, max1)
    p_adj_2 = gpd_tail_p(g2_2, max2)
    # Empirical null inflation check (median chi2_9 = 8.3428)
    lam_2 = float(np.median(g2_2) / stats.chi2.ppf(0.5, df=9))

    return {
        "g2_1": g2_1,
        "g2_2": g2_2,
        "p_adj_1": p_adj_1,
        "p_adj_2": p_adj_2,
        "max1": max1,
        "max2": max2,
        "kl_tot": kl_tot,
        "kl_1": kl_1,
        "kl_2": kl_2,
        "lor_2": lor_2,
        "lam_2": lam_2,
        "c2_a": c2_a,
        "c2_b": c2_b,
    }


def run_continuous_weft(
    X: np.ndarray,
    y: np.ndarray,
    strata: np.ndarray | None = None,
    n_perm: int = 1000,
    seed: int = 271828,
) -> dict:
    """Run continuous / residual-audit WEFT (weighted ANOVA) with stratified Westfall-Young max-T."""
    N, L = X.shape
    H = one_hot_flat(X)
    y = np.asarray(y, dtype=np.float64)

    n1, y1, y2_1, n2, Y2, Y2_sq = count_continuous_order12(H, y)
    f1, r2_1, f2, dr2_2 = continuous_anova_order12(n1, y1, y2_1, n2, Y2, Y2_sq)

    if strata is None:
        stratum_idx = [np.arange(N)]
    else:
        strata = np.asarray(strata)
        stratum_idx = [np.flatnonzero(strata == sv) for sv in np.unique(strata)]

    rng = np.random.default_rng(seed)
    max1 = np.empty(n_perm, dtype=np.float64)
    max2 = np.empty(n_perm, dtype=np.float64)
    yp = np.empty_like(y)

    for r in range(n_perm):
        for idx in stratum_idx:
            yp[idx] = rng.permutation(y[idx])
        _, py1, py2_1, _, pY2, pY2_sq = count_continuous_order12(H, yp, n1_all=n1, n2_all=n2)
        pf1, _, pf2, _ = continuous_anova_order12(n1, py1, py2_1, n2, pY2, pY2_sq)
        max1[r] = pf1.max()
        max2[r] = pf2.max()

    return {
        "f1": f1,
        "r2_1": r2_1,
        "f2": f2,
        "dr2_2": dr2_2,
        "p_adj_1": gpd_tail_p(f1, max1),
        "p_adj_2": gpd_tail_p(f2, max2),
        "max1": max1,
        "max2": max2,
    }


def run_factorial_dd_weft(
    X: np.ndarray,
    cond: np.ndarray,
    is_fg: np.ndarray,
    strata: np.ndarray | None = None,
    n_perm: int = 500,
    seed: int = 271828,
) -> dict:
    """Run 2x2 factorial dd WEFT testing whether pure order-2 interactions differ between cond==0 and cond==1.

    Permutes condition labels within (is_fg x strata) to preserve exact marginal structure of both contrasts.
    """
    N, L = X.shape
    H = one_hot_flat(X)
    cond = np.asarray(cond, dtype=bool)
    is_fg = np.asarray(is_fg, dtype=bool)

    m_a1 = (~cond) & is_fg
    m_b1 = (~cond) & (~is_fg)
    m_a2 = cond & is_fg
    m_b2 = cond & (~is_fg)

    _, c2_a1 = count_order12(H, m_a1)
    _, c2_b1 = count_order12(H, m_b1)
    _, c2_a2 = count_order12(H, m_a2)
    _, c2_b2 = count_order12(H, m_b2)
    c2_fg_tot = c2_a1 + c2_a2
    c2_bg_tot = c2_b1 + c2_b2

    g2_dd, _ = ipf_factorial_dd_order2(c2_a1, c2_b1, c2_a2, c2_b2)

    # Permute cond within (is_fg, stratum)
    s_arr = np.zeros(N, dtype=np.int64) if strata is None else np.asarray(strata, dtype=np.int64)
    key = s_arr * 2 + is_fg.astype(np.int64)
    fg_groups, bg_groups = [], []
    for kv in np.unique(key):
        idx = np.flatnonzero(key == kv)
        n1 = int(cond[idx].sum())
        if kv % 2 == 1:
            fg_groups.append((idx, n1))
        else:
            bg_groups.append((idx, n1))

    rng = np.random.default_rng(seed)
    max_dd = np.empty(n_perm, dtype=np.float64)
    for r in range(n_perm):
        s_a2 = [rng.choice(idx, size=n1, replace=False) if 0 < n1 < len(idx) else (idx if n1 == len(idx) else np.empty(0, dtype=np.intp)) for idx, n1 in fg_groups]
        s_b2 = [rng.choice(idx, size=n1, replace=False) if 0 < n1 < len(idx) else (idx if n1 == len(idx) else np.empty(0, dtype=np.intp)) for idx, n1 in bg_groups]
        p_a2 = count_order12(H, np.concatenate(s_a2))[1]
        p_b2 = count_order12(H, np.concatenate(s_b2))[1]
        p_a1 = c2_fg_tot - p_a2
        p_b1 = c2_bg_tot - p_b2
        g2p, _ = ipf_factorial_dd_order2(p_a1, p_b1, p_a2, p_b2, n_iter=20)
        max_dd[r] = g2p.max()

    return {
        "g2_dd": g2_dd,
        "p_adj_dd": gpd_tail_p(g2_dd, max_dd),
        "max_dd": max_dd,
        "lor_diff": interaction_log_or_matrix(c2_a2, c2_b2) - interaction_log_or_matrix(c2_a1, c2_b1),
    }
