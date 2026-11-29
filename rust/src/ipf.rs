//! Exact two-sample 2x4^k IPF, 2x2x4^k factorial dd IPF, Amari per-order KL decomposition,
//! and double-centred 4x4 log-odds-ratio interaction matrices for orders k = 1, 2, 3.

// ================================ Order 1 ================================

/// Exact two-sample 2x4 deviance G^2 (3 df).
#[inline]
pub fn g2_order1_twosample(ca: &[f64; 4], cb: &[f64; 4]) -> f64 {
    let mut ra = 0.0;
    let mut rb = 0.0;
    let mut col = [0.0; 4];
    for a in 0..4 {
        ra += ca[a];
        rb += cb[a];
        col[a] = ca[a] + cb[a];
    }
    let tot = ra + rb;
    if tot <= 0.0 || ra <= 0.0 || rb <= 0.0 {
        return 0.0;
    }
    let inv_tot = 1.0 / tot;
    let mut acc = 0.0;
    for a in 0..4 {
        if col[a] > 0.0 {
            if ca[a] > 0.0 {
                let mu = ra * col[a] * inv_tot;
                acc += ca[a] * (ca[a] / mu).ln();
            }
            if cb[a] > 0.0 {
                let mu = rb * col[a] * inv_tot;
                acc += cb[a] * (cb[a] / mu).ln();
            }
        }
    }
    (2.0 * acc).max(0.0)
}

/// Order-1 KL(p_A || p_B) in nats with Dirichlet pseudocount.
pub fn amari_kl_order1(ca: &[f64; 4], cb: &[f64; 4], pseudo: f64) -> f64 {
    let sa: f64 = ca.iter().sum::<f64>() + 4.0 * pseudo;
    let sb: f64 = cb.iter().sum::<f64>() + 4.0 * pseudo;
    let mut kl = 0.0;
    for a in 0..4 {
        let pa = (ca[a] + pseudo) / sa;
        let pb = (cb[a] + pseudo) / sb;
        kl += pa * (pa / pb).ln();
    }
    kl.max(0.0)
}

/// Exact 2x2x4 no-3-way-interaction IPF for factorial dd at order 1 (3 df).
/// Table layout: `[c][g][a]` where `c in 0..2`, `g in 0..2` (0=A, 1=B), `a in 0..4`.
pub fn ipf_factorial_dd_order1(
    ca1: &[f64; 4],
    cb1: &[f64; 4],
    ca2: &[f64; 4],
    cb2: &[f64; 4],
    n_iter: usize,
    tol: f64,
) -> f64 {
    let mut c = [[[0.0f64; 4]; 2]; 2];
    c[0][0] = *ca1;
    c[0][1] = *cb1;
    c[1][0] = *ca2;
    c[1][1] = *cb2;

    let mut m_cg = [[0.0; 2]; 2];
    let mut m_ca = [[0.0; 4]; 2];
    let mut m_ga = [[0.0; 4]; 2];
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                let v = c[ci][gi][a];
                m_cg[ci][gi] += v;
                m_ca[ci][a] += v;
                m_ga[gi][a] += v;
            }
        }
    }

    let mut mu = [[[0.0f64; 4]; 2]; 2];
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                if m_cg[ci][gi] > 0.0 && m_ca[ci][a] > 0.0 && m_ga[gi][a] > 0.0 {
                    mu[ci][gi][a] = 1.0;
                }
            }
        }
    }

    for it in 0..n_iter {
        // Scale (c, g)
        for ci in 0..2 {
            for gi in 0..2 {
                let s: f64 = mu[ci][gi].iter().sum();
                if s > 0.0 {
                    let f = m_cg[ci][gi] / s;
                    for a in 0..4 {
                        mu[ci][gi][a] *= f;
                    }
                }
            }
        }
        // Scale (c, a)
        for ci in 0..2 {
            for a in 0..4 {
                let s = mu[ci][0][a] + mu[ci][1][a];
                if s > 0.0 {
                    let f = m_ca[ci][a] / s;
                    mu[ci][0][a] *= f;
                    mu[ci][1][a] *= f;
                }
            }
        }
        // Scale (g, a)
        for gi in 0..2 {
            for a in 0..4 {
                let s = mu[0][gi][a] + mu[1][gi][a];
                if s > 0.0 {
                    let f = m_ga[gi][a] / s;
                    mu[0][gi][a] *= f;
                    mu[1][gi][a] *= f;
                }
            }
        }
        if it >= 5 && it % 5 == 0 {
            let mut err = 0.0f64;
            for ci in 0..2 {
                for gi in 0..2 {
                    let s: f64 = mu[ci][gi].iter().sum();
                    err = err.max((s - m_cg[ci][gi]).abs());
                }
            }
            if err < tol {
                break;
            }
        }
    }

    let mut acc = 0.0;
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                let obs = c[ci][gi][a];
                let exp = mu[ci][gi][a];
                if obs > 0.0 && exp > 0.0 {
                    acc += obs * (obs / exp).ln();
                }
            }
        }
    }
    (2.0 * acc).max(0.0)
}

// ================================ Order 2 ================================

/// Exact two-sample 2x4x4 no-3-way-interaction IPF (9 df).
#[inline]
pub fn ipf_twosample_order2(
    ca: &[f64; 16],
    cb: &[f64; 16],
    n_iter: usize,
    tol: f64,
) -> f64 {
    let mut m_ga = [[0.0f64; 4]; 2];
    let mut m_gb = [[0.0f64; 4]; 2];
    let mut m_ab = [0.0f64; 16];

    for a in 0..4 {
        for b in 0..4 {
            let idx = 4 * a + b;
            let va = ca[idx];
            let vb = cb[idx];
            m_ga[0][a] += va;
            m_ga[1][a] += vb;
            m_gb[0][b] += va;
            m_gb[1][b] += vb;
            m_ab[idx] = va + vb;
        }
    }

    let mut mu0 = [0.0f64; 16];
    let mut mu1 = [0.0f64; 16];
    for a in 0..4 {
        for b in 0..4 {
            let idx = 4 * a + b;
            if m_ab[idx] > 0.0 {
                if m_ga[0][a] > 0.0 && m_gb[0][b] > 0.0 {
                    mu0[idx] = 1.0;
                }
                if m_ga[1][a] > 0.0 && m_gb[1][b] > 0.0 {
                    mu1[idx] = 1.0;
                }
            }
        }
    }

    for it in 0..n_iter {
        // Margin (g, a)
        for a in 0..4 {
            let base = 4 * a;
            let s0 = mu0[base] + mu0[base + 1] + mu0[base + 2] + mu0[base + 3];
            if s0 > 0.0 {
                let f = m_ga[0][a] / s0;
                mu0[base] *= f;
                mu0[base + 1] *= f;
                mu0[base + 2] *= f;
                mu0[base + 3] *= f;
            }
            let s1 = mu1[base] + mu1[base + 1] + mu1[base + 2] + mu1[base + 3];
            if s1 > 0.0 {
                let f = m_ga[1][a] / s1;
                mu1[base] *= f;
                mu1[base + 1] *= f;
                mu1[base + 2] *= f;
                mu1[base + 3] *= f;
            }
        }
        // Margin (g, b)
        for b in 0..4 {
            let s0 = mu0[b] + mu0[4 + b] + mu0[8 + b] + mu0[12 + b];
            if s0 > 0.0 {
                let f = m_gb[0][b] / s0;
                mu0[b] *= f;
                mu0[4 + b] *= f;
                mu0[8 + b] *= f;
                mu0[12 + b] *= f;
            }
            let s1 = mu1[b] + mu1[4 + b] + mu1[8 + b] + mu1[12 + b];
            if s1 > 0.0 {
                let f = m_gb[1][b] / s1;
                mu1[b] *= f;
                mu1[4 + b] *= f;
                mu1[8 + b] *= f;
                mu1[12 + b] *= f;
            }
        }
        // Margin (a, b)
        for idx in 0..16 {
            let s = mu0[idx] + mu1[idx];
            if s > 0.0 {
                let f = m_ab[idx] / s;
                mu0[idx] *= f;
                mu1[idx] *= f;
            }
        }

        if it >= 5 && it % 5 == 0 {
            let mut err = 0.0f64;
            for a in 0..4 {
                let base = 4 * a;
                let s0 = mu0[base] + mu0[base + 1] + mu0[base + 2] + mu0[base + 3];
                let s1 = mu1[base] + mu1[base + 1] + mu1[base + 2] + mu1[base + 3];
                err = err.max((s0 - m_ga[0][a]).abs()).max((s1 - m_ga[1][a]).abs());
            }
            for b in 0..4 {
                let s0 = mu0[b] + mu0[4 + b] + mu0[8 + b] + mu0[12 + b];
                let s1 = mu1[b] + mu1[4 + b] + mu1[8 + b] + mu1[12 + b];
                err = err.max((s0 - m_gb[0][b]).abs()).max((s1 - m_gb[1][b]).abs());
            }
            if err < tol {
                break;
            }
        }
    }

    let mut acc = 0.0;
    for idx in 0..16 {
        if ca[idx] > 0.0 && mu0[idx] > 0.0 {
            acc += ca[idx] * (ca[idx] / mu0[idx]).ln();
        }
        if cb[idx] > 0.0 && mu1[idx] > 0.0 {
            acc += cb[idx] * (cb[idx] / mu1[idx]).ln();
        }
    }
    (2.0 * acc).max(0.0)
}

/// Amari orthogonal KL decomposition for order 2: KL(A||B) = KL_1 + KL_2 (nats).
pub fn amari_kl_order2(ca: &[f64; 16], cb: &[f64; 16], pseudo: f64) -> (f64, f64, f64) {
    let sa: f64 = ca.iter().sum::<f64>() + 16.0 * pseudo;
    let sb: f64 = cb.iter().sum::<f64>() + 16.0 * pseudo;
    let mut pa = [0.0f64; 16];
    let mut pb = [0.0f64; 16];
    let mut ma = [0.0f64; 4];
    let mut mb = [0.0f64; 4];
    for a in 0..4 {
        for b in 0..4 {
            let idx = 4 * a + b;
            pa[idx] = (ca[idx] + pseudo) / sa;
            pb[idx] = (cb[idx] + pseudo) / sb;
            ma[a] += pa[idx];
            mb[b] += pa[idx];
        }
    }
    let mut q1 = pb;
    for _ in 0..50 {
        for a in 0..4 {
            let base = 4 * a;
            let s = q1[base] + q1[base + 1] + q1[base + 2] + q1[base + 3];
            if s > 0.0 {
                let f = ma[a] / s;
                q1[base] *= f;
                q1[base + 1] *= f;
                q1[base + 2] *= f;
                q1[base + 3] *= f;
            }
        }
        for b in 0..4 {
            let s = q1[b] + q1[4 + b] + q1[8 + b] + q1[12 + b];
            if s > 0.0 {
                let f = mb[b] / s;
                q1[b] *= f;
                q1[4 + b] *= f;
                q1[8 + b] *= f;
                q1[12 + b] *= f;
            }
        }
    }
    let mut kl_tot = 0.0;
    let mut kl_1 = 0.0;
    let mut kl_2 = 0.0;
    for idx in 0..16 {
        kl_tot += pa[idx] * (pa[idx] / pb[idx]).ln();
        kl_1 += q1[idx] * (q1[idx] / pb[idx]).ln();
        kl_2 += pa[idx] * (pa[idx] / q1[idx]).ln();
    }
    (kl_tot.max(0.0), kl_1.max(0.0), kl_2.max(0.0))
}

/// Double-centred 4x4 log-odds-ratio interaction matrix.
pub fn interaction_lor_order2(ca: &[f64; 16], cb: &[f64; 16], pseudo: f64) -> [f64; 16] {
    let mut d = [0.0f64; 16];
    for idx in 0..16 {
        d[idx] = (ca[idx] + pseudo).ln() - (cb[idx] + pseudo).ln();
    }
    // Subtract column means (axis 1 in (4,4) -> mean over rows a for each b)
    for b in 0..4 {
        let m = 0.25 * (d[b] + d[4 + b] + d[8 + b] + d[12 + b]);
        d[b] -= m;
        d[4 + b] -= m;
        d[8 + b] -= m;
        d[12 + b] -= m;
    }
    // Subtract row means (axis 2 in (4,4) -> mean over cols b for each a)
    for a in 0..4 {
        let base = 4 * a;
        let m = 0.25 * (d[base] + d[base + 1] + d[base + 2] + d[base + 3]);
        d[base] -= m;
        d[base + 1] -= m;
        d[base + 2] -= m;
        d[base + 3] -= m;
    }
    d
}

/// Mean Watson-Crick anti-diagonal LOR vs non-WC LOR.
pub fn wc_vs_nonwc_lor(lor: &[f64; 16]) -> (f64, f64) {
    let wc = 0.25 * (lor[3] + lor[6] + lor[9] + lor[12]);
    let mut non_wc = 0.0;
    for a in 0..4 {
        for b in 0..4 {
            if a + b != 3 {
                non_wc += lor[4 * a + b];
            }
        }
    }
    (wc, non_wc / 12.0)
}

/// Exact 2x2x4x4 no-4-way-interaction IPF for factorial dd at order 2 (9 df).
#[inline]
pub fn ipf_factorial_dd_order2(
    ca1: &[f64; 16],
    cb1: &[f64; 16],
    ca2: &[f64; 16],
    cb2: &[f64; 16],
    n_iter: usize,
    tol: f64,
) -> f64 {
    let c = [[*ca1, *cb1], [*ca2, *cb2]]; // [cond][grp][4*a+b]
    let mut m_cga = [[[0.0f64; 4]; 2]; 2];
    let mut m_cgb = [[[0.0f64; 4]; 2]; 2];
    let mut m_cab = [[0.0f64; 16]; 2];
    let mut m_gab = [[0.0f64; 16]; 2];

    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                for b in 0..4 {
                    let idx = 4 * a + b;
                    let v = c[ci][gi][idx];
                    m_cga[ci][gi][a] += v;
                    m_cgb[ci][gi][b] += v;
                    m_cab[ci][idx] += v;
                    m_gab[gi][idx] += v;
                }
            }
        }
    }

    let mut mu = [[[0.0f64; 16]; 2]; 2];
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                for b in 0..4 {
                    let idx = 4 * a + b;
                    if m_cga[ci][gi][a] > 0.0
                        && m_cgb[ci][gi][b] > 0.0
                        && m_cab[ci][idx] > 0.0
                        && m_gab[gi][idx] > 0.0
                    {
                        mu[ci][gi][idx] = 1.0;
                    }
                }
            }
        }
    }

    for it in 0..n_iter {
        // (c, g, a)
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    let base = 4 * a;
                    let s = mu[ci][gi][base]
                        + mu[ci][gi][base + 1]
                        + mu[ci][gi][base + 2]
                        + mu[ci][gi][base + 3];
                    if s > 0.0 {
                        let f = m_cga[ci][gi][a] / s;
                        mu[ci][gi][base] *= f;
                        mu[ci][gi][base + 1] *= f;
                        mu[ci][gi][base + 2] *= f;
                        mu[ci][gi][base + 3] *= f;
                    }
                }
            }
        }
        // (c, g, b)
        for ci in 0..2 {
            for gi in 0..2 {
                for b in 0..4 {
                    let s = mu[ci][gi][b]
                        + mu[ci][gi][4 + b]
                        + mu[ci][gi][8 + b]
                        + mu[ci][gi][12 + b];
                    if s > 0.0 {
                        let f = m_cgb[ci][gi][b] / s;
                        mu[ci][gi][b] *= f;
                        mu[ci][gi][4 + b] *= f;
                        mu[ci][gi][8 + b] *= f;
                        mu[ci][gi][12 + b] *= f;
                    }
                }
            }
        }
        // (c, a, b)
        for ci in 0..2 {
            for idx in 0..16 {
                let s = mu[ci][0][idx] + mu[ci][1][idx];
                if s > 0.0 {
                    let f = m_cab[ci][idx] / s;
                    mu[ci][0][idx] *= f;
                    mu[ci][1][idx] *= f;
                }
            }
        }
        // (g, a, b)
        for gi in 0..2 {
            for idx in 0..16 {
                let s = mu[0][gi][idx] + mu[1][gi][idx];
                if s > 0.0 {
                    let f = m_gab[gi][idx] / s;
                    mu[0][gi][idx] *= f;
                    mu[1][gi][idx] *= f;
                }
            }
        }
        if it >= 8 && it % 8 == 0 {
            let mut err = 0.0f64;
            for ci in 0..2 {
                for gi in 0..2 {
                    for a in 0..4 {
                        let base = 4 * a;
                        let s = mu[ci][gi][base]
                            + mu[ci][gi][base + 1]
                            + mu[ci][gi][base + 2]
                            + mu[ci][gi][base + 3];
                        err = err.max((s - m_cga[ci][gi][a]).abs());
                    }
                    for b in 0..4 {
                        let s = mu[ci][gi][b]
                            + mu[ci][gi][4 + b]
                            + mu[ci][gi][8 + b]
                            + mu[ci][gi][12 + b];
                        err = err.max((s - m_cgb[ci][gi][b]).abs());
                    }
                }
                for idx in 0..16 {
                    let s = mu[ci][0][idx] + mu[ci][1][idx];
                    err = err.max((s - m_cab[ci][idx]).abs());
                }
            }
            if err < tol {
                break;
            }
        }
    }

    let mut acc = 0.0;
    for ci in 0..2 {
        for gi in 0..2 {
            for idx in 0..16 {
                let obs = c[ci][gi][idx];
                let exp = mu[ci][gi][idx];
                if obs > 0.0 && exp > 0.0 {
                    acc += obs * (obs / exp).ln();
                }
            }
        }
    }
    (2.0 * acc).max(0.0)
}

/// Exact stratified Sx2x2x4 common-interaction IPF testing a shared order-1 dd effect (3 df)
/// conditional on stratum s (eliminating Simpson/non-collapsibility pooling bias across strata).
pub fn ipf_stratified_dd_order1(
    strata_tables: &[([[f64; 4]; 2], [[f64; 4]; 2])], // per stratum: ([a1, b1], [a2, b2])
    n_iter: usize,
    tol: f64,
) -> f64 {
    // Filter to informative strata where all 4 (cond, grp) totals > 0
    let mut active: Vec<[[[f64; 4]; 2]; 2]> = Vec::new();
    for &(g0, g1) in strata_tables {
        let c = [g0, g1];
        let mut ok = true;
        for ci in 0..2 {
            for gi in 0..2 {
                if c[ci][gi].iter().sum::<f64>() <= 0.0 {
                    ok = false;
                }
            }
        }
        if ok {
            active.push(c);
        }
    }
    if active.is_empty() {
        return 0.0;
    }
    if active.len() == 1 {
        let c = &active[0];
        return ipf_factorial_dd_order1(&c[0][0], &c[0][1], &c[1][0], &c[1][1], n_iter, tol);
    }

    let ns = active.len();
    let mut m_cg = vec![[[0.0f64; 2]; 2]; ns];
    let mut m_ca = vec![[[0.0f64; 4]; 2]; ns];
    let mut m_ga = vec![[[0.0f64; 4]; 2]; ns];
    let mut m_pool = [[[0.0f64; 4]; 2]; 2];
    let mut mu0 = vec![[[[0.0f64; 4]; 2]; 2]; ns];

    for (s, c) in active.iter().enumerate() {
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    let v = c[ci][gi][a];
                    m_cg[s][ci][gi] += v;
                    m_ca[s][ci][a] += v;
                    m_ga[s][gi][a] += v;
                    m_pool[ci][gi][a] += v;
                }
            }
        }
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    if m_cg[s][ci][gi] > 0.0 && m_ca[s][ci][a] > 0.0 && m_ga[s][gi][a] > 0.0 {
                        mu0[s][ci][gi][a] = 1.0;
                    }
                }
            }
        }
        // Fit H0 per stratum
        for it in 0..n_iter {
            for ci in 0..2 {
                for gi in 0..2 {
                    let sm: f64 = mu0[s][ci][gi].iter().sum();
                    if sm > 0.0 {
                        let f = m_cg[s][ci][gi] / sm;
                        for a in 0..4 {
                            mu0[s][ci][gi][a] *= f;
                        }
                    }
                }
            }
            for ci in 0..2 {
                for a in 0..4 {
                    let sm = mu0[s][ci][0][a] + mu0[s][ci][1][a];
                    if sm > 0.0 {
                        let f = m_ca[s][ci][a] / sm;
                        mu0[s][ci][0][a] *= f;
                        mu0[s][ci][1][a] *= f;
                    }
                }
            }
            for gi in 0..2 {
                for a in 0..4 {
                    let sm = mu0[s][0][gi][a] + mu0[s][1][gi][a];
                    if sm > 0.0 {
                        let f = m_ga[s][gi][a] / sm;
                        mu0[s][0][gi][a] *= f;
                        mu0[s][1][gi][a] *= f;
                    }
                }
            }
            if it >= 5 && it % 5 == 0 {
                let mut err = 0.0f64;
                for ci in 0..2 {
                    for gi in 0..2 {
                        let sm: f64 = mu0[s][ci][gi].iter().sum();
                        err = err.max((sm - m_cg[s][ci][gi]).abs());
                    }
                }
                if err < tol {
                    break;
                }
            }
        }
    }

    // Fit H1: H0 margins + pooled (c, g, a) margin
    let mut mu1 = mu0.clone();
    for it in 0..n_iter {
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    let mut sm = 0.0;
                    for s in 0..ns {
                        sm += mu1[s][ci][gi][a];
                    }
                    if sm > 0.0 {
                        let f = m_pool[ci][gi][a] / sm;
                        for s in 0..ns {
                            mu1[s][ci][gi][a] *= f;
                        }
                    }
                }
            }
        }
        for s in 0..ns {
            for ci in 0..2 {
                for gi in 0..2 {
                    let sm: f64 = mu1[s][ci][gi].iter().sum();
                    if sm > 0.0 {
                        let f = m_cg[s][ci][gi] / sm;
                        for a in 0..4 {
                            mu1[s][ci][gi][a] *= f;
                        }
                    }
                }
            }
            for ci in 0..2 {
                for a in 0..4 {
                    let sm = mu1[s][ci][0][a] + mu1[s][ci][1][a];
                    if sm > 0.0 {
                        let f = m_ca[s][ci][a] / sm;
                        mu1[s][ci][0][a] *= f;
                        mu1[s][ci][1][a] *= f;
                    }
                }
            }
            for gi in 0..2 {
                for a in 0..4 {
                    let sm = mu1[s][0][gi][a] + mu1[s][1][gi][a];
                    if sm > 0.0 {
                        let f = m_ga[s][gi][a] / sm;
                        mu1[s][0][gi][a] *= f;
                        mu1[s][1][gi][a] *= f;
                    }
                }
            }
        }
        if it >= 5 && it % 5 == 0 {
            let mut err = 0.0f64;
            for ci in 0..2 {
                for gi in 0..2 {
                    for a in 0..4 {
                        let mut sm = 0.0;
                        for s in 0..ns {
                            sm += mu1[s][ci][gi][a];
                        }
                        err = err.max((sm - m_pool[ci][gi][a]).abs());
                    }
                }
            }
            if err < tol {
                break;
            }
        }
    }

    // Exact nested LRT: 2 * KL(mu1 || mu0) >= 0 (Pythagorean identity)
    let mut acc = 0.0;
    for s in 0..ns {
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    let m1 = mu1[s][ci][gi][a];
                    let m0 = mu0[s][ci][gi][a];
                    if m1 > 0.0 && m0 > 0.0 {
                        acc += m1 * (m1 / m0).ln();
                    }
                }
            }
        }
    }
    (2.0 * acc).max(0.0)
}

/// Exact stratified Sx2x2x4x4 common-interaction IPF testing a shared order-2 dd effect (9 df)
/// conditional on stratum s. Eliminates Simpson/non-collapsibility bias when conditions have
/// different stratum (e.g. trinucleotide) mixtures.
pub fn ipf_stratified_dd_order2(
    strata_tables: &[([[f64; 16]; 2], [[f64; 16]; 2])], // per stratum: ([a1, b1], [a2, b2])
    n_iter: usize,
    tol: f64,
) -> f64 {
    let mut active: Vec<[[[f64; 16]; 2]; 2]> = Vec::new();
    for &(g0, g1) in strata_tables {
        let c = [g0, g1];
        let mut ok = true;
        for ci in 0..2 {
            for gi in 0..2 {
                if c[ci][gi].iter().sum::<f64>() <= 0.0 {
                    ok = false;
                }
            }
        }
        if ok {
            active.push(c);
        }
    }
    if active.is_empty() {
        return 0.0;
    }
    if active.len() == 1 {
        let c = &active[0];
        return ipf_factorial_dd_order2(&c[0][0], &c[0][1], &c[1][0], &c[1][1], n_iter, tol);
    }

    let ns = active.len();
    let mut m_cga = vec![[[[0.0f64; 4]; 2]; 2]; ns];
    let mut m_cgb = vec![[[[0.0f64; 4]; 2]; 2]; ns];
    let mut m_cab = vec![[[0.0f64; 16]; 2]; ns];
    let mut m_gab = vec![[[0.0f64; 16]; 2]; ns];
    let mut m_pool = [[[0.0f64; 16]; 2]; 2];
    let mut mu0 = vec![[[[0.0f64; 16]; 2]; 2]; ns];

    for (s, c) in active.iter().enumerate() {
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    for b in 0..4 {
                        let idx = 4 * a + b;
                        let v = c[ci][gi][idx];
                        m_cga[s][ci][gi][a] += v;
                        m_cgb[s][ci][gi][b] += v;
                        m_cab[s][ci][idx] += v;
                        m_gab[s][gi][idx] += v;
                        m_pool[ci][gi][idx] += v;
                    }
                }
            }
        }
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    for b in 0..4 {
                        let idx = 4 * a + b;
                        if m_cga[s][ci][gi][a] > 0.0
                            && m_cgb[s][ci][gi][b] > 0.0
                            && m_cab[s][ci][idx] > 0.0
                            && m_gab[s][gi][idx] > 0.0
                        {
                            mu0[s][ci][gi][idx] = 1.0;
                        }
                    }
                }
            }
        }

        // Fit H0 per stratum
        for it in 0..n_iter {
            ipf_step_2216(&mut mu0[s], &m_cga[s], &m_cgb[s], &m_cab[s], &m_gab[s]);
            if it >= 6 && it % 6 == 0 {
                let err = max_err_2216(&mu0[s], &m_cga[s], &m_cgb[s], &m_cab[s]);
                if err < tol {
                    break;
                }
            }
        }
    }

    // Fit H1: H0 margins + pooled (c, g, a, b) margin
    let mut mu1 = mu0.clone();
    for it in 0..n_iter {
        // Pooled (c, g, a, b) scaling step
        for ci in 0..2 {
            for gi in 0..2 {
                for idx in 0..16 {
                    let mut sm = 0.0;
                    for s in 0..ns {
                        sm += mu1[s][ci][gi][idx];
                    }
                    if sm > 0.0 {
                        let f = m_pool[ci][gi][idx] / sm;
                        for s in 0..ns {
                            mu1[s][ci][gi][idx] *= f;
                        }
                    }
                }
            }
        }
        // Per-stratum 3-way margin scaling
        for s in 0..ns {
            ipf_step_2216(&mut mu1[s], &m_cga[s], &m_cgb[s], &m_cab[s], &m_gab[s]);
        }
        if it >= 6 && it % 6 == 0 {
            let mut err = 0.0f64;
            for ci in 0..2 {
                for gi in 0..2 {
                    for idx in 0..16 {
                        let mut sm = 0.0;
                        for s in 0..ns {
                            sm += mu1[s][ci][gi][idx];
                        }
                        err = err.max((sm - m_pool[ci][gi][idx]).abs());
                    }
                }
            }
            if err < tol {
                break;
            }
        }
    }

    // Exact nested LRT: 2 * KL(mu1 || mu0) >= 0 (Pythagorean identity, 9 df)
    let mut acc = 0.0;
    for s in 0..ns {
        for ci in 0..2 {
            for gi in 0..2 {
                for idx in 0..16 {
                    let m1 = mu1[s][ci][gi][idx];
                    let m0 = mu0[s][ci][gi][idx];
                    if m1 > 0.0 && m0 > 0.0 {
                        acc += m1 * (m1 / m0).ln();
                    }
                }
            }
        }
    }
    (2.0 * acc).max(0.0)
}

#[inline]
fn ipf_step_2216(
    mu: &mut [[[f64; 16]; 2]; 2],
    m_cga: &[[[f64; 4]; 2]; 2],
    m_cgb: &[[[f64; 4]; 2]; 2],
    m_cab: &[[f64; 16]; 2],
    m_gab: &[[f64; 16]; 2],
) {
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                let base = 4 * a;
                let s = mu[ci][gi][base]
                    + mu[ci][gi][base + 1]
                    + mu[ci][gi][base + 2]
                    + mu[ci][gi][base + 3];
                if s > 0.0 {
                    let f = m_cga[ci][gi][a] / s;
                    mu[ci][gi][base] *= f;
                    mu[ci][gi][base + 1] *= f;
                    mu[ci][gi][base + 2] *= f;
                    mu[ci][gi][base + 3] *= f;
                }
            }
        }
    }
    for ci in 0..2 {
        for gi in 0..2 {
            for b in 0..4 {
                let s = mu[ci][gi][b]
                    + mu[ci][gi][4 + b]
                    + mu[ci][gi][8 + b]
                    + mu[ci][gi][12 + b];
                if s > 0.0 {
                    let f = m_cgb[ci][gi][b] / s;
                    mu[ci][gi][b] *= f;
                    mu[ci][gi][4 + b] *= f;
                    mu[ci][gi][8 + b] *= f;
                    mu[ci][gi][12 + b] *= f;
                }
            }
        }
    }
    for ci in 0..2 {
        for idx in 0..16 {
            let s = mu[ci][0][idx] + mu[ci][1][idx];
            if s > 0.0 {
                let f = m_cab[ci][idx] / s;
                mu[ci][0][idx] *= f;
                mu[ci][1][idx] *= f;
            }
        }
    }
    for gi in 0..2 {
        for idx in 0..16 {
            let s = mu[0][gi][idx] + mu[1][gi][idx];
            if s > 0.0 {
                let f = m_gab[gi][idx] / s;
                mu[0][gi][idx] *= f;
                mu[1][gi][idx] *= f;
            }
        }
    }
}

#[inline]
fn max_err_2216(
    mu: &[[[f64; 16]; 2]; 2],
    m_cga: &[[[f64; 4]; 2]; 2],
    m_cgb: &[[[f64; 4]; 2]; 2],
    m_cab: &[[f64; 16]; 2],
) -> f64 {
    let mut err = 0.0f64;
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                let base = 4 * a;
                let s = mu[ci][gi][base]
                    + mu[ci][gi][base + 1]
                    + mu[ci][gi][base + 2]
                    + mu[ci][gi][base + 3];
                err = err.max((s - m_cga[ci][gi][a]).abs());
            }
            for b in 0..4 {
                let s = mu[ci][gi][b]
                    + mu[ci][gi][4 + b]
                    + mu[ci][gi][8 + b]
                    + mu[ci][gi][12 + b];
                err = err.max((s - m_cgb[ci][gi][b]).abs());
            }
        }
        for idx in 0..16 {
            let s = mu[ci][0][idx] + mu[ci][1][idx];
            err = err.max((s - m_cab[ci][idx]).abs());
        }
    }
    err
}

/// Stratum-weighted double-centred 4x4 log-OR difference (zero Simpson pooling bias).
pub fn stratified_lor_diff_order2(
    strata_tables: &[([[f64; 16]; 2], [[f64; 16]; 2])],
    pseudo: f64,
) -> [f64; 16] {
    let mut num = [0.0f64; 16];
    let mut w_tot = 0.0f64;
    for &(g0, g1) in strata_tables {
        let n_a1: f64 = g0[0].iter().sum();
        let n_b1: f64 = g0[1].iter().sum();
        let n_a2: f64 = g1[0].iter().sum();
        let n_b2: f64 = g1[1].iter().sum();
        if n_a1 <= 0.0 || n_b1 <= 0.0 || n_a2 <= 0.0 || n_b2 <= 0.0 {
            continue;
        }
        let w = 1.0 / (1.0 / n_a1 + 1.0 / n_b1 + 1.0 / n_a2 + 1.0 / n_b2);
        let l1 = interaction_lor_order2(&g0[0], &g0[1], pseudo);
        let l2 = interaction_lor_order2(&g1[0], &g1[1], pseudo);
        for idx in 0..16 {
            num[idx] += w * (l2[idx] - l1[idx]);
        }
        w_tot += w;
    }
    if w_tot > 0.0 {
        for v in &mut num {
            *v /= w_tot;
        }
    }
    num
}

// ================================ Order 3 ================================

/// Exact two-sample 2x4x4x4 no-4-way-interaction IPF (27 df).
/// Returns `(g2, min_exp_pos, n_pos_cells)`.
#[inline]
pub fn ipf_twosample_order3(
    ca: &[f64; 64],
    cb: &[f64; 64],
    n_iter: usize,
    tol: f64,
) -> (f64, f64, usize) {
    let mut m_gab = [[0.0f64; 16]; 2];
    let mut m_gac = [[0.0f64; 16]; 2];
    let mut m_gbc = [[0.0f64; 16]; 2];
    let mut m_abc = [0.0f64; 64];

    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let idx = 16 * a + 4 * b + c;
                let va = ca[idx];
                let vb = cb[idx];
                let ab = 4 * a + b;
                let ac = 4 * a + c;
                let bc = 4 * b + c;
                m_gab[0][ab] += va;
                m_gab[1][ab] += vb;
                m_gac[0][ac] += va;
                m_gac[1][ac] += vb;
                m_gbc[0][bc] += va;
                m_gbc[1][bc] += vb;
                m_abc[idx] = va + vb;
            }
        }
    }

    let mut mu0 = [0.0f64; 64];
    let mut mu1 = [0.0f64; 64];
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let idx = 16 * a + 4 * b + c;
                if m_abc[idx] > 0.0 {
                    let ab = 4 * a + b;
                    let ac = 4 * a + c;
                    let bc = 4 * b + c;
                    if m_gab[0][ab] > 0.0 && m_gac[0][ac] > 0.0 && m_gbc[0][bc] > 0.0 {
                        mu0[idx] = 1.0;
                    }
                    if m_gab[1][ab] > 0.0 && m_gac[1][ac] > 0.0 && m_gbc[1][bc] > 0.0 {
                        mu1[idx] = 1.0;
                    }
                }
            }
        }
    }

    for it in 0..n_iter {
        // (g, a, b)
        for ab in 0..16 {
            let base = 4 * ab;
            let s0 = mu0[base] + mu0[base + 1] + mu0[base + 2] + mu0[base + 3];
            if s0 > 0.0 {
                let f = m_gab[0][ab] / s0;
                mu0[base] *= f;
                mu0[base + 1] *= f;
                mu0[base + 2] *= f;
                mu0[base + 3] *= f;
            }
            let s1 = mu1[base] + mu1[base + 1] + mu1[base + 2] + mu1[base + 3];
            if s1 > 0.0 {
                let f = m_gab[1][ab] / s1;
                mu1[base] *= f;
                mu1[base + 1] *= f;
                mu1[base + 2] *= f;
                mu1[base + 3] *= f;
            }
        }
        // (g, a, c)
        for a in 0..4 {
            let abase = 16 * a;
            for c in 0..4 {
                let ac = 4 * a + c;
                let s0 = mu0[abase + c] + mu0[abase + 4 + c] + mu0[abase + 8 + c] + mu0[abase + 12 + c];
                if s0 > 0.0 {
                    let f = m_gac[0][ac] / s0;
                    mu0[abase + c] *= f;
                    mu0[abase + 4 + c] *= f;
                    mu0[abase + 8 + c] *= f;
                    mu0[abase + 12 + c] *= f;
                }
                let s1 = mu1[abase + c] + mu1[abase + 4 + c] + mu1[abase + 8 + c] + mu1[abase + 12 + c];
                if s1 > 0.0 {
                    let f = m_gac[1][ac] / s1;
                    mu1[abase + c] *= f;
                    mu1[abase + 4 + c] *= f;
                    mu1[abase + 8 + c] *= f;
                    mu1[abase + 12 + c] *= f;
                }
            }
        }
        // (g, b, c)
        for bc in 0..16 {
            let s0 = mu0[bc] + mu0[16 + bc] + mu0[32 + bc] + mu0[48 + bc];
            if s0 > 0.0 {
                let f = m_gbc[0][bc] / s0;
                mu0[bc] *= f;
                mu0[16 + bc] *= f;
                mu0[32 + bc] *= f;
                mu0[48 + bc] *= f;
            }
            let s1 = mu1[bc] + mu1[16 + bc] + mu1[32 + bc] + mu1[48 + bc];
            if s1 > 0.0 {
                let f = m_gbc[1][bc] / s1;
                mu1[bc] *= f;
                mu1[16 + bc] *= f;
                mu1[32 + bc] *= f;
                mu1[48 + bc] *= f;
            }
        }
        // (a, b, c)
        for idx in 0..64 {
            let s = mu0[idx] + mu1[idx];
            if s > 0.0 {
                let f = m_abc[idx] / s;
                mu0[idx] *= f;
                mu1[idx] *= f;
            }
        }

        if it >= 6 && it % 6 == 0 {
            let mut err = 0.0f64;
            for ab in 0..16 {
                let base = 4 * ab;
                let s0 = mu0[base] + mu0[base + 1] + mu0[base + 2] + mu0[base + 3];
                let s1 = mu1[base] + mu1[base + 1] + mu1[base + 2] + mu1[base + 3];
                err = err.max((s0 - m_gab[0][ab]).abs()).max((s1 - m_gab[1][ab]).abs());
            }
            if err < tol {
                break;
            }
        }
    }

    let mut acc = 0.0;
    let mut min_exp = f64::INFINITY;
    let mut n_pos = 0usize;
    for idx in 0..64 {
        if mu0[idx] > 0.0 {
            n_pos += 1;
            min_exp = min_exp.min(mu0[idx]);
            if ca[idx] > 0.0 {
                acc += ca[idx] * (ca[idx] / mu0[idx]).ln();
            }
        }
        if mu1[idx] > 0.0 {
            n_pos += 1;
            min_exp = min_exp.min(mu1[idx]);
            if cb[idx] > 0.0 {
                acc += cb[idx] * (cb[idx] / mu1[idx]).ln();
            }
        }
    }
    if !min_exp.is_finite() {
        min_exp = 0.0;
    }
    ((2.0 * acc).max(0.0), min_exp, n_pos)
}

/// Amari orthogonal KL decomposition for order 3: KL(A||B) = KL_1 + KL_2 + KL_3 (nats).
pub fn amari_kl_order3(ca: &[f64; 64], cb: &[f64; 64], pseudo: f64) -> (f64, f64, f64, f64) {
    let sa: f64 = ca.iter().sum::<f64>() + 64.0 * pseudo;
    let sb: f64 = cb.iter().sum::<f64>() + 64.0 * pseudo;
    let mut pa = [0.0f64; 64];
    let mut pb = [0.0f64; 64];
    let mut ma = [0.0f64; 4];
    let mut mb = [0.0f64; 4];
    let mut mc = [0.0f64; 4];
    let mut mab = [0.0f64; 16];
    let mut mac = [0.0f64; 16];
    let mut mbc = [0.0f64; 16];

    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                let idx = 16 * a + 4 * b + c;
                pa[idx] = (ca[idx] + pseudo) / sa;
                pb[idx] = (cb[idx] + pseudo) / sb;
                let v = pa[idx];
                ma[a] += v;
                mb[b] += v;
                mc[c] += v;
                mab[4 * a + b] += v;
                mac[4 * a + c] += v;
                mbc[4 * b + c] += v;
            }
        }
    }

    // q1: I-projection of pb onto 1D marginals of pa
    let mut q1 = pb;
    for _ in 0..60 {
        for a in 0..4 {
            let base = 16 * a;
            let mut s = 0.0;
            for t in 0..16 {
                s += q1[base + t];
            }
            if s > 0.0 {
                let f = ma[a] / s;
                for t in 0..16 {
                    q1[base + t] *= f;
                }
            }
        }
        for b in 0..4 {
            let mut s = 0.0;
            for a in 0..4 {
                let base = 16 * a + 4 * b;
                s += q1[base] + q1[base + 1] + q1[base + 2] + q1[base + 3];
            }
            if s > 0.0 {
                let f = mb[b] / s;
                for a in 0..4 {
                    let base = 16 * a + 4 * b;
                    q1[base] *= f;
                    q1[base + 1] *= f;
                    q1[base + 2] *= f;
                    q1[base + 3] *= f;
                }
            }
        }
        for c in 0..4 {
            let mut s = 0.0;
            for ab in 0..16 {
                s += q1[4 * ab + c];
            }
            if s > 0.0 {
                let f = mc[c] / s;
                for ab in 0..16 {
                    q1[4 * ab + c] *= f;
                }
            }
        }
    }

    // q2: I-projection of pb onto 2D marginals of pa
    let mut q2 = pb;
    for _ in 0..80 {
        for ab in 0..16 {
            let base = 4 * ab;
            let s = q2[base] + q2[base + 1] + q2[base + 2] + q2[base + 3];
            if s > 0.0 {
                let f = mab[ab] / s;
                q2[base] *= f;
                q2[base + 1] *= f;
                q2[base + 2] *= f;
                q2[base + 3] *= f;
            }
        }
        for a in 0..4 {
            let abase = 16 * a;
            for c in 0..4 {
                let s = q2[abase + c] + q2[abase + 4 + c] + q2[abase + 8 + c] + q2[abase + 12 + c];
                if s > 0.0 {
                    let f = mac[4 * a + c] / s;
                    q2[abase + c] *= f;
                    q2[abase + 4 + c] *= f;
                    q2[abase + 8 + c] *= f;
                    q2[abase + 12 + c] *= f;
                }
            }
        }
        for bc in 0..16 {
            let s = q2[bc] + q2[16 + bc] + q2[32 + bc] + q2[48 + bc];
            if s > 0.0 {
                let f = mbc[bc] / s;
                q2[bc] *= f;
                q2[16 + bc] *= f;
                q2[32 + bc] *= f;
                q2[48 + bc] *= f;
            }
        }
    }

    let mut kl_tot = 0.0;
    let mut kl_1 = 0.0;
    let mut kl_2 = 0.0;
    let mut kl_3 = 0.0;
    for idx in 0..64 {
        kl_tot += pa[idx] * (pa[idx] / pb[idx]).ln();
        kl_1 += q1[idx] * (q1[idx] / pb[idx]).ln();
        kl_2 += q2[idx] * (q2[idx] / q1[idx]).ln();
        kl_3 += pa[idx] * (pa[idx] / q2[idx]).ln();
    }
    (kl_tot.max(0.0), kl_1.max(0.0), kl_2.max(0.0), kl_3.max(0.0))
}

/// Exact 2x2x4x4x4 no-5-way-interaction IPF for factorial dd at order 3 (27 df).
pub fn ipf_factorial_dd_order3(
    ca1: &[f64; 64],
    cb1: &[f64; 64],
    ca2: &[f64; 64],
    cb2: &[f64; 64],
    n_iter: usize,
    tol: f64,
) -> (f64, f64) {
    let c = [[*ca1, *cb1], [*ca2, *cb2]]; // [cond][grp][16*a+4*b+cc]
    let mut m_cgab = [[[0.0f64; 16]; 2]; 2];
    let mut m_cgac = [[[0.0f64; 16]; 2]; 2];
    let mut m_cgbc = [[[0.0f64; 16]; 2]; 2];
    let mut m_cabc = [[0.0f64; 64]; 2];
    let mut m_gabc = [[0.0f64; 64]; 2];

    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                for b in 0..4 {
                    for cc in 0..4 {
                        let idx = 16 * a + 4 * b + cc;
                        let v = c[ci][gi][idx];
                        m_cgab[ci][gi][4 * a + b] += v;
                        m_cgac[ci][gi][4 * a + cc] += v;
                        m_cgbc[ci][gi][4 * b + cc] += v;
                        m_cabc[ci][idx] += v;
                        m_gabc[gi][idx] += v;
                    }
                }
            }
        }
    }

    let mut mu = [[[0.0f64; 64]; 2]; 2];
    for ci in 0..2 {
        for gi in 0..2 {
            for a in 0..4 {
                for b in 0..4 {
                    for cc in 0..4 {
                        let idx = 16 * a + 4 * b + cc;
                        if m_cgab[ci][gi][4 * a + b] > 0.0
                            && m_cgac[ci][gi][4 * a + cc] > 0.0
                            && m_cgbc[ci][gi][4 * b + cc] > 0.0
                            && m_cabc[ci][idx] > 0.0
                            && m_gabc[gi][idx] > 0.0
                        {
                            mu[ci][gi][idx] = 1.0;
                        }
                    }
                }
            }
        }
    }

    for it in 0..n_iter {
        for ci in 0..2 {
            for gi in 0..2 {
                // (c,g,a,b)
                for ab in 0..16 {
                    let base = 4 * ab;
                    let s = mu[ci][gi][base]
                        + mu[ci][gi][base + 1]
                        + mu[ci][gi][base + 2]
                        + mu[ci][gi][base + 3];
                    if s > 0.0 {
                        let f = m_cgab[ci][gi][ab] / s;
                        mu[ci][gi][base] *= f;
                        mu[ci][gi][base + 1] *= f;
                        mu[ci][gi][base + 2] *= f;
                        mu[ci][gi][base + 3] *= f;
                    }
                }
                // (c,g,a,cc)
                for a in 0..4 {
                    let abase = 16 * a;
                    for cc in 0..4 {
                        let s = mu[ci][gi][abase + cc]
                            + mu[ci][gi][abase + 4 + cc]
                            + mu[ci][gi][abase + 8 + cc]
                            + mu[ci][gi][abase + 12 + cc];
                        if s > 0.0 {
                            let f = m_cgac[ci][gi][4 * a + cc] / s;
                            mu[ci][gi][abase + cc] *= f;
                            mu[ci][gi][abase + 4 + cc] *= f;
                            mu[ci][gi][abase + 8 + cc] *= f;
                            mu[ci][gi][abase + 12 + cc] *= f;
                        }
                    }
                }
                // (c,g,b,cc)
                for bc in 0..16 {
                    let s = mu[ci][gi][bc]
                        + mu[ci][gi][16 + bc]
                        + mu[ci][gi][32 + bc]
                        + mu[ci][gi][48 + bc];
                    if s > 0.0 {
                        let f = m_cgbc[ci][gi][bc] / s;
                        mu[ci][gi][bc] *= f;
                        mu[ci][gi][16 + bc] *= f;
                        mu[ci][gi][32 + bc] *= f;
                        mu[ci][gi][48 + bc] *= f;
                    }
                }
            }
        }
        // (c,a,b,cc)
        for ci in 0..2 {
            for idx in 0..64 {
                let s = mu[ci][0][idx] + mu[ci][1][idx];
                if s > 0.0 {
                    let f = m_cabc[ci][idx] / s;
                    mu[ci][0][idx] *= f;
                    mu[ci][1][idx] *= f;
                }
            }
        }
        // (g,a,b,cc)
        for gi in 0..2 {
            for idx in 0..64 {
                let s = mu[0][gi][idx] + mu[1][gi][idx];
                if s > 0.0 {
                    let f = m_gabc[gi][idx] / s;
                    mu[0][gi][idx] *= f;
                    mu[1][gi][idx] *= f;
                }
            }
        }
        if it >= 8 && it % 8 == 0 {
            let mut err = 0.0f64;
            for ci in 0..2 {
                for gi in 0..2 {
                    for ab in 0..16 {
                        let base = 4 * ab;
                        let s = mu[ci][gi][base]
                            + mu[ci][gi][base + 1]
                            + mu[ci][gi][base + 2]
                            + mu[ci][gi][base + 3];
                        err = err.max((s - m_cgab[ci][gi][ab]).abs());
                    }
                }
            }
            if err < tol {
                break;
            }
        }
    }

    let mut acc = 0.0;
    let mut min_exp = f64::INFINITY;
    for ci in 0..2 {
        for gi in 0..2 {
            for idx in 0..64 {
                let obs = c[ci][gi][idx];
                let exp = mu[ci][gi][idx];
                if exp > 0.0 {
                    min_exp = min_exp.min(exp);
                    if obs > 0.0 {
                        acc += obs * (obs / exp).ln();
                    }
                }
            }
        }
    }
    if !min_exp.is_finite() {
        min_exp = 0.0;
    }
    ((2.0 * acc).max(0.0), min_exp)
}

#[inline]
fn ipf_step_2264(
    mu: &mut [[[f64; 64]; 2]; 2],
    m_cgab: &[[[f64; 16]; 2]; 2],
    m_cgac: &[[[f64; 16]; 2]; 2],
    m_cgbc: &[[[f64; 16]; 2]; 2],
    m_cabc: &[[f64; 64]; 2],
    m_gabc: &[[f64; 64]; 2],
) {
    for ci in 0..2 {
        for gi in 0..2 {
            for ab in 0..16 {
                let base = 4 * ab;
                let s = mu[ci][gi][base]
                    + mu[ci][gi][base + 1]
                    + mu[ci][gi][base + 2]
                    + mu[ci][gi][base + 3];
                if s > 0.0 {
                    let f = m_cgab[ci][gi][ab] / s;
                    mu[ci][gi][base] *= f;
                    mu[ci][gi][base + 1] *= f;
                    mu[ci][gi][base + 2] *= f;
                    mu[ci][gi][base + 3] *= f;
                }
            }
            for a in 0..4 {
                let abase = 16 * a;
                for cc in 0..4 {
                    let s = mu[ci][gi][abase + cc]
                        + mu[ci][gi][abase + 4 + cc]
                        + mu[ci][gi][abase + 8 + cc]
                        + mu[ci][gi][abase + 12 + cc];
                    if s > 0.0 {
                        let f = m_cgac[ci][gi][4 * a + cc] / s;
                        mu[ci][gi][abase + cc] *= f;
                        mu[ci][gi][abase + 4 + cc] *= f;
                        mu[ci][gi][abase + 8 + cc] *= f;
                        mu[ci][gi][abase + 12 + cc] *= f;
                    }
                }
            }
            for bc in 0..16 {
                let s = mu[ci][gi][bc]
                    + mu[ci][gi][16 + bc]
                    + mu[ci][gi][32 + bc]
                    + mu[ci][gi][48 + bc];
                if s > 0.0 {
                    let f = m_cgbc[ci][gi][bc] / s;
                    mu[ci][gi][bc] *= f;
                    mu[ci][gi][16 + bc] *= f;
                    mu[ci][gi][32 + bc] *= f;
                    mu[ci][gi][48 + bc] *= f;
                }
            }
        }
    }
    for ci in 0..2 {
        for idx in 0..64 {
            let s = mu[ci][0][idx] + mu[ci][1][idx];
            if s > 0.0 {
                let f = m_cabc[ci][idx] / s;
                mu[ci][0][idx] *= f;
                mu[ci][1][idx] *= f;
            }
        }
    }
    for gi in 0..2 {
        for idx in 0..64 {
            let s = mu[0][gi][idx] + mu[1][gi][idx];
            if s > 0.0 {
                let f = m_gabc[gi][idx] / s;
                mu[0][gi][idx] *= f;
                mu[1][gi][idx] *= f;
            }
        }
    }
}

/// Exact stratified S x 2 x 2 x 64 nested LRT for order-3 factorial dd (27 df).
/// Eliminates Simpson pooling bias when strata differ in baseline triplet composition & condition mix.
pub fn ipf_stratified_dd_order3(
    strata_tabs: &[([[f64; 64]; 2], [[f64; 64]; 2])],
    n_iter: usize,
    tol: f64,
) -> (f64, f64) {
    let active: Vec<[[[f64; 64]; 2]; 2]> = strata_tabs
        .iter()
        .filter_map(|&(c0, c1)| {
            let n00: f64 = c0[0].iter().sum();
            let n01: f64 = c0[1].iter().sum();
            let n10: f64 = c1[0].iter().sum();
            let n11: f64 = c1[1].iter().sum();
            if n00 > 0.0 && n01 > 0.0 && n10 > 0.0 && n11 > 0.0 {
                Some([c0, c1])
            } else {
                None
            }
        })
        .collect();

    if active.is_empty() {
        return (0.0, 0.0);
    }
    if active.len() == 1 {
        let c = &active[0];
        return ipf_factorial_dd_order3(&c[0][0], &c[0][1], &c[1][0], &c[1][1], n_iter, tol);
    }

    let ns = active.len();
    let mut m_cgab = vec![[[[0.0f64; 16]; 2]; 2]; ns];
    let mut m_cgac = vec![[[[0.0f64; 16]; 2]; 2]; ns];
    let mut m_cgbc = vec![[[[0.0f64; 16]; 2]; 2]; ns];
    let mut m_cabc = vec![[[0.0f64; 64]; 2]; ns];
    let mut m_gabc = vec![[[0.0f64; 64]; 2]; ns];
    let mut m_pool = [[[0.0f64; 64]; 2]; 2];
    let mut mu0 = vec![[[[0.0f64; 64]; 2]; 2]; ns];

    for (s, c) in active.iter().enumerate() {
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    for b in 0..4 {
                        for cc in 0..4 {
                            let idx = 16 * a + 4 * b + cc;
                            let v = c[ci][gi][idx];
                            m_cgab[s][ci][gi][4 * a + b] += v;
                            m_cgac[s][ci][gi][4 * a + cc] += v;
                            m_cgbc[s][ci][gi][4 * b + cc] += v;
                            m_cabc[s][ci][idx] += v;
                            m_gabc[s][gi][idx] += v;
                            m_pool[ci][gi][idx] += v;
                        }
                    }
                }
            }
        }
        for ci in 0..2 {
            for gi in 0..2 {
                for a in 0..4 {
                    for b in 0..4 {
                        for cc in 0..4 {
                            let idx = 16 * a + 4 * b + cc;
                            if m_cgab[s][ci][gi][4 * a + b] > 0.0
                                && m_cgac[s][ci][gi][4 * a + cc] > 0.0
                                && m_cgbc[s][ci][gi][4 * b + cc] > 0.0
                                && m_cabc[s][ci][idx] > 0.0
                                && m_gabc[s][gi][idx] > 0.0
                            {
                                mu0[s][ci][gi][idx] = 1.0;
                            }
                        }
                    }
                }
            }
        }
        for it in 0..n_iter {
            ipf_step_2264(&mut mu0[s], &m_cgab[s], &m_cgac[s], &m_cgbc[s], &m_cabc[s], &m_gabc[s]);
            if it >= 8 && it % 8 == 0 {
                let mut err = 0.0f64;
                for ci in 0..2 {
                    for gi in 0..2 {
                        for ab in 0..16 {
                            let base = 4 * ab;
                            let sm = mu0[s][ci][gi][base]
                                + mu0[s][ci][gi][base + 1]
                                + mu0[s][ci][gi][base + 2]
                                + mu0[s][ci][gi][base + 3];
                            err = err.max((sm - m_cgab[s][ci][gi][ab]).abs());
                        }
                    }
                }
                if err < tol {
                    break;
                }
            }
        }
    }

    let mut mu1 = mu0.clone();
    for it in 0..n_iter {
        for ci in 0..2 {
            for gi in 0..2 {
                for idx in 0..64 {
                    let mut sm = 0.0;
                    for s in 0..ns {
                        sm += mu1[s][ci][gi][idx];
                    }
                    if sm > 0.0 {
                        let f = m_pool[ci][gi][idx] / sm;
                        for s in 0..ns {
                            mu1[s][ci][gi][idx] *= f;
                        }
                    }
                }
            }
        }
        for s in 0..ns {
            ipf_step_2264(&mut mu1[s], &m_cgab[s], &m_cgac[s], &m_cgbc[s], &m_cabc[s], &m_gabc[s]);
        }
        if it >= 8 && it % 8 == 0 {
            let mut err = 0.0f64;
            for ci in 0..2 {
                for gi in 0..2 {
                    for idx in 0..64 {
                        let mut sm = 0.0;
                        for s in 0..ns {
                            sm += mu1[s][ci][gi][idx];
                        }
                        err = err.max((sm - m_pool[ci][gi][idx]).abs());
                    }
                }
            }
            if err < tol {
                break;
            }
        }
    }

    let mut acc = 0.0;
    let mut min_exp = f64::INFINITY;
    for ci in 0..2 {
        for gi in 0..2 {
            for idx in 0..64 {
                let mut pool_m0 = 0.0;
                for s in 0..ns {
                    let m1 = mu1[s][ci][gi][idx];
                    let m0 = mu0[s][ci][gi][idx];
                    pool_m0 += m0;
                    if m1 > 0.0 && m0 > 0.0 {
                        acc += m1 * (m1 / m0).ln();
                    }
                }
                if pool_m0 > 0.0 {
                    min_exp = min_exp.min(pool_m0);
                }
            }
        }
    }
    if !min_exp.is_finite() {
        min_exp = 0.0;
    }
    ((2.0 * acc).max(0.0), min_exp)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_amari_pythagorean_order2_and_order3() {
        let mut ca2 = [0.0; 16];
        let mut cb2 = [0.0; 16];
        for i in 0..16 {
            ca2[i] = 10.0 + ((i * 7 + 3) % 13) as f64 * 4.0;
            cb2[i] = 15.0 + ((i * 5 + 1) % 11) as f64 * 3.0;
        }
        let (kt, k1, k2) = amari_kl_order2(&ca2, &cb2, 0.5);
        assert!((kt - (k1 + k2)).abs() < 1e-12, "o2 pyth err: {}", (kt - (k1 + k2)).abs());

        let mut ca3 = [0.0; 64];
        let mut cb3 = [0.0; 64];
        for i in 0..64 {
            ca3[i] = 5.0 + ((i * 11 + 7) % 19) as f64 * 2.5;
            cb3[i] = 8.0 + ((i * 13 + 3) % 17) as f64 * 2.0;
        }
        let (kt3, k1_3, k2_3, k3_3) = amari_kl_order3(&ca3, &cb3, 0.5);
        let err3 = (kt3 - (k1_3 + k2_3 + k3_3)).abs();
        assert!(err3 < 1e-11, "o3 pyth err: {err3}");
    }

    #[test]
    fn test_ipf_order3_zero_for_pairwise_only() {
        // Construct a 2x4x4x4 table whose log-ratios are purely pairwise (zero 4-way interaction)
        let mut ca = [0.0; 64];
        let mut cb = [0.0; 64];
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let idx = 16 * a + 4 * b + c;
                    let base = 20.0 * (0.2 * (a as f64) - 0.1 * (b as f64) + 0.15 * ((a == b) as u8 as f64)).exp();
                    let delta = (0.3 * ((a == 1) as u8 as f64)
                        - 0.25 * ((b == 2) as u8 as f64)
                        + 0.4 * ((a + b == 3) as u8 as f64)
                        - 0.35 * ((b == c) as u8 as f64))
                        .exp();
                    cb[idx] = base;
                    ca[idx] = base * delta;
                }
            }
        }
        let (g2, _, _) = ipf_twosample_order3(&ca, &cb, 40, 1e-11);
        assert!(g2 < 1e-10, "expected 0 pure order-3 G^2, got {g2}");
    }

    #[test]
    fn test_stratified_dd_eliminates_simpson_pooling_bias() {
        // Two strata with DIFFERENT baseline (a,b) correlations AND wildly different stratum proportions
        // between cond 0 (50/50) and cond 1 (90/10), but IDENTICAL zero dd interaction within each stratum!
        let make_stratum = |n0: f64, n1: f64, base_corr: f64, fg_effect: f64| -> ([[f64; 16]; 2], [[f64; 16]; 2]) {
            let mut a1 = [0.0; 16];
            let mut b1 = [0.0; 16];
            let mut a2 = [0.0; 16];
            let mut b2 = [0.0; 16];
            let mut sum_b = 0.0;
            let mut sum_a = 0.0;
            for a in 0..4 {
                for b in 0..4 {
                    let idx = 4 * a + b;
                    let pb = (base_corr * ((a == b) as u8 as f64) + 0.3 * ((a == 0) as u8 as f64)).exp();
                    let pa = pb * (fg_effect * ((a + b == 3) as u8 as f64)).exp();
                    b1[idx] = pb;
                    a1[idx] = pa;
                    sum_b += pb;
                    sum_a += pa;
                }
            }
            for idx in 0..16 {
                b1[idx] = b1[idx] / sum_b * n0;
                a1[idx] = a1[idx] / sum_a * n0;
                b2[idx] = b1[idx] * (n1 / n0);
                a2[idx] = a1[idx] * (n1 / n0);
            }
            ([a1, b1], [a2, b2])
        };

        // Stratum 0 has strong positive diag + strong fg WC; Stratum 1 has negative diag + zero fg WC!
        // Cond 0 is 50/50 across strata; Cond 1 is 90% Stratum 0 / 10% Stratum 1.
        let s0 = make_stratum(5000.0, 9000.0, 1.2, 0.8);
        let s1 = make_stratum(5000.0, 1000.0, -1.0, 0.0);

        // Pooled dd suffers massive Simpson non-collapsibility bias!
        let mut pa1 = [0.0; 16];
        let mut pb1 = [0.0; 16];
        let mut pa2 = [0.0; 16];
        let mut pb2 = [0.0; 16];
        for i in 0..16 {
            pa1[i] = s0.0[0][i] + s1.0[0][i];
            pb1[i] = s0.0[1][i] + s1.0[1][i];
            pa2[i] = s0.1[0][i] + s1.1[0][i];
            pb2[i] = s0.1[1][i] + s1.1[1][i];
        }
        let g2_pooled = ipf_factorial_dd_order2(&pa1, &pb1, &pa2, &pb2, 60, 1e-10);
        let g2_strat = ipf_stratified_dd_order2(&[s0, s1], 60, 1e-10);
        assert!(g2_pooled > 50.0, "expected huge pooled Simpson artifact, got {g2_pooled}");
        assert!(g2_strat < 1e-9, "expected ZERO stratified dd under H0, got {g2_strat}");
    }

    #[test]
    fn test_stratified_dd_order3_zero_under_simpson_bias() {
        let make_stratum3 = |n0: f64, n1: f64, base_c: f64, fg_c: f64| -> ([[f64; 64]; 2], [[f64; 64]; 2]) {
            let mut a1 = [0.0; 64];
            let mut b1 = [0.0; 64];
            let mut a2 = [0.0; 64];
            let mut b2 = [0.0; 64];
            let mut sb = 0.0;
            let mut sa = 0.0;
            for a in 0..4 {
                for b in 0..4 {
                    for c in 0..4 {
                        let idx = 16 * a + 4 * b + c;
                        let parity = ((a == b && b == c) as u8) as f64;
                        let pb = (base_c * parity + 0.15 * (a as f64)).exp();
                        let pa = pb * (fg_c * (((a + c == 3) && (b == 1)) as u8 as f64)).exp();
                        b1[idx] = pb;
                        a1[idx] = pa;
                        sb += pb;
                        sa += pa;
                    }
                }
            }
            for idx in 0..64 {
                b1[idx] = b1[idx] / sb * n0;
                a1[idx] = a1[idx] / sa * n0;
                b2[idx] = b1[idx] * (n1 / n0);
                a2[idx] = a1[idx] * (n1 / n0);
            }
            ([a1, b1], [a2, b2])
        };
        let s0 = make_stratum3(8000.0, 14000.0, 1.0, 0.9);
        let s1 = make_stratum3(8000.0, 2000.0, -0.9, 0.0);
        let (g2_strat, min_e) = ipf_stratified_dd_order3(&[s0, s1], 60, 1e-10);
        assert!(min_e > 10.0, "expected well-populated min_e, got {min_e}");
        assert!(g2_strat < 1e-8, "expected ZERO stratified o3 dd under H0, got {g2_strat}");
    }
}
