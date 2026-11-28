//! Exact weighted nested ANOVA for continuous outcomes and model residuals (orders 1, 2, 3),
//! plus Q-orthonormal Walsh-Hadamard / Hoeffding basis construction.
//!
//! Because cell counts `w_S(b) = N_S(b)` depend only on X and NOT on y, we pre-factor
//! the normal matrix `A_S = D^T diag(w_S) D + 1e-12 I` via Cholesky ONCE per shape,
//! reducing each permutation evaluation to a fast triangular solve.

use std::sync::OnceLock;

/// Design matrix D2 (16 x 7) for order-2 additive model: y(a,b) = alpha_a + beta_b (beta_0 = 0).
fn design_d2() -> &'static [[f64; 7]; 16] {
    static D2: OnceLock<[[f64; 7]; 16]> = OnceLock::new();
    D2.get_or_init(|| {
        let mut d = [[0.0f64; 7]; 16];
        for a in 0..4 {
            for b in 0..4 {
                let row = 4 * a + b;
                d[row][a] = 1.0;
                if b > 0 {
                    d[row][3 + b] = 1.0;
                }
            }
        }
        d
    })
}

/// Design matrix D3 (64 x 37) for order-3 pairwise null model:
/// intercept (1) + mains a,b,c in 1..4 (9) + pairs (a,b),(a,c),(b,c) in {1..3}^2 (27) = 37 cols.
fn design_d3() -> &'static [[f64; 37]; 64] {
    static D3: OnceLock<[[f64; 37]; 64]> = OnceLock::new();
    D3.get_or_init(|| {
        let mut d = [[0.0f64; 37]; 64];
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let row = 16 * a + 4 * b + c;
                    d[row][0] = 1.0;
                    if a > 0 {
                        d[row][a] = 1.0; // cols 1..=3
                    }
                    if b > 0 {
                        d[row][3 + b] = 1.0; // cols 4..=6
                    }
                    if c > 0 {
                        d[row][6 + c] = 1.0; // cols 7..=9
                    }
                    if a > 0 && b > 0 {
                        d[row][10 + (a - 1) * 3 + (b - 1)] = 1.0; // cols 10..=18
                    }
                    if a > 0 && c > 0 {
                        d[row][19 + (a - 1) * 3 + (c - 1)] = 1.0; // cols 19..=27
                    }
                    if b > 0 && c > 0 {
                        d[row][28 + (b - 1) * 3 + (c - 1)] = 1.0; // cols 28..=36
                    }
                }
            }
        }
        d
    })
}

/// Cholesky decomposition L (lower triangular) of SPD matrix A (n x n).
/// Also returns the numerical rank of the un-ridged matrix (count of pivots > tol).
fn cholesky_factor<const N: usize>(a: &[[f64; N]; N], ridge: f64) -> ([[f64; N]; N], usize) {
    let mut l = [[0.0f64; N]; N];
    let mut max_diag = 0.0f64;
    for i in 0..N {
        max_diag = max_diag.max(a[i][i]);
    }
    let eff_ridge = (max_diag * ridge).max(ridge);
    let rank_tol = (max_diag * 1e-9).max(1e-9);
    let mut rank = 0usize;

    for i in 0..N {
        for j in 0..=i {
            let mut sum = a[i][j];
            if i == j {
                sum += eff_ridge;
            }
            for k in 0..j {
                sum -= l[i][k] * l[j][k];
            }
            if i == j {
                if sum - eff_ridge > rank_tol {
                    rank += 1;
                }
                l[i][j] = sum.max(1e-18).sqrt();
            } else {
                l[i][j] = sum / l[j][j];
            }
        }
    }
    (l, rank)
}

#[inline]
fn cholesky_solve<const N: usize>(l: &[[f64; N]; N], rhs: &[f64; N]) -> [f64; N] {
    let mut z = [0.0f64; N];
    for i in 0..N {
        let mut s = rhs[i];
        for k in 0..i {
            s -= l[i][k] * z[k];
        }
        z[i] = s / l[i][i];
    }
    let mut x = [0.0f64; N];
    for i in (0..N).rev() {
        let mut s = z[i];
        for k in (i + 1)..N {
            s -= l[k][i] * x[k];
        }
        x[i] = s / l[i][i];
    }
    x
}

// ================================ Order 1 ================================

/// Exact weighted order-1 ANOVA / score test: returns `(f1, r2_1)`.
/// `w` holds per-base total weights, `n_obs` holds actual number of valid observations (for `df_res`).
#[inline]
pub fn anova_order1_weighted(w: &[f64; 4], sy: &[f64; 4], y2_tot: f64, n_obs: f64) -> (f64, f64) {
    let mut w_tot = 0.0;
    let mut y_tot = 0.0;
    let mut ss_cells = 0.0;
    let mut n_nonempty = 0usize;
    for a in 0..4 {
        w_tot += w[a];
        y_tot += sy[a];
        if w[a] > 0.0 {
            n_nonempty += 1;
            ss_cells += (sy[a] * sy[a]) / w[a];
        }
    }
    if n_nonempty <= 1 || n_obs <= n_nonempty as f64 || w_tot <= 0.0 {
        return (0.0, 0.0);
    }
    let tss = (y2_tot - (y_tot * y_tot) / w_tot).max(1e-30);
    let rss1 = (y2_tot - ss_cells).max(1e-30);
    let ss1 = (tss - rss1).max(0.0);
    let df1 = (n_nonempty - 1) as f64;
    let df_res = (n_obs - n_nonempty as f64).max(1.0);
    let f1 = (ss1 / df1) / (rss1 / df_res);
    let r2_1 = ss1 / tss;
    (f1, r2_1)
}

/// Convenience wrapper for unweighted order-1 ANOVA where `n` are counts.
#[allow(dead_code)]
#[inline]
pub fn anova_order1(n: &[f64; 4], sy: &[f64; 4], y2_tot: f64) -> (f64, f64) {
    let n_obs: f64 = n.iter().sum();
    anova_order1_weighted(n, sy, y2_tot, n_obs)
}

// ================================ Order 2 ================================

#[derive(Clone)]
pub struct AnovaModel2 {
    pub w: [f64; 16],
    pub w_tot: f64,
    pub n_obs: f64,
    pub n_nonempty: usize,
    #[allow(dead_code)]
    pub p_add: usize,
    pub df_int: usize,
    pub df_res: f64,
    l: [[f64; 7]; 7],
}

impl AnovaModel2 {
    pub fn new_weighted(w_in: &[f64; 16], n_obs: f64) -> Self {
        let d = design_d2();
        let mut w = [0.0f64; 16];
        let mut w_tot = 0.0;
        let mut n_nonempty = 0usize;
        let mut row_pos = [false; 4];
        let mut col_pos = [false; 4];
        for a in 0..4 {
            for b in 0..4 {
                let idx = 4 * a + b;
                let wi = w_in[idx];
                w[idx] = wi;
                w_tot += wi;
                if wi > 0.0 {
                    n_nonempty += 1;
                    row_pos[a] = true;
                    col_pos[b] = true;
                }
            }
        }
        let n_rows = row_pos.iter().filter(|&&x| x).count();
        let n_cols = col_pos.iter().filter(|&&x| x).count();
        let p_add = (n_rows + n_cols).saturating_sub(1).max(1);

        let mut a_mat = [[0.0f64; 7]; 7];
        for idx in 0..16 {
            let wi = w[idx];
            if wi == 0.0 {
                continue;
            }
            let dr = &d[idx];
            for j in 0..7 {
                if dr[j] != 0.0 {
                    for k in 0..=j {
                        if dr[k] != 0.0 {
                            a_mat[j][k] += wi * dr[j] * dr[k];
                        }
                    }
                }
            }
        }
        for j in 0..7 {
            for k in (j + 1)..7 {
                a_mat[j][k] = a_mat[k][j];
            }
        }
        let (l, _) = cholesky_factor(&a_mat, 1e-12);
        let df_int = n_nonempty.saturating_sub(p_add);
        let df_res = (n_obs - n_nonempty as f64).max(1.0);
        Self { w, w_tot, n_obs, n_nonempty, p_add, df_int, df_res, l }
    }

    #[allow(dead_code)]
    pub fn new(counts: &[u32; 16]) -> Self {
        let mut w = [0.0f64; 16];
        let mut n_obs = 0.0;
        for i in 0..16 {
            w[i] = counts[i] as f64;
            n_obs += w[i];
        }
        Self::new_weighted(&w, n_obs)
    }

    #[inline]
    pub fn eval(&self, sy: &[f64; 16], y2_tot: f64) -> (f64, f64) {
        if self.df_int == 0 || self.n_obs <= self.n_nonempty as f64 || self.w_tot <= 0.0 {
            return (0.0, 0.0);
        }
        let d = design_d2();
        let mut y_tot = 0.0;
        let mut ss_full = 0.0;
        let mut rhs = [0.0f64; 7];
        for idx in 0..16 {
            let yi = sy[idx];
            y_tot += yi;
            let wi = self.w[idx];
            if wi > 0.0 {
                ss_full += (yi * yi) / wi;
            }
            let dr = &d[idx];
            let a = idx >> 2;
            let b = idx & 3;
            rhs[a] += yi;
            if b > 0 {
                rhs[3 + b] += yi;
            }
            let _ = dr;
        }
        let tss = (y2_tot - (y_tot * y_tot) / self.w_tot).max(1e-30);
        let rss_full = (y2_tot - ss_full).max(1e-30);
        let theta = cholesky_solve(&self.l, &rhs);

        let mut dot_py = 0.0;
        let mut w_p2 = 0.0;
        for a in 0..4 {
            let ta = theta[a];
            for b in 0..4 {
                let idx = 4 * a + b;
                let pred = if b == 0 { ta } else { ta + theta[3 + b] };
                dot_py += pred * sy[idx];
                w_p2 += self.w[idx] * pred * pred;
            }
        }
        let rss_add = (y2_tot - 2.0 * dot_py + w_p2).max(rss_full);
        let dss = (rss_add - rss_full).max(0.0);
        let f2 = (dss / self.df_int as f64) / (rss_full / self.df_res);
        let dr2 = dss / tss;
        (f2, dr2)
    }

    /// Evaluate and also return the 16 cell interaction residuals `mean(a,b) - pred_add(a,b)`.
    pub fn eval_with_residuals(&self, sy: &[f64; 16], y2_tot: f64) -> (f64, f64, [f64; 16]) {
        let (f2, dr2) = self.eval(sy, y2_tot);
        let mut rhs = [0.0f64; 7];
        for idx in 0..16 {
            let a = idx >> 2;
            let b = idx & 3;
            rhs[a] += sy[idx];
            if b > 0 {
                rhs[3 + b] += sy[idx];
            }
        }
        let theta = cholesky_solve(&self.l, &rhs);
        let mut resid = [0.0f64; 16];
        for a in 0..4 {
            let ta = theta[a];
            for b in 0..4 {
                let idx = 4 * a + b;
                if self.w[idx] > 0.0 {
                    let pred = if b == 0 { ta } else { ta + theta[3 + b] };
                    resid[idx] = sy[idx] / self.w[idx] - pred;
                }
            }
        }
        (f2, dr2, resid)
    }
}

// ================================ Order 3 ================================

#[derive(Clone)]
pub struct AnovaModel3 {
    pub w: [f64; 64],
    pub w_tot: f64,
    pub n_obs: f64,
    pub n_nonempty: usize,
    #[allow(dead_code)]
    pub p_pair: usize,
    pub df_int: usize,
    pub df_res: f64,
    l: [[f64; 37]; 37],
}

impl AnovaModel3 {
    pub fn new_weighted(w_in: &[f64; 64], n_obs: f64) -> Self {
        let d = design_d3();
        let mut w = [0.0f64; 64];
        let mut w_tot = 0.0;
        let mut n_nonempty = 0usize;
        for idx in 0..64 {
            let wi = w_in[idx];
            w[idx] = wi;
            w_tot += wi;
            if wi > 0.0 {
                n_nonempty += 1;
            }
        }

        let mut a_mat = [[0.0f64; 37]; 37];
        for idx in 0..64 {
            let wi = w[idx];
            if wi == 0.0 {
                continue;
            }
            let dr = &d[idx];
            let mut cols = [0usize; 7];
            let mut nc = 0usize;
            for j in 0..37 {
                if dr[j] != 0.0 {
                    cols[nc] = j;
                    nc += 1;
                }
            }
            for p in 0..nc {
                let j = cols[p];
                for q in 0..=p {
                    let k = cols[q];
                    a_mat[j][k] += wi;
                }
            }
        }
        for j in 0..37 {
            for k in (j + 1)..37 {
                a_mat[j][k] = a_mat[k][j];
            }
        }

        let (l, rank) = cholesky_factor(&a_mat, 1e-12);
        let p_pair = rank.max(1);
        let df_int = n_nonempty.saturating_sub(p_pair);
        let df_res = (n_obs - n_nonempty as f64).max(1.0);
        Self { w, w_tot, n_obs, n_nonempty, p_pair, df_int, df_res, l }
    }

    #[allow(dead_code)]
    pub fn new(counts: &[u32; 64]) -> Self {
        let mut w = [0.0f64; 64];
        let mut n_obs = 0.0;
        for i in 0..64 {
            w[i] = counts[i] as f64;
            n_obs += w[i];
        }
        Self::new_weighted(&w, n_obs)
    }

    #[inline]
    pub fn eval(&self, sy: &[f64; 64], y2_tot: f64) -> (f64, f64) {
        if self.df_int == 0 || self.n_obs <= self.n_nonempty as f64 || self.w_tot <= 0.0 {
            return (0.0, 0.0);
        }
        let mut y_tot = 0.0;
        let mut ss_full = 0.0;
        let mut rhs = [0.0f64; 37];

        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let idx = 16 * a + 4 * b + c;
                    let yi = sy[idx];
                    y_tot += yi;
                    let wi = self.w[idx];
                    if wi > 0.0 {
                        ss_full += (yi * yi) / wi;
                    }
                    rhs[0] += yi;
                    if a > 0 {
                        rhs[a] += yi;
                    }
                    if b > 0 {
                        rhs[3 + b] += yi;
                    }
                    if c > 0 {
                        rhs[6 + c] += yi;
                    }
                    if a > 0 && b > 0 {
                        rhs[10 + (a - 1) * 3 + (b - 1)] += yi;
                    }
                    if a > 0 && c > 0 {
                        rhs[19 + (a - 1) * 3 + (c - 1)] += yi;
                    }
                    if b > 0 && c > 0 {
                        rhs[28 + (b - 1) * 3 + (c - 1)] += yi;
                    }
                }
            }
        }

        let tss = (y2_tot - (y_tot * y_tot) / self.w_tot).max(1e-30);
        let rss_full = (y2_tot - ss_full).max(1e-30);
        let theta = cholesky_solve(&self.l, &rhs);

        let mut dot_py = 0.0;
        let mut w_p2 = 0.0;
        for a in 0..4 {
            let ta = if a > 0 { theta[a] } else { 0.0 };
            for b in 0..4 {
                let tb = if b > 0 { theta[3 + b] } else { 0.0 };
                let tab = if a > 0 && b > 0 {
                    theta[10 + (a - 1) * 3 + (b - 1)]
                } else {
                    0.0
                };
                let base_ab = theta[0] + ta + tb + tab;
                for c in 0..4 {
                    let idx = 16 * a + 4 * b + c;
                    let mut pred = base_ab;
                    if c > 0 {
                        pred += theta[6 + c];
                        if a > 0 {
                            pred += theta[19 + (a - 1) * 3 + (c - 1)];
                        }
                        if b > 0 {
                            pred += theta[28 + (b - 1) * 3 + (c - 1)];
                        }
                    }
                    dot_py += pred * sy[idx];
                    w_p2 += self.w[idx] * pred * pred;
                }
            }
        }

        let rss_add = (y2_tot - 2.0 * dot_py + w_p2).max(rss_full);
        let dss = (rss_add - rss_full).max(0.0);
        let f3 = (dss / self.df_int as f64) / (rss_full / self.df_res);
        let dr2 = dss / tss;
        (f3, dr2)
    }
}

/// Construct a 4x4 Q-orthonormal Walsh-Hadamard / Hoeffding basis `U` in L^2(q)
/// where row 0 is `[1, 1, 1, 1]` and `sum_a q[a] * U[r][a] * U[s][a] = delta_{rs}`.
#[allow(dead_code)]
pub fn q_orthonormal_basis(q: &[f64; 4]) -> [[f64; 4]; 4] {
    let wh: [[f64; 4]; 4] = [
        [1.0, 1.0, 1.0, 1.0],
        [1.0, -1.0, 1.0, -1.0],
        [1.0, 1.0, -1.0, -1.0],
        [1.0, -1.0, -1.0, 1.0],
    ];
    let mut u = [[0.0f64; 4]; 4];
    for r in 0..4 {
        let mut v = wh[r];
        for prev in 0..r {
            let mut dot = 0.0;
            for a in 0..4 {
                dot += q[a] * v[a] * u[prev][a];
            }
            for a in 0..4 {
                v[a] -= dot * u[prev][a];
            }
        }
        let mut norm2 = 0.0;
        for a in 0..4 {
            norm2 += q[a] * v[a] * v[a];
        }
        let inv = if norm2 > 1e-18 { 1.0 / norm2.sqrt() } else { 0.0 };
        for a in 0..4 {
            u[r][a] = v[a] * inv;
        }
    }
    u
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_q_orthonormal_basis() {
        let q = [0.3, 0.2, 0.2, 0.3];
        let u = q_orthonormal_basis(&q);
        for r in 0..4 {
            for s in 0..4 {
                let dot: f64 = (0..4).map(|a| q[a] * u[r][a] * u[s][a]).sum();
                let exp = if r == s { 1.0 } else { 0.0 };
                assert!((dot - exp).abs() < 1e-12, "dot({r},{s})={dot}");
            }
        }
    }

    #[test]
    fn test_anova_order3_zero_for_pairwise_surface() {
        // Pure pairwise y = alpha_a + beta_b + gamma_c + phi_ab + psi_bc on unbalanced counts
        let mut counts = [0u32; 64];
        let mut sy = [0.0f64; 64];
        let mut y2 = 0.0;
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    let idx = 16 * a + 4 * b + c;
                    let n = (15 + ((idx * 7 + 3) % 11)) as u32;
                    let mean = 0.5 * (a as f64)
                        - 0.3 * (b as f64)
                        + 0.2 * (c as f64)
                        + 0.8 * ((a + b == 3) as u8 as f64)
                        - 0.6 * ((b == c) as u8 as f64);
                    counts[idx] = n;
                    sy[idx] = (n as f64) * mean;
                    // Add tiny within-cell variance so rss_full > 0
                    y2 += (n as f64) * (mean * mean + 0.01);
                }
            }
        }
        let model = AnovaModel3::new(&counts);
        assert_eq!(model.p_pair, 37);
        assert_eq!(model.df_int, 27);
        let (f3, dr2) = model.eval(&sy, y2);
        assert!(f3 < 1e-10 && dr2 < 1e-12, "expected 0 pure order-3 F3, got f3={f3}, dr2={dr2}");
    }
}
