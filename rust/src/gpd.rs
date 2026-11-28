//! Knijnenburg et al. (2009) Generalized Pareto Distribution (GPD) tail approximation
//! for Westfall-Young permutation max-T p-values.
//!
//! Uses exact 1D Grimshaw (1993) profile MLE on `tau = xi / sigma` and validates the tail fit
//! with the Anderson-Darling goodness-of-fit test (Choulakian & Stephens 2001).

#[derive(Clone, Debug)]
pub struct GpdDiag {
    pub used_gpd: bool,
    pub n_exc: usize,
    pub threshold: f64,
    pub xi: f64,
    pub sigma: f64,
    pub ad_stat: f64,
    pub ad_crit: f64,
    pub ad_pass: bool,
}

impl Default for GpdDiag {
    fn default() -> Self {
        Self {
            used_gpd: false,
            n_exc: 0,
            threshold: 0.0,
            xi: 0.0,
            sigma: 0.0,
            ad_stat: 0.0,
            ad_crit: 0.0,
            ad_pass: false,
        }
    }
}

pub struct GpdResult {
    pub p_emp: Vec<f64>,
    pub p_adj: Vec<f64>,
    pub diag: GpdDiag,
}

/// Evaluate profile log-likelihood at `tau = xi / sigma` for sorted positive exceedances `y`.
/// Returns `(ll, xi, sigma)` or `None` if infeasible.
#[inline]
fn gpd_profile_ll(y: &[f64], tau: f64, min_xi: f64, max_xi: f64) -> Option<(f64, f64, f64)> {
    let k = y.len() as f64;
    if tau.abs() < 1e-14 {
        let mean: f64 = y.iter().sum::<f64>() / k;
        if mean <= 0.0 {
            return None;
        }
        let ll = -k * mean.ln() - k;
        return Some((ll, 0.0, mean));
    }
    let mut s = 0.0;
    for &yi in y {
        let t = 1.0 + tau * yi;
        if t <= 1e-15 {
            return None;
        }
        s += t.ln();
    }
    let xi = s / k;
    if xi < min_xi || xi > max_xi {
        return None;
    }
    let sigma = xi / tau;
    if !sigma.is_finite() || sigma <= 0.0 {
        return None;
    }
    let ll = -k * sigma.ln() - k * (1.0 + xi);
    if ll.is_finite() {
        Some((ll, xi, sigma))
    } else {
        None
    }
}

/// Golden-section search maximizing `gpd_profile_ll` on `[lo, hi]`.
fn golden_max(
    y: &[f64],
    mut lo: f64,
    mut hi: f64,
    min_xi: f64,
    max_xi: f64,
) -> Option<(f64, f64, f64)> {
    let gr = 0.6180339887498949_f64;
    let mut c = hi - gr * (hi - lo);
    let mut d = lo + gr * (hi - lo);
    let mut fc = gpd_profile_ll(y, c, min_xi, max_xi).map(|v| v.0).unwrap_or(f64::NEG_INFINITY);
    let mut fd = gpd_profile_ll(y, d, min_xi, max_xi).map(|v| v.0).unwrap_or(f64::NEG_INFINITY);

    for _ in 0..64 {
        if fc >= fd {
            hi = d;
            d = c;
            fd = fc;
            c = hi - gr * (hi - lo);
            fc = gpd_profile_ll(y, c, min_xi, max_xi).map(|v| v.0).unwrap_or(f64::NEG_INFINITY);
        } else {
            lo = c;
            c = d;
            fc = fd;
            d = lo + gr * (hi - lo);
            fd = gpd_profile_ll(y, d, min_xi, max_xi).map(|v| v.0).unwrap_or(f64::NEG_INFINITY);
        }
        if (hi - lo).abs() <= 1e-12 * (1.0 + lo.abs() + hi.abs()) {
            break;
        }
    }
    let mid = 0.5 * (lo + hi);
    gpd_profile_ll(y, mid, min_xi, max_xi)
}

/// Fit GPD `(xi, sigma)` to sorted positive exceedances `y` via 1D profile MLE.
pub fn fit_gpd_mle(y: &[f64], min_xi: f64) -> Option<(f64, f64)> {
    let k = y.len();
    if k < 10 {
        return None;
    }
    let y_max = y[k - 1];
    let y_mean = y.iter().sum::<f64>() / (k as f64);
    if y_max <= 0.0 || y_mean <= 0.0 {
        return None;
    }
    let max_xi = 0.8;

    // Build grid of candidate tau values
    let mut grid = Vec::with_capacity(96);
    if min_xi < 0.0 {
        let t_min = -1.0 / y_max;
        for i in 1..=32 {
            // Approach t_min closely but stay strictly inside domain
            let frac = 1.0 - (0.5f64).powf((i as f64) * 0.4);
            let t = t_min * frac;
            if t > t_min && t < 0.0 {
                grid.push(t);
            }
        }
        grid.sort_by(|a, b| a.partial_cmp(b).unwrap());
    }
    grid.push(0.0);
    // Geometric grid for tau > 0
    let scale = 1.0 / y_mean;
    for i in -12..=24 {
        grid.push(scale * (1.6f64).powi(i));
    }

    let mut best = gpd_profile_ll(y, 0.0, min_xi, max_xi)?;
    let mut best_idx = grid.iter().position(|&t| t == 0.0).unwrap_or(0);

    for (idx, &t) in grid.iter().enumerate() {
        if let Some(val) = gpd_profile_ll(y, t, min_xi, max_xi) {
            if val.0 > best.0 {
                best = val;
                best_idx = idx;
            }
        }
    }

    // Refine around the best grid point
    let lo = if best_idx > 0 { grid[best_idx - 1] } else { grid[0] };
    let hi = if best_idx + 1 < grid.len() { grid[best_idx + 1] } else { grid[best_idx] * 2.0 };
    if hi > lo {
        if let Some(ref_val) = golden_max(y, lo, hi, min_xi, max_xi) {
            if ref_val.0 > best.0 {
                best = ref_val;
            }
        }
    }
    Some((best.1, best.2))
}

#[inline]
pub fn gpd_sf(y: f64, xi: f64, sigma: f64) -> f64 {
    if y <= 0.0 {
        return 1.0;
    }
    if xi.abs() < 1e-10 {
        (-y / sigma).exp()
    } else {
        let base = 1.0 + xi * y / sigma;
        if base <= 0.0 {
            0.0
        } else {
            base.powf(-1.0 / xi)
        }
    }
}

/// Anderson-Darling statistic for sorted positive exceedances `y` under fitted GPD `(xi, sigma)`.
pub fn anderson_darling_gpd(y: &[f64], xi: f64, sigma: f64) -> f64 {
    let k = y.len();
    let kf = k as f64;
    let mut u = Vec::with_capacity(k);
    for &yi in y {
        let cdf = (1.0 - gpd_sf(yi, xi, sigma)).clamp(1e-15, 1.0 - 1e-15);
        u.push(cdf);
    }
    let mut s = 0.0;
    for i in 0..k {
        let w = (2 * i + 1) as f64;
        s += w * (u[i].ln() + (1.0 - u[k - 1 - i]).ln());
    }
    -kf - s / kf
}

/// Choulakian & Stephens (2001) Table 2 critical value at alpha = 0.05 for GPD Anderson-Darling test.
fn ad_crit_005(xi: f64) -> f64 {
    if xi.abs() < 1e-8 {
        // Exponential (1 estimated scale parameter) -> 1.321; conservative 2-param GPD at xi=0 -> 0.771.
        // When xi is clamped at boundary 0, 1-param exponential GOF critical value applies.
        1.321
    } else if xi > 0.0 {
        // Interpolated from Choulakian & Stephens (2001) Table 2 (alpha = 0.05):
        // xi = 0.0 -> 0.771, xi = 0.2 -> 0.752, xi = 0.5 -> 0.739
        (0.771 - 0.07 * xi).clamp(0.72, 0.78)
    } else {
        // xi = -0.2 -> 0.803, xi = -0.5 -> 0.869
        (0.771 - 0.19 * xi).clamp(0.77, 0.90)
    }
}

/// Compute exact empirical Westfall-Young `p_emp` and Knijnenburg GPD deep-tail `p_adj`.
pub fn gpd_tail_p(obs: &[f64], perm_max: &[f64], min_xi: f64) -> GpdResult {
    let r = perm_max.len();
    if r == 0 {
        let ones = vec![1.0; obs.len()];
        return GpdResult { p_emp: ones.clone(), p_adj: ones, diag: GpdDiag::default() };
    }
    let mut s = perm_max.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));

    let mut p_emp = Vec::with_capacity(obs.len());
    let mut ge_counts = Vec::with_capacity(obs.len());
    let mut any_deep = false;

    for &x in obs {
        // First index where s[idx] >= x (equivalent to np.searchsorted(s, x, side="left"))
        let pos = s.partition_point(|&v| v < x);
        let ge = r - pos;
        ge_counts.push(ge);
        p_emp.push(((ge + 1) as f64) / ((r + 1) as f64));
        if ge < 10 {
            any_deep = true;
        }
    }

    let mut p_adj = p_emp.clone();
    let mut diag = GpdDiag::default();

    if !any_deep || r < 200 {
        return GpdResult { p_emp, p_adj, diag };
    }

    // Try exceedance counts descending (Knijnenburg et al. 2009) until AD GOF passes
    let max_k = (r / 4).min(250);
    let candidates = [250usize, 200, 150, 100, 75, 50];
    let mut chosen: Option<(usize, f64, f64, f64, f64, f64)> = None;

    for &cand in &candidates {
        let k = cand.min(max_k);
        if k < 40 || k >= r {
            continue;
        }
        let thr = 0.5 * (s[r - k - 1] + s[r - k]);
        let exc: Vec<f64> = s[(r - k)..].iter().map(|&v| v - thr).filter(|&v| v > 0.0).collect();
        if exc.len() < 35 {
            continue;
        }
        if let Some((xi, sigma)) = fit_gpd_mle(&exc, min_xi) {
            let ad = anderson_darling_gpd(&exc, xi, sigma);
            let crit = ad_crit_005(xi);
            if ad <= crit {
                chosen = Some((exc.len(), thr, xi, sigma, ad, crit));
                break;
            }
            // Record the last attempted fit in diag in case none pass
            diag = GpdDiag {
                used_gpd: false,
                n_exc: exc.len(),
                threshold: thr,
                xi,
                sigma,
                ad_stat: ad,
                ad_crit: crit,
                ad_pass: false,
            };
        }
    }

    if let Some((n_exc, thr, xi, sigma, ad, crit)) = chosen {
        diag = GpdDiag {
            used_gpd: true,
            n_exc,
            threshold: thr,
            xi,
            sigma,
            ad_stat: ad,
            ad_crit: crit,
            ad_pass: true,
        };
        let tail_frac = (n_exc as f64) / (r as f64);
        for (i, &x) in obs.iter().enumerate() {
            if ge_counts[i] < 10 {
                let y = (x - thr).max(0.0);
                let sf = gpd_sf(y, xi, sigma);
                let p_g = (tail_frac * sf).clamp(1e-300, 1.0);
                p_adj[i] = p_g;
            }
        }
    }

    GpdResult { p_emp, p_adj, diag }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gpd_exponential_recovery() {
        // Exact quantiles of Exp(scale = 2.0) -> xi = 0, sigma = 2.0
        let n = 200;
        let y: Vec<f64> = (1..=n)
            .map(|i| {
                let p = (i as f64 - 0.5) / (n as f64);
                -2.0 * (1.0 - p).ln()
            })
            .collect();
        let (xi, sigma) = fit_gpd_mle(&y, 0.0).unwrap();
        assert!(xi.abs() < 0.05, "xi={xi}");
        assert!((sigma - 2.0).abs() < 0.15, "sigma={sigma}");
        let ad = anderson_darling_gpd(&y, xi, sigma);
        assert!(ad < 0.5, "ad={ad}");
    }
}
