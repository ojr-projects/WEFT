//! Order-wise Empirical Bayes (EB) shrinkage for effect-size ranking.
//!
//! Separates significance (stratified Westfall-Young max-T p_adj) from effect-size
//! ranking (order-wise EB shrunk KL or partial delta-R^2), suppressing noisy low-N shapes.

/// Order-wise EB shrinkage for discrete KL / deviance-derived effects.
///
/// Under H0, `G^2 ~ chi2_df`, so `hat_delta = G^2 / (2 * n_eff)` has mean `b = df / (2 * n_eff)`
/// and null variance `v0 = df / (2 * n_eff^2)`. Across all included shapes of order k,
/// we estimate the prior signal variance `tau2` by positive-part method of moments and shrink
/// each shape's bias-corrected effect toward 0.
pub fn eb_shrink_discrete(
    g2: &[f64],
    raw_effect: &[f64],
    include: &[bool],
    df: f64,
    n_eff: f64,
) -> (Vec<f64>, f64) {
    let m = g2.len();
    if m == 0 || n_eff <= 0.0 {
        return (vec![0.0; m], 0.0);
    }
    let bias = df / (2.0 * n_eff);
    let v0 = df / (2.0 * n_eff * n_eff);

    let mut sum_excess = 0.0;
    let mut cnt = 0usize;
    for i in 0..m {
        if include[i] {
            let d = (g2[i] / (2.0 * n_eff)) - bias;
            sum_excess += d * d - v0;
            cnt += 1;
        }
    }
    let tau2 = if cnt > 0 { (sum_excess / (cnt as f64)).max(0.0) } else { 0.0 };

    let mut out = vec![0.0; m];
    for i in 0..m {
        let est = (raw_effect[i] - bias).max(0.0);
        let var_i = v0 + (2.0 * est) / n_eff;
        let w = if tau2 + var_i > 0.0 { tau2 / (tau2 + var_i) } else { 0.0 };
        out[i] = w * est;
    }
    (out, tau2)
}

/// Order-wise EB shrinkage for continuous partial delta-R^2.
pub fn eb_shrink_continuous(
    dr2: &[f64],
    df_int: &[usize],
    df_res: &[f64],
    include: &[bool],
) -> (Vec<f64>, f64) {
    let m = dr2.len();
    if m == 0 {
        return (vec![0.0; m], 0.0);
    }
    let mut sum_excess = 0.0;
    let mut cnt = 0usize;
    let mut biases = vec![0.0; m];
    let mut v0s = vec![0.0; m];

    for i in 0..m {
        let d = df_int[i] as f64;
        let r = df_res[i].max(1.0);
        let b = d / (d + r);
        let v0 = (2.0 * d) / ((d + r) * (d + r));
        biases[i] = b;
        v0s[i] = v0;
        if include[i] && d > 0.0 {
            let diff = dr2[i] - b;
            sum_excess += diff * diff - v0;
            cnt += 1;
        }
    }
    let tau2 = if cnt > 0 { (sum_excess / (cnt as f64)).max(0.0) } else { 0.0 };

    let mut out = vec![0.0; m];
    for i in 0..m {
        let d = df_int[i] as f64;
        let r = df_res[i].max(1.0);
        if d <= 0.0 {
            continue;
        }
        let est = (dr2[i] - biases[i]).max(0.0);
        let var_i = v0s[i] + (4.0 * est) / (d + r);
        let w = if tau2 + var_i > 0.0 { tau2 / (tau2 + var_i) } else { 0.0 };
        out[i] = w * est;
    }
    (out, tau2)
}
