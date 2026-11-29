//! Deterministic parallel stratified additive Westfall-Young max-T permutation engines
//! for Discrete (2x4^k), Factorial dd (2x2x4^k), and Continuous (weighted ANOVA) modes.

use rayon::prelude::*;

use crate::count::{
    count_order1_bank, count_order1_subset, count_order2_bank, count_order2_subset,
    count_order3_bank, count_order3_subset, sum_y_order1, sum_y_order2, sum_y_order3, SubsetBuf,
};
use crate::eb::{eb_shrink_continuous, eb_shrink_discrete};
use crate::gpd::{gpd_tail_p, GpdDiag};
use crate::hoeffding::{anova_order1_weighted, AnovaModel2, AnovaModel3};
use crate::ipf::{
    amari_kl_order1, amari_kl_order2, amari_kl_order3, g2_order1_twosample, interaction_lor_order2,
    ipf_factorial_dd_order1, ipf_factorial_dd_order2, ipf_factorial_dd_order3,
    ipf_stratified_dd_order1, ipf_stratified_dd_order2, ipf_stratified_dd_order3,
    ipf_twosample_order2, ipf_twosample_order3, stratified_lor_diff_order2, wc_vs_nonwc_lor,
};
use crate::pack::{shapes_order2, shapes_order3, SeqBank, Shape2, Shape3};

// ================================ Deterministic PRNG ================================

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

#[derive(Clone)]
struct Rng {
    s: [u64; 4],
}

impl Rng {
    fn from_seed(seed: u64, stream: u64) -> Self {
        let mut x = splitmix64(seed ^ splitmix64(stream.wrapping_add(1)));
        let mut s = [0u64; 4];
        for slot in &mut s {
            x = splitmix64(x);
            *slot = x;
        }
        Self { s }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        let res = (self.s[0].wrapping_add(self.s[3])).rotate_left(23).wrapping_add(self.s[0]);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        res
    }

    /// Unbiased Lemire integer in `0..bound`.
    #[inline]
    fn gen_range(&mut self, bound: usize) -> usize {
        let b = bound as u64;
        let mut m = (self.next_u64() as u128) * (b as u128);
        let mut l = m as u64;
        if l < b {
            let t = b.wrapping_neg() % b;
            while l < t {
                m = (self.next_u64() as u128) * (b as u128);
                l = m as u64;
            }
        }
        (m >> 64) as usize
    }
}

/// Sample `k` distinct elements from `src` into `out` using partial Fisher-Yates on a scratch buffer.
fn sample_without_replacement(
    src: &[usize],
    k: usize,
    rng: &mut Rng,
    scratch: &mut Vec<usize>,
    out: &mut Vec<usize>,
) {
    let n = src.len();
    if k == 0 || n == 0 {
        return;
    }
    if k >= n {
        out.extend_from_slice(src);
        return;
    }
    scratch.clear();
    scratch.extend_from_slice(src);
    if k <= n / 2 {
        for i in 0..k {
            let j = i + rng.gen_range(n - i);
            scratch.swap(i, j);
        }
        out.extend_from_slice(&scratch[..k]);
    } else {
        let drop = n - k;
        for i in 0..drop {
            let j = i + rng.gen_range(n - i);
            scratch.swap(i, j);
        }
        out.extend_from_slice(&scratch[drop..]);
    }
}

/// Exact median of non-empty slice (matching numpy.median).
pub fn median_f64(vals: &[f64]) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let m = v.len();
    if m % 2 == 1 {
        v[m / 2]
    } else {
        0.5 * (v[m / 2 - 1] + v[m / 2])
    }
}

// Chi-square medians for df = 3, 9, 27
pub const CHI2_MEDIAN_3: f64 = 2.3659738843753377;
pub const CHI2_MEDIAN_9: f64 = 8.342832692140238;
pub const CHI2_MEDIAN_27: f64 = 26.33633900668049;

// ================================ Discrete Mode ================================

pub fn quantile_f64(vals: &[f64], q: f64) -> f64 {
    if vals.is_empty() {
        return 0.0;
    }
    let mut v = vals.to_vec();
    v.sort_by(|a, b| a.total_cmp(b));
    let pos = (q.clamp(0.0, 1.0) * ((v.len() - 1) as f64)).round() as usize;
    v[pos.min(v.len() - 1)]
}

/// Compute per-shape permutation mean, sd, empirical shape p-value, and Westfall-Young min-P adjusted p-value.
fn compute_minp_and_shape_stats(
    obs: &[f64],
    perm_mat: &[Vec<f32>],
    keep: &[bool],
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let m = obs.len();
    let r = perm_mat.len();
    if r == 0 || m == 0 {
        return (vec![0.0; m], vec![0.0; m], vec![1.0; m], vec![1.0; m]);
    }
    let rf = r as f64;
    let mut p_mean = vec![0.0f64; m];
    let mut p_sd = vec![0.0f64; m];
    let mut p_shape = vec![1.0f64; m];
    let mut min_p_perm = vec![1.0f64; r];
    let mut col = Vec::with_capacity(r);
    let mut sorted = Vec::with_capacity(r);

    for j in 0..m {
        if !keep[j] {
            continue;
        }
        col.clear();
        let mut s1 = 0.0f64;
        for row in perm_mat {
            let v = row[j] as f64;
            col.push(v);
            s1 += v;
        }
        let mu = s1 / rf;
        let mut s2 = 0.0f64;
        for &v in &col {
            let d = v - mu;
            s2 += d * d;
        }
        p_mean[j] = mu;
        p_sd[j] = (s2 / (rf - 1.0).max(1.0)).sqrt();

        sorted.clear();
        sorted.extend_from_slice(&col);
        sorted.sort_by(|a, b| a.total_cmp(b));

        let pos_obs = sorted.partition_point(|&v| v < obs[j]);
        let ge_obs = r - pos_obs;
        p_shape[j] = ((ge_obs + 1) as f64) / ((r + 1) as f64);

        for (ri, &val) in col.iter().enumerate() {
            let pos = sorted.partition_point(|&v| v < val);
            let ge = r - pos;
            let pr = ((ge + 1) as f64) / ((r + 1) as f64);
            if pr < min_p_perm[ri] {
                min_p_perm[ri] = pr;
            }
        }
    }

    min_p_perm.sort_by(|a, b| a.total_cmp(b));
    let mut p_adj_minp = vec![1.0f64; m];
    for j in 0..m {
        if !keep[j] {
            continue;
        }
        // Number of permutations with min_p_perm <= p_shape[j]
        let le = min_p_perm.partition_point(|&v| v <= p_shape[j] + 1e-15);
        p_adj_minp[j] = ((le + 1) as f64) / ((r + 1) as f64);
    }
    (p_mean, p_sd, p_shape, p_adj_minp)
}

pub struct DiscreteConfig {
    pub max_order: usize,
    pub n_perm: usize,
    pub seed: u64,
    pub pseudo: f64,
    pub gpd_min_xi: f64,
    pub min_exp: f64,
    pub factorial_pooled: bool,
    pub center_strata: bool,
    pub score_input: bool,
    pub exclude_pos: Vec<bool>, // excluded from ALL orders
    pub matched_pos: Vec<bool>, // excluded from order-1 and pairs where BOTH legs are matched
}

fn build_keep_masks(
    len: usize,
    sh2: &[Shape2],
    sh3: &[Shape3],
    cfg: &DiscreteConfig,
) -> (Vec<bool>, Vec<bool>, Vec<bool>) {
    let keep1: Vec<bool> = (0..len)
        .map(|p| !cfg.exclude_pos[p] && !cfg.matched_pos[p])
        .collect();
    let keep2: Vec<bool> = sh2
        .iter()
        .map(|s| {
            !cfg.exclude_pos[s.i]
                && !cfg.exclude_pos[s.j]
                && !(cfg.matched_pos[s.i] && cfg.matched_pos[s.j])
        })
        .collect();
    let keep3: Vec<bool> = sh3
        .iter()
        .map(|s| {
            !cfg.exclude_pos[s.i]
                && !cfg.exclude_pos[s.j]
                && !cfg.exclude_pos[s.k]
                && !(cfg.matched_pos[s.i] && cfg.matched_pos[s.j] && cfg.matched_pos[s.k])
        })
        .collect();
    (keep1, keep2, keep3)
}

pub struct DiscreteOrder1Row {
    pub pos: usize,
    pub g2: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub p_adj_minp: f64,
    pub perm_mean: f64,
    pub perm_sd: f64,
    pub kl: f64,
    pub eb_kl: f64,
    pub excluded: bool,
    pub ca: [u32; 4],
    pub cb: [u32; 4],
}

pub struct DiscreteOrder2Row {
    pub i: usize,
    pub j: usize,
    pub g2: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub p_adj_minp: f64,
    pub perm_mean: f64,
    pub perm_sd: f64,
    pub kl_tot: f64,
    pub kl_1: f64,
    pub kl_2: f64,
    pub eb_kl2: f64,
    pub wc_lor: f64,
    pub non_wc_lor: f64,
    pub excluded: bool,
    pub lor: [f64; 16],
}

pub struct DiscreteOrder3Row {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub g2: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub kl_tot: f64,
    pub kl_1: f64,
    pub kl_2: f64,
    pub kl_3: f64,
    pub eb_kl3: f64,
    pub min_exp: f64,
    pub n_pos_cells: usize,
    pub excluded: bool,
}

pub struct DiscreteOutput {
    pub n_fg: usize,
    pub n_bg: usize,
    pub n_strata: usize,
    pub n_permutable_strata: usize,
    pub frac_permutable_fg: f64,
    pub perm_max_o1_q80: f64,
    pub perm_max_o1_q95: f64,
    pub perm_max_o2_q80: f64,
    pub perm_max_o2_q95: f64,
    pub order1: Vec<DiscreteOrder1Row>,
    pub order2: Vec<DiscreteOrder2Row>,
    pub order3: Vec<DiscreteOrder3Row>,
    pub lam_1: f64,
    pub lam_2: f64,
    pub lam_3: f64,
    pub max1: Vec<f64>,
    pub max2: Vec<f64>,
    pub max3: Vec<f64>,
    pub gpd1: GpdDiag,
    pub gpd2: GpdDiag,
    pub gpd3: GpdDiag,
    pub tau2_1: f64,
    pub tau2_2: f64,
    pub tau2_3: f64,
}

#[inline]
fn u32_to_f64_4(a: &[u32; 4]) -> [f64; 4] {
    [a[0] as f64, a[1] as f64, a[2] as f64, a[3] as f64]
}

#[inline]
fn u32_to_f64_16(a: &[u32; 16]) -> [f64; 16] {
    let mut out = [0.0f64; 16];
    for i in 0..16 {
        out[i] = a[i] as f64;
    }
    out
}

#[inline]
fn u32_to_f64_64(a: &[u32; 64]) -> [f64; 64] {
    let mut out = [0.0f64; 64];
    for i in 0..64 {
        out[i] = a[i] as f64;
    }
    out
}

#[inline]
fn sub_arr_4(tot: &[u32; 4], part: &[u32; 4]) -> [u32; 4] {
    [tot[0] - part[0], tot[1] - part[1], tot[2] - part[2], tot[3] - part[3]]
}

#[inline]
fn sub_arr_16(tot: &[u32; 16], part: &[u32; 16]) -> [u32; 16] {
    let mut out = [0u32; 16];
    for i in 0..16 {
        out[i] = tot[i] - part[i];
    }
    out
}

#[inline]
fn sub_arr_64(tot: &[u32; 64], part: &[u32; 64]) -> [u32; 64] {
    let mut out = [0u32; 64];
    for i in 0..64 {
        out[i] = tot[i] - part[i];
    }
    out
}

/// Group indices by dense stratum ID `0..n_strata`.
fn build_strata_groups(strata: &[u32], flags: &[bool]) -> Vec<(Vec<usize>, usize)> {
    let max_s = strata.iter().copied().max().unwrap_or(0) as usize;
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); max_s + 1];
    let mut nf_counts: Vec<usize> = vec![0; max_s + 1];
    for (i, (&s, &f)) in strata.iter().zip(flags.iter()).enumerate() {
        let su = s as usize;
        buckets[su].push(i);
        if f {
            nf_counts[su] += 1;
        }
    }
    buckets
        .into_iter()
        .zip(nf_counts)
        .filter(|(v, _)| !v.is_empty())
        .collect()
}

pub fn run_discrete(
    bank: &SeqBank,
    is_fg: &[bool],
    strata: &[u32],
    cfg: &DiscreteConfig,
) -> DiscreteOutput {
    let n = bank.n_seqs();
    let len = bank.len;
    let fg_idx: Vec<usize> = is_fg.iter().enumerate().filter_map(|(i, &f)| f.then_some(i)).collect();
    let n_fg = fg_idx.len();
    let n_bg = n - n_fg;
    let count_bg = n_fg > n_bg; // Additive trick: always count the smaller half!

    let sh2: Vec<Shape2> = if cfg.max_order >= 2 { shapes_order2(len) } else { Vec::new() };
    let sh3: Vec<Shape3> = if cfg.max_order >= 3 { shapes_order3(len) } else { Vec::new() };

    let (keep1, keep2, keep3) = build_keep_masks(len, &sh2, &sh3, cfg);

    // Total counts across entire bank
    let mut c1_tot = vec![[0u32; 4]; len];
    count_order1_bank(bank, &mut c1_tot);

    let mut c2_tot = vec![[0u32; 16]; sh2.len()];
    if cfg.max_order >= 2 {
        count_order2_bank(bank, &sh2, &mut c2_tot);
    }

    let mut c3_tot = vec![[0u32; 64]; sh3.len()];
    if cfg.max_order >= 3 {
        // Parallelize observed order-3 total counting across chunks of shapes
        c3_tot
            .par_chunks_mut(64)
            .zip(sh3.par_chunks(64))
            .for_each(|(out_chunk, sh_chunk)| {
                count_order3_bank(bank, sh_chunk, out_chunk);
            });
    }

    // Observed fg counts
    let mut fg_buf = SubsetBuf::default();
    fg_buf.fill_from_indices(bank, &fg_idx);
    let mut c1_a = vec![[0u32; 4]; len];
    count_order1_subset(&fg_buf, len, &mut c1_a);

    let mut c2_a = vec![[0u32; 16]; sh2.len()];
    if cfg.max_order >= 2 {
        count_order2_subset(&fg_buf, &sh2, &mut c2_a);
    }

    let mut c3_a = vec![[0u32; 64]; sh3.len()];
    if cfg.max_order >= 3 {
        c3_a.par_chunks_mut(64)
            .zip(sh3.par_chunks(64))
            .for_each(|(out_chunk, sh_chunk)| {
                count_order3_subset(&fg_buf, sh_chunk, out_chunk);
            });
    }

    // Observed statistics
    let mut g2_1 = vec![0.0f64; len];
    let mut kl_1_vec = vec![0.0f64; len];
    let mut c1_b = vec![[0u32; 4]; len];
    for p in 0..len {
        c1_b[p] = sub_arr_4(&c1_tot[p], &c1_a[p]);
        let fa = u32_to_f64_4(&c1_a[p]);
        let fb = u32_to_f64_4(&c1_b[p]);
        g2_1[p] = g2_order1_twosample(&fa, &fb);
        kl_1_vec[p] = amari_kl_order1(&fa, &fb, cfg.pseudo);
    }

    let obs2: Vec<(f64, f64, f64, f64, [f64; 16])> = (0..sh2.len())
        .into_par_iter()
        .map(|idx| {
            let cb = sub_arr_16(&c2_tot[idx], &c2_a[idx]);
            let fa = u32_to_f64_16(&c2_a[idx]);
            let fb = u32_to_f64_16(&cb);
            let g2 = ipf_twosample_order2(&fa, &fb, 40, 1e-10);
            let (kt, k1, k2) = amari_kl_order2(&fa, &fb, cfg.pseudo);
            let lor = interaction_lor_order2(&fa, &fb, cfg.pseudo);
            (g2, kt, k1, k2, lor)
        })
        .collect();
    let g2_2: Vec<f64> = obs2.iter().map(|v| v.0).collect();
    let kl2_vec: Vec<f64> = obs2.iter().map(|v| v.3).collect();

    let obs3: Vec<(f64, f64, usize, f64, f64, f64, f64)> = (0..sh3.len())
        .into_par_iter()
        .map(|idx| {
            let cb = sub_arr_64(&c3_tot[idx], &c3_a[idx]);
            let fa = u32_to_f64_64(&c3_a[idx]);
            let fb = u32_to_f64_64(&cb);
            let (g2, min_exp, n_pos) = ipf_twosample_order3(&fa, &fb, 40, 1e-9);
            let (kt, k1, k2, k3) = amari_kl_order3(&fa, &fb, cfg.pseudo);
            (g2, min_exp, n_pos, kt, k1, k2, k3)
        })
        .collect();
    let g2_3: Vec<f64> = obs3.iter().map(|v| v.0).collect();
    let kl3_vec: Vec<f64> = obs3.iter().map(|v| v.6).collect();
    let keep3_testable: Vec<bool> = (0..sh3.len())
        .map(|idx| keep3[idx] && obs3[idx].1 >= cfg.min_exp)
        .collect();

    // Build stratified groups (if counting bg, sample bg instead of fg)
    let orig_groups = build_strata_groups(strata, is_fg);
    let n_strata = orig_groups.len();
    let mut n_permutable_strata = 0usize;
    let mut perm_fg = 0usize;
    for (g_idx, nf) in &orig_groups {
        if *nf > 0 && *nf < g_idx.len() {
            n_permutable_strata += 1;
            perm_fg += *nf;
        }
    }
    let frac_permutable_fg = if n_fg > 0 { (perm_fg as f64) / (n_fg as f64) } else { 0.0 };
    if cfg.n_perm > 0 && frac_permutable_fg < 0.5 {
        eprintln!(
            "[weft WARNING] Only {:.1}% of foreground sequences ({}/{}) are in permutable strata ({}/{} strata have both fg & bg)! Check stratum alignment.",
            100.0 * frac_permutable_fg, perm_fg, n_fg, n_permutable_strata, n_strata
        );
    }

    let target_flags: Vec<bool> = if count_bg {
        is_fg.iter().map(|&f| !f).collect()
    } else {
        is_fg.to_vec()
    };
    let groups = build_strata_groups(strata, &target_flags);

    // Parallel permutations across R (also tracks per-shape order1 & order2 for min-P diagnostics)
    let perm_res: Vec<(f64, f64, f64, Vec<f32>, Vec<f32>)> = (0..cfg.n_perm)
        .into_par_iter()
        .map_init(
            || {
                (
                    Vec::<usize>::with_capacity(n_fg.min(n_bg)),
                    Vec::<usize>::new(),
                    SubsetBuf::default(),
                    vec![[0u32; 4]; len],
                    vec![[0u32; 16]; sh2.len()],
                    vec![[0u32; 64]; sh3.len()],
                )
            },
            |(sel, scratch, sub_buf, p1, p2, p3), r| {
                let mut rng = Rng::from_seed(cfg.seed, r as u64);
                sel.clear();
                for (g_idx, nf) in &groups {
                    sample_without_replacement(g_idx, *nf, &mut rng, scratch, sel);
                }
                sub_buf.fill_from_indices(bank, sel);

                let mut row1 = vec![0.0f32; len];
                let mut row2 = vec![0.0f32; sh2.len()];

                // Order 1
                count_order1_subset(sub_buf, len, p1);
                let mut m1 = 0.0f64;
                for pos in 0..len {
                    if !keep1[pos] {
                        continue;
                    }
                    let other = sub_arr_4(&c1_tot[pos], &p1[pos]);
                    let fa = u32_to_f64_4(&p1[pos]);
                    let fb = u32_to_f64_4(&other);
                    let v = g2_order1_twosample(&fa, &fb);
                    row1[pos] = v as f32;
                    if v > m1 {
                        m1 = v;
                    }
                }

                // Order 2
                let mut m2 = 0.0f64;
                if cfg.max_order >= 2 {
                    count_order2_subset(sub_buf, &sh2, p2);
                    for idx in 0..sh2.len() {
                        if !keep2[idx] {
                            continue;
                        }
                        let other = sub_arr_16(&c2_tot[idx], &p2[idx]);
                        let fa = u32_to_f64_16(&p2[idx]);
                        let fb = u32_to_f64_16(&other);
                        let v = ipf_twosample_order2(&fa, &fb, 20, 1e-7);
                        row2[idx] = v as f32;
                        if v > m2 {
                            m2 = v;
                        }
                    }
                }

                // Order 3
                let mut m3 = 0.0f64;
                if cfg.max_order >= 3 {
                    count_order3_subset(sub_buf, &sh3, p3);
                    for idx in 0..sh3.len() {
                        if !keep3_testable[idx] {
                            continue;
                        }
                        let other = sub_arr_64(&c3_tot[idx], &p3[idx]);
                        let fa = u32_to_f64_64(&p3[idx]);
                        let fb = u32_to_f64_64(&other);
                        let (v, min_e, _) = ipf_twosample_order3(&fa, &fb, 20, 1e-6);
                        if min_e >= cfg.min_exp && v > m3 {
                            m3 = v;
                        }
                    }
                }

                (m1, m2, m3, row1, row2)
            },
        )
        .collect();

    let max1: Vec<f64> = perm_res.iter().map(|v| v.0).collect();
    let max2: Vec<f64> = perm_res.iter().map(|v| v.1).collect();
    let max3: Vec<f64> = perm_res.iter().map(|v| v.2).collect();
    let mat1: Vec<Vec<f32>> = perm_res.iter().map(|v| v.3.clone()).collect();
    let mat2: Vec<Vec<f32>> = perm_res.iter().map(|v| v.4.clone()).collect();
    let (pm1, psd1, _, minp1) = compute_minp_and_shape_stats(&g2_1, &mat1, &keep1);
    let (pm2, psd2, _, minp2) = compute_minp_and_shape_stats(&g2_2, &mat2, &keep2);

    let res1 = gpd_tail_p(&g2_1, &max1, cfg.gpd_min_xi);
    let res2 = if cfg.max_order >= 2 {
        gpd_tail_p(&g2_2, &max2, cfg.gpd_min_xi)
    } else {
        gpd_tail_p(&[], &[], cfg.gpd_min_xi)
    };
    let res3 = if cfg.max_order >= 3 {
        gpd_tail_p(&g2_3, &max3, cfg.gpd_min_xi)
    } else {
        gpd_tail_p(&[], &[], cfg.gpd_min_xi)
    };

    let n_eff = if n_fg + n_bg > 0 {
        ((n_fg as f64) * (n_bg as f64)) / ((n_fg + n_bg) as f64)
    } else {
        0.0
    };
    let (eb1, tau2_1) = eb_shrink_discrete(&g2_1, &kl_1_vec, &keep1, 3.0, n_eff);
    let (eb2, tau2_2) = eb_shrink_discrete(&g2_2, &kl2_vec, &keep2, 9.0, n_eff);
    let (eb3, tau2_3) = eb_shrink_discrete(&g2_3, &kl3_vec, &keep3_testable, 27.0, n_eff);

    let g2_1_kept: Vec<f64> = g2_1.iter().zip(&keep1).filter_map(|(&v, &k)| k.then_some(v)).collect();
    let g2_2_kept: Vec<f64> = g2_2.iter().zip(&keep2).filter_map(|(&v, &k)| k.then_some(v)).collect();
    let g2_3_kept: Vec<f64> = g2_3
        .iter()
        .zip(&keep3_testable)
        .filter_map(|(&v, &k)| k.then_some(v))
        .collect();
    let lam_1 = median_f64(&g2_1_kept) / CHI2_MEDIAN_3;
    let lam_2 = if !g2_2_kept.is_empty() { median_f64(&g2_2_kept) / CHI2_MEDIAN_9 } else { 0.0 };
    let lam_3 = if !g2_3_kept.is_empty() { median_f64(&g2_3_kept) / CHI2_MEDIAN_27 } else { 0.0 };

    let order1 = (0..len)
        .map(|pos| DiscreteOrder1Row {
            pos,
            g2: g2_1[pos],
            p_emp: res1.p_emp[pos],
            p_adj: res1.p_adj[pos],
            p_adj_minp: minp1[pos],
            perm_mean: pm1[pos],
            perm_sd: psd1[pos],
            kl: kl_1_vec[pos],
            eb_kl: eb1[pos],
            excluded: !keep1[pos],
            ca: c1_a[pos],
            cb: c1_b[pos],
        })
        .collect();

    let order2 = sh2
        .iter()
        .enumerate()
        .map(|(idx, sh)| {
            let (g2, kt, k1, k2, lor) = obs2[idx];
            let (wc, non_wc) = wc_vs_nonwc_lor(&lor);
            DiscreteOrder2Row {
                i: sh.i,
                j: sh.j,
                g2,
                p_emp: res2.p_emp[idx],
                p_adj: res2.p_adj[idx],
                p_adj_minp: minp2[idx],
                perm_mean: pm2[idx],
                perm_sd: psd2[idx],
                kl_tot: kt,
                kl_1: k1,
                kl_2: k2,
                eb_kl2: eb2[idx],
                wc_lor: wc,
                non_wc_lor: non_wc,
                excluded: !keep2[idx],
                lor,
            }
        })
        .collect();

    let order3 = sh3
        .iter()
        .enumerate()
        .map(|(idx, sh)| {
            let (g2, min_exp, n_pos, kt, k1, k2, k3) = obs3[idx];
            DiscreteOrder3Row {
                i: sh.i,
                j: sh.j,
                k: sh.k,
                g2,
                p_emp: res3.p_emp[idx],
                p_adj: res3.p_adj[idx],
                kl_tot: kt,
                kl_1: k1,
                kl_2: k2,
                kl_3: k3,
                eb_kl3: eb3[idx],
                min_exp,
                n_pos_cells: n_pos,
                excluded: !keep3_testable[idx],
            }
        })
        .collect();

    let perm_max_o1_q80 = quantile_f64(&max1, 0.80);
    let perm_max_o1_q95 = quantile_f64(&max1, 0.95);
    let perm_max_o2_q80 = quantile_f64(&max2, 0.80);
    let perm_max_o2_q95 = quantile_f64(&max2, 0.95);

    DiscreteOutput {
        n_fg,
        n_bg,
        n_strata,
        n_permutable_strata,
        frac_permutable_fg,
        perm_max_o1_q80,
        perm_max_o1_q95,
        perm_max_o2_q80,
        perm_max_o2_q95,
        order1,
        order2,
        order3,
        lam_1,
        lam_2,
        lam_3,
        max1,
        max2,
        max3,
        gpd1: res1.diag,
        gpd2: res2.diag,
        gpd3: res3.diag,
        tau2_1,
        tau2_2,
        tau2_3,
    }
}

// ================================ Factorial dd Mode ================================

pub struct FactorialOrder1Row {
    pub pos: usize,
    pub g2_dd: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub p_adj_minp: f64,
    pub perm_mean: f64,
    pub perm_sd: f64,
    pub eb_eff: f64,
    pub excluded: bool,
}

pub struct FactorialOrder2Row {
    pub i: usize,
    pub j: usize,
    pub g2_dd: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub p_adj_minp: f64,
    pub perm_mean: f64,
    pub perm_sd: f64,
    pub eb_eff: f64,
    pub wc_lor_diff: f64,
    pub excluded: bool,
    pub lor_diff: [f64; 16],
}

pub struct FactorialOrder3Row {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub g2_dd: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub eb_eff: f64,
    pub min_exp: f64,
    pub excluded: bool,
}

pub struct FactorialOutput {
    pub n_a1: usize,
    pub n_b1: usize,
    pub n_a2: usize,
    pub n_b2: usize,
    pub n_strata: usize,
    pub stratified_stat: bool,
    pub perm_max_o1_q80: f64,
    pub perm_max_o1_q95: f64,
    pub perm_max_o2_q80: f64,
    pub perm_max_o2_q95: f64,
    pub order1: Vec<FactorialOrder1Row>,
    pub order2: Vec<FactorialOrder2Row>,
    pub order3: Vec<FactorialOrder3Row>,
    pub lam_1: f64,
    pub lam_2: f64,
    pub lam_3: f64,
    pub max1: Vec<f64>,
    pub max2: Vec<f64>,
    pub max3: Vec<f64>,
    pub gpd1: GpdDiag,
    pub gpd2: GpdDiag,
    pub gpd3: GpdDiag,
}

pub fn run_factorial(
    bank: &SeqBank,
    cond: &[bool],
    is_fg: &[bool],
    strata: &[u32],
    cfg: &DiscreteConfig,
) -> FactorialOutput {
    let n = bank.n_seqs();
    let len = bank.len;
    let sh2 = if cfg.max_order >= 2 { shapes_order2(len) } else { Vec::new() };
    let sh3 = if cfg.max_order >= 3 { shapes_order3(len) } else { Vec::new() };

    let (keep1, keep2, keep3) = build_keep_masks(len, &sh2, &sh3, cfg);

    // Organize indices by dense stratum ID (0..ns)
    let max_s = strata.iter().copied().max().unwrap_or(0) as usize;
    let ns_raw = max_s + 1;
    let mut s_fg_buckets: Vec<Vec<usize>> = vec![Vec::new(); ns_raw];
    let mut s_fg_n2: Vec<usize> = vec![0; ns_raw];
    let mut s_bg_buckets: Vec<Vec<usize>> = vec![Vec::new(); ns_raw];
    let mut s_bg_n2: Vec<usize> = vec![0; ns_raw];

    let mut idx_a1 = Vec::new();
    let mut idx_b1 = Vec::new();
    let mut idx_a2 = Vec::new();
    let mut idx_b2 = Vec::new();
    let mut s_idx_a1: Vec<Vec<usize>> = vec![Vec::new(); ns_raw];
    let mut s_idx_b1: Vec<Vec<usize>> = vec![Vec::new(); ns_raw];
    let mut s_idx_a2: Vec<Vec<usize>> = vec![Vec::new(); ns_raw];
    let mut s_idx_b2: Vec<Vec<usize>> = vec![Vec::new(); ns_raw];

    for i in 0..n {
        let su = strata[i] as usize;
        if is_fg[i] {
            s_fg_buckets[su].push(i);
            if cond[i] {
                s_fg_n2[su] += 1;
                idx_a2.push(i);
                s_idx_a2[su].push(i);
            } else {
                idx_a1.push(i);
                s_idx_a1[su].push(i);
            }
        } else {
            s_bg_buckets[su].push(i);
            if cond[i] {
                s_bg_n2[su] += 1;
                idx_b2.push(i);
                s_idx_b2[su].push(i);
            } else {
                idx_b1.push(i);
                s_idx_b1[su].push(i);
            }
        }
    }
    let (n_a1, n_b1, n_a2, n_b2) = (idx_a1.len(), idx_b1.len(), idx_a2.len(), idx_b2.len());

    // Compact to non-empty strata
    let active_s_ids: Vec<usize> = (0..ns_raw)
        .filter(|&s| !s_fg_buckets[s].is_empty() || !s_bg_buckets[s].is_empty())
        .collect();
    let n_strata = active_s_ids.len();
    let use_stratified = !cfg.factorial_pooled && n_strata > 1 && n_strata <= 256;

    let count_subset_12 = |idxs: &[usize]| -> (Vec<[u32; 4]>, Vec<[u32; 16]>) {
        let mut buf = SubsetBuf::default();
        buf.fill_from_indices(bank, idxs);
        let mut c1 = vec![[0u32; 4]; len];
        count_order1_subset(&buf, len, &mut c1);
        let mut c2 = vec![[0u32; 16]; sh2.len()];
        if cfg.max_order >= 2 {
            count_order2_subset(&buf, &sh2, &mut c2);
        }
        (c1, c2)
    };

    let count_subset_3 = |idxs: &[usize]| -> Vec<[u32; 64]> {
        let mut c3 = vec![[0u32; 64]; sh3.len()];
        if cfg.max_order >= 3 {
            let mut buf = SubsetBuf::default();
            buf.fill_from_indices(bank, idxs);
            c3.par_chunks_mut(64)
                .zip(sh3.par_chunks(64))
                .for_each(|(oc, sc)| count_order3_subset(&buf, sc, oc));
        }
        c3
    };

    // Pooled counts (always needed for order-3 and pooled mode)
    let (c1_a1, c2_a1) = count_subset_12(&idx_a1);
    let (c1_b1, c2_b1) = count_subset_12(&idx_b1);
    let (c1_a2, c2_a2) = count_subset_12(&idx_a2);
    let (c1_b2, c2_b2) = count_subset_12(&idx_b2);
    let c3_a1 = count_subset_3(&idx_a1);
    let c3_b1 = count_subset_3(&idx_b1);
    let c3_a2 = count_subset_3(&idx_a2);
    let c3_b2 = count_subset_3(&idx_b2);

    // Per-stratum counts when using exact stratified Sx2x2x4^k IPF (eliminates Simpson pooling bias!)
    let mut sc1_fg_tot: Vec<Vec<[u32; 4]>> = Vec::new();
    let mut sc1_bg_tot: Vec<Vec<[u32; 4]>> = Vec::new();
    let mut sc2_fg_tot: Vec<Vec<[u32; 16]>> = Vec::new();
    let mut sc2_bg_tot: Vec<Vec<[u32; 16]>> = Vec::new();
    let mut sc3_fg_tot: Vec<Vec<[u32; 64]>> = Vec::new();
    let mut sc3_bg_tot: Vec<Vec<[u32; 64]>> = Vec::new();
    let mut sc3_a1: Vec<Vec<[u32; 64]>> = Vec::new();
    let mut sc3_b1: Vec<Vec<[u32; 64]>> = Vec::new();
    let mut sc3_a2: Vec<Vec<[u32; 64]>> = Vec::new();
    let mut sc3_b2: Vec<Vec<[u32; 64]>> = Vec::new();

    let (g2_1, obs2): (Vec<f64>, Vec<(f64, [f64; 16])>) = if use_stratified {
        let mut sc1_a1 = Vec::with_capacity(n_strata);
        let mut sc1_b1 = Vec::with_capacity(n_strata);
        let mut sc1_a2 = Vec::with_capacity(n_strata);
        let mut sc1_b2 = Vec::with_capacity(n_strata);
        let mut sc2_a1 = Vec::with_capacity(n_strata);
        let mut sc2_b1 = Vec::with_capacity(n_strata);
        let mut sc2_a2 = Vec::with_capacity(n_strata);
        let mut sc2_b2 = Vec::with_capacity(n_strata);
        for &su in &active_s_ids {
            let (a1_1, a1_2) = count_subset_12(&s_idx_a1[su]);
            let (b1_1, b1_2) = count_subset_12(&s_idx_b1[su]);
            let (a2_1, a2_2) = count_subset_12(&s_idx_a2[su]);
            let (b2_1, b2_2) = count_subset_12(&s_idx_b2[su]);
            let fg1: Vec<[u32; 4]> = (0..len)
                .map(|p| [a1_1[p][0] + a2_1[p][0], a1_1[p][1] + a2_1[p][1], a1_1[p][2] + a2_1[p][2], a1_1[p][3] + a2_1[p][3]])
                .collect();
            let bg1: Vec<[u32; 4]> = (0..len)
                .map(|p| [b1_1[p][0] + b2_1[p][0], b1_1[p][1] + b2_1[p][1], b1_1[p][2] + b2_1[p][2], b1_1[p][3] + b2_1[p][3]])
                .collect();
            let fg2: Vec<[u32; 16]> = (0..sh2.len())
                .map(|i| {
                    let mut o = [0u32; 16];
                    for k in 0..16 {
                        o[k] = a1_2[i][k] + a2_2[i][k];
                    }
                    o
                })
                .collect();
            let bg2: Vec<[u32; 16]> = (0..sh2.len())
                .map(|i| {
                    let mut o = [0u32; 16];
                    for k in 0..16 {
                        o[k] = b1_2[i][k] + b2_2[i][k];
                    }
                    o
                })
                .collect();
            sc1_a1.push(a1_1);
            sc1_b1.push(b1_1);
            sc1_a2.push(a2_1);
            sc1_b2.push(b2_1);
            sc2_a1.push(a1_2);
            sc2_b1.push(b1_2);
            sc2_a2.push(a2_2);
            sc2_b2.push(b2_2);
            sc1_fg_tot.push(fg1);
            sc1_bg_tot.push(bg1);
            sc2_fg_tot.push(fg2);
            sc2_bg_tot.push(bg2);
            if cfg.max_order >= 3 {
                let a1_3 = count_subset_3(&s_idx_a1[su]);
                let b1_3 = count_subset_3(&s_idx_b1[su]);
                let a2_3 = count_subset_3(&s_idx_a2[su]);
                let b2_3 = count_subset_3(&s_idx_b2[su]);
                let fg3: Vec<[u32; 64]> = (0..sh3.len())
                    .map(|i| {
                        let mut o = [0u32; 64];
                        for k in 0..64 {
                            o[k] = a1_3[i][k] + a2_3[i][k];
                        }
                        o
                    })
                    .collect();
                let bg3: Vec<[u32; 64]> = (0..sh3.len())
                    .map(|i| {
                        let mut o = [0u32; 64];
                        for k in 0..64 {
                            o[k] = b1_3[i][k] + b2_3[i][k];
                        }
                        o
                    })
                    .collect();
                sc3_a1.push(a1_3);
                sc3_b1.push(b1_3);
                sc3_a2.push(a2_3);
                sc3_b2.push(b2_3);
                sc3_fg_tot.push(fg3);
                sc3_bg_tot.push(bg3);
            }
        }

        let g1: Vec<f64> = (0..len)
            .map(|p| {
                let tabs: Vec<([[f64; 4]; 2], [[f64; 4]; 2])> = (0..n_strata)
                    .map(|s| {
                        (
                            [u32_to_f64_4(&sc1_a1[s][p]), u32_to_f64_4(&sc1_b1[s][p])],
                            [u32_to_f64_4(&sc1_a2[s][p]), u32_to_f64_4(&sc1_b2[s][p])],
                        )
                    })
                    .collect();
                ipf_stratified_dd_order1(&tabs, 50, 1e-9)
            })
            .collect();

        let o2: Vec<(f64, [f64; 16])> = (0..sh2.len())
            .into_par_iter()
            .map(|idx| {
                let tabs: Vec<([[f64; 16]; 2], [[f64; 16]; 2])> = (0..n_strata)
                    .map(|s| {
                        (
                            [u32_to_f64_16(&sc2_a1[s][idx]), u32_to_f64_16(&sc2_b1[s][idx])],
                            [u32_to_f64_16(&sc2_a2[s][idx]), u32_to_f64_16(&sc2_b2[s][idx])],
                        )
                    })
                    .collect();
                let g2 = ipf_stratified_dd_order2(&tabs, 50, 1e-9);
                let ld = stratified_lor_diff_order2(&tabs, cfg.pseudo);
                (g2, ld)
            })
            .collect();
        (g1, o2)
    } else {
        let g1: Vec<f64> = (0..len)
            .map(|p| {
                ipf_factorial_dd_order1(
                    &u32_to_f64_4(&c1_a1[p]),
                    &u32_to_f64_4(&c1_b1[p]),
                    &u32_to_f64_4(&c1_a2[p]),
                    &u32_to_f64_4(&c1_b2[p]),
                    40,
                    1e-9,
                )
            })
            .collect();
        let o2: Vec<(f64, [f64; 16])> = (0..sh2.len())
            .into_par_iter()
            .map(|idx| {
                let a1 = u32_to_f64_16(&c2_a1[idx]);
                let b1 = u32_to_f64_16(&c2_b1[idx]);
                let a2 = u32_to_f64_16(&c2_a2[idx]);
                let b2 = u32_to_f64_16(&c2_b2[idx]);
                let g2 = ipf_factorial_dd_order2(&a1, &b1, &a2, &b2, 50, 1e-9);
                let l1 = interaction_lor_order2(&a1, &b1, cfg.pseudo);
                let l2 = interaction_lor_order2(&a2, &b2, cfg.pseudo);
                let mut ld = [0.0f64; 16];
                for k in 0..16 {
                    ld[k] = l2[k] - l1[k];
                }
                (g2, ld)
            })
            .collect();
        (g1, o2)
    };
    let g2_2: Vec<f64> = obs2.iter().map(|v| v.0).collect();

    // Precompute pooled fg_tot / bg_tot
    let c1_fg_tot: Vec<[u32; 4]> = (0..len)
        .map(|p| [c1_a1[p][0] + c1_a2[p][0], c1_a1[p][1] + c1_a2[p][1], c1_a1[p][2] + c1_a2[p][2], c1_a1[p][3] + c1_a2[p][3]])
        .collect();
    let c1_bg_tot: Vec<[u32; 4]> = (0..len)
        .map(|p| [c1_b1[p][0] + c1_b2[p][0], c1_b1[p][1] + c1_b2[p][1], c1_b1[p][2] + c1_b2[p][2], c1_b1[p][3] + c1_b2[p][3]])
        .collect();
    let c2_fg_tot: Vec<[u32; 16]> = (0..sh2.len())
        .map(|idx| {
            let mut out = [0u32; 16];
            for k in 0..16 {
                out[k] = c2_a1[idx][k] + c2_a2[idx][k];
            }
            out
        })
        .collect();
    let c2_bg_tot: Vec<[u32; 16]> = (0..sh2.len())
        .map(|idx| {
            let mut out = [0u32; 16];
            for k in 0..16 {
                out[k] = c2_b1[idx][k] + c2_b2[idx][k];
            }
            out
        })
        .collect();
    let c3_fg_tot: Vec<[u32; 64]> = (0..sh3.len())
        .map(|idx| {
            let mut out = [0u32; 64];
            for k in 0..64 {
                out[k] = c3_a1[idx][k] + c3_a2[idx][k];
            }
            out
        })
        .collect();
    let c3_bg_tot: Vec<[u32; 64]> = (0..sh3.len())
        .map(|idx| {
            let mut out = [0u32; 64];
            for k in 0..64 {
                out[k] = c3_b1[idx][k] + c3_b2[idx][k];
            }
            out
        })
        .collect();

    let obs3: Vec<(f64, f64)> = if use_stratified {
        (0..sh3.len())
            .into_par_iter()
            .map(|idx| {
                let tabs: Vec<([[f64; 64]; 2], [[f64; 64]; 2])> = (0..n_strata)
                    .map(|s| {
                        (
                            [u32_to_f64_64(&sc3_a1[s][idx]), u32_to_f64_64(&sc3_b1[s][idx])],
                            [u32_to_f64_64(&sc3_a2[s][idx]), u32_to_f64_64(&sc3_b2[s][idx])],
                        )
                    })
                    .collect();
                ipf_stratified_dd_order3(&tabs, 50, 1e-8)
            })
            .collect()
    } else {
        (0..sh3.len())
            .into_par_iter()
            .map(|idx| {
                let a1 = u32_to_f64_64(&c3_a1[idx]);
                let b1 = u32_to_f64_64(&c3_b1[idx]);
                let a2 = u32_to_f64_64(&c3_a2[idx]);
                let b2 = u32_to_f64_64(&c3_b2[idx]);
                ipf_factorial_dd_order3(&a1, &b1, &a2, &b2, 50, 1e-8)
            })
            .collect()
    };
    let g2_3: Vec<f64> = obs3.iter().map(|v| v.0).collect();
    let keep3_testable: Vec<bool> = (0..sh3.len())
        .map(|idx| keep3[idx] && obs3[idx].1 >= cfg.min_exp)
        .collect();

    // Compact stratum permutation groups aligned with active_s_ids
    let fg_groups: Vec<(Vec<usize>, usize)> = active_s_ids
        .iter()
        .map(|&su| (s_fg_buckets[su].clone(), s_fg_n2[su]))
        .collect();
    let bg_groups: Vec<(Vec<usize>, usize)> = active_s_ids
        .iter()
        .map(|&su| (s_bg_buckets[su].clone(), s_bg_n2[su]))
        .collect();

    let perm_res: Vec<(f64, f64, f64, Vec<f32>, Vec<f32>)> = (0..cfg.n_perm)
        .into_par_iter()
        .map_init(
            || {
                (
                    Vec::<usize>::with_capacity(n_a2),
                    Vec::<usize>::with_capacity(n_b2),
                    Vec::<usize>::new(),
                    SubsetBuf::default(),
                    SubsetBuf::default(),
                    vec![[0u32; 4]; len],
                    vec![[0u32; 4]; len],
                    vec![[0u32; 16]; sh2.len()],
                    vec![[0u32; 16]; sh2.len()],
                    vec![[0u32; 64]; sh3.len()],
                    vec![[0u32; 64]; sh3.len()],
                    // Per-stratum buffers for stratified mode
                    if use_stratified { vec![vec![[0u32; 4]; len]; n_strata] } else { Vec::new() },
                    if use_stratified { vec![vec![[0u32; 4]; len]; n_strata] } else { Vec::new() },
                    if use_stratified { vec![vec![[0u32; 16]; sh2.len()]; n_strata] } else { Vec::new() },
                    if use_stratified { vec![vec![[0u32; 16]; sh2.len()]; n_strata] } else { Vec::new() },
                    if use_stratified && cfg.max_order >= 3 { vec![vec![[0u32; 64]; sh3.len()]; n_strata] } else { Vec::new() },
                    if use_stratified && cfg.max_order >= 3 { vec![vec![[0u32; 64]; sh3.len()]; n_strata] } else { Vec::new() },
                )
            },
            |(
                sel_a,
                sel_b,
                scratch,
                buf_a,
                buf_b,
                pa1,
                pb1,
                pa2,
                pb2,
                pa3,
                pb3,
                spa1,
                spb1,
                spa2,
                spb2,
                spa3,
                spb3,
            ),
             r| {
                let mut rng = Rng::from_seed(cfg.seed, r as u64);
                let mut row1 = vec![0.0f32; len];
                let mut row2 = vec![0.0f32; sh2.len()];
                let mut m1 = 0.0f64;
                let mut m2 = 0.0f64;
                let mut m3 = 0.0f64;

                if use_stratified {
                    for s in 0..n_strata {
                        sel_a.clear();
                        sample_without_replacement(&fg_groups[s].0, fg_groups[s].1, &mut rng, scratch, sel_a);
                        sel_b.clear();
                        sample_without_replacement(&bg_groups[s].0, bg_groups[s].1, &mut rng, scratch, sel_b);
                        buf_a.fill_from_indices(bank, sel_a);
                        buf_b.fill_from_indices(bank, sel_b);
                        count_order1_subset(buf_a, len, &mut spa1[s]);
                        count_order1_subset(buf_b, len, &mut spb1[s]);
                        if cfg.max_order >= 2 {
                            count_order2_subset(buf_a, &sh2, &mut spa2[s]);
                            count_order2_subset(buf_b, &sh2, &mut spb2[s]);
                        }
                        if cfg.max_order >= 3 {
                            count_order3_subset(buf_a, &sh3, &mut spa3[s]);
                            count_order3_subset(buf_b, &sh3, &mut spb3[s]);
                        }
                    }

                    let mut tabs1 = Vec::with_capacity(n_strata);
                    for pos in 0..len {
                        if !keep1[pos] {
                            continue;
                        }
                        tabs1.clear();
                        for s in 0..n_strata {
                            let a1 = sub_arr_4(&sc1_fg_tot[s][pos], &spa1[s][pos]);
                            let b1 = sub_arr_4(&sc1_bg_tot[s][pos], &spb1[s][pos]);
                            tabs1.push((
                                [u32_to_f64_4(&a1), u32_to_f64_4(&b1)],
                                [u32_to_f64_4(&spa1[s][pos]), u32_to_f64_4(&spb1[s][pos])],
                            ));
                        }
                        let v = ipf_stratified_dd_order1(&tabs1, 24, 1e-6);
                        row1[pos] = v as f32;
                        if v > m1 {
                            m1 = v;
                        }
                    }

                    if cfg.max_order >= 2 {
                        let mut tabs2 = Vec::with_capacity(n_strata);
                        for idx in 0..sh2.len() {
                            if !keep2[idx] {
                                continue;
                            }
                            tabs2.clear();
                            for s in 0..n_strata {
                                let a1 = sub_arr_16(&sc2_fg_tot[s][idx], &spa2[s][idx]);
                                let b1 = sub_arr_16(&sc2_bg_tot[s][idx], &spb2[s][idx]);
                                tabs2.push((
                                    [u32_to_f64_16(&a1), u32_to_f64_16(&b1)],
                                    [u32_to_f64_16(&spa2[s][idx]), u32_to_f64_16(&spb2[s][idx])],
                                ));
                            }
                            let v = ipf_stratified_dd_order2(&tabs2, 24, 1e-6);
                            row2[idx] = v as f32;
                            if v > m2 {
                                m2 = v;
                            }
                        }
                    }

                    if cfg.max_order >= 3 {
                        let mut tabs3 = Vec::with_capacity(n_strata);
                        for idx in 0..sh3.len() {
                            if !keep3_testable[idx] {
                                continue;
                            }
                            tabs3.clear();
                            for s in 0..n_strata {
                                let a1 = sub_arr_64(&sc3_fg_tot[s][idx], &spa3[s][idx]);
                                let b1 = sub_arr_64(&sc3_bg_tot[s][idx], &spb3[s][idx]);
                                tabs3.push((
                                    [u32_to_f64_64(&a1), u32_to_f64_64(&b1)],
                                    [u32_to_f64_64(&spa3[s][idx]), u32_to_f64_64(&spb3[s][idx])],
                                ));
                            }
                            let (v, min_e) = ipf_stratified_dd_order3(&tabs3, 24, 1e-6);
                            if min_e >= cfg.min_exp && v > m3 {
                                m3 = v;
                            }
                        }
                    }
                } else {
                    sel_a.clear();
                    for (g, k) in &fg_groups {
                        sample_without_replacement(g, *k, &mut rng, scratch, sel_a);
                    }
                    sel_b.clear();
                    for (g, k) in &bg_groups {
                        sample_without_replacement(g, *k, &mut rng, scratch, sel_b);
                    }
                    buf_a.fill_from_indices(bank, sel_a);
                    buf_b.fill_from_indices(bank, sel_b);

                    count_order1_subset(buf_a, len, pa1);
                    count_order1_subset(buf_b, len, pb1);
                    for pos in 0..len {
                        if !keep1[pos] {
                            continue;
                        }
                        let a1 = sub_arr_4(&c1_fg_tot[pos], &pa1[pos]);
                        let b1 = sub_arr_4(&c1_bg_tot[pos], &pb1[pos]);
                        let v = ipf_factorial_dd_order1(
                            &u32_to_f64_4(&a1),
                            &u32_to_f64_4(&b1),
                            &u32_to_f64_4(&pa1[pos]),
                            &u32_to_f64_4(&pb1[pos]),
                            20,
                            1e-7,
                        );
                        row1[pos] = v as f32;
                        if v > m1 {
                            m1 = v;
                        }
                    }

                    if cfg.max_order >= 2 {
                        count_order2_subset(buf_a, &sh2, pa2);
                        count_order2_subset(buf_b, &sh2, pb2);
                        for idx in 0..sh2.len() {
                            if !keep2[idx] {
                                continue;
                            }
                            let a1 = sub_arr_16(&c2_fg_tot[idx], &pa2[idx]);
                            let b1 = sub_arr_16(&c2_bg_tot[idx], &pb2[idx]);
                            let v = ipf_factorial_dd_order2(
                                &u32_to_f64_16(&a1),
                                &u32_to_f64_16(&b1),
                                &u32_to_f64_16(&pa2[idx]),
                                &u32_to_f64_16(&pb2[idx]),
                                24,
                                1e-6,
                            );
                            row2[idx] = v as f32;
                            if v > m2 {
                                m2 = v;
                            }
                        }
                    }

                    if cfg.max_order >= 3 {
                        count_order3_subset(buf_a, &sh3, pa3);
                        count_order3_subset(buf_b, &sh3, pb3);
                        for idx in 0..sh3.len() {
                            if !keep3_testable[idx] {
                                continue;
                            }
                            let a1 = sub_arr_64(&c3_fg_tot[idx], &pa3[idx]);
                            let b1 = sub_arr_64(&c3_bg_tot[idx], &pb3[idx]);
                            let (v, min_e) = ipf_factorial_dd_order3(
                                &u32_to_f64_64(&a1),
                                &u32_to_f64_64(&b1),
                                &u32_to_f64_64(&pa3[idx]),
                                &u32_to_f64_64(&pb3[idx]),
                                24,
                                1e-6,
                            );
                            if min_e >= cfg.min_exp && v > m3 {
                                m3 = v;
                            }
                        }
                    }
                }

                (m1, m2, m3, row1, row2)
            },
        )
        .collect();

    let max1: Vec<f64> = perm_res.iter().map(|v| v.0).collect();
    let max2: Vec<f64> = perm_res.iter().map(|v| v.1).collect();
    let max3: Vec<f64> = perm_res.iter().map(|v| v.2).collect();
    let mat1: Vec<Vec<f32>> = perm_res.iter().map(|v| v.3.clone()).collect();
    let mat2: Vec<Vec<f32>> = perm_res.iter().map(|v| v.4.clone()).collect();

    let (pm1, psd1, _, minp1) = compute_minp_and_shape_stats(&g2_1, &mat1, &keep1);
    let (pm2, psd2, _, minp2) = compute_minp_and_shape_stats(&g2_2, &mat2, &keep2);

    let res1 = gpd_tail_p(&g2_1, &max1, cfg.gpd_min_xi);
    let res2 = if cfg.max_order >= 2 {
        gpd_tail_p(&g2_2, &max2, cfg.gpd_min_xi)
    } else {
        gpd_tail_p(&[], &[], cfg.gpd_min_xi)
    };
    let res3 = if cfg.max_order >= 3 {
        gpd_tail_p(&g2_3, &max3, cfg.gpd_min_xi)
    } else {
        gpd_tail_p(&[], &[], cfg.gpd_min_xi)
    };

    let inv_sum = [n_a1, n_b1, n_a2, n_b2]
        .iter()
        .map(|&v| if v > 0 { 1.0 / (v as f64) } else { 0.0 })
        .sum::<f64>();
    let n_eff = if inv_sum > 0.0 { 1.0 / inv_sum } else { 0.0 };
    let raw1: Vec<f64> = g2_1.iter().map(|&g| if n_eff > 0.0 { g / (2.0 * n_eff) } else { 0.0 }).collect();
    let raw2: Vec<f64> = g2_2.iter().map(|&g| if n_eff > 0.0 { g / (2.0 * n_eff) } else { 0.0 }).collect();
    let raw3: Vec<f64> = g2_3.iter().map(|&g| if n_eff > 0.0 { g / (2.0 * n_eff) } else { 0.0 }).collect();
    let (eb1, _) = eb_shrink_discrete(&g2_1, &raw1, &keep1, 3.0, n_eff);
    let (eb2, _) = eb_shrink_discrete(&g2_2, &raw2, &keep2, 9.0, n_eff);
    let (eb3, _) = eb_shrink_discrete(&g2_3, &raw3, &keep3_testable, 27.0, n_eff);

    let g2_1_kept: Vec<f64> = g2_1.iter().zip(&keep1).filter_map(|(&v, &k)| k.then_some(v)).collect();
    let g2_2_kept: Vec<f64> = g2_2.iter().zip(&keep2).filter_map(|(&v, &k)| k.then_some(v)).collect();
    let g2_3_kept: Vec<f64> = g2_3
        .iter()
        .zip(&keep3_testable)
        .filter_map(|(&v, &k)| k.then_some(v))
        .collect();
    let lam_1 = median_f64(&g2_1_kept) / CHI2_MEDIAN_3;
    let lam_2 = if !g2_2_kept.is_empty() { median_f64(&g2_2_kept) / CHI2_MEDIAN_9 } else { 0.0 };
    let lam_3 = if !g2_3_kept.is_empty() { median_f64(&g2_3_kept) / CHI2_MEDIAN_27 } else { 0.0 };

    let order1 = (0..len)
        .map(|pos| FactorialOrder1Row {
            pos,
            g2_dd: g2_1[pos],
            p_emp: res1.p_emp[pos],
            p_adj: res1.p_adj[pos],
            p_adj_minp: minp1[pos],
            perm_mean: pm1[pos],
            perm_sd: psd1[pos],
            eb_eff: eb1[pos],
            excluded: !keep1[pos],
        })
        .collect();

    let order2 = sh2
        .iter()
        .enumerate()
        .map(|(idx, sh)| {
            let (g2_dd, lor_diff) = obs2[idx];
            let (wc_d, _) = wc_vs_nonwc_lor(&lor_diff);
            FactorialOrder2Row {
                i: sh.i,
                j: sh.j,
                g2_dd,
                p_emp: res2.p_emp[idx],
                p_adj: res2.p_adj[idx],
                p_adj_minp: minp2[idx],
                perm_mean: pm2[idx],
                perm_sd: psd2[idx],
                eb_eff: eb2[idx],
                wc_lor_diff: wc_d,
                excluded: !keep2[idx],
                lor_diff,
            }
        })
        .collect();

    let order3 = sh3
        .iter()
        .enumerate()
        .map(|(idx, sh)| FactorialOrder3Row {
            i: sh.i,
            j: sh.j,
            k: sh.k,
            g2_dd: obs3[idx].0,
            p_emp: res3.p_emp[idx],
            p_adj: res3.p_adj[idx],
            eb_eff: eb3[idx],
            min_exp: obs3[idx].1,
            excluded: !keep3_testable[idx],
        })
        .collect();

    let perm_max_o1_q80 = quantile_f64(&max1, 0.80);
    let perm_max_o1_q95 = quantile_f64(&max1, 0.95);
    let perm_max_o2_q80 = quantile_f64(&max2, 0.80);
    let perm_max_o2_q95 = quantile_f64(&max2, 0.95);

    FactorialOutput {
        n_a1,
        n_b1,
        n_a2,
        n_b2,
        n_strata,
        stratified_stat: use_stratified,
        perm_max_o1_q80,
        perm_max_o1_q95,
        perm_max_o2_q80,
        perm_max_o2_q95,
        order1,
        order2,
        order3,
        lam_1,
        lam_2,
        lam_3,
        max1,
        max2,
        max3,
        gpd1: res1.diag,
        gpd2: res2.diag,
        gpd3: res3.diag,
    }
}

// ================================ Continuous Mode ================================

pub struct ContinuousOrder1Row {
    pub pos: usize,
    pub f1: f64,
    pub r2_1: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub p_adj_minp: f64,
    pub perm_mean: f64,
    pub perm_sd: f64,
    pub eb_r2: f64,
    pub excluded: bool,
}

pub struct ContinuousOrder2Row {
    pub i: usize,
    pub j: usize,
    pub f2: f64,
    pub dr2_2: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub p_adj_minp: f64,
    pub perm_mean: f64,
    pub perm_sd: f64,
    pub eb_dr2: f64,
    pub df_int: usize,
    pub excluded: bool,
    pub resid: [f64; 16],
}

pub struct ContinuousOrder3Row {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub f3: f64,
    pub dr2_3: f64,
    pub p_emp: f64,
    pub p_adj: f64,
    pub eb_dr2: f64,
    pub df_int: usize,
    pub excluded: bool,
}

pub struct ContinuousOutput {
    pub n_seqs: usize,
    pub n_strata: usize,
    pub centered_strata: bool,
    pub weighted: bool,
    pub score_input: bool,
    pub total_weight: f64,
    pub eff_n: f64,
    pub top2_stratum_weight_frac: f64,
    pub perm_max_o1_q80: f64,
    pub perm_max_o1_q95: f64,
    pub perm_max_o2_q80: f64,
    pub perm_max_o2_q95: f64,
    pub order1: Vec<ContinuousOrder1Row>,
    pub order2: Vec<ContinuousOrder2Row>,
    pub order3: Vec<ContinuousOrder3Row>,
    pub max1: Vec<f64>,
    pub max2: Vec<f64>,
    pub max3: Vec<f64>,
    pub gpd1: GpdDiag,
    pub gpd2: GpdDiag,
    pub gpd3: GpdDiag,
}

pub fn run_continuous(
    bank: &SeqBank,
    y_raw: &[f64],
    strata: &[u32],
    weights_opt: Option<&[f64]>,
    cfg: &DiscreteConfig,
) -> ContinuousOutput {
    let n = bank.n_seqs();
    let len = bank.len;
    let sh2 = if cfg.max_order >= 2 { shapes_order2(len) } else { Vec::new() };
    let sh3 = if cfg.max_order >= 3 { shapes_order3(len) } else { Vec::new() };

    let (keep1, keep2, keep3) = build_keep_masks(len, &sh2, &sh3, cfg);

    // Build strata buckets
    let max_s = strata.iter().copied().max().unwrap_or(0) as usize;
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); max_s + 1];
    for (i, &s) in strata.iter().enumerate() {
        buckets[s as usize].push(i);
    }
    let stratum_buckets: Vec<Vec<usize>> = buckets.into_iter().filter(|v| !v.is_empty()).collect();
    let n_strata = stratum_buckets.len();
    let weighted = weights_opt.is_some();
    let centered_strata = cfg.center_strata && n_strata > 1;

    let w_vec: Vec<f64> = match weights_opt {
        Some(w) => w.to_vec(),
        None => vec![1.0; n],
    };
    let sqrt_w: Vec<f64> = w_vec.iter().map(|&v| v.sqrt()).collect();
    let total_weight: f64 = w_vec.iter().sum();
    let sum_w2: f64 = w_vec.iter().map(|&v| v * v).sum();
    let eff_n: f64 = if sum_w2 > 0.0 {
        (total_weight * total_weight) / sum_w2
    } else {
        0.0
    };
    let mut stratum_w: Vec<f64> = stratum_buckets
        .iter()
        .map(|b| b.iter().map(|&idx| w_vec[idx]).sum::<f64>())
        .collect();
    stratum_w.sort_by(|a, b| b.partial_cmp(a).unwrap_or(std::cmp::Ordering::Equal));
    let top2_w: f64 = stratum_w.iter().take(2).sum();
    let top2_stratum_weight_frac: f64 = if total_weight > 0.0 {
        top2_w / total_weight
    } else {
        0.0
    };

    let mut u_obs = vec![0.0f64; n];
    if cfg.score_input {
        u_obs.copy_from_slice(y_raw);
    } else {
        for i in 0..n {
            u_obs[i] = w_vec[i] * y_raw[i];
        }
    }

    // Within-stratum weighted centering (Steer 6 fix): guarantees sum_{i in s} w_i * y_tilde_i == 0
    if centered_strata {
        for bucket in &stratum_buckets {
            let mut sw = 0.0f64;
            let mut su = 0.0f64;
            for &idx in bucket {
                sw += w_vec[idx];
                su += u_obs[idx];
            }
            if sw > 0.0 {
                let mu_s = su / sw;
                for &idx in bucket {
                    u_obs[idx] -= w_vec[idx] * mu_s;
                }
            }
        }
    }

    let mut e_obs = vec![0.0f64; n];
    let mut wy2_obs = vec![0.0f64; n];
    for i in 0..n {
        let ei = u_obs[i] / sqrt_w[i];
        e_obs[i] = ei;
        wy2_obs[i] = ei * ei;
    }
    let y2_global_obs: f64 = wy2_obs.iter().sum();

    let mut e_perm_src = e_obs.clone();
    if centered_strata && weighted {
        for bucket in &stratum_buckets {
            let m = bucket.len() as f64;
            let me = bucket.iter().map(|&idx| e_perm_src[idx]).sum::<f64>() / m;
            for &idx in bucket {
                e_perm_src[idx] -= me;
            }
        }
    }
    let y2_global_perm: f64 = e_perm_src.iter().map(|&v| v * v).sum();

    // Invariant observation counts (for exact df_res) and cell weights W_c (for Fisher-weighted ANOVA)
    let mut n1 = vec![[0u32; 4]; len];
    count_order1_bank(bank, &mut n1);
    let n1_obs: Vec<f64> = n1.iter().map(|c| (c[0] + c[1] + c[2] + c[3]) as f64).collect();
    let mut w1 = vec![[0.0f64; 4]; len];
    if weighted {
        let mut dummy = vec![0.0f64; len];
        sum_y_order1(bank, &w_vec, &w_vec, 0.0, &mut w1, &mut dummy);
    } else {
        for p in 0..len {
            w1[p] = u32_to_f64_4(&n1[p]);
        }
    }

    let mut n2 = vec![[0u32; 16]; sh2.len()];
    if cfg.max_order >= 2 {
        count_order2_bank(bank, &sh2, &mut n2);
    }
    let mut w2 = vec![[0.0f64; 16]; sh2.len()];
    if cfg.max_order >= 2 {
        if weighted {
            let mut dummy = vec![0.0f64; sh2.len()];
            sum_y_order2(bank, &w_vec, &w_vec, 0.0, &sh2, &mut w2, &mut dummy);
        } else {
            for idx in 0..sh2.len() {
                w2[idx] = u32_to_f64_16(&n2[idx]);
            }
        }
    }
    let models2: Vec<AnovaModel2> = (0..sh2.len())
        .into_par_iter()
        .map(|idx| {
            let n_obs: f64 = n2[idx].iter().map(|&c| c as f64).sum();
            AnovaModel2::new_weighted(&w2[idx], n_obs)
        })
        .collect();

    let mut n3 = vec![[0u32; 64]; sh3.len()];
    if cfg.max_order >= 3 {
        n3.par_chunks_mut(64)
            .zip(sh3.par_chunks(64))
            .for_each(|(oc, sc)| count_order3_bank(bank, sc, oc));
    }
    let mut w3 = vec![[0.0f64; 64]; sh3.len()];
    if cfg.max_order >= 3 {
        if weighted {
            let mut dummy = vec![0.0f64; sh3.len()];
            w3.par_chunks_mut(64)
                .zip(dummy.par_chunks_mut(64))
                .zip(sh3.par_chunks(64))
                .for_each(|((wc, dc), sc)| sum_y_order3(bank, &w_vec, &w_vec, 0.0, sc, wc, dc));
        } else {
            for idx in 0..sh3.len() {
                w3[idx] = u32_to_f64_64(&n3[idx]);
            }
        }
    }
    let models3: Vec<AnovaModel3> = (0..sh3.len())
        .into_par_iter()
        .map(|idx| {
            let n_obs: f64 = n3[idx].iter().map(|&c| c as f64).sum();
            AnovaModel3::new_weighted(&w3[idx], n_obs)
        })
        .collect();

    // Observed continuous weighted score sums & stats
    let mut sy1 = vec![[0.0f64; 4]; len];
    let mut y2_1 = vec![0.0f64; len];
    sum_y_order1(bank, &u_obs, &wy2_obs, y2_global_obs, &mut sy1, &mut y2_1);
    let mut f1 = vec![0.0f64; len];
    let mut r2_1 = vec![0.0f64; len];
    let mut df1_int = vec![0usize; len];
    let mut df1_res = vec![0.0f64; len];
    for pos in 0..len {
        let (fv, rv) = anova_order1_weighted(&w1[pos], &sy1[pos], y2_1[pos], n1_obs[pos]);
        f1[pos] = fv;
        r2_1[pos] = rv;
        let ne = w1[pos].iter().filter(|&&c| c > 0.0).count();
        df1_int[pos] = ne.saturating_sub(1);
        df1_res[pos] = (n1_obs[pos] - ne as f64).max(1.0);
    }

    let mut sy2 = vec![[0.0f64; 16]; sh2.len()];
    let mut y2_2 = vec![0.0f64; sh2.len()];
    if cfg.max_order >= 2 {
        sum_y_order2(bank, &u_obs, &wy2_obs, y2_global_obs, &sh2, &mut sy2, &mut y2_2);
    }
    let obs2: Vec<(f64, f64, [f64; 16])> = (0..sh2.len())
        .into_par_iter()
        .map(|idx| models2[idx].eval_with_residuals(&sy2[idx], y2_2[idx]))
        .collect();
    let f2: Vec<f64> = obs2.iter().map(|v| v.0).collect();
    let dr2_2: Vec<f64> = obs2.iter().map(|v| v.1).collect();

    let mut sy3 = vec![[0.0f64; 64]; sh3.len()];
    let mut y2_3 = vec![0.0f64; sh3.len()];
    if cfg.max_order >= 3 {
        sy3.par_chunks_mut(64)
            .zip(y2_3.par_chunks_mut(64))
            .zip(sh3.par_chunks(64))
            .for_each(|((syc, y2c), sc)| sum_y_order3(bank, &u_obs, &wy2_obs, y2_global_obs, sc, syc, y2c));
    }
    let obs3: Vec<(f64, f64)> = (0..sh3.len())
        .into_par_iter()
        .map(|idx| models3[idx].eval(&sy3[idx], y2_3[idx]))
        .collect();
    let f3: Vec<f64> = obs3.iter().map(|v| v.0).collect();
    let dr2_3: Vec<f64> = obs3.iter().map(|v| v.1).collect();

    // Parallel permutations (tracking per-shape order1 & order2 for min-P diagnostics!)
    let perm_res: Vec<(f64, f64, f64, Vec<f32>, Vec<f32>)> = (0..cfg.n_perm)
        .into_par_iter()
        .map_init(
            || {
                (
                    vec![0.0f64; n],
                    vec![0.0f64; if bank.any_n { n } else { 0 }],
                    Vec::<f64>::new(),
                    vec![[0.0f64; 4]; len],
                    vec![0.0f64; len],
                    vec![[0.0f64; 16]; sh2.len()],
                    vec![0.0f64; sh2.len()],
                    vec![[0.0f64; 64]; sh3.len()],
                    vec![0.0f64; sh3.len()],
                )
            },
            |(up, wy2p, vals_scratch, psy1, py2_1, psy2, py2_2, psy3, py2_3), r| {
                let mut rng = Rng::from_seed(cfg.seed, r as u64);
                for bucket in &stratum_buckets {
                    let m = bucket.len();
                    if m == 1 {
                        let idx = bucket[0];
                        let ep = e_perm_src[idx];
                        up[idx] = if weighted { sqrt_w[idx] * ep } else { ep };
                        if bank.any_n {
                            wy2p[idx] = ep * ep;
                        }
                        continue;
                    }
                    vals_scratch.clear();
                    for &idx in bucket {
                        vals_scratch.push(e_perm_src[idx]);
                    }
                    for i in (1..m).rev() {
                        let j = rng.gen_range(i + 1);
                        vals_scratch.swap(i, j);
                    }
                    if weighted {
                        for (&idx, &ep) in bucket.iter().zip(vals_scratch.iter()) {
                            up[idx] = sqrt_w[idx] * ep;
                            if bank.any_n {
                                wy2p[idx] = ep * ep;
                            }
                        }
                    } else {
                        for (&idx, &ep) in bucket.iter().zip(vals_scratch.iter()) {
                            up[idx] = ep;
                            if bank.any_n {
                                wy2p[idx] = ep * ep;
                            }
                        }
                    }
                }

                let mut row1 = vec![0.0f32; len];
                let mut row2 = vec![0.0f32; sh2.len()];

                // Order 1
                sum_y_order1(bank, up, wy2p, y2_global_perm, psy1, py2_1);
                let mut m1 = 0.0f64;
                for pos in 0..len {
                    if !keep1[pos] {
                        continue;
                    }
                    let (fv, _) = anova_order1_weighted(&w1[pos], &psy1[pos], py2_1[pos], n1_obs[pos]);
                    row1[pos] = fv as f32;
                    if fv > m1 {
                        m1 = fv;
                    }
                }

                // Order 2
                let mut m2 = 0.0f64;
                if cfg.max_order >= 2 {
                    sum_y_order2(bank, up, wy2p, y2_global_perm, &sh2, psy2, py2_2);
                    for idx in 0..sh2.len() {
                        if !keep2[idx] {
                            continue;
                        }
                        let (fv, _) = models2[idx].eval(&psy2[idx], py2_2[idx]);
                        row2[idx] = fv as f32;
                        if fv > m2 {
                            m2 = fv;
                        }
                    }
                }

                // Order 3
                let mut m3 = 0.0f64;
                if cfg.max_order >= 3 {
                    sum_y_order3(bank, up, wy2p, y2_global_perm, &sh3, psy3, py2_3);
                    for idx in 0..sh3.len() {
                        if !keep3[idx] {
                            continue;
                        }
                        let (fv, _) = models3[idx].eval(&psy3[idx], py2_3[idx]);
                        if fv > m3 {
                            m3 = fv;
                        }
                    }
                }

                (m1, m2, m3, row1, row2)
            },
        )
        .collect();

    let max1: Vec<f64> = perm_res.iter().map(|v| v.0).collect();
    let max2: Vec<f64> = perm_res.iter().map(|v| v.1).collect();
    let max3: Vec<f64> = perm_res.iter().map(|v| v.2).collect();
    let mat1: Vec<Vec<f32>> = perm_res.iter().map(|v| v.3.clone()).collect();
    let mat2: Vec<Vec<f32>> = perm_res.iter().map(|v| v.4.clone()).collect();
    let (pm1, psd1, _, minp1) = compute_minp_and_shape_stats(&f1, &mat1, &keep1);
    let (pm2, psd2, _, minp2) = compute_minp_and_shape_stats(&f2, &mat2, &keep2);

    let res1 = gpd_tail_p(&f1, &max1, cfg.gpd_min_xi);
    let res2 = if cfg.max_order >= 2 {
        gpd_tail_p(&f2, &max2, cfg.gpd_min_xi)
    } else {
        gpd_tail_p(&[], &[], cfg.gpd_min_xi)
    };
    let res3 = if cfg.max_order >= 3 {
        gpd_tail_p(&f3, &max3, cfg.gpd_min_xi)
    } else {
        gpd_tail_p(&[], &[], cfg.gpd_min_xi)
    };

    let df2_int: Vec<usize> = models2.iter().map(|m| m.df_int).collect();
    let df2_res: Vec<f64> = models2.iter().map(|m| m.df_res).collect();
    let df3_int: Vec<usize> = models3.iter().map(|m| m.df_int).collect();
    let df3_res: Vec<f64> = models3.iter().map(|m| m.df_res).collect();

    let (eb1, _) = eb_shrink_continuous(&r2_1, &df1_int, &df1_res, &keep1);
    let (eb2, _) = eb_shrink_continuous(&dr2_2, &df2_int, &df2_res, &keep2);
    let (eb3, _) = eb_shrink_continuous(&dr2_3, &df3_int, &df3_res, &keep3);

    let order1 = (0..len)
        .map(|pos| ContinuousOrder1Row {
            pos,
            f1: f1[pos],
            r2_1: r2_1[pos],
            p_emp: res1.p_emp[pos],
            p_adj: res1.p_adj[pos],
            p_adj_minp: minp1[pos],
            perm_mean: pm1[pos],
            perm_sd: psd1[pos],
            eb_r2: eb1[pos],
            excluded: !keep1[pos],
        })
        .collect();

    let order2 = sh2
        .iter()
        .enumerate()
        .map(|(idx, sh)| ContinuousOrder2Row {
            i: sh.i,
            j: sh.j,
            f2: f2[idx],
            dr2_2: dr2_2[idx],
            p_emp: res2.p_emp[idx],
            p_adj: res2.p_adj[idx],
            p_adj_minp: minp2[idx],
            perm_mean: pm2[idx],
            perm_sd: psd2[idx],
            eb_dr2: eb2[idx],
            df_int: models2[idx].df_int,
            excluded: !keep2[idx],
            resid: obs2[idx].2,
        })
        .collect();

    let order3 = sh3
        .iter()
        .enumerate()
        .map(|(idx, sh)| ContinuousOrder3Row {
            i: sh.i,
            j: sh.j,
            k: sh.k,
            f3: f3[idx],
            dr2_3: dr2_3[idx],
            p_emp: res3.p_emp[idx],
            p_adj: res3.p_adj[idx],
            eb_dr2: eb3[idx],
            df_int: models3[idx].df_int,
            excluded: !keep3[idx],
        })
        .collect();

    let perm_max_o1_q80 = quantile_f64(&max1, 0.80);
    let perm_max_o1_q95 = quantile_f64(&max1, 0.95);
    let perm_max_o2_q80 = quantile_f64(&max2, 0.80);
    let perm_max_o2_q95 = quantile_f64(&max2, 0.95);

    ContinuousOutput {
        n_seqs: n,
        n_strata,
        centered_strata,
        weighted,
        score_input: cfg.score_input,
        total_weight,
        eff_n,
        top2_stratum_weight_frac,
        perm_max_o1_q80,
        perm_max_o1_q95,
        perm_max_o2_q80,
        perm_max_o2_q95,
        order1,
        order2,
        order3,
        max1,
        max2,
        max3,
        gpd1: res1.diag,
        gpd2: res2.diag,
        gpd3: res3.diag,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_continuous_miscalibrated_strata_eliminates_inflation() {
        let n = 4000usize;
        let len = 8usize;
        let mut bank = SeqBank::new(len, n);
        let mut rng = Rng::from_seed(42, 0);
        let bases = b"ACGT";
        let mut y = Vec::with_capacity(n);
        let mut strata = Vec::with_capacity(n);
        let mut weights = Vec::with_capacity(n);
        for _ in 0..n {
            let mut seq = [0u8; 8];
            for b in &mut seq {
                *b = bases[rng.gen_range(4)];
            }
            bank.push_bytes(&seq, None).unwrap();
            let s = if seq[0] == b'A' { 1u32 } else { 0u32 };
            let bias = if s == 1 { 1.5 } else { -1.5 };
            let u1 = ((rng.next_u64() >> 11) as f64 + 0.5) / ((1u64 << 53) as f64);
            let u2 = ((rng.next_u64() >> 11) as f64 + 0.5) / ((1u64 << 53) as f64);
            let z = (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos();
            let p_hat = if s == 1 { 0.35 } else { 0.10 };
            let w = p_hat * (1.0 - p_hat);
            strata.push(s);
            weights.push(w);
            y.push(bias + z);
        }
        let cfg_centered = DiscreteConfig {
            max_order: 2,
            n_perm: 200,
            seed: 99,
            pseudo: 0.5,
            gpd_min_xi: 0.0,
            min_exp: 0.0,
            factorial_pooled: false,
            center_strata: true,
            score_input: false,
            exclude_pos: vec![false; len],
            matched_pos: vec![false; len],
        };
        let out_c = run_continuous(&bank, &y, &strata, Some(&weights), &cfg_centered);
        assert!(
            out_c.perm_max_o1_q80 < 6.0 && out_c.perm_max_o2_q80 < 4.5,
            "Centered continuous thresholds should be nominal, got q80=({:.2}, {:.2})",
            out_c.perm_max_o1_q80,
            out_c.perm_max_o2_q80
        );

        let mut cfg_uncentered = cfg_centered;
        cfg_uncentered.center_strata = false;
        let out_u = run_continuous(&bank, &y, &strata, Some(&weights), &cfg_uncentered);
        assert!(
            out_u.perm_max_o1_q80 > 50.0,
            "Uncentered miscalibrated strata should show massive inflation, got {:.2}",
            out_u.perm_max_o1_q80
        );
    }

    #[test]
    fn test_matched_offsets_tests_single_leg_pairs() {
        let sh2 = shapes_order2(4);
        let sh3 = shapes_order3(4);
        let cfg = DiscreteConfig {
            max_order: 3,
            n_perm: 0,
            seed: 1,
            pseudo: 0.5,
            gpd_min_xi: 0.0,
            min_exp: 0.0,
            factorial_pooled: false,
            center_strata: true,
            score_input: false,
            exclude_pos: vec![false; 4],
            matched_pos: vec![false, true, true, false],
        };
        let (k1, k2, _) = build_keep_masks(4, &sh2, &sh3, &cfg);
        assert_eq!(k1, vec![true, false, false, true]);
        for (sh, &keep) in sh2.iter().zip(k2.iter()) {
            let expected = !(sh.i == 1 && sh.j == 2);
            assert_eq!(keep, expected, "pair ({},{}) keep={keep}", sh.i, sh.j);
        }
    }
}
