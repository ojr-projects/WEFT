//! Fast anchored 4^k PEXT counting (discrete and continuous) with runtime BMI2 dispatch.
//!
//! Uses 4-shape simultaneous batching over compacted `u64` code slices so each sequence
//! code is loaded once from L2 cache while 4 independent hardware `_pext_u64` chains execute.

use crate::pack::{cpu_has_bmi2, pext64_fallback, SeqBank, Shape2, Shape3};

/// Reusable compacted subset of sequences for fast permutation counting.
#[derive(Default)]
pub struct SubsetBuf {
    pub hi: Vec<u64>,
    pub lo: Vec<u64>,
    pub nmask: Vec<u64>,
    pub wide: bool,
    pub any_n: bool,
}

impl SubsetBuf {
    pub fn fill_from_indices(&mut self, bank: &SeqBank, indices: &[usize]) {
        self.wide = bank.wide;
        self.any_n = bank.any_n;
        self.hi.clear();
        self.hi.reserve(indices.len());
        for &idx in indices {
            self.hi.push(bank.hi[idx]);
        }
        if bank.wide {
            self.lo.clear();
            self.lo.reserve(indices.len());
            for &idx in indices {
                self.lo.push(bank.lo[idx]);
            }
        }
        if bank.any_n {
            self.nmask.clear();
            self.nmask.reserve(indices.len());
            for &idx in indices {
                self.nmask.push(bank.nmask[idx]);
            }
        }
    }

    #[allow(dead_code)]
    pub fn fill_all(&mut self, bank: &SeqBank) {
        self.wide = bank.wide;
        self.any_n = bank.any_n;
        self.hi.clear();
        self.hi.extend_from_slice(&bank.hi);
        if bank.wide {
            self.lo.clear();
            self.lo.extend_from_slice(&bank.lo);
        }
        if bank.any_n {
            self.nmask.clear();
            self.nmask.extend_from_slice(&bank.nmask);
        }
    }
}

// ================================ Order 1 ================================

pub fn count_order1_slice(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    len: usize,
    any_n: bool,
    out: &mut [[u32; 4]],
) {
    for h in out.iter_mut() {
        *h = [0u32; 4];
    }
    if !any_n {
        let lim_hi = len.min(32);
        for &c in hi {
            for p in 0..lim_hi {
                let b = ((c >> (2 * (31 - p))) & 3) as usize;
                out[p][b] += 1;
            }
        }
        if len > 32 {
            for &c in lo {
                for p in 32..len {
                    let b = ((c >> (2 * (63 - p))) & 3) as usize;
                    out[p][b] += 1;
                }
            }
        }
    } else {
        let lim_hi = len.min(32);
        for (i, &c) in hi.iter().enumerate() {
            let nm = nmask[i];
            for p in 0..lim_hi {
                if (nm & (1u64 << p)) == 0 {
                    let b = ((c >> (2 * (31 - p))) & 3) as usize;
                    out[p][b] += 1;
                }
            }
        }
        if len > 32 {
            for (i, &c) in lo.iter().enumerate() {
                let nm = nmask[i];
                for p in 32..len {
                    if (nm & (1u64 << p)) == 0 {
                        let b = ((c >> (2 * (63 - p))) & 3) as usize;
                        out[p][b] += 1;
                    }
                }
            }
        }
    }
}

pub fn count_order1_subset(buf: &SubsetBuf, len: usize, out: &mut [[u32; 4]]) {
    count_order1_slice(&buf.hi, &buf.lo, &buf.nmask, len, buf.any_n, out);
}

pub fn count_order1_bank(bank: &SeqBank, out: &mut [[u32; 4]]) {
    count_order1_slice(&bank.hi, &bank.lo, &bank.nmask, bank.len, bank.any_n, out);
}

// ================================ Order 2 ================================

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn count_order2_narrow_non_bmi2(codes: &[u64], shapes: &[Shape2], out: &mut [[u32; 16]]) {
    use core::arch::x86_64::_pext_u64;
    let mut s = 0usize;
    let n_sh = shapes.len();
    while s + 4 <= n_sh {
        let bm0 = shapes[s].bm_hi;
        let bm1 = shapes[s + 1].bm_hi;
        let bm2 = shapes[s + 2].bm_hi;
        let bm3 = shapes[s + 3].bm_hi;
        let mut h0 = [0u32; 16];
        let mut h1 = [0u32; 16];
        let mut h2 = [0u32; 16];
        let mut h3 = [0u32; 16];
        for &c in codes {
            h0[_pext_u64(c, bm0) as usize] += 1;
            h1[_pext_u64(c, bm1) as usize] += 1;
            h2[_pext_u64(c, bm2) as usize] += 1;
            h3[_pext_u64(c, bm3) as usize] += 1;
        }
        out[s] = h0;
        out[s + 1] = h1;
        out[s + 2] = h2;
        out[s + 3] = h3;
        s += 4;
    }
    while s < n_sh {
        let bm = shapes[s].bm_hi;
        let mut h = [0u32; 16];
        for &c in codes {
            h[_pext_u64(c, bm) as usize] += 1;
        }
        out[s] = h;
        s += 1;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn count_order2_general_bmi2(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    wide: bool,
    any_n: bool,
    shapes: &[Shape2],
    out: &mut [[u32; 16]],
) {
    use core::arch::x86_64::_pext_u64;
    for (sh, slot) in shapes.iter().zip(out.iter_mut()) {
        let mut h = [0u32; 16];
        if !wide {
            let bm = sh.bm_hi;
            let pm = sh.pm;
            for (&c, &nm) in hi.iter().zip(nmask.iter()) {
                if (nm & pm) == 0 {
                    h[_pext_u64(c, bm) as usize] += 1;
                }
            }
        } else if !any_n {
            let (bm_hi, bm_lo, lb) = (sh.bm_hi, sh.bm_lo, sh.lo_bits);
            for (&ch, &cl) in hi.iter().zip(lo.iter()) {
                let idx = ((_pext_u64(ch, bm_hi) << lb) | _pext_u64(cl, bm_lo)) as usize;
                h[idx] += 1;
            }
        } else {
            let (bm_hi, bm_lo, lb, pm) = (sh.bm_hi, sh.bm_lo, sh.lo_bits, sh.pm);
            for i in 0..hi.len() {
                if (nmask[i] & pm) == 0 {
                    let idx = ((_pext_u64(hi[i], bm_hi) << lb) | _pext_u64(lo[i], bm_lo)) as usize;
                    h[idx] += 1;
                }
            }
        }
        *slot = h;
    }
}

fn count_order2_fallback(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    wide: bool,
    any_n: bool,
    shapes: &[Shape2],
    out: &mut [[u32; 16]],
) {
    for (sh, slot) in shapes.iter().zip(out.iter_mut()) {
        let mut h = [0u32; 16];
        if !wide && !any_n {
            let bm = sh.bm_hi;
            for &c in hi {
                h[pext64_fallback(c, bm) as usize] += 1;
            }
        } else if !wide {
            let (bm, pm) = (sh.bm_hi, sh.pm);
            for (&c, &nm) in hi.iter().zip(nmask.iter()) {
                if (nm & pm) == 0 {
                    h[pext64_fallback(c, bm) as usize] += 1;
                }
            }
        } else if !any_n {
            let (bm_hi, bm_lo, lb) = (sh.bm_hi, sh.bm_lo, sh.lo_bits);
            for (&ch, &cl) in hi.iter().zip(lo.iter()) {
                let idx = ((pext64_fallback(ch, bm_hi) << lb) | pext64_fallback(cl, bm_lo)) as usize;
                h[idx] += 1;
            }
        } else {
            let (bm_hi, bm_lo, lb, pm) = (sh.bm_hi, sh.bm_lo, sh.lo_bits, sh.pm);
            for i in 0..hi.len() {
                if (nmask[i] & pm) == 0 {
                    let idx = ((pext64_fallback(hi[i], bm_hi) << lb)
                        | pext64_fallback(lo[i], bm_lo)) as usize;
                    h[idx] += 1;
                }
            }
        }
        *slot = h;
    }
}

pub fn count_order2_slice(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    wide: bool,
    any_n: bool,
    shapes: &[Shape2],
    out: &mut [[u32; 16]],
) {
    #[cfg(target_arch = "x86_64")]
    {
        if cpu_has_bmi2() {
            unsafe {
                if !wide && !any_n {
                    count_order2_narrow_non_bmi2(hi, shapes, out);
                } else {
                    count_order2_general_bmi2(hi, lo, nmask, wide, any_n, shapes, out);
                }
            }
            return;
        }
    }
    count_order2_fallback(hi, lo, nmask, wide, any_n, shapes, out);
}

pub fn count_order2_subset(buf: &SubsetBuf, shapes: &[Shape2], out: &mut [[u32; 16]]) {
    count_order2_slice(&buf.hi, &buf.lo, &buf.nmask, buf.wide, buf.any_n, shapes, out);
}

pub fn count_order2_bank(bank: &SeqBank, shapes: &[Shape2], out: &mut [[u32; 16]]) {
    count_order2_slice(&bank.hi, &bank.lo, &bank.nmask, bank.wide, bank.any_n, shapes, out);
}

// ================================ Order 3 ================================

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn count_order3_narrow_non_bmi2(codes: &[u64], shapes: &[Shape3], out: &mut [[u32; 64]]) {
    use core::arch::x86_64::_pext_u64;
    let mut s = 0usize;
    let n_sh = shapes.len();
    while s + 4 <= n_sh {
        let bm0 = shapes[s].bm_hi;
        let bm1 = shapes[s + 1].bm_hi;
        let bm2 = shapes[s + 2].bm_hi;
        let bm3 = shapes[s + 3].bm_hi;
        let mut h0 = [0u32; 64];
        let mut h1 = [0u32; 64];
        let mut h2 = [0u32; 64];
        let mut h3 = [0u32; 64];
        for &c in codes {
            h0[_pext_u64(c, bm0) as usize] += 1;
            h1[_pext_u64(c, bm1) as usize] += 1;
            h2[_pext_u64(c, bm2) as usize] += 1;
            h3[_pext_u64(c, bm3) as usize] += 1;
        }
        out[s] = h0;
        out[s + 1] = h1;
        out[s + 2] = h2;
        out[s + 3] = h3;
        s += 4;
    }
    while s < n_sh {
        let bm = shapes[s].bm_hi;
        let mut h = [0u32; 64];
        for &c in codes {
            h[_pext_u64(c, bm) as usize] += 1;
        }
        out[s] = h;
        s += 1;
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn count_order3_general_bmi2(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    wide: bool,
    any_n: bool,
    shapes: &[Shape3],
    out: &mut [[u32; 64]],
) {
    use core::arch::x86_64::_pext_u64;
    for (sh, slot) in shapes.iter().zip(out.iter_mut()) {
        let mut h = [0u32; 64];
        if !wide {
            let (bm, pm) = (sh.bm_hi, sh.pm);
            for (&c, &nm) in hi.iter().zip(nmask.iter()) {
                if (nm & pm) == 0 {
                    h[_pext_u64(c, bm) as usize] += 1;
                }
            }
        } else if !any_n {
            let (bm_hi, bm_lo, lb) = (sh.bm_hi, sh.bm_lo, sh.lo_bits);
            for (&ch, &cl) in hi.iter().zip(lo.iter()) {
                let idx = ((_pext_u64(ch, bm_hi) << lb) | _pext_u64(cl, bm_lo)) as usize;
                h[idx] += 1;
            }
        } else {
            let (bm_hi, bm_lo, lb, pm) = (sh.bm_hi, sh.bm_lo, sh.lo_bits, sh.pm);
            for i in 0..hi.len() {
                if (nmask[i] & pm) == 0 {
                    let idx = ((_pext_u64(hi[i], bm_hi) << lb) | _pext_u64(lo[i], bm_lo)) as usize;
                    h[idx] += 1;
                }
            }
        }
        *slot = h;
    }
}

fn count_order3_fallback(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    wide: bool,
    any_n: bool,
    shapes: &[Shape3],
    out: &mut [[u32; 64]],
) {
    for (sh, slot) in shapes.iter().zip(out.iter_mut()) {
        let mut h = [0u32; 64];
        if !wide && !any_n {
            let bm = sh.bm_hi;
            for &c in hi {
                h[pext64_fallback(c, bm) as usize] += 1;
            }
        } else if !wide {
            let (bm, pm) = (sh.bm_hi, sh.pm);
            for (&c, &nm) in hi.iter().zip(nmask.iter()) {
                if (nm & pm) == 0 {
                    h[pext64_fallback(c, bm) as usize] += 1;
                }
            }
        } else if !any_n {
            let (bm_hi, bm_lo, lb) = (sh.bm_hi, sh.bm_lo, sh.lo_bits);
            for (&ch, &cl) in hi.iter().zip(lo.iter()) {
                let idx = ((pext64_fallback(ch, bm_hi) << lb) | pext64_fallback(cl, bm_lo)) as usize;
                h[idx] += 1;
            }
        } else {
            let (bm_hi, bm_lo, lb, pm) = (sh.bm_hi, sh.bm_lo, sh.lo_bits, sh.pm);
            for i in 0..hi.len() {
                if (nmask[i] & pm) == 0 {
                    let idx = ((pext64_fallback(hi[i], bm_hi) << lb)
                        | pext64_fallback(lo[i], bm_lo)) as usize;
                    h[idx] += 1;
                }
            }
        }
        *slot = h;
    }
}

pub fn count_order3_slice(
    hi: &[u64],
    lo: &[u64],
    nmask: &[u64],
    wide: bool,
    any_n: bool,
    shapes: &[Shape3],
    out: &mut [[u32; 64]],
) {
    #[cfg(target_arch = "x86_64")]
    {
        if cpu_has_bmi2() {
            unsafe {
                if !wide && !any_n {
                    count_order3_narrow_non_bmi2(hi, shapes, out);
                } else {
                    count_order3_general_bmi2(hi, lo, nmask, wide, any_n, shapes, out);
                }
            }
            return;
        }
    }
    count_order3_fallback(hi, lo, nmask, wide, any_n, shapes, out);
}

pub fn count_order3_subset(buf: &SubsetBuf, shapes: &[Shape3], out: &mut [[u32; 64]]) {
    count_order3_slice(&buf.hi, &buf.lo, &buf.nmask, buf.wide, buf.any_n, shapes, out);
}

pub fn count_order3_bank(bank: &SeqBank, shapes: &[Shape3], out: &mut [[u32; 64]]) {
    count_order3_slice(&bank.hi, &bank.lo, &bank.nmask, bank.wide, bank.any_n, shapes, out);
}

// ================================ Continuous Weighted Sums ================================

pub fn sum_y_order1(
    bank: &SeqBank,
    y: &[f64],
    y2_global: f64,
    out_sy: &mut [[f64; 4]],
    out_y2: &mut [f64],
) {
    for slot in out_sy.iter_mut() {
        *slot = [0.0; 4];
    }
    if !bank.any_n {
        for v in out_y2.iter_mut() {
            *v = y2_global;
        }
        let lim_hi = bank.len.min(32);
        for (i, &c) in bank.hi.iter().enumerate() {
            let yi = y[i];
            for p in 0..lim_hi {
                let b = ((c >> (2 * (31 - p))) & 3) as usize;
                out_sy[p][b] += yi;
            }
        }
        if bank.len > 32 {
            for (i, &c) in bank.lo.iter().enumerate() {
                let yi = y[i];
                for p in 32..bank.len {
                    let b = ((c >> (2 * (63 - p))) & 3) as usize;
                    out_sy[p][b] += yi;
                }
            }
        }
    } else {
        for v in out_y2.iter_mut() {
            *v = 0.0;
        }
        let lim_hi = bank.len.min(32);
        for (i, &c) in bank.hi.iter().enumerate() {
            let yi = y[i];
            let y2i = yi * yi;
            let nm = bank.nmask[i];
            for p in 0..lim_hi {
                if (nm & (1u64 << p)) == 0 {
                    let b = ((c >> (2 * (31 - p))) & 3) as usize;
                    out_sy[p][b] += yi;
                    out_y2[p] += y2i;
                }
            }
        }
        if bank.len > 32 {
            for (i, &c) in bank.lo.iter().enumerate() {
                let yi = y[i];
                let y2i = yi * yi;
                let nm = bank.nmask[i];
                for p in 32..bank.len {
                    if (nm & (1u64 << p)) == 0 {
                        let b = ((c >> (2 * (63 - p))) & 3) as usize;
                        out_sy[p][b] += yi;
                        out_y2[p] += y2i;
                    }
                }
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn sum_y_order2_narrow_non_bmi2(
    codes: &[u64],
    y: &[f64],
    shapes: &[Shape2],
    out_sy: &mut [[f64; 16]],
) {
    use core::arch::x86_64::_pext_u64;
    let mut s = 0usize;
    let n_sh = shapes.len();
    while s + 4 <= n_sh {
        let bm0 = shapes[s].bm_hi;
        let bm1 = shapes[s + 1].bm_hi;
        let bm2 = shapes[s + 2].bm_hi;
        let bm3 = shapes[s + 3].bm_hi;
        let mut h0 = [0.0f64; 16];
        let mut h1 = [0.0f64; 16];
        let mut h2 = [0.0f64; 16];
        let mut h3 = [0.0f64; 16];
        for (&c, &yi) in codes.iter().zip(y.iter()) {
            h0[_pext_u64(c, bm0) as usize] += yi;
            h1[_pext_u64(c, bm1) as usize] += yi;
            h2[_pext_u64(c, bm2) as usize] += yi;
            h3[_pext_u64(c, bm3) as usize] += yi;
        }
        out_sy[s] = h0;
        out_sy[s + 1] = h1;
        out_sy[s + 2] = h2;
        out_sy[s + 3] = h3;
        s += 4;
    }
    while s < n_sh {
        let bm = shapes[s].bm_hi;
        let mut h = [0.0f64; 16];
        for (&c, &yi) in codes.iter().zip(y.iter()) {
            h[_pext_u64(c, bm) as usize] += yi;
        }
        out_sy[s] = h;
        s += 1;
    }
}

pub fn sum_y_order2(
    bank: &SeqBank,
    y: &[f64],
    y2_global: f64,
    shapes: &[Shape2],
    out_sy: &mut [[f64; 16]],
    out_y2: &mut [f64],
) {
    if !bank.any_n {
        for v in out_y2.iter_mut() {
            *v = y2_global;
        }
        #[cfg(target_arch = "x86_64")]
        {
            if !bank.wide && cpu_has_bmi2() {
                unsafe {
                    sum_y_order2_narrow_non_bmi2(&bank.hi, y, shapes, out_sy);
                }
                return;
            }
        }
        for (sh, slot) in shapes.iter().zip(out_sy.iter_mut()) {
            let mut h = [0.0f64; 16];
            if !bank.wide {
                let bm = sh.bm_hi;
                for (&c, &yi) in bank.hi.iter().zip(y.iter()) {
                    h[pext64_fallback(c, bm) as usize] += yi;
                }
            } else {
                let (bm_hi, bm_lo, lb) = (sh.bm_hi, sh.bm_lo, sh.lo_bits);
                for i in 0..bank.hi.len() {
                    let idx = ((pext64_fallback(bank.hi[i], bm_hi) << lb)
                        | pext64_fallback(bank.lo[i], bm_lo)) as usize;
                    h[idx] += y[i];
                }
            }
            *slot = h;
        }
    } else {
        for (idx_sh, sh) in shapes.iter().enumerate() {
            let mut h = [0.0f64; 16];
            let mut y2s = 0.0f64;
            let (bm_hi, bm_lo, lb, pm) = (sh.bm_hi, sh.bm_lo, sh.lo_bits, sh.pm);
            for i in 0..bank.hi.len() {
                if (bank.nmask[i] & pm) == 0 {
                    let cell = if !bank.wide {
                        pext64_fallback(bank.hi[i], bm_hi) as usize
                    } else {
                        ((pext64_fallback(bank.hi[i], bm_hi) << lb)
                            | pext64_fallback(bank.lo[i], bm_lo)) as usize
                    };
                    let yi = y[i];
                    h[cell] += yi;
                    y2s += yi * yi;
                }
            }
            out_sy[idx_sh] = h;
            out_y2[idx_sh] = y2s;
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "bmi2")]
unsafe fn sum_y_order3_narrow_non_bmi2(
    codes: &[u64],
    y: &[f64],
    shapes: &[Shape3],
    out_sy: &mut [[f64; 64]],
) {
    use core::arch::x86_64::_pext_u64;
    let mut s = 0usize;
    let n_sh = shapes.len();
    while s + 4 <= n_sh {
        let bm0 = shapes[s].bm_hi;
        let bm1 = shapes[s + 1].bm_hi;
        let bm2 = shapes[s + 2].bm_hi;
        let bm3 = shapes[s + 3].bm_hi;
        let mut h0 = [0.0f64; 64];
        let mut h1 = [0.0f64; 64];
        let mut h2 = [0.0f64; 64];
        let mut h3 = [0.0f64; 64];
        for (&c, &yi) in codes.iter().zip(y.iter()) {
            h0[_pext_u64(c, bm0) as usize] += yi;
            h1[_pext_u64(c, bm1) as usize] += yi;
            h2[_pext_u64(c, bm2) as usize] += yi;
            h3[_pext_u64(c, bm3) as usize] += yi;
        }
        out_sy[s] = h0;
        out_sy[s + 1] = h1;
        out_sy[s + 2] = h2;
        out_sy[s + 3] = h3;
        s += 4;
    }
    while s < n_sh {
        let bm = shapes[s].bm_hi;
        let mut h = [0.0f64; 64];
        for (&c, &yi) in codes.iter().zip(y.iter()) {
            h[_pext_u64(c, bm) as usize] += yi;
        }
        out_sy[s] = h;
        s += 1;
    }
}

pub fn sum_y_order3(
    bank: &SeqBank,
    y: &[f64],
    y2_global: f64,
    shapes: &[Shape3],
    out_sy: &mut [[f64; 64]],
    out_y2: &mut [f64],
) {
    if !bank.any_n {
        for v in out_y2.iter_mut() {
            *v = y2_global;
        }
        #[cfg(target_arch = "x86_64")]
        {
            if !bank.wide && cpu_has_bmi2() {
                unsafe {
                    sum_y_order3_narrow_non_bmi2(&bank.hi, y, shapes, out_sy);
                }
                return;
            }
        }
        for (sh, slot) in shapes.iter().zip(out_sy.iter_mut()) {
            let mut h = [0.0f64; 64];
            if !bank.wide {
                let bm = sh.bm_hi;
                for (&c, &yi) in bank.hi.iter().zip(y.iter()) {
                    h[pext64_fallback(c, bm) as usize] += yi;
                }
            } else {
                let (bm_hi, bm_lo, lb) = (sh.bm_hi, sh.bm_lo, sh.lo_bits);
                for i in 0..bank.hi.len() {
                    let idx = ((pext64_fallback(bank.hi[i], bm_hi) << lb)
                        | pext64_fallback(bank.lo[i], bm_lo)) as usize;
                    h[idx] += y[i];
                }
            }
            *slot = h;
        }
    } else {
        for (idx_sh, sh) in shapes.iter().enumerate() {
            let mut h = [0.0f64; 64];
            let mut y2s = 0.0f64;
            let (bm_hi, bm_lo, lb, pm) = (sh.bm_hi, sh.bm_lo, sh.lo_bits, sh.pm);
            for i in 0..bank.hi.len() {
                if (bank.nmask[i] & pm) == 0 {
                    let cell = if !bank.wide {
                        pext64_fallback(bank.hi[i], bm_hi) as usize
                    } else {
                        ((pext64_fallback(bank.hi[i], bm_hi) << lb)
                            | pext64_fallback(bank.lo[i], bm_lo)) as usize
                    };
                    let yi = y[i];
                    h[cell] += yi;
                    y2s += yi * yi;
                }
            }
            out_sy[idx_sh] = h;
            out_y2[idx_sh] = y2s;
        }
    }
}
