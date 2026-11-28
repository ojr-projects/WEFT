//! 2-bit packed anchored DNA/RNA window representation and BMI2 PEXT shape masks.
//!
//! Supports windows up to L = 64 bp:
//! - Fast path (L <= 32): single `u64` (`hi`) with position `p` stored at bits `2*(31 - p) ..= 2*(31 - p) + 1`.
//! - Wide path (33 <= L <= 64): `hi` holds positions `0..32` and `lo` holds positions `32..L`
//!   at bits `2*(63 - p) ..= 2*(63 - p) + 1`.
//!
//! Because earlier positions sit at higher bit indices, `_pext_u64` extracts cells directly
//! in row-major order: `4*a + b` for order 2 and `16*a + 4*b + c` for order 3.

#[derive(Clone, Debug)]
pub struct SeqBank {
    pub len: usize,
    pub wide: bool,
    pub any_n: bool,
    pub hi: Vec<u64>,
    pub lo: Vec<u64>,
    pub nmask: Vec<u64>,
}

#[derive(Clone, Copy, Debug)]
pub struct Shape2 {
    pub i: usize,
    pub j: usize,
    pub bm_hi: u64,
    pub bm_lo: u64,
    pub lo_bits: u32,
    pub pm: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct Shape3 {
    pub i: usize,
    pub j: usize,
    pub k: usize,
    pub bm_hi: u64,
    pub bm_lo: u64,
    pub lo_bits: u32,
    pub pm: u64,
}

#[inline(always)]
pub fn encode_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        b'T' | b't' | b'U' | b'u' => 3,
        _ => 4,
    }
}

impl SeqBank {
    pub fn new(len: usize, cap: usize) -> Self {
        assert!(len >= 1 && len <= 64, "WEFT supports window length 1..=64, got {len}");
        let wide = len > 32;
        Self {
            len,
            wide,
            any_n: false,
            hi: Vec::with_capacity(cap),
            lo: if wide { Vec::with_capacity(cap) } else { Vec::new() },
            nmask: Vec::with_capacity(cap),
        }
    }

    #[inline]
    pub fn n_seqs(&self) -> usize {
        self.hi.len()
    }

    /// Pack a raw ASCII DNA/RNA slice. If `drop_idx` is `Some(c)`, that position is skipped.
    pub fn push_bytes(&mut self, seq: &[u8], drop_idx: Option<usize>) -> Result<(), String> {
        let expected_in = self.len + usize::from(drop_idx.is_some());
        if seq.len() != expected_in {
            return Err(format!(
                "Sequence length mismatch: expected {} bytes (L={}, drop_idx={:?}), got {}",
                expected_in, self.len, drop_idx, seq.len()
            ));
        }
        let mut h: u64 = 0;
        let mut l: u64 = 0;
        let mut nm: u64 = 0;
        let mut p: usize = 0;
        for (raw_idx, &ch) in seq.iter().enumerate() {
            if Some(raw_idx) == drop_idx {
                continue;
            }
            let code = encode_base(ch);
            if code < 4 {
                if p < 32 {
                    h |= (code as u64) << (2 * (31 - p));
                } else {
                    l |= (code as u64) << (2 * (63 - p));
                }
            } else {
                nm |= 1u64 << p;
            }
            p += 1;
        }
        if nm != 0 {
            self.any_n = true;
        }
        self.hi.push(h);
        if self.wide {
            self.lo.push(l);
        }
        self.nmask.push(nm);
        Ok(())
    }

    /// Pack from integer base slice (`0=A, 1=C, 2=G, 3=T, >=4=N`), useful for unit tests.
    #[allow(dead_code)]
    pub fn from_u8_rows(rows: &[&[u8]]) -> Self {
        let len = rows.first().map(|r| r.len()).unwrap_or(0);
        let mut bank = Self::new(len, rows.len());
        for row in rows {
            assert_eq!(row.len(), len);
            let mut h = 0u64;
            let mut l = 0u64;
            let mut nm = 0u64;
            for (p, &code) in row.iter().enumerate() {
                if code < 4 {
                    if p < 32 {
                        h |= (code as u64) << (2 * (31 - p));
                    } else {
                        l |= (code as u64) << (2 * (63 - p));
                    }
                } else {
                    nm |= 1u64 << p;
                }
            }
            if nm != 0 {
                bank.any_n = true;
            }
            bank.hi.push(h);
            if bank.wide {
                bank.lo.push(l);
            }
            bank.nmask.push(nm);
        }
        bank
    }
}

#[inline(always)]
pub fn pos_mask_hi(p: usize) -> u64 {
    if p < 32 {
        3u64 << (2 * (31 - p))
    } else {
        0
    }
}

#[inline(always)]
pub fn pos_mask_lo(p: usize) -> u64 {
    if p >= 32 {
        3u64 << (2 * (63 - p))
    } else {
        0
    }
}

pub fn shapes_order2(len: usize) -> Vec<Shape2> {
    let mut out = Vec::with_capacity(len * len.saturating_sub(1) / 2);
    for i in 0..len {
        for j in (i + 1)..len {
            let bm_hi = pos_mask_hi(i) | pos_mask_hi(j);
            let bm_lo = pos_mask_lo(i) | pos_mask_lo(j);
            let lo_bits = bm_lo.count_ones();
            let pm = (1u64 << i) | (1u64 << j);
            out.push(Shape2 { i, j, bm_hi, bm_lo, lo_bits, pm });
        }
    }
    out
}

pub fn shapes_order3(len: usize) -> Vec<Shape3> {
    let cap = if len >= 3 { len * (len - 1) * (len - 2) / 6 } else { 0 };
    let mut out = Vec::with_capacity(cap);
    for i in 0..len {
        for j in (i + 1)..len {
            for k in (j + 1)..len {
                let bm_hi = pos_mask_hi(i) | pos_mask_hi(j) | pos_mask_hi(k);
                let bm_lo = pos_mask_lo(i) | pos_mask_lo(j) | pos_mask_lo(k);
                let lo_bits = bm_lo.count_ones();
                let pm = (1u64 << i) | (1u64 << j) | (1u64 << k);
                out.push(Shape3 { i, j, k, bm_hi, bm_lo, lo_bits, pm });
            }
        }
    }
    out
}

#[inline(always)]
pub fn pext64_fallback(x: u64, mut m: u64) -> u64 {
    let mut r = 0u64;
    let mut bb = 1u64;
    while m != 0 {
        let low = m & m.wrapping_neg();
        if x & low != 0 {
            r |= bb;
        }
        bb <<= 1;
        m &= m - 1;
    }
    r
}

#[inline]
pub fn cpu_has_bmi2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        std::arch::is_x86_feature_detected!("bmi2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_row_major_pext_narrow_and_wide() {
        // Test narrow L=6
        let seq = b"ACGTTA"; // 0,1,2,3,3,0
        let mut bank = SeqBank::new(6, 1);
        bank.push_bytes(seq, None).unwrap();
        let s2 = shapes_order2(6);
        for sh in s2 {
            let idx = pext64_fallback(bank.hi[0], sh.bm_hi) as usize;
            let expected = (encode_base(seq[sh.i]) as usize) * 4 + (encode_base(seq[sh.j]) as usize);
            assert_eq!(idx, expected, "narrow pair ({},{})", sh.i, sh.j);
        }
        let s3 = shapes_order3(6);
        for sh in s3 {
            let idx = pext64_fallback(bank.hi[0], sh.bm_hi) as usize;
            let expected = (encode_base(seq[sh.i]) as usize) * 16
                + (encode_base(seq[sh.j]) as usize) * 4
                + (encode_base(seq[sh.k]) as usize);
            assert_eq!(idx, expected, "narrow triple ({},{},{})", sh.i, sh.j, sh.k);
        }

        // Test wide L=40 (straddling bit 32)
        let seq40 = b"ACGTACGTACGTACGTACGTACGTACGTACGTTGCATGCA";
        let mut bank40 = SeqBank::new(40, 1);
        bank40.push_bytes(seq40, None).unwrap();
        for &(i, j) in &[(0usize, 39usize), (31, 32), (32, 39), (5, 35)] {
            let bm_hi = pos_mask_hi(i) | pos_mask_hi(j);
            let bm_lo = pos_mask_lo(i) | pos_mask_lo(j);
            let lo_bits = bm_lo.count_ones();
            let idx = ((pext64_fallback(bank40.hi[0], bm_hi) << lo_bits)
                | pext64_fallback(bank40.lo[0], bm_lo)) as usize;
            let expected = (encode_base(seq40[i]) as usize) * 4 + (encode_base(seq40[j]) as usize);
            assert_eq!(idx, expected, "wide pair ({i},{j})");
        }
        for &(i, j, k) in &[(0usize, 31usize, 32usize), (10, 33, 39), (32, 35, 39)] {
            let bm_hi = pos_mask_hi(i) | pos_mask_hi(j) | pos_mask_hi(k);
            let bm_lo = pos_mask_lo(i) | pos_mask_lo(j) | pos_mask_lo(k);
            let lo_bits = bm_lo.count_ones();
            let idx = ((pext64_fallback(bank40.hi[0], bm_hi) << lo_bits)
                | pext64_fallback(bank40.lo[0], bm_lo)) as usize;
            let expected = (encode_base(seq40[i]) as usize) * 16
                + (encode_base(seq40[j]) as usize) * 4
                + (encode_base(seq40[k]) as usize);
            assert_eq!(idx, expected, "wide triple ({i},{j},{k})");
        }
    }
}
