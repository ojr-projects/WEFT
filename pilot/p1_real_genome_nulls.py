"""P1/P2 Real-genome hg38 null calibration and oracle-fail test for WEFT.

Uses /home/oliver/data/chip/_downloads/hg38.fa.gz (chr1).
Tests:
  A. Exchangeable locally trinucleotide-matched unmutated C sites (repeat-masked & unmasked)
  B. ORACLE FAIL: GC-selected (>52% GC bins) unmutated C sites vs random chr1 C sites (unmatched)
  C. HARD CALIBRATION: Same GC-selected (>52% GC bins) C sites vs locally trinucleotide-matched C sites from same bins
"""
import gzip
import time
import numpy as np
from weft_pilot import run_discrete_weft

HG38 = "/home/oliver/data/chip/_downloads/hg38.fa.gz"
W = 15  # +-15 bp around anchored C -> L = 30 flanking bases, 435 order-2 pairs
LUT_UPPER = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGT"):
    LUT_UPPER[ch] = i
LUT_ANY = np.full(256, 4, dtype=np.uint8)
for i, ch in enumerate(b"ACGTacgt"):
    LUT_ANY[ch] = i % 4


def load_chr(path: str, chrom: str = "chr1", max_bp: int = 80_000_000) -> bytes:
    chunks = []
    tot = 0
    in_chr = False
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                if in_chr:
                    break
                if name == chrom:
                    in_chr = True
                continue
            if in_chr:
                s = line.strip()
                chunks.append(s.encode("ascii"))
                tot += len(s)
                if tot >= max_bp:
                    break
    return b"".join(chunks)[:max_bp]


def extract_c_sites(seq_bytes: bytes, mask_repeats: bool = True, bin_size: int = 2000, max_per_bin: int = 60):
    arr = np.frombuffer(seq_bytes, dtype=np.uint8)
    lut = LUT_UPPER if mask_repeats else LUT_ANY
    codes = lut[arr]
    n_bins = len(codes) // bin_size
    rng = np.random.default_rng(12345)

    X_list, tri_list, bin_list, gc_list = [], [], [], []
    rel = np.array(list(range(-W, 0)) + list(range(1, W + 1)), dtype=np.intp)

    for b in range(n_bins):
        s0 = b * bin_size
        s1 = s0 + bin_size
        sub = codes[s0:s1]
        valid_bases = sub < 4
        if valid_bases.sum() < bin_size // 2:
            continue
        gc = float(((sub == 1) | (sub == 2)).sum()) / float(valid_bases.sum())

        inner = sub[W : bin_size - W]
        pos_c = np.flatnonzero(inner == 1) + W
        pos_g = np.flatnonzero(inner == 2) + W

        cands = []
        for p in pos_c:
            win = sub[p + rel]
            if np.all(win < 4):
                cands.append((p, win, int(win[W - 1]) * 4 + int(win[W])))
        for p in pos_g:
            win = sub[p + rel]
            if np.all(win < 4):
                rc_win = (3 - win[::-1]).astype(np.uint8)
                cands.append((p, rc_win, int(rc_win[W - 1]) * 4 + int(rc_win[W])))

        if len(cands) < 10:
            continue
        rng.shuffle(cands)
        chosen = cands[:max_per_bin]
        for _, w, tri in chosen:
            X_list.append(w)
            tri_list.append(tri)
            bin_list.append(b)
            gc_list.append(gc)

    return (
        np.asarray(X_list, dtype=np.uint8),
        np.asarray(tri_list, dtype=np.int32),
        np.asarray(bin_list, dtype=np.int32),
        np.asarray(gc_list, dtype=np.float32),
    )


def eval_regime(name: str, X: np.ndarray, tri: np.ndarray, bins: np.ndarray, gc: np.ndarray, mode: str, n_reps: int = 20, n_perm: int = 400):
    t0 = time.time()
    rng = np.random.default_rng(777 + sum(ord(c) for c in name))
    fp1 = fp2 = 0
    lams = []
    max_g2s = []
    n_fg_target = 3000
    n_bg_target = 12000

    high_gc_idx = np.flatnonzero(gc >= 0.52)
    all_idx = np.arange(len(X))

    for rep in range(n_reps):
        if mode in ("matched_all", "matched_gc_hard"):
            pool_idx = all_idx if mode == "matched_all" else high_gc_idx
            strata_full = (bins // 10) * 16 + tri
            sub_idx = rng.choice(pool_idx, size=min(25000, len(pool_idx)), replace=False)
            st = strata_full[sub_idx]
            fg_sel, bg_sel, st_sel = [], [], []
            for sv in np.unique(st):
                m = sub_idx[st == sv]
                if len(m) < 5:
                    continue
                rng.shuffle(m)
                nf = max(1, len(m) // 5)
                bg_part = m[nf : nf + 4 * nf]
                fg_sel.append(m[:nf])
                bg_sel.append(bg_part)
                st_sel.append(np.full(nf + len(bg_part), sv, dtype=np.int64))
            fg_i = np.concatenate(fg_sel)
            bg_i = np.concatenate(bg_sel)
            st_i = np.concatenate(st_sel)
            idx_all = np.concatenate([fg_i, bg_i])
            is_fg = np.zeros(len(idx_all), dtype=bool)
            is_fg[: len(fg_i)] = True
            res = run_discrete_weft(X[idx_all], is_fg, strata=st_i, n_perm=n_perm, seed=2000 + rep)

        elif mode == "unmatched_gc_oracle_fail":
            fg_i = rng.choice(high_gc_idx, size=n_fg_target, replace=False)
            bg_i = rng.choice(all_idx, size=n_bg_target, replace=False)
            idx_all = np.concatenate([fg_i, bg_i])
            is_fg = np.zeros(len(idx_all), dtype=bool)
            is_fg[: len(fg_i)] = True
            res = run_discrete_weft(X[idx_all], is_fg, strata=None, n_perm=n_perm, seed=3000 + rep)

        fp1 += int(np.any(res["p_adj_1"] <= 0.05))
        fp2 += int(np.any(res["p_adj_2"] <= 0.05))
        lams.append(res["lam_2"])
        max_g2s.append(float(res["g2_2"].max()))

    dt = time.time() - t0
    print(f"{name:42s} | FWER_o1={fp1:2d}/{n_reps} ({fp1/n_reps:.2f}) | FWER_o2={fp2:2d}/{n_reps} ({fp2/n_reps:.2f}) | lam2={np.mean(lams):.3f} | med_maxG2={np.median(max_g2s):6.1f} | {dt:.1f}s")


def main():
    t0 = time.time()
    print("Loading hg38 chr1 (80 Mb)...")
    seq = load_chr(HG38, "chr1", max_bp=80_000_000)
    print(f"Loaded {len(seq):,} bp in {time.time()-t0:.1f}s")

    for masked, label in [(True, "repeat-masked"), (False, "UNMASKED")]:
        t1 = time.time()
        X, tri, bins, gc = extract_c_sites(seq, mask_repeats=masked, bin_size=2000, max_per_bin=60)
        print(f"\n=== {label}: {len(X):,} anchored C sites (high-GC >=52%: {(gc>=0.52).sum():,}) in {time.time()-t1:.1f}s ===")
        eval_regime(f"P1 matched_all ({label})", X, tri, bins, gc, "matched_all", n_reps=20, n_perm=400)
        eval_regime(f"P2a ORACLE_FAIL unmatched GC ({label})", X, tri, bins, gc, "unmatched_gc_oracle_fail", n_reps=10, n_perm=300)
        eval_regime(f"P2b matched GC-selected ({label})", X, tri, bins, gc, "matched_gc_hard", n_reps=20, n_perm=400)


if __name__ == "__main__":
    main()
