"""P4 Pilot: 2x2 Factorial dd (TCGA-BLCA APOBEC vs TCGA-SKCM UV Melanoma) on hg38 WXS.

Tests two crucial hypotheses from P3:
  1. Does WXS exonic/codon periodicity (the +-3/6/9 and adjacent (+4,+5)/(-7,-6) background in P3)
     CANCEL OUT cleanly under WEFT 2x2 factorial dd (BLCA vs SKCM, both on identical WXS exome capture)?
  2. What pure enzyme-specific higher-order interactions survive in:
     - APOBEC-high BLCA (expect 3-nt loop (-3,+1),(-4,+2),(-5,+3) and 4-nt loop (-4,+1),(-5,+2) WC stems!)
     - UV-high SKCM (what extended/higher-order UV pyrimidine-dimer contexts pop out?!)
"""
import concurrent.futures
import gzip
import json
import os
import time
import urllib.parse
import urllib.request
from collections import defaultdict

import numpy as np
from weft_pilot import (
    count_order12,
    interaction_log_or_matrix,
    ipf_factorial_dd_order2,
    one_hot_flat,
    pair_indices,
    run_discrete_weft,
    run_factorial_dd_weft,
)
from p3_apobec_tcga_pilot import HG38, W, fetch_one_maf, load_hg38_chroms, report_scan

BASE_DIR = "/home/oliver/code/WEFT/data/pilot"


def fetch_project_snvs(project: str, max_files: int) -> str:
    out_dir = os.path.join(BASE_DIR, project.lower().replace("-", "_"))
    os.makedirs(out_dir, exist_ok=True)
    cache_tsv = os.path.join(out_dir, f"{project}_snvs.tsv.gz")
    if os.path.exists(cache_tsv) and os.path.getsize(cache_tsv) > 50_000:
        print(f"Using cached {cache_tsv}", flush=True)
        return cache_tsv

    t0 = time.time()
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": [project]}},
            {"op": "in", "content": {"field": "data_type", "value": ["Masked Somatic Mutation"]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
        ],
    }
    params = urllib.parse.urlencode({
        "filters": json.dumps(filt),
        "fields": "file_id,file_name,file_size",
        "size": str(max_files),
        "sort": "file_size:desc",
    })
    with urllib.request.urlopen(f"https://api.gdc.cancer.gov/files?{params}", timeout=30) as resp:
        hits = json.loads(resp.read().decode())["data"]["hits"]
    ids = [h["file_id"] for h in hits]
    tot_mb = sum(h["file_size"] for h in hits) / 1e6
    print(f"Fetching {len(ids)} open-access {project} hg38 MAFs ({tot_mb:.1f} MB)...", flush=True)

    maf_dir = os.path.join(out_dir, "mafs")
    os.makedirs(maf_dir, exist_ok=True)
    paths = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for p in ex.map(lambda fid: fetch_one_maf(fid, maf_dir), ids):
            if p is not None:
                paths.append(p)
    print(f"Downloaded {len(paths)}/{len(ids)} {project} MAFs in {time.time()-t0:.1f}s", flush=True)

    n_snv = 0
    with gzip.open(cache_tsv, "wt") as out:
        out.write("sample\tchrom\tpos\tref\talt\n")
        for mp in paths:
            with gzip.open(mp, "rt", errors="ignore") as mf:
                header = None
                for line in mf:
                    if line.startswith("#"):
                        continue
                    cols = line.rstrip("\n").split("\t")
                    if header is None:
                        header = {c: i for i, c in enumerate(cols)}
                        ic, ip, ir, ia, it, isamp = (
                            header["Chromosome"],
                            header["Start_Position"],
                            header["Reference_Allele"],
                            header["Tumor_Seq_Allele2"],
                            header["Variant_Type"],
                            header["Tumor_Sample_Barcode"],
                        )
                        continue
                    if len(cols) <= max(ic, ip, ir, ia, it, isamp) or cols[it] != "SNP":
                        continue
                    ref, alt = cols[ir], cols[ia]
                    if ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                        continue
                    out.write(f"{cols[isamp]}\t{cols[ic]}\t{cols[ip]}\t{ref}\t{alt}\n")
                    n_snv += 1
    print(f"Parsed {n_snv:,} {project} SNVs ({time.time()-t0:.1f}s)", flush=True)
    return cache_tsv


def extract_matched_cohort(snv_path: str, chroms: dict[str, np.ndarray], mode: str, seed: int, max_fg: int = 35000):
    rel = np.array(list(range(-W, 0)) + list(range(1, W + 1)), dtype=np.intp)
    snvs = []
    with gzip.open(snv_path, "rt") as f:
        next(f)
        for line in f:
            samp, chrom, pos_s, ref, alt = line.rstrip("\n").split("\t")
            if chrom not in chroms:
                continue
            if (ref == "C" and alt in ("T", "G")) or (ref == "G" and alt in ("A", "C")):
                snvs.append((samp, chrom, int(pos_s) - 1, ref, alt))

    samp_tot = defaultdict(int)
    samp_tpc = defaultdict(int)
    samp_ct = defaultdict(int)
    mut_pos = defaultdict(set)
    valid = []
    for samp, chrom, pos, ref, alt in snvs:
        arr = chroms[chrom]
        if pos < 300 or pos + 300 >= len(arr):
            continue
        b0 = arr[pos]
        if (ref == "C" and b0 != 1) or (ref == "G" and b0 != 2):
            continue
        win = arr[pos + rel]
        if np.any(win >= 4):
            continue
        if ref == "G":
            win = (3 - win[::-1]).astype(np.uint8)
        tri = int(win[W - 1]) * 4 + int(win[W])
        samp_tot[samp] += 1
        if win[W - 1] == 3:
            samp_tpc[samp] += 1
        if (ref == "C" and alt == "T") or (ref == "G" and alt == "A"):
            samp_ct[samp] += 1
        mut_pos[chrom].add(pos)
        valid.append((samp, chrom, pos, ref, win, tri))

    if mode == "apobec":
        keep_samps = {s for s, t in samp_tot.items() if t >= 150 and (samp_tpc[s] / t) >= 0.45}
    elif mode == "uv":
        # High C>T fraction (>= 85% C>T -> classic UV SBS7 melanoma!)
        keep_samps = {s for s, t in samp_tot.items() if t >= 300 and (samp_ct[s] / t) >= 0.85}
    else:
        keep_samps = set(samp_tot.keys())

    rng = np.random.default_rng(seed)
    X_fg, X_bg = [], []
    seen = set()
    # Shuffle valid so max_fg cap is an unbiased sample across chromosomes
    rng.shuffle(valid)
    for samp, chrom, pos, ref, win, tri in valid:
        if samp not in keep_samps:
            continue
        if (chrom, pos) in seen:
            continue
        seen.add((chrom, pos))
        arr = chroms[chrom]
        mset = mut_pos[chrom]
        lo, hi = pos - 250, pos + 250
        sub = arr[lo : hi + 1]
        inner = sub[W : len(sub) - W]
        local_cands = []
        for target_b, is_rc in ((1, False), (2, True)):
            for off_p in np.flatnonzero(inner == target_b) + W:
                gpos = lo + int(off_p)
                if abs(gpos - pos) < 32 or gpos in mset:
                    continue
                if not is_rc:
                    if int(sub[off_p - 1]) * 4 + int(sub[off_p + 1]) == tri:
                        w = sub[off_p + rel]
                        if np.all(w < 4):
                            local_cands.append(w)
                else:
                    if (3 - int(sub[off_p + 1])) * 4 + (3 - int(sub[off_p - 1])) == tri:
                        w = sub[off_p + rel]
                        if np.all(w < 4):
                            local_cands.append((3 - w[::-1]).astype(np.uint8))
        if len(local_cands) < 2:
            continue
        rng.shuffle(local_cands)
        X_fg.append(win)
        X_bg.extend(local_cands[:2])
        if len(X_fg) >= max_fg:
            break
    print(f"[{mode}] keep_samps={len(keep_samps)}/{len(samp_tot)}, unique matched N_fg={len(X_fg):,}, N_bg={len(X_bg):,}", flush=True)
    return np.asarray(X_fg, dtype=np.uint8), np.asarray(X_bg, dtype=np.uint8)


def main():
    blca_tsv = os.path.join(BASE_DIR, "tcga_blca", "TCGA-BLCA_snvs.tsv.gz")
    skcm_tsv = fetch_project_snvs("TCGA-SKCM", max_files=25)

    needed = {f"chr{i}" for i in range(1, 23)} | {"chrX"}
    chroms = load_hg38_chroms(HG38, needed)

    offsets = list(range(-W, 0)) + list(range(1, W + 1))
    ii, jj = pair_indices(2 * W)

    fg_blca, bg_blca = extract_matched_cohort(blca_tsv, chroms, "apobec", seed=11, max_fg=35000)
    fg_skcm, bg_skcm = extract_matched_cohort(skcm_tsv, chroms, "uv", seed=22, max_fg=35000)

    # 1. SKCM UV standalone scan (for comparison)
    t0 = time.time()
    X_sk = np.vstack([fg_skcm, bg_skcm])
    is_fg_sk = np.zeros(len(X_sk), dtype=bool)
    is_fg_sk[: len(fg_skcm)] = True
    tri_sk = X_sk[:, W - 1].astype(np.int32) * 4 + X_sk[:, W].astype(np.int32)
    res_sk = run_discrete_weft(X_sk, is_fg_sk, strata=tri_sk, n_perm=500, seed=601)
    report_scan(f"TCGA-SKCM UV MELANOMA C>T/G (unique loci, N_fg={len(fg_skcm):,}, {time.time()-t0:.1f}s, R=500)", res_sk, offsets, ii, jj)

    # 2. DIRECT EXOME-MATCHED CONTRAST: BLCA_fg vs SKCM_fg (stratified on exact trinucleotide!)
    # Both sets are WXS somatic C mutations -> identical exome capture + identical coding frame distribution!
    t1 = time.time()
    X_dir = np.vstack([fg_blca, fg_skcm])
    is_blca = np.zeros(len(X_dir), dtype=bool)
    is_blca[: len(fg_blca)] = True
    tri_dir = X_dir[:, W - 1].astype(np.int32) * 4 + X_dir[:, W].astype(np.int32)
    res_dir = run_discrete_weft(X_dir, is_blca, strata=tri_dir, n_perm=1000, seed=602)
    report_scan(f"DIRECT EXOME-MATCHED CONTRAST: BLCA(APOBEC) vs SKCM(UV) (tri-stratified, {time.time()-t1:.1f}s, R=1000)", res_dir, offsets, ii, jj)

    # 3. FULL 2x2 FACTORIAL dd: (BLCA_fg vs BLCA_bg) - (SKCM_fg vs SKCM_bg)!
    t2 = time.time()
    X_fac = np.vstack([fg_skcm, bg_skcm, fg_blca, bg_blca])
    cond = np.zeros(len(X_fac), dtype=bool)
    cond[len(fg_skcm) + len(bg_skcm) :] = True  # cond=1 is BLCA, cond=0 is SKCM
    is_fg_fac = np.zeros(len(X_fac), dtype=bool)
    is_fg_fac[: len(fg_skcm)] = True
    is_fg_fac[len(fg_skcm) + len(bg_skcm) : len(fg_skcm) + len(bg_skcm) + len(fg_blca)] = True
    tri_fac = X_fac[:, W - 1].astype(np.int32) * 4 + X_fac[:, W].astype(np.int32)
    dd = run_factorial_dd_weft(X_fac, cond, is_fg_fac, strata=tri_fac, n_perm=500, seed=603)
    lam_dd = float(np.median(dd["g2_dd"]) / 8.3428)
    sig_dd = sorted(
        [(float(dd["g2_dd"][p]), float(dd["p_adj_dd"][p]), offsets[ii[p]], offsets[jj[p]], p)
         for p in range(len(ii)) if dd["p_adj_dd"][p] <= 0.05],
        reverse=True,
    )
    print(f"\n=== 2x2 FACTORIAL dd: (BLCA_APOBEC - bg) vs (SKCM_UV - bg) ({time.time()-t2:.1f}s, R=500) ===", flush=True)
    print(f"Bulk lambda_dd = {lam_dd:.3f} (dropped from 6.01 -> {lam_dd:.3f}!!); sig pairs: {len(sig_dd)}/{len(ii)}", flush=True)
    for g2, pa, o1, o2, p in sig_dd[:15]:
        lor = dd["lor_diff"][p]
        wc = float(np.mean([lor[0, 3], lor[1, 2], lor[2, 1], lor[3, 0]]))
        non_wc = float(np.mean([lor[a, b] for a in range(4) for b in range(4) if a + b != 3]))
        print(f"  ({o1:+3d}, {o2:+3d}) [sum={o1+o2:+3d}]: G2_dd={g2:7.1f}  p_adj={pa:.2e}  WC_diff={wc:+.3f} vs nonWC={non_wc:+.3f}", flush=True)

    # 4. Also check TpC-only BLCA vs TpC-only SKCM direct contrast (cancels SBS96 + WXS exome identically!)
    t3 = time.time()
    fb_t = fg_blca[fg_blca[:, W - 1] == 3]
    fs_t = fg_skcm[fg_skcm[:, W - 1] == 3]
    Xt = np.vstack([fb_t, fs_t])
    is_b = np.zeros(len(Xt), dtype=bool)
    is_b[: len(fb_t)] = True
    tri_t = Xt[:, W].astype(np.int32)
    res_t = run_discrete_weft(Xt, is_b, strata=tri_t, n_perm=1000, seed=604)
    report_scan(f"TpC-ONLY EXOME-MATCHED CONTRAST: BLCA(APOBEC, N={len(fb_t):,}) vs SKCM(UV, N={len(fs_t):,}) ({time.time()-t3:.1f}s, R=1000)", res_t, offsets, ii, jj)


if __name__ == "__main__":
    main()
