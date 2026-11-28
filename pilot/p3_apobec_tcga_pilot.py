"""P3 Biological Pilot: Real TCGA-BLCA (APOBEC-enriched) somatic mutations on hg38.

Downloads top 80 open-access hg38 Masked Somatic Mutation MAFs for TCGA-BLCA in parallel
(fast individual file fetches instead of GDC's slow bulk tarball bundler), extracts
C>T/C>G (and RC G>A/G>C) SNVs, builds exact +-250 bp locally trinucleotide-matched
unmutated C controls on hg38, runs an exonic locally matched NULL check, and runs
WEFT order-1 and order-2 (+-12 bp, 276 pairs, R=1000) to test de novo APOBEC3A hairpin recovery!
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
from weft_pilot import pair_indices, run_discrete_weft

HG38 = "/home/oliver/data/chip/_downloads/hg38.fa.gz"
OUT_DIR = "/home/oliver/code/WEFT/data/pilot/tcga_blca"
W = 12  # +-12 bp -> L=24 flanking bases, 276 order-2 pairs

LUT = np.full(256, 4, dtype=np.uint8)
for _i, _ch in enumerate(b"ACGTacgt"):
    LUT[_ch] = _i % 4


def fetch_one_maf(fid: str, maf_dir: str) -> str | None:
    dst = os.path.join(maf_dir, f"{fid}.maf.gz")
    if os.path.exists(dst) and os.path.getsize(dst) > 1000:
        return dst
    tmp = dst + ".tmp"
    url = f"https://api.gdc.cancer.gov/data/{fid}"
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp, open(tmp, "wb") as out:
                out.write(resp.read())
            # Verify valid gzip before renaming
            with gzip.open(tmp, "rb") as gz:
                gz.read(64)
            os.replace(tmp, dst)
            return dst
        except Exception:
            if os.path.exists(tmp):
                os.remove(tmp)
            time.sleep(1.0 * (attempt + 1))
    return None


def download_tcga_mafs(project: str = "TCGA-BLCA", max_files: int = 80) -> str:
    os.makedirs(OUT_DIR, exist_ok=True)
    # Remove any partial bulk tarball from earlier attempt
    old_tar = os.path.join(OUT_DIR, f"{project}_mafs.tar.gz")
    if os.path.exists(old_tar):
        os.remove(old_tar)

    cache_tsv = os.path.join(OUT_DIR, f"{project}_snvs.tsv.gz")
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
    print(f"Fetching {len(ids)} open-access {project} hg38 MAFs ({tot_mb:.1f} MB) with 6 workers...", flush=True)

    maf_dir = os.path.join(OUT_DIR, "mafs")
    os.makedirs(maf_dir, exist_ok=True)
    paths = []
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        for p in ex.map(lambda fid: fetch_one_maf(fid, maf_dir), ids):
            if p is not None:
                paths.append(p)
    print(f"Downloaded {len(paths)}/{len(ids)} MAFs in {time.time()-t0:.1f}s; parsing SNVs...", flush=True)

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
                        ic = header["Chromosome"]
                        ip = header["Start_Position"]
                        ir = header["Reference_Allele"]
                        ia = header["Tumor_Seq_Allele2"]
                        it = header["Variant_Type"]
                        isamp = header["Tumor_Sample_Barcode"]
                        continue
                    if len(cols) <= max(ic, ip, ir, ia, it, isamp):
                        continue
                    if cols[it] != "SNP":
                        continue
                    ref, alt = cols[ir], cols[ia]
                    if ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                        continue
                    out.write(f"{cols[isamp]}\t{cols[ic]}\t{cols[ip]}\t{ref}\t{alt}\n")
                    n_snv += 1
    print(f"Parsed {n_snv:,} SNVs into {cache_tsv} ({time.time()-t0:.1f}s)", flush=True)
    return cache_tsv


def load_hg38_chroms(path: str, needed: set[str]) -> dict[str, np.ndarray]:
    t0 = time.time()
    chroms: dict[str, np.ndarray] = {}
    cur_name = None
    chunks = []
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cur_name is not None and cur_name in needed:
                    raw = b"".join(chunks)
                    chroms[cur_name] = LUT[np.frombuffer(raw, dtype=np.uint8)]
                cur_name = line[1:].split()[0]
                chunks = []
                if len(chroms) == len(needed):
                    break
                continue
            if cur_name in needed:
                chunks.append(line.strip().encode("ascii"))
    if cur_name is not None and cur_name in needed and cur_name not in chroms:
        raw = b"".join(chunks)
        chroms[cur_name] = LUT[np.frombuffer(raw, dtype=np.uint8)]
    print(f"Loaded {len(chroms)} hg38 chromosomes in {time.time()-t0:.1f}s", flush=True)
    return chroms


def report_scan(title: str, res: dict, offsets: list[int], ii: np.ndarray, jj: np.ndarray):
    print(f"\n=== {title} ===", flush=True)
    print(f"Bulk lambda_2 = {res['lam_2']:.3f}", flush=True)
    sig1 = sorted(
        [(float(res["g2_1"][k]), float(res["p_adj_1"][k]), offsets[k]) for k in range(len(offsets)) if res["p_adj_1"][k] <= 0.05],
        reverse=True,
    )
    print(f"Order-1 significant positions ({len(sig1)}/{len(offsets)}):", flush=True)
    for g2, pa, o in sig1[:8]:
        print(f"  offset {o:+3d}: G2={g2:7.1f}  p_adj={pa:.2e}", flush=True)

    sig2 = sorted(
        [(float(res["g2_2"][p]), float(res["p_adj_2"][p]), float(res["kl_2"][p]), offsets[ii[p]], offsets[jj[p]], p)
         for p in range(len(ii)) if res["p_adj_2"][p] <= 0.05],
        reverse=True,
    )
    print(f"Order-2 significant pairs ({len(sig2)}/{len(ii)}):", flush=True)
    for g2, pa, kl2, o1, o2, p in sig2[:15]:
        lor = res["lor_2"][p]
        wc = float(np.mean([lor[0, 3], lor[1, 2], lor[2, 1], lor[3, 0]]))
        non_wc = float(np.mean([lor[a, b] for a in range(4) for b in range(4) if a + b != 3]))
        print(f"  ({o1:+3d}, {o2:+3d}) [sum={o1+o2:+3d}]: G2={g2:7.1f}  p_adj={pa:.2e}  KL2={kl2:.5f}  WC_LOR={wc:+.3f} vs nonWC={non_wc:+.3f}", flush=True)

    if sig2:
        top_p = sig2[0][5]
        o1, o2 = sig2[0][3], sig2[0][4]
        print(f"4x4 double-centred log-OR matrix for top pair ({o1:+d}, {o2:+d}) [rows=A,C,G,T at {o1:+d}; cols=A,C,G,T at {o2:+d}]:", flush=True)
        lor = res["lor_2"][top_p]
        print("       A       C       G       T", flush=True)
        for a, bch in enumerate("ACGT"):
            print(f"  {bch}  " + "  ".join(f"{lor[a, b]:+6.3f}" for b in range(4)), flush=True)


def main():
    snv_path = download_tcga_mafs("TCGA-BLCA", max_files=80)
    snvs = []
    needed = set()
    with gzip.open(snv_path, "rt") as f:
        next(f)
        for line in f:
            samp, chrom, pos_s, ref, alt = line.rstrip("\n").split("\t")
            if chrom not in {f"chr{i}" for i in range(1, 23)} | {"chrX"}:
                continue
            if (ref == "C" and alt in ("T", "G")) or (ref == "G" and alt in ("A", "C")):
                snvs.append((samp, chrom, int(pos_s) - 1, ref, alt))
                needed.add(chrom)
    print(f"Total C>T/C>G (incl RC G>A/G>C) SNVs: {len(snvs):,}", flush=True)

    chroms = load_hg38_chroms(HG38, needed)
    rel = np.array(list(range(-W, 0)) + list(range(1, W + 1)), dtype=np.intp)
    offsets = list(range(-W, 0)) + list(range(1, W + 1))
    ii, jj = pair_indices(2 * W)

    samp_tot = defaultdict(int)
    samp_tpc = defaultdict(int)
    mut_pos_by_chr = defaultdict(set)
    valid_snvs = []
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
        mut_pos_by_chr[chrom].add(pos)
        valid_snvs.append((samp, chrom, pos, ref, win, tri))

    apobec_samps = {s for s, tot in samp_tot.items() if tot >= 150 and (samp_tpc[s] / tot) >= 0.45}
    print(f"Valid hg38 SNVs: {len(valid_snvs):,}; APOBEC-high tumors (>=45% TpC): {len(apobec_samps)}/{len(samp_tot)}", flush=True)

    rng = np.random.default_rng(2026)
    X_fg, X_bg = [], []
    X_null_a, X_null_b = [], []
    X_fg_tpc, X_bg_tpc = [], []

    seen_loci = set()
    for samp, chrom, pos, ref, win, tri in valid_snvs:
        if samp not in apobec_samps:
            continue
        locus_key = (chrom, pos)
        if locus_key in seen_loci:
            continue
        seen_loci.add(locus_key)

        arr = chroms[chrom]
        mut_set = mut_pos_by_chr[chrom]
        lo, hi = pos - 250, pos + 250
        sub = arr[lo : hi + 1]
        local_cands = []
        # Fast vectorized search for C/G matching exact trinucleotide in +-250 bp
        inner = sub[W : len(sub) - W]
        for target_b, is_rc in ((1, False), (2, True)):
            idxs = np.flatnonzero(inner == target_b) + W
            for off_p in idxs:
                gpos = lo + int(off_p)
                if abs(gpos - pos) < 32 or gpos in mut_set:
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

        if len(local_cands) < 4:
            continue
        rng.shuffle(local_cands)
        chosen = local_cands[:4]
        X_fg.append(win)
        X_bg.extend(chosen)
        X_null_a.append(chosen[0])
        X_null_b.extend(chosen[1:])
        if win[W - 1] == 3:  # Specifically TpC mutations (canonical APOBEC3A substrate!)
            X_fg_tpc.append(win)
            X_bg_tpc.extend(chosen)

    X_fg = np.asarray(X_fg, dtype=np.uint8)
    X_bg = np.asarray(X_bg, dtype=np.uint8)
    X_fg_tpc = np.asarray(X_fg_tpc, dtype=np.uint8)
    X_bg_tpc = np.asarray(X_bg_tpc, dtype=np.uint8)
    print(f"Matched unique APOBEC-high loci: all C={len(X_fg):,} (1:4 bg={len(X_bg):,}); TpC-only={len(X_fg_tpc):,}", flush=True)

    # (a) Exonic locally matched NULL check
    t0 = time.time()
    X_null = np.vstack([np.asarray(X_null_a, dtype=np.uint8), np.asarray(X_null_b, dtype=np.uint8)])
    is_fg_null = np.zeros(len(X_null), dtype=bool)
    is_fg_null[: len(X_null_a)] = True
    tri_null = X_null[:, W - 1].astype(np.int32) * 4 + X_null[:, W].astype(np.int32)
    res_null = run_discrete_weft(X_null, is_fg_null, strata=tri_null, n_perm=500, seed=501)
    print(f"\n[EXONIC NULL CHECK] ({time.time()-t0:.2f}s, R=500): sig_o1={(res_null['p_adj_1']<=0.05).sum()}, sig_o2={(res_null['p_adj_2']<=0.05).sum()}, lam2={res_null['lam_2']:.3f}, max_G2={res_null['g2_2'].max():.1f}", flush=True)

    # (b) Real TCGA-BLCA APOBEC-high all C>T/G
    t1 = time.time()
    X_all = np.vstack([X_fg, X_bg])
    is_fg = np.zeros(len(X_all), dtype=bool)
    is_fg[: len(X_fg)] = True
    tri_all = X_all[:, W - 1].astype(np.int32) * 4 + X_all[:, W].astype(np.int32)
    res_all = run_discrete_weft(X_all, is_fg, strata=tri_all, n_perm=1000, seed=502)
    report_scan(f"TCGA-BLCA APOBEC-HIGH ALL C>T/G (unique loci, N_fg={len(X_fg):,}, {time.time()-t1:.2f}s, R=1000)", res_all, offsets, ii, jj)

    # (c) Real TCGA-BLCA APOBEC-high TpC-only (strictly matched on 3' base as well!)
    t2 = time.time()
    Xt = np.vstack([X_fg_tpc, X_bg_tpc])
    is_fgt = np.zeros(len(Xt), dtype=bool)
    is_fgt[: len(X_fg_tpc)] = True
    tri_t = Xt[:, W].astype(np.int32)  # exact 3' base (5' is fixed T)
    res_tpc = run_discrete_weft(Xt, is_fgt, strata=tri_t, n_perm=1000, seed=503)
    report_scan(f"TCGA-BLCA APOBEC-HIGH TpC>T/G ONLY (unique loci, N_fg={len(X_fg_tpc):,}, {time.time()-t2:.2f}s, R=1000)", res_tpc, offsets, ii, jj)


if __name__ == "__main__":
    main()
