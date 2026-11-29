"""B1 Dataset Builder: Strictly Held-Out SpliceAI Test Chromosomes (chr7 + chr9, GENCODE v46 hg38)
for BOTH 5'SS (GT, +-20bp, L=40) and 3'SS (AG, -35..+5bp, L=40), plus BRCA2 exon 7 native flank
for Wong et al. (2018) 5'SS MPSA head-to-head MaxEntScan vs SpliceAI-10k audit.

Per Jaganathan et al. (2019, Cell), chromosomes chr1, chr3, chr5, chr7, chr9 were held out
strictly as SpliceAI's test set; chr7 + chr9 give ~15,000+ strictly out-of-sample canonical
5'SS and 3'SS with 1:3 in-gene decoy GT/AG controls.
"""
from __future__ import annotations

import gzip
import json
import re
import subprocess
import sys
import time
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "data" / "models" / "maxent"))
from maxent import load_matrix3, load_matrix5, score3, score5

GTF_GZ = REPO_ROOT / "data" / "gencode" / "gencode.v46.basic.annotation.gtf.gz"
HG38_FA = Path("/home/oliver/data/chip/_downloads/hg38.fa.gz")
OUT_DIR = REPO_ROOT / "data" / "spliceai_bench"

TEST_CHROMS = {"chr7", "chr9"}
NEEDED_CHROMS = TEST_CHROMS | {"chr13"}  # chr13 for BRCA2 exon 7
COMP_TRANS = str.maketrans("ACGTNacgtn", "TGCANtgcan")
N_DECOY_RATIO = 3
MIN_SEP_DECOY = 32
FLANK_SPLICEAI = 5000


def revcomp(s: str) -> str:
    return s[::-1].translate(COMP_TRANS)


def load_hg38_subset(target_chroms: set[str]) -> dict[str, str]:
    t0 = time.time()
    chroms: dict[str, str] = {}
    cur = None
    chunks: list[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw in proc.stdout:
        if raw.startswith(b">"):
            if cur in target_chroms:
                chroms[cur] = b"".join(chunks).decode("ascii")
            cur = raw[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in target_chroms:
            chunks.append(raw.rstrip(b"\r\n"))
    if cur in target_chroms and cur not in chroms:
        chroms[cur] = b"".join(chunks).decode("ascii")
    proc.wait()
    print(f"Loaded {sorted(chroms.keys())} from hg38.fa.gz in {time.time()-t0:.1f}s", flush=True)
    return chroms


def parse_gencode_mane() -> tuple[dict[str, dict], dict]:
    """Parse MANE_Select protein-coding transcripts on chr7, chr9 + BRCA2 on chr13."""
    t0 = time.time()
    re_tid = re.compile(r'transcript_id "([^"]+)"')
    re_gname = re.compile(r'gene_name "([^"]+)"')

    txs: dict[str, dict] = {}
    brca2_exons: list[tuple[int, int]] = []
    brca2_meta: dict = {}

    proc = subprocess.Popen(["gzip", "-dc", str(GTF_GZ)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for line in proc.stdout:
        if line.startswith("#"):
            continue
        p = line.split("\t")
        chrom = p[0]
        if chrom not in NEEDED_CHROMS:
            continue
        if p[2] != "exon":
            continue
        attr = p[8]
        if 'gene_type "protein_coding"' not in attr or 'tag "MANE_Select"' not in attr:
            continue
        m_tid = re_tid.search(attr)
        m_gn = re_gname.search(attr)
        if not m_tid or not m_gn:
            continue
        tid = m_tid.group(1)
        gname = m_gn.group(1)
        s0, e0 = int(p[3]) - 1, int(p[4])  # 0-based half-open [s0, e0)
        strand = p[6]

        if chrom == "chr13" and gname == "BRCA2":
            brca2_exons.append((s0, e0))
            brca2_meta = {"gene": gname, "tid": tid, "chrom": chrom, "strand": strand}
            continue
        if chrom not in TEST_CHROMS:
            continue
        if tid not in txs:
            txs[tid] = {"tid": tid, "gene": gname, "chrom": chrom, "strand": strand, "exons": []}
        txs[tid]["exons"].append((s0, e0))
    proc.wait()

    # Keep multi-exon transcripts with at least 2 exons
    txs = {k: v for k, v in txs.items() if len(v["exons"]) >= 2}
    for v in txs.values():
        v["exons"].sort()
    brca2_exons.sort()
    brca2_meta["exons"] = brca2_exons
    print(f"Parsed {len(txs)} multi-exon MANE_Select genes on {sorted(TEST_CHROMS)} + BRCA2 ({len(brca2_exons)} exons) in {time.time()-t0:.1f}s", flush=True)
    return txs, brca2_meta


def main() -> None:
    t0 = time.time()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    chroms = load_hg38_subset(NEEDED_CHROMS)
    txs, brca2_meta = parse_gencode_mane()
    mat5 = load_matrix5()
    mat3 = load_matrix3()

    # 1. Extract native BRCA2 exon 17 +-5000bp genomic context (hg38, + strand)
    # Wong, Kinney, and Krainer (2018, Molecular Cell) MPSA primary minigene uses BRCA2 exon 17!
    assert brca2_meta["strand"] == "+", f"Unexpected BRCA2 strand: {brca2_meta}"
    ex17_s, ex17_e = brca2_meta["exons"][16]  # 0-based index 16 = exon 17 (1-based)
    c13 = chroms["chr13"].upper()
    wt_9mer = c13[ex17_e - 3 : ex17_e + 6]
    left_flank = c13[ex17_e - 3 - 5050 : ex17_e - 3]
    right_flank = c13[ex17_e + 6 : ex17_e + 6 + 5050]
    brca2_info = {
        "gene": "BRCA2",
        "tid": brca2_meta["tid"],
        "chrom": "chr13",
        "strand": "+",
        "exon17_0based": [ex17_s, ex17_e],
        "exon17_len": ex17_e - ex17_s,
        "wt_5ss_9mer": wt_9mer,
        "wt_maxent5": round(score5(wt_9mer, matrix=mat5), 4),
        "left_flank_5050": left_flank,
        "right_flank_5050": right_flank,
    }
    (OUT_DIR / "brca2_exon17_flank.json").write_text(json.dumps(brca2_info, indent=2))
    print(f"Saved BRCA2 exon 17 native context (len={ex17_e-ex17_s}bp, WT 5'SS={wt_9mer}, MaxEnt5={brca2_info['wt_maxent5']})", flush=True)

    # 2. Build held-out chr7 + chr9 5'SS (GT, L=40) and 3'SS (AG, L=40) gene-level benchmark!
    rng = np.random.default_rng(20261129)
    gene_records = []
    rows_5ss = []
    rows_3ss = []

    for g_idx, (tid, info) in enumerate(sorted(txs.items())):
        ch = info["chrom"]
        strand = info["strand"]
        exons = info["exons"]
        seq_chr = chroms[ch]
        chr_len = len(seq_chr)

        tx_start = exons[0][0]
        tx_end = exons[-1][1]
        if tx_start < FLANK_SPLICEAI + 50 or tx_end > chr_len - FLANK_SPLICEAI - 50:
            continue
        tx_len = tx_end - tx_start
        if tx_len > 1_200_000:  # skip giant >1.2Mb genes to keep GPU chunking compact
            continue

        # Extract pre-mRNA oriented 5'->3' on transcribed strand (keeping case for repeat check)
        raw_tx = seq_chr[tx_start:tx_end]
        if strand == "-":
            tx_seq = revcomp(raw_tx)
        else:
            tx_seq = raw_tx
        tx_upper = tx_seq.upper()

        # Map exon intervals to 5'->3' 0-based coordinates inside tx_seq
        if strand == "+":
            ex_rel = [(s - tx_start, e - tx_start) for s, e in exons]
        else:
            ex_rel = sorted([(tx_end - e, tx_end - s) for s, e in exons])

        # Annotated internal splice sites (0-based in tx_seq):
        # - 5'SS (donor): last exonic base `d = e - 1` of exons 0..n-2; intronic dinucleotide is tx_upper[d+1 : d+3] == "GT"
        #   Note: In SpliceAI, donor probability is predicted at `d = e - 1` (last base of exon)!
        # - 3'SS (acceptor): first exonic base `a = s` of exons 1..n-1; intronic dinucleotide is tx_upper[a-2 : a] == "AG"
        #   Note: In SpliceAI, acceptor probability is predicted at `a = s` (first base of exon)!
        pos_donors = []
        pos_acceptors = []
        all_ss = set()
        for ei, (es, ee) in enumerate(ex_rel):
            if ei < len(ex_rel) - 1:
                d = ee - 1
                all_ss.add(d)
                if 25 <= d <= tx_len - 25 and tx_upper[d + 1 : d + 3] == "GT":
                    # Check 40-bp window [-20..-1 (d-19..d) + +1..+20 (d+1..d+20)] has only ACGT (no N)
                    w40 = tx_upper[d - 19 : d + 21]
                    if len(w40) == 40 and set(w40) <= {"A", "C", "G", "T"}:
                        pos_donors.append(d)
            if ei > 0:
                a = es
                all_ss.add(a)
                if 40 <= a <= tx_len - 15 and tx_upper[a - 2 : a] == "AG":
                    # 40-bp window [-35..-1 (a-35..a-1) + +1..+5 (a..a+4)]
                    w40 = tx_upper[a - 35 : a + 5]
                    if len(w40) == 40 and set(w40) <= {"A", "C", "G", "T"}:
                        pos_acceptors.append(a)

        if not pos_donors and not pos_acceptors:
            continue

        # Mask within +-MIN_SEP_DECOY of any annotated splice site
        near_ss = np.zeros(tx_len, dtype=bool)
        for ss in all_ss:
            lo = max(0, ss - MIN_SEP_DECOY)
            hi = min(tx_len, ss + MIN_SEP_DECOY + 1)
            near_ss[lo:hi] = True

        # Vectorized in-gene decoy GT (donor) & AG (acceptor) search (upper ACGT only, outside near_ss)
        arr_u8 = np.frombuffer(tx_upper.encode("ascii"), dtype=np.uint8)
        is_acgt = (arr_u8 == ord("A")) | (arr_u8 == ord("C")) | (arr_u8 == ord("G")) | (arr_u8 == ord("T"))
        cs = np.empty(tx_len + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(is_acgt, out=cs[1:])

        # Candidate decoy donors: d where arr[d+1]=='G' and arr[d+2]=='T' and [d-19..d+21] all ACGT
        decoy_donors = []
        if pos_donors:
            cand_d = np.flatnonzero((arr_u8[1:-1] == ord("G")) & (arr_u8[2:] == ord("T")))  # index d = match_idx
            cand_d = cand_d[(cand_d >= 25) & (cand_d <= tx_len - 25)]
            cand_d = cand_d[~near_ss[cand_d]]
            cand_d = cand_d[(cs[cand_d + 21] - cs[cand_d - 19]) == 40]
            n_need = min(len(cand_d), N_DECOY_RATIO * len(pos_donors))
            if n_need > 0:
                picks = rng.choice(len(cand_d), size=n_need, replace=False)
                picks.sort()
                decoy_donors = [int(cand_d[k]) for k in picks]

        # Candidate decoy acceptors: a where arr[a-2]=='A' and arr[a-1]=='G' and [a-35..a+5] all ACGT
        decoy_acceptors = []
        if pos_acceptors:
            cand_a = np.flatnonzero((arr_u8[:-2] == ord("A")) & (arr_u8[1:-1] == ord("G"))) + 2
            cand_a = cand_a[(cand_a >= 40) & (cand_a <= tx_len - 15)]
            cand_a = cand_a[~near_ss[cand_a]]
            cand_a = cand_a[(cs[cand_a + 5] - cs[cand_a - 35]) == 40]
            n_need = min(len(cand_a), N_DECOY_RATIO * len(pos_acceptors))
            if n_need > 0:
                picks = rng.choice(len(cand_a), size=n_need, replace=False)
                picks.sort()
                decoy_acceptors = [int(cand_a[k]) for k in picks]

        gene_id = len(gene_records)
        gene_records.append({
            "gene_idx": gene_id, "tid": tid, "gene": info["gene"], "chrom": ch, "strand": strand,
            "tx_start": tx_start, "tx_end": tx_end, "tx_len": tx_len,
            "donor_pos": pos_donors + decoy_donors,
            "acceptor_pos": pos_acceptors + decoy_acceptors,
        })

        for lbl, plist in ((1, pos_donors), (0, decoy_donors)):
            for d in plist:
                # 40-bp window: [-20..-1] = tx_upper[d-19 : d+1], [+1..+20] = tx_upper[d+1 : d+21]
                # Wait: MaxEntScan 5'SS 9-mer is [-3..-1] + [+1..+6] = tx_upper[d-2 : d+7]!
                w40 = tx_upper[d - 19 : d + 21]
                m9 = tx_upper[d - 2 : d + 7]
                me5 = score5(m9, matrix=mat5)
                rows_5ss.append({
                    "gene_idx": gene_id, "gene": info["gene"], "chrom": ch, "strand": strand,
                    "rel_pos": d, "y": lbl, "seq40": w40, "maxent5": round(me5, 5),
                })

        for lbl, plist in ((1, pos_acceptors), (0, decoy_acceptors)):
            for a in plist:
                # 40-bp window: [-35..-1] = tx_upper[a-35 : a], [+1..+5] = tx_upper[a : a+5]
                # MaxEntScan 3'SS 23-mer is [-20..-1] + [+1..+3] = tx_upper[a-20 : a+3]!
                w40 = tx_upper[a - 35 : a + 5]
                m23 = tx_upper[a - 20 : a + 3]
                me3 = score3(m23, matrix=mat3)
                rows_3ss.append({
                    "gene_idx": gene_id, "gene": info["gene"], "chrom": ch, "strand": strand,
                    "rel_pos": a, "y": lbl, "seq40": w40, "maxent3": round(me3, 5),
                })

    df5 = pd.DataFrame(rows_5ss)
    df3 = pd.DataFrame(rows_3ss)
    df5.to_csv(OUT_DIR / "chr7_chr9_5ss_L40.tsv.gz", sep="\t", index=False)
    df3.to_csv(OUT_DIR / "chr7_chr9_3ss_L40.tsv.gz", sep="\t", index=False)
    (OUT_DIR / "genes_chr7_chr9.json").write_text(json.dumps(gene_records))

    print(
        f"Built held-out chr7+chr9 SpliceAI test benchmark ({len(gene_records)} MANE_Select genes) in {time.time()-t0:.1f}s:\n"
        f"  5'SS (GT, L=40): {int((df5['y']==1).sum()):,} canonical + {int((df5['y']==0).sum()):,} in-gene decoys = {len(df5):,} total "
        f"(MaxEnt5 mean pos={df5[df5.y==1].maxent5.mean():.2f} vs decoy={df5[df5.y==0].maxent5.mean():.2f})\n"
        f"  3'SS (AG, L=40): {int((df3['y']==1).sum()):,} canonical + {int((df3['y']==0).sum()):,} in-gene decoys = {len(df3):,} total "
        f"(MaxEnt3 mean pos={df3[df3.y==1].maxent3.mean():.2f} vs decoy={df3[df3.y==0].maxent3.mean():.2f})",
        flush=True,
    )


if __name__ == "__main__":
    main()
