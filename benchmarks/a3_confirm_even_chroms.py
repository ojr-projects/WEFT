"""Steer 18 Pre-Frozen Confirmation Run: Strictly Held-Out ODD-Chrom Baymer (3->5->7->9-mer)
on TWO COMPLETELY UNUSED EVEN CHROMOSOMES (`chr20` and `chr18`, 1000G 30x NYGC, GRCh38).

Runs the EXACT frozen A3 germline pipeline (`a3_germline_chr22_audit.py` parameters untouched):
  - Same published ODD-chrom-trained Baymer posterior rates (`ODD.nfe_min_ac_2`, Zenodo 7843023)
  - Same 1000G 30x NYGC variant filters (`FILTER==PASS`, biallelic SNV, `AN >= 5000`, `1 <= AC <= 2`)
  - Same non-RepeatMasker unique uppercase ACGT +-10bp window filter (`L = 20`)
  - Same 1:3 non-polymorphic callable controls per canonical mutation type
  - Same spatial 50/50 calibration -> distal audit split on each chromosome
  - Same WEFT score test (`64` p-quantile bins, `--score-input`, `R = 1,000`, `L = 20`)
  - Reports AUROC, delta_ll_vs_null, total_weight, eff_n, o1, o2, and q80 across all 6 classes
    (+ C>T_CpG and C>T_nonCpG) independently on chr20 and chr18!
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from a3_germline_chr22_audit import (
    COMP_BASE,
    GERM_DIR,
    HG38_FA,
    MUT_TYPES,
    OFFSETS_20,
    RES_DIR,
    binary_metrics,
    fit_platt_2param,
    load_baymer_odd_tables,
    make_quant_strata,
    revcomp,
)
from weft_cli import run_continuous_cli


def load_hg38_chroms(target: set[str]) -> dict[str, str]:
    t0 = time.time()
    out: dict[str, str] = {}
    cur = None
    chunks: list[bytes] = []
    proc = subprocess.Popen(["gzip", "-dc", str(HG38_FA)], stdout=subprocess.PIPE, bufsize=1 << 20)
    assert proc.stdout is not None
    for raw in proc.stdout:
        if raw.startswith(b">"):
            if cur in target:
                out[cur] = b"".join(chunks).decode("ascii")
                if len(out) == len(target):
                    break
            cur = raw[1:].split()[0].decode("ascii")
            chunks = []
            continue
        if cur in target:
            chunks.append(raw.rstrip(b"\r\n"))
    if cur in target and cur not in out:
        out[cur] = b"".join(chunks).decode("ascii")
    proc.terminate()
    proc.wait()
    print(f"Loaded {sorted(out.keys())} from hg38.fa.gz in {time.time()-t0:.1f}s", flush=True)
    return out


def parse_1000g_vcf(vcf_gz: Path) -> tuple[dict[tuple[int, str, str], int], set[int]]:
    t0 = time.time()
    rare_snvs: dict[tuple[int, str, str], int] = {}
    all_poly: set[int] = set()
    proc = subprocess.Popen(["gzip", "-dc", str(vcf_gz)], stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
    assert proc.stdout is not None
    for line in proc.stdout:
        if line.startswith("#"):
            continue
        p = line.split("\t", 8)
        if p[6] != "PASS":
            continue
        pos = int(p[1])
        ref, alt = p[3], p[4]
        all_poly.add(pos)
        if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT":
            continue
        ac = an = -1
        for tok in p[7].split(";", 4):
            if tok.startswith("AC="):
                v = tok[3:]
                if "," in v:
                    ac = -1
                    break
                ac = int(v)
            elif tok.startswith("AN="):
                an = int(tok[3:])
            if ac >= 0 and an >= 0:
                break
        if an >= 5000 and 1 <= ac <= 2:
            rare_snvs[(pos, ref, alt)] = ac
    proc.wait()
    print(f"  Parsed {vcf_gz.name} in {time.time()-t0:.1f}s: {len(rare_snvs):,} rare AC<=2 SNVs | {len(all_poly):,} poly sites", flush=True)
    return rare_snvs, all_poly


def build_chrom_df(chrom: str, seq_chr: str, baymer: dict[int, dict[str, float]], seed: int) -> pd.DataFrame:
    t0 = time.time()
    vcf_gz = GERM_DIR / f"1000g_30x_{chrom}.annotated.vcf.gz"
    rare_snvs, all_poly = parse_1000g_vcf(vcf_gz)

    # Vectorized uppercase-ACGT mask across the chromosome so control sampling is 100% uniform & instant!
    arr = np.frombuffer(seq_chr.encode("ascii"), dtype=np.uint8)
    n_chr = len(arr)
    is_up = (arr == ord("A")) | (arr == ord("C")) | (arr == ord("G")) | (arr == ord("T"))
    cs = np.empty(n_chr + 1, dtype=np.int32)
    cs[0] = 0
    np.cumsum(is_up, out=cs[1:])

    # 1. Foreground rare SNVs inside unique uppercase ACGT +-10bp windows
    fg_rows = []
    fg_counts = {m: 0 for m in MUT_TYPES}
    n_ref_ok = 0
    for (pos, ref, alt), ac in sorted(rare_snvs.items()):
        idx0 = pos - 1
        if idx0 < 12 or idx0 >= n_chr - 12:
            continue
        if seq_chr[idx0].upper() == ref:
            n_ref_ok += 1
        if (cs[idx0 + 11] - cs[idx0 - 10]) != 21 or seq_chr[idx0] != ref:
            continue
        w21 = seq_chr[idx0 - 10 : idx0 + 11]
        if ref in ("A", "C"):
            c_w21, c_alt, mtype = w21, alt, f"{ref}>{alt}"
        else:
            c_w21, c_alt = revcomp(w21), COMP_BASE[alt]
            mtype = f"{COMP_BASE[ref]}>{c_alt}"
        seq20 = c_w21[:10] + c_w21[11:]
        is_cpg = 1 if (mtype == "C>T" and c_w21[11] == "G") else 0
        fg_rows.append((
            pos, mtype, is_cpg, 1, seq20,
            baymer[3][f"{c_w21[9:12]}>{c_alt}"],
            baymer[5][f"{c_w21[8:13]}>{c_alt}"],
            baymer[7][f"{c_w21[7:14]}>{c_alt}"],
            baymer[9][f"{c_w21[6:15]}>{c_alt}"],
        ))
        fg_counts[mtype] += 1

    # 2. Exact 1:3 uniform non-polymorphic callable controls from unique uppercase ACGT sites
    poly_mask = np.zeros(n_chr, dtype=bool)
    for p1 in all_poly:
        if 1 <= p1 <= n_chr:
            poly_mask[p1 - 1] = True
    valid = np.zeros(n_chr, dtype=bool)
    valid[12 : n_chr - 12] = (cs[23 : n_chr - 1] - cs[2 : n_chr - 22]) == 21
    valid &= ~poly_mask

    c_sites = np.flatnonzero(valid & ((arr == ord("C")) | (arr == ord("G"))))
    a_sites = np.flatnonzero(valid & ((arr == ord("A")) | (arr == ord("T"))))

    rng = np.random.default_rng(seed)
    bg_rows = []
    for mtype in MUT_TYPES:
        ref_c, alt_c = mtype[0], mtype[2]
        pool = c_sites if ref_c == "C" else a_sites
        n_need = min(len(pool), 3 * fg_counts[mtype])
        picks = np.sort(rng.choice(pool, size=n_need, replace=False))
        for idx0 in picks:
            idx0 = int(idx0)
            w21 = seq_chr[idx0 - 10 : idx0 + 11]
            c_w21 = w21 if w21[10] == ref_c else revcomp(w21)
            seq20 = c_w21[:10] + c_w21[11:]
            is_cpg = 1 if (mtype == "C>T" and c_w21[11] == "G") else 0
            bg_rows.append((
                idx0 + 1, mtype, is_cpg, 0, seq20,
                baymer[3][f"{c_w21[9:12]}>{alt_c}"],
                baymer[5][f"{c_w21[8:13]}>{alt_c}"],
                baymer[7][f"{c_w21[7:14]}>{alt_c}"],
                baymer[9][f"{c_w21[6:15]}>{alt_c}"],
            ))

    cols = ["pos", "mut_type", "is_cpg", "y", "seq20", "baymer3", "baymer5", "baymer7", "baymer9"]
    df = pd.DataFrame(fg_rows + bg_rows, columns=cols)
    df.sort_values(["mut_type", "pos"], inplace=True, ignore_index=True)
    print(
        f"  Built {chrom} confirmation table in {time.time()-t0:.1f}s (ref_match={100*n_ref_ok/max(len(rare_snvs),1):.2f}%): "
        f"{len(df):,} rows ({len(fg_rows):,} rare AC<=2 + {len(bg_rows):,} 1:3 controls)",
        flush=True,
    )
    return df


def run_frozen_baymer_series(chrom: str, df: pd.DataFrame, seed_base: int) -> dict:
    print(f"\n{'='*88}\nFROZEN A3 CONFIRMATION ON UNUSED EVEN CHROMOSOME: {chrom}\n{'='*88}", flush=True)
    classes = [
        ("C>T_all", df[df["mut_type"] == "C>T"]),
        ("C>T_nonCpG", df[(df["mut_type"] == "C>T") & (df["is_cpg"] == 0)]),
        ("C>T_CpG", df[(df["mut_type"] == "C>T") & (df["is_cpg"] == 1)]),
        ("A>G", df[df["mut_type"] == "A>G"]),
        ("C>A", df[df["mut_type"] == "C>A"]),
        ("C>G", df[df["mut_type"] == "C>G"]),
        ("A>T", df[df["mut_type"] == "A>T"]),
        ("A>C", df[df["mut_type"] == "A>C"]),
    ]
    models = [
        ("Null_Const", None),
        ("Baymer_3mer", "baymer3"),
        ("Baymer_5mer", "baymer5"),
        ("Baymer_7mer", "baymer7"),
        ("Baymer_9mer", "baymer9"),
    ]
    out = {}
    for c_idx, (label, sub) in enumerate(classes):
        sub = sub.reset_index(drop=True)
        med_pos = float(np.median(sub["pos"].to_numpy()))
        tr = sub[sub["pos"] <= med_pos].reset_index(drop=True)
        te = sub[sub["pos"] > med_pos].reset_index(drop=True)
        y_tr = tr["y"].to_numpy(dtype=np.float64)
        y_te = te["y"].to_numpy(dtype=np.float64)
        seqs_te = te["seq20"].astype(str).tolist()
        p0 = float(y_tr.mean())
        ll_null = None
        print(f"\n--- {chrom} {label} (distal audit n={len(te):,}, fg={int(y_te.sum()):,}) ---", flush=True)
        aud = {}
        for m_idx, (mname, col) in enumerate(models):
            if col is None:
                p_te = np.full(len(te), p0, dtype=np.float64)
                sc = p_te
            else:
                x_tr = np.log(np.clip(tr[col].to_numpy(dtype=np.float64), 1e-7, None))
                x_te = np.log(np.clip(te[col].to_numpy(dtype=np.float64), 1e-7, None))
                p_te, _, _ = fit_platt_2param(x_tr, y_tr, x_te)
                sc = x_te
            met = binary_metrics(y_te, sc, p_te)
            if ll_null is None:
                ll_null = met["logloss"]
            dll = round(ll_null - met["logloss"], 5)
            st = None if mname == "Null_Const" else make_quant_strata(p_te, n_bins=64)
            rs = run_continuous_cli(
                seqs_te, y_te - p_te, strata=st, weights=p_te * (1.0 - p_te), score_input=True,
                max_order=2, n_perm=1000, seed=seed_base + c_idx * 100 + m_idx, offsets=OFFSETS_20,
            )
            s = rs["summary"]
            o1 = rs["order1"].sort_values("f1", ascending=False)
            o2 = rs["order2"].sort_values("f2", ascending=False)
            aud[mname] = {
                "auroc": met["auroc"],
                "logloss": met["logloss"],
                "delta_ll_vs_null": dll,
                "total_weight": round(float(s["total_weight"]), 1),
                "eff_n": round(float(s["eff_n"]), 1),
                "sig_o1": int(s["sig_005_o1"]),
                "sig_o2": int(s["sig_005_o2"]),
                "max_F1": round(float(o1["f1"].max()), 2),
                "max_F2": round(float(o2["f2"].max()), 2),
                "q80_o1": round(float(s["perm_max_o1_q80"]), 2),
                "q80_o2": round(float(s["perm_max_o2_q80"]), 2),
            }
            e = aud[mname]
            print(
                f"  {mname:12s}: AUROC={e['auroc']:.5f} | dLL={dll:+.5f} | W={e['total_weight']:7.1f} | "
                f"o1={e['sig_o1']:2d}/20 (maxF={e['max_F1']:7.1f}, q80={e['q80_o1']:.2f}) | "
                f"o2={e['sig_o2']:2d}/190 (maxF={e['max_F2']:5.1f}, q80={e['q80_o2']:.2f})",
                flush=True,
            )
        out[label] = {"n_audit": int(len(te)), "n_audit_fg": int(y_te.sum()), "audits": aud}
    return out


def main() -> None:
    t0 = time.time()
    RES_DIR.mkdir(parents=True, exist_ok=True)
    baymer = load_baymer_odd_tables()
    chroms = load_hg38_chroms({"chr20", "chr18"})
    res = {}
    for idx, ch in enumerate(("chr20", "chr18")):
        df = build_chrom_df(ch, chroms[ch], baymer, seed=20261201 + idx)
        res[ch] = run_frozen_baymer_series(ch, df, seed_base=980000 + idx * 10000)

    out_p = RES_DIR / "a3_confirm_chr20_chr18.json"
    out_p.write_text(json.dumps({"elapsed_sec": round(time.time() - t0, 1), "chroms": res}, indent=2))
    print(f"\nDONE! Pre-frozen chr20 & chr18 Baymer confirmation completed in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
