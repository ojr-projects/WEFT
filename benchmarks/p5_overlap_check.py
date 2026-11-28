"""Quantify foreground window overlap (shared 18-mer proxy for <=12 bp spacing & exact duplicates)
across PCAWG validation cohorts, and test whether removing all overlapping fg windows changes hits.
"""
from __future__ import annotations

import gzip
import json
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"
COHORT_DIR = REPO_ROOT / "data" / "pcawg" / "cohorts" / "validation"
OUT_DIR = REPO_ROOT / "benchmarks" / "results" / "p5_pcawg" / "audit_followups" / "overlap"


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    rows = []
    for c in ("SBS2", "SBS13", "SBS7a", "SBS17a", "SBS17b", "MMR_MSI_T", "SBS9", "SBS18", "SBS5_C"):
        fg_rows, bg_rows = [], []
        with gzip.open(COHORT_DIR / f"{c}.tsv.gz", "rt") as f:
            for line in f:
                s, g, st = line.rstrip("\n").split("\t")
                if g == "1":
                    fg_rows.append((s, st))
                else:
                    bg_rows.append((s, st))
        n = len(fg_rows)
        uniq = len({s for s, _ in fg_rows}) / n
        # Any two windows within <=12 bp on same strand share an exact 18-mer at one of 3 tiled offsets
        seen: set[str] = set()
        keep_fg = []
        n_ov = 0
        for s, st in fg_rows:
            subs = (s[0:18], s[6:24], s[12:30])
            if any(sub in seen for sub in subs):
                n_ov += 1
            else:
                for sub in subs:
                    seen.add(sub)
                keep_fg.append((s, st))
        ov_frac = n_ov / n
        print(f"  {c:10s}: N_fg={n:6,d} | uniq_30mer={uniq:.5f} | 18mer_overlap_frac={ov_frac:.4f} ({n_ov:,} windows)")
        rows.append({"cohort": c, "n_fg": n, "uniq_30mer": round(uniq, 5), "overlap_18mer_frac": round(ov_frac, 4), "n_overlap": n_ov})

        # On SBS2, SBS7a, SBS17b, verify deduplicating overlapping fg windows leaves top hits intact
        if c in ("SBS2", "SBS7a", "SBS17b"):
            outp = OUT_DIR / f"{c}_no_ov"
            with tempfile.TemporaryDirectory(prefix="weft_ov_") as td:
                sub = Path(td) / "sub.tsv"
                with open(sub, "w", encoding="ascii") as fout:
                    for s, st in keep_fg:
                        fout.write(f"{s}\t1\t{st}\n")
                    for s, st in bg_rows:
                        fout.write(f"{s}\t0\t{st}\n")
                subprocess.run(
                    [
                        str(WEFT_BIN), "discrete", "-i", str(sub), "-o", str(outp),
                        "--max-order", "2", "--n-perm", "500", "--seed", "97001",
                        "--exclude-offsets", "-1,1", "--quiet",
                    ],
                    check=True, capture_output=True, text=True,
                )
            sm = json.loads(Path(f"{outp}.summary.json").read_text())
            d2 = pd.read_csv(f"{outp}.order2.tsv", sep="\t")
            d2k = d2[(d2["excluded"] == 0) & (d2["p_adj"] <= 0.05)].sort_values("g2", ascending=False)
            tops = "; ".join(f"({int(r.off1):+d},{int(r.off2):+d}) G2={r.g2:.0f}" for r in d2k.head(3).itertuples(index=False))
            print(f"    -> Overlap-removed ({len(keep_fg):,}/{n:,}): lam2={sm['lambda_2']:.2f}, sig_o2={len(d2k)} | {tops}")
            rows[-1]["no_ov_lam2"] = round(sm["lambda_2"], 3)
            rows[-1]["no_ov_sig_o2"] = len(d2k)
            rows[-1]["no_ov_top"] = tops

    (OUT_DIR / "overlap_audit.json").write_text(json.dumps(rows, indent=2))


if __name__ == "__main__":
    main()
