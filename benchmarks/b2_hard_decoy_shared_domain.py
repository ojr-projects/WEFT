"""Unbiased Shared-Domain Hard-Decoy SpliceAI-10k Audit (Steer 11, Zero Ascertainment Bias!).

Applies the EXACT SAME x-only inclusion domain D to BOTH canonical sites (y=1) and decoys (y=0)
on our cached 5-chrom RTX 4070 scored tables (`chr1, chr3, chr5, chr7, chr9`):
  - 5'SS shared domain D: 6.5 <= MaxEnt5 <= 9.2 AND seq[+5] == 'G' AND seq[+3] in {'A', 'G'}
  - 3'SS shared domain D: 6.5 <= MaxEnt3 <= 9.2 AND seq[-3] in {'C', 'T'}
Because P(S=1 | y=1, x) / P(S=1 | y=0, x) is strictly constant across all x in D, Bayes' rule
guarantees zero collider/ascertainment distortion on SpliceAI's conditional odds!
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))

from b2_hard_decoy_5chrom import (
    DATA_DIR,
    OFFSETS_3SS_40,
    OFFSETS_5SS_40,
    RES_DIR,
    audit_hard_benchmark,
)


def main() -> None:
    t0 = time.time()
    df5_raw = pd.read_csv(DATA_DIR / "hard5chrom_5ss_scored.tsv.gz", sep="\t")
    df3_raw = pd.read_csv(DATA_DIR / "hard5chrom_3ss_scored.tsv.gz", sep="\t")

    # Apply EXACT SAME x-only domain D to BOTH y=1 and y=0!
    # In 5'SS seq40 ([-20..-1, +1..+20]): +3 is index 22, +5 is index 24.
    s5 = df5_raw["seq40"].astype(str)
    m5 = (
        (df5_raw["maxent"] >= 6.5)
        & (df5_raw["maxent"] <= 9.2)
        & (s5.str[24] == "G")
        & (s5.str[22].isin(["A", "G"]))
    )
    df5 = df5_raw[m5].reset_index(drop=True)
    # In 3'SS seq40 ([-35..-1, +1..+5]): -3 is index 32.
    s3 = df3_raw["seq40"].astype(str)
    m3 = (
        (df3_raw["maxent"] >= 6.5)
        & (df3_raw["maxent"] <= 9.2)
        & (s3.str[32].isin(["C", "T"]))
    )
    df3 = df3_raw[m3].reset_index(drop=True)

    print(f"Shared x-domain D (zero collider bias):")
    print(f"  5'SS: n={len(df5):,} (pos={int((df5.y==1).sum()):,}, dec={int((df5.y==0).sum()):,}) | MaxEnt mean pos={df5[df5.y==1].maxent.mean():.2f} vs dec={df5[df5.y==0].maxent.mean():.2f}")
    print(f"  3'SS: n={len(df3):,} (pos={int((df3.y==1).sum()):,}, dec={int((df3.y==0).sum()):,}) | MaxEnt mean pos={df3[df3.y==1].maxent.mean():.2f} vs dec={df3[df3.y==0].maxent.mean():.2f}\n", flush=True)

    # Note: inside D for 5'SS, +5 is invariant G, so exclude [1, 2, 5]!
    res5 = audit_hard_benchmark("5'SS_SharedDomain_5Chrom", df5, OFFSETS_5SS_40, [1, 2, 5], plant_idx=(16, 25), seed0=97000)
    res3 = audit_hard_benchmark("3'SS_SharedDomain_5Chrom", df3, OFFSETS_3SS_40, [-2, -1], plant_idx=(12, 27), seed0=98000)

    # Load old power diagnostic from b2_hard_decoy_5chrom.json if present
    prev_p = RES_DIR / "b2_hard_decoy_5chrom.json"
    old_diag = json.loads(prev_p.read_text()).get("old_chr9_random_power_diagnostic", {}) if prev_p.exists() else {}
    out = {
        "elapsed_sec": round(time.time() - t0, 1),
        "design": "Exact shared x-domain D applied identically to y=1 and y=0 (zero ascertainment/collider bias)",
        "old_chr9_random_power_diagnostic": old_diag,
        "shared_domain_5ss": res5,
        "shared_domain_3ss": res3,
    }
    out_p = RES_DIR / "b2_hard_decoy_5chrom.json"
    out_p.write_text(json.dumps(out, indent=2))
    print(f"\nDONE! Unbiased shared-domain 5-chrom audit finished in {time.time()-t0:.1f}s -> {out_p}", flush=True)


if __name__ == "__main__":
    main()
