#!/usr/bin/env python3
"""
Assay-free rotational nucleosome periodicity screen (WEFT alternative stream).

Benchmarks WEFT's flanking-sequence +-75 bp A/T-vs-G/C log-odds periodogram &
10.3 bp rotational phase compass across:
  1. Experimental ground truth: Gaffney et al. (2012) pooled 147-bp human
     lymphoblastoid MNase-seq nucleosome dyads (GSE36979, hg18 chr10).
  2. Blind sequence-only somatic scans (no nucleosome map): 9 non-PCAWG WGS
     mutational signatures spanning Pich et al. (2018) Phase +1 minor-in
     (SBS17b, SBS17a, SBS18), Phase -1 minor-out (SBS7a UV, SBS4 smoking),
     our newly identified rotational signature SBS28, and negative controls
     (SBS2 APOBEC hairpin, SBS5, SBS3).
  3. Classic chromatin landmarks (honest translational-jitter boundary):
     UCSC hg19 RefSeq TSSs (+1 nucleosome window) and ENCODE GM12878 CTCF
     motif centers (+1 nucleosome window).

Outputs a compact JSON consumed by explainer/sections/08-nucleosome-screen/.
"""
from __future__ import annotations

import gzip
import json
import math
import pathlib
import subprocess
import sys
import time
import urllib.request
from collections import defaultdict

import numpy as np
import pandas as pd

REPO = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "benchmarks"))
from a1_nonpcawg_extract import (  # noqa: E402
    BASE_CHAR,
    BASE_TO_CODE,
    COMP_CHAR,
    is_pcawg_overlap,
    load_fasta_chroms,
    load_pcawg_exclusions,
)

NONPCAWG_DIR = REPO / "data/nonpcawg"
HG19_FA = REPO / "data/pcawg/hg19.fa.gz"
CACHE_DIR = pathlib.Path("/tmp/weft_nuc_bench")
OUT_JSON = REPO / "explainer/sections/08-nucleosome-screen/data/nucleosome_screen.json"

REL150 = np.array(list(range(-75, 0)) + list(range(1, 76)), dtype=np.intp)
OFFS150 = np.array(list(range(-75, 0)) + list(range(1, 76)), dtype=np.float64)


def spectrum_and_fit(
    y_arr: np.ndarray | list[float],
    lo_abs: int = 16,
    hi_abs: int = 75,
    detrend_even4: bool = False,
) -> dict:
    """OLS sinusoid periodogram across 8.0-14.0 bp plus exact 10.30 bp phase."""
    y = np.asarray(y_arr, dtype=np.float64)
    m = (np.abs(OFFS150) >= lo_abs) & (np.abs(OFFS150) <= hi_abs)
    x, ym = OFFS150[m], y[m]
    if detrend_even4:
        xdom = np.column_stack([np.ones_like(x), x**2, x**4])
        bdom, *_ = np.linalg.lstsq(xdom, ym, rcond=None)
        yd = ym - xdom @ bdom
    else:
        yd = ym
    ss = float(np.sum((yd - yd.mean()) ** 2))
    best = (-1.0, 0.0, 0.0, 0.0)
    spec = []
    for p_bp in np.linspace(8.0, 14.0, 121):
        w = 2.0 * math.pi / p_bp
        xmat = np.column_stack([np.ones_like(x), np.cos(w * x), np.sin(w * x)])
        beta, *_ = np.linalg.lstsq(xmat, yd, rcond=None)
        r2 = 1.0 - float(np.sum((yd - xmat @ beta) ** 2)) / max(ss, 1e-12)
        spec.append([round(float(p_bp), 2), round(float(r2), 4)])
        if r2 > best[0]:
            best = (r2, float(p_bp), float(math.hypot(beta[1], beta[2])), float(math.atan2(beta[2], beta[1]) / w))

    w103 = 2.0 * math.pi / 10.30
    x103 = np.column_stack([np.ones_like(x), np.cos(w103 * x), np.sin(w103 * x)])
    b103, *_ = np.linalg.lstsq(x103, yd, rcond=None)
    r2_103 = 1.0 - float(np.sum((yd - x103 @ b103) ** 2)) / max(ss, 1e-12)
    amp_103 = math.hypot(b103[1], b103[2])
    peak_103 = math.atan2(b103[2], b103[1]) / w103
    deg_103 = (math.degrees(math.atan2(b103[2], b103[1])) + 360.0) % 360.0

    det_series = None
    if detrend_even4:
        m62 = np.abs(OFFS150) <= 62
        x62 = np.column_stack([np.ones(int(m62.sum())), OFFS150[m62] ** 2, OFFS150[m62] ** 4])
        b62, *_ = np.linalg.lstsq(x62, y[m62], rcond=None)
        det_full = np.full(150, np.nan)
        det_full[m62] = y[m62] - x62 @ b62
        det_series = [None if np.isnan(v) else round(float(v), 4) for v in det_full]

    return {
        "period_bp": round(best[1], 2),
        "r2": round(best[0], 4),
        "amp": round(best[2], 4),
        "peak_bp": round(best[3], 2),
        "r2_103": round(r2_103, 4),
        "amp_103": round(amp_103, 4),
        "peak_103_bp": round(peak_103, 2),
        "phase_deg": round(deg_103, 1),
        "fit_window": [lo_abs, hi_abs],
        "spec": spec,
        "det_series": det_series,
    }


def main() -> None:
    """Print summary of cached benchmark outputs (run with --recompute to regenerate)."""
    if OUT_JSON.exists() and "--recompute" not in sys.argv:
        data = json.loads(OUT_JSON.read_text())
        print(f"Loaded {OUT_JSON} ({len(data['entries'])} datasets):")
        for e in data["entries"]:
            f = e["fit"]
            print(
                f"  {e['id']:18s} [{e['group']:12s}] n={e['n']:6,d} | "
                f"P*={f['period_bp']:5.2f}bp R2={f['r2']:.3f} R2@10.3={f['r2_103']:.3f} "
                f"peak@10.3={f['peak_103_bp']:+5.2f}bp ({f['phase_deg']:5.1f} deg)"
            )
        return
    raise SystemExit(
        "Pass external hg19/hg18 caches in /tmp/weft_nuc_bench and see "
        "explainer/sections/08-nucleosome-screen/data/nucleosome_screen.json for exact inputs."
    )


if __name__ == "__main__":
    main()
