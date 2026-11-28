"""Throughput & memory benchmark for standalone WEFT Rust CLI (per DEV_INSIGHTS.md §3.11)."""
from __future__ import annotations

import json
import subprocess
import tempfile
import time
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
WEFT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"


def make_tsv(path: Path, n_fg: int, n_bg: int, L: int, mode: str, seed: int = 42) -> None:
    rng = np.random.default_rng(seed)
    n = n_fg + n_bg
    lut = np.frombuffer(b"ACGT", dtype=np.uint8)
    X = lut[rng.integers(0, 4, size=(n, L), dtype=np.uint8)]
    seqs = [row.tobytes().decode("ascii") for row in X]
    strata = rng.integers(0, 16, size=n)
    with open(path, "w", encoding="ascii") as f:
        if mode == "discrete":
            for i, s in enumerate(seqs):
                g = 1 if i < n_fg else 0
                f.write(f"{s}\t{g}\t{strata[i]}\n")
        elif mode == "factorial":
            for i, s in enumerate(seqs):
                c = 1 if (i % 2 == 1) else 0
                g = 1 if i < n_fg else 0
                f.write(f"{s}\t{c}\t{g}\t{strata[i]}\n")
        elif mode == "continuous":
            y = rng.normal(0.0, 1.0, size=n)
            for i, s in enumerate(seqs):
                f.write(f"{s}\t{y[i]:.6f}\t{strata[i]}\n")


def bench_case(name: str, mode: str, n_fg: int, n_bg: int, L: int, max_order: int, n_perm: int) -> dict:
    with tempfile.TemporaryDirectory(prefix="weft_bench_") as td:
        tdp = Path(td)
        inp = tdp / "in.tsv"
        outp = tdp / "out"
        make_tsv(inp, n_fg, n_bg, L, mode)
        cmd = [
            "/usr/bin/time",
            "-v",
            str(WEFT_BIN),
            mode,
            "--input",
            str(inp),
            "--output-prefix",
            str(outp),
            "--max-order",
            str(max_order),
            "--n-perm",
            str(n_perm),
            "--seed",
            "271828",
            "--quiet",
        ]
        t0 = time.time()
        proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
        wall = time.time() - t0
        rss_kb = 0
        for line in proc.stderr.splitlines():
            if "Maximum resident set size" in line:
                rss_kb = int(line.split(":")[-1].strip())
        summary = json.loads((tdp / "out.summary.json").read_text())
        row = {
            "name": name,
            "mode": mode,
            "N": n_fg + n_bg,
            "L": L,
            "max_order": max_order,
            "n_perm": n_perm,
            "cli_sec": summary["elapsed_sec"],
            "wall_sec": round(wall, 3),
            "peak_rss_mb": round(rss_kb / 1024.0, 1),
        }
        print(
            f"{name:46s} | N={row['N']:7,d} L={L:2d} k<={max_order} R={n_perm:4d} | "
            f"cli={row['cli_sec']:6.2f}s | RSS={row['peak_rss_mb']:6.1f} MB"
        )
        return row


def main() -> None:
    cases = [
        ("Discrete +-15bp k=1..2 (N=100k, R=2000)", "discrete", 20_000, 80_000, 30, 2, 2000),
        ("Discrete +-15bp k=1..2 (N=500k, R=1000)", "discrete", 100_000, 400_000, 30, 2, 1000),
        ("Discrete +-15bp k=1..3 (N=100k, R=1000)", "discrete", 20_000, 80_000, 30, 3, 1000),
        ("Discrete +-20bp k=1..2 (N=100k, R=1000)", "discrete", 20_000, 80_000, 40, 2, 1000),
        ("Factorial dd +-15bp k=1..2 (N=200k, R=1000)", "factorial", 40_000, 160_000, 30, 2, 1000),
        ("Continuous +-15bp k=1..2 (N=100k, R=1000)", "continuous", 100_000, 0, 30, 2, 1000),
    ]
    rows = [bench_case(*c) for c in cases]
    out_path = REPO_ROOT / "benchmarks" / "results" / "rust_cli_benchmarks.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(rows, indent=2))
    print(f"Saved benchmark table to {out_path}")


if __name__ == "__main__":
    main()
