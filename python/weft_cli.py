"""Thin Python wrapper around the standalone WEFT Rust CLI binary."""
from __future__ import annotations

import json
import os
import subprocess
import tempfile
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_BIN = REPO_ROOT / "rust" / "target" / "release" / "weft"


def find_weft_bin(binary: str | os.PathLike | None = None) -> Path:
    if binary is not None:
        p = Path(binary)
    elif os.environ.get("WEFT_BIN"):
        p = Path(os.environ["WEFT_BIN"])
    else:
        p = DEFAULT_BIN
    if not p.exists():
        raise FileNotFoundError(
            f"WEFT binary not found at {p}. Build it with: cd rust && cargo build --release"
        )
    return p


def _seqs_from_input(seqs: Iterable[str] | np.ndarray) -> list[str]:
    if isinstance(seqs, np.ndarray):
        # Convert uint8 (N, L) with 0..3 -> A,C,G,T, 4 -> N
        lut = np.frombuffer(b"ACGTN", dtype=np.uint8)
        arr = lut[np.minimum(seqs.astype(np.uint8, copy=False), 4)]
        return [row.tobytes().decode("ascii") for row in arr]
    return list(seqs)


def _write_and_run(
    subcmd: str,
    rows_text: str,
    *,
    max_order: int = 2,
    n_perm: int = 1000,
    seed: int = 271828,
    threads: int = 0,
    drop_center: bool = False,
    offsets: list[int] | None = None,
    exclude_offsets: Iterable[int] | None = None,
    matched_offsets: Iterable[int] | None = None,
    pseudo: float = 0.5,
    gpd_min_xi: float = 0.0,
    min_exp: float = 0.0,
    score_input: bool = False,
    no_center_strata: bool = False,
    dump_perm_max: bool = False,
    quiet: bool = True,
    binary: str | os.PathLike | None = None,
) -> dict:
    bin_path = find_weft_bin(binary)
    with tempfile.TemporaryDirectory(prefix="weft_py_") as td:
        td_path = Path(td)
        in_path = td_path / "input.tsv"
        out_prefix = td_path / "out"
        in_path.write_text(rows_text, encoding="ascii")

        cmd = [
            str(bin_path),
            subcmd,
            "--input",
            str(in_path),
            "--output-prefix",
            str(out_prefix),
            "--max-order",
            str(max_order),
            "--n-perm",
            str(n_perm),
            "--seed",
            str(seed),
            "--threads",
            str(threads),
            "--pseudo",
            str(pseudo),
            "--gpd-min-xi",
            str(gpd_min_xi),
            "--min-exp",
            str(min_exp),
        ]
        if drop_center:
            cmd.append("--drop-center")
        if offsets is not None:
            cmd.extend(["--offsets", ",".join(str(int(o)) for o in offsets)])
        if exclude_offsets is not None:
            ex = [str(int(o)) for o in exclude_offsets]
            if ex:
                cmd.extend(["--exclude-offsets", ",".join(ex)])
        if matched_offsets is not None:
            mo = [str(int(o)) for o in matched_offsets]
            if mo:
                cmd.extend(["--matched-offsets", ",".join(mo)])
        if score_input:
            cmd.append("--score-input")
        if no_center_strata:
            cmd.append("--no-center-strata")
        if dump_perm_max:
            cmd.append("--dump-perm-max")
        if quiet:
            cmd.append("--quiet")

        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RuntimeError(
                f"weft {subcmd} failed (exit {proc.returncode}):\nSTDOUT: {proc.stdout}\nSTDERR: {proc.stderr}"
            )

        summary = json.loads((td_path / "out.summary.json").read_text())
        res: dict = {
            "summary": summary,
            "order1": pd.read_csv(td_path / "out.order1.tsv", sep="\t"),
            "stderr": proc.stderr,
        }
        if max_order >= 2:
            res["order2"] = pd.read_csv(td_path / "out.order2.tsv", sep="\t")
        if max_order >= 3:
            res["order3"] = pd.read_csv(td_path / "out.order3.tsv", sep="\t")
        if dump_perm_max:
            res["perm_max"] = pd.read_csv(td_path / "out.perm_max.tsv", sep="\t")
        return res


def run_discrete_cli(
    seqs: Iterable[str] | np.ndarray,
    is_fg: np.ndarray | Iterable[int | bool],
    strata: np.ndarray | Iterable | None = None,
    **kwargs,
) -> dict:
    seq_list = _seqs_from_input(seqs)
    fg_list = [1 if bool(v) else 0 for v in is_fg]
    if strata is None:
        lines = [f"{s}\t{g}\n" for s, g in zip(seq_list, fg_list)]
    else:
        lines = [f"{s}\t{g}\t{st}\n" for s, g, st in zip(seq_list, fg_list, strata)]
    return _write_and_run("discrete", "".join(lines), **kwargs)


def run_factorial_cli(
    seqs: Iterable[str] | np.ndarray,
    cond: np.ndarray | Iterable[int | bool],
    is_fg: np.ndarray | Iterable[int | bool],
    strata: np.ndarray | Iterable | None = None,
    **kwargs,
) -> dict:
    seq_list = _seqs_from_input(seqs)
    c_list = [1 if bool(v) else 0 for v in cond]
    g_list = [1 if bool(v) else 0 for v in is_fg]
    if strata is None:
        lines = [f"{s}\t{c}\t{g}\n" for s, c, g in zip(seq_list, c_list, g_list)]
    else:
        lines = [f"{s}\t{c}\t{g}\t{st}\n" for s, c, g, st in zip(seq_list, c_list, g_list, strata)]
    return _write_and_run("factorial", "".join(lines), **kwargs)


def run_continuous_cli(
    seqs: Iterable[str] | np.ndarray,
    y: np.ndarray | Iterable[float],
    strata: np.ndarray | Iterable | None = None,
    weights: np.ndarray | Iterable[float] | None = None,
    **kwargs,
) -> dict:
    seq_list = _seqs_from_input(seqs)
    if weights is not None:
        st_iter = strata if strata is not None else ["0"] * len(seq_list)
        lines = [
            f"{s}\t{float(v):.12g}\t{st}\t{float(w):.12g}\n"
            for s, v, st, w in zip(seq_list, y, st_iter, weights)
        ]
    elif strata is None:
        lines = [f"{s}\t{float(v):.12g}\n" for s, v in zip(seq_list, y)]
    else:
        lines = [f"{s}\t{float(v):.12g}\t{st}\n" for s, v, st in zip(seq_list, y, strata)]
    return _write_and_run("continuous", "".join(lines), **kwargs)
