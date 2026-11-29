"""Shared Nature Methods visual grammar and helpers for WEFT publication figures."""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
RES_DIR = REPO_ROOT / "benchmarks" / "results"
ASSETS_DIR = RES_DIR / "paper_assets"
FIG_DIR = REPO_ROOT / "paper" / "figures"
ED_DIR = FIG_DIR / "extended_data"

MM_TO_IN = 1.0 / 25.4
FULL_WIDTH_IN = 180.0 * MM_TO_IN  # 7.0866 in (Nature Methods double column)

# Unified CVD-safe palette (00_FIGURE_BRIEF.md)
BASE_COLORS = {
    "A": "#2f9e5b",
    "C": "#2f6fd0",
    "G": "#d9a019",
    "T": "#d2493f",
}
PURPLE = "#7b3294"
DARK_PURPLE = "#5b2c8f"
MID_PURPLE = "#9970ab"
LIGHT_PURPLE = "#e7d4e8"
ORANGE = "#b35806"
MID_ORANGE = "#e08214"
LIGHT_ORANGE = "#fee0b6"
GREY = "#8c8c8c"
DARK_GREY = "#4d4d4d"
LIGHT_GREY = "#d9d9d9"
BG_GREY = "#f3f4f6"
SLATE = "#5e7c99"
TEAL = "#1b9e77"
WINE = "#882255"
INDIGO = "#332288"
INK = "#1a1a1a"


def setup_rc() -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
            "font.size": 6.5,
            "axes.titlesize": 7.0,
            "axes.labelsize": 6.5,
            "xtick.labelsize": 6.0,
            "ytick.labelsize": 6.0,
            "legend.fontsize": 5.8,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.size": 2.4,
            "ytick.major.size": 2.4,
            "lines.linewidth": 1.0,
            "patch.linewidth": 0.5,
            "axes.edgecolor": INK,
            "axes.labelcolor": INK,
            "xtick.color": INK,
            "ytick.color": INK,
            "text.color": INK,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "savefig.facecolor": "white",
            "figure.facecolor": "white",
            "mathtext.default": "regular",
        }
    )


def panel_label(ax: mpl.axes.Axes, letter: str, subtitle: str = "", x: float = -0.10, y: float = 1.06) -> None:
    """Place Nature Methods bold lowercase panel letter + optional italic subtitle with fixed pt spacing."""
    ax.text(
        x, y, letter,
        transform=ax.transAxes,
        fontsize=9.5,
        fontweight="bold",
        color=INK,
        va="bottom",
        ha="left",
    )
    if subtitle:
        ax.annotate(
            subtitle,
            xy=(x, y),
            xycoords="axes fraction",
            xytext=(10.5 if len(letter) == 1 else 14.0, 0.5),
            textcoords="offset points",
            fontsize=6.4,
            fontstyle="italic",
            color=DARK_GREY,
            va="bottom",
            ha="left",
        )


def clean_axes(ax: mpl.axes.Axes, grid_axis: str | None = None) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if grid_axis in ("x", "y", "both"):
        ax.grid(axis=grid_axis, color="#e5e7eb", linewidth=0.45, zorder=0)
        ax.set_axisbelow(True)


def draw_arc(
    ax: mpl.axes.Axes,
    x1: float,
    x2: float,
    height: float,
    y0: float = 0.0,
    color: str = PURPLE,
    lw: float = 1.2,
    alpha: float = 0.85,
    zorder: int = 3,
    ls: str = "-",
) -> None:
    """Draw a smooth parabolic/elliptical arc between x1 and x2 reaching y0 + height."""
    t = np.linspace(0.0, np.pi, 64)
    xm = 0.5 * (x1 + x2)
    rx = 0.5 * abs(x2 - x1)
    xs = xm - rx * np.cos(t)
    ys = y0 + height * np.sin(t)
    ax.plot(xs, ys, color=color, lw=lw, alpha=alpha, zorder=zorder, ls=ls, solid_capstyle="round")


def draw_base_tile(
    ax: mpl.axes.Axes,
    x: float,
    y: float,
    base: str,
    w: float = 0.82,
    h: float = 0.82,
    fontsize: float = 5.5,
    edge: str | None = None,
    edge_lw: float = 0.9,
    alpha: float = 1.0,
) -> None:
    c = BASE_COLORS.get(base.upper(), GREY)
    rect = mpatches.FancyBboxPatch(
        (x - w / 2, y - h / 2),
        w,
        h,
        boxstyle="round,pad=0.02,rounding_size=0.10",
        facecolor=c,
        edgecolor=edge if edge else "none",
        linewidth=edge_lw if edge else 0.0,
        alpha=alpha,
        zorder=4,
    )
    ax.add_patch(rect)
    ax.text(
        x, y, base.upper(),
        ha="center", va="center",
        fontsize=fontsize, fontweight="bold", color="white",
        zorder=5,
    )


def read_tsv(path: Path) -> list[dict]:
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def load_json(path: Path) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def save_fig(fig: mpl.figure.Figure, name: str, subdir: Path | None = None) -> tuple[Path, Path]:
    out_dir = subdir if subdir is not None else FIG_DIR
    out_dir.mkdir(parents=True, exist_ok=True)
    pdf_p = out_dir / f"{name}.pdf"
    png_p = out_dir / f"{name}.png"
    fig.savefig(pdf_p, dpi=300, bbox_inches="tight", pad_inches=0.04)
    fig.savefig(png_p, dpi=300, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"  Saved {pdf_p.relative_to(REPO_ROOT)} & .png", flush=True)
    return pdf_p, png_p
