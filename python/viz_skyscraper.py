"""3D Layered Residual-Audit Skyscraper Visualization for WEFT (P6 PCAWG Validation).

Stacks the 4 progressive model-residual contact maps vertically along Z:
  Floor 0: Raw y (Unmodeled)
  Floor 1: Order-1 (pmsignature) residuals
  Floor 2: 5-mer (mutation_motif, +-2 bp green horizon) residuals
  Floor 3: 9-mer Tree (Baymer, +-4 bp green horizon) residuals

Significant FWER<=0.05 pairs glow as electric-blue/cyan orbs, connected vertically
by glowing skyscraper pillars wherever an interaction persists across model layers!
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from mpl_toolkits.mplot3d import Axes3D  # noqa: F401

REPO_ROOT = Path(__file__).resolve().parents[1]
P6_DIR = REPO_ROOT / "benchmarks" / "results" / "p6_residual_audit"
FIG_DIR = REPO_ROOT / "benchmarks" / "results" / "figures"

OFFSETS = list(range(-15, 0)) + list(range(1, 16))
L = len(OFFSETS)


def read_o2(cohort: str, model: str) -> tuple[np.ndarray, np.ndarray]:
    idx_map = {o: i for i, o in enumerate(OFFSETS)}
    mat = np.zeros((L, L), dtype=np.float64)
    sig = np.zeros((L, L), dtype=bool)
    with open(P6_DIR / f"{cohort}_{model}.order2.tsv", "r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("excluded", "0") == "1":
                continue
            i, j = idx_map[int(r["off1"])], idx_map[int(r["off2"])]
            v = float(r["f2"])
            mat[i, j] = v
            mat[j, i] = v
            if float(r["p_adj"]) <= 0.05:
                sig[i, j] = True
                sig[j, i] = True
    return mat, sig


def draw_rect_3d(ax, x0: float, x1: float, y0: float, y1: float, z: float, **kwargs) -> None:
    xs = [x0, x1, x1, x0, x0]
    ys = [y0, y0, y1, y1, y0]
    zs = [z, z, z, z, z]
    ax.plot(xs, ys, zs, **kwargs)


def plot_skyscraper_panel(
    ax,
    cohort: str,
    title: str,
    callouts: list[tuple[int, int, str, float, float, float]],
    elev: float = 24,
    azim: float = -54,
) -> None:
    models = [
        ("Null_Const", "F0: Raw y"),
        ("Order1_pmsig", "F1: Order-1\n(pmsig)"),
        ("5mer_mutmotif", "F2: 5-mer\n(±2 bp)"),
        ("9mer_Baymer", "F3: 9-mer\n(Baymer ±4)"),
    ]
    z_levels = [0.0, 1.35, 2.70, 4.05]

    mats, sigs = [], []
    for mkey, _ in models:
        m, s = read_o2(cohort, mkey)
        mats.append(m)
        sigs.append(s)

    vmax = max(float(np.log1p(mats[0].max())), 1.0)
    cmap = plt.get_cmap("magma")
    Xg, Yg = np.meshgrid(np.arange(L + 1, dtype=float), np.arange(L + 1, dtype=float))

    # Draw vertical corner glass-building frame columns first
    for cx in (0.0, float(L)):
        for cy in (0.0, float(L)):
            ax.plot([cx, cx], [cy, cy], [z_levels[0], z_levels[-1]], color="#334155", lw=0.7, ls=":", alpha=0.6)

    # Render each floor from bottom to top
    for fl, ((mkey, flabel), z, mat, sig) in enumerate(zip(models, z_levels, mats, sigs)):
        disp = np.log1p(np.maximum(mat, 0.0)) / vmax
        rgba = cmap(np.clip(disp, 0.0, 1.0))
        # Glass floor alpha: dim background stays translucent so pillars shine through!
        alpha_grid = 0.14 + 0.52 * np.power(np.clip(disp, 0.0, 1.0), 0.7)
        # Keep conditioned -1/+1 cross dark & subtle
        i_m1, i_p1 = OFFSETS.index(-1), OFFSETS.index(1)
        alpha_grid[i_m1, :] = 0.08
        alpha_grid[:, i_m1] = 0.08
        alpha_grid[i_p1, :] = 0.08
        alpha_grid[:, i_p1] = 0.08
        np.fill_diagonal(alpha_grid, 0.12)
        rgba[..., 3] = alpha_grid

        Zg = np.full_like(Xg, z)
        ax.plot_surface(
            Xg, Yg, Zg,
            facecolors=rgba,
            rstride=1, cstride=1,
            shade=False, antialiased=False,
            zorder=fl * 10,
        )

        # Floor glass edge & anchor crosshair
        draw_rect_3d(ax, 0, L, 0, L, z, color="#64748b", lw=0.9, alpha=0.8)
        ax.plot([15.0, 15.0], [0, L], [z, z], color="#94a3b8", lw=0.5, ls="--", alpha=0.4)
        ax.plot([0, L], [15.0, 15.0], [z, z], color="#94a3b8", lw=0.5, ls="--", alpha=0.4)

        # Model horizon box on F2 (+-2 bp) and F3 (+-4 bp)
        if mkey == "5mer_mutmotif":
            a0, a1 = float(OFFSETS.index(-2)), float(OFFSETS.index(2) + 1)
            draw_rect_3d(ax, a0, a1, a0, a1, z + 0.02, color="#34d399", lw=1.6, ls="--", alpha=0.95)
        elif mkey == "9mer_Baymer":
            a0, a1 = float(OFFSETS.index(-4)), float(OFFSETS.index(4) + 1)
            draw_rect_3d(ax, a0, a1, a0, a1, z + 0.02, color="#34d399", lw=1.8, ls="--", alpha=0.95)

        # Draw vertical blue skyscraper pillars from floor fl-1 -> fl for persistent significant pairs!
        if fl > 0:
            pers = sig & sigs[fl - 1]
            py, px = np.where(pers)
            z0, z1 = z_levels[fl - 1], z
            # Brighter pillars for top-level survivors!
            p_col = "#38bdf8" if fl < 3 else "#00f0ff"
            p_lw = 0.85 if fl < 3 else 1.25
            p_alp = 0.48 if fl < 3 else 0.78
            for yi, xi in zip(py, px):
                ax.plot(
                    [xi + 0.5, xi + 0.5],
                    [yi + 0.5, yi + 0.5],
                    [z0 + 0.03, z1 - 0.03],
                    color=p_col,
                    lw=p_lw,
                    alpha=p_alp,
                )

        # Glowing electric-blue / cyan orbs on this floor's significant pairs
        sy, sx = np.where(sig)
        if len(sx) > 0:
            vals = np.log1p(mat[sy, sx])
            sizes = 10.0 + 36.0 * (vals / vmax)
            # Outer cobalt halo
            ax.scatter(
                sx + 0.5, sy + 0.5, np.full(len(sx), z + 0.04),
                s=sizes * 2.1, c="#1d4ed8", alpha=0.32, edgecolors="none", depthshade=False,
            )
            # Bright electric-cyan core
            core_col = "#7dd3fc" if fl < 3 else "#00ffff"
            ax.scatter(
                sx + 0.5, sy + 0.5, np.full(len(sx), z + 0.05),
                s=sizes, c=core_col, alpha=0.95, edgecolors="#0c4a6e", linewidths=0.35, depthshade=False,
            )

        # Floor label on right edge
        n_sig_pairs = int(np.triu(sig, k=1).sum())
        ax.text(
            L + 1.4, L * 0.92, z,
            f"{flabel}\n({n_sig_pairs} pairs)",
            color="#e2e8f0" if fl < 3 else "#38bdf8",
            fontsize=7.8,
            fontweight="bold" if fl == 3 else "normal",
            ha="left", va="center",
        )

    # Crown spires + callouts above Floor 3 for landmark unmodeled interactions!
    idx_map = {o: i for i, o in enumerate(OFFSETS)}
    z_top = z_levels[-1]
    for o1, o2, lbl, dx, dy, dz in callouts:
        xi = idx_map[o2] + 0.5
        yi = idx_map[o1] + 0.5
        ax.plot([xi, xi + dx], [yi, yi + dy], [z_top + 0.05, z_top + dz], color="#00ffff", lw=1.7, alpha=0.95, zorder=90)
        ax.scatter([xi], [yi], [z_top + 0.08], s=36, c="#ffffff", edgecolors="#00ffff", lw=1.2, depthshade=False, zorder=95)
        ax.text(
            xi + dx, yi + dy, z_top + dz + 0.10, lbl,
            color="#e0f2fe", fontsize=8.0, fontweight="bold", ha="center", va="bottom",
            bbox=dict(boxstyle="round,pad=0.22", fc="#0f172a", ec="#00e5ff", alpha=0.95, lw=0.9),
            zorder=100,
        )

    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_zlim(-0.15, z_top + 1.45)
    ax.set_box_aspect((1.0, 1.0, 1.22))
    ax.view_init(elev=elev, azim=azim)

    # Clean dark panes & subtle ticks
    ax.set_facecolor("#0b0e17")
    for pane in (ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane):
        pane.fill = False
        pane.set_edgecolor("#1e293b")
    ax.grid(False)
    ticks = [0.5, 5.5, 10.5, 15.0, 19.5, 24.5, 29.5]
    tlabels = ["-15", "-10", "-5", "0", "+5", "+10", "+15"]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(tlabels, color="#94a3b8", fontsize=6.8)
    ax.set_yticklabels(tlabels, color="#94a3b8", fontsize=6.8)
    ax.set_zticks([])
    ax.set_xlabel("Offset (bp)", color="#cbd5e1", fontsize=8, labelpad=4)
    ax.set_ylabel("Offset (bp)", color="#cbd5e1", fontsize=8, labelpad=4)
    ax.tick_params(axis="x", colors="#64748b", pad=1)
    ax.tick_params(axis="y", colors="#64748b", pad=1)
    ax.set_title(title, color="#f8fafc", fontsize=10.5, fontweight="bold", pad=8)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig = plt.figure(figsize=(18.5, 7.6), facecolor="#0b0e17")
    fig.subplots_adjust(left=0.01, right=0.95, top=0.86, bottom=0.04, wspace=0.14)

    ax1 = fig.add_subplot(1, 3, 1, projection="3d")
    plot_skyscraper_panel(
        ax1, "SBS2",
        "SBS2 (APOBEC3A/B)\n4-nt Hairpin (-5,+2) Pierces 9-mer Roof",
        callouts=[
            (-5, 2, "(-5,+2) 4-nt stem\n(outside ±4 bp)", -3.5, -2.5, 0.85),
            (2, -4, "(-4,+2) 3-nt stem\n(9-mer shrinkage)", 3.0, 3.0, 0.75),
        ],
    )

    ax2 = fig.add_subplot(1, 3, 2, projection="3d")
    plot_skyscraper_panel(
        ax2, "SBS7a",
        "SBS7a (UV Melanoma)\nExtended 5' Tract (-5,-4) Pierces 9-mer Roof",
        callouts=[(-5, -4, "(-5,-4) UV tract\nF2=88.1", 0.0, 0.0, 0.78)],
    )

    ax3 = fig.add_subplot(1, 3, 3, projection="3d")
    plot_skyscraper_panel(
        ax3, "SBS17b",
        "SBS17b (Nucleosome Rotational Phasing)\nTwin 10.3-bp Wings Tower Past ±4 bp",
        callouts=[
            (-8, -7, "(-8,-7) GC trough\nF2=97.5", 0.0, 0.0, 0.80),
            (5, 6, "(+5,+6) GC trough\nF2=82.9", 0.0, 0.0, 0.80),
        ],
    )

    fig.suptitle(
        "WEFT 3D Residual-Audit Skyscrapers: Sequence Epistasis Surviving Progressive Model Horizons (Raw → Order-1 → 5-mer → 9-mer Baymer)",
        color="#f8fafc", fontsize=13, fontweight="bold", y=0.96,
    )
    fig.text(
        0.5, 0.91,
        "Cyan orbs: FWER ≤ 0.05 order-2 residual hits | Vertical neon pillars: interactions persisting across layers | Green dashed boxes: 5-mer (±2 bp) & 9-mer (±4 bp) horizons",
        color="#94a3b8", fontsize=9.2, ha="center",
    )

    out_path = FIG_DIR / "fig_skyscraper_3d.png"
    fig.savefig(out_path, dpi=240, facecolor="#0b0e17")
    plt.close(fig)
    print(f"Saved 3D skyscraper figure to {out_path}")


if __name__ == "__main__":
    main()
