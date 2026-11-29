"""6-Floor Strictly Nested Contiguous k-mer Wall -> WEFT 3D Skyscraper Visualization.

Floors (strictly nested contiguous k-mer expansion + WEFT sparse roof):
  F0: 3-mer  (±1 bp, 16 states — SBS96 baseline)
  F1: 5-mer  (±2 bp, 256 states — mutation_motif)
  F2: 7-mer  (±3 bp, 4,096 states)
  F3: 9-mer  (±4 bp, 65,536 states — Baymer)
  F4: 11-mer (±5 bp, 1,048,576 states — exponential sparsity wall!)
  F5: WEFT Sparse Order-1+2 (±15 bp, ~200-800 params — clears the roof!)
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
LAYER_DIR = REPO_ROOT / "benchmarks" / "results" / "p6_skyscraper_layers"
FIG_DIR = REPO_ROOT / "benchmarks" / "results" / "figures"

OFFSETS = list(range(-15, 0)) + list(range(1, 16))
L = len(OFFSETS)


def read_o2(cohort: str, key: str) -> tuple[np.ndarray, np.ndarray]:
    idx_map = {o: i for i, o in enumerate(OFFSETS)}
    mat = np.zeros((L, L), dtype=np.float64)
    sig = np.zeros((L, L), dtype=bool)
    with open(LAYER_DIR / f"{cohort}_{key}.order2.tsv", "r", encoding="utf-8") as f:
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
    ax.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], [z, z, z, z, z], **kwargs)


def plot_tower(ax, cohort: str, title: str, meta_rows: list[dict], elev: float = 21, azim: float = -54) -> None:
    keys = ["3mer", "5mer", "7mer", "9mer", "11mer", "WEFT"]
    horizons = [1, 2, 3, 4, 5, None]
    z_levels = [0.0, 1.15, 2.30, 3.45, 4.60, 5.95]

    mats, sigs = [], []
    for k in keys:
        m, s = read_o2(cohort, k)
        mats.append(m)
        sigs.append(s)

    vmax = max(float(np.log1p(mats[0].max())), 1.0)
    cmap = plt.get_cmap("magma")
    Xg, Yg = np.meshgrid(np.arange(L + 1, dtype=float), np.arange(L + 1, dtype=float))

    # Corner vertical structural columns
    for cx in (0.0, float(L)):
        for cy in (0.0, float(L)):
            ax.plot([cx, cx], [cy, cy], [z_levels[0], z_levels[-1]], color="#334155", lw=0.65, ls=":", alpha=0.55)

    for fl, (k, h, z, mat, sig, mrow) in enumerate(zip(keys, horizons, z_levels, mats, sigs, meta_rows)):
        disp = np.log1p(np.maximum(mat, 0.0)) / vmax
        rgba = cmap(np.clip(disp, 0.0, 1.0))
        is_roof = (k == "WEFT")
        alpha_grid = (0.11 if not is_roof else 0.16) + 0.46 * np.power(np.clip(disp, 0.0, 1.0), 0.75)
        i_m1, i_p1 = OFFSETS.index(-1), OFFSETS.index(1)
        alpha_grid[i_m1, :] = 0.06
        alpha_grid[:, i_m1] = 0.06
        alpha_grid[i_p1, :] = 0.06
        alpha_grid[:, i_p1] = 0.06
        np.fill_diagonal(alpha_grid, 0.09)
        rgba[..., 3] = alpha_grid

        ax.plot_surface(
            Xg, Yg, np.full_like(Xg, z),
            facecolors=rgba, rstride=1, cstride=1, shade=False, antialiased=False,
        )

        # Floor glass perimeter (bright gold/emerald accent on WEFT penthouse roof!)
        edge_col = "#34d399" if is_roof else ("#f59e0b" if k == "11mer" else "#64748b")
        edge_lw = 1.4 if is_roof else (1.1 if k == "11mer" else 0.8)
        draw_rect_3d(ax, 0, L, 0, L, z, color=edge_col, lw=edge_lw, alpha=0.85)
        ax.plot([15.0, 15.0], [0, L], [z, z], color="#94a3b8", lw=0.45, ls="--", alpha=0.35)
        ax.plot([0, L], [15.0, 15.0], [z, z], color="#94a3b8", lw=0.45, ls="--", alpha=0.35)

        # Expanding green contiguous k-mer horizon box (h = 1, 2, 3, 4, 5)!
        if h is not None and h >= 2:
            a0, a1 = float(OFFSETS.index(-h)), float(OFFSETS.index(h) + 1)
            box_col = "#f59e0b" if h == 5 else "#34d399"
            draw_rect_3d(ax, a0, a1, a0, a1, z + 0.02, color=box_col, lw=1.45, ls="--", alpha=0.92)

        # Vertical neon pillars connecting persistent blue dots between floor fl-1 and floor fl!
        if fl > 0:
            pers = sig & sigs[fl - 1]
            py, px = np.where(pers)
            z0, z1 = z_levels[fl - 1], z
            p_col = "#00f0ff" if fl == 4 else "#38bdf8"
            p_lw = 1.15 if fl == 4 else 0.80
            p_alp = 0.72 if fl == 4 else 0.45
            for yi, xi in zip(py, px):
                ax.plot([xi + 0.5, xi + 0.5], [yi + 0.5, yi + 0.5], [z0 + 0.03, z1 - 0.03],
                        color=p_col, lw=p_lw, alpha=p_alp)

        # Glowing electric-blue orbs for FWER<=0.05 pairs on this floor
        sy, sx = np.where(sig)
        if len(sx) > 0:
            vals = np.log1p(mat[sy, sx])
            sizes = 8.0 + 30.0 * (vals / vmax)
            ax.scatter(
                sx + 0.5, sy + 0.5, np.full(len(sx), z + 0.04),
                s=sizes * 2.0, c="#1d4ed8", alpha=0.28, edgecolors="none", depthshade=False,
            )
            ax.scatter(
                sx + 0.5, sy + 0.5, np.full(len(sx), z + 0.05),
                s=sizes, c="#00ffff" if fl == 4 else "#7dd3fc", alpha=0.95,
                edgecolors="#0c4a6e", linewidths=0.3, depthshade=False,
            )

        # Floor callout on right side: k-mer name, pair count, and held-out Log-Loss!
        n_p = mrow["sig_o2"]
        pw = "pair" if n_p == 1 else "pairs"
        ll = mrow["val_ll"]
        if is_roof:
            txt = f"WEFT sparse ({mrow['n_states']}p)\n{n_p} {pw} | LL={ll:.4f}"
            tcol = "#34d399"
        elif k == "11mer":
            txt = f"11-mer (±5, 1.05M)\n{n_p} {pw} | LL={ll:.4f}"
            tcol = "#fbbf24"
        else:
            st_lbl = {16: "16", 256: "256", 4096: "4k", 65536: "65k"}[mrow["n_states"]]
            txt = f"{mrow['label']} ({st_lbl})\n{n_p} {pw} | LL={ll:.4f}"
            tcol = "#cbd5e1"
        ax.text(
            L + 3.0, L * 0.92, z, txt,
            color=tcol, fontsize=7.5, fontweight="bold" if (is_roof or k == "11mer") else "normal",
            ha="left", va="center",
        )

    ax.set_xlim(0, L)
    ax.set_ylim(0, L)
    ax.set_zlim(-0.15, z_levels[-1] + 0.45)
    ax.set_box_aspect((1.0, 1.0, 1.55), zoom=1.12)
    ax.view_init(elev=elev, azim=azim)
    ax.set_facecolor("#0b0e17")
    for pane in (ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane):
        pane.fill = False
        pane.set_edgecolor("#1e293b")
    ax.grid(False)
    ticks = [0.5, 5.5, 10.5, 15.0, 19.5, 24.5, 29.5]
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels(["-15", "-10", "-5", "0", "+5", "+10", "+15"], color="#94a3b8", fontsize=6.8)
    ax.set_yticklabels(["-15", "-10", "-5", "0", "+5", "+10", "+15"], color="#94a3b8", fontsize=6.8)
    ax.set_zticks([])
    ax.set_xlabel("Offset (bp)", color="#cbd5e1", fontsize=8.0, labelpad=3)
    ax.set_ylabel("Offset (bp)", color="#cbd5e1", fontsize=8.0, labelpad=3)
    ax.set_title(title, color="#f8fafc", fontsize=10.6, fontweight="bold", pad=-4)


def main() -> None:
    summary = json.loads((LAYER_DIR / "nested_skyscraper_summary.json").read_text())
    FIG_DIR.mkdir(parents=True, exist_ok=True)

    fig = plt.figure(figsize=(19.4, 9.0), facecolor="#0b0e17")
    fig.subplots_adjust(left=0.005, right=0.915, top=0.86, bottom=0.075, wspace=0.21)

    specs = [
        ("SBS2", "SBS2 (APOBEC3A/B)\n9→11-mer Stalls on Hairpins; WEFT Clears Roof"),
        ("SBS7a", "SBS7a (UV Melanoma)\n11-mer Hits Sparsity Wall; WEFT Clears Roof"),
        ("SBS17b", "SBS17b (10.29-bp Periodic A/T Phasing)\nContiguous k-mers Stall; WEFT Clears Skyscraper"),
    ]
    for i, (coh, ttl) in enumerate(specs):
        ax = fig.add_subplot(1, 3, i + 1, projection="3d")
        plot_tower(ax, coh, ttl, summary[coh])

    fig.suptitle(
        "The Exponential Wall of Contiguous k-mers vs. WEFT Sparse 4² Tensors (Strictly Nested 3 → 5 → 7 → 9 → 11-mer → WEFT)",
        color="#f8fafc", fontsize=13.6, fontweight="bold", y=0.965,
    )
    fig.text(
        0.5, 0.922,
        "Trained on 90% PCAWG windows, audited on 10% held-out windows (1.11× fitting-noise control) | LL = held-out Bernoulli log-loss (lower is better)",
        color="#94a3b8", fontsize=9.2, ha="center",
    )

    # Compact bottom legend bar + magma intensity strip
    cax = fig.add_axes([0.15, 0.032, 0.14, 0.014])
    grad = np.linspace(0, 1, 256).reshape(1, -1)
    cax.imshow(grad, aspect="auto", cmap="magma")
    cax.set_yticks([])
    cax.set_xticks([0, 128, 255])
    cax.set_xticklabels(["0", "mid", "max"], color="#94a3b8", fontsize=7.5)
    cax.set_title("Residual Pair log(1 + F₂) Intensity", color="#cbd5e1", fontsize=7.8, pad=3)
    for sp in cax.spines.values():
        sp.set_edgecolor("#334155")

    fig.text(
        0.32, 0.036,
        "● Cyan orbs: residual pairs at FWER ≤ 0.05 (Westfall–Young)    |    │ Neon shafts: pairs surviving across floors    |    ┄ Green/Gold boxes: ±2..±5 bp k-mer horizons    |    ▭ Emerald roof: WEFT sparse model",
        color="#cbd5e1", fontsize=8.3, ha="left", va="center",
    )

    out_path = FIG_DIR / "fig_skyscraper_3d.png"
    fig.savefig(out_path, dpi=240, facecolor="#0b0e17")
    plt.close(fig)
    print(f"Saved 6-floor nested skyscraper to {out_path}")


if __name__ == "__main__":
    main()
