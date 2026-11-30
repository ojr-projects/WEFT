"""Figure 2 (Option A): Conceptual & diagnostic guide to WEFT residual model auditing.

Top row (Simulated 600-site walkthrough, explicitly tagged):
  a  Predictions, residuals (y - p_hat), and Fisher weights w = p_hat(1 - p_hat)
  b  Prediction-quantile banding & centering removes monotone link miscalibration
  c  Single-position residual score test F_1 vs within-band shuffle threshold
  d  Pairwise residual 4x4 interaction peel (F_2) after subtracting single-site effects

Bottom row (Real-data interpretation & diagnostic limits):
  e  Effective information W = sum p_hat(1 - p_hat) on chr9 5'SS (low-weight power trap)
  f  Finite-sample fitting noise (1 + n_test / n_train) across 40 splits & refit-null fix
  g  Regional-proxy warning: megabase GC explains chr18 A>C local window residuals (r = -0.73)
"""
from __future__ import annotations

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np


def expit(x: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(x, -40.0, 40.0)))

from style import (
    ASSETS_DIR,
    BASE_COLORS,
    BG_GREY,
    DARK_GREY,
    DARK_PURPLE,
    FULL_WIDTH_IN,
    GREY,
    INDIGO,
    INK,
    LIGHT_GREY,
    LIGHT_ORANGE,
    LIGHT_PURPLE,
    MM_TO_IN,
    ORANGE,
    PURPLE,
    RES_DIR,
    SLATE,
    TEAL,
    WINE,
    clean_axes,
    draw_base_tile,
    load_json,
    panel_label,
    save_fig,
    setup_rc,
)


def _simulate_walkthrough() -> dict:
    """Deterministic 600-site synthetic walkthrough with a missing single-site and pair effect."""
    rng = np.random.default_rng(20261129)
    n, L = 600, 8
    X = rng.integers(0, 4, size=(n, L))
    # True log-odds: baseline score + missed single-site at pos 2 (A=+0.9) + missed WC pair at (4,6)
    z_known = rng.normal(0.0, 1.1, size=n)
    is_pos2_A = (X[:, 2] == 0).astype(float)
    is_pair46_wc = ((X[:, 4] + X[:, 6]) == 3).astype(float)
    eta_true = z_known + 0.95 * (is_pos2_A - 0.25) + 1.15 * (is_pair46_wc - 0.25)
    p_true = expit(eta_true)
    y = (rng.random(n) < p_true).astype(float)
    # Candidate model knows z_known (slightly miscalibrated link!) but misses pos 2 & pair (4,6)
    p_hat = expit(0.75 * z_known + 0.35)
    u = y - p_hat
    w = p_hat * (1.0 - p_hat)

    # Quantile bands (8 bands for clean illustration)
    edges = np.quantile(p_hat, np.linspace(0, 1, 9))
    edges[0] -= 1e-9
    edges[-1] += 1e-9
    strata = np.clip(np.digitize(p_hat, edges) - 1, 0, 7)

    # Within-band centered u
    u_c = u.copy()
    for s in range(8):
        m = strata == s
        u_c[m] -= (u[m].sum() / max(w[m].sum(), 1e-12)) * w[m]

    # Single-position score F_1 across the 8 positions
    f1 = []
    for j in range(L):
        stat = 0.0
        for b in range(4):
            m = X[:, j] == b
            wb = w[m].sum()
            if wb > 1e-6:
                stat += (u_c[m].sum() ** 2) / wb
        f1.append(stat / 3.0)
    # 300 within-band permutations for shuffle q95
    pmax = []
    for _ in range(300):
        u_sh = u_c.copy()
        w_sh = w.copy()
        for s in range(8):
            idx = np.flatnonzero(strata == s)
            perm = rng.permutation(idx)
            u_sh[idx] = u_c[perm]
            w_sh[idx] = w[perm]
        mx = 0.0
        for j in range(L):
            st = 0.0
            for b in range(4):
                m = X[:, j] == b
                wb = w_sh[m].sum()
                if wb > 1e-6:
                    st += (u_sh[m].sum() ** 2) / wb
            mx = max(mx, st / 3.0)
        pmax.append(mx)
    q95 = float(np.quantile(pmax, 0.95))

    # 4x4 pair residual excess at (4, 6) after removing pos 4 and pos 6 marginals
    mat_mean = np.zeros((4, 4))
    for a in range(4):
        for b in range(4):
            m = (X[:, 4] == a) & (X[:, 6] == b)
            mat_mean[a, b] = u_c[m].sum() / max(w[m].sum(), 1e-9)
    # Double-center to peel order-1 marginals
    mat_peel = mat_mean - mat_mean.mean(axis=1, keepdims=True) - mat_mean.mean(axis=0, keepdims=True) + mat_mean.mean()

    return {
        "p_hat": p_hat, "p_true": p_true, "y": y, "u": u, "u_c": u_c, "w": w,
        "strata": strata, "f1": np.array(f1), "q95": q95, "mat_peel": mat_peel, "X": X,
    }


def _top_title(ax, letter: str, subtitle: str, x: float) -> None:
    """Panel title raised a fixed 13 pt above the axes, with the 'Simulated' tag on its own
    line between title and axes (right-aligned) so tag and subtitle never collide."""
    fig = ax.figure
    ax.apply_aspect()
    h_pt = ax.get_position().height * fig.get_figheight() * 72.0
    panel_label(ax, letter, subtitle, x=x, y=1.0 + 13.0 / h_pt)
    ax.annotate(
        "Simulated", xy=(1.0, 1.0), xycoords="axes fraction", xytext=(0, 2.0), textcoords="offset points",
        ha="right", va="bottom", fontsize=5.2, color=DARK_GREY,
        bbox=dict(boxstyle="round,pad=0.16", fc=BG_GREY, ec=LIGHT_GREY, lw=0.5),
    )


def build_fig2() -> None:
    setup_rc()
    sim = _simulate_walkthrough()
    splicing_sum = load_json(ASSETS_DIR / "splicing_exports/splicing_exports_summary.json")
    b2_hd = load_json(RES_DIR / "b2_spliceai/b2_hard_decoy_5chrom.json")
    fit_splits = load_json(ASSETS_DIR / "fitting_noise_splits.json")
    chr18_diag = load_json(RES_DIR / "a3_germline/a3_chr18_diagnostic.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 168.0 * MM_TO_IN))
    # Two row-specific grids so each row gets enough horizontal gap for its
    # y-tick labels + y-axis labels (prevents labels running into the neighbour panel).
    gs_top = gridspec.GridSpec(
        1, 4, wspace=0.40, width_ratios=[1.22, 1.0, 1.0, 0.95],
        left=0.068, right=0.94, top=0.945, bottom=0.575,
    )
    gs_bot = gridspec.GridSpec(
        1, 3, wspace=0.40,
        left=0.125, right=0.985, top=0.445, bottom=0.075,
    )

    # ==================================================================
    # TOP ROW: Simulated 600-site walkthrough (a, b, c, d)
    # ==================================================================

    # Panel a: Predictions, residuals, and weights across 10 ordered sites
    ax_a = fig.add_subplot(gs_top[0, 0])
    clean_axes(ax_a)
    _top_title(ax_a, "a", "Residuals & weights", x=-0.18)

    ex_p = np.array([0.04, 0.08, 0.16, 0.28, 0.42, 0.54, 0.68, 0.81, 0.91, 0.97])
    ex_y = np.array([0, 0, 1, 0, 1, 0, 1, 1, 1, 1], dtype=float)
    ex_w = ex_p * (1.0 - ex_p)
    xs = np.arange(len(ex_p))
    for i in range(len(ex_p)):
        c = PURPLE if ex_y[i] > ex_p[i] else ORANGE
        ax_a.plot([i, i], [ex_p[i], ex_y[i]], color=c, lw=1.4, zorder=3)
        ax_a.plot([i - 0.28, i + 0.28], [ex_p[i], ex_p[i]], color=INK, lw=1.2, zorder=4)
        ax_a.scatter(i, ex_y[i], s=14, color=c, zorder=5)
        # Clean downward weight bars underneath y=-0.06
        bh = 0.30 * (ex_w[i] / 0.25)
        ax_a.bar(i, -bh, bottom=-0.07, width=0.58, color=SLATE, alpha=0.60, edgecolor=SLATE, lw=0.4)
    ax_a.axhline(0, color=LIGHT_GREY, lw=0.5)
    ax_a.set_ylim(-0.60, 1.12)
    ax_a.set_xlim(-0.7, 9.7)
    ax_a.set_yticks([0.0, 0.5, 1.0])
    ax_a.set_xticks([])
    ax_a.set_ylabel("Outcome y & pred p̂", fontsize=5.8)
    # Two lines so the caption stays inside the axes (one line ran over the y spine)
    ax_a.text(4.5, -0.585, "Weight w = p̂(1−p̂)\n(peaks at p̂=0.5)", ha="center", va="bottom", fontsize=4.9,
              color=SLATE, fontweight="bold", linespacing=1.05)
    # Compact key + residual label in the empty upper-left region, clear of stems
    ax_a.text(-0.58, 0.96, "● y ∈ {0,1}\n— pred p̂", ha="left", va="top", fontsize=4.6,
              color=INK, linespacing=1.15)
    ax_a.text(-0.58, 0.56, "u = y−p̂", ha="left", va="center", fontsize=5.0, color=PURPLE, fontweight="bold")

    # Panel b: Prediction-quantile banding removes link miscalibration
    ax_b = fig.add_subplot(gs_top[0, 1])
    clean_axes(ax_b, grid_axis="y")
    _top_title(ax_b, "b", "Band centering", x=-0.18)

    p_bins = []
    raw_means = []
    cent_means = []
    for s in range(8):
        m = sim["strata"] == s
        p_bins.append(sim["p_hat"][m].mean())
        raw_means.append(sim["u"][m].sum() / sim["w"][m].sum())
        cent_means.append(sim["u_c"][m].sum() / sim["w"][m].sum())
    ax_b.axhline(0.0, color=INK, lw=0.6, ls="--", zorder=2)
    ax_b.plot(p_bins, raw_means, "-o", ms=3.4, color=ORANGE, lw=1.1, label="Raw (miscalibrated)")
    ax_b.plot(p_bins, cent_means, "-s", ms=3.0, color=TEAL, lw=1.1, label="Band-centered")
    ax_b.set_xlabel("Prediction band mean p̂", fontsize=5.8)
    ax_b.set_ylabel("Weighted mean residual", fontsize=5.8)
    ax_b.set_xlim(0.0, 1.0)
    ax_b.set_ylim(-0.9, 0.9)
    ax_b.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=5.0)

    # Panel c: Single-position residual scan F_1 vs shuffle threshold
    ax_c = fig.add_subplot(gs_top[0, 2])
    clean_axes(ax_c, grid_axis="y")
    _top_title(ax_c, "c", "Position scan (F₁)", x=-0.18)

    pos_idx = np.arange(1, 9)
    cols_c = [PURPLE if v > sim["q95"] else LIGHT_GREY for v in sim["f1"]]
    ax_c.bar(pos_idx, sim["f1"], width=0.62, color=cols_c, edgecolor=INK, lw=0.45, zorder=3)
    ax_c.axhline(sim["q95"], color=ORANGE, lw=1.0, ls="--", zorder=4)
    ax_c.text(8.35, sim["q95"] + 0.18, f"shuffle q₉₅ = {sim['q95']:.1f}", ha="right", va="bottom", fontsize=5.0, color=ORANGE)
    ax_c.text(3, sim["f1"][2] + 0.25, "missed\npos 3", ha="center", va="bottom", fontsize=5.1, fontweight="bold", color=DARK_PURPLE)
    ax_c.set_xticks(pos_idx)
    ax_c.set_xlabel("Window position", fontsize=5.8)
    ax_c.set_ylabel("Weighted score F₁", fontsize=5.8)
    ax_c.set_ylim(0, max(sim["f1"].max() * 1.28, sim["q95"] * 1.35))

    # Panel d: 4x4 pairwise residual peel at missed pair (5, 7)
    ax_d = fig.add_subplot(gs_top[0, 3])
    vlim = max(abs(sim["mat_peel"]).max(), 0.45)
    im = ax_d.imshow(sim["mat_peel"], cmap="PuOr", vmin=-vlim, vmax=vlim, aspect="equal")
    bases = ["A", "C", "G", "T"]
    ax_d.set_xticks(range(4))
    ax_d.set_yticks(range(4))
    ax_d.set_xticklabels(bases, fontweight="bold")
    ax_d.set_yticklabels(bases, fontweight="bold")
    for tl, b in zip(ax_d.get_xticklabels(), bases):
        tl.set_color(BASE_COLORS[b])
    for tl, b in zip(ax_d.get_yticklabels(), bases):
        tl.set_color(BASE_COLORS[b])
    ax_d.set_xlabel("Position 7 base", fontsize=5.8)
    ax_d.set_ylabel("Position 5 base", fontsize=5.8)
    wc = {(0, 3), (3, 0), (1, 2), (2, 1)}
    for i in range(4):
        for j in range(4):
            if (i, j) in wc:
                ax_d.add_patch(mpatches.Rectangle((j - 0.47, i - 0.47), 0.94, 0.94, fill=False, ec=INK, lw=0.85))
    cb = fig.colorbar(im, ax=ax_d, fraction=0.055, pad=0.04, shrink=0.84)
    cb.set_label("Pair excess", fontsize=5.2)
    cb.ax.tick_params(labelsize=4.8)
    # Title placed after the colorbar so the equal-aspect heatmap box is final
    _top_title(ax_d, "d", "Pairwise peel (F₂)", x=-0.22)

    # ==================================================================
    # BOTTOM ROW: Real-data diagnostic rules (e, f, g)
    # ==================================================================

    # Panel e: Information weight W trap on chr9 5'SS
    ax_e = fig.add_subplot(gs_bot[0, 0])
    clean_axes(ax_e, grid_axis="x")
    panel_label(ax_e, "e", "Information W governs power (chr9 5'SS)", x=-0.12, y=1.06)

    w_me = splicing_sum["chr9_5ss"]["MaxEntScan"]["total_weight"]
    w_sa = splicing_sum["chr9_5ss"]["SpliceAI_10k"]["total_weight"]
    q95_me = splicing_sum["chr9_5ss"]["MaxEntScan"]["q95_o1"]
    q95_sa = splicing_sum["chr9_5ss"]["SpliceAI_10k"]["q95_o1"]
    diag_chr9 = b2_hd.get("old_chr9_random_power_diagnostic", {})
    # Plot total weight W and planted-effect detection on chr9 vs hard decoys
    labels_e = ["MaxEntScan\n(chr9 random)", "SpliceAI-10k\n(chr9 random)"]
    vals_w = [w_me, w_sa]
    cols_e = [WINE, INDIGO]
    y_e = np.arange(2)
    ax_e.barh(y_e, vals_w, height=0.44, color=cols_e, alpha=0.85, zorder=3)
    for yi, (wv, qv) in enumerate(zip(vals_w, [q95_me, q95_sa])):
        ax_e.text(wv + 35, yi, f"W = {wv:,.0f}\n(q₉₅ = {qv:.1f})", va="center", ha="left", fontsize=5.3, color=INK)
    ax_e.set_yticks(y_e)
    ax_e.set_yticklabels(labels_e, fontsize=5.6)
    ax_e.invert_yaxis()
    ax_e.set_xlim(0, 1950)
    ax_e.set_ylim(1.95, -0.55)
    ax_e.set_xlabel("Total information weight W = Σ p̂(1−p̂)", fontsize=5.8)
    pow_note = (
        "Low-W power warning (chr9 5'SS):\n"
        f"• SpliceAI W = {w_sa:.0f} (top 10 sites\n"
        f"  = {100*splicing_sum['chr9_5ss']['SpliceAI_10k']['top10_sites_u2_frac']:.1f}% of Σu²)\n"
        "• Zero hits cannot rule out small effects;\n"
        "  hard-decoy test in Fig. 6 resolves this"
    )
    ax_e.text(
        0.98, 0.04, pow_note, transform=ax_e.transAxes, ha="right", va="bottom", fontsize=4.9,
        multialignment="left", color=DARK_GREY, bbox=dict(boxstyle="round,pad=0.25", fc="#f8f7fc", ec=INDIGO, lw=0.55),
    )

    # Panel f: Finite-sample fitting noise 1 + n_test / n_train & refit null
    ax_f = fig.add_subplot(gs_bot[0, 1])
    clean_axes(ax_f, grid_axis="y")
    panel_label(ax_f, "f", "Held-out fitting noise (40 splits)", x=-0.12, y=1.06)

    s50 = fit_splits["split_50_50"]
    s90 = fit_splits["split_90_10"]
    groups_f = [
        ("50:50\nraw", s50["empirical_mean_chi2_40reps"], ORANGE, 2.00),
        ("50:50\nrefit", s50["refit_calibrated_ratio_40reps"], TEAL, 1.00),
        ("90:10\nraw", s90["empirical_mean_chi2_40reps"], PURPLE, 1.11),
        ("90:10\nrefit", s90["refit_calibrated_ratio_40reps"], TEAL, 1.00),
    ]
    rng_j = np.random.default_rng(7)
    ax_f.axhline(1.0, color=INK, lw=0.7, ls="--", zorder=2)
    ax_f.axhline(2.0, color=ORANGE, lw=0.65, ls=":", zorder=2)
    ax_f.text(2.0, 2.2, "1 + n_test/n_train = 2.0", ha="center", va="bottom", fontsize=4.9, color=ORANGE,
              bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    ax_f.text(-0.38, 0.97, "nominal\n= 1.0", ha="left", va="top", fontsize=4.8, color=DARK_GREY,
              bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.85))
    for xi, (lbl, vals, col, _) in enumerate(groups_f):
        arr = np.array(vals)
        jit = rng_j.uniform(-0.16, 0.16, size=len(arr))
        ax_f.scatter(xi + jit, arr, s=7, color=col, alpha=0.55, edgecolor="none", zorder=3)
        med = float(np.median(arr))
        ax_f.plot([xi - 0.26, xi + 0.26], [med, med], color=INK, lw=1.4, zorder=4)
    ax_f.set_xticks(range(4))
    ax_f.set_xticklabels([g[0] for g in groups_f], fontsize=5.5)
    ax_f.set_ylabel("Mean score χ² / df (or refit ratio)", fontsize=5.8)
    ax_f.set_ylim(0.45, 3.45)

    # Panel g: Regional-proxy warning (chr18 A>C Mb GC vs residual z)
    ax_g = fig.add_subplot(gs_bot[0, 2])
    clean_axes(ax_g, grid_axis="both")
    panel_label(ax_g, "g", "Regional proxy (chr18 A>C)", x=-0.14, y=1.06)

    mb_rows = chr18_diag["chr18_A>C"]["all_mbs"]
    gc_vals = np.array([r["gc_all"] for r in mb_rows])
    z_vals = np.array([r["z_score"] for r in mb_rows])
    ax_g.axhline(0.0, color=LIGHT_GREY, lw=0.7, zorder=1)
    cols_g = [ORANGE if g < 0.36 else (TEAL if g >= 0.41 else SLATE) for g in gc_vals]
    ax_g.scatter(100 * gc_vals, z_vals, s=16, c=cols_g, edgecolor="white", lw=0.3, zorder=3)
    # Linear fit
    m_slope, b_int = np.polyfit(100 * gc_vals, z_vals, 1)
    x_line = np.linspace(100 * gc_vals.min(), 100 * gc_vals.max(), 50)
    ax_g.plot(x_line, m_slope * x_line + b_int, color=INK, lw=0.9, ls="--", zorder=4)
    r_gc = float(np.corrcoef(gc_vals, z_vals)[0, 1])
    ax_g.set_xlabel("Megabase GC content (%)", fontsize=5.8)
    ax_g.set_ylabel("Megabase residual z-score", fontsize=5.8)
    ax_g.text(
        0.96, 0.94,
        f"r = {r_gc:.2f} (38 Mb bins)\nLocal window hits can\nproxy regional GC\n(full map in Fig. 5)",
        transform=ax_g.transAxes, ha="right", va="top", fontsize=5.0, color=INK,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=LIGHT_GREY, lw=0.5),
    )

    save_fig(fig, "fig2_audit_concept")


if __name__ == "__main__":
    build_fig2()
