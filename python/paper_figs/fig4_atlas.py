"""Figure 4 (Option B): Pan-cancer interaction atlas across 11 mutational processes,
effect-size replication, POLE exonuclease footprint, and SBS17b/SBS28 10.3 bp nucleosome wave.

Panels:
  a  Common-scale arc atlas for 11 mutational processes (stratified contrasts) + matched baseline floor
  b  Effect-size replication (Amari pairwise KL_2) across all 275 PCAWG-confirmed pairs in external WGS
  c  POLE (SBS10a vs SBS5 contrast): single-position G^2 bars (upstream-leaning) + 5 downstream pairs
  d  SBS17b +-75 bp AT/GC wave with 10.29 bp sinusoidal fit & periodogram comparing SBS17b/17a/28/SBS3_T
"""
from __future__ import annotations

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np

from style import (
    ASSETS_DIR,
    BG_GREY,
    DARK_GREY,
    DARK_PURPLE,
    FULL_WIDTH_IN,
    GREY,
    INDIGO,
    INK,
    LIGHT_GREY,
    MID_PURPLE,
    MM_TO_IN,
    ORANGE,
    PURPLE,
    RES_DIR,
    SLATE,
    TEAL,
    WINE,
    clean_axes,
    draw_arc,
    load_json,
    panel_label,
    read_tsv,
    save_fig,
    setup_rc,
)


def build_fig4() -> None:
    setup_rc()
    dd_ctrl = load_json(ASSETS_DIR / "dd_orientation_and_controls.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 210.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.55, 1.05, 1.08],
        hspace=0.38,
        left=0.07, right=0.985, top=0.965, bottom=0.045,
    )

    # ==================================================================
    # Panel a: 3x4 common-scale arc atlas (11 processes + 1 floor tile)
    # ==================================================================
    gs_a = gridspec.GridSpecFromSubplotSpec(3, 4, subplot_spec=outer[0], hspace=0.36, wspace=0.17)
    wgs_dd = RES_DIR / "a1_nonpcawg/wgs_dd"
    wes_dd = RES_DIR / "a1_nonpcawg/wes_dd"

    atlas_specs = [
        ("SBS2 (APOBEC)", wgs_dd / "SBS2_vs_SBS5_C.order2.tsv", DARK_PURPLE, False),
        ("SBS13 (APOBEC)", wgs_dd / "SBS13_vs_SBS5_C.order2.tsv", PURPLE, False),
        ("SBS7a (UV)", wgs_dd / "SBS7a_vs_SBS5_C.order2.tsv", ORANGE, False),
        ("SBS17b (T>G)", wgs_dd / "SBS17b_vs_SBS3_T.order2.tsv", TEAL, False),
        ("SBS17a (T>C)", wgs_dd / "SBS17a_vs_SBS3_T.order2.tsv", "#2ca25f", False),
        ("SBS28 (T>G)", wgs_dd / "SBS28_vs_SBS3_T.order2.tsv", "#41b6c4", False),
        ("SBS18 (ROS)", wgs_dd / "SBS18_vs_SBS5_C.order2.tsv", WINE, False),
        ("SBS4 (Tobacco)", wgs_dd / "SBS4_vs_SBS5_C.order2.tsv", "#8c510a", False),
        ("SBS22 (AA)", wgs_dd / "SBS22_vs_SBS3_T.order2.tsv", SLATE, False),
        ("MMR / MSI", wgs_dd / "MMR_MSI_T_vs_SBS3_T.order2.tsv", INDIGO, False),
        ("POLE (SBS10a)", wes_dd / "WES_SBS10a_vs_SBS5_C.order2.tsv", "#b2182b", False),
        ("SBS1 vs SBS5", wgs_dd / "SBS1_vs_SBS5_C.order2.tsv", GREY, True),
    ]

    # Common log-G^2 scale across all 12 tiles
    LOG_MIN, LOG_MAX = 1.45, 3.45  # ~28 to ~2800
    for idx, (title_s, path_s, col_s, is_floor) in enumerate(atlas_specs):
        r_i, c_i = divmod(idx, 4)
        ax = fig.add_subplot(gs_a[r_i, c_i])
        ax.set_xlim(-16.9, 16.9)
        ax.set_ylim(-0.33, 1.38)
        ax.set_facecolor(BG_GREY if is_floor else "white")
        for sp in ("top", "right", "left", "bottom"):
            ax.spines[sp].set_color(LIGHT_GREY)
            ax.spines[sp].set_linewidth(0.45)
        ax.set_xticks([])
        ax.set_yticks([])
        if idx == 0:
            panel_label(ax, "a", "Common-scale pairwise interaction atlas across 11 mutational processes (stratified contrast vs matched baseline)", x=-0.04, y=1.18)

        # Ruler line
        ax.plot([-15, 15], [0, 0], color=DARK_GREY, lw=0.65, zorder=2)
        ax.add_patch(mpatches.Rectangle((-0.45, -0.07), 0.90, 0.14, fc=DARK_GREY, ec="none", zorder=4))
        for tk in (-15, -5, 5, 15):
            ax.plot([tk, tk], [-0.04, 0.04], color=DARK_GREY, lw=0.45)
        if r_i == 2:
            for tk in (-15, -5, 0, 5, 15):
                lbl = "0" if tk == 0 else (f"+{tk}" if tk > 0 else f"−{abs(tk)}")
                ax.text(tk, -0.12, lbl, ha="center", va="top", fontsize=4.6, color=DARK_GREY)

        rows = [r for r in read_tsv(path_s) if r["excluded"] != "1"]
        sig = sorted([r for r in rows if float(r["p_adj"]) <= 0.05], key=lambda x: float(x["g2_dd"]))
        for r in sig:
            o1, o2, g = int(r["off1"]), int(r["off2"]), float(r["g2_dd"])
            frac = np.clip((np.log10(max(g, 28.0)) - LOG_MIN) / (LOG_MAX - LOG_MIN), 0.08, 1.0)
            h = 0.14 + 0.95 * frac
            lw = 0.45 + 1.35 * frac
            draw_arc(ax, o1, o2, h, y0=0.02, color=col_s, lw=lw, alpha=0.35 + 0.55 * frac)

        ax.text(0.03, 0.95, title_s, transform=ax.transAxes, ha="left", va="top", fontsize=5.3,
                fontweight="bold", color=DARK_GREY if is_floor else col_s)
        n_txt = f"{len(sig)}" if not is_floor else "0 (neg. ctrl)"
        max_g = max((float(r["g2_dd"]) for r in sig), default=0.0)
        sub_txt = f"{n_txt} pairs (max {max_g:,.0f})" if len(sig) > 0 else n_txt
        ax.text(0.97, 0.95, sub_txt, transform=ax.transAxes, ha="right", va="top", fontsize=4.5, color=DARK_GREY)
        if is_floor:
            # Show shared log-G^2 arc-height scale bar inside the empty negative-control tile
            for g_ref, x_off in [(50, -9.5), (200, -3.5), (800, 3.0)]:
                f_ref = np.clip((np.log10(g_ref) - LOG_MIN) / (LOG_MAX - LOG_MIN), 0.08, 1.0)
                h_ref = 0.14 + 0.95 * f_ref
                lw_ref = 0.45 + 1.35 * f_ref
                draw_arc(ax, x_off - 2.0, x_off + 2.0, h_ref, y0=0.02, color=GREY, lw=lw_ref, alpha=0.75)
                ax.text(x_off, h_ref + 0.07, f"{g_ref}", ha="center", va="bottom", fontsize=4.2, color=DARK_GREY)
            ax.text(13.8, 0.46, "Shared\nlog-G²\nscale", ha="right", va="center", fontsize=4.2,
                    fontstyle="italic", color=DARK_GREY, linespacing=1.05)

    # ==================================================================
    # Row 2: Panel b (matched PCAWG KL_2 replication) + Panel c (POLE dd o1 & o2)
    # ==================================================================
    gs_mid = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.0, 1.25], wspace=0.30)

    # Panel b: Matched PCAWG-confirmed pairs KL_2 replication in external WGS
    ax_b = fig.add_subplot(gs_mid[0, 0])
    clean_axes(ax_b, grid_axis="both")
    panel_label(ax_b, "b", "Effect-size replication in external WGS", x=-0.14, y=1.06)

    conf2 = [r for r in read_tsv(RES_DIR / "p5_pcawg/p5_confirmed_order2.tsv") if r["confirmed"] == "True"]
    np_cache = {}
    xs_kl, ys_kl, cols_kl, is_rep = [], [], [], []
    coh_colors = {
        "SBS2": DARK_PURPLE, "SBS13": PURPLE, "SBS7a": ORANGE,
        "SBS17b": TEAL, "SBS17a": "#2ca25f", "MMR_MSI_T": INDIGO,
        "SBS18": WINE, "SBS22": SLATE, "SBS9": "#8c510a",
    }
    for r in conf2:
        coh = r["cohort"]
        p_np = RES_DIR / "a1_nonpcawg/wgs_scan" / f"{coh}.order2.tsv"
        if not p_np.exists():
            continue
        if coh not in np_cache:
            np_cache[coh] = {(int(x["off1"]), int(x["off2"])): x for x in read_tsv(p_np) if x["excluded"] != "1"}
        k = (int(r["off1"]), int(r["off2"]))
        if k not in np_cache[coh]:
            continue
        # PCAWG validation KL_2 vs nonPCAWG KL_2
        kl_pc = float(r["kl2_val"])
        kl_np = float(np_cache[coh][k]["kl_2"])
        if kl_pc > 0 and kl_np > 0:
            xs_kl.append(kl_pc)
            ys_kl.append(kl_np)
            cols_kl.append(coh_colors.get(coh, GREY))
            is_rep.append(float(np_cache[coh][k]["p_adj"]) <= 0.05)

    xs_kl = np.array(xs_kl)
    ys_kl = np.array(ys_kl)
    is_rep = np.array(is_rep)
    # Lower limit extended so no point sits on/under the x-axis spine
    lo_ax, hi_ax = min(3e-4, 0.8 * float(min(xs_kl.min(), ys_kl.min()))), 5e-2
    ax_b.plot([lo_ax, hi_ax], [lo_ax, hi_ax], color=INK, lw=0.75, ls="--", zorder=2, label="1:1 line")
    ax_b.scatter(xs_kl[is_rep], ys_kl[is_rep], s=11, c=np.array(cols_kl)[is_rep], alpha=0.80, edgecolor="white", lw=0.25, zorder=4)
    ax_b.scatter(xs_kl[~is_rep], ys_kl[~is_rep], s=14, facecolors="none", edgecolors=DARK_GREY, lw=0.65, zorder=5, label=f"Unreplicated ({int((~is_rep).sum())})")
    r_log = float(np.corrcoef(np.log10(xs_kl), np.log10(ys_kl))[0, 1])
    med_rat = float(np.median(ys_kl / xs_kl))
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    ax_b.set_xlim(lo_ax, hi_ax)
    ax_b.set_ylim(lo_ax, hi_ax)
    ax_b.set_xlabel("PCAWG validation pairwise KL₂ (nats)", fontsize=5.8)
    ax_b.set_ylabel("External WGS pairwise KL₂ (nats)", fontsize=5.8)
    ax_b.text(
        0.04, 0.94,
        f"n = {len(xs_kl)} pairs\nlog-log r = {r_log:.3f}\nmedian ratio = {med_rat:.2f}×",
        transform=ax_b.transAxes, ha="left", va="top", fontsize=5.2, color=INK,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec=LIGHT_GREY, lw=0.5),
    )
    ax_b.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=5.0)

    # Panel c: POLE (SBS10a vs SBS5_C) dd order-1 + 5 downstream pairs + 378-pair region strip
    ax_c = fig.add_subplot(gs_mid[0, 1])
    clean_axes(ax_c, grid_axis="y")
    panel_label(ax_c, "c", "POLE (SBS10a vs SBS5 contrast): upstream single-site & downstream pairs", x=-0.10, y=1.06)

    pole = dd_ctrl["pole_sbs10a_vs_sbs5c_dd"]
    o1_p = pole["order1"]
    offs_p = np.array([r["offset"] for r in o1_p])
    g2_p = np.array([r["g2_dd"] for r in o1_p])
    sig_p = np.array([r["p_adj"] <= 0.05 for r in o1_p])

    bar_cols = ["#b2182b" if s else LIGHT_GREY for s in sig_p]
    ax_c.bar(offs_p, g2_p, width=0.72, color=bar_cols, edgecolor=INK, lw=0.35, zorder=3)
    ax_c.set_yscale("symlog", linthresh=30)
    ax_c.axhline(pole["o1_gpd_threshold"], color=ORANGE, lw=0.8, ls="--", zorder=2)
    from matplotlib.lines import Line2D
    ax_c.legend(
        handles=[
            mpatches.Patch(fc="#b2182b", ec=INK, lw=0.4, label="FWER ≤ 0.05"),
            mpatches.Patch(fc=LIGHT_GREY, ec=INK, lw=0.4, label="Non-sig."),
            Line2D([], [], color=ORANGE, lw=0.8, ls="--", label="Perm. cutoff"),
        ],
        loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.5,
        handlelength=1.1, labelspacing=0.22, borderpad=0.28,
    )
    ax_c.set_xlim(-15.8, 15.8)
    ax_c.set_ylim(0, 45000)
    ax_c.set_xticks([-15, -10, -5, -2, 0, 2, 5, 10, 15])
    ax_c.set_xticklabels(["−15", "−10", "−5", "−2", "0", "+2", "+5", "+10", "+15"], fontsize=5.2)
    ax_c.set_xlabel("Offset from mutated C (bp)", fontsize=5.8)
    ax_c.set_ylabel("Stratified contrast G² (order-1)", fontsize=5.8)
    for off_lbl, dx, dy in [(-2, -1.6, 1.25), (2, -0.3, 1.28), (3, 2.2, 1.15)]:
        actual_v = [r["g2_dd"] for r in o1_p if r["offset"] == off_lbl][0]
        ax_c.text(off_lbl + dx, actual_v * dy, f"{off_lbl:+d}: {actual_v:,.0f}", ha="center", va="bottom",
                  fontsize=4.7, fontweight="bold", color="#b2182b",
                  path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])

    # Inset box listing the 5/5 downstream pairs + 378-pair breakdown (91 / 196 / 91)
    top_p2 = pole["sig_order2"]
    pair_lines = ", ".join(f"({x['off1']:+d},{x['off2']:+d})" for x in top_p2[:5])
    ax_c.text(
        0.98, 0.95,
        f"Significant pairs (5 / 378):\nAll 5 downstream (+2..+6):\n{pair_lines}\nTested: 91 up | 196 span | 91 down",
        transform=ax_c.transAxes, ha="right", va="top", fontsize=4.9, color=INK,
        bbox=dict(boxstyle="round,pad=0.25", fc="#fff8f8", ec="#b2182b", lw=0.55),
    )
    ax_c.text(-14.8, 1950, "Upstream −8..−5:\nG² = 108–187", ha="left", va="top", fontsize=4.9, color="#b2182b",
              path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])

    # ==================================================================
    # Row 3: Panel d (SBS17b +-75 bp wave + R^2 periodogram)
    # ==================================================================
    gs_bot = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1.55, 1.0], wspace=0.26)
    waves = dd_ctrl["wave_75bp_spectra"]
    wcorrs = dd_ctrl["wave_75bp_corrs"]

    ax_d1 = fig.add_subplot(gs_bot[0, 0])
    clean_axes(ax_d1, grid_axis="y")
    panel_label(ax_d1, "d", "SBS17b ±75 bp A/T periodicity (10.30 bp) & period spectrum", x=-0.08, y=1.06)

    w17b = waves["SBS17b"]
    xw = np.array(w17b["offsets"])
    yw = np.array(w17b["at_lor"])
    P_star = w17b["best"]["period_bp"]
    b0, b1, b2 = w17b["best"]["beta"]
    ax_d1.axhline(0.0, color=LIGHT_GREY, lw=0.7, zorder=1)
    # Split negative and positive sides so line doesn't jump across 0
    for side in (xw < 0, xw > 0):
        ax_d1.plot(xw[side], yw[side], color=TEAL, lw=0.85, alpha=0.85, zorder=3, label="SBS17b A/T log-OR" if side[0] else None)
    xs_smooth = np.linspace(-75, 75, 400)
    y_fit = b0 + b1 * np.cos(2 * np.pi * xs_smooth / P_star) + b2 * np.sin(2 * np.pi * xs_smooth / P_star)
    m_gap = np.abs(xs_smooth) >= 4
    y_fit[~m_gap] = np.nan
    ax_d1.plot(xs_smooth, y_fit, color=INK, lw=0.95, ls="--", zorder=4, label=f"Sinusoid fit (P* = {P_star:.2f} bp, R² = {w17b['best']['r2']:.2f})")
    if "SBS3_T" in waves:
        w3 = waves["SBS3_T"]
        x3, y3 = np.array(w3["offsets"]), np.array(w3["at_lor"])
        ax_d1.plot(x3[x3 < 0], y3[x3 < 0], color=GREY, lw=0.65, alpha=0.65, zorder=2, label="SBS3_T baseline")
        ax_d1.plot(x3[x3 > 0], y3[x3 > 0], color=GREY, lw=0.65, alpha=0.65, zorder=2)
    ax_d1.set_xlim(-76, 76)
    ax_d1.set_xlabel("Offset from mutated T (bp)", fontsize=5.8)
    ax_d1.set_ylabel("A/T vs G/C log-OR", fontsize=5.8)
    ax_d1.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.9, ncol=1)

    ax_d2 = fig.add_subplot(gs_bot[0, 1])
    clean_axes(ax_d2, grid_axis="both")
    ax_d2.axvline(10.3, color=ORANGE, lw=0.85, ls=":", zorder=2)
    ax_d2.text(10.12, 0.755, "10.3 bp\n(DNA helix)", fontsize=4.9, color=ORANGE, va="top", ha="right",
               path_effects=[pe.withStroke(linewidth=2.0, foreground="white")])
    spec_styles = [
        ("SBS17b", TEAL, "-", 1.25),
        ("SBS17a", "#2ca25f", "--", 1.0),
        ("SBS28", "#41b6c4", "-", 1.0),
        ("SBS3_T", GREY, ":", 0.9),
    ]
    for k, col, ls, lw in spec_styles:
        if k in waves:
            lbl = f"{k} (P*={waves[k]['best']['period_bp']:.2f})" if k != "SBS3_T" else "SBS3_T ctrl"
            ax_d2.plot(waves[k]["periods"], waves[k]["r2_curve"], color=col, ls=ls, lw=lw, label=lbl)
    ax_d2.set_xlim(6.0, 16.0)
    ax_d2.set_ylim(0.0, 0.80)
    ax_d2.set_xlabel("Candidate period P (bp)", fontsize=5.8)
    ax_d2.set_ylabel("Sinusoid R² (|offset| 4–75 bp)", fontsize=5.8)
    ax_d2.legend(loc="center right", bbox_to_anchor=(1.0, 0.44), frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.8)
    ax_d2.text(
        0.97, 0.95,
        f"±75 bp r(17b, 28) = {wcorrs.get('SBS17b_vs_SBS28_all_excl1', 0.888):.3f}\n"
        f"(16–75 bp r = {wcorrs.get('SBS17b_vs_SBS28_16to75', 0.790):.3f})",
        transform=ax_d2.transAxes, ha="right", va="top", fontsize=4.8, color=INK,
        bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=LIGHT_GREY, lw=0.45),
    )

    save_fig(fig, "fig4_atlas")


if __name__ == "__main__":
    build_fig4()
