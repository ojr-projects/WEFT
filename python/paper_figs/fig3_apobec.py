"""Figure 3 (Option A): APOBEC DNA hairpin geometry, corrected 4-triplet partner switch,
and hairpin-independent downstream divergence between SBS2 and SBS13.

Panels:
  a  DNA stem-loop schematic in repository coordinates (mutated C at 0; closing pair -3,+1; stem -4,+2 .. -8,+6)
  b  Real 4x4 interaction log-OR matrices at (-3,+1) and (-4,+2) for SBS2 vs matched SBS5 baseline
  c  Stem-length monotonic dose-response (L = 0..5 bp) for SBS2, SBS13 vs SBS1, SBS5 controls (with counts)
  d  Corrected order-3 (-4,-3,+2) anatomy: base -3 switches to the Watson-Crick partner of +1 across all 4 TCN triplets
  e  Stratified SBS2 vs SBS13 contrast arc map (+2..+8 downstream divergence; shared hairpin cancelled)
  f  (+2,+3) 16-cell SBS2 vs SBS13 contrast heatmap + restriction control ladder (P>=0.95, no-stem, TCA no-stem)
"""
from __future__ import annotations

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

from style import (
    ASSETS_DIR,
    BASE_COLORS,
    BG_GREY,
    DARK_GREY,
    DARK_PURPLE,
    FULL_WIDTH_IN,
    GREY,
    INK,
    LIGHT_GREY,
    LIGHT_PURPLE,
    MID_PURPLE,
    MM_TO_IN,
    ORANGE,
    PURPLE,
    RES_DIR,
    SLATE,
    TEAL,
    clean_axes,
    draw_arc,
    draw_base_tile,
    load_json,
    panel_label,
    read_tsv,
    save_fig,
    setup_rc,
)


def build_fig3() -> None:
    setup_rc()
    apobec = load_json(ASSETS_DIR / "apobec_dissection.json")
    a2 = load_json(RES_DIR / "a2_mechanistic/a2_summary.json")
    dd_213_np = [r for r in read_tsv(RES_DIR / "a1_nonpcawg/wgs_dd/SBS2_vs_SBS13.order2.tsv") if r["excluded"] != "1"]

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 206.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.22, 1.12, 1.18],
        hspace=0.46,
        left=0.055, right=0.985, top=0.965, bottom=0.045,
    )
    gs0 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[0], width_ratios=[1.0, 1.38, 1.12], wspace=0.34)
    gs2 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], width_ratios=[1.35, 1.15, 0.82], wspace=0.48)

    # ------------------------------------------------------------------
    # Panel a: Hairpin schematic in exact repository coordinates
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs0[0, 0])
    ax_a.set_xlim(-2.6, 2.8)
    ax_a.set_ylim(-0.4, 7.6)
    ax_a.axis("off")
    panel_label(ax_a, "a", "APOBEC DNA hairpin coordinates", x=-0.08, y=1.02)

    # Loop apex at top: -2 (A), -1 (T), 0 (mutated C)
    loop_coords = [
        (-1.15, 6.25, "A", "−2", None),
        (0.00, 6.85, "T", "−1", None),
        (1.15, 6.25, "C", "0*", DARK_PURPLE),
    ]
    # Backbone curve connecting stem to loop
    ax_a.plot([-1.05, -1.05, -1.15, 0.0, 1.15, 1.05, 1.05], [0.55, 5.15, 6.25, 6.85, 6.25, 5.15, 0.55],
              color=LIGHT_GREY, lw=2.2, zorder=1, solid_capstyle="round")

    for x, y, b, lbl, ec in loop_coords:
        draw_base_tile(ax_a, x, y, b, w=0.66, h=0.62, fontsize=5.6, edge=ec, edge_lw=1.4)
        ax_a.text(x, y + 0.45, lbl, ha="center", va="bottom", fontsize=5.2,
                  fontweight="bold" if lbl == "0*" else "normal",
                  color=DARK_PURPLE if lbl == "0*" else DARK_GREY)

    # Stem rungs from top (closing pair -3,+1) down to (-8,+6)
    rungs = [
        (5.05, "T", "−3", "A", "+1", "closing pair (matched +1)", TEAL),
        (4.15, "G", "−4", "C", "+2", "stem rung 1 (strongest)", DARK_PURPLE),
        (3.25, "C", "−5", "G", "+3", "stem rung 2", PURPLE),
        (2.35, "A", "−6", "T", "+4", "stem rung 3", MID_PURPLE),
        (1.45, "T", "−7", "A", "+5", "stem rung 4", MID_PURPLE),
        (0.55, "G", "−8", "C", "+6", "stem rung 5", LIGHT_GREY),
    ]
    for y, bl, ll, br, lr, note, col in rungs:
        # Hydrogen-bond dashed rung
        ax_a.plot([-0.68, 0.68], [y, y], color=col, lw=1.2 if col != LIGHT_GREY else 0.8, ls=":", zorder=2)
        draw_base_tile(ax_a, -1.05, y, bl, w=0.64, h=0.58, fontsize=5.3)
        draw_base_tile(ax_a, 1.05, y, br, w=0.64, h=0.58, fontsize=5.3)
        ax_a.text(-1.55, y, ll, ha="right", va="center", fontsize=5.2, color=DARK_GREY)
        ax_a.text(1.52, y, lr, ha="left", va="center", fontsize=5.2, color=DARK_GREY)
    # Caption sits inside the loop, clear of the backbone and the closing-pair rung
    ax_a.text(0.0, 5.66, "3-nt loop\n(−2, −1, 0)", ha="center", va="center", fontsize=5.0, fontstyle="italic",
              color=DARK_GREY, linespacing=1.05)
    ax_a.text(0.0, -0.22, "Watson–Crick stem pairs: (−3,+1) to (−8,+6)", ha="center", va="bottom", fontsize=5.1, color=DARK_PURPLE)

    # ------------------------------------------------------------------
    # Panel b: Real 4x4 interaction matrices (-3,+1) & (-4,+2) vs SBS5
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs0[0, 1])
    ax_b.set_xlim(-0.6, 8.9)
    ax_b.set_ylim(-2.45, 9.2)
    ax_b.axis("off")
    panel_label(ax_b, "b", "Real 4×4 interaction log-OR", x=-0.04, y=1.02)

    bases = ["A", "C", "G", "T"]
    wc = {(0, 3), (3, 0), (1, 2), (2, 1)}
    blocks = [
        ("SBS2 (−3, +1)", apobec["tables_4x4_pcawg_val"]["SBS2"]["(-3,+1)"]["lor_int_4x4"], 0.0, 4.7),
        ("SBS2 (−4, +2)", apobec["tables_4x4_pcawg_val"]["SBS2"]["(-4,+2)"]["lor_int_4x4"], 4.5, 4.7),
        ("SBS5 (−3, +1)", apobec["tables_4x4_pcawg_val"]["SBS5_C"]["(-3,+1)"]["lor_int_4x4"], 0.0, -0.2),
        ("SBS5 (−4, +2)", apobec["tables_4x4_pcawg_val"]["SBS5_C"]["(-4,+2)"]["lor_int_4x4"], 4.5, -0.2),
    ]
    cmap_puor = plt.cm.PuOr
    for title_b, mat_l, x0, y0 in blocks:
        mat = np.array(mat_l)
        ax_b.text(x0 + 2.0, y0 + 4.18, title_b, ha="center", va="bottom", fontsize=5.4,
                  fontweight="bold" if "SBS2" in title_b else "normal",
                  color=DARK_PURPLE if "SBS2" in title_b else DARK_GREY)
        for i in range(4):
            if x0 == 0.0:
                ax_b.text(x0 - 0.16, y0 + 3 - i + 0.5, bases[i], ha="right", va="center", fontsize=5.0,
                          fontweight="bold", color=BASE_COLORS[bases[i]])
            for j in range(4):
                if y0 < 1.0 and i == 3:
                    ax_b.text(x0 + j + 0.5, y0 - 0.25, bases[j], ha="center", va="top", fontsize=5.0,
                              fontweight="bold", color=BASE_COLORS[bases[j]])
                v = np.clip(mat[i, j], -0.55, 0.55)
                fc = cmap_puor((v + 0.55) / 1.10)
                ec = INK if (i, j) in wc else "white"
                lw = 0.85 if (i, j) in wc else 0.3
                ax_b.add_patch(mpatches.Rectangle((x0 + j, y0 + 3 - i), 1.0, 1.0, fc=fc, ec=ec, lw=lw))
                ax_b.text(x0 + j + 0.5, y0 + 3 - i + 0.5, f"{mat[i,j]:+.2f}", ha="center", va="center",
                          fontsize=4.1, color="white" if abs(v) > 0.24 else INK)
    # Compact horizontal colorbar for interaction log-OR ([-0.55, +0.55])
    cb_xs = np.linspace(1.6, 6.9, 64)
    for ci_i in range(len(cb_xs) - 1):
        frac_c = ci_i / (len(cb_xs) - 2)
        ax_b.add_patch(mpatches.Rectangle((cb_xs[ci_i], -1.32), cb_xs[ci_i + 1] - cb_xs[ci_i] + 0.01, 0.30,
                                          fc=cmap_puor(frac_c), ec="none"))
    ax_b.add_patch(mpatches.Rectangle((1.6, -1.32), 5.3, 0.30, fill=False, ec=DARK_GREY, lw=0.4))
    for xv, tlbl in [(1.6, "−0.55"), (4.25, "0"), (6.9, "+0.55")]:
        ax_b.text(xv, -1.42, tlbl, ha="center", va="top", fontsize=4.4, color=DARK_GREY)
    ax_b.text(4.25, -2.38, "log-OR scale (outlined = Watson–Crick)",
              ha="center", va="bottom", fontsize=4.6, color=DARK_GREY)

    # ------------------------------------------------------------------
    # Panel c: Stem-length monotonic dose-response
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs0[0, 2])
    clean_axes(ax_c, grid_axis="y")
    panel_label(ax_c, "c", "Stem-length dose-response", x=-0.18, y=1.02)

    tit = a2["stem_titration"]
    series = [
        ("SBS2 (nonPCAWG)", tit["nonPCAWG_SBS2"]["loop3_stem"], DARK_PURPLE, "o", "-"),
        ("SBS13 (nonPCAWG)", tit["nonPCAWG_SBS13"]["loop3_stem"], TEAL, "s", "-"),
        ("SBS1 control", tit["nonPCAWG_SBS1_negctrl"]["loop3_stem"], GREY, "^", "--"),
        ("SBS5 control", tit["nonPCAWG_SBS5C_negctrl"]["loop3_stem"], LIGHT_GREY, "v", ":"),
    ]
    ax_c.axhline(1.0, color=INK, lw=0.6, ls=":")
    for lbl, rows, col, mk, ls in series:
        xs = np.array([r["stem_len"] for r in rows])
        ors = np.array([r["or"] for r in rows])
        lo = np.array([r["ci95"][0] for r in rows])
        hi = np.array([r["ci95"][1] for r in rows])
        ax_c.errorbar(xs, ors, yerr=[ors - lo, hi - ors], fmt=f"{mk}{ls}", color=col, ms=3.4, lw=1.1, capsize=1.8, label=lbl, zorder=4 if "SBS2" in lbl else 3)
        if "SBS2 (" in lbl:
            for xk, ok, hk in zip(xs, ors, hi):
                if xk < 1:
                    continue
                if xk == xs.max():
                    # last point: label above the upper CI cap (no room to the right)
                    ax_c.annotate(f"{ok:.1f}×", xy=(xk, hk), xytext=(0, 3.0), textcoords="offset points",
                                  ha="center", va="bottom", fontsize=4.9, color=DARK_PURPLE, fontweight="bold")
                else:
                    # below-right of the point: clear of the rising SBS2/SBS13 lines and the controls
                    ax_c.annotate(f"{ok:.1f}×", xy=(xk, ok), xytext=(5.0, -6.0), textcoords="offset points",
                                  ha="left", va="top", fontsize=4.9, color=DARK_PURPLE, fontweight="bold")
    ax_c.set_yscale("log")
    ax_c.set_xticks(range(6))
    ax_c.set_xticklabels(["0", "1", "2", "3", "4", "≥5"])
    ax_c.set_yticks([1, 1.5, 2, 3, 4, 5])
    ax_c.set_yticklabels(["1×", "1.5×", "2×", "3×", "4×", "5×"])
    ax_c.set_ylim(0.82, 5.2)
    ax_c.set_xlabel("Contiguous WC stem length at (−4, +2) (bp)", fontsize=5.5)
    ax_c.set_ylabel("Mutation odds ratio (vs stem = 0)", fontsize=5.6)
    ax_c.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.9)
    fg_counts = [r["fg"] for r in tit["nonPCAWG_SBS2"]["loop3_stem"]]
    # Counts note sits in the empty region beneath the legend (away from control error bars)
    ax_c.text(0.03, 0.62, f"SBS2 n: L0={fg_counts[0]//1000}k, L3={fg_counts[3]:,}, L≥5={fg_counts[5]:,}",
              transform=ax_c.transAxes, ha="left", va="top", fontsize=4.6, color=DARK_GREY)

    # ------------------------------------------------------------------
    # Panel d: Corrected order-3 (-4,-3,+2): ALL FOUR TCN triplets switch -3 to WC partner of +1!
    # ------------------------------------------------------------------
    # Column 4 is an empty spacer so the neighbour-reinforcement y-label clears the TCT panel
    sub_gs = gridspec.GridSpecFromSubplotSpec(1, 6, subplot_spec=outer[1], width_ratios=[1, 1, 1, 1, 0.10, 1.25], wspace=0.40)
    ts2 = apobec["triplet_switch_m3"]["PCAWG_val_SBS2"]
    nr2 = apobec["neighbour_reinforcement_m3p1_given_m4p2"]["PCAWG_val_SBS2"]
    triplets = [("TCA", "A", "T"), ("TCC", "C", "G"), ("TCG", "G", "C"), ("TCT", "T", "A")]
    for ti, (tname, p1_b, wc_b) in enumerate(triplets):
        ax_t = fig.add_subplot(sub_gs[0, ti])
        clean_axes(ax_t, grid_axis="y")
        if ti == 0:
            panel_label(ax_t, "d", "Position −3 switches to the Watson–Crick partner of +1 when (−4, +2) is paired", x=-0.22, y=1.10)
        d_wc = ts2[tname]["m4p2_WC"]
        d_nw = ts2[tname]["m4p2_nonWC"]
        x_b = np.arange(4)
        w_bar = 0.36
        ors_nw = [d_nw[b]["or"] for b in bases]
        ors_wc = [d_wc[b]["or"] for b in bases]
        ax_t.axhline(1.0, color=INK, lw=0.55, ls=":")
        ax_t.bar(x_b - w_bar / 2, ors_nw, width=w_bar, color=LIGHT_GREY, edgecolor=GREY, lw=0.4, label="Stem (−4,+2)\nunpaired" if ti == 0 else None)
        bar_cols = [BASE_COLORS[b] if b == wc_b else SLATE for b in bases]
        ax_t.bar(x_b + w_bar / 2, ors_wc, width=w_bar, color=bar_cols, edgecolor=INK, lw=0.45, alpha=0.92)
        # Highlight WC winner
        wi = bases.index(wc_b)
        # Lift the label above any bar it spans horizontally (label is wider than one bar)
        x_lab = wi + w_bar / 2
        y_clear = max([ors_wc[wi]] + [o for xc, o in zip(x_b - w_bar / 2, ors_nw) if abs(xc - x_lab) < 0.75]
                      + [o for xc, o in zip(x_b + w_bar / 2, ors_wc) if abs(xc - x_lab) < 0.75])
        ax_t.text(x_lab, y_clear + 0.14 * max(1.0, max(ors_wc) / 2.6), f"{ors_wc[wi]:.2f}×", ha="center", va="bottom",
                  fontsize=5.2, fontweight="bold", color=BASE_COLORS[wc_b])
        ax_t.set_xticks(x_b)
        ax_t.set_xticklabels(bases, fontweight="bold")
        for tl, b in zip(ax_t.get_xticklabels(), bases):
            tl.set_color(BASE_COLORS[b])
        ax_t.set_title(f"{tname} (+1={p1_b} → −3={wc_b})", fontsize=5.8, fontweight="bold", color=BASE_COLORS[wc_b], pad=3)
        ax_t.set_ylim(0, max(max(ors_wc) * 1.24, 2.6))
        if ti == 0:
            ax_t.set_ylabel("Base OR at pos −3 (SBS2)", fontsize=5.8)
            ax_t.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.8,
                        handlelength=1.1, handletextpad=0.4, borderpad=0.35, borderaxespad=0.2)
        ax_t.set_xlabel("Base at −3", fontsize=5.3)

    # 5th mini-panel in row 2: Neighbour reinforcement (-3,+1) WC given (-4,+2) WC vs non-WC
    ax_nr = fig.add_subplot(sub_gs[0, 5])
    clean_axes(ax_nr, grid_axis="y")
    ax_nr.set_title("Neighbour reinforcement", fontsize=5.8, fontweight="bold", color=DARK_PURPLE, pad=3)
    vals_nr = [nr2["given_m4p2_nonWC"]["or"], nr2["given_m4p2_WC"]["or"]]
    ci_nr = [nr2["given_m4p2_nonWC"]["ci95"], nr2["given_m4p2_WC"]["ci95"]]
    ax_nr.axhline(1.0, color=INK, lw=0.55, ls=":")
    ax_nr.bar([0, 1], vals_nr, width=0.55, color=[LIGHT_GREY, DARK_PURPLE], edgecolor=INK, lw=0.5)
    ax_nr.errorbar([0, 1], vals_nr,
                   yerr=[[vals_nr[0] - ci_nr[0][0], vals_nr[1] - ci_nr[1][0]],
                         [ci_nr[0][1] - vals_nr[0], ci_nr[1][1] - vals_nr[1]]],
                   fmt="none", ecolor=INK, elinewidth=0.8, capsize=2.2)
    for xi, v in enumerate(vals_nr):
        # sit above the upper CI cap, not on the error bar
        ax_nr.text(xi, ci_nr[xi][1] + 0.06, f"{v:.2f}×", ha="center", va="bottom", fontsize=5.4, fontweight="bold",
                   color=DARK_PURPLE if xi == 1 else DARK_GREY)
    ax_nr.set_xticks([0, 1])
    ax_nr.set_xticklabels(["(−4,+2)\nunpaired", "(−4,+2)\nWC paired"], fontsize=5.2)
    ax_nr.set_ylabel("(−3,+1) WC odds ratio", fontsize=5.6)
    ax_nr.set_ylim(0, 1.95)

    # ------------------------------------------------------------------
    # Panel e: SBS2 vs SBS13 contrast arc map (+2..+8 downstream)
    # ------------------------------------------------------------------
    ax_e = fig.add_subplot(gs2[0, 0])
    ax_e.set_xlim(-10.6, 10.6)
    ax_e.set_ylim(-0.62, 2.72)
    ax_e.axis("off")
    panel_label(ax_e, "e", "SBS2 vs SBS13 stratified contrast (ext. WGS)", x=-0.04, y=1.04)

    ax_e.plot([-10.2, 10.2], [0, 0], color=INK, lw=0.8)
    for o in range(-10, 11):
        if o == 0:
            ax_e.add_patch(mpatches.Rectangle((-0.40, -0.17), 0.80, 0.34, fc=DARK_GREY, ec="none", zorder=4))
            ax_e.text(0, 0, "C", ha="center", va="center", fontsize=5.0, fontweight="bold", color="white", zorder=5)
        elif o in (-1, 1):
            ax_e.add_patch(mpatches.Rectangle((o - 0.22, -0.11), 0.44, 0.22, fc=LIGHT_GREY, ec=GREY, lw=0.4, zorder=3))
        else:
            ax_e.plot([o, o], [-0.06, 0.06], color=INK, lw=0.5)
        if o in (-10, -8, -6, -4, -2, 2, 3, 4, 6, 8, 10):
            lbl = f"+{o}" if o > 0 else f"−{abs(o)}"
            # Stagger +3 onto a second row (with a short leader) so +2/+3/+4 do not run together
            y_lab = -0.40 if o == 3 else -0.22
            if o == 3:
                ax_e.plot([o, o], [-0.08, -0.37], color=TEAL, lw=0.4)
            ax_e.text(o, y_lab, lbl, ha="center", va="top", fontsize=5.0,
                      color=TEAL if 2 <= o <= 8 else DARK_GREY,
                      fontweight="bold" if o in (2, 3) else "normal")

    # Show cancelled hairpin (-4,+2) as faint dashed grey arc
    draw_arc(ax_e, -4, 2, 0.65, y0=0.06, color=GREY, lw=0.9, ls="--", alpha=0.65)
    g2_m4p2_dd = [float(r["g2_dd"]) for r in dd_213_np if int(r["off1"]) == -4 and int(r["off2"]) == 2][0]
    # Label placed left of all arcs, with a grey dashed leader to the cancelled hairpin arc
    t_hp = np.arccos((-1.0 - (-3.7)) / 3.0)
    ax_e.plot([-6.3, -3.7], [0.72, 0.06 + 0.65 * np.sin(t_hp)], color=GREY, lw=0.5, ls=(0, (2, 1.5)), zorder=2)
    ax_e.text(-6.4, 0.72, f"(−4,+2) hairpin\nshared (G²={g2_m4p2_dd:.0f})", ha="right", va="center", fontsize=4.9, color=DARK_GREY)

    sig_dd = [r for r in dd_213_np if float(r["p_adj"]) <= 0.05]
    max_dd = max(float(r["g2_dd"]) for r in sig_dd)
    for r in sorted(sig_dd, key=lambda x: float(x["g2_dd"])):
        o1, o2, g = int(r["off1"]), int(r["off2"]), float(r["g2_dd"])
        if abs(o1) > 10 or abs(o2) > 10:
            continue
        h = 0.35 + 1.55 * (np.log10(max(g, 20.0)) - 1.4) / (np.log10(max_dd) - 1.4)
        lw = 0.75 + 1.9 * (g / max_dd) ** 0.5
        col = TEAL if (o1 >= 2 and o2 >= 2) else PURPLE
        draw_arc(ax_e, o1, o2, h, y0=0.06, color=col, lw=lw, alpha=0.88)
    # (+2,+3) label to the left of its arc apex; divergence note in a clear band above all arcs
    ax_e.text(1.75, 1.92, f"(+2, +3)\nG² = {max_dd:.1f}", ha="right", va="center", fontsize=5.5, fontweight="bold", color=TEAL)
    ax_e.text(3.0, 2.70, "Downstream +2..+8 divergence\n(8/9 PCAWG pairs replicate in ext. WGS)", ha="center", va="top",
              fontsize=5.0, color=TEAL)

    # ------------------------------------------------------------------
    # Panel f: (+2,+3) restriction control ladder + 16-cell heatmap
    # ------------------------------------------------------------------
    ax_f1 = fig.add_subplot(gs2[0, 1])
    clean_axes(ax_f1, grid_axis="x")
    panel_label(ax_f1, "f", "(+2, +3) persists without hairpins", x=-0.26, y=1.04)

    p23 = apobec["sbs2_vs_sbs13_p2p3"]
    st10 = p23["steer10_p95"]
    g_all = p23["a1_wgs_dd_all"]["g2_dd"]            # 838.5
    g_p95_all = st10["all_p95"]["g2_dd"]             # 1010.0
    g_p95_ns = st10["linear_no_stem_p95"]["g2_dd"]   # 458.6
    g_tca_ns = st10["tca_no_stem_p95"]["g2_dd"] if "tca_no_stem_p95" in st10 else p23["a2_tca_linear_stem0_g2"]
    r_tca_ns = st10["tca_no_stem_p95"]["r_vs_all"] if "tca_no_stem_p95" in st10 else p23["r_all_vs_tca_nostem"]
    bars_f = [
        ("All WGS", g_all, TEAL, "ref"),
        ("P ≥ 0.95 all", g_p95_all, TEAL, f"r={st10['all_p95']['r_vs_all']:.2f}"),
        ("P ≥ 0.95 no-stem", g_p95_ns, SLATE, f"r={st10['linear_no_stem_p95']['r_vs_all']:.2f}"),
        ("TCA no-stem", g_tca_ns, PURPLE, f"r={r_tca_ns:.2f}"),
        ("SBS1 vs SBS5", 0.0, LIGHT_GREY, "0 sig"),
    ]
    yf = np.arange(len(bars_f))
    ax_f1.barh(yf, [b[1] for b in bars_f], height=0.56, color=[b[2] for b in bars_f], edgecolor=INK, lw=0.45, zorder=3)
    for yi, (_, val, _, rtxt) in enumerate(bars_f):
        ax_f1.text(val + 25, yi, f"{val:,.1f} ({rtxt})", va="center", ha="left", fontsize=4.8, color=INK)
    ax_f1.set_yticks(yf)
    ax_f1.set_yticklabels([b[0] for b in bars_f], fontsize=5.2)
    ax_f1.invert_yaxis()
    ax_f1.set_xlim(0, 1680)
    ax_f1.set_xlabel("Stratified contrast G² at (+2, +3)", fontsize=5.5)

    ax_f2 = fig.add_subplot(gs2[0, 2])
    # Orient as SBS2 - SBS13 (consistent with PCAWG stratified_dd): negate nonPCAWG vector
    v_mat = -np.array(p23["a1_wgs_dd_all"]["lor_diff_16"]).reshape(4, 4)
    im2 = ax_f2.imshow(v_mat, cmap="PuOr", vmin=-0.45, vmax=0.45, aspect="equal")
    ax_f2.set_xticks(range(4))
    ax_f2.set_yticks(range(4))
    ax_f2.set_xticklabels(bases, fontweight="bold")
    ax_f2.set_yticklabels(bases, fontweight="bold")
    for tl, b in zip(ax_f2.get_xticklabels(), bases):
        tl.set_color(BASE_COLORS[b])
    for tl, b in zip(ax_f2.get_yticklabels(), bases):
        tl.set_color(BASE_COLORS[b])
    ax_f2.set_xlabel("Pos +3 base", fontsize=5.5)
    ax_f2.set_ylabel("Pos +2 base", fontsize=5.5)
    ax_f2.set_title("SBS2 − SBS13\n(+2, +3) Δlog-OR", fontsize=5.5, pad=3, color=TEAL)
    for i in range(4):
        for j in range(4):
            v = v_mat[i, j]
            ax_f2.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=4.3, color="white" if abs(v) > 0.22 else INK)
    cax_f2 = ax_f2.inset_axes([1.06, 0.05, 0.08, 0.90])
    cb_f2 = fig.colorbar(im2, cax=cax_f2)
    cb_f2.set_ticks([-0.4, 0.0, 0.4])
    cb_f2.set_ticklabels(["−0.4", "0", "+0.4"])
    cb_f2.ax.tick_params(labelsize=4.4, pad=1.5)

    save_fig(fig, "fig3_apobec")


if __name__ == "__main__":
    build_fig3()
