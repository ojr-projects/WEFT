"""Figure 1 (Option A): Worked real-data walkthrough of WEFT on APOBEC (SBS2) pair (-4, +2).

Panels:
  a  What each model class reads across a +-15 bp window (PWM vs 9-mer vs WEFT)
  b  Aligned mutational windows (SBS2 foreground vs trinucleotide-matched genomic controls)
  c  Real 4x4 foreground and control contingency tables at (-4, +2) (PCAWG validation SBS2)
  d  Iterative proportional fitting: observed minus additive-expected residuals & G^2
  e  Stratified contrast (difference-in-differences): SBS2 vs SBS13 removes shared hairpin
  f  Stratified permutation max-T null distribution (1,000 shuffles) vs observed SBS2 pairs
  g  Noise-only calibration strip across 402 control & residual-null screens (PCAWG, external, synthetic)
  h  Calibrated pairwise arc map for SBS2 (PCAWG validation) versus matched SBS5 baseline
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
    LIGHT_ORANGE,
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


def build_fig1() -> None:
    setup_rc()
    apobec = load_json(ASSETS_DIR / "apobec_dissection.json")
    t44 = apobec["tables_4x4_pcawg_val"]["SBS2"]["(-4,+2)"]
    fg4 = np.array(t44["fg_4x4"], dtype=float)
    bg4 = np.array(t44["bg_4x4"], dtype=float)
    exp_fg4 = np.array(t44["exp_fg_4x4"], dtype=float)
    lor_int = np.array(t44["lor_int_4x4"], dtype=float)

    # Real SBS2 validation order-2 + perm_max (excl -1,+1)
    sbs2_o2 = [r for r in read_tsv(ASSETS_DIR / "sbs2_val_excl.order2.tsv") if r["excluded"] != "1"]
    sbs2_sm = load_json(ASSETS_DIR / "sbs2_val_excl.summary.json")
    perm_rows = read_tsv(ASSETS_DIR / "sbs2_val_excl.perm_max.tsv")
    perm_o2 = np.array([float(r["max_o2"]) for r in perm_rows])

    sbs5_o2 = [r for r in read_tsv(RES_DIR / "p5_pcawg/validation/SBS5_C.order2.tsv") if r["excluded"] != "1"]
    sbs5_sm = load_json(RES_DIR / "p5_pcawg/validation/SBS5_C.summary.json")

    # Noise-only calibration counts (all committed JSONs)
    e6 = load_json(RES_DIR / "e6_100null_audit.json")
    p5 = load_json(RES_DIR / "p5_pcawg/p5_pcawg_summary.json")
    a1 = load_json(RES_DIR / "a1_nonpcawg/a1_summary.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 198.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        4, 1,
        height_ratios=[1.05, 1.32, 1.18, 1.25],
        hspace=0.46,
        left=0.05, right=0.985, top=0.965, bottom=0.04,
    )
    gs0 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[0], width_ratios=[1.85, 1.0], wspace=0.14)
    gs1 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[1], width_ratios=[1.38, 1.0, 1.06], wspace=0.52)
    gs2 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1.05, 1.05], wspace=0.42)

    # ------------------------------------------------------------------
    # Panel a: What each model class reads across +-15 bp
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs0[0, 0])
    ax_a.set_xlim(-25.4, 27.2)
    ax_a.set_ylim(-0.45, 3.85)
    ax_a.axis("off")
    panel_label(ax_a, "a", "Footprint across ±15 bp: single sites, dense k-mers, and WEFT pairs", x=-0.02, y=1.02)

    offs_all = list(range(-15, 16))
    for o in (-15, -10, -5, 0, 5, 10, 15):
        lbl = "0" if o == 0 else (f"+{o}" if o > 0 else f"−{abs(o)}")
        ax_a.text(o, 3.45, lbl, ha="center", va="bottom", fontsize=5.4, color=DARK_GREY)

    rows_a = [
        (2.85, "Position weight\nmatrix", "pwm", "each position alone"),
        (1.70, "Contiguous\n9-mer table", "kmer", "4⁸ = 65,536 cells (±4 bp)"),
        (0.35, "WEFT pair scan\n(±15 bp)", "weft", "16 cells × 378 pairs"),
    ]
    for y0, label, kind, note in rows_a:
        ax_a.text(-25.2, y0, label, ha="left", va="center", fontsize=5.9, color=INK, fontweight="bold" if kind == "weft" else "normal")
        for o in offs_all:
            if o == 0:
                fc, ec = DARK_GREY, DARK_GREY
            elif kind == "pwm":
                fc, ec = "#eef0f2", "#b0b5bc"
            elif kind == "kmer":
                fc, ec = (LIGHT_PURPLE, PURPLE) if abs(o) <= 4 else ("#ffffff", "#e2e5e9")
            else:
                fc, ec = (LIGHT_PURPLE, DARK_PURPLE) if o in (-4, 2) else ("#f6f4f8", "#c5b4d1")
            r = mpatches.Rectangle((o - 0.38, y0 - 0.25), 0.76, 0.50, facecolor=fc, edgecolor=ec, lw=0.45)
            ax_a.add_patch(r)
        if kind == "pwm":
            for o in (-4, 2):
                ax_a.plot(o, y0, "o", ms=2.8, color=GREY)
        elif kind == "kmer":
            ax_a.annotate("", xy=(-4.4, y0 - 0.38), xytext=(4.4, y0 - 0.38), arrowprops=dict(arrowstyle="<->", color=PURPLE, lw=0.6))
        else:
            draw_arc(ax_a, -4, 2, 0.50, y0=y0 + 0.26, color=DARK_PURPLE, lw=1.35)
            # Label sits beside the arc (left of the -4 foot), clear of the arc and the 9-mer arrow above
            ax_a.text(-4.75, y0 + 0.58, "(−4, +2)", ha="right", va="center", fontsize=5.2, color=DARK_PURPLE, fontweight="bold")
        # Notes sit to the right of the +15 cell so they never cover window cells
        ax_a.text(15.75, y0, note, ha="left", va="center", fontsize=5.3, color=DARK_PURPLE if kind == "weft" else DARK_GREY)

    # ------------------------------------------------------------------
    # Panel b: Aligned mutational windows
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs0[0, 1])
    ax_b.set_xlim(-7.6, 5.1)
    ax_b.set_ylim(-0.3, 4.9)
    ax_b.axis("off")
    panel_label(ax_b, "b", "Anchored windows (SBS2 vs matched)", x=-0.04, y=1.02)

    ex_fg = ["AGTCATCCA", "CTGCTTCGA", "GTTCAGCAT", "TATCACCTA"]
    ex_bg = ["CATCATCGA", "TGACATCAG", "GCTCATTCT", "CGTCAAGCT"]
    offs_mini = [-4, -3, -2, -1, 0, 1, 2, 3, 4]
    for o in offs_mini:
        lbl = "0" if o == 0 else (f"+{o}" if o > 0 else f"−{abs(o)}")
        ax_b.text(o, 4.55, lbl, ha="center", va="bottom", fontsize=5.1,
                  color=DARK_PURPLE if o in (-4, 2) else DARK_GREY,
                  fontweight="bold" if o in (-4, 2) else "normal")
    for o in (-4, 2):
        ax_b.add_patch(mpatches.Rectangle((o - 0.44, 0.05), 0.88, 4.35, fc=LIGHT_PURPLE, ec="none", alpha=0.45, zorder=1))
    ax_b.text(-7.4, 3.30, "Mutated\n(SBS2)", ha="left", va="center", fontsize=5.6, fontweight="bold", color=DARK_PURPLE)
    for r_i, s in enumerate(ex_fg):
        y = 4.05 - r_i * 0.50
        for o, ch in zip(offs_mini, s):
            draw_base_tile(ax_b, o, y, ch, w=0.72, h=0.40, fontsize=4.6,
                           edge=DARK_PURPLE if o in (-4, 2) else None, edge_lw=0.65)
    ax_b.axhline(2.18, color=LIGHT_GREY, lw=0.6, ls="--")
    ax_b.text(-7.4, 1.05, "Matched\ncontrols\n(3:1)", ha="left", va="center", fontsize=5.5, color=DARK_GREY)
    for r_i, s in enumerate(ex_bg):
        y = 1.75 - r_i * 0.50
        for o, ch in zip(offs_mini, s):
            draw_base_tile(ax_b, o, y, ch, w=0.72, h=0.40, fontsize=4.6, alpha=0.72)

    # ------------------------------------------------------------------
    # Panel c: Real 4x4 FG and BG counts at (-4, +2)
    # ------------------------------------------------------------------
    ax_c = fig.add_subplot(gs1[0, 0])
    ax_c.set_xlim(-1.05, 8.75)
    ax_c.set_ylim(-0.9, 5.25)
    ax_c.axis("off")
    panel_label(ax_c, "c", "Real 4×4 counts at (−4, +2)", x=-0.06, y=1.02)

    bases = ["A", "C", "G", "T"]
    wc_cells = {(0, 3), (3, 0), (1, 2), (2, 1)}
    for block_i, (mat, x0, title_b, cmap_max, tint) in enumerate([
        (fg4, 0.0, f"Mutated\n(n = {int(fg4.sum()):,})", fg4.max(), PURPLE),
        (bg4, 4.7, f"Controls\n(n = {int(bg4.sum()):,})", bg4.max(), SLATE),
    ]):
        ax_c.text(x0 + 2.0, 4.46, title_b, ha="center", va="bottom", fontsize=5.6, linespacing=1.05,
                  fontweight="bold" if block_i == 0 else "normal", color=DARK_PURPLE if block_i == 0 else DARK_GREY)
        for j, b in enumerate(bases):
            ax_c.text(x0 + j + 0.5, 4.10, b, ha="center", va="bottom", fontsize=5.5, fontweight="bold", color=BASE_COLORS[b])
        if block_i == 0:
            ax_c.text(x0 + 2.0, -0.58, "Position +2 base", ha="center", va="top", fontsize=5.6, color=DARK_GREY)
            ax_c.text(-0.62, 2.0, "Pos −4", ha="right", va="center", rotation=90, fontsize=5.6, color=DARK_GREY)
        else:
            ax_c.text(x0 + 2.0, -0.58, "Position +2 base", ha="center", va="top", fontsize=5.6, color=DARK_GREY)
        for i, bi in enumerate(bases):
            if block_i == 0:
                ax_c.text(-0.18, 3 - i + 0.5, bi, ha="right", va="center", fontsize=5.5, fontweight="bold", color=BASE_COLORS[bi])
            for j in range(4):
                val = int(mat[i, j])
                frac = val / max(cmap_max, 1.0)
                fc = plt.cm.Purples(0.12 + 0.72 * frac) if block_i == 0 else plt.cm.Greys(0.08 + 0.55 * frac)
                ec = DARK_PURPLE if (block_i == 0 and (i, j) in wc_cells) else "white"
                lw = 1.0 if (block_i == 0 and (i, j) in wc_cells) else 0.4
                ax_c.add_patch(mpatches.Rectangle((x0 + j, 3 - i), 1.0, 1.0, fc=fc, ec=ec, lw=lw))
                txt_c = "white" if (frac > 0.48 if block_i == 0 else frac > 0.65) else INK
                # Counts in thousands, one decimal, applied consistently to every cell (exact totals in headers)
                lbl_num = f"{val/1000:.1f}k"
                ax_c.text(x0 + j + 0.5, 3 - i + 0.5, lbl_num, ha="center", va="center", fontsize=4.6, color=txt_c)
    ax_c.text(2.0, -0.18, "Outlined = Watson–Crick pairs", ha="center", va="top", fontsize=5.1, color=DARK_PURPLE)

    # ------------------------------------------------------------------
    # Panel d: IPF interaction log-OR & G^2 at (-4, +2)
    # ------------------------------------------------------------------
    ax_d = fig.add_subplot(gs1[0, 1])
    im = ax_d.imshow(lor_int, cmap="PuOr", vmin=-0.55, vmax=0.55, aspect="equal")
    panel_label(ax_d, "d", "IPF pair excess (obs vs additive)", x=-0.18, y=1.12)
    ax_d.set_xticks(range(4))
    ax_d.set_yticks(range(4))
    ax_d.set_xticklabels(bases, fontweight="bold")
    ax_d.set_yticklabels(bases, fontweight="bold")
    for tl, b in zip(ax_d.get_xticklabels(), bases):
        tl.set_color(BASE_COLORS[b])
    for tl, b in zip(ax_d.get_yticklabels(), bases):
        tl.set_color(BASE_COLORS[b])
    ax_d.set_xlabel("Position +2 base", fontsize=5.8)
    ax_d.set_ylabel("Position −4 base", fontsize=5.8)
    for i in range(4):
        for j in range(4):
            v = lor_int[i, j]
            excess = fg4[i, j] - exp_fg4[i, j]
            c_txt = "white" if abs(v) > 0.20 else INK
            ax_d.text(j, i - 0.13, f"{v:+.2f}", ha="center", va="center", fontsize=5.2, fontweight="bold", color=c_txt)
            ax_d.text(j, i + 0.22, f"({excess:+.0f})", ha="center", va="center", fontsize=4.4, color=c_txt)
            if (i, j) in wc_cells:
                ax_d.add_patch(mpatches.Rectangle((j - 0.48, i - 0.48), 0.96, 0.96, fill=False, ec=INK, lw=0.9))
    cbar = fig.colorbar(im, ax=ax_d, fraction=0.048, pad=0.05, shrink=0.80)
    cbar.set_label("Interaction log-OR", fontsize=5.3)
    cbar.ax.tick_params(labelsize=4.9)
    ax_d.set_title(f"G² = {t44['g2_pooled']:,.1f}  (df = 9; obs − exp)", fontsize=5.5, pad=3, color=DARK_PURPLE)

    # ------------------------------------------------------------------
    # Panel e: Stratified contrast concept (SBS2 vs SBS13 cancels shared hairpin)
    # ------------------------------------------------------------------
    ax_e = fig.add_subplot(gs1[0, 2])
    clean_axes(ax_e, grid_axis="x")
    panel_label(ax_e, "e", "Stratified contrast removes shared motifs", x=-0.40, y=1.12)

    # Real PCAWG validation G^2 values for (-4,+2) and (+2,+3) in SBS2, SBS13, and SBS2 vs SBS13 dd!
    sbs2_map = {(int(r["off1"]), int(r["off2"])): float(r["g2"]) for r in sbs2_o2}
    sbs13_o2 = [r for r in read_tsv(RES_DIR / "p5_pcawg/validation/SBS13.order2.tsv") if r["excluded"] != "1"]
    sbs13_map = {(int(r["off1"]), int(r["off2"])): float(r["g2"]) for r in sbs13_o2}
    dd_213 = [r for r in read_tsv(RES_DIR / "p5_pcawg/audit_followups/stratified_dd/validation/SBS2_vs_SBS13.order2.tsv") if r["excluded"] != "1"]
    dd_map = {(int(r["off1"]), int(r["off2"])): float(r["g2_dd"]) for r in dd_213}

    cats = ["SBS2\nvs ctrl", "SBS13\nvs ctrl", "SBS2 vs\nSBS13"]
    y_pos = np.arange(len(cats))
    h_bar = 0.34
    v_hp = [sbs2_map[(-4, 2)], sbs13_map[(-4, 2)], dd_map[(-4, 2)]]
    v_dn = [sbs2_map[(2, 3)], sbs13_map[(2, 3)], dd_map[(2, 3)]]

    ax_e.barh(y_pos + h_bar / 2, v_hp, height=h_bar, color=PURPLE, label="(−4, +2) hairpin stem")
    ax_e.barh(y_pos - h_bar / 2, v_dn, height=h_bar, color=TEAL, label="(+2, +3) downstream")
    for yi, (vh, vd) in enumerate(zip(v_hp, v_dn)):
        ax_e.text(vh + 35, yi + h_bar / 2, f"{vh:,.0f}", va="center", ha="left", fontsize=5.2, color=DARK_PURPLE)
        ax_e.text(vd + 35, yi - h_bar / 2, f"{vd:,.0f}", va="center", ha="left", fontsize=5.2, color=TEAL)
    ax_e.set_yticks(y_pos)
    ax_e.set_yticklabels(cats, fontsize=5.8)
    # Headroom above the first row holds the legend clear of bars and value labels
    ax_e.set_ylim(len(cats) - 0.5, -1.35)
    ax_e.set_xlim(0, max(v_hp) * 1.24)
    ax_e.set_xlabel("G² (single scan) or stratified contrast G²", fontsize=5.8)
    ax_e.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=5.2,
                borderaxespad=0.2, handlelength=1.4)

    # ------------------------------------------------------------------
    # Panel f: Stratified shuffle max-T null distribution
    # ------------------------------------------------------------------
    ax_f = fig.add_subplot(gs2[0, 0])
    clean_axes(ax_f, grid_axis="y")
    panel_label(ax_f, "f", "Stratified shuffle max-T null (1,000 permutations)", x=-0.10, y=1.07)

    q95 = float(sbs2_sm["perm_max_o2_q95"])
    ax_f.hist(perm_o2, bins=26, color=LIGHT_GREY, edgecolor=GREY, lw=0.45, density=False, zorder=2, label="1,000 shuffle maxima\n(max over 378 pairs)")
    ax_f.axvline(q95, color=ORANGE, lw=1.2, ls="--", zorder=4, label=f"FWER 0.05 cutoff\n(G² = {q95:.1f})")

    sig_sbs2 = sorted([r for r in sbs2_o2 if float(r["p_adj"]) <= 0.05], key=lambda x: -float(x["g2"]))
    ax_f.set_xlim(18, 95)
    ax_f.set_xlabel("Maximum pairwise G² across all 378 tested pairs", fontsize=5.8)
    ax_f.set_ylabel("Shuffle count", fontsize=5.8, labelpad=1.5)
    for r in sig_sbs2:
        g2v = float(r["g2"])
        if g2v <= 92:
            ax_f.plot([g2v, g2v], [0, 26], color=PURPLE, lw=1.0, zorder=5)
            ax_f.plot(g2v, 26, "o", ms=2.8, color=DARK_PURPLE, zorder=6)
    far_hits = [(int(r["off1"]), int(r["off2"]), float(r["g2"])) for r in sig_sbs2 if float(r["g2"]) > 92]
    txt_far = f"{len(far_hits)} observed pairs > 95 →\n" + "\n".join(f"  ({o1:+d}, {o2:+d}): G² = {g:,.0f}" for o1, o2, g in far_hits[:4])
    ax_f.text(
        0.97, 0.94, txt_far,
        transform=ax_f.transAxes, ha="right", va="top", fontsize=5.0, color=DARK_PURPLE,
        bbox=dict(boxstyle="round,pad=0.26", fc="#f8f4fb", ec=PURPLE, lw=0.6),
    )
    ax_f.legend(loc="upper center", bbox_to_anchor=(0.41, 0.97), frameon=False, fontsize=5.1)

    # ------------------------------------------------------------------
    # Panel g: Noise-only FWER strip across 402 control & residual-null screens
    # ------------------------------------------------------------------
    ax_g = fig.add_subplot(gs2[0, 1])
    clean_axes(ax_g, grid_axis="x")
    panel_label(ax_g, "g", "False-positive rate across 402 noise-only screens (target 5%)", x=-0.12, y=1.07)

    null_groups = [
        ("Synthetic discrete (n=100)", 1, 100),
        ("Synthetic contrast (n=100)", 5, 100),
        ("Synthetic continuous (n=100)", 2, 100),
        ("Miscalibrated residual (n=60)", 2, 60),
        ("PCAWG ctrl vs ctrl (n=19)", p5["null_gate"]["fwer_o2"], p5["null_gate"]["n_cohorts"]),
        ("External WGS ctrl (n=17)", sum(1 for r in a1["wgs_null"] if r["sig_o2"] > 0), len(a1["wgs_null"])),
        ("External exome ctrl (n=6)", sum(1 for r in a1["wes_null"] if r["sig_o2"] > 0), len(a1["wes_null"])),
    ]
    y_ng = np.arange(len(null_groups))
    rates = [100.0 * k / n for _, k, n in null_groups]
    ci_lo, ci_hi = [], []
    for _, k, n in null_groups:
        p = k / n
        z = 1.96
        den = 1 + z * z / n
        cen = (p + z * z / (2 * n)) / den
        half = z * np.sqrt((p * (1 - p) + z * z / (4 * n)) / n) / den
        ci_lo.append(max(0.0, 100.0 * (cen - half)))
        ci_hi.append(min(100.0, 100.0 * (cen + half)))

    ax_g.axvline(5.0, color=ORANGE, lw=1.0, ls="--", zorder=2)
    ax_g.text(5.8, -0.62, "nominal 5%", fontsize=5.1, color=ORANGE, va="center", ha="left")
    ax_g.barh(y_ng, rates, height=0.52, color=SLATE, alpha=0.82, zorder=3)
    ax_g.errorbar(
        rates, y_ng,
        xerr=[np.array(rates) - np.array(ci_lo), np.array(ci_hi) - np.array(rates)],
        fmt="none", ecolor=INK, elinewidth=0.75, capsize=2.0, zorder=4,
    )
    for yi, (_, k, n), hi in zip(y_ng, null_groups, ci_hi):
        ax_g.text(hi + 1.2, yi, f"{k}/{n}", va="center", ha="left", fontsize=5.2, color=INK)
    ax_g.set_yticks(y_ng)
    ax_g.set_yticklabels([g[0] for g in null_groups], fontsize=5.3)
    # Inverted y with a band above the first row for the "nominal 5%" label
    ax_g.set_ylim(len(null_groups) - 0.5, -0.95)
    ax_g.set_xlim(0, 68)
    ax_g.set_xlabel("Screens with ≥ 1 false-positive pair at FWER 0.05 (%)", fontsize=5.8)

    # ------------------------------------------------------------------
    # Panel h: Calibrated pairwise arc map for SBS2 vs SBS5 baseline (full width)
    # ------------------------------------------------------------------
    ax_h = fig.add_subplot(outer[3])
    ax_h.set_xlim(-15.8, 15.8)
    ax_h.set_ylim(-1.15, 2.35)
    ax_h.spines["top"].set_visible(False)
    ax_h.spines["right"].set_visible(False)
    ax_h.spines["left"].set_visible(False)
    ax_h.spines["bottom"].set_visible(False)
    ax_h.set_yticks([])
    ax_h.set_xticks([])
    panel_label(ax_h, "h", "Calibrated pairwise interaction map: APOBEC (SBS2) above versus matched clock-like baseline (SBS5) below", x=-0.02, y=1.02)

    # Central coordinate ruler (-15..+15)
    ax_h.plot([-15.3, 15.3], [0, 0], color=INK, lw=0.8, zorder=2)
    for o in range(-15, 16):
        if o == 0:
            ax_h.add_patch(mpatches.Rectangle((-0.32, -0.14), 0.64, 0.28, fc=DARK_GREY, ec="none", zorder=4))
            ax_h.text(0, 0, "C", ha="center", va="center", fontsize=5.2, fontweight="bold", color="white", zorder=5)
        elif o in (-1, 1):
            ax_h.add_patch(mpatches.Rectangle((o - 0.28, -0.11), 0.56, 0.22, fc=LIGHT_GREY, ec=GREY, lw=0.4, zorder=3))
        else:
            ax_h.plot([o, o], [-0.06, 0.06], color=INK, lw=0.5, zorder=3)
        if o in (-15, -10, -5, -4, 2, 5, 10, 15):
            lbl = f"+{o}" if o > 0 else f"−{abs(o)}"
            # Labels sit below the deepest SBS5 arc so no baseline arc crosses them
            ax_h.text(o, -0.47, lbl, ha="center", va="top", fontsize=5.3,
                      color=DARK_PURPLE if o in (-4, 2) else DARK_GREY,
                      fontweight="bold" if o in (-4, 2) else "normal")

    # Above ruler: SBS2 confirmed significant pairs (PCAWG validation)
    sig_sbs2_plot = [r for r in sbs2_o2 if float(r["p_adj"]) <= 0.05]
    max_g2 = max(float(r["g2"]) for r in sig_sbs2_plot)
    for r in sorted(sig_sbs2_plot, key=lambda x: float(x["g2"])):
        o1, o2, g2v = int(r["off1"]), int(r["off2"]), float(r["g2"])
        h = 0.35 + 1.65 * (np.log10(max(g2v, 10.0)) - 1.3) / (np.log10(max_g2) - 1.3)
        lw = 0.6 + 2.0 * (g2v / max_g2) ** 0.45
        is_stem = (o1 + o2 == -2 and o1 <= -4 and o2 >= 2)
        c = DARK_PURPLE if is_stem else MID_PURPLE
        draw_arc(ax_h, o1, o2, h, y0=0.06, color=c, lw=lw, alpha=0.88 if is_stem else 0.55)

    # Annotate key hairpin stem ladder (exact PCAWG validation G^2!)
    # Labels sit right of the arc bundle with thin leader lines, so no arc crosses the text
    apex_y = 0.06 + 0.35 + 1.65 * (np.log10(max(sbs2_map[(-4, 2)], 10.0)) - 1.3) / (np.log10(max_g2) - 1.3)
    ax_h.annotate(f"(−4, +2) G² = {sbs2_map[(-4, 2)]:,.1f}", xy=(-1.0, apex_y + 0.03), xytext=(6.3, apex_y + 0.08),
                  ha="left", va="center", fontsize=5.6, fontweight="bold", color=DARK_PURPLE,
                  arrowprops=dict(arrowstyle="-", color=DARK_PURPLE, lw=0.5, shrinkA=1.5, shrinkB=0.5))
    # Leader to the right shoulder of the (-6, +4) stem arc
    g64 = sbs2_map[(-6, 4)]
    h64 = 0.35 + 1.65 * (np.log10(max(g64, 10.0)) - 1.3) / (np.log10(max_g2) - 1.3)
    x_sh = 3.2
    y_sh = 0.06 + h64 * np.sqrt(1.0 - ((x_sh - (-1.0)) / 5.0) ** 2)
    ax_h.annotate("(−5, +3)  (−6, +4)  hairpin stem", xy=(x_sh, y_sh), xytext=(6.3, 1.62),
                  ha="left", va="center", fontsize=5.2, color=PURPLE,
                  arrowprops=dict(arrowstyle="-", color=PURPLE, lw=0.5, shrinkA=1.5, shrinkB=0.5))
    ax_h.text(-15.3, 1.95, f"SBS2 (APOBEC)\n{len(sig_sbs2_plot)} significant pairs\n(FWER ≤ 0.05)", ha="left", va="top", fontsize=5.7, fontweight="bold", color=DARK_PURPLE)

    # Below ruler: SBS5_C baseline (show exact count of significant pairs, inverted)
    sig_sbs5 = [r for r in sbs5_o2 if float(r["p_adj"]) <= 0.05]
    for r in sig_sbs5:
        o1, o2, g2v = int(r["off1"]), int(r["off2"]), float(r["g2"])
        h = 0.22 + 0.45 * min(g2v / 200.0, 1.0)
        draw_arc(ax_h, o1, o2, -h, y0=-0.06, color=GREY, lw=0.9, alpha=0.75)
    ax_h.text(-15.3, -0.74, f"SBS5 baseline (matched C>N)\n{len(sig_sbs5)} significant pairs  (max G² = {max(float(r['g2']) for r in sbs5_o2):.1f})",
              ha="left", va="top", fontsize=5.5, color=DARK_GREY)
    ax_h.text(15.3, -0.95, "Grey boxes at −1, +1: matched trinucleotide flanking positions (excluded from scan). Residual model-auditing mode shown in Fig. 2.",
              ha="right", va="bottom", fontsize=5.1, fontstyle="italic", color=DARK_GREY)

    save_fig(fig, "fig1_method")


if __name__ == "__main__":
    build_fig1()
