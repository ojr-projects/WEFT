"""Figure 6 (Option A): Auditing splicing models (MaxEntScan and SpliceAI-10k) across
genomic hard-decoy splice sites and the Wong et al. (2018) BRCA2 exon 17 assay.

Panels:
  a  3'SS shared ruler (-35..+5) with MaxEntScan 23-nt bracket + mirrored MaxEntScan F_1 (hard decoys up, chr9 down)
  b  5'SS shared ruler (-20..+20; 37 pos / 666 pairs) + information weight W comparison (MaxEntScan vs SpliceAI)
  c  Hard-decoy SpliceAI-10k planted-effect power grids (5'SS & 3'SS, 20 replicates per OR) + 3.32x exclusion ruler
  d  Wong 2018 BRCA2 exon 17: GT vs GC outcome-variance area comparison & held-out R^2 across models
  e  Wong 2018 GT-only order-1 residual profiles on SEPARATE F-axes: MaxEntScan (top) vs SpliceAI-10k (bottom)
"""
from __future__ import annotations

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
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
    MM_TO_IN,
    ORANGE,
    PURPLE,
    RES_DIR,
    SLATE,
    TEAL,
    WINE,
    clean_axes,
    load_json,
    panel_label,
    read_tsv,
    save_fig,
    setup_rc,
)


def build_fig6() -> None:
    setup_rc()
    sdir = ASSETS_DIR / "splicing_exports"
    ssum = load_json(sdir / "splicing_exports_summary.json")
    b2_hd = load_json(RES_DIR / "b2_spliceai/b2_hard_decoy_5chrom.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 206.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.12, 1.08, 1.18],
        hspace=0.42,
        left=0.115, right=0.985, top=0.965, bottom=0.045,
    )

    # ==================================================================
    # Row 1: Panel a (Mirrored 3'SS MaxEntScan residual strip, full width)
    # ==================================================================
    ax_a = fig.add_subplot(outer[0])
    clean_axes(ax_a, grid_axis="y")
    panel_label(ax_a, "a", "3' splice site (3'SS) MaxEntScan residual profile: branchpoint (−25..−21) outside 23-nt motif window", x=-0.04, y=1.06)

    hd3_me = read_tsv(sdir / "hard5chrom_3ss_MaxEntScan.order1.tsv")
    c93_me = read_tsv(sdir / "chr9_3ss_MaxEntScan.order1.tsv")
    offs3 = [int(r["offset"]) for r in hd3_me]
    f_up = np.array([0.0 if r["excluded"] == "1" else float(r["f1"]) for r in hd3_me])
    s_up = np.array([r["excluded"] != "1" and float(r["p_adj"]) <= 0.05 for r in hd3_me])
    f_dn = np.array([0.0 if r["excluded"] == "1" else float(r["f1"]) for r in c93_me])
    s_dn = np.array([r["excluded"] != "1" and float(r["p_adj"]) <= 0.05 for r in c93_me])

    x3 = np.arange(len(offs3))
    # Shade branchpoint zone (-26..-21) and MaxEntScan 23-nt footprint (-20..+3)
    idx_bp0, idx_bp1 = offs3.index(-26), offs3.index(-21)
    idx_me0, idx_me1 = offs3.index(-20), offs3.index(3)
    idx_ag0, idx_ag1 = offs3.index(-2), offs3.index(-1)
    ax_a.axvspan(idx_bp0 - 0.5, idx_bp1 + 0.5, color=ORANGE, alpha=0.13, zorder=1)
    ax_a.axvspan(idx_me0 - 0.5, idx_me1 + 0.5, color=WINE, alpha=0.06, zorder=1)
    ax_a.axvspan(idx_ag0 - 0.5, idx_ag1 + 0.5, color=LIGHT_GREY, alpha=0.65, zorder=2)

    ax_a.bar(x3, f_up, width=0.72, color=[WINE if s else LIGHT_GREY for s in s_up], edgecolor=INK, lw=0.3, zorder=3)
    ax_a.bar(x3, -f_dn, width=0.72, color=[SLATE if s else LIGHT_GREY for s in s_dn], edgecolor=INK, lw=0.3, zorder=3)
    ax_a.axhline(0.0, color=INK, lw=0.8, zorder=4)
    q95_u = ssum["hard5chrom_3ss"]["MaxEntScan"]["q95_o1"]
    q95_d = ssum["chr9_3ss"]["MaxEntScan"]["q95_o1"]
    ax_a.axhline(q95_u, color=WINE, lw=0.7, ls="--", zorder=4)
    ax_a.axhline(-q95_d, color=SLATE, lw=0.7, ls="--", zorder=4)

    # Bracket for MaxEntScan 23-nt window (-20..+3)
    ax_a.annotate("", xy=(idx_me0 - 0.4, 43.5), xytext=(idx_me1 + 0.4, 43.5),
                  arrowprops=dict(arrowstyle="<->", color=WINE, lw=0.85))
    ax_a.text(0.5 * (idx_me0 + idx_me1), 44.5, "MaxEntScan 3'SS footprint (−20..+3)", ha="center", va="bottom", fontsize=5.3, color=WINE, fontweight="bold")
    ax_a.text(0.5 * (idx_bp0 + idx_bp1), 44.5, "Branchpoint\n(−25..−21)", ha="center", va="bottom", fontsize=5.3, color=ORANGE, fontweight="bold")
    ax_a.text(0.5 * (idx_ag0 + idx_ag1), 36.0, "AG", ha="center", va="center", fontsize=5.0, fontweight="bold", color=DARK_GREY)

    # Side labels for mirrored directions (including dashed q95 FWER 0.05 cutoffs)
    ax_a.text(0.01, 0.90, f"▲ 5-chrom hard decoys (dashed q₉₅={q95_u:.1f})\n(30/38 pos, 24/703 pairs; W={ssum['hard5chrom_3ss']['MaxEntScan']['total_weight']:,.0f})",
              transform=ax_a.transAxes, ha="left", va="top", fontsize=5.0, fontweight="bold", color=WINE)
    ax_a.text(0.01, 0.08, f"▼ chr9 random decoys (dashed q₉₅={q95_d:.1f})\n(15/38 pos, 24/703 pairs; W={ssum['chr9_3ss']['MaxEntScan']['total_weight']:,.0f})",
              transform=ax_a.transAxes, ha="left", va="bottom", fontsize=5.0, fontweight="bold", color=SLATE)
    ax_a.text(0.99, 0.08, "SpliceAI-10k hard-decoy 3'SS: 1/38 pos, 0/703 pairs (W=213)",
              transform=ax_a.transAxes, ha="right", va="bottom", fontsize=5.0, color=INDIGO,
              bbox=dict(boxstyle="round,pad=0.2", fc="#f7f6fc", ec=INDIGO, lw=0.5))

    tick_offs3 = [-35, -30, -25, -21, -20, -15, -10, -5, -1, 1, 5]
    ax_a.set_xticks([offs3.index(o) for o in tick_offs3])
    ax_a.set_xticklabels([f"+{o}" if o > 0 else f"−{abs(o)}" for o in tick_offs3], fontsize=5.1)
    # Nudge the adjacent -21 / -20 tick labels apart so they do not touch
    from matplotlib.transforms import ScaledTranslation
    for _tl, _o in zip(ax_a.get_xticklabels(), tick_offs3):
        if _o in (-21, -20):
            _dx = (-2.0 if _o == -21 else 2.0) / 72.0
            _tl.set_transform(_tl.get_transform() + ScaledTranslation(_dx, 0, fig.dpi_scale_trans))
    ax_a.set_xlim(-0.8, len(offs3) - 0.2)
    ax_a.set_ylim(-24, 51)
    ax_a.set_yticks([-20, -10, 0, 10, 20, 30, 40])
    ax_a.set_yticklabels(["20", "10", "0", "10", "20", "30", "40"], fontsize=5.2)
    ax_a.set_xlabel("Position relative to 3' splice site junction (bp; intron < 0, exon > 0)", fontsize=5.7)
    ax_a.set_ylabel("Weighted score F₁", fontsize=5.7)

    # ==================================================================
    # Row 2: Panel b (5'SS W & hit summary) + Panel c (Hard-decoy SpliceAI planted-effect power grids)
    # ==================================================================
    gs2 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.05, 1.35], wspace=0.30)

    # Panel b: Information weight W & clean audit outcomes across 5'SS and 3'SS hard decoys
    ax_b = fig.add_subplot(gs2[0, 0])
    clean_axes(ax_b, grid_axis="x")
    panel_label(ax_b, "b", "Hard-decoy information W & residual hits", x=-0.16, y=1.07)

    rows_b = [
        ("5'SS MaxEntScan\n(37 pos, 666 pairs)", ssum["hard5chrom_5ss"]["MaxEntScan"]["total_weight"], WINE,
         f"{ssum['hard5chrom_5ss']['MaxEntScan']['sig_o1']}/37, {ssum['hard5chrom_5ss']['MaxEntScan']['sig_o2']}/666"),
        ("5'SS SpliceAI-10k\n(37 pos, 666 pairs)", ssum["hard5chrom_5ss"]["SpliceAI_10k"]["total_weight"], INDIGO,
         f"{ssum['hard5chrom_5ss']['SpliceAI_10k']['sig_o1']}/37, {ssum['hard5chrom_5ss']['SpliceAI_10k']['sig_o2']}/666"),
        ("3'SS MaxEntScan\n(38 pos, 703 pairs)", ssum["hard5chrom_3ss"]["MaxEntScan"]["total_weight"], WINE,
         f"{ssum['hard5chrom_3ss']['MaxEntScan']['sig_o1']}/38, {ssum['hard5chrom_3ss']['MaxEntScan']['sig_o2']}/703"),
        ("3'SS SpliceAI-10k\n(38 pos, 703 pairs)", ssum["hard5chrom_3ss"]["SpliceAI_10k"]["total_weight"], INDIGO,
         f"{ssum['hard5chrom_3ss']['SpliceAI_10k']['sig_o1']}/38, {ssum['hard5chrom_3ss']['SpliceAI_10k']['sig_o2']}/703"),
    ]
    yb = np.arange(len(rows_b))
    ax_b.barh(yb, [r[1] for r in rows_b], height=0.52, color=[r[2] for r in rows_b], alpha=0.86, edgecolor=INK, lw=0.4, zorder=3)
    for yi, (_, wv, col, htxt) in enumerate(rows_b):
        ax_b.text(wv + 55, yi, f"W = {wv:,.0f}\n({htxt})", va="center", ha="left", fontsize=4.9,
                  fontweight="bold" if col == INDIGO else "normal", color=col)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([r[0] for r in rows_b], fontsize=5.1)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 4150)
    ax_b.set_xlabel("Total information weight W = Σ p̂(1−p̂)", fontsize=5.6)
    ax_b.text(0.98, 0.04, "0.01 < p̂ < 0.99 boundary:\nW = 255 (5'SS), 202 (3'SS)",
              transform=ax_b.transAxes, ha="right", va="bottom", fontsize=4.6, color=DARK_GREY,
              bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=LIGHT_GREY, lw=0.45))

    # Panel c: Hard-decoy SpliceAI-10k planted-effect 20-replicate detection grids (5'SS & 3'SS)
    ax_c = fig.add_subplot(gs2[0, 1])
    ax_c.set_xlim(-1.85, 10.4)
    ax_c.set_ylim(-0.6, 5.2)
    ax_c.axis("off")
    panel_label(ax_c, "c", "Planted-effect power on SpliceAI-10k hard decoys (20 replicates each)", x=-0.09, y=1.07)

    betas = [("beta_0.0", "OR = 1.0×\n(null)"), ("beta_0.5", "OR = 1.65×\n(β = 0.5)"), ("beta_0.8", "OR = 2.23×\n(β = 0.8)"), ("beta_1.2", "OR = 3.32×\n(β = 1.2)")]
    col_x = [1.8, 4.2, 6.6, 9.0]
    for cx, (_, blbl) in zip(col_x, betas):
        ax_c.text(cx, 4.85, blbl, ha="center", va="bottom", fontsize=5.1, fontweight="bold", color=INK)

    for row_i, (lbl_r, key_r, y_base) in enumerate([
        ("5'SS\n(W=266)\npair (−4,+6)", "shared_domain_5ss", 2.95),
        ("3'SS\n(W=213)\npair (−23,−8)", "shared_domain_3ss", 0.65),
    ]):
        ax_c.text(-1.75, y_base + 0.55, lbl_r, ha="left", va="center", fontsize=5.0, fontweight="bold", color=INDIGO)
        curves = b2_hd[key_r]["power_gate"]["curves"]
        for cx, (bkey, _) in zip(col_x, betas):
            rec = curves[bkey]
            # For null (beta_0.0) show any_o2 (FWER); for planted betas show target_pair_hits!
            hits = rec["any_o2"] if bkey == "beta_0.0" else rec["target_pair_hits"]
            # Draw 4x5 grid of 20 circles
            for k in range(20):
                rr, cc = divmod(k, 5)
                px = cx - 0.64 + cc * 0.32
                py = y_base + 1.05 - rr * 0.32
                is_hit = k < hits
                fc = (ORANGE if bkey == "beta_0.0" else INDIGO) if is_hit else BG_GREY
                ec = INK if is_hit else LIGHT_GREY
                ax_c.scatter(px, py, s=16, facecolor=fc, edgecolor=ec, lw=0.45, zorder=3)
            pct = int(round(100.0 * hits / 20))
            lbl_h = f"{hits}/20 ({pct}%)"
            ax_c.text(cx, y_base - 0.18, lbl_h, ha="center", va="top", fontsize=4.9,
                      fontweight="bold" if hits >= 12 else "normal",
                      color=INDIGO if (bkey != "beta_0.0" and hits >= 12) else DARK_GREY)

    ax_c.text(5.4, -0.58, "Observed SpliceAI hard-decoy scan (0/666 5'SS, 0/703 3'SS)\nrules out unmodeled pairs ≥ 3.3× (95% / 60% power)",
              ha="center", va="bottom", linespacing=1.15, fontsize=4.8, fontstyle="italic", color=DARK_GREY)

    # ==================================================================
    # Row 3: Panel d (Wong 2018 BRCA2 GT vs GC variance & R^2) + Panel e (Separate-axis GT residual F_1)
    # ==================================================================
    gs3 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[2], width_ratios=[1.15, 1.18], wspace=0.32)

    # Panel d: GT vs GC held-out R^2 (with explicit outcome variance Var(y) labels!)
    ax_d = fig.add_subplot(gs3[0, 0])
    clean_axes(ax_d, grid_axis="y")
    panel_label(ax_d, "d", "BRCA2 exon 17 assay: GT vs non-canonical GC donor R²", x=-0.14, y=1.06)

    ws = ssum["wong_brca2_subsets"]
    models_w = [
        ("GE Additive\n(order-1)", "R2_GE_Additive", SLATE),
        ("MaxEntScan\n(9-mer)", "R2_MaxEntScan_GE_subsetfit", WINE),
        ("SpliceAI-10k\n(genomic)", "R2_SpliceAI_GE_subsetfit", INDIGO),
        ("GE Pairwise\n(order-2)", "R2_GE_Pairwise", TEAL),
    ]
    xw = np.arange(len(models_w))
    wb = 0.36
    r2_gt = [ws["GT"][k] for _, k, _ in models_w]
    r2_gc = [max(0.0, ws["GC"][k]) for _, k, _ in models_w]
    ax_d.bar(xw - wb / 2, r2_gt, width=wb, color=[c for _, _, c in models_w], edgecolor=INK, lw=0.45, zorder=3,
             label=f"Canonical GT (n={ws['GT']['n']:,}, Var={ws['GT']['var_y']:.2f})")
    ax_d.bar(xw + wb / 2, r2_gc, width=wb, color=[c for _, _, c in models_w], alpha=0.35, hatch="///", edgecolor=INK, lw=0.45, zorder=3,
             label=f"Non-canonical GC (n={ws['GC']['n']:,}, Var={ws['GC']['var_y']:.2f})")
    for xi, (vg, vc) in enumerate(zip(r2_gt, r2_gc)):
        ax_d.text(xi - wb / 2, vg + 0.02, f"{vg:.2f}", ha="center", va="bottom", fontsize=4.9, fontweight="bold", color=INK)
        ax_d.text(xi + wb / 2, vc + 0.02, f"{vc:.2f}", ha="center", va="bottom", fontsize=4.7, color=DARK_GREY)
    ax_d.set_xticks(xw)
    ax_d.set_xticklabels([m[0] for m in models_w], fontsize=5.1)
    ax_d.set_ylim(0, 1.02)
    ax_d.set_ylabel("Held-out test R² (log₁₀ PSI)", fontsize=5.7)
    ax_d.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.7)
    ax_d.text(0.98, 0.95, f"All 6,078 variants:\nMaxEnt {ws['All']['R2_MaxEntScan_GE']:.2f} | SpliceAI {ws['All']['R2_SpliceAI_GE']:.2f}",
              transform=ax_d.transAxes, ha="right", va="top", fontsize=4.6, color=DARK_GREY,
              bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=LIGHT_GREY, lw=0.45))

    # Panel e: SEPARATE-AXIS GT-only order-1 residual profiles (MaxEntScan top, SpliceAI bottom!)
    gs_e = gridspec.GridSpecFromSubplotSpec(2, 1, subplot_spec=gs3[0, 1], hspace=0.38)
    w_me = [r for r in read_tsv(sdir / "wong_GT_MaxEntScan_GE.order1.tsv") if r["excluded"] != "1"]
    w_sa = [r for r in read_tsv(sdir / "wong_GT_SpliceAI_GE.order1.tsv") if r["excluded"] != "1"]
    offs_w = [int(r["offset"]) for r in w_me]
    x_pos_w = np.arange(len(offs_w))

    for sub_i, (rows_w, m_lbl, col_w, meta_key) in enumerate([
        (w_me, "MaxEntScan (GT-only residuals)", WINE, "MaxEntScan_GE"),
        (w_sa, "SpliceAI-10k (GT-only residuals)", INDIGO, "SpliceAI_GE"),
    ]):
        ax_e = fig.add_subplot(gs_e[sub_i, 0])
        clean_axes(ax_e, grid_axis="y")
        if sub_i == 0:
            panel_label(ax_e, "e", "GT-only order-1 residuals (separate F₁ scales)", x=-0.14, y=1.23)
        fv = [float(r["f1"]) for r in rows_w]
        sv = [float(r["p_adj"]) <= 0.05 for r in rows_w]
        q95_w = ssum["wong_brca2_gt_audits"][meta_key]["q95_o1"]
        q80_w = ssum["wong_brca2_gt_audits"][meta_key]["q80_o1"]
        ax_e.bar(x_pos_w, fv, width=0.58, color=[col_w if s else LIGHT_GREY for s in sv], edgecolor=INK, lw=0.4, zorder=3)
        ax_e.axhline(q95_w, color=ORANGE, lw=0.85, ls="--", zorder=4)
        for xi, val, is_s in zip(x_pos_w, fv, sv):
            if is_s:
                ax_e.text(xi, val + max(fv) * 0.04, f"{val:.1f}", ha="center", va="bottom", fontsize=4.7, fontweight="bold", color=col_w)
        ax_e.set_xticks(x_pos_w)
        ax_e.set_xticklabels([f"+{o}" if o > 0 else f"−{abs(o)}" for o in offs_w], fontsize=5.1)
        ax_e.set_ylim(0, max(max(fv), q95_w) * 1.28)
        ax_e.set_ylabel("F₁", fontsize=5.5)
        ax_e.set_title(f"{m_lbl}  (q₉₅={q95_w:.2f}; {sum(sv)}/7 pos)", fontsize=5.3, color=col_w, pad=2)
        if sub_i == 1:
            ax_e.set_xlabel("5'SS position (invariant +1 G, +2 T excluded)", fontsize=5.5)

    save_fig(fig, "fig6_splicing")


if __name__ == "__main__":
    build_fig6()
