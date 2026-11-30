"""Figure 5: Residual auditing of nested somatic k-mer ladders, published germline
models (Baymer & Roulette), and the chromosome 18 regional-GC diagnostic.

Panels:
  a  Nested somatic k-mer ladder (3->11-mer + sparse WEFT model) on SBS2, SBS7a, SBS17b: 2D residual heatmap + Delta-LL
  b  Published germline Baymer 3x3 confirmation grid (chr22, chr20, chr18 x AUROC, o2 hits, o1 hits across 3->9-mer)
  c  chr22 C>T_CpG 2D per-position residual strips: Baymer 3/5/7/9-mer vs Roulette v5.2 (with exact W & o1/o2 hits)
  d  chr18 vs chr20 A>C megabase GC% and residual z-score ribbon + GC-subset audit summary (Low/Mid/High GC)
  e  chr18 A>C Baymer_9mer 20-position window residual profile (F_1 colored by signed GC-minus-AT residual: 18/20 neg.)
"""
from __future__ import annotations

import matplotlib.gridspec as gridspec
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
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
    LIGHT_PURPLE,
    MID_PURPLE,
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


def build_fig5() -> None:
    setup_rc()
    a3_22 = load_json(RES_DIR / "a3_germline/a3_summary.json")
    a3_even = load_json(RES_DIR / "a3_germline/a3_confirm_chr20_chr18.json")
    chr18_diag = load_json(RES_DIR / "a3_germline/a3_chr18_diagnostic.json")
    gexp = load_json(ASSETS_DIR / "germline_exports/germline_exports_summary.json")
    sky = load_json(RES_DIR / "p6_skyscraper_layers/nested_skyscraper_summary.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 218.0 * MM_TO_IN))
    outer = gridspec.GridSpec(
        3, 1,
        height_ratios=[1.02, 1.24, 1.12],
        hspace=0.44,
        left=0.055, right=0.985, top=0.955, bottom=0.042,
    )

    # ==================================================================
    # Row 1: Panel a (Nested somatic k-mer ladder 3->11-mer + sparse WEFT model)
    # ==================================================================
    gs_a_row = gridspec.GridSpecFromSubplotSpec(
        1, 5, subplot_spec=outer[0], width_ratios=[1.00, 1.00, 1.00, 0.56, 1.15], wspace=0.34
    )
    sky_dir = RES_DIR / "p6_skyscraper_layers"
    layers = ["3mer", "5mer", "7mer", "9mer", "11mer", "WEFT"]
    layer_lbls = ["3-mer", "5-mer", "7-mer", "9-mer", "11-mer", "WEFT"]
    offs28 = [o for o in list(range(-15, 0)) + list(range(1, 16)) if abs(o) >= 2]

    im_sky = None
    for si, sig_name in enumerate(["SBS2", "SBS7a", "SBS17b"]):
        ax_s = fig.add_subplot(gs_a_row[0, si])
        if si == 0:
            panel_label(ax_s, "a", "Somatic nested k-mer ladder (3→11-mer) vs sparse WEFT model (2D F₁ strips & held-out ΔLL)", x=-0.16, y=1.12)
        mat_s = np.zeros((len(layers), len(offs28)))
        sig_s = np.zeros((len(layers), len(offs28)), dtype=bool)
        for li, lkey in enumerate(layers):
            rows = [r for r in read_tsv(sky_dir / f"{sig_name}_{lkey}.order1.tsv") if r["excluded"] != "1"]
            rmap = {int(r["offset"]): r for r in rows}
            for ji, o in enumerate(offs28):
                mat_s[li, ji] = float(rmap[o]["f1"])
                sig_s[li, ji] = float(rmap[o]["p_adj"]) <= 0.05
        im_sky = ax_s.imshow(np.log1p(mat_s), cmap="Purples", aspect="auto", vmin=0, vmax=np.log1p(120.0))
        for li in range(len(layers)):
            for ji in range(len(offs28)):
                if sig_s[li, ji]:
                    ax_s.plot(ji, li, "o", ms=1.9, color=ORANGE, markeredgecolor="none")
        ax_s.axvline(13.5, color=INK, lw=0.7)
        ax_s.set_yticks(range(len(layers)))
        ax_s.set_yticklabels(layer_lbls if si == 0 else [], fontsize=5.1)
        ax_s.set_xticks([0, 7, 13.5, 20, 27])
        ax_s.set_xticklabels(["−15", "−8", "0", "+8", "+15"], fontsize=4.8)
        ax_s.set_title(sig_name, fontsize=6.0, fontweight="bold", color=DARK_PURPLE, pad=2)
        ax_s.set_xlabel("Offset (bp)", fontsize=5.2)
        # Annotate pair hit counts on right edge of each row
        recs_sky = {r["key"]: r for r in sky[sig_name]}
        for li, lkey in enumerate(layers):
            r = recs_sky[lkey]
            ax_s.text(28.3, li, f"{r['sig_o2']}", va="center", ha="left", fontsize=4.6,
                      fontweight="bold" if lkey == "WEFT" else "normal",
                      color=TEAL if r["sig_o2"] == 0 else DARK_GREY)
        ax_s.text(28.3, -0.75, "o2", va="bottom", ha="left", fontsize=4.5, color=DARK_GREY)

    # Dedicated thin colorbar column for the three 2D F_1 somatic strips
    ax_cb_sky = fig.add_subplot(gs_a_row[0, 3])
    ax_cb_sky.axis("off")
    cax_sky = ax_cb_sky.inset_axes([0.05, 0.06, 0.16, 0.88])
    cb_sky = fig.colorbar(im_sky, cax=cax_sky)
    cb_sky.set_label("log(1 + F₁)", fontsize=4.9, labelpad=1.5)
    cb_sky.ax.tick_params(labelsize=4.5, pad=1.2)

    # Right panel in Row 1: Held-out Delta-LL curves + refit-null status
    ax_dll = fig.add_subplot(gs_a_row[0, 4])
    clean_axes(ax_dll, grid_axis="y")
    ax_dll.set_title("Held-out ΔLL vs 3-mer", fontsize=5.9, fontweight="bold", color=INK, pad=2)
    for sig_name, col in [("SBS2", DARK_PURPLE), ("SBS7a", ORANGE), ("SBS17b", TEAL)]:
        recs = {r["key"]: r for r in sky[sig_name]}
        vals = [1000.0 * recs[k]["delta_ll_vs_3mer"] for k in layers]
        ax_dll.plot(range(len(layers)), vals, "-o", ms=2.8, lw=1.15, color=col, label=sig_name)
    ax_dll.set_xticks(range(len(layers)))
    ax_dll.set_xticklabels(["3", "5", "7", "9", "11", "W"], fontsize=5.0)
    ax_dll.set_xlabel("Model (W = WEFT)", fontsize=5.2)
    ax_dll.set_ylabel("ΔLL (×10⁻³ nats/site)", fontsize=5.2)
    ax_dll.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.7)
    ax_dll.text(0.98, 0.20, "Refit null p:\nSBS2=0.56, 17b=0.12", transform=ax_dll.transAxes,
                ha="right", va="bottom", fontsize=4.5, color=TEAL,
                bbox=dict(boxstyle="round,pad=0.18", fc="white", ec=TEAL, lw=0.45))

    # ==================================================================
    # Row 2: Panel b (Baymer 3x3 confirmation grid) + Panel c (chr22 C>T_CpG 2D strips)
    # ==================================================================
    gs1 = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=outer[1], width_ratios=[1.48, 1.0], wspace=0.28)
    gs_b_grid = gridspec.GridSpecFromSubplotSpec(3, 3, subplot_spec=gs1[0, 0], hspace=0.28, wspace=0.24)

    # Map class names across chr22 (a3_summary) and chr20/chr18 (a3_confirm_chr20_chr18)
    # Emphasize C>T_CpG and A>C in bold; fade the 5 other classes to muted grey for clean scanning
    cls_bg = ["C>T_nonCpG", "A>G", "A>T", "C>A", "C>G"]
    cls_hi = [("C>T_CpG", DARK_PURPLE), ("A>C", ORANGE)]
    models_k = ["Baymer_3mer", "Baymer_5mer", "Baymer_7mer", "Baymer_9mer"]
    k_labels = ["3", "5", "7", "9"]

    def get_chrom_metric(chrom: str, cls: str, mname: str, key: str) -> float:
        if chrom == "chr22":
            sub = a3_22["classes"][cls]["audits"][mname]
        else:
            sub = a3_even["chroms"][chrom][cls]["audits"][mname]
        return float(sub[key])

    chroms_order = ["chr22", "chr20", "chr18"]
    metrics_rows = [
        ("auroc", "AUROC"),
        ("sig_o2", "Order-2 hits (/190)"),
        ("sig_o1", "Order-1 hits (/20)"),
    ]
    axes_b = {}
    for ri, (mkey, mylabel) in enumerate(metrics_rows):
        for ci, ch in enumerate(chroms_order):
            ax = fig.add_subplot(gs_b_grid[ri, ci])
            axes_b[(ri, ci)] = ax
            clean_axes(ax, grid_axis="y")
            if ri == 0:
                ax.set_title(ch, fontsize=6.0, fontweight="bold", color=INK, pad=2)
            # Plot 5 background classes in muted grey first
            for bi_idx, cls in enumerate(cls_bg):
                vals = [get_chrom_metric(ch, cls, mk, mkey) for mk in models_k]
                ax.plot(range(4), vals, "-o", ms=1.2, lw=0.65, color="#9aa5b1", alpha=0.45,
                        zorder=2, label="5 other classes" if (ri == 0 and ci == 1 and bi_idx == 0) else None)
            # Plot focal classes bold on top
            for cls, col_hi in cls_hi:
                vals = [get_chrom_metric(ch, cls, mk, mkey) for mk in models_k]
                ax.plot(range(4), vals, "-o", ms=2.4, lw=1.35, color=col_hi, alpha=0.96,
                        zorder=4, label=cls if (ri == 0 and ci == 1) else None)
            ax.set_xticks(range(4))
            ax.set_xticklabels(k_labels if ri == 2 else [], fontsize=5.0)
            if ri == 2:
                ax.set_xlabel("Baymer k-mer", fontsize=5.2)
            if ci == 0:
                ax.set_ylabel(mylabel, fontsize=5.2)
            ax.tick_params(labelsize=4.8)
            if mkey == "sig_o2":
                ax.set_ylim(-1, 32)
                if ch == "chr18":
                    ax.text(0.04, 0.05, "A>C 9-mer: 12", transform=ax.transAxes, ha="left", va="bottom", fontsize=4.7, fontweight="bold", color=ORANGE)
            elif mkey == "sig_o1":
                ax.set_ylim(-0.8, 19.5)
                if ch == "chr18":
                    ax.text(0.04, 0.05, "A>C 9-mer: 16", transform=ax.transAxes, ha="left", va="bottom", fontsize=4.7, fontweight="bold", color=ORANGE)
            elif mkey == "auroc":
                ax.set_ylim(0.51, 0.72)
                if ch == "chr22":
                    ax.text(0.04, 0.97, "CpG: 3→5 dip", transform=ax.transAxes, ha="left", va="top", fontsize=4.4, color=DARK_PURPLE)
            if ri == 0 and ci == 1:
                handles_b, labels_b = ax.get_legend_handles_labels()
                # Order focal classes first: C>T_CpG, A>C, 5 other classes
                order_leg = [1, 2, 0]
                ax.legend([handles_b[i] for i in order_leg], [labels_b[i] for i in order_leg],
                          loc="lower center", bbox_to_anchor=(0.5, 1.18), frameon=False, fontsize=4.8, ncol=3,
                          handlelength=1.5, columnspacing=1.2, handletextpad=0.4, borderaxespad=0.0)

    # Panel c: chr22 C>T_CpG 2D per-position residual strips (Baymer 3..9 vs Roulette)
    gs_c = gridspec.GridSpecFromSubplotSpec(1, 2, subplot_spec=gs1[0, 1], width_ratios=[1.0, 0.20], wspace=0.0)
    ax_c = fig.add_subplot(gs_c[0, 0])
    # Panel b / c titles at a common figure height above the class legend
    pb_top = axes_b[(0, 0)].get_position()
    pc_top = ax_c.get_position()
    y_title_fig = pb_top.y1 + 0.44 * pb_top.height
    panel_label(axes_b[(0, 0)], "b", "Published germline Baymer 3→9-mer confirmation across 3 held-out chromosomes",
                x=-0.28, y=(y_title_fig - pb_top.y0) / pb_top.height)
    panel_label(ax_c, "c", "chr22 C>T at CpG: Baymer vs Roulette (2D F₁)", x=-0.30, y=(y_title_fig - pc_top.y0) / pc_top.height)

    gdir = ASSETS_DIR / "germline_exports"
    b_models = [
        ("Baymer 3-mer", "Baymer_3mer"),
        ("Baymer 5-mer", "Baymer_5mer"),
        ("Baymer 7-mer", "Baymer_7mer"),
        ("Baymer 9-mer", "Baymer_9mer"),
        ("Roulette v5.2", "Roulette_v5.2"),
    ]
    offs20 = list(range(-10, 0)) + list(range(1, 11))
    mat_b = np.zeros((len(b_models), 20))
    sig_b = np.zeros((len(b_models), 20), dtype=bool)
    meta_cpg = gexp["chr22_meta"]["C>T_CpG"]["models"]
    for ri, (lbl, mkey) in enumerate(b_models):
        rows = read_tsv(gdir / f"chr22_CpG_{mkey}.order1.tsv")
        rmap = {int(r["offset"]): r for r in rows}
        for ji, o in enumerate(offs20):
            mat_b[ri, ji] = float(rmap[o]["f1"])
            sig_b[ri, ji] = float(rmap[o]["p_adj"]) <= 0.05

    im_b = ax_c.imshow(np.log1p(mat_b), cmap="Purples", aspect="auto", vmin=0, vmax=np.log1p(45.0))
    for ri in range(len(b_models)):
        for ji in range(20):
            if sig_b[ri, ji]:
                ax_c.plot(ji, ri, "o", ms=2.6, color=ORANGE, markeredgecolor="white", markeredgewidth=0.35)
    y_lbls_b = []
    for lbl, mkey in b_models:
        m = meta_cpg[mkey]
        y_lbls_b.append(f"{lbl}\nW={m['total_weight']:,.0f}\n{m['sig_o1']}/20, {m['sig_o2']}/190")
    ax_c.set_yticks(range(len(b_models)))
    ax_c.set_yticklabels(y_lbls_b, fontsize=4.8, linespacing=1.05)
    ax_c.set_xticks([0, 4, 9, 10, 14, 19])
    ax_c.set_xticklabels(["−10", "−6", "−1", "+1", "+5", "+10"], fontsize=4.9)
    _xt = ax_c.get_xticklabels()
    _xt[2].set_horizontalalignment("right")
    _xt[3].set_horizontalalignment("left")
    ax_c.axvline(9.5, color=INK, lw=0.9)
    ax_c.set_xlabel("Flanking position around CpG C (bp; orange = FWER ≤ 0.05)", fontsize=5.2)
    cax_b = ax_c.inset_axes([1.04, 0.09, 0.045, 0.82])
    cb_b = fig.colorbar(im_b, cax=cax_b)
    cb_b.set_label("log(1 + F₁)", fontsize=5.1)
    cb_b.ax.tick_params(labelsize=4.7)

    # ==================================================================
    # Row 3: Panel d (chr18 vs chr20 Mb ribbon + GC split) + Panel e (chr18 A>C 20-pos strip)
    # ==================================================================
    gs3 = gridspec.GridSpecFromSubplotSpec(1, 3, subplot_spec=outer[2], width_ratios=[1.55, 0.92, 1.05], wspace=0.32)

    # Panel d left: chr18 vs chr20 distal-arm Mb residual z & GC% ribbon
    ax_d1 = fig.add_subplot(gs3[0, 0])
    clean_axes(ax_d1, grid_axis="y")
    panel_label(ax_d1, "d", "chr18 A>C outlier localizes to GC-poor megabase domains (vs chr20)", x=-0.10, y=1.13)

    mbs18 = chr18_diag["chr18_A>C"]["all_mbs"]
    mbs20 = chr18_diag["chr20_A>C"]["all_mbs"]
    x18 = np.array([r["mb"] for r in mbs18])
    z18 = np.array([r["z_score"] for r in mbs18])
    gc18 = np.array([r["gc_all"] for r in mbs18])
    x20 = np.array([r["mb"] for r in mbs20])
    z20 = np.array([r["z_score"] for r in mbs20])

    # Shade GC-poor (<36%) domains along chr18
    for mb, gc in zip(x18, gc18):
        if gc < 0.36:
            ax_d1.axvspan(mb - 0.5, mb + 0.5, color=ORANGE, alpha=0.14, zorder=1)
    ax_d1.axhline(0.0, color=INK, lw=0.6, ls="--", zorder=2)
    ax_d1.plot(x18, z18, "-o", ms=2.4, lw=1.05, color=ORANGE, label="chr18 A>C (distal 43–80 Mb)", zorder=4)
    ax_d1.plot(x20, z20, "-s", ms=2.0, lw=0.85, color=SLATE, alpha=0.8, label="chr20 A>C (distal 32–64 Mb)", zorder=3)
    # Callout in the empty upper-left corner; elbow arrow runs above all data (z = 15) then drops to the peak
    ax_d1.annotate("65–68 Mb\n(GC 30–32%,\nz = +7.5 to\n+13.8)", xy=(66, 14.1), xytext=(31.0, 15.4),
                   fontsize=4.8, fontweight="bold", color=ORANGE, ha="left", va="top", linespacing=1.05,
                   arrowprops=dict(arrowstyle="->", color=ORANGE, lw=0.75, relpos=(1.0, 0.88),
                                   connectionstyle="angle,angleA=0,angleB=90,rad=0", shrinkA=1.5, shrinkB=1.0))
    ax_d1.set_xlabel("Genomic coordinate (Mb)", fontsize=5.6)
    ax_d1.set_ylabel("Megabase residual z-score", fontsize=5.6)
    ax_d1.set_ylim(-8.5, 16.0)
    # Legend and shading key moved above the axes (inside they covered chr20/chr18 points and the shaded domains)
    ax_d1.legend(loc="lower left", bbox_to_anchor=(0.0, 1.005), frameon=False, fontsize=4.7, borderaxespad=0.0,
                 handlelength=1.6, labelspacing=0.25)
    ax_d1.text(1.0, 1.01, "Shaded = chr18 GC < 36%", transform=ax_d1.transAxes, ha="right", va="bottom", fontsize=4.6, color=ORANGE)

    # Panel d right: GC-subset audits on chr18 A>C (Low/Mid/High GC with W)
    ax_d2 = fig.add_subplot(gs3[0, 1])
    clean_axes(ax_d2, grid_axis="x")
    gc_sub = chr18_diag["chr18_A>C"]["gc_domain_split"]
    gc_cats = [
        ("Low GC\n(<36%)", gc_sub["low_gc_lt_0.36"], ORANGE),
        ("Mid GC\n(36–41%)", gc_sub["mid_gc_0.36_0.41"], SLATE),
        ("High GC\n(≥41%)", gc_sub["high_gc_ge_0.41"], TEAL),
    ]
    yg = np.arange(len(gc_cats))
    h_b = 0.34
    ax_d2.barh(yg - h_b / 2, [c[1]["sig_o1"] for c in gc_cats], height=h_b, color=[c[2] for c in gc_cats], edgecolor=INK, lw=0.4, label="Order-1 (/20)")
    ax_d2.barh(yg + h_b / 2, [c[1]["sig_o2"] for c in gc_cats], height=h_b, color=[c[2] for c in gc_cats], alpha=0.45, edgecolor=INK, lw=0.4, hatch="///", label="Order-2 (/190)")
    for yi, (_, rec, _) in enumerate(gc_cats):
        ax_d2.text(max(rec["sig_o1"], rec["sig_o2"]) + 0.5, yi, f"{rec['sig_o1']}/20, {rec['sig_o2']}/190\n(W={rec['W']:,.0f})",
                   va="center", ha="left", fontsize=4.7, color=INK)
    ax_d2.set_yticks(yg)
    ax_d2.set_yticklabels([c[0] for c in gc_cats], fontsize=5.1)
    ax_d2.invert_yaxis()
    ax_d2.set_xlim(0, 21.5)
    ax_d2.set_xlabel("Significant residual hits", fontsize=5.5)
    ax_d2.set_title("chr18 A>C by Mb GC", fontsize=5.7, fontweight="bold", color=INK, pad=2)
    ax_d2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.5)

    # Panel e: chr18 A>C Baymer_9mer 20-position window residual profile (F_1 colored by signed GC-AT residual)
    ax_e = fig.add_subplot(gs3[0, 2])
    clean_axes(ax_e, grid_axis="y")
    panel_label(ax_e, "e", "chr18 A>C window strip (18/20 GC−AT < 0)", x=-0.26, y=1.13)

    o1_18 = read_tsv(gdir / "chr18_AC_Baymer9.order1.tsv")
    signed_map = {r["offset"]: r["gc_minus_at_resid"] for r in gexp["chr18_AC_baymer9_summary"]["pos_signed_gc_minus_at"]}
    offs18 = [int(r["offset"]) for r in o1_18]
    f1_18 = [float(r["f1"]) for r in o1_18]
    cols18 = [ORANGE if signed_map[o] < 0 else TEAL for o in offs18]
    ax_e.bar(range(20), f1_18, width=0.72, color=cols18, edgecolor=INK, lw=0.35, zorder=3)
    q95_18 = gexp["chr18_AC_baymer9_summary"]["q95_o1"]
    ax_e.axhline(q95_18, color=INK, lw=0.8, ls="--", zorder=4)
    ax_e.text(9, f1_18[9] + 1.2, "−1", ha="center", va="bottom", fontsize=5.0, fontweight="bold", color=ORANGE)
    # Left-aligned on the +1 bar so it clears the taller -1 bar next to it
    ax_e.text(9.64, f1_18[10] + 1.2, "+1", ha="left", va="bottom", fontsize=5.0, fontweight="bold", color=TEAL)
    ax_e.set_xticks([0, 4, 9, 10, 14, 19])
    ax_e.set_xticklabels(["−10", "−6", "−1", "+1", "+5", "+10"], fontsize=5.0)
    _xte = ax_e.get_xticklabels()
    _xte[2].set_horizontalalignment("right")
    _xte[3].set_horizontalalignment("left")
    ax_e.set_xlabel("Flanking position around A>C (bp)", fontsize=5.5)
    ax_e.set_ylabel("Weighted residual F₁", fontsize=5.5)
    ax_e.set_ylim(0, 64)
    # Legend patches
    ax_e.legend(
        handles=[
            mpatches.Patch(fc=ORANGE, ec=INK, lw=0.4, label="GC < AT resid (18/20)"),
            mpatches.Patch(fc=TEAL, ec=INK, lw=0.4, label="GC > AT resid (2/20)"),
            # q95 key moved into the legend (its in-plot label sat on the +7..+10 bars)
            Line2D([], [], color=INK, lw=0.8, ls="--", label=f"q₉₅={q95_18:.1f}"),
        ],
        loc="upper right", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.5,
    )

    save_fig(fig, "fig5_mutation_models")


if __name__ == "__main__":
    build_fig5()
