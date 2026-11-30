"""Build Extended Data Figures 1-5 from committed WEFT benchmark outputs."""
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
    ED_DIR,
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
    load_json,
    panel_label,
    read_tsv,
    save_fig,
    setup_rc,
)


def build_ed1_simpson_and_gpd() -> None:
    """Extended Data Fig. 1: Simpson pooling inflation vs exact stratified IPF, and max-T GPD tail."""
    setup_rc()
    dd_dir = ASSETS_DIR / "pooled_vs_stratified_dd"

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 108.0 * MM_TO_IN))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.1, 1.1, 1.15], wspace=0.38, left=0.065, right=0.985, top=0.88, bottom=0.14)

    # Panel a: SBS1 vs SBS5_C negative control (pooled vs stratified G^2 across 378 pairs)
    ax_a = fig.add_subplot(gs[0, 0])
    clean_axes(ax_a, grid_axis="both")
    panel_label(ax_a, "a", "Negative control (SBS1 vs SBS5)", x=-0.18, y=1.08)

    r_pool = { (int(r["off1"]), int(r["off2"])): float(r["g2_dd"]) for r in read_tsv(dd_dir / "SBS1_vs_SBS5_C_pooled.order2.tsv") if r["excluded"] != "1" }
    r_str = { (int(r["off1"]), int(r["off2"])): float(r["g2_dd"]) for r in read_tsv(dd_dir / "SBS1_vs_SBS5_C_stratified.order2.tsv") if r["excluded"] != "1" }
    keys = sorted(r_pool)
    xp = np.array([r_pool[k] for k in keys])
    ys = np.array([r_str[k] for k in keys])
    ax_a.plot([0, 120], [0, 120], color=INK, lw=0.7, ls="--", zorder=2)
    ax_a.scatter(xp, ys, s=9, color=ORANGE, alpha=0.7, edgecolor="white", lw=0.2, zorder=3)
    sm_p = load_json(dd_dir / "SBS1_vs_SBS5_C_pooled.summary.json")
    sm_s = load_json(dd_dir / "SBS1_vs_SBS5_C_stratified.summary.json")
    ax_a.set_xlim(0, 122)
    ax_a.set_ylim(0, 122)
    ax_a.set_xlabel("Pooled contrast G² (Simpson bias)", fontsize=5.6)
    ax_a.set_ylabel("Exact stratified contrast G²", fontsize=5.6)
    # Upper-left corner is empty (above the identity line); lower right holds the point cloud.
    ax_a.text(0.04, 0.96,
              f"Pooled: λ₂={sm_p['lambda_2']:.3f}, max={xp.max():.1f}\nStratified: λ₂={sm_s['lambda_2']:.3f}, max={ys.max():.1f}",
              transform=ax_a.transAxes, ha="left", va="top", fontsize=4.9,
              bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=ORANGE, lw=0.5))

    # Panel b: SBS2 vs SBS5_C (pooled vs stratified G^2)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_axes(ax_b, grid_axis="both")
    panel_label(ax_b, "b", "APOBEC contrast (SBS2 vs SBS5)", x=-0.18, y=1.08)

    r_pool2 = { (int(r["off1"]), int(r["off2"])): float(r["g2_dd"]) for r in read_tsv(dd_dir / "SBS2_vs_SBS5_C_pooled.order2.tsv") if r["excluded"] != "1" }
    r_str2 = { (int(r["off1"]), int(r["off2"])): float(r["g2_dd"]) for r in read_tsv(dd_dir / "SBS2_vs_SBS5_C_stratified.order2.tsv") if r["excluded"] != "1" }
    keys2 = sorted(r_pool2)
    xp2 = np.array([r_pool2[k] for k in keys2])
    ys2 = np.array([r_str2[k] for k in keys2])
    ax_b.plot([0, 460], [0, 460], color=INK, lw=0.7, ls="--", zorder=2)
    ax_b.scatter(xp2, ys2, s=9, color=DARK_PURPLE, alpha=0.7, edgecolor="white", lw=0.2, zorder=3)
    sm_p2 = load_json(dd_dir / "SBS2_vs_SBS5_C_pooled.summary.json")
    sm_s2 = load_json(dd_dir / "SBS2_vs_SBS5_C_stratified.summary.json")
    ax_b.set_xlim(0, 465)
    ax_b.set_ylim(0, 465)
    ax_b.set_xlabel("Pooled contrast G²", fontsize=5.6)
    ax_b.set_ylabel("Exact stratified contrast G²", fontsize=5.6)
    ax_b.text(0.96, 0.05,
              f"Pooled: 2 sig, λ₂={sm_p2['lambda_2']:.3f}\nStratified: 6 sig, λ₂={sm_s2['lambda_2']:.3f}",
              transform=ax_b.transAxes, ha="right", va="bottom", fontsize=4.9,
              bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=DARK_PURPLE, lw=0.5))

    # Panel c: Westfall-Young max-T tail & GPD fit on SBS2 validation (1,000 permutations)
    ax_c = fig.add_subplot(gs[0, 2])
    clean_axes(ax_c, grid_axis="both")
    panel_label(ax_c, "c", "Max-T permutation tail & GPD fit", x=-0.18, y=1.08)

    pmax = np.sort(np.array([float(r["max_o2"]) for r in read_tsv(ASSETS_DIR / "sbs2_val_excl.perm_max.tsv")]))
    sm2 = load_json(ASSETS_DIR / "sbs2_val_excl.summary.json")
    gpd = sm2["gpd_o2"]
    u_thr = gpd["threshold"]
    xi, sigma = gpd["xi"], gpd["sigma"]
    surv_emp = (len(pmax) - np.arange(len(pmax))) / (len(pmax) + 1.0)
    m_tail = pmax >= u_thr
    ax_c.semilogy(pmax[~m_tail], surv_emp[~m_tail], ".", ms=2.5, color=GREY, alpha=0.6, label="Empirical bulk (< q₇₅)")
    ax_c.semilogy(pmax[m_tail], surv_emp[m_tail], "o", ms=2.4, color=DARK_PURPLE, alpha=0.85, label="Empirical upper 250 tail")

    x_g = np.linspace(u_thr, max(pmax.max() + 5, 48.0), 100)
    exc = x_g - u_thr
    if abs(xi) < 1e-6:
        s_gpd = 0.25 * np.exp(-exc / sigma)
    else:
        s_gpd = 0.25 * np.power(np.maximum(1.0 + xi * exc / sigma, 1e-12), -1.0 / xi)
    ax_c.semilogy(x_g, s_gpd, "-", color=ORANGE, lw=1.2, label=f"GPD fit (ξ={xi:.2f}, σ={sigma:.2f})")
    ax_c.axvline(u_thr, color=SLATE, lw=0.75, ls=":")
    ax_c.set_xlabel("Permutation max pairwise G² (SBS2)", fontsize=5.6)
    ax_c.set_ylabel("Survival probability P(max G² ≥ x)", fontsize=5.6)
    ax_c.set_ylim(5e-4, 1.2)
    ax_c.legend(loc="lower left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.6)
    ax_c.text(0.97, 0.94, f"AD stat = {gpd['ad_stat']:.2f}\n(crit = {gpd['ad_crit']:.2f}, pass)",
              transform=ax_c.transAxes, ha="right", va="top", fontsize=4.7, color=TEAL,
              bbox=dict(boxstyle="round,pad=0.2", fc="white", ec=TEAL, lw=0.45))

    save_fig(fig, "ed1_simpson_and_gpd", subdir=ED_DIR)


def build_ed2_null_calibration() -> None:
    """Extended Data Fig. 2: Complete noise-only λ_2 & FWER calibration across 406 screens."""
    setup_rc()
    p5 = load_json(RES_DIR / "p5_pcawg/p5_pcawg_summary.json")
    a1 = load_json(RES_DIR / "a1_nonpcawg/a1_summary.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 98.0 * MM_TO_IN))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.25, 1.0], wspace=0.34, left=0.07, right=0.985, top=0.88, bottom=0.16)

    # Panel a: Genomic inflation factor lambda_2 across all 42 real control-vs-control cohorts
    ax_a = fig.add_subplot(gs[0, 0])
    clean_axes(ax_a, grid_axis="y")
    panel_label(ax_a, "a", "Genomic inflation factor λ₂ across 42 real control-vs-control cohorts", x=-0.12, y=1.08)

    l_pcawg = [r["lam2"] for r in p5["null_gate"]["per_cohort"]]
    l_wgs = [r["lam2"] for r in a1["wgs_null"]]
    l_wes = [r["lam2"] for r in a1["wes_null"]]
    groups = [
        ("PCAWG WGS\n(n = 19)", l_pcawg, DARK_PURPLE),
        ("External WGS\n(n = 17)", l_wgs, TEAL),
        ("External WES\n(n = 6)", l_wes, SLATE),
    ]
    rng = np.random.default_rng(11)
    ax_a.axhline(1.0, color=INK, lw=0.8, ls="--", zorder=2)
    for xi, (lbl, vals, col) in enumerate(groups):
        arr = np.array(vals)
        jit = rng.uniform(-0.18, 0.18, size=len(arr))
        ax_a.scatter(xi + jit, arr, s=16, color=col, alpha=0.8, edgecolor="white", lw=0.3, zorder=3)
        ax_a.plot([xi - 0.28, xi + 0.28], [np.median(arr), np.median(arr)], color=INK, lw=1.4, zorder=4)
        ax_a.text(xi, arr.max() + 0.015, f"med {np.median(arr):.3f}", ha="center", va="bottom", fontsize=5.0, color=col, fontweight="bold")
    ax_a.set_xticks(range(3))
    ax_a.set_xticklabels([g[0] for g in groups], fontsize=5.6)
    ax_a.set_ylabel("Pairwise median inflation factor λ₂", fontsize=5.8)
    ax_a.set_ylim(0.84, 1.20)

    # Panel b: Contrast inflation lambda_2 across 12 real stratified dd contrasts (honest reporting!)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_axes(ax_b, grid_axis="x")
    panel_label(ax_b, "b", "Stratified contrast λ₂ (external WGS & WES)", x=-0.18, y=1.08)

    dd_rows = sorted(a1["wgs_dd"] + [r for r in a1["wes_dd"] if "SBS10a_vs_SBS5" in r["contrast"] or "SBS1_vs_SBS5" in r["contrast"]],
                     key=lambda x: x["lam2"])
    names = [r["contrast"].replace("_vs_", " vs ").replace("WES_", "WES ") for r in dd_rows]
    lams = [r["lam2"] for r in dd_rows]
    cols = [GREY if "SBS1 vs" in n else (ORANGE if l > 1.25 else SLATE) for n, l in zip(names, lams)]
    yb = np.arange(len(dd_rows))
    ax_b.axvline(1.0, color=INK, lw=0.7, ls="--", zorder=2)
    ax_b.barh(yb, lams, height=0.58, color=cols, edgecolor=INK, lw=0.35, zorder=3)
    for yi, l in enumerate(lams):
        ax_b.text(l + 0.02, yi, f"{l:.2f}", va="center", ha="left", fontsize=4.7, color=INK,
                  path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels(names, fontsize=4.6)
    ax_b.set_xlim(0.85, 1.72)
    ax_b.set_xlabel("Contrast λ₂ (permutation thresholds adapt automatically)", fontsize=5.4)

    save_fig(fig, "ed2_null_calibration", subdir=ED_DIR)


def build_ed3_external_cohorts() -> None:
    """Extended Data Fig. 3: External nonPCAWG WGS replication across all cohorts & contrasts."""
    setup_rc()
    a1 = load_json(RES_DIR / "a1_nonpcawg/a1_summary.json")
    dd_ctrl = load_json(ASSETS_DIR / "dd_orientation_and_controls.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 108.0 * MM_TO_IN))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.25, 1.0], wspace=0.40, left=0.125, right=0.98, top=0.88, bottom=0.15)

    # Panel a: All external WGS cohorts with PCAWG replication rates & median 16-cell r
    ax_a = fig.add_subplot(gs[0, 0])
    clean_axes(ax_a, grid_axis="x")
    panel_label(ax_a, "a", "External WGS pairwise replication of PCAWG hits", x=-0.20, y=1.08)

    rows_rep = [r for r in a1["wgs_scan"] if r.get("pcawg_rep") and r["pcawg_rep"].get("pcawg_confirmed", 0) > 0]
    rows_rep.sort(key=lambda x: -x["pcawg_rep"]["pcawg_confirmed"])
    y_a = np.arange(len(rows_rep))
    conf_n = [r["pcawg_rep"]["pcawg_confirmed"] for r in rows_rep]
    fwer_n = [r["pcawg_rep"]["nonpcawg_rep_fwer"] for r in rows_rep]
    # Compute exact median 16-cell LOR correlation over FWER-replicated pairs directly from TSVs
    med_r = []
    for r in rows_rep:
        coh = r["cohort"]
        pv = {(int(x["off1"]), int(x["off2"])): x for x in read_tsv(RES_DIR / "p5_pcawg/validation" / f"{coh}.order2.tsv") if x["excluded"] != "1"}
        pd_r = {(int(x["off1"]), int(x["off2"])): x for x in read_tsv(RES_DIR / "p5_pcawg/discovery" / f"{coh}.order2.tsv") if x["excluded"] != "1"}
        pn = {(int(x["off1"]), int(x["off2"])): x for x in read_tsv(RES_DIR / "a1_nonpcawg/wgs_scan" / f"{coh}.order2.tsv") if x["excluded"] != "1"}
        rs_c = []
        for k, row_d in pd_r.items():
            if float(row_d["p_adj"]) <= 0.05 and k in pv and float(pv[k]["p_adj"]) <= 0.05 and k in pn and float(pn[k]["p_adj"]) <= 0.05:
                v1 = np.array([float(z) for z in pv[k]["lor_16"].split(",")])
                v2 = np.array([float(z) for z in pn[k]["lor_16"].split(",")])
                if np.std(v1) > 1e-12 and np.std(v2) > 1e-12:
                    rs_c.append(float(np.corrcoef(v1, v2)[0, 1]))
        med_r.append(float(np.median(rs_c)) if rs_c else None)

    ax_a.barh(y_a, conf_n, height=0.62, color=LIGHT_GREY, edgecolor=GREY, lw=0.4, label="PCAWG confirmed")
    ax_a.barh(y_a, fwer_n, height=0.62, color=TEAL, alpha=0.88, edgecolor=INK, lw=0.4, label="Replicated (ext. WGS FWER ≤ 0.05)")
    for yi, (c, f, r_v) in enumerate(zip(conf_n, fwer_n, med_r)):
        r_str = f", r={r_v:.2f}" if r_v is not None else ""
        ax_a.text(c + 1.5, yi, f"{f}/{c}{r_str}", va="center", ha="left", fontsize=4.8, color=INK)
    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels([f"{r['cohort']} (n={r['n_fg']//1000}k)" for r in rows_rep], fontsize=5.1)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, max(conf_n) * 1.45)
    ax_a.set_xlabel("Confirmed pairwise interactions", fontsize=5.6)
    ax_a.legend(loc="lower right", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.7)

    # Panel b: Same-orientation stratified contrast (dd) replication r across all 9 active contrasts
    ax_b = fig.add_subplot(gs[0, 1])
    clean_axes(ax_b, grid_axis="x")
    panel_label(ax_b, "b", "Stratified contrast replication (same orientation)", x=-0.22, y=1.08)

    dd_o = dd_ctrl["dd_orientation_pcawg_vs_nonpcawg"]
    dd_items = [(k, v) for k, v in dd_o.items() if v["same_orientation_med_r"] is not None]
    dd_items.sort(key=lambda kv: -kv[1]["same_orientation_med_r"])
    yb = np.arange(len(dd_items))
    rs_val = [v["same_orientation_med_r"] for _, v in dd_items]
    ax_b.barh(yb, rs_val, height=0.58, color=DARK_PURPLE, alpha=0.82, edgecolor=INK, lw=0.4)
    for yi, (_, v) in enumerate(dd_items):
        ax_b.text(v["same_orientation_med_r"] + 0.02, yi,
                  f"r={v['same_orientation_med_r']:.2f} ({v['nonpcawg_rep_fwer']}/{v['pcawg_val_sig']})",
                  va="center", ha="left", fontsize=4.8, color=INK)
    ax_b.set_yticks(yb)
    ax_b.set_yticklabels([k.replace("_vs_", " vs ") for k, _ in dd_items], fontsize=4.9)
    ax_b.invert_yaxis()
    ax_b.set_xlim(0, 1.32)
    ax_b.set_xlabel("Median 16-cell Δlog-OR correlation (PCAWG vs ext. WGS)", fontsize=5.4)

    save_fig(fig, "ed3_external_cohorts", subdir=ED_DIR)


def build_ed4_germline_checks() -> None:
    """Extended Data Fig. 4: Roulette distinct rate counts & chr22 unmasked-sampler sensitivity check."""
    setup_rc()
    gexp = load_json(ASSETS_DIR / "germline_exports/germline_exports_summary.json")
    a3_22 = load_json(RES_DIR / "a3_germline/a3_summary.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 98.0 * MM_TO_IN))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.15, 1.1], wspace=0.38, left=0.09, right=0.985, top=0.88, bottom=0.16)

    # Panel a: Roulette v5.2 distinct mutation-rate bin counts across all 8 chr22 mutation classes
    ax_a = fig.add_subplot(gs[0, 0])
    clean_axes(ax_a, grid_axis="x")
    panel_label(ax_a, "a", "Roulette v5.2 distinct rate values on chr22 distal half", x=-0.14, y=1.08)

    meta22 = gexp["chr22_meta"]
    cls_ord = ["A>C", "C>G", "C>A", "A>G", "A>T", "C>T_CpG", "C>T_nonCpG", "C>T"]
    vals_u = [meta22[c]["roulette_unique_mr"] for c in cls_ord]
    y_a = np.arange(len(cls_ord))
    ax_a.barh(y_a, vals_u, height=0.58, color=TEAL, alpha=0.82, edgecolor=INK, lw=0.4)
    for yi, (c, v) in enumerate(zip(cls_ord, vals_u)):
        w_r = meta22[c]["models"]["Roulette_v5.2"]["total_weight"]
        ax_a.text(v + 2, yi, f"{v} rates  (W={w_r:,.0f})", va="center", ha="left", fontsize=4.8, color=INK)
    ax_a.set_yticks(y_a)
    ax_a.set_yticklabels(cls_ord, fontsize=5.3)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 148)
    ax_a.set_xlabel("Distinct Roulette mutation-rate values on test half", fontsize=5.6)

    # Panel b: chr22 masked (RepeatMasker excluded) vs unmasked-sampler Baymer_9mer sensitivity check
    ax_b = fig.add_subplot(gs[0, 1])
    clean_axes(ax_b, grid_axis="y")
    panel_label(ax_b, "b", "chr22 masked vs unmasked sampler (Baymer 9-mer)", x=-0.16, y=1.08)

    unm = gexp["chr22_unmasked_sampler_check"]
    chk_cls = ["A>C", "C>T_nonCpG", "C>T_CpG"]
    xb = np.arange(len(chk_cls))
    wb = 0.22
    m_o1 = [a3_22["classes"][c]["audits"]["Baymer_9mer"]["sig_o1"] for c in chk_cls]
    u_o1 = [unm[c]["sig_o1"] for c in chk_cls]
    m_o2 = [a3_22["classes"][c]["audits"]["Baymer_9mer"]["sig_o2"] for c in chk_cls]
    u_o2 = [unm[c]["sig_o2"] for c in chk_cls]

    ax_b.bar(xb - 1.5 * wb, m_o1, width=wb, color=SLATE, edgecolor=INK, lw=0.4, label="Masked o1 (/20)")
    ax_b.bar(xb - 0.5 * wb, u_o1, width=wb, color=DARK_PURPLE, edgecolor=INK, lw=0.4, label="Unmasked o1 (/20)")
    ax_b.bar(xb + 0.5 * wb, m_o2, width=wb, color=LIGHT_GREY, edgecolor=INK, lw=0.4, hatch="///", label="Masked o2 (/190)")
    ax_b.bar(xb + 1.5 * wb, u_o2, width=wb, color=ORANGE, alpha=0.8, edgecolor=INK, lw=0.4, hatch="///", label="Unmasked o2 (/190)")
    for xi, (mo1, uo1, mo2, uo2) in enumerate(zip(m_o1, u_o1, m_o2, u_o2)):
        ax_b.text(xi - 1.5 * wb, mo1 + 0.3, str(mo1), ha="center", va="bottom", fontsize=4.8)
        ax_b.text(xi - 0.5 * wb, uo1 + 0.3, str(uo1), ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=DARK_PURPLE)
        ax_b.text(xi + 0.5 * wb, mo2 + 0.3, str(mo2), ha="center", va="bottom", fontsize=4.8)
        ax_b.text(xi + 1.5 * wb, uo2 + 0.3, str(uo2), ha="center", va="bottom", fontsize=4.8, fontweight="bold", color=ORANGE)
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(chk_cls, fontsize=5.5)
    ax_b.set_ylabel("Significant residual hits (FWER ≤ 0.05)", fontsize=5.6)
    ax_b.set_ylim(0, 14.5)
    ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.6, ncol=2)
    ax_b.text(0.03, 0.62, "chr22 A>C stays 1/20, 0/190\neven without RepeatMasker\n(chr18 A>C is GC-domain specific)",
              transform=ax_b.transAxes, ha="left", va="top", fontsize=4.7, color=DARK_GREY,
              bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=LIGHT_GREY, lw=0.45))

    save_fig(fig, "ed4_germline_checks", subdir=ED_DIR)


def build_ed5_splicing_diagnostics() -> None:
    """Extended Data Fig. 5: Splicing residual concentration & Wong 2018 global-epistasis order spectrum."""
    setup_rc()
    ssum = load_json(ASSETS_DIR / "splicing_exports/splicing_exports_summary.json")
    p7 = load_json(RES_DIR / "p7_splicing_audit/p7_splicing_audit_summary.json")

    fig = plt.figure(figsize=(FULL_WIDTH_IN, 98.0 * MM_TO_IN))
    gs = gridspec.GridSpec(1, 2, width_ratios=[1.1, 1.15], wspace=0.36, left=0.11, right=0.985, top=0.88, bottom=0.16)

    # Panel a: Top-10-site squared residual concentration (chr9 random vs 5-chrom hard decoys)
    ax_a = fig.add_subplot(gs[0, 0])
    clean_axes(ax_a, grid_axis="x")
    panel_label(ax_a, "a", "Top-10-site share of squared residuals Σu²", x=-0.16, y=1.08)

    rows_c = [
        ("chr9 5'SS SpliceAI", 100 * ssum["chr9_5ss"]["SpliceAI_10k"]["top10_sites_u2_frac"], INDIGO),
        ("chr9 3'SS SpliceAI", 100 * ssum["chr9_3ss"]["SpliceAI_10k"]["top10_sites_u2_frac"], INDIGO),
        ("Hard 3'SS SpliceAI", 100 * ssum["hard5chrom_3ss"]["SpliceAI_10k"]["top10_sites_u2_frac"], SLATE),
        ("Hard 5'SS SpliceAI", 100 * ssum["hard5chrom_5ss"]["SpliceAI_10k"]["top10_sites_u2_frac"], SLATE),
        ("chr9 5'SS MaxEnt", 100 * ssum["chr9_5ss"]["MaxEntScan"]["top10_sites_u2_frac"], WINE),
        ("Hard 5'SS MaxEnt", 100 * ssum["hard5chrom_5ss"]["MaxEntScan"]["top10_sites_u2_frac"], WINE),
    ]
    ya = np.arange(len(rows_c))
    ax_a.barh(ya, [r[1] for r in rows_c], height=0.56, color=[r[2] for r in rows_c], alpha=0.85, edgecolor=INK, lw=0.4)
    for yi, (_, v, _) in enumerate(rows_c):
        ax_a.text(v + 0.15, yi, f"{v:.2f}%", va="center", ha="left", fontsize=5.0, color=INK)
    ax_a.set_yticks(ya)
    ax_a.set_yticklabels([r[0] for r in rows_c], fontsize=5.1)
    ax_a.invert_yaxis()
    ax_a.set_xlim(0, 10.5)
    ax_a.set_xlabel("Share of total Σ(y − p̂)² in top 10 sites (%)", fontsize=5.6)

    # Panel b: Wong 2018 BRCA2 per-order R^2 spectrum (raw linear vs monotonic global-epistasis link)
    ax_b = fig.add_subplot(gs[0, 1])
    clean_axes(ax_b, grid_axis="y")
    panel_label(ax_b, "b", "Wong 2018 order-1/2/3 R² (linear vs monotonic link)", x=-0.16, y=1.08)

    vs = p7["variance_spectrum"]
    lin_vals = [vs["linear_o1"], vs["linear_o2"], vs["linear_o3"]]
    ge_vals = [vs["ge_o1"], vs["ge_o2"], vs["ge_o3"]]
    xb = np.arange(3)
    wb = 0.34
    ax_b.bar(xb - wb / 2, lin_vals, width=wb, color=ORANGE, alpha=0.82, edgecolor=INK, lw=0.45, label="Linear scale")
    ax_b.bar(xb + wb / 2, ge_vals, width=wb, color=TEAL, alpha=0.88, edgecolor=INK, lw=0.45, label="Monotonic link (GE)")
    ax_b.axhline(vs["maxentscan_ge"], color=WINE, lw=0.9, ls="--", label=f"MaxEntScan + link ({vs['maxentscan_ge']:.3f})")
    for xi, (lv, gv) in enumerate(zip(lin_vals, ge_vals)):
        ax_b.text(xi - wb / 2, lv + 0.022, f"{lv:.3f}", ha="center", va="bottom", fontsize=4.9, color=ORANGE, fontweight="bold",
                  path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
        ax_b.text(xi + wb / 2, gv + 0.022, f"{gv:.3f}", ha="center", va="bottom", fontsize=4.9, color=TEAL, fontweight="bold",
                  path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
    ax_b.set_xticks(xb)
    ax_b.set_xticklabels(["Order-1\n(additive)", "+ Order-2\n(pairwise)", "+ Order-3\n(triples)"], fontsize=5.4)
    ax_b.set_ylim(0, 0.96)
    ax_b.set_ylabel("Held-out test R² (n = 6,078)", fontsize=5.7)
    ax_b.legend(loc="upper left", frameon=True, facecolor="white", edgecolor=LIGHT_GREY, fontsize=4.7)

    save_fig(fig, "ed5_splicing_diagnostics", subdir=ED_DIR)


def main() -> None:
    build_ed1_simpson_and_gpd()
    build_ed2_null_calibration()
    build_ed3_external_cohorts()
    build_ed4_germline_checks()
    build_ed5_splicing_diagnostics()


if __name__ == "__main__":
    main()
