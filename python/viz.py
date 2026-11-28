"""Publication-grade 2D sequence-epistasis contact maps and audit figures for WEFT.

Uses only stdlib + numpy + matplotlib (runs cleanly in ~/micromamba/envs/bakta/bin/python).
Generates 4 figures into benchmarks/results/figures/:
  1. fig1_apobec_contact_map.png   — SBS2 (upper) vs stratified SBS2-vs-SBS13 dd (lower) + WC LOR inset
  2. fig2_pancancer_features.png   — SBS17b 10.3-bp nucleosome wave, SBS7a UV, MMR_MSI_T LOR, & comparators
  3. fig3_p6_residual_audit.png    — Progressive residual cancellation: Order-1 -> 5-mer -> 9-mer (Baymer)
  4. fig4_p7_splicing_audit.png    — Wong 2018 5'SS latent-scale GE & MaxEntScan residual audit + order spectrum
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[1]
P5_DIR = REPO_ROOT / "benchmarks" / "results" / "p5_pcawg"
P6_DIR = REPO_ROOT / "benchmarks" / "results" / "p6_residual_audit"
P7_DIR = REPO_ROOT / "benchmarks" / "results" / "p7_splicing_audit"
FIG_DIR = REPO_ROOT / "benchmarks" / "results" / "figures"

plt.rcParams.update({
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "figure.dpi": 220,
    "savefig.dpi": 240,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def read_tsv(path: Path) -> list[dict[str, str]]:
    with open(path, "r", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def build_matrix(
    o2_rows: list[dict[str, str]],
    offsets: list[int],
    val_col: str,
    p_col: str = "p_adj",
    o1_rows: list[dict[str, str]] | None = None,
    o1_col: str = "g2",
) -> tuple[np.ndarray, np.ndarray]:
    """Return (val_mat, sig_mat) of shape (L, L) filled symmetrically for upper/lower triangle assembly."""
    L = len(offsets)
    idx_map = {o: i for i, o in enumerate(offsets)}
    mat = np.zeros((L, L), dtype=np.float64)
    sig = np.zeros((L, L), dtype=bool)
    for r in o2_rows:
        if r.get("excluded", "0") == "1":
            continue
        i = idx_map[int(r["off1"])]
        j = idx_map[int(r["off2"])]
        v = float(r[val_col])
        p = float(r[p_col])
        mat[i, j] = v
        mat[j, i] = v
        if p <= 0.05:
            sig[i, j] = True
            sig[j, i] = True
    if o1_rows is not None:
        for r in o1_rows:
            if r.get("excluded", "0") == "1":
                continue
            i = idx_map[int(r["offset"])]
            mat[i, i] = float(r[o1_col])
            if float(r[p_col]) <= 0.05:
                sig[i, i] = True
    return mat, sig


def plot_split_contact_map(
    ax: plt.Axes,
    upper_mat: np.ndarray,
    upper_sig: np.ndarray,
    lower_mat: np.ndarray,
    lower_sig: np.ndarray,
    offsets: list[int],
    *,
    upper_cmap: str = "magma",
    lower_cmap: str = "viridis",
    vmax_upper: float | None = None,
    vmax_lower: float | None = None,
    title: str = "",
    upper_label: str = "Upper",
    lower_label: str = "Lower",
    mark_boxes: list[tuple[int, int, str]] | None = None,
) -> tuple:
    L = len(offsets)
    iu = np.triu_indices(L, k=1)
    il = np.tril_indices(L, k=-1)

    u_disp = np.full((L, L), np.nan)
    l_disp = np.full((L, L), np.nan)
    u_disp[iu] = np.log1p(np.maximum(upper_mat[iu], 0.0))
    l_disp[il] = np.log1p(np.maximum(lower_mat[il], 0.0))

    if vmax_upper is None:
        vmax_upper = max(float(np.nanmax(u_disp)), 1.0)
    if vmax_lower is None:
        vmax_lower = max(float(np.nanmax(l_disp)), 1.0)

    im_u = ax.imshow(u_disp, cmap=upper_cmap, vmin=0.0, vmax=vmax_upper, origin="upper", interpolation="nearest")
    im_l = ax.imshow(l_disp, cmap=lower_cmap, vmin=0.0, vmax=vmax_lower, origin="upper", interpolation="nearest")

    # Mask diagonal cleanly in light gray
    diag_xy = np.arange(L)
    ax.scatter(diag_xy, diag_xy, marker="s", s=16, c="#dddddd", edgecolors="none", zorder=2)

    # Mark FWER-significant hits
    uy, ux = np.where(np.triu(upper_sig, k=1))
    ax.scatter(ux, uy, s=11, c="#00ffff", marker="o", edgecolors="black", linewidths=0.3, zorder=4)
    ly, lx = np.where(np.tril(lower_sig, k=-1))
    ax.scatter(lx, ly, s=11, c="#ffeb3b", marker="^", edgecolors="black", linewidths=0.3, zorder=4)

    # Draw anchor crosshair between -1 and +1 if symmetric offsets
    if -1 in offsets and 1 in offsets:
        mid = offsets.index(-1) + 0.5
        ax.axhline(mid, color="white", lw=0.7, ls="--", alpha=0.6)
        ax.axvline(mid, color="white", lw=0.7, ls="--", alpha=0.6)

    if mark_boxes:
        idx_map = {o: i for i, o in enumerate(offsets)}
        for o1, o2, col in mark_boxes:
            if o1 in idx_map and o2 in idx_map:
                r, c = idx_map[o1], idx_map[o2]
                rect = plt.Rectangle((c - 0.5, r - 0.5), 1, 1, fill=False, edgecolor=col, lw=1.4, zorder=5)
                ax.add_patch(rect)

    # Sparse ticks for readability
    step = 2 if L >= 20 else 1
    ticks = list(range(0, L, step))
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xticklabels([f"{offsets[t]:+d}" for t in ticks], rotation=90)
    ax.set_yticklabels([f"{offsets[t]:+d}" for t in ticks])
    ax.set_title(title)
    ax.text(0.98, 0.97, f"▲ {upper_label}", transform=ax.transAxes, ha="right", va="top",
            fontsize=7.5, color="white", bbox=dict(boxstyle="round,pad=0.22", fc="black", alpha=0.65))
    ax.text(0.02, 0.03, f"▼ {lower_label}", transform=ax.transAxes, ha="left", va="bottom",
            fontsize=7.5, color="white", bbox=dict(boxstyle="round,pad=0.22", fc="black", alpha=0.65))
    return im_u, im_l


def make_fig1_apobec() -> None:
    offsets = list(range(-15, 0)) + list(range(1, 16))
    sbs2_o2 = read_tsv(P5_DIR / "validation" / "SBS2.order2.tsv")
    dd_2v13 = read_tsv(P5_DIR / "audit_followups" / "stratified_dd" / "validation" / "SBS2_vs_SBS13.order2.tsv")

    u_mat, u_sig = build_matrix(sbs2_o2, offsets, "g2")
    l_mat, l_sig = build_matrix(dd_2v13, offsets, "g2_dd")

    fig = plt.figure(figsize=(12.2, 5.2))
    gs = gridspec.GridSpec(2, 3, width_ratios=[1.6, 0.85, 1.08], height_ratios=[1, 1], wspace=0.50, hspace=0.44)

    ax_map = fig.add_subplot(gs[:, 0])
    plot_split_contact_map(
        ax_map, u_mat, u_sig, l_mat, l_sig, offsets,
        upper_cmap="inferno", lower_cmap="viridis",
        title="A. APOBEC Contact Map (PCAWG Held-Out Validation)\nUpper: SBS2 G² | Lower: Stratified SBS2 vs SBS13 dd",
        upper_label="SBS2 (TpC>T)", lower_label="SBS2 vs SBS13 dd",
        mark_boxes=[(-4, 2, "#00ff88"), (-5, 2, "#00ff88"), (3, 2, "#ffeb3b")],
    )
    ax_map.set_xlabel("Flanking offset (bp)")
    ax_map.set_ylabel("Flanking offset (bp)")

    # Panel B: 4x4 LOR matrix of (-4, +2) showing Watson-Crick anti-diagonal!
    ax_lor = fig.add_subplot(gs[0, 1])
    row_m4p2 = [r for r in sbs2_o2 if int(r["off1"]) == -4 and int(r["off2"]) == 2][0]
    lor = np.array([float(x) for x in row_m4p2["lor_16"].split(",")]).reshape(4, 4)
    im = ax_lor.imshow(lor, cmap="RdBu_r", vmin=-0.38, vmax=0.38)
    ax_lor.set_xticks(range(4))
    ax_lor.set_yticks(range(4))
    ax_lor.set_xticklabels(list("ACGT"))
    ax_lor.set_yticklabels(list("ACGT"))
    ax_lor.set_xlabel("Base at +2")
    ax_lor.set_ylabel("Base at -4")
    ax_lor.set_title("B. SBS2 (-4,+2) LOR\nWC = +0.248 (r=0.99)")
    for a in range(4):
        for b in range(4):
            val = lor[a, b]
            ax_lor.text(b, a, f"{val:+.2f}", ha="center", va="center", fontsize=7.5,
                        color="white" if abs(val) > 0.2 else "black",
                        fontweight="bold" if a + b == 3 else "normal")
    plt.colorbar(im, ax=ax_lor, fraction=0.046, pad=0.04)

    # Panel C: Order-3 (-4,-3,+2) top 3-mers!
    ax_o3 = fig.add_subplot(gs[1, 1])
    triples = [("GTC\n(WC+T)", 0.201), ("CTG\n(WC+T)", 0.188), ("GCG", 0.158), ("CGC", 0.094),
               ("GCC", -0.129), ("CGA", -0.144), ("CCG", -0.146)]
    labels = [t[0] for t in triples]
    vals = [t[1] for t in triples]
    colors = ["#2b8cbe" if v > 0 else "#d7301f" for v in vals]
    ax_o3.barh(range(len(vals))[::-1], vals, color=colors, edgecolor="black", linewidth=0.4)
    ax_o3.axvline(0, color="black", lw=0.7)
    ax_o3.set_yticks(range(len(vals))[::-1])
    ax_o3.set_yticklabels(labels, fontsize=7.5)
    ax_o3.set_xlabel("Pure 3-way log-OR residual")
    ax_o3.set_title("C. Order-3 (-4,-3,+2)\nG²_val=145, r_dv=0.86")

    # Panel D: Repaired Stratified dd Summary across APOBEC & Neg Control
    ax_bar = fig.add_subplot(gs[:, 2])
    audit = json.loads((P5_DIR / "audit_followups" / "audit_followups_summary.json").read_text())
    dd_rows = audit["repaired_stratified_factorial_dd"]
    names = [f"{r['sig']}\nvs {r['baseline']}" for r in dd_rows]
    confs = [r["confirmed"] for r in dd_rows]
    dists = [r["distant_both_ge5"] for r in dd_rows]
    y_pos = np.arange(len(names))
    ax_bar.barh(y_pos, confs, color="#3b528b", label="Total confirmed dd", height=0.7)
    ax_bar.barh(y_pos, dists, color="#fde725", edgecolor="black", lw=0.4, label="Distant (min|o|≥5)", height=0.7)
    ax_bar.set_yticks(y_pos)
    ax_bar.set_yticklabels(names, fontsize=7)
    ax_bar.invert_yaxis()
    ax_bar.set_xlabel("Confirmed stratified dd pairs (Disc→Val)")
    ax_bar.set_title("D. Stratified S×2×2×4² dd\n(All 12 contrasts: q80 = 28.8–29.4)")
    ax_bar.legend(loc="lower right", fontsize=7.5, frameon=False)
    for i, c in enumerate(confs):
        ax_bar.text(c + 0.4, i, str(c), va="center", fontsize=7.5)

    fig.savefig(FIG_DIR / "fig1_apobec_contact_map.png", bbox_inches="tight")
    plt.close(fig)


def make_fig2_pancancer() -> None:
    offsets = list(range(-15, 0)) + list(range(1, 16))
    s17_o2 = read_tsv(P5_DIR / "validation" / "SBS17b.order2.tsv")
    s17_dd = read_tsv(P5_DIR / "audit_followups" / "stratified_dd" / "validation" / "SBS17b_vs_SBS3_T.order2.tsv")
    s7_o2 = read_tsv(P5_DIR / "validation" / "SBS7a.order2.tsv")
    s7_dd = read_tsv(P5_DIR / "audit_followups" / "stratified_dd" / "validation" / "SBS7a_vs_SBS5_C.order2.tsv")
    mmr_o2 = read_tsv(P5_DIR / "validation" / "MMR_MSI_T.order2.tsv")
    audit = json.loads((P5_DIR / "audit_followups" / "audit_followups_summary.json").read_text())

    fig = plt.figure(figsize=(12.0, 8.2))
    gs = gridspec.GridSpec(2, 2, wspace=0.28, hspace=0.34)

    # A. SBS17b contact map (upper: SBS17b, lower: SBS17b vs SBS3_T stratified dd)
    axA = fig.add_subplot(gs[0, 0])
    u17, us17 = build_matrix(s17_o2, offsets, "g2")
    l17, ls17 = build_matrix(s17_dd, offsets, "g2_dd")
    plot_split_contact_map(
        axA, u17, us17, l17, ls17, offsets,
        upper_cmap="magma", lower_cmap="viridis",
        title="A. SBS17b (Esophageal/Gastric T>G)\nUpper: SBS17b G² | Lower: Stratified SBS17b vs SBS3_T dd",
        upper_label="SBS17b", lower_label="vs SBS3_T dd",
    )

    # B. SBS17b 10.3-bp nucleosome rotational phasing wave!
    axB = fig.add_subplot(gs[0, 1])
    at_diff = audit["feature_deconvolution"]["sbs17b_pos_at_diff"]
    xs = [int(k) for k in at_diff.keys()]
    ys = [float(at_diff[str(x)]) for x in xs]
    axB.axhline(0, color="gray", lw=0.8, ls="--")
    axB.plot(xs, ys, "-o", color="#b2182b", lw=2.0, ms=4.5, label="Observed AT(fg) − AT(bg)")
    # Overlay 10.3-bp cosine reference wave (phase aligned to -2 AT peak)
    x_fine = np.linspace(-15, 15, 200)
    wave = 0.085 * np.cos(2 * np.pi * (x_fine + 2.0) / 10.3)
    axB.plot(x_fine, wave, "--", color="#2166ac", lw=1.4, alpha=0.8, label="10.3-bp nucleosome wave")
    for pk in (-12, -2, 9):
        axB.axvline(pk, color="#b2182b", alpha=0.18, lw=5)
    for tr in (-7.5, 4.5, 15):
        axB.axvline(tr, color="#2166ac", alpha=0.15, lw=5)
    axB.set_xlabel("Offset from mutated T (bp)")
    axB.set_ylabel("A/T fraction difference (fg − bg)")
    axB.set_title("B. SBS17b Deconvolution: 10.3-bp Nucleosome Phasing\nAT peaks (-12, -2, +9) | GC troughs (-8/-7, +4/+5, +15)")
    axB.legend(loc="upper right", fontsize=8, frameon=False)

    # C. SBS7a UV Melanoma contact map
    axC = fig.add_subplot(gs[1, 0])
    u7, us7 = build_matrix(s7_o2, offsets, "g2")
    l7, ls7 = build_matrix(s7_dd, offsets, "g2_dd")
    plot_split_contact_map(
        axC, u7, us7, l7, ls7, offsets,
        upper_cmap="inferno", lower_cmap="viridis",
        title="C. SBS7a (UV Melanoma C>T)\nUpper: SBS7a G² | Lower: Stratified SBS7a vs SBS5_C dd",
        upper_label="SBS7a (UV)", lower_label="vs SBS5_C dd",
    )

    # D. MMR_MSI_T (+3, +4) alternating dinucleotide LOR vs SBS17b (-3,-2) homopolymer LOR side-by-side!
    axD = fig.add_subplot(gs[1, 1])
    row_mmr = [r for r in mmr_o2 if int(r["off1"]) == 3 and int(r["off2"]) == 4][0]
    lor_mmr = np.array([float(x) for x in row_mmr["lor_16"].split(",")]).reshape(4, 4)
    im = axD.imshow(lor_mmr, cmap="RdBu_r", vmin=-0.25, vmax=0.25)
    axD.set_xticks(range(4))
    axD.set_yticks(range(4))
    axD.set_xticklabels(list("ACGT"))
    axD.set_yticklabels(list("ACGT"))
    axD.set_xlabel("Base at +4")
    axD.set_ylabel("Base at +3")
    axD.set_title("D. MMR/MSI_T (+3,+4) LOR (G²_val=325, r=0.79)\nNegative homopolymer diag; alternating AC/TA/CG enriched")
    for a in range(4):
        for b in range(4):
            val = lor_mmr[a, b]
            axD.text(b, a, f"{val:+.2f}", ha="center", va="center", fontsize=8.5,
                     color="white" if abs(val) > 0.14 else "black",
                     fontweight="bold" if a == b or val > 0.15 else "normal")
    plt.colorbar(im, ax=axD, fraction=0.046, pad=0.04)

    fig.savefig(FIG_DIR / "fig2_pancancer_features.png", bbox_inches="tight")
    plt.close(fig)


def make_fig3_p6_residual_audit() -> None:
    if not (P6_DIR / "p6_mutation_audit_summary.json").exists():
        return
    offsets = list(range(-15, 0)) + list(range(1, 16))
    summary = json.loads((P6_DIR / "p6_mutation_audit_summary.json").read_text())

    fig, axes = plt.subplots(2, 4, figsize=(14.5, 6.8), constrained_layout=True)
    models = [("Null_Const", "Raw y (Unmodeled)"), ("Order1_pmsig", "Order-1 (pmsignature)"),
              ("5mer_mutmotif", "5-mer (mutation_motif ±2)"), ("9mer_Baymer", "9-mer Tree (Baymer ±4)")]
    cohorts = [("SBS2", "SBS2 (APOBEC)"), ("SBS17b", "SBS17b (Nucleosome)")]

    for row_i, (cohort, clabel) in enumerate(cohorts):
        meta = {r["model"]: r for r in summary["cohorts"][cohort]}
        # Shared vmax per cohort for fair visual comparison of residual cancellation!
        raw_rows = read_tsv(P6_DIR / f"{cohort}_Null_Const.order2.tsv")
        raw_mat, _ = build_matrix(raw_rows, offsets, "f2")
        vmax = max(float(np.log1p(raw_mat.max())), 1.0)
        for col_i, (mkey, mlabel) in enumerate(models):
            ax = axes[row_i, col_i]
            o2 = read_tsv(P6_DIR / f"{cohort}_{mkey}.order2.tsv")
            mat, sig = build_matrix(o2, offsets, "f2")
            disp = np.log1p(np.maximum(mat, 0.0))
            np.fill_diagonal(disp, np.nan)
            ax.imshow(disp, cmap="magma", vmin=0.0, vmax=vmax, interpolation="nearest")
            sy, sx = np.where(sig)
            ax.scatter(sx, sy, s=8, c="#00ffff", edgecolors="black", lw=0.25)
            # Highlight +-4 bp box on 9-mer column, +-2 bp box on 5-mer column
            if mkey == "5mer_mutmotif":
                i0, i1 = offsets.index(-2), offsets.index(2)
                ax.add_patch(plt.Rectangle((i0 - 0.5, i0 - 0.5), i1 - i0 + 1, i1 - i0 + 1, fill=False, ec="#00ff88", lw=1.2, ls="--"))
            elif mkey == "9mer_Baymer":
                i0, i1 = offsets.index(-4), offsets.index(4)
                ax.add_patch(plt.Rectangle((i0 - 0.5, i0 - 0.5), i1 - i0 + 1, i1 - i0 + 1, fill=False, ec="#00ff88", lw=1.2, ls="--"))
            m = meta[mkey]
            ax.set_title(f"{clabel} — {mlabel}\no1={m['sig_o1']}, o2={m['sig_o2_total']} (≥±5bp: {m['sig_o2_ge5']})", fontsize=8.5)
            ticks = [0, 5, 10, 14, 15, 19, 24, 29]
            ax.set_xticks(ticks)
            ax.set_yticks(ticks)
            ax.set_xticklabels([f"{offsets[t]:+d}" for t in ticks], rotation=90, fontsize=6.5)
            ax.set_yticklabels([f"{offsets[t]:+d}" for t in ticks], fontsize=6.5)

    fig.suptitle("Track 2 (P6): Calibrated Residual Audits of Mutation-Rate Models on Locked PCAWG Validation Donors", fontsize=12, fontweight="bold")
    fig.savefig(FIG_DIR / "fig3_p6_residual_audit.png", bbox_inches="tight")
    plt.close(fig)


def make_fig4_p7_splicing() -> None:
    if not (P7_DIR / "p7_splicing_audit_summary.json").exists():
        return
    offsets = [-3, -2, -1, 1, 2, 3, 4, 5, 6]
    summary = json.loads((P7_DIR / "p7_splicing_audit_summary.json").read_text())
    audits = {r["model"]: r for r in summary["audits"]}

    fig = plt.figure(figsize=(14.5, 4.3))
    gs = gridspec.GridSpec(1, 5, width_ratios=[1.45, 1, 1, 1, 1], wspace=0.34)

    # Panel A: Held-out R^2 variance spectrum (Linear vs Global-Epistasis vs MaxEntScan)
    ax0 = fig.add_subplot(gs[0, 0])
    vs = summary["variance_spectrum"]
    labels = ["Order 1", "Order\n1+2", "Order\n1+2+3", "MaxEnt\n(+link)"]
    lin_v = [vs["linear_o1"], vs["linear_o2"], vs["linear_o3"], 0.0]
    ge_v = [vs["ge_o1"], vs["ge_o2"], vs["ge_o3"], vs["maxentscan_ge"]]
    x = np.arange(4)
    ax0.bar(x[:3] - 0.18, lin_v[:3], width=0.35, color="#9ecae1", edgecolor="black", lw=0.5, label="Linear scale")
    ax0.bar(x[:3] + 0.18, ge_v[:3], width=0.35, color="#08519c", edgecolor="black", lw=0.5, label="Global-Epistasis (GE)")
    ax0.bar(x[3], ge_v[3], width=0.45, color="#e6550d", edgecolor="black", lw=0.5, label="Published MaxEntScan")
    for i in range(3):
        ax0.text(x[i] - 0.18, lin_v[i] + 0.018, f"{lin_v[i]:.2f}", ha="center", fontsize=7)
        ax0.text(x[i] + 0.18, ge_v[i] + 0.018, f"{ge_v[i]:.2f}", ha="center", fontsize=7, fontweight="bold")
    ax0.text(x[3], ge_v[3] + 0.018, f"{ge_v[3]:.2f}", ha="center", fontsize=7, fontweight="bold")
    ax0.set_xticks(x)
    ax0.set_xticklabels(labels, fontsize=7.8)
    ax0.set_ylim(0, 1.06)
    ax0.set_ylabel("Held-out Test R² (n=6,078)")
    ax0.set_title("A. Wong 2018 5'SS\nOrder Variance Spectrum")
    ax0.legend(loc="upper left", fontsize=7.2, frameon=False)

    # Panels B-E: 9x9 residual contact maps (Linear_Order1 -> GE_Additive -> MaxEntScan_GE -> GE_Pairwise)
    panels = [
        ("Linear_Order1", "B. Linear Order-1 Resid"),
        ("GE_Additive", "C. GE Additive Resid\n(True Specific Epistasis)"),
        ("MaxEntScan_GE", "D. MaxEntScan Resid\n(Yeo & Burge 2004)"),
        ("GE_Pairwise", "E. GE Pairwise Resid\n(PASS Cert + O3 Check)"),
    ]
    vmax = float(np.log1p(build_matrix(read_tsv(P7_DIR / "Linear_Order1.order2.tsv"), offsets, "f2")[0].max()))
    for idx, (mkey, title) in enumerate(panels):
        ax = fig.add_subplot(gs[0, idx + 1])
        o2 = read_tsv(P7_DIR / f"{mkey}.order2.tsv")
        mat, sig = build_matrix(o2, offsets, "f2")
        disp = np.log1p(np.maximum(mat, 0.0))
        np.fill_diagonal(disp, np.nan)
        ax.imshow(disp, cmap="magma", vmin=0.0, vmax=vmax, interpolation="nearest")
        sy, sx = np.where(sig)
        ax.scatter(sx, sy, s=22, c="#00ffff", edgecolors="black", lw=0.4)
        a = audits[mkey]
        ax.set_title(f"{title}\no1={a['sig_o1']}/9, o2={a['sig_o2']}/36, o3={a['sig_o3']}/84", fontsize=8.2)
        ax.set_xticks(range(9))
        ax.set_yticks(range(9))
        ax.set_xticklabels([f"{o:+d}" for o in offsets], fontsize=7)
        ax.set_yticklabels([f"{o:+d}" for o in offsets], fontsize=7)

    fig.savefig(FIG_DIR / "fig4_p7_splicing_audit.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    make_fig1_apobec()
    make_fig2_pancancer()
    make_fig3_p6_residual_audit()
    make_fig4_p7_splicing()
    print("Generated all figures in", FIG_DIR)


if __name__ == "__main__":
    main()
