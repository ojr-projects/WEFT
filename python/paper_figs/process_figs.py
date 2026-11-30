"""Generate vector flowcharts and summary diagrams for the WEFT Process Explainer PDF."""
from __future__ import annotations

import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

from style import (
    FIG_DIR,
    DARK_PURPLE,
    PURPLE,
    ORANGE,
    TEAL,
    SLATE,
    WINE,
    INDIGO,
    INK,
    DARK_GREY,
    LIGHT_GREY,
    setup_rc,
    panel_label,
    save_fig,
)

PROC_DIR = FIG_DIR / "process"


def _box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    fc: str,
    ec: str,
    lw: float = 1.0,
    radius: float = 0.015,
    ls: str = "-",
    zorder: int = 3,
) -> FancyBboxPatch:
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=fc,
        edgecolor=ec,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def _arrow(
    ax: plt.Axes,
    p1: tuple[float, float],
    p2: tuple[float, float],
    color: str = DARK_GREY,
    lw: float = 1.2,
    rad: float = 0.0,
    ls: str = "-",
    mutation_scale: float = 10.0,
    zorder: int = 4,
) -> None:
    arr = FancyArrowPatch(
        p1,
        p2,
        connectionstyle=f"arc3,rad={rad}",
        arrowstyle="-|>",
        mutation_scale=mutation_scale,
        color=color,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(arr)


def build_fig1_relay() -> None:
    """Process Fig. 1: Human-mediated three-party adversarial architecture & ground-truth anchors."""
    setup_rc()
    fig, ax = plt.subplots(figsize=(8.6, 4.55))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    _box(ax, 0.005, 0.008, 0.990, 0.984, fc="#ffffff", ec=LIGHT_GREY, lw=0.65, radius=0.014, zorder=0)

    # ---- TOP CENTER: HUMAN DIRECTOR ----
    hx, hy, hw, hh = 0.16, 0.728, 0.68, 0.236
    _box(ax, hx, hy, hw, hh, fc="#e9f6f1", ec=TEAL, lw=1.35, radius=0.018, zorder=3)
    _box(ax, hx + 0.012, hy + hh - 0.060, hw - 0.024, 0.048, fc=TEAL, ec="none", radius=0.010, zorder=4)
    ax.text(
        hx + hw / 2, hy + hh - 0.036,
        "HUMAN DIRECTOR  (O.J.R.  —  Sole Relay, Scope Owner & Decision-Maker)",
        ha="center", va="center", fontsize=6.9, fontweight="bold", color="white", zorder=5,
    )
    human_bullets = [
        "• Conceived core idea from prior sequence work; set scope, datasets & stopping rules",
        "• Manually relayed every prompt, commit hash & audit file between the two models",
        "• Decided naming (WEFT), final mop-up audit & Open Technical Report format",
    ]
    for idx, line in enumerate(human_bullets):
        ax.text(
            hx + 0.022, hy + hh - 0.095 - idx * 0.046,
            line, ha="left", va="center", fontsize=6.3, color=INK, zorder=5,
        )

    # ---- MIDDLE LEFT: BUILDER AGENT ----
    bx, by, bw, bh = 0.018, 0.215, 0.415, 0.405
    _box(ax, bx, by, bw, bh, fc="#f5effa", ec=DARK_PURPLE, lw=1.25, radius=0.018, zorder=3)
    _box(ax, bx + 0.010, by + bh - 0.058, bw - 0.020, 0.046, fc=DARK_PURPLE, ec="none", radius=0.010, zorder=4)
    ax.text(
        bx + bw / 2, by + bh - 0.035,
        "BUILDER  (Gemini / \"Neon\"  ·  Write + Shell)",
        ha="center", va="center", fontsize=6.15, fontweight="bold", color="white", zorder=5,
    )
    builder_lines = [
        ("Theory:", "THEORY_AND_PLAN.md (Amari IPF projection)"),
        ("Rust CLI:", "weft v1.0.0 PEXT engine (7,174 LoC + 13 tests)"),
        ("Benchmarks:", "PCAWG, non-PCAWG, 1000G, GENCODE, SpliceAI"),
        ("Replies:", "Code fixes, reruns & 5 *_AUDIT_RESPONSE.md"),
        ("Manuscript:", "LaTeX Technical Report & 11 figure scripts"),
        ("Blind Rev:", "Spawned context-free subagent on final PDF"),
    ]
    for idx, (k, v) in enumerate(builder_lines):
        yy = by + bh - 0.092 - idx * 0.052
        ax.text(bx + 0.016, yy, k, ha="left", va="center", fontsize=5.65, fontweight="bold", color=DARK_PURPLE, zorder=5)
        ax.text(bx + 0.106, yy, v, ha="left", va="center", fontsize=5.55, color=INK, zorder=5)

    # ---- MIDDLE RIGHT: ADVERSARIAL AUDITOR ----
    ax_x, ax_y, ax_w, ax_h = 0.567, 0.215, 0.415, 0.405
    _box(ax, ax_x, ax_y, ax_w, ax_h, fc="#fdf4ea", ec=ORANGE, lw=1.25, radius=0.018, zorder=3)
    _box(ax, ax_x + 0.010, ax_y + ax_h - 0.058, ax_w - 0.020, 0.046, fc=ORANGE, ec="none", radius=0.010, zorder=4)
    ax.text(
        ax_x + ax_w / 2, ax_y + ax_h - 0.035,
        "AUDITOR  (Claude / \"Fable\"  ·  Read-Only)",
        ha="center", va="center", fontsize=6.15, fontweight="bold", color="white", zorder=5,
    )
    auditor_lines = [
        ("Core Audit:", "7 passes (Passes 1–6 + Pass 7 mop-up); 19 steers"),
        ("Audit Log:", "docs/interim_audit.md (663 lines + unread list)"),
        ("MS & Figs:", "7-subagent review (paper/suggestions/)"),
        ("Sense:", "Novelty & overclaim check (sense_audit.md)"),
        ("Layout:", "7-subagent zero-overlap pass (~700k tokens)"),
        ("Explainer:", "Caught eq:g2_dd vs. ipf.rs & GPD tail wording"),
    ]
    for idx, (k, v) in enumerate(auditor_lines):
        yy = ax_y + ax_h - 0.092 - idx * 0.052
        ax.text(ax_x + 0.016, yy, k, ha="left", va="center", fontsize=5.65, fontweight="bold", color=ORANGE, zorder=5)
        ax.text(ax_x + 0.098, yy, v, ha="left", va="center", fontsize=5.55, color=INK, zorder=5)

    # ---- CENTER ISOLATION BARRIER ----
    ax.plot([0.500, 0.500], [0.222, 0.616], color=WINE, lw=1.3, ls=(0, (3.5, 2.5)), zorder=4)
    _box(ax, 0.442, 0.355, 0.116, 0.118, fc="#fff5f7", ec=WINE, lw=0.95, radius=0.014, zorder=5)
    ax.text(
        0.500, 0.414,
        "NO DIRECT\nMODEL-TO-MODEL\nCHANNEL",
        ha="center", va="center", fontsize=4.95, fontweight="bold", color=WINE, zorder=6, linespacing=1.30,
    )

    # ---- RELAY ARROWS BETWEEN HUMAN AND AGENTS ----
    _arrow(ax, (0.145, 0.622), (0.158, 0.785), color=DARK_PURPLE, lw=1.35, rad=-0.16)
    ax.text(
        0.130, 0.706,
        "Commits, code,\nresults & replies",
        ha="right", va="center", fontsize=5.7, fontweight="bold", color=DARK_PURPLE, linespacing=1.22,
    )
    _arrow(ax, (0.315, 0.726), (0.315, 0.622), color=TEAL, lw=1.35, rad=0.0)
    ax.text(
        0.327, 0.674,
        "Directives &\nrelayed steers",
        ha="left", va="center", fontsize=5.7, color=TEAL, fontweight="bold", linespacing=1.22,
    )

    _arrow(ax, (0.685, 0.726), (0.685, 0.622), color=TEAL, lw=1.35, rad=0.0)
    ax.text(
        0.673, 0.674,
        "Named commit &\ncheck requests",
        ha="right", va="center", fontsize=5.7, color=TEAL, fontweight="bold", linespacing=1.22,
    )
    _arrow(ax, (0.855, 0.622), (0.842, 0.785), color=ORANGE, lw=1.35, rad=0.16)
    ax.text(
        0.870, 0.706,
        "Steers 1–19,\nsense & math flags",
        ha="left", va="center", fontsize=5.7, fontweight="bold", color=ORANGE, linespacing=1.22,
    )

    # ---- BOTTOM STRIP: OBJECTIVE VERIFICATION ANCHORS ----
    vx, vy, vw, vh = 0.018, 0.026, 0.964, 0.140
    _box(ax, vx, vy, vw, vh, fc="#eef3f8", ec=SLATE, lw=1.15, radius=0.015, zorder=3)
    ax.text(
        vx + 0.015, vy + vh - 0.026,
        "OBJECTIVE VERIFICATION ANCHORS  (Executable Code & Held-Out Data — Independent of Either Model's Prose)",
        ha="left", va="center", fontsize=6.2, fontweight="bold", color=INDIGO, zorder=5,
    )
    anchors = [
        ("13 Rust Tests", "cargo test --release\n(10 unit + 3 CLI)"),
        ("Numerical Parity", "Rust vs. Python ref.\nmax diff < 5e-9"),
        ("402 Null Screens", "Nominal 5% FWER\n(1–5%; λ₂ ≈ 1.00)"),
        ("Untouched Split", "Frozen chr20/chr18\nBaymer confirmation"),
        ("Reproducible Trace", "29 git commits +\nnumber verifier script"),
    ]
    pad_x = 0.014
    gap = 0.012
    col_w = (vw - 2 * pad_x - (len(anchors) - 1) * gap) / len(anchors)
    for i, (title, sub) in enumerate(anchors):
        cx = vx + pad_x + i * (col_w + gap)
        _box(ax, cx, vy + 0.013, col_w, 0.084, fc="white", ec=SLATE, lw=0.70, radius=0.010, zorder=4)
        ax.text(cx + col_w / 2, vy + 0.077, title, ha="center", va="center", fontsize=6.0, fontweight="bold", color=INK, zorder=5)
        ax.text(cx + col_w / 2, vy + 0.039, sub, ha="center", va="center", fontsize=5.4, color=DARK_GREY, zorder=5, linespacing=1.20)

    _arrow(ax, (0.225, 0.214), (0.225, 0.168), color=SLATE, lw=1.1, mutation_scale=8.5)
    _arrow(ax, (0.775, 0.214), (0.775, 0.168), color=SLATE, lw=1.1, mutation_scale=8.5, ls="--")
    ax.text(0.236, 0.191, "executes & logs", ha="left", va="center", fontsize=5.6, color=DARK_GREY, style="italic")
    ax.text(0.764, 0.191, "inspects code & tables (read-only)", ha="right", va="center", fontsize=5.6, color=DARK_GREY, style="italic")

    save_fig(fig, "proc_fig1_relay", subdir=PROC_DIR)


def build_fig2_timeline() -> None:
    """Process Fig. 2: Three-day / 27-commit development & 6-pass adversarial audit chronology."""
    setup_rc()
    fig, ax = plt.subplots(figsize=(9.5, 4.45))
    ax.set_xlim(0.0, 20.0)
    ax.set_ylim(0.0, 10.6)
    ax.axis("off")

    # Three cleanly separated day columns with concise centered banners
    days = [
        (0.15, 8.15, "#f7f5fb", "DAY 1  ·  28 Nov 2026  (14 commits)", DARK_PURPLE),
        (8.30, 14.30, "#f4f8fb", "DAY 2  ·  29 Nov 2026  (7 commits)", SLATE),
        (14.45, 19.90, "#f3faf7", "DAY 3  ·  30 Nov 2026  (8 commits)", TEAL),
    ]
    for x0, x1, fc, label, col in days:
        _box(ax, x0, 0.25, x1 - x0, 10.10, fc=fc, ec=LIGHT_GREY, lw=0.70, radius=0.16, zorder=0)
        ax.text((x0 + x1) / 2, 10.02, label, ha="center", va="center", fontsize=6.5, fontweight="bold", color=col, zorder=2)

    y_mid = 5.20
    ax.plot([0.45, 19.55], [y_mid, y_mid], color=DARK_GREY, lw=1.45, zorder=2)

    ax.text(0.42, 9.48, "BUILDER COMMITS  (Gemini / Neon)", ha="left", va="center", fontsize=6.0, fontweight="bold", color=DARK_PURPLE, zorder=3)
    ax.text(0.42, 0.62, "ADVERSARIAL AUDIT & INDEPENDENT REVIEWS  (Claude / Fable + Blind Subagent)", ha="left", va="center", fontsize=6.0, fontweight="bold", color=ORANGE, zorder=3)

    # Upper lane: 12 milestones alternating y=7.88 (top row) and y=6.20 (lower row)
    # Row spacing >= 3.0 units with box width 2.48 => generous whitespace between all cards!
    builder_nodes = [
        (1.50, 7.88, "0cb43da–c1b717b", "Theory & Rust CLI", "Amari IPF, PEXT, 100-null"),
        (3.00, 6.20, "94ee460", "PCAWG 50/50", "Locked split + dd scan"),
        (4.55, 7.88, "432dc16–80fe779", "Pass 1 Fixes", "Stratified IPF + P6/P7"),
        (6.00, 6.20, "6b9ce19–87426d4", "Ext WGS & Mech", "Non-PCAWG, APOBEC/17"),
        (7.45, 7.88, "43252f5", "Pass 2 Fixes", "Score ANOVA, ±75 bp"),
        (9.55, 6.20, "3c5f07e–81e0b75", "Model Audits", "SpliceAI, Baymer, Roulette"),
        (10.95, 7.88, "b3ad0c0", "Pass 3 Fixes", "Hard-decoy, 90:10, power"),
        (12.25, 6.20, "04b0ff2–284bb02", "Pass 4–5 Fixes", "Refit boot, chr20/18 GC"),
        (13.55, 7.88, "03936f7–91bdda5", "v1.0.0 & PDF", "CLI release + 11 figs"),
        (15.75, 6.20, "ee908d5", "Sense & Layout", "WEFT name + 0-overlap"),
        (17.20, 7.88, "6ef2c99", "Blind Review", "Bridges, λ₂, runtime"),
        (18.60, 6.20, "c2578c9–HEAD", "Tech Rep & Mop-Up", "eq:g2_dd, Fig 3c/f, GPD"),
    ]
    bw = 2.42
    bh = 1.24
    for x, yb, sha, title, sub in builder_nodes:
        ax.plot([x, x], [y_mid, yb], color=PURPLE, lw=0.9, zorder=2)
        ax.scatter([x], [y_mid], s=26, color=DARK_PURPLE, edgecolor="white", linewidth=0.7, zorder=5)
        _box(ax, x - bw / 2, yb, bw, bh, fc="white", ec=DARK_PURPLE, lw=0.85, radius=0.12, zorder=4)
        ax.text(x, yb + 0.99, sha, ha="center", va="center", fontsize=4.85, family="monospace", color=PURPLE, fontweight="bold", zorder=5)
        ax.text(x, yb + 0.63, title, ha="center", va="center", fontsize=5.55, fontweight="bold", color=INK, zorder=5)
        ax.text(x, yb + 0.27, sub, ha="center", va="center", fontsize=4.45, color=DARK_GREY, zorder=5)

    # Lower lane: 8 audit & review passes alternating y=3.05 (upper) and y=1.22 (lower)
    audit_nodes = [
        (3.65, 3.05, "PASS 1 (@94ee460)", "Steers 1–5", "Pooled dd, baseline, scale", ORANGE, "#fff8f0"),
        (6.65, 1.22, "PASS 2 (@87426d4)", "Steers 6–10", "Score ANOVA, o3, 10.3 bp", ORANGE, "#fff8f0"),
        (10.20, 3.05, "PASS 3 (@81e0b75)", "Steers 11–15", "SpliceAI W=167, 90:10", ORANGE, "#fff8f0"),
        (11.65, 1.22, "PASS 4 (@b3ad0c0)", "Steers 16–18", "Roadmap, boot, chr20/18", ORANGE, "#fff8f0"),
        (13.00, 3.05, "PASS 5–6 (@04b/284)", "Steer 19 + polish", "chr18 GC proxy; draft OK", ORANGE, "#fff8f0"),
        (15.75, 1.22, "MS / SENSE / LAYOUT", "7-agent swarms", "12 fixes, novelty, overlaps", ORANGE, "#fff8f0"),
        (17.20, 3.05, "BLIND REVIEWER", "Context-free agent", "Editorial & clarity pass", SLATE, "#f2f6fa"),
        (18.60, 1.22, "EXPLAINER + PASS 7", "Site & 6-file mop-up", "eq:g2_dd, GPD & Fig 3c/f", WINE, "#fff3f6"),
    ]
    aw = 2.46
    ah = 1.28
    for x, ya, tag, st, desc, ec, fc in audit_nodes:
        ax.plot([x, x], [y_mid, ya + ah], color=ec, lw=0.9, ls="--", zorder=2)
        ax.scatter([x], [y_mid], s=26, color=ec, edgecolor="white", linewidth=0.7, zorder=5)
        _box(ax, x - aw / 2, ya, aw, ah, fc=fc, ec=ec, lw=0.90, radius=0.12, zorder=4)
        ax.text(x, ya + 1.02, tag, ha="center", va="center", fontsize=4.95, fontweight="bold", color=ec, zorder=5)
        ax.text(x, ya + 0.65, st, ha="center", va="center", fontsize=5.40, fontweight="bold", color=INK, zorder=5)
        ax.text(x, ya + 0.28, desc, ha="center", va="center", fontsize=4.45, color=DARK_GREY, zorder=5)

    for x_from, x_to in [(3.65, 4.55), (6.65, 7.45), (10.20, 10.95), (11.65, 12.25)]:
        _arrow(ax, (x_from + 0.14, y_mid - 0.16), (x_to - 0.12, y_mid + 0.16), color=TEAL, lw=1.05, rad=0.18, mutation_scale=8.0, zorder=6)

    save_fig(fig, "proc_fig2_timeline", subdir=PROC_DIR)


def build_fig3_catches() -> None:
    """Process Fig. 3: Categorized breakdown of all 24 catches + Honest Coverage vs. Limits."""
    setup_rc()
    fig = plt.figure(figsize=(8.6, 3.85))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.08, 1.04], wspace=0.12, left=0.17, right=0.985, top=0.89, bottom=0.13)

    # ---- Panel a ----
    ax = fig.add_subplot(gs[0, 0])
    categories = [
        "Overclaiming &\ninterpretation",
        "Statistical &\ncalibration design",
        "Low power or\nunfailable checks",
        "Code, equation,\nprose & fig drift",
        "Validation &\nsplit hygiene",
    ]
    counts = [6, 5, 5, 6, 3]
    colors = [ORANGE, DARK_PURPLE, WINE, SLATE, TEAL]
    details = [
        "Steers 2, 4, 8, 9, 10 + sense audit",
        "Steers 1, 5, 6, 7, 12  (pooling, scale, noise)",
        "Steers 3, 11, 13–15  (floor, W=167, noise)",
        "Steer 16 + MS, layout, blind, explainer, Pass 7",
        "Steers 17, 18, 19  (bootstrap, chr20/18, GC)",
    ]

    y = np.arange(len(categories))[::-1]
    ax.barh(y, counts, height=0.58, color=colors, edgecolor="white", linewidth=0.6, alpha=0.90, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(categories, fontsize=6.3, color=INK, fontweight="bold")
    ax.set_xlim(0, 15.2)
    ax.set_xticks([0, 2, 4, 6])
    ax.set_xlabel("Distinct interventions  (19 steers + 6 post-v1.0.0 passes = 25)", fontsize=6.2, color=INK)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="x", color="#e5e7eb", linewidth=0.45, zorder=0)
    ax.set_axisbelow(True)

    for yi, cnt, det, col in zip(y, counts, details, colors):
        ax.text(cnt + 0.22, yi + 0.12, f"n = {cnt}", ha="left", va="center", fontsize=6.3, fontweight="bold", color=col, zorder=4)
        ax.text(cnt + 0.22, yi - 0.14, det, ha="left", va="center", fontsize=5.55, color=DARK_GREY, zorder=4)

    panel_label(ax, "a", "What adversarial & post-draft auditing caught", x=-0.30, y=1.05)

    # ---- Panel b ----
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.set_xlim(0, 1)
    ax2.set_ylim(0, 1)
    ax2.axis("off")
    panel_label(ax2, "b", "Recurring failure modes & structural limits", x=0.0, y=1.05)

    # Upper card: Recurring patterns
    _box(ax2, 0.0, 0.515, 1.0, 0.480, fc="#f6f3fa", ec=DARK_PURPLE, lw=1.0, radius=0.025, zorder=2)
    ax2.text(0.032, 0.950, "RECURRING PATTERNS CAUGHT", ha="left", va="center", fontsize=6.2, fontweight="bold", color=DARK_PURPLE, zorder=4)
    patterns = [
        ("1. Sibling bugs:", "Pooling bias fixed in contrasts recurred in residual mode."),
        ("2. Unfailable nulls:", "Three passing checks could not see the fault they tested."),
        ("3. Mutual overreach:", "Builder over-claimed speculation; auditor misread 1-bp stem."),
        ("4. Explaining = testing:", "Animating eq:g2_dd caught a Methods/Rust bug missed 6×."),
    ]
    for idx, (k, v) in enumerate(patterns):
        yy = 0.880 - idx * 0.096
        ax2.text(0.032, yy, k, ha="left", va="center", fontsize=5.75, fontweight="bold", color=INK, zorder=4)
        ax2.text(0.052, yy - 0.038, v, ha="left", va="center", fontsize=5.45, color=DARK_GREY, zorder=4)

    # Lower card: Structural limits
    _box(ax2, 0.0, 0.005, 1.0, 0.480, fc="#fff6ef", ec=ORANGE, lw=1.0, radius=0.025, zorder=2)
    ax2.text(0.032, 0.440, "HONEST LIMITS & UNAUDITED SURFACE", ha="left", va="center", fontsize=6.2, fontweight="bold", color=ORANGE, zorder=4)
    limits = [
        ("Shared LLM priors:", "Both agents are LLMs; agreement ≠ independent human review."),
        ("Consistency, not truth:", "Read-only auditor did not rerun pipelines or search literature."),
        ("Residual unread scope:", "Pass 7 closed 6 core files; no TF Keras diff or full MS check."),
        ("Exploratory splits:", "All splits touched by Pass 4 except frozen chr20/chr18 run."),
    ]
    for idx, (k, v) in enumerate(limits):
        yy = 0.370 - idx * 0.096
        ax2.text(0.032, yy, k, ha="left", va="center", fontsize=5.75, fontweight="bold", color=INK, zorder=4)
        ax2.text(0.052, yy - 0.038, v, ha="left", va="center", fontsize=5.45, color=DARK_GREY, zorder=4)

    save_fig(fig, "proc_fig3_catches", subdir=PROC_DIR)


def main() -> None:
    print("Building WEFT Process Explainer diagrams...", flush=True)
    build_fig1_relay()
    build_fig2_timeline()
    build_fig3_catches()
    print("Done.", flush=True)


if __name__ == "__main__":
    main()
