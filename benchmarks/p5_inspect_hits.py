"""Inspect confirmed P5 PCAWG order-2 and order-3 hits, LOR matrices, and biological anatomy."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd

RES_DIR = Path(__file__).resolve().parent / "results" / "p5_pcawg"
df2 = pd.read_csv(RES_DIR / "p5_confirmed_order2.tsv", sep="\t")
df3_path = RES_DIR / "p5_confirmed_order3.tsv"
df3 = pd.read_csv(df3_path, sep="\t") if df3_path.exists() else pd.DataFrame()

conf2 = df2[df2["confirmed"]].copy()
print(f"=== ORDER-2 SUMMARY: {len(conf2)}/{len(df2)} ({100*len(conf2)/len(df2):.1f}%) CONFIRMED ===")
print(f"  Beyond +-2bp (invisible to mutation_motif): {(conf2['max_abs']>=3).sum()}/{len(conf2)} ({100*(conf2['max_abs']>=3).mean():.1f}%)")
print(f"  Beyond +-4bp (invisible to Baymer 9-mer):   {(conf2['max_abs']>=5).sum()}/{len(conf2)} ({100*(conf2['max_abs']>=5).mean():.1f}%)")
print(f"  Non-adjacent gapped pairs (|o2-o1|>=2):     {((conf2['off2']-conf2['off1'])>=2).sum()}/{len(conf2)} ({100*((conf2['off2']-conf2['off1'])>=2).mean():.1f}%)")
print(f"  Strong WC hairpin stems (|wc_lor|>=0.12):   {(conf2['wc_lor_val'].abs()>=0.12).sum()}")

print("\n=== PER-COHORT BREAKDOWN (ALL CONFIRMED ORDER-2 & ORDER-3) ===")
for c, g in df2.groupby("cohort", sort=False):
    gc = g[g["confirmed"]].sort_values("g2_val", ascending=False)
    gb2 = gc[gc["max_abs"] >= 3]
    gb4 = gc[gc["max_abs"] >= 5]
    ggap = gc[(gc["off2"] - gc["off1"]) >= 2]
    g3 = df3[(df3["cohort"] == c) & (df3["confirmed"])] if len(df3) else pd.DataFrame()
    tops = [
        f"({r.off1:+d},{r.off2:+d}) G2v={r.g2_val:.0f} r={r.lor_corr_dv:.2f} WC={r.wc_lor_val:+.2f}"
        for r in gc.head(5).itertuples(index=False)
    ]
    print(
        f"  {c:10s}: conf={len(gc):3d}/{len(g):3d} [>2bp:{len(gb2):3d}, >4bp:{len(gb4):3d}, gap:{len(ggap):3d}] | o3={len(g3):2d} | "
        + "; ".join(tops[:4])
    )

print("\n=== ALL CONFIRMED ORDER-3 TRIPLES ===")
if len(df3):
    c3 = df3[df3["confirmed"]].sort_values(["cohort", "g2_val"], ascending=[True, False])
    for r in c3.itertuples(index=False):
        print(f"  {r.cohort:10s} ({r.off1:+3d},{r.off2:+3d},{r.off3:+3d}): G2_disc={r.g2_disc:6.1f} (p={r.p_adj_disc:.2e}) | G2_val={r.g2_val:6.1f} (p={r.p_adj_val:.2e}) | KL3={r.kl3_val:.5f}")

print("\n=== NON-ADJACENT (GAPPED) CONFIRMED ORDER-2 HITS (TOP 40 BY G2_VAL) ===")
gap_df = conf2[(conf2["off2"] - conf2["off1"]) >= 2].sort_values("g2_val", ascending=False)
for r in gap_df.head(40).itertuples(index=False):
    print(
        f"  {r.cohort:10s} ({r.off1:+3d},{r.off2:+3d}) [sep={r.off2-r.off1:2d}]: "
        f"G2d={r.g2_disc:7.1f} G2v={r.g2_val:7.1f} pv={r.p_adj_val:.2e} r={r.lor_corr_dv:.3f} KL1={r.kl1_val:.5f} KL2={r.kl2_val:.5f} WC={r.wc_lor_val:+.3f}"
    )

# Inspect 4x4 LOR matrices of top hits for key non-APOBEC signatures (SBS7a, SBS17a, SBS17b, SBS9, SBS18, SBS22, MMR_MSI_T, SBS1)
print("\n=== ANATOMY: 4x4 LOR MATRICES OF TOP CONFIRMED HITS (VALIDATION SPLIT) ===")
for c in ("SBS2", "SBS13", "SBS7a", "SBS17b", "SBS17a", "SBS9", "SBS18", "SBS22", "MMR_MSI_T", "SBS1"):
    val_o2 = pd.read_csv(RES_DIR / "validation" / c / "order2.tsv" if (RES_DIR / "validation" / c / "order2.tsv").exists() else RES_DIR / "validation" / f"{c}.order2.tsv", sep="\t")
    gc = conf2[conf2["cohort"] == c].sort_values("g2_val", ascending=False)
    if len(gc) == 0:
        continue
    # Show top gapped hit AND top overall hit
    show = []
    show.append(gc.iloc[0])
    gc_gap = gc[(gc["off2"] - gc["off1"]) >= 2]
    if len(gc_gap) > 0 and (gc_gap.iloc[0]["off1"], gc_gap.iloc[0]["off2"]) != (gc.iloc[0]["off1"], gc.iloc[0]["off2"]):
        show.append(gc_gap.iloc[0])
    for row in show:
        o1, o2 = int(row["off1"]), int(row["off2"])
        vr = val_o2[(val_o2["off1"] == o1) & (val_o2["off2"] == o2)].iloc[0]
        lor = np.array([float(x) for x in str(vr["lor_16"]).split(",")]).reshape(4, 4)
        print(f"\n  [{c}] ({o1:+d}, {o2:+d}) G2_val={row['g2_val']:.1f}, p_val={row['p_adj_val']:.2e}, r_dv={row['lor_corr_dv']:.3f}, WC={row['wc_lor_val']:+.3f}")
        print("         A       C       G       T")
        for a, ch in enumerate("ACGT"):
            print(f"    {ch}  " + "  ".join(f"{lor[a, b]:+6.3f}" for b in range(4)))
