"""Register a SHA256-locked 50/50 donor-level discovery vs. held-out validation split
for open-access ICGC PCAWG WGS cohorts BEFORE inspecting any sequence windows.

Stratifies unique donors by (dcc_project_code, dominant_signature_family) so every
cancer type and major COSMIC SBS signature is balanced 50/50 across discovery & validation.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
PCAWG_DIR = REPO_ROOT / "data" / "pcawg"
SPLIT_DIR = REPO_ROOT / "benchmarks" / "splits"

# Canonical signature families for cohort-level discovery & confirmation
SIG_FAMILIES: dict[str, list[str]] = {
    "SBS1_CpG": ["SBS1"],
    "SBS2_13_APOBEC": ["SBS2", "SBS13"],
    "SBS3_HRD": ["SBS3"],
    "SBS4_Smoking": ["SBS4"],
    "SBS5_Clock": ["SBS5"],
    "SBS7_UV": ["SBS7a", "SBS7b", "SBS7c", "SBS7d"],
    "SBS8_Unknown": ["SBS8"],
    "SBS9_POLH": ["SBS9"],
    "SBS10_POLE": ["SBS10a", "SBS10b"],
    "SBS12_Liver": ["SBS12"],
    "SBS16_Alcohol": ["SBS16"],
    "SBS17_EsophStom": ["SBS17a", "SBS17b"],
    "SBS18_ROS": ["SBS18"],
    "SBS19_Unknown": ["SBS19"],
    "SBS22_Aristolochic": ["SBS22"],
    "SBS28_Unknown": ["SBS28"],
    "SBS30_BER": ["SBS30"],
    "SBS35_Platinum": ["SBS35"],
    "SBS36_MUTYH": ["SBS36"],
    "SBS40_Clock": ["SBS40"],
    "MMR_MSI": ["SBS6", "SBS15", "SBS21", "SBS26", "SBS44"],
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> None:
    ss = pd.read_csv(PCAWG_DIR / "pcawg_sample_sheet.tsv", sep="\t")
    sig = pd.read_csv(PCAWG_DIR / "PCAWG_sigProfiler_SBS_signatures_in_samples.csv")

    # Open-access non-US ICGC WGS tumor aliquots
    ss_icgc = ss[~ss["dcc_project_code"].astype(str).str.endswith("-US")].copy()
    ss_tum = ss_icgc[
        ss_icgc["dcc_specimen_type"].astype(str).str.contains(
            "tumour|tumor|Metastatic|Recurrent|Primary|Cell line", case=False, na=False
        )
    ].copy()

    # Keep all aliquot_ids for each specimen so MAF Tumor_Sample_Barcode joins cleanly
    spec_meta = (
        ss_tum.sort_values(["icgc_donor_id", "icgc_specimen_id", "aliquot_id"])
        .groupby("icgc_specimen_id", as_index=False)
        .agg(
            icgc_donor_id=("icgc_donor_id", "first"),
            dcc_project_code=("dcc_project_code", "first"),
            aliquot_ids=("aliquot_id", lambda x: ",".join(sorted(set(x.dropna().astype(str))))),
            primary_aliquot=("aliquot_id", "first"),
        )
    )

    m = sig.merge(spec_meta, left_on="Sample Names", right_on="icgc_specimen_id", how="inner")
    sbs_cols = [c for c in sig.columns if c.startswith("SBS")]
    m["tot_mut"] = m[sbs_cols].sum(axis=1)

    # Compute family totals per specimen
    for fam, cols in SIG_FAMILIES.items():
        present = [c for c in cols if c in m.columns]
        m[f"fam_{fam}"] = m[present].sum(axis=1)

    # Dominant family per specimen
    fam_names = list(SIG_FAMILIES.keys())
    fam_mat = m[[f"fam_{f}" for f in fam_names]].to_numpy()
    dom_idx = np.argmax(fam_mat, axis=1)
    m["dominant_family"] = [fam_names[i] for i in dom_idx]
    m["dominant_frac"] = fam_mat[np.arange(len(m)), dom_idx] / np.maximum(m["tot_mut"].to_numpy(), 1.0)

    print(
        f"Matched open-access ICGC PCAWG WGS specimens: {len(m):,} "
        f"(unique donors: {m['icgc_donor_id'].nunique():,}, projects: {m['dcc_project_code'].nunique()})"
    )

    # One row per unique donor (pick highest-mutation specimen for stratification label)
    donors = (
        m.sort_values(["icgc_donor_id", "tot_mut"], ascending=[True, False])
        .drop_duplicates("icgc_donor_id")
        .reset_index(drop=True)
    )

    # Stratified 50/50 donor split using fixed seed (never altered after registration!)
    SEED = 20261128
    rng = np.random.default_rng(SEED)
    donor_split: dict[str, str] = {}

    donors["strat_key"] = donors["dominant_family"] + "|" + donors["dcc_project_code"]
    leftovers: list[str] = []
    for _, grp in donors.groupby("strat_key", sort=True):
        ids = grp["icgc_donor_id"].tolist()
        rng.shuffle(ids)
        half = len(ids) // 2
        for d in ids[:half]:
            donor_split[d] = "discovery"
        for d in ids[half : 2 * half]:
            donor_split[d] = "validation"
        if len(ids) % 2 == 1:
            leftovers.append(ids[-1])
    # Balance odd leftovers across dominant_family
    left_df = donors[donors["icgc_donor_id"].isin(leftovers)].sort_values(["dominant_family", "icgc_donor_id"])
    for fam, grp in left_df.groupby("dominant_family", sort=True):
        ids = grp["icgc_donor_id"].tolist()
        rng.shuffle(ids)
        for idx, d in enumerate(ids):
            donor_split[d] = "discovery" if idx % 2 == 0 else "validation"

    m["split"] = m["icgc_donor_id"].map(donor_split)
    assert m["split"].notna().all()
    # Verify zero donor overlap
    disc_d = set(m.loc[m["split"] == "discovery", "icgc_donor_id"])
    val_d = set(m.loc[m["split"] == "validation", "icgc_donor_id"])
    assert len(disc_d & val_d) == 0, "Donor leakage detected!"
    print(f"Registered 50/50 donor split: discovery={len(disc_d)} donors, validation={len(val_d)} donors (0 overlap)")

    # Report per-family availability across discovery & validation
    print("\nSignature family cohorts (donors with family share >= 25% & >= 500 sig muts; and >= 40% & >= 1000):")
    summary_rows = []
    for fam, cols in SIG_FAMILIES.items():
        s_col = f"fam_{fam}"
        frac = m[s_col] / np.maximum(m["tot_mut"], 1.0)
        sel25 = (frac >= 0.25) & (m[s_col] >= 500)
        sel40 = (frac >= 0.40) & (m[s_col] >= 1000)
        d25 = m.loc[sel25 & (m["split"] == "discovery"), "icgc_donor_id"].nunique()
        v25 = m.loc[sel25 & (m["split"] == "validation"), "icgc_donor_id"].nunique()
        m_d25 = int(m.loc[sel25 & (m["split"] == "discovery"), s_col].sum())
        m_v25 = int(m.loc[sel25 & (m["split"] == "validation"), s_col].sum())
        d40 = m.loc[sel40 & (m["split"] == "discovery"), "icgc_donor_id"].nunique()
        v40 = m.loc[sel40 & (m["split"] == "validation"), "icgc_donor_id"].nunique()
        if d25 + v25 >= 4:
            summary_rows.append(
                {
                    "family": fam,
                    "sigs": ",".join(cols),
                    "disc_donors_25": d25,
                    "val_donors_25": v25,
                    "disc_muts_25": m_d25,
                    "val_muts_25": m_v25,
                    "disc_donors_40": d40,
                    "val_donors_40": v40,
                }
            )
            print(
                f"  {fam:20s}: >=25% disc={d25:3d} ({m_d25:9,d} muts) | val={v25:3d} ({m_v25:9,d} muts) || >=40% d={d40:3d} v={v40:3d}"
            )

    # Save locked split table
    SPLIT_DIR.mkdir(parents=True, exist_ok=True)
    out_cols = [
        "icgc_donor_id",
        "icgc_specimen_id",
        "primary_aliquot",
        "aliquot_ids",
        "dcc_project_code",
        "Cancer Types",
        "split",
        "tot_mut",
        "dominant_family",
        "dominant_frac",
    ] + [f"fam_{f}" for f in fam_names]
    out_tsv = SPLIT_DIR / "pcawg_donor_split_v1.tsv"
    m[out_cols].sort_values(["icgc_donor_id", "icgc_specimen_id"]).to_csv(out_tsv, sep="\t", index=False)

    meta_json = SPLIT_DIR / "pcawg_split_v1_summary.json"
    meta_json.write_text(
        json.dumps(
            {
                "seed": SEED,
                "n_specimens": int(len(m)),
                "n_donors_discovery": len(disc_d),
                "n_donors_validation": len(val_d),
                "families": summary_rows,
            },
            indent=2,
        )
    )

    sha = sha256_file(out_tsv)
    sha_file = SPLIT_DIR / "SHA256SUMS"
    sha_file.write_text(f"{sha}  pcawg_donor_split_v1.tsv\n")
    print(f"\nLocked split written to {out_tsv}")
    print(f"SHA256: {sha}")


if __name__ == "__main__":
    main()
