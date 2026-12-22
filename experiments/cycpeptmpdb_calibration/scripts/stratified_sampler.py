"""Build the stratified molecule-selection order for one calibration arm (Lokey or Chugai).

Per the plan (docs/2026-10-16_experimental_calibration_PLAN.md, S1.2/S1.4): within each
arm's PAMPA signal band (excludes assay-saturated/below-detection caps), bin PAMPA into
deciles and round-robin across bins (shuffled within bin) so that the *first* N molecules
of the resulting order already span the full permeability range -- every early checkpoint
of the incremental-eval script is representative, not skewed toward one end.

This script only decides WHICH molecules and in WHAT ORDER to run -- it does not touch
CREST/CPCM-X. Charge is NOT assigned here: every row gets charge=0 as a placeholder: a
separate rule-based charge-audit pass (Phase 0 item 3 in the plan) must flag ionizable
SMILES before any of these molecules go into the SLURM wrapper.

Usage:
    conda run -n rdkit_env python stratified_sampler.py --arm lokey
    conda run -n rdkit_env python stratified_sampler.py --arm chugai
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent.parent
FULL_CSV = REPO_ROOT / "data" / "CycPeptMPDB_Peptide_All.csv"

ARMS = {
    "lokey": {
        "sources": ["2020_Townsend"],
        "has_controls": True,
    },
    "chugai": {
        "sources": ["2013_CHUGAI", "2018_CHUGAI"],
        "has_controls": False,
    },
}

N_BINS = 10


def stratified_round_robin(df: pd.DataFrame, value_col: str, n_bins: int, seed: int) -> pd.DataFrame:
    """Round-robin across PAMPA deciles (shuffled within each decile)."""
    rng_state = seed
    bin_labels = pd.qcut(df[value_col], n_bins, labels=False, duplicates="drop")
    work = df.assign(_decile=bin_labels)

    buckets = {}
    for b, g in work.groupby("_decile"):
        buckets[b] = g.sample(frac=1, random_state=rng_state).to_dict("records")

    order = []
    decile_ids = sorted(buckets.keys())
    while any(buckets[b] for b in decile_ids):
        for b in decile_ids:
            if buckets[b]:
                order.append(buckets[b].pop(0))
    out = pd.DataFrame(order)
    out.insert(0, "stratified_rank", range(len(out)))
    return out


def pick_controls(df_full: pd.DataFrame, n_each: int = 3) -> tuple[pd.DataFrame, pd.DataFrame]:
    """PC (near -4 saturation cap) / NC (near -10 floor), per plan S1.2. Lokey only."""
    capped = df_full[df_full["Detection_Limit_1"].notna()]
    nc = capped[capped["Detection_Limit_1"].str.contains("-10", na=False)].head(n_each)
    pc = capped[capped["Detection_Limit_1"].str.contains("-4", na=False)].head(n_each)
    return pc, nc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", choices=sorted(ARMS), required=True)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    cfg = ARMS[args.arm]
    df = pd.read_csv(FULL_CSV, low_memory=False)
    arm_df = df[df["Source"].isin(cfg["sources"])].copy()

    # Signal band: exclude assay-saturated/below-detection caps (any non-null
    # Detection_Limit_1 marks a censored value per CycPeptMPDB's own convention).
    band = arm_df[arm_df["Detection_Limit_1"].isna() & arm_df["PAMPA"].notna()].copy()

    ordered = stratified_round_robin(band, "PAMPA", N_BINS, args.seed)
    ordered["charge"] = 0  # placeholder -- see module docstring

    out_dir = HERE.parent / "data" / f"{args.arm}_calibration"
    out_dir.mkdir(parents=True, exist_ok=True)

    cols = ["stratified_rank", "ID", "Source", "SMILES", "PAMPA", "Monomer_Length", "_decile", "charge"]
    ordered[cols].to_csv(out_dir / "stratified_order_full.csv", index=False)
    print(f"[{args.arm}] signal band n={len(band)} -> stratified_order_full.csv "
          f"({len(ordered)} rows, {ordered['_decile'].nunique()} deciles)")

    if cfg["has_controls"]:
        pc, nc = pick_controls(arm_df)
        pc = pc.assign(control_type="PC", charge=0)
        nc = nc.assign(control_type="NC", charge=0)
        controls = pd.concat([pc, nc])[["ID", "Source", "SMILES", "PAMPA", "Monomer_Length",
                                          "control_type", "charge"]]
        controls.to_csv(out_dir / "controls.csv", index=False)
        print(f"[{args.arm}] controls.csv: {len(pc)} PC + {len(nc)} NC")
    else:
        controls = pd.DataFrame(columns=["ID", "Source", "SMILES", "PAMPA", "Monomer_Length",
                                          "control_type", "charge"])
        print(f"[{args.arm}] no PC/NC anchors defined for this arm (plan S1.2 is Lokey-specific)")

    # Phase-0 unit-test slice: at most 1 PC + 1 NC anchor (not the full controls.csv
    # set) + 3 stratified band picks, which by construction already hit 3 different
    # deciles -- "controls + 3 band molecules" per plan S4 item 2.
    if cfg["has_controls"]:
        phase0_controls = pd.concat([
            controls[controls["control_type"] == "PC"].head(1),
            controls[controls["control_type"] == "NC"].head(1),
        ])
        n_band = 3
    else:
        # No PC/NC anchors for this arm -- use 5 band molecules instead of 3 so the
        # unit-test slice still exercises the full pipeline end-to-end.
        phase0_controls = controls.head(0)
        n_band = 5
    slice_band = ordered.head(n_band)[["ID", "Source", "SMILES", "PAMPA", "Monomer_Length",
                                        "_decile", "charge"]].assign(control_type="band")
    phase0 = pd.concat([phase0_controls, slice_band], ignore_index=True, sort=False)
    phase0.to_csv(out_dir / "phase0_slice.csv", index=False)
    print(f"[{args.arm}] phase0_slice.csv: {len(phase0)} molecules "
          f"({len(phase0_controls)} controls + {len(slice_band)} band)")
    print(phase0[["ID", "PAMPA", "control_type"]].to_string(index=False))


if __name__ == "__main__":
    main()
