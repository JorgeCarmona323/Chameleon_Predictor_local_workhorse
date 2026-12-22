"""Exploratory binary-extremes sample for one calibration arm (Lokey or Chugai).

Supersedes the continuous stratified order (stratified_sampler.py) for the exploratory
pass: instead of spanning the full PAMPA range, pick the 25 most-permeable and 25
least-permeable molecules per arm (50/arm, 100 total) -- a discriminative high-vs-low
test, same spirit as the in-house 32-hit/20-screen comparison, before committing to the
full continuous-spectrum calibration run.

Extremes are picked from the FULL arm population (caps included): the assay-saturated
(-4 cap) / below-detection (-10 floor) molecules are the *cleanest* extremes precisely
because they're off-scale (plan S1.2) -- excluding them here would throw away the best
high/low separators. All picks stay within the single named source (one study/lab/assay
per plan's "never cross labels across sources" rule) -- diversity is improved WITHIN
that constraint, never by pulling in another dataset.

Diversity cap (2026-12-22): greedily walk the PAMPA-sorted list and cap how many
molecules can share the same stereo-stripped 2D skeleton (--max-per-family, default 1 =
every molecule a distinct 2D structure), backfilling from the next-most-extreme distinct
structure once a family hits its cap. Monomer length (6 vs 7-mer) is NOT balanced between
ends -- decided 2026-12-22: strict PAMPA-extremity + max structural diversity take
priority over a length-matched comparison, a 6-9-mer spread within each end is fine.
Earlier runs found the Lokey top-25 pick was dominated by 3 stereoisomer families
(13/25 molecules from just 3 skeletons) while the low-25 pick was nearly fully diverse
(23/25 unique skeletons); at max_per_family=1 the cost to top-25's PAMPA cutoff is small
(worst-case PAMPA moves from -4.76 to -4.83 for Lokey) for a fully unique 25/25 set.

Charge is NOT assigned here (placeholder 0) -- same caveat as stratified_sampler.py;
rule-based charge-audit is a separate pass (Phase 0 item 3).

Usage:
    conda run -n rdkit_env python exploratory_extremes_sampler.py --arm lokey
    conda run -n rdkit_env python exploratory_extremes_sampler.py --arm chugai
"""
import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parent.parent.parent
FULL_CSV = REPO_ROOT / "data" / "CycPeptMPDB_Peptide_All.csv"

ARMS = {
    "lokey": ["2020_Townsend"],
    "chugai": ["2013_CHUGAI", "2018_CHUGAI"],
}

N_PER_END = 25
OUT_COLS = ["ID", "Source", "SMILES", "PAMPA", "Detection_Limit_1", "Monomer_Length", "charge",
            "end", "flat_skeleton"]


def flat_skeleton(smiles: str) -> str:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return smiles
    Chem.RemoveStereochemistry(mol)
    return Chem.MolToSmiles(mol)


def pick_diverse(sorted_df: pd.DataFrame, n: int, max_per_family: int) -> pd.DataFrame:
    """Walk sorted_df in order, taking a row unless its 2D skeleton already hit cap."""
    counts: dict[str, int] = {}
    picked = []
    for _, row in sorted_df.iterrows():
        if len(picked) >= n:
            break
        fam = row["flat_skeleton"]
        if counts.get(fam, 0) >= max_per_family:
            continue
        counts[fam] = counts.get(fam, 0) + 1
        picked.append(row)
    return pd.DataFrame(picked)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--arm", choices=sorted(ARMS), required=True)
    ap.add_argument("--n", type=int, default=N_PER_END, help="molecules per end (default 25)")
    ap.add_argument("--max-per-family", type=int, default=1,
                    help="cap on molecules sharing the same stereo-stripped 2D skeleton (default 2)")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    df = pd.read_csv(FULL_CSV, low_memory=False)
    arm_df = df[df["Source"].isin(ARMS[args.arm]) & df["PAMPA"].notna()].copy()
    arm_df["charge"] = 0  # placeholder -- see module docstring
    arm_df["flat_skeleton"] = arm_df["SMILES"].apply(flat_skeleton)

    # Shuffle first so ties within a capped PAMPA value (e.g. the 205 Lokey rows
    # all at -10.0), and ties within a family once it's at cap, break randomly
    # rather than by CSV row order.
    shuffled = arm_df.sample(frac=1, random_state=args.seed)

    top_sorted = shuffled.sort_values("PAMPA", ascending=False)
    low_sorted = shuffled.sort_values("PAMPA", ascending=True)
    top = pick_diverse(top_sorted, args.n, args.max_per_family).assign(end="top_permeable")
    low = pick_diverse(low_sorted, args.n, args.max_per_family).assign(end="low_permeable")

    out_dir = HERE.parent / "data" / f"{args.arm}_calibration"
    out_dir.mkdir(parents=True, exist_ok=True)

    both = pd.concat([top, low], ignore_index=True)[OUT_COLS]
    out_path = out_dir / "exploratory_extremes.csv"
    both.to_csv(out_path, index=False)

    print(f"[{args.arm}] top {len(top)} (most permeable): PAMPA range "
          f"[{top['PAMPA'].min():.2f}, {top['PAMPA'].max():.2f}], "
          f"capped: {top['Detection_Limit_1'].notna().sum()}/{len(top)}, "
          f"unique skeletons: {top['flat_skeleton'].nunique()}/{len(top)}")
    print(f"[{args.arm}] low {len(low)} (least permeable): PAMPA range "
          f"[{low['PAMPA'].min():.2f}, {low['PAMPA'].max():.2f}], "
          f"capped: {low['Detection_Limit_1'].notna().sum()}/{len(low)}, "
          f"unique skeletons: {low['flat_skeleton'].nunique()}/{len(low)}")
    print(f"[{args.arm}] -> {out_path} ({len(both)} rows)")

    print(f"[{args.arm}] Monomer_Length by end (size-confound check):")
    print(both.groupby("end")["Monomer_Length"].value_counts().unstack(fill_value=0).to_string())


if __name__ == "__main__":
    main()
