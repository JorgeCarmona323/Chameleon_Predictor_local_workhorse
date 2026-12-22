"""Rule-based pH-7.4 charge audit for a molecule list (Phase 0 item 3 of the plan).

Flags ionizable groups via SMARTS and reports a suggested net charge, for spot-checking
before any molecule goes into CREST. This does NOT silently assign charge into the input
file -- it prints a flagged report so a human confirms each non-zero case, the same way
the 3 cysteic-acid in-house hits were handled.

Patterns (deprotonate acids / protonate basic amines at pH 7.4, same logic as the
in-house hits' carboxylate/sulfonate/phosphate audit):
  - carboxylic acid      -> -1  (COOH, pKa ~4, free C-term or Asp/Glu-like side chain)
  - sulfonic acid        -> -1  (pKa <1, e.g. cysteic acid)
  - phosphate (mono)     -> -1  (first pKa ~2, second ~7 -- flagged, not auto-resolved)
  - free primary/secondary aliphatic amine (not amide N, not part of ring backbone N)
                         -> +1  (pKa ~10-11, e.g. free N-term, Lys-like side chain)
  - guanidine (Arg-like) -> +1  (pKa ~12.5)

Usage:
    conda run -n rdkit_env python charge_audit.py --csv ../data/lokey_calibration/exploratory_extremes.csv
"""
import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem

PATTERNS = {
    "carboxylic_acid": ("[CX3](=O)[OX2H1]", -1),
    "sulfonic_acid": ("[SX4](=O)(=O)[OX2H1]", -1),
    "phosphate_mono": ("[PX4](=O)([OX2H1])[OX2H1,OX1-]", -1),
    "free_amine": ("[NX3;H2,H1;!$(NC=O);!$(N=*);!R]", +1),
    "guanidine": ("[NX3][CX3](=[NX2])[NX3]", +1),
}

COMPILED = {name: (Chem.MolFromSmarts(smarts), charge) for name, (smarts, charge) in PATTERNS.items()}


def audit_smiles(smiles: str) -> tuple[int, list[str]]:
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return 0, ["PARSE_FAILED"]
    hits = []
    net = 0
    for name, (patt, charge) in COMPILED.items():
        if patt is None:
            continue
        matches = mol.GetSubstructMatches(patt)
        if matches:
            hits.append(f"{name}x{len(matches)}")
            net += charge * len(matches)
    return net, hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--smiles-col", default="SMILES")
    ap.add_argument("--id-col", default="ID")
    args = ap.parse_args()

    df = pd.read_csv(args.csv)
    results = df[args.smiles_col].apply(audit_smiles)
    df["suggested_charge"] = [r[0] for r in results]
    df["ionizable_groups"] = [";".join(r[1]) for r in results]

    flagged = df[df["suggested_charge"] != 0]
    print(f"n={len(df)}, flagged (non-zero suggested charge): {len(flagged)}")
    if len(flagged):
        print(flagged[[args.id_col, args.smiles_col, "suggested_charge", "ionizable_groups"]]
              .to_string(index=False))
    else:
        print("No ionizable groups detected by these SMARTS patterns -- charge=0 for all.")

    out = Path(args.csv).with_name(Path(args.csv).stem + "_charge_audit.csv")
    df.to_csv(out, index=False)
    print(f"-> {out}")


if __name__ == "__main__":
    main()
