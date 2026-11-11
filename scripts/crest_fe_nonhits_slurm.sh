#!/bin/bash
#SBATCH --job-name=crest_fe_nonhits
#SBATCH --output=results/slurm_logs/%x_%A_%a.out
#SBATCH --error=results/slurm_logs/%x_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=32G
#SBATCH --partition=all
#SBATCH --array=0-10%3
# (no #SBATCH --time -- never cap walltime on this cluster.)
#
# BATCH: the 10 non-hit macrocycles Juan Hu requested (email "Simulate for molecules",
# 2026-10-23), run with the SAME workflow as the 34 ortho hits. Same stapled chemotype
# (pent-4-ynoyl alkyne handle + benzylic bis-thioether staple + C-terminal primary amide),
# 24-27-atom macrocycles in the validated 6-mer-class regime.
#
# 11 runs = 10 molecules; NH-07's thiophene alpha-carbon was drawn with an UNSPECIFIED
# stereocenter, so it is split into both diastereomers NH-07-R and NH-07-S.
#
# SMILES source: data/10_nonhits_Hu_request/nonhits_batch.csv (RDKit-canonicalized from the
# email's SMILES table). NH-03 carries a cysteic-acid-type sulfonic acid -> DEPROTONATED to
# charge -1 (protonation QC); all others are neutral (charge 0).
#
# Per molecule: CREST GFN2 (water + hexane) -> CPCM-X dG_transfer (both legs). Standard outputs:
#     results/runs/<ts>_<short>/{water,hexane}/ensemble.xyz + metadata.json
#     results/free_energy/fe_nonhit_<name>.csv
# Throttled to 3 concurrent (%3). Keep total concurrent SLURM jobs <= 3 on this cluster.

set -uo pipefail
cd "$HOME/Chameleon_Predictor"
mkdir -p results/slurm_logs results/runs results/free_energy
source scripts/env.sh
export OMP_NUM_THREADS=1
JOBS="${SLURM_CPUS_PER_TASK:-20}"
CSV="data/10_nonhits_Hu_request/nonhits_batch.csv"
[ -f "$CSV" ] || { echo "ERROR: $CSV not found (is data/ on the HPC?)" >&2; exit 1; }

# to-run list (run==1), CRLF-safe; index by array task id.  fields: name|charge|smiles
mapfile -t RUN < <(awk -F',' 'NR>1 { for(i=1;i<=NF;i++) gsub(/\r/,"",$i); if($4==1) print $2"|"$3"|"$5 }' "$CSV")
echo "to-run rows in CSV: ${#RUN[@]}"
idx="${SLURM_ARRAY_TASK_ID:?run as: sbatch --array=0-10%3 scripts/crest_fe_nonhits_slurm.sh}"
[ "$idx" -lt "${#RUN[@]}" ] || { echo "ERROR: task $idx >= ${#RUN[@]} run rows" >&2; exit 1; }
IFS='|' read -r NAME CHG SMILES <<< "${RUN[$idx]}"
[ -n "$NAME" ] && [ -n "$SMILES" ] || { echo "ERROR: bad CSV row for task $idx" >&2; exit 1; }
echo "===== nonhit[$idx] $NAME | charge=$CHG | GFN2 | water/hexane | $(date) ====="
echo "  SMILES: $SMILES"

# 1) CREST GFN2, water + hexane
WORKDIR_FILE="$(mktemp)"
python - "$JOBS" "$NAME" "$CHG" "$SMILES" "$WORKDIR_FILE" <<'PY'
import sys
sys.path.insert(0, "scripts")
import crest_engine as ce
ce.GFN_METHOD = "2"
jobs, name, chg, smiles, wf = sys.argv[1:6]
res = ce.generate_conformers(smiles, name=name, outdir="results/runs",
        solvent_pairs=[("water", "water"), ("hexane", "hexane")],
        charge=int(chg), n_threads=int(jobs))
open(wf, "w").write(str(res.get("work_dir", "") or ""))  # str(): work_dir is a PosixPath
print("ok:", res.get("ok"), " charge:", res.get("charge"), " work_dir:", res.get("work_dir"))
PY
BASE="$(cat "$WORKDIR_FILE")"; rm -f "$WORKDIR_FILE"
[ -n "$BASE" ] && [ -f "$BASE/water/ensemble.xyz" ] && [ -f "$BASE/hexane/ensemble.xyz" ] \
    || { echo "ERROR: CREST produced no water+hexane ensemble for $NAME" >&2; exit 1; }
echo "  CREST work dir: $BASE"

# 2) CPCM-X dG_transfer (both legs), passing the molecule's charge
python scripts/free_energy_calculator.py --method cpcmx --ewin 8 --ref water --charge "$CHG" --jobs "$JOBS" \
    --leg "water=$BASE/water/ensemble.xyz" \
    --leg "hexane=$BASE/hexane/ensemble.xyz" \
    --out "results/free_energy/fe_nonhit_${NAME}.csv"

echo "===== Done nonhit[$idx] $NAME | $(date) ====="
