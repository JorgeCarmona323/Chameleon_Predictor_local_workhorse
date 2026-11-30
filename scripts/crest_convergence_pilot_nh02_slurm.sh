#!/bin/bash
#SBATCH --job-name=crest_conv_pilot_nh02
#SBATCH --output=results/slurm_logs/%x_%A_%a.out
#SBATCH --error=results/slurm_logs/%x_%A_%a.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=32G
#SBATCH --partition=all
#SBATCH --array=0-1
# (no #SBATCH --time -- never cap walltime on this cluster.)
#
# CONVERGENCE PILOT (2026-11-25): is NH-02's ddPSA=73.5 A^2 (water 147.7 -> hexane 74.2,
# the largest/most extreme in the 10-non-hit screen batch, yet NH-02 failed the real
# primary permeation screen) a converged, reproducible signal, or a stage-1 CREST/MTD
# sampling artifact (single starting geometry -> single basin discovered)?
#
# Two arms, same SMILES/charge as the original run
# (results/conformers/2026_11_18_10cyclicpeptides/NH-02 = "replicate A", untouched):
#
#   task 0 = REPLICATE B: identical default single-seed protocol, independent CREST
#            reseed. A vs B disagreement = plain MTD stochastic noise, protocol unchanged.
#   task 1 = UPDATED STAGE 1: seed_mode="multi" (top_k=3 distinct low-energy xTB-optimized
#            starting geometries per leg, merged + CREGEN-deduplicated -- see
#            run_crest_multiseed in crest_engine_converge_v1.py) + strict_topo=True (restores
#            CREST's own topology-consistency check, dropped by default only for the
#            diazirine case). Tests whether a single starting basin was the limiting factor.
#
# Both arms score CPCM-X dG_transfer (water/hexane) same as production, so results compare
# directly against the existing fe_nonhit_NH-02.csv (replicate A).
#
# This is a one-off pilot on ONE molecule, run through a SEPARATE module
# (scripts/crest_engine_converge_v1.py, a fork of crest_engine.py) so production
# crest_engine.py and every other queued/running job (e.g. NH-11..20) are untouched.

set -uo pipefail
cd "$HOME/Chameleon_Predictor"
mkdir -p results/slurm_logs results/runs results/free_energy/2026_11_25_nh02_convergence_pilot
source scripts/env.sh
export OMP_NUM_THREADS=1
JOBS="${SLURM_CPUS_PER_TASK:-20}"

NAME="NH-02"
CHG=0
SMILES="C#CCCC(=O)N[C@H]1CSCc2ccccc2CSC[C@@H](C(N)=O)NC(=O)[C@H](CC(C)C)NC(=O)[C@H](Cc2ccccc2)N(C)C(=O)[C@@H]2CCCN2C(=O)CNC1=O"
OUTDIR="results/runs/2026_11_25_nh02_convergence_pilot"
FE_DIR="results/free_energy/2026_11_25_nh02_convergence_pilot"

idx="${SLURM_ARRAY_TASK_ID:?run as: sbatch --array=0-1 scripts/crest_convergence_pilot_nh02_slurm.sh}"

if [ "$idx" = "0" ]; then
    ARM="replicate_B"
    SEED_MODE="single"; TOP_K=1; STRICT_TOPO="False"
elif [ "$idx" = "1" ]; then
    ARM="updated_stage1"
    SEED_MODE="multi"; TOP_K=3; STRICT_TOPO="True"
else
    echo "ERROR: task $idx not in {0,1}" >&2; exit 1
fi

echo "===== NH-02 convergence pilot: arm=$ARM (seed_mode=$SEED_MODE top_k=$TOP_K strict_topo=$STRICT_TOPO) | $(date) ====="

WORKDIR_FILE="$(mktemp)"
python - "$JOBS" "$NAME" "$CHG" "$SMILES" "$OUTDIR" "$ARM" "$SEED_MODE" "$TOP_K" "$STRICT_TOPO" "$WORKDIR_FILE" <<'PY'
import sys
sys.path.insert(0, "scripts")
import crest_engine_converge_v1 as ce
ce.GFN_METHOD = "2"
jobs, name, chg, smiles, outdir, arm, seed_mode, top_k, strict_topo, wf = sys.argv[1:11]
res = ce.generate_conformers(
    smiles, name=f"{name}_{arm}", outdir=outdir,
    solvent_pairs=[("water", "water"), ("hexane", "hexane")],
    charge=int(chg), n_threads=int(jobs),
    seed_mode=seed_mode, top_k=int(top_k), strict_topo=(strict_topo == "True"),
)
open(wf, "w").write(str(res.get("work_dir", "") or ""))
print("ok:", res.get("ok"), " charge:", res.get("charge"), " work_dir:", res.get("work_dir"))
PY
BASE="$(cat "$WORKDIR_FILE")"; rm -f "$WORKDIR_FILE"
[ -n "$BASE" ] && [ -f "$BASE/water/ensemble.xyz" ] && [ -f "$BASE/hexane/ensemble.xyz" ] \
    || { echo "ERROR: CREST produced no water+hexane ensemble for arm=$ARM" >&2; exit 1; }
echo "  CREST work dir: $BASE"

python scripts/free_energy_calculator.py --method cpcmx --ewin 8 --ref water --charge "$CHG" --jobs "$JOBS" \
    --leg "water=$BASE/water/ensemble.xyz" \
    --leg "hexane=$BASE/hexane/ensemble.xyz" \
    --out "$FE_DIR/fe_nh02_${ARM}.csv"

echo "===== Done arm=$ARM | $(date) ====="
