#!/bin/bash
#SBATCH --job-name=geom_test_i1
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-7
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/logs/geom_test_i1_%A_%a.out
#
# Rebuild the i+1 turn sweep through the FIXED pipeline, so it can finally be compared with the
# main cohort on equal terms.
#
# WHY THIS EXISTS. apj_i1/ and uor_i1/ hold a 126-variant sweep that was never part of the
# 2026-10-30 rebuild: run_geometry_test.RELAXED had only apj and uor, so every downstream artifact
# inherited that and two of the four target directories silently fell out of the chain. They matter
# -- STATUS.md records the best interface score in the project as apj_i1 short__amide__DGLU-GLY at
# -27.0 REU -- and the designs on disk are dated 2026-10-29, i.e. BEFORE the anchor-junction
# SetTorsion fix and omega_trans, so they are part of the 0-of-311 void set.
#
# REBUILD, DO NOT RESCORE. Relaxing the archived i1 structures would not make them comparable:
# they come from a different builder (the anchor junction was cis in 270 of 270 structures that
# append anything), a relax cannot undo a cis junction or a loop folded into the receptor, and the
# 431-structure cohort was gated on placement-independent criteria before being relaxed while the
# archived set never was. Scoring the two together would compare `broken-build + ungated` against
# `fixed-build + gated` and read the protocol difference as a design difference.
#
# WHAT IT COSTS, AND WHY IT IS CHEAP. The i1 targets share apj/uor's relaxed inputs exactly --
# apj_i1/cyclize.json is byte-identical to apj's apart from title, `routes` and `redesign_i1`, same
# complex and same scaffolds -- so steps 1 and 2 of the rebuild chain (relax inputs, re-excise
# motifs) are ALREADY DONE and are not repeated here. Only the enumeration differs.
#
# TASK LAYOUT: 2 targets x 2 scaffolds x 2 arms = 8 tasks, one per cell, each building all 21
# swept identities at nstruct 50 = 1050 structures. Measured on the parent run (array 50395153),
# GenKIC builds these 8-mers at roughly 1 s/structure -- 150-structure tasks there ran 1.5-3 min --
# so a cell lands in ~20 min. That is deliberately one task per cell rather than one per seed
# group: 21 three-seed tasks would each run ~3 min, and Slurm etiquette is to aggregate work into
# jobs of at least 10 minutes rather than flood the scheduler with short ones.
#
# ARMS: omega and loop7, matching the arms actually present in the 431-structure cohort. `base` is
# omitted -- it is the omega_trans-off control, it yielded 1-2 of 600 in the parent run, and
# repeating it on i1 would buy nothing the parent has not already established.
#
# ROUTES: amide only, which is not a choice made here but a property of the sweep -- sweeping i+1
# is the only redesign the closure chemistry allows without disturbing the turn, so the disulfide
# routes (which add only cysteines) are untouched by it and `routes: ["amide"]` is set in both i1
# configs.
#
# uor_i1 IS INCLUDED, at the user's request (2026-11-13), but read its output with defect B in
# mind: the relaxed uOR scaffolds still carry D-PHE106, relaxing does not repair it, and it
# propagated into 98% of uOR designs last time. uOR numbers stay uninterpretable until it is fixed.
#
# NEXT: rescore_geom_test.py over this tree, then relax_rescore.py --plan/--chunk against the
# resulting selection. relax_rescore.context() already threads sweep_seeds() for i1 targets, so the
# plans it looks up match the plans these structures were built from.
set -uo pipefail

ml purge
ml biology rosetta/3.14

CYC=/scratch/users/bvbell/xlink/cyclize
# Run outputs live in $CYC/runs/, never in scripts/. A new run goes to a NEW directory.
WORK=${WORK:-$CYC/runs/2-builds/2026-11-13_i1-sweep}
mkdir -p "$WORK" "$CYC/logs"
cd "$CYC"

ARMS=(omega loop7)
TARGETS=(apj_i1 uor_i1)
SCAFFOLDS=(short medium)

ai=$(( SLURM_ARRAY_TASK_ID % 2 ))
ti=$(( (SLURM_ARRAY_TASK_ID / 2) % 2 ))
si=$(( (SLURM_ARRAY_TASK_ID / 4) % 2 ))
ARM=${ARMS[$ai]}; TGT=${TARGETS[$ti]}; SCAF=${SCAFFOLDS[$si]}

# Derive the seed list from variants.sweep_seeds() rather than hardcoding 21 identities here.
# run_geometry_test.py REQUIRES --seeds for an i1 target precisely because its old default
# (DPRO-GLY,ASN-GLY,GLY-GLY) shares ASN-GLY with the sweep: a forgotten flag would have built 1
# variant of 21 and exited 0. Hardcoding the list would reintroduce the same failure one step
# later, as a silent drift between this file and the enumeration it is meant to mirror.
SEEDS=$(python3 -c "import sys; sys.path.insert(0, '$CYC'); from cyclize import variants; \
print(','.join('%s-%s' % (a, b) for a, b, _, _ in variants.sweep_seeds()))")
NSEEDS=$(awk -F, '{print NF}' <<< "$SEEDS")
if [ -z "$SEEDS" ] || [ "$NSEEDS" -lt 2 ]; then
    echo "sweep_seeds() returned '$SEEDS' -- refusing to run a sweep of $NSEEDS identities" >&2
    exit 1
fi

echo "=== $TGT $SCAF arm=$ARM routes=amide seeds=$NSEEDS on $(hostname) $(date) ==="
python3 "$CYC/scripts/run_geometry_test.py" \
    --target "$TGT" --scaffold "$SCAF" --arm "$ARM" --routes amide \
    --seeds "$SEEDS" --max-variants "$NSEEDS" \
    --nstruct 50 --out "$WORK"
echo "=== exit $? $(date) ==="
