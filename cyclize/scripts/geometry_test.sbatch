#!/bin/bash
#SBATCH --job-name=geom_test
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-23
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/logs/geom_test_%A_%a.out
#
# Small test: does relaxing the input, and/or pinning omega trans, produce chemically valid
# macrocycles? Run this BEFORE any production rebuild.
#
# Background (2026-10-30): all 311 designs in the first set were invalid. Three defects:
#   1. closure carbonyl O misplaced in 57% of amides (O...N down to 0.14 A, ideal 2.25)
#   2. 47% of bonds flanking the closure >30 deg from planar, 50% non-proline cis
#   3. uOR motif residues 102-107 are D-amino acids in the input, rebuilt L by Rosetta on read
# Cause of 1 and 2: GenKIC with CA pivots solves phi/psi at the pivots and leaves omega FREE
# (variants.TARGET_LOOP says so), and PeptideCyclizeMover constrains only the closure bond.
#
# Conditions, 2 targets x 2 scaffolds x 3 arms x 2 route groups = 24 tasks:
#   base   relaxed input, omega unconstrained      -- control; should reproduce the failure
#   omega  relaxed input, omega_trans=True         -- the fix under test
#   loop7  omega_trans=True, target_loop=7         -- extends the sampled loop by releasing two
#                                                     more COLD terminal motif residues. Still
#                                                     adds only 2 residues to the motif; released
#                                                     residues keep their identity (no design).
#
# Both closure chemistries are tested. The disulfide routes are independently broken in the
# archived set -- ssapp S-S distance median 2.28 A against an ideal 2.05 and as high as 5.82 A
# (not a bond at all), with |chi3| outside the 60-120 deg gauche window in 43 of 74; the one
# ssmut structure is 1.70 A at chi3 164 deg. omega_trans pins peptide bonds and deliberately
# skips the S-S, so for these routes it fixes the FLANKING bonds while ForceDisulfides +
# FastRelax govern the bond itself.
#
# Success, route-aware. Every threshold below is READ FROM cyclize.validate, not restated here --
# do not copy a number into this comment or into run_geometry_test.py. The script used to carry its
# own copies and had drifted from production in five places (see run_geometry_test.geometry), which
# is why the yields it reported before 2026-11-06 do not reconcile with validate.py's.
#   amide  closure O...N within validate.CLOSURE_ON          (2.05-2.45 A, ideal 2.25)
#   ss     S-S within validate.SS_DIST                       (1.90-2.20 A, ideal 2.05)
#          and |CB-SG-SG-CB| within validate.SS_CHI3          (60-120 deg gauche)
#   both   zero cis peptide bonds AT ALL (not merely non-proline), every bond within
#          validate.OMEGA_TOL of planar, intra-peptide contact at or above validate.INTRA_MIN
#          (nonpolar) and validate.INTRA_MIN_POLAR (N/O pairs, which may hydrogen bond), and no
#          unexpected D residue outside the added positions.
#
# NOTE on the ss routes: the ring closes through the S-S, so there is NO peptide bond between the
# last and first residue. Walking it as if there were inflated the ss omega_max_dev median from
# 15.1 to 43.0 deg and cut cis==0 from 1355/1950 to 339/1950, which is the whole of the
# "disulfide routes are still broken" conclusion. They are not.
#
# SECOND RUN, 2026-10-30. The first (array 50344068, nstruct 5) is preserved at
# runs/2-builds/2026-10-30_pre-fix-baseline/ -- do not delete it, it is the pre-fix baseline. It returned
# 0 valid of 285, but the arms separated as predicted (apj/short amide, base -> omega: omega_max_dev
# median 48.9 -> 17.9 deg, closure O...N 1.66 -> 2.19 A). Two things hid that, both now fixed:
#
#   1. PeptideStubMover builds appended bonds at omega = 0 (cis) and never sets it. The bond joining
#      the motif to the first appended residue is the GenKIC loop's ANCHOR junction, outside the
#      chain being closed, so omega_trans cannot reach it and apply_set_dihedral hard-asserts if you
#      try. It measured 0.000 +/- 0.04 deg in 270 of 270 structures that append anything -- amide AND
#      ssapp, only ssmut escapes. Fixed by a SetTorsion in build.py, applied in EVERY arm including
#      `base`, because it is a build defect and not a sampling choice. See ../README.md,
#      "The anchor junction".
#   2. The intra-peptide clash gate was atom-type blind and rejected the native motif (2.76-2.81 A
#      against a 3.0 A threshold; the contacts were hydrogen bonds). It now skips donor/acceptor
#      pairs, which puts the natives at 3.05-3.26 A.
#
# nstruct is 5 -> 50 because the point of this run is to MEASURE YIELD, which the first run could
# not do (15 structures per task, and 0 of them valid). 150 structures per task also takes each task
# from ~40 s to ~7 min, which is the right side of the "aggregate short work" scheduler etiquette.
set -uo pipefail

ml purge
ml biology rosetta/3.14

CYC=/scratch/users/bvbell/xlink/cyclize
# Override with --export=WORK=... ; run outputs live in runs/, never in scripts/ (code only).
WORK=${WORK:-$CYC/runs/2-builds/2026-10-30_main-cohort}
mkdir -p "$WORK" "$CYC/logs"
cd "$CYC"

ARMS=(base omega loop7)
TARGETS=(apj uor)
SCAFFOLDS=(short medium)
ROUTES=(amide ssapp,ssmut)

ai=$(( SLURM_ARRAY_TASK_ID % 3 ))
ti=$(( (SLURM_ARRAY_TASK_ID / 3) % 2 ))
si=$(( (SLURM_ARRAY_TASK_ID / 6) % 2 ))
ri=$(( SLURM_ARRAY_TASK_ID / 12 ))
ARM=${ARMS[$ai]}; TGT=${TARGETS[$ti]}; SCAF=${SCAFFOLDS[$si]}; RTE=${ROUTES[$ri]}

echo "=== $TGT $SCAF arm=$ARM routes=$RTE on $(hostname) $(date) ==="
python3 "$CYC/scripts/run_geometry_test.py" \
    --target "$TGT" --scaffold "$SCAF" --arm "$ARM" --routes "$RTE" \
    --nstruct 50 --out "$WORK"
echo "=== exit $? $(date) ==="
