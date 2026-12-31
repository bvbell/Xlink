#!/bin/bash
#SBATCH --job-name=rescore_i1
#SBATCH --time=03:00:00
#SBATCH --mem=8G
#SBATCH --cpus-per-task=1
#SBATCH --partition=normal,possu,owners
#SBATCH --requeue
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/logs/rescore_geom_test_%j.out
#
# `owners` is preemptible. This job is a single pass that writes rescore.csv only at the end, so a
# requeue simply redoes the ~72 min from the start -- no partial output to clean up.
#
# Run the FULL production gate over a geometry-test build tree and write rescore.csv -- the
# selection source relax_rescore.py --plan reads. The 2026-11-06 run of this did the 20261030
# tree by hand from a login shell; it is a job now because the i1 tree is 8400 structures.
#
# Runtime, MEASURED on 2026-12-16: one 1050-structure cell (apj_i1/short/omega) took 8m59s on one
# core, so the 8-cell i1 tree is ~72 min. The 3 h limit is deliberate headroom; it is pure Python
# (validate.check + a superposition per structure), single-threaded, ~1 GB.
#
# GEOM_TEST must be a tree of <target>__<scaffold>__<arm>__<tag> dirs. For an i1 target the
# enumeration has to be swept (variants.sweep_seeds()), not the TURN_SEEDS grid -- see
# variant_index(). Without that every i1 variant dir misses the index and the run writes 0 rows.
set -uo pipefail

ml purge

CYC=/scratch/users/bvbell/xlink/cyclize
GEOM_TEST=${GEOM_TEST:-$CYC/runs/2-builds/2026-11-13_i1-sweep}
WORK=${WORK:-$CYC/runs/$(date +%Y%m%d)_rescore_i1_$SLURM_JOB_ID}
mkdir -p "$WORK" "$CYC/logs"
cd "$CYC"

cat > "$WORK/PROVENANCE" <<EOF
stage:  full-production-gate rescore of a geometry-test tree
job:    $SLURM_JOB_ID
in:     $GEOM_TEST
cmd:    python3 scripts/rescore_geom_test.py --geom-test $GEOM_TEST --out $WORK
out:    rescore.csv -- the SELECTION SOURCE for the relax run that follows
note:   the i1 cohort needed a fix to variant_index() to be scored at all: it sweeps i+1 instead
        of using TURN_SEEDS, so before 2026-12-16 every i1 variant dir was skipped as "not in the
        enumeration". The in-tree result.csv files are the BUILD's intrinsic gates only; they
        carry no motif drift, no receptor clash and no \`reasons\`, so they cannot drive --plan.
status: IN PROGRESS
next:   relax_rescore.py --plan --rescore $WORK/rescore.csv --geom-test $GEOM_TEST --out <new dir>
EOF

echo "=== rescore $GEOM_TEST -> $WORK on $(hostname) $(date) ==="
python3 "$CYC/scripts/rescore_geom_test.py" --geom-test "$GEOM_TEST" --out "$WORK"
echo "=== exit $? $(date) ==="
