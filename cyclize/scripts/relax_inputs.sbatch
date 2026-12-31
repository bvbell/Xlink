#!/bin/bash
#SBATCH --job-name=relax_inputs
#SBATCH --time=02:00:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --array=0-19
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/logs/relax_inputs_%A_%a.out
#
# Relax both input complexes so the motifs can be re-excised from a self-consistent pose.
#
# Why (2026-10-30): the whole design set was invalidated by geometry defects, and two of them
# originate upstream of GenKIC:
#   * uOR nanobody residues 102-107 are D-amino acids in uor_complex.pdb, labelled with standard
#     L three-letter codes. Rosetta assigns L types on read and rebuilds CB from ideal L geometry,
#     so every design is built L and then superimposed back onto D coordinates -- CB lands 2.0-2.7 A
#     off and the sidechain points into the receptor. Relaxing the input and re-excising the motif
#     from the SAME relaxed pose makes the motif source and the alignment target consistent, which
#     removes the mismatch by construction.
#   * apj's input is clean on chirality but still benefits from being the same object the designs
#     are later aligned to.
#
# NOTE the uOR caveat: this does not recover the experimental conformation. Rosetta's L rebuild
# moves uOR motif sidechain tips up to 6.7 A (Arg107) and 6.65 A (Phe104). The result is
# self-consistent but its relationship to the J126 density is unverified. apj has no such caveat.
#
# 10 decoys per target; pick the lowest-scoring decoy that holds the motif in place.
#
# ONE DECOY PER ARRAY TASK (changed 2026-10-30). The first submission (50318433) ran nstruct 10
# serially in two tasks against a 3 h wall. Measured rate was ~18 min/decoy on uor and ~32 min on
# apj, so apj needed ~5 h 20 m and would have been killed at ~6 decoys. Fanning the decoys out
# across the array makes the whole step finish in one decoy's wall time instead of ten, and
# removes the timeout entirely. Each task writes its own suffixed PDB and its own scorefile;
# reexcise_motifs.py globs `relax*.sc` and merges them.
set -uo pipefail

ml purge
ml biology rosetta/3.14

CYC=/scratch/users/bvbell/xlink/cyclize
ROOT=/scratch/users/bvbell/xlink
WORK=${WORK:-$CYC/runs/1-inputs/2026-10-30_relaxed-complexes-and-scaffolds}
mkdir -p "$WORK" "$CYC/logs"

TARGETS=("apj $ROOT/apj_complex.pdb" "uor $ROOT/uor_complex.pdb")
TI=$(( SLURM_ARRAY_TASK_ID % 2 ))     # which target
DI=$(( SLURM_ARRAY_TASK_ID / 2 ))     # which decoy of that target
read -r NAME PDB <<< "${TARGETS[$TI]}"

OUT=$WORK/$NAME
mkdir -p "$OUT"

# CA coordinate restraints at sd 0.5 A keep the fold and the interface where they are; the point is
# to regularise local geometry (and, for uOR, to let Rosetta's L rebuild settle), not to redock.
cat > "$OUT/relax.xml" <<'EOF'
<ROSETTASCRIPTS>
  <SCOREFXNS>
    <ScoreFunction name="sfxn" weights="ref2015"/>
    <ScoreFunction name="sfxn_cst" weights="ref2015">
      <Reweight scoretype="coordinate_constraint" weight="1.0"/>
    </ScoreFunction>
  </SCOREFXNS>
  <MOVERS>
    <VirtualRoot name="vroot" removable="true"/>
    <AddConstraints name="addcst">
      <CoordinateConstraintGenerator name="coordgen" sd="0.5" ca_only="true"/>
    </AddConstraints>
    <FastRelax name="relax" scorefxn="sfxn_cst" repeats="3"/>
    <RemoveConstraints name="rmcst" constraint_generators="coordgen"/>
  </MOVERS>
  <PROTOCOLS>
    <Add mover="vroot"/>
    <Add mover="addcst"/>
    <Add mover="relax"/>
    <Add mover="rmcst"/>
  </PROTOCOLS>
  <OUTPUT scorefxn="sfxn"/>
</ROSETTASCRIPTS>
EOF

echo "=== $NAME relax decoy $DI starting on $(hostname) $(date) ==="
cd "$OUT"
# Distinct suffix and scorefile per task so the 10 tasks of a target never collide, and an
# explicit seed so a decoy can be reproduced from its index alone.
rosetta_scripts.default.linuxgccrelease \
  -parser:protocol relax.xml \
  -s "$PDB" \
  -nstruct 1 \
  -out:suffix "_d$DI" \
  -out:path:pdb "$OUT" \
  -out:file:scorefile "$OUT/relax_d$DI.sc" \
  -constant_seed -jran $(( 7000 + SLURM_ARRAY_TASK_ID )) \
  -overwrite \
  -ignore_unrecognized_res \
  -ex1 -ex2
echo "=== $NAME decoy $DI exit $? $(date) ==="
