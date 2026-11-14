#!/bin/bash
#SBATCH --job-name=apjmed_diag
#SBATCH --time=00:30:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/scripts/repro_apjmed/diag_%j.out
set -uo pipefail

ml purge
ml biology rosetta/3.14

D=/scratch/users/bvbell/xlink/cyclize/scripts/repro_apjmed
PDB=/scratch/users/bvbell/xlink/apj_scaffolds_relaxed/medium.pdb

for t in nobump many nobump_many noperturb_many glygly_many; do
    mkdir -p "$D/diag_$t"; cd "$D/diag_$t"
    echo "######## $t ########"
    /usr/bin/time -f "wall %e s" rosetta_scripts.default.linuxgccrelease \
        -parser:protocol "$D/xml/$t.xml" -s "$PDB" -nstruct 1 \
        -out:path:pdb "$D/diag_$t" -out:file:scorefile "$D/diag_$t/score.sc" \
        -overwrite -score:symmetric_gly_tables -write_all_connect_info \
        -in:detect_disulf false -ignore_unrecognized_res \
        -ignore_zero_occupancy false > "$D/diag_$t/rosetta.log" 2>&1
    echo "exit=$?"
    grep -E "Closure unsuccessful|reported success|reported failure|jobs attempted|wall " "$D/diag_$t/rosetta.log" | tail -6
    echo
done
echo "=== DONE ==="
