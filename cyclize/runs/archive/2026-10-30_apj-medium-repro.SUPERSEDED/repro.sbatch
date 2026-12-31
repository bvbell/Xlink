#!/bin/bash
#SBATCH --job-name=apjmed_repro
#SBATCH --time=00:20:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/scripts/repro_apjmed/repro_%j.out
set -uo pipefail

ml purge
ml biology rosetta/3.14

D=/scratch/users/bvbell/xlink/cyclize/scripts/repro_apjmed
GT=/scratch/users/bvbell/xlink/cyclize/scripts/geom_test

run () {   # $1 = tag, $2 = xml, $3 = input pdb
    mkdir -p "$D/$1"
    cd "$D/$1"
    echo "######## $1 ########"
    rosetta_scripts.default.linuxgccrelease \
        -parser:protocol "$2" -s "$3" -nstruct 1 \
        -out:path:pdb "$D/$1" -out:file:scorefile "$D/$1/score.sc" \
        -overwrite -score:symmetric_gly_tables -write_all_connect_info \
        -in:detect_disulf false -ignore_unrecognized_res \
        -ignore_zero_occupancy false > "$D/$1/rosetta.log" 2>&1
    echo "exit=$?"
    grep -nE "ERROR|Error|error|Exception|caught|FAIL|Fail|WARNING" "$D/$1/rosetta.log" | head -40
    echo "---- tail ----"
    tail -40 "$D/$1/rosetta.log"
    echo
}

run apj_medium_amide \
    "$GT/apj__medium__base__amide/medium__amide__DPRO-GLY/build.xml" \
    /scratch/users/bvbell/xlink/apj_scaffolds_relaxed/medium.pdb

run uor_medium_amide \
    "$GT/uor__medium__base__amide/medium__amide__DPRO-GLY/build.xml" \
    /scratch/users/bvbell/xlink/uOR_scaffolds_relaxed/medium.pdb

run apj_short_amide \
    "$GT/apj__short__base__amide/short__amide__DPRO-GLY/build.xml" \
    /scratch/users/bvbell/xlink/apj_scaffolds_relaxed/short.pdb

run apj_medium_ssapp \
    "$GT/apj__medium__base__ss/medium__ssapp__CYD-CYD/build.xml" \
    /scratch/users/bvbell/xlink/apj_scaffolds_relaxed/medium.pdb

echo "=== DONE ==="
