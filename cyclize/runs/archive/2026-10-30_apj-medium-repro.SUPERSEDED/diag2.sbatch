#!/bin/bash
#SBATCH --job-name=apjmed_diag2
#SBATCH --time=00:25:00
#SBATCH --mem=4G
#SBATCH --cpus-per-task=1
#SBATCH --output=/scratch/users/bvbell/xlink/cyclize/scripts/repro_apjmed/diag2_%j.out
set -uo pipefail
ml purge
ml biology rosetta/3.14
D=/scratch/users/bvbell/xlink/cyclize/scripts/repro_apjmed
APJ=/scratch/users/bvbell/xlink/apj_scaffolds_relaxed/medium.pdb
UOR=/scratch/users/bvbell/xlink/uOR_scaffolds_relaxed/medium.pdb
EXE=rosetta_scripts.default.linuxgccrelease
FLAGS="-overwrite -score:symmetric_gly_tables -write_all_connect_info -in:detect_disulf false -ignore_unrecognized_res -ignore_zero_occupancy false"

echo "######## A. debug bump reasons (apj medium, 30 attempts) ########"
mkdir -p $D/dbg; cd $D/dbg
$EXE -parser:protocol $D/xml/dbg.xml -s $APJ -nstruct 1 -out:path:pdb $D/dbg \
  -out:file:scorefile $D/dbg/score.sc $FLAGS \
  -out:level 400 -mute all -unmute protocols.generalized_kinematic_closure.filter.GeneralizedKICfilter \
  > $D/dbg/rosetta.log 2>&1
echo "exit=$?"
sed 's/^.*GeneralizedKICfilter[^ ]*//' $D/dbg/rosetta.log | sort | uniq -c | sort -rn | head

echo "######## B. raw genkic solutions apj medium, NO bump, NO relax (nstruct 10) ########"
mkdir -p $D/raw_apj; cd $D/raw_apj
$EXE -parser:protocol $D/xml/raw_nobump.xml -s $APJ -nstruct 10 -out:path:pdb $D/raw_apj \
  -out:file:scorefile $D/raw_apj/score.sc $FLAGS > $D/raw_apj/rosetta.log 2>&1
echo "exit=$? pdbs=$(ls $D/raw_apj/*.pdb 2>/dev/null | wc -l)"

echo "######## C. raw genkic solutions uor medium, WITH bump, NO relax (nstruct 10) ########"
mkdir -p $D/raw_uor; cd $D/raw_uor
$EXE -parser:protocol $D/xml/raw_uor_bump.xml -s $UOR -nstruct 10 -out:path:pdb $D/raw_uor \
  -out:file:scorefile $D/raw_uor/score.sc $FLAGS > $D/raw_uor/rosetta.log 2>&1
echo "exit=$? pdbs=$(ls $D/raw_uor/*.pdb 2>/dev/null | wc -l)"

for t in fix_balanced fix_cside; do
    echo "######## FIX TEST $t (apj medium, bump check ON, nstruct 5) ########"
    mkdir -p $D/$t; cd $D/$t
    $EXE -parser:protocol $D/xml/$t.xml -s $APJ -nstruct 5 -out:path:pdb $D/$t \
      -out:file:scorefile $D/$t/score.sc $FLAGS > $D/$t/rosetta.log 2>&1
    echo "exit=$? pdbs=$(ls $D/$t/*.pdb 2>/dev/null | wc -l)"
    grep -cE "Closure unsuccessful" $D/$t/rosetta.log || true
done
echo "=== DONE ==="
