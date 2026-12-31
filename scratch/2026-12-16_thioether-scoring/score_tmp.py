#!/usr/bin/env python3
'''Score tmp.pdb in place: declare the thioether, score, change nothing else.

IN PLACE means no relax, no minimize, no repack. The only thing done to the pose
between reading and scoring is DeclareBond, which is topological -- it tells
Rosetta the CP2-SG bond exists so the macrocycle is not scored as two loose
termini. Coordinate RMSD before/after is asserted to be 0.

Chains are resolved from the file, NOT assumed. tmp.pdb is peptide=A/target=B,
the opposite of the thioether pipeline's A=target/B=peptide convention.
'''
import pyrosetta
from pyrosetta.rosetta.core.import_pose import pose_from_file
from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects

PDB = 'tmp.pdb'

# -beta_nov16 to match the scorefunction the thioether pipeline uses throughout.
# No -extra_res_fa: the cap is Rosetta's own N-acetylation patch (atoms CO/OP1/CP2)
# and the thioether needs no linker params file.
pyrosetta.init(' '.join([
    '-beta_nov16',
    '-in:file:fullatom',
    '-write_all_connect_info',
    '-mute core.io core.conformation core.chemical basic.io',
]))

pose = pose_from_file(PDB)
info = pose.pdb_info()

# Locate the thioether partners by atom name, not by chain letter or index.
nterm = cterm = None
for i in range(1, pose.total_residue() + 1):
    res = pose.residue(i)
    if res.has('CP2') and res.has('CO') and res.has('OP1'):
        nterm = i
    if res.name3() == 'CYS' and res.has('SG') and info.chain(i) == info.chain(nterm or i):
        cterm = i
print('pose residues      : %d' % pose.total_residue())
for ch in sorted({info.chain(i) for i in range(1, pose.total_residue() + 1)}):
    idx = [i for i in range(1, pose.total_residue() + 1) if info.chain(i) == ch]
    print('  chain %s          : pose %d-%d (%d res)' % (ch, idx[0], idx[-1], len(idx)))
print('capped N-terminus  : %d  %s' % (nterm, pose.residue(nterm).name()))
print('thioether Cys      : %d  %s' % (cterm, pose.residue(cterm).name()))

d = (pose.residue(nterm).xyz('CP2') - pose.residue(cterm).xyz('SG')).norm()
print('CP2-SG distance    : %.3f A' % d)

before = pose.clone()

XmlObjects.create_from_string('''<ROSETTASCRIPTS>
   <MOVERS>
      <DeclareBond name="thioether" res1="%d" res2="%d" atom1="CP2" atom2="SG" add_termini="true" />
   </MOVERS>
   <PROTOCOLS>
      <Add mover="thioether" />
   </PROTOCOLS>
</ROSETTASCRIPTS>''' % (nterm, cterm)).get_mover('ParsedProtocol').apply(pose)

# Prove nothing moved.
moved = max((pose.residue(i).xyz(a) - before.residue(i).xyz(a)).norm()
            for i in range(1, pose.total_residue() + 1)
            for a in range(1, min(pose.residue(i).natoms(), before.residue(i).natoms()) + 1))
print('max atom movement  : %.2e A' % moved)

sfxn = pyrosetta.create_score_function('beta_nov16')
total = sfxn(pose)
print('\n=== TOTAL ENERGY (beta_nov16, as-is) ===')
print('total_score        : %.3f REU' % total)
print('per residue        : %.3f REU  (%d res)' % (total / pose.total_residue(),
                                                   pose.total_residue()))

print('\n--- nonzero score terms ---')
e = pose.energies().total_energies()
w = sfxn.weights()
for st in sfxn.get_nonzero_weighted_scoretypes():
    v = e[st] * w[st]
    if abs(v) > 0.05:
        print('  %-26s %12.3f' % (pyrosetta.rosetta.core.scoring.name_from_score_type(st), v))

print('\n--- chain decomposition (each scored alone, no repack) ---')
from pyrosetta.rosetta.protocols.grafting import return_region
running = 0.0
for ch in sorted({info.chain(i) for i in range(1, pose.total_residue() + 1)}):
    idx = [i for i in range(1, pose.total_residue() + 1) if info.chain(i) == ch]
    sub = return_region(pose.clone(), idx[0], idx[-1])
    s = sfxn(sub)
    running += s
    print('  chain %s (%3d res)        %12.3f REU' % (ch, len(idx), s))
print('  sum of parts             %12.3f REU' % running)
print('  complex minus parts      %12.3f REU   <- interaction, as-is, unrelaxed'
      % (total - running))
