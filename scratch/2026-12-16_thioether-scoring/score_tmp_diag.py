#!/usr/bin/env python3
'''Does DeclareBond actually perturb the pose, and is it even needed here?

Three scores of the same file:
  as_read     -- straight from the PDB, no mover at all
  declared    -- after DeclareBond CP2-SG (what the pipeline's final step does)
  declared_nt -- DeclareBond with add_termini="false"
Atoms are compared BY NAME, not by index: DeclareBond changes variant types,
which renumbers atoms, so an index-wise comparison is meaningless.
'''
import pyrosetta
from pyrosetta.rosetta.core.import_pose import pose_from_file
from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects

pyrosetta.init(' '.join([
    '-beta_nov16', '-in:file:fullatom', '-write_all_connect_info',
    '-mute all',
]))
sfxn = pyrosetta.create_score_function('beta_nov16')


def load():
    return pose_from_file('tmp.pdb')


def named_xyz(pose):
    out = {}
    for i in range(1, pose.total_residue() + 1):
        r = pose.residue(i)
        for a in range(1, r.natoms() + 1):
            out[(i, r.atom_name(a).strip())] = r.xyz(a)
    return out


def declare(pose, add_termini):
    XmlObjects.create_from_string(
        '<ROSETTASCRIPTS><MOVERS>'
        '<DeclareBond name="t" res1="1" res2="12" atom1="CP2" atom2="SG" add_termini="%s" />'
        '</MOVERS><PROTOCOLS><Add mover="t"/></PROTOCOLS></ROSETTASCRIPTS>'
        % ('true' if add_termini else 'false')
    ).get_mover('ParsedProtocol').apply(pose)
    return pose


base = load()
ref = named_xyz(base)
print('as read            : res1 %s' % base.residue(1).name())
print('                     res12 %s' % base.residue(12).name())
print('  is CP2 already bonded to SG? ', end='')
conn = [(base.residue(1).connected_residue_at_resconn(j))
        for j in range(1, base.residue(1).n_possible_residue_connections() + 1)]
print('residue 1 connections -> %s' % conn)
print('as_read total      : %.3f REU' % sfxn(base))

for add_term in (True, False):
    p = declare(load(), add_term)
    cur = named_xyz(p)
    shared = set(ref) & set(cur)
    moves = sorted((((cur[k] - ref[k]).norm()), k) for k in shared)
    big = [m for m in moves if m[0] > 0.01]
    heavy = [m for m in big if not m[1][1].startswith('H') and m[1][1] not in ('1H', '2H', '3H')]
    print('\nDeclareBond add_termini=%s' % add_term)
    print('  total            : %.3f REU' % sfxn(p))
    print('  atoms in common  : %d of %d / %d' % (len(shared), len(ref), len(cur)))
    print('  atoms only before: %s' % sorted(set(ref) - set(cur))[:8])
    print('  atoms only after : %s' % sorted(set(cur) - set(ref))[:8])
    print('  moved >0.01 A    : %d  (%d of them heavy atoms)' % (len(big), len(heavy)))
    for d, k in moves[-5:]:
        if d > 0.01:
            print('     %-22s %.3f A' % ('res %d %s' % k, d))
