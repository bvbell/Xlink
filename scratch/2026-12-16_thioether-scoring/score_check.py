#!/usr/bin/env python3
'''Why did grafting.return_region give +159.955 for the peptide and split_by_chain -7.348?'''
import pyrosetta
from pyrosetta.rosetta.core.import_pose import pose_from_file
from pyrosetta.rosetta.protocols.grafting import return_region

pyrosetta.init('-beta_nov16 -in:file:fullatom -write_all_connect_info -mute all')
sfxn = pyrosetta.create_score_function('beta_nov16')
base = pose_from_file('tmp.pdb')


def conns(pose, i):
    r = pose.residue(i)
    return [r.connected_residue_at_resconn(j)
            for j in range(1, r.n_possible_residue_connections() + 1)]


for label, pep in (('return_region(1,12)', return_region(base.clone(), 1, 12)),
                   ('split_by_chain(1)  ', base.clone().split_by_chain(1))):
    s = sfxn(pep)
    print('%s  %10.3f REU   res1=%-45s conns %s'
          % (label, s, pep.residue(1).name(), conns(pep, 1)))
    print('%s  %10s        res12=%-44s conns %s'
          % (' ' * 19, '', pep.residue(12).name(), conns(pep, 12)))
    e, w = pep.energies().total_energies(), sfxn.weights()
    big = sorted(((abs(e[st] * w[st]), pyrosetta.rosetta.core.scoring.name_from_score_type(st),
                   e[st] * w[st]) for st in sfxn.get_nonzero_weighted_scoretypes()), reverse=True)
    print('      top terms: ' + '  '.join('%s %.1f' % (n, v) for _, n, v in big[:5]))
    print()

# Corrected decomposition, both chains via split_by_chain.
tot = sfxn(base)
a = sfxn(base.clone().split_by_chain(1))
b = sfxn(base.clone().split_by_chain(2))
print('CORRECTED, split_by_chain:')
print('  complex            %10.3f' % tot)
print('  chain A  (peptide) %10.3f' % a)
print('  chain B  (target)  %10.3f' % b)
print('  sum of parts       %10.3f' % (a + b))
print('  complex - parts    %10.3f   <- rigid interaction, no repack' % (tot - a - b))
