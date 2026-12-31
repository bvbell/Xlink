#!/usr/bin/env python3
'''Total energy of the peptide chain alone (chain A, the 12-residue thioether macrocycle).

THE TRAP this guards against: pulling chain A out of the complex can drop the
CP2-SG connection and re-apply free N/C terminus patches, which scores an OPEN
peptide -- different ref, different fa_dun, charged termini. So the extracted
pose is checked for the bond and the bond is re-declared if it was lost, which
is exactly why the pipeline re-runs DeclareBond after every mover.

Reports two different things, because "energy of the peptide" is ambiguous:
  isolated   the peptide scored on its own, target absent entirely
  in-context the peptide residues' share of the complex's energy (one-body +
             intra-peptide two-body), target still present
'''
import pyrosetta
from pyrosetta.rosetta.core.import_pose import pose_from_file
from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects
from pyrosetta.rosetta.core.scoring import name_from_score_type

PEP_START, PEP_END = 1, 12

pyrosetta.init('-beta_nov16 -in:file:fullatom -write_all_connect_info -mute all')
sfxn = pyrosetta.create_score_function('beta_nov16')


def connections(pose, i):
    r = pose.residue(i)
    return [pose.residue(i).connected_residue_at_resconn(j)
            for j in range(1, r.n_possible_residue_connections() + 1)]


def declare(pose):
    XmlObjects.create_from_string(
        '<ROSETTASCRIPTS><MOVERS><DeclareBond name="t" res1="%d" res2="%d" '
        'atom1="CP2" atom2="SG" add_termini="true" />'
        '</MOVERS><PROTOCOLS><Add mover="t"/></PROTOCOLS></ROSETTASCRIPTS>'
        % (PEP_START, PEP_END)).get_mover('ParsedProtocol').apply(pose)


def terms(pose, label):
    e, w = pose.energies().total_energies(), sfxn.weights()
    print('  --- %s nonzero terms ---' % label)
    for st in sfxn.get_nonzero_weighted_scoretypes():
        v = e[st] * w[st]
        if abs(v) > 0.05:
            print('    %-24s %10.3f' % (name_from_score_type(st), v))


complex_pose = pose_from_file('tmp.pdb')
print('complex: res1 conns %s   res12 conns %s'
      % (connections(complex_pose, 1), connections(complex_pose, PEP_END)))

# ---------------------------------------------------------------- isolated
pep = complex_pose.split_by_chain(1)
print('\nisolated peptide: %d res, seq %s' % (pep.total_residue(), pep.sequence()))
print('  res1  %s' % pep.residue(1).name())
print('  res12 %s' % pep.residue(PEP_END).name())
print('  conns res1 %s  res12 %s'
      % (connections(pep, 1), connections(pep, PEP_END)))
d = (pep.residue(1).xyz('CP2') - pep.residue(PEP_END).xyz('SG')).norm()
print('  CP2-SG %.3f A' % d)

cyclic = PEP_END in connections(pep, 1)
if not cyclic:
    print('  !! connection LOST on extraction -- re-declaring')
    before = sfxn(pep.clone())
    declare(pep)
    print('  open-form score would have been %.3f REU' % before)
    print('  conns after re-declare: res1 %s  res12 %s'
          % (connections(pep, 1), connections(pep, PEP_END)))
else:
    print('  connection SURVIVED extraction')

iso = sfxn(pep)
print('\n=== PEPTIDE ALONE (beta_nov16, as-is, cyclic) ===')
print('  total_score   %.3f REU   (%.3f / res)' % (iso, iso / pep.total_residue()))
terms(pep, 'isolated')

# ---------------------------------------------------------------- in context
sfxn(complex_pose)
res_tot = complex_pose.energies().residue_total_energies_array()
import numpy as np
onebody = float(sum(complex_pose.energies().residue_total_energy(i)
                    for i in range(PEP_START, PEP_END + 1)))
print('\n=== PEPTIDE SHARE OF THE COMPLEX ===')
print('  sum of per-residue totals for res %d-%d: %.3f REU' % (PEP_START, PEP_END, onebody))
print('  (includes half of every peptide-target pair term, so it is NOT')
print('   comparable to the isolated number above)')

print('\n  strain = isolated - (nothing relaxed); per-residue worst offenders:')
sfxn(pep)
worst = sorted(((pep.energies().residue_total_energy(i), i)
                for i in range(1, pep.total_residue() + 1)), reverse=True)
for v, i in worst[:5]:
    print('    res %-3d %-32s %8.3f REU' % (i, pep.residue(i).name(), v))
