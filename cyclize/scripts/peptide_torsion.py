#!/usr/bin/env python3
'''Per-structure PEPTIDE-ONLY torsion energy for a relax_rescore run.

WHY NOT score.sc. score.sc carries omega/rama_prepro/p_aa_pp, but they are
WHOLE-COMPLEX terms: 237 receptor residues plus a 12-16 residue macrocycle. The
receptor dominates the absolute value and its own backbone moves a little under
the 0.5 A CA restraint, so the column is only comparable within one cell and one
receptor. Ranking designs across cells on it would mostly rank receptors. This
recomputes the same terms on the peptide alone, which is comparable everywhere.

THE TRAP. Extracting the peptide can sever the head-to-tail amide closure. An
open chain scores a DIFFERENT omega (the closure bond's omega stops existing)
and gains free termini. The relaxed PDBs carry a LINK record for the closure, so
PyRosetta normally reads the ring already bonded -- this checks that it did, and
re-declares if not, rather than trusting it.

TORSION ENERGY is reported as omega + rama_prepro, both ref2015 to match
interface.py's scorefunction. omega penalises non-planar peptide bonds, which is
exactly the ring damage FastRelax is known to cause here; rama_prepro penalises
backbone phi/psi off the Ramachandran-preferred region. p_aa_pp is reported too
but kept OUT of the sum: it is a sequence-propensity term, so including it would
rank identities rather than geometry.
'''
import argparse
import csv
import glob
import os
import sys

PEPTIDE_CHAIN = 'P'


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True, help='a relax_rescore run dir')
    ap.add_argument('--out', help='destination CSV (default <run>/torsion.csv)')
    ap.add_argument('--limit', type=int, help='score only the first N, for timing')
    a = ap.parse_args()
    out = a.out or os.path.join(a.run, 'torsion.csv')

    import pyrosetta
    from pyrosetta.rosetta.core.import_pose import pose_from_file
    from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects
    from pyrosetta.rosetta.core.scoring import score_type_from_name
    pyrosetta.init('-in:file:fullatom -mute all')
    sfxn = pyrosetta.create_score_function('ref2015')
    ST = {k: score_type_from_name(k) for k in ('omega', 'rama_prepro', 'p_aa_pp', 'fa_dun')}

    jobs = []
    for d in sorted(glob.glob(os.path.join(a.run, '*', 'relaxed'))):
        label = os.path.basename(os.path.dirname(d))
        for p in sorted(glob.glob(os.path.join(d, '*.pdb'))):
            jobs.append((label, p))
    if a.limit:
        jobs = jobs[:a.limit]
    print('%d structures' % len(jobs))

    w = csv.writer(open(out, 'w', newline=''))
    w.writerow(['label', 'relax_arm', 'structure', 'n_res', 'cyclic',
                'omega', 'rama_prepro', 'torsion', 'p_aa_pp', 'fa_dun', 'pep_total'])
    nopen = 0
    for i, (label, path) in enumerate(jobs):
        pose = pose_from_file(path)
        pep = None
        for ci in range(1, pose.num_chains() + 1):
            sub = pose.clone().split_by_chain(ci)
            if sub.total_residue() < 40:                 # the macrocycle, not the receptor
                pep = sub
                break
        if pep is None:
            print('  no peptide chain in %s' % path)
            continue
        n = pep.total_residue()
        conns = [pep.residue(1).connected_residue_at_resconn(j)
                 for j in range(1, pep.residue(1).n_possible_residue_connections() + 1)]
        cyclic = n in conns
        if not cyclic:
            nopen += 1
            XmlObjects.create_from_string(
                '<ROSETTASCRIPTS><MOVERS><DeclareBond name="c" res1="%d" res2="1" '
                'atom1="C" atom2="N" add_termini="true" />'
                '</MOVERS><PROTOCOLS><Add mover="c"/></PROTOCOLS></ROSETTASCRIPTS>' % n
            ).get_mover('ParsedProtocol').apply(pep)
        tot = sfxn(pep)
        e, wt = pep.energies().total_energies(), sfxn.weights()
        v = {k: e[st] * wt[st] for k, st in ST.items()}
        w.writerow([label, label.split('__')[0], os.path.basename(path)[:-4], n, int(cyclic),
                    '%.3f' % v['omega'], '%.3f' % v['rama_prepro'],
                    '%.3f' % (v['omega'] + v['rama_prepro']),
                    '%.3f' % v['p_aa_pp'], '%.3f' % v['fa_dun'], '%.3f' % tot])
        if (i + 1) % 100 == 0:
            print('  %d/%d' % (i + 1, len(jobs)))
    print('wrote %s  (%d needed the ring re-declared)' % (out, nopen))


if __name__ == '__main__':
    main()
