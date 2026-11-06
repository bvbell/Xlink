#!/usr/bin/env python3
'''Export named designs from the rescore as inspectable PDBs, peptide-only and in the receptor.

Rosetta does not preserve the input coordinate frame, so a design PDB straight out of the build
sits in its own frame and is several angstroms of pure rigid-body displacement away from the
receptor. It has to be superimposed by its motif CA atoms before it means anything next to the
target -- that is the same transform `validate.check` measures everything through.

Every atom line is transformed, hydrogens included, so what you open is the complete structure;
`struct.read` drops H for measurement but that is not a reason to ship a peptide without them.

Writes, per structure:  <tag>.pdb          the design alone, chain P
                        <tag>_complex.pdb  design as chain P + receptor as chain B

Usage: python3 scripts/export_inspect.py --pick "variant/structure" [--pick ...] [--out DIR]
'''
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CYC = os.path.dirname(HERE)
ROOT = os.path.dirname(CYC)
sys.path.insert(0, CYC)

from cyclize import struct, validate  # noqa: E402
from run_geometry_test import RELAXED  # noqa: E402


def atom_lines(path):
    return [l for l in open(path) if l.startswith(('ATOM', 'HETATM'))]


def retag(line, chain, xyz):
    '''Rewrite one ATOM line with a new chain id and new coordinates, columns preserved.'''
    return '%s%s%s%8.3f%8.3f%8.3f%s' % (
        line[:21], chain, line[22:30], xyz[0], xyz[1], xyz[2], line[54:].rstrip('\n'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--geom-test', default=os.path.join(HERE, 'geom_test'))
    ap.add_argument('--target', default='apj')
    ap.add_argument('--arm', default='omega')
    ap.add_argument('--scaffold', default='short')
    ap.add_argument('--pick', action='append', required=True,
                    help='"<variant>/<structure.pdb>", repeatable')
    ap.add_argument('--out', default=os.path.join(HERE, 'inspect_20261106'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    cfg = RELAXED[a.target]
    comp = struct.read(cfg['complex'])
    receptor_lines = [l for l in atom_lines(cfg['complex']) if l[21] == 'B']
    scaffold_pdb = os.path.join(cfg['scaffolds'], a.scaffold + '.pdb')
    keep = {r.num for r in struct.chain_residues(struct.read(scaffold_pdb), 'A')}
    motif = [r for r in struct.chain_residues(comp, 'A') if r.num in keep]

    for pick in a.pick:
        vid, name = pick.split('/')
        route = vid.split('__')[1]
        tag_routes = 'amide' if route == 'amide' else 'ss'
        src = os.path.join(a.geom_test, '%s__%s__%s__%s' % (a.target, a.scaffold, a.arm, tag_routes),
                           vid, name)
        if not os.path.exists(src):
            print('  MISSING %s' % src)
            continue
        des = struct.chain_residues(struct.read(src), 'A')
        # ssapp prepends a Cys, so the motif starts at design position 2.
        offset = 1 if route == 'ssapp' else 0
        transform, rms, npair = validate.superimpose_on_motif(des, motif, offset=offset)

        tag = '%s__%s' % (vid, name[:-4])
        moved = []
        for line in atom_lines(src):
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            new = validate.apply_transform([xyz], *transform)[0]
            moved.append(retag(line, 'P', new))

        pep = os.path.join(a.out, tag + '.pdb')
        with open(pep, 'w') as fh:
            fh.write('REMARK   source %s\n' % src)
            fh.write('REMARK   superimposed on %s motif CA, rmsd %.3f A over %d residues\n'
                     % (a.target, rms, npair))
            fh.write('\n'.join(moved) + '\nTER\nEND\n')
        cpx = os.path.join(a.out, tag + '_complex.pdb')
        with open(cpx, 'w') as fh:
            fh.write('REMARK   design chain P, receptor chain B (from %s)\n'
                     % os.path.basename(cfg['complex']))
            fh.write('\n'.join(moved) + '\nTER\n')
            fh.write(''.join(receptor_lines))
            fh.write('END\n')
        print('  %-44s motif rmsd %.3f A  -> %s' % (tag, rms, os.path.basename(pep)))


if __name__ == '__main__':
    main()
