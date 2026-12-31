#!/usr/bin/env python3
'''Pull the peptide sequence of every design in a selected.csv.

The macrocycle is the 8-residue transplanted motif plus the added turn residues
that GenKIC built to close the ring. Position 9 is the swept i+1 identity -- the
whole point of the i1 cohort -- and it is the only position that varies within a
cell. D residues are reported in lower case, which is the convention the rest of
this project uses for chirality in a sequence string.

Reads the TIGHT-arm relaxed PDB: the sequence is identical in both arms (relax
does not mutate), and tight is the arm everything else is ranked on.
'''
import argparse
import collections
import csv
import glob
import os

AA3 = {'ALA': 'A', 'ARG': 'R', 'ASN': 'N', 'ASP': 'D', 'CYS': 'C', 'GLN': 'Q',
       'GLU': 'E', 'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LEU': 'L', 'LYS': 'K',
       'MET': 'M', 'PHE': 'F', 'PRO': 'P', 'SER': 'S', 'THR': 'T', 'TRP': 'W',
       'TYR': 'Y', 'VAL': 'V'}
# Rosetta's 3-letter codes for D residues are the L code with a D prefix, but
# truncated to 3 characters: DLEU -> DLE, DGLN -> DGN. Map what actually appears.
# 'DCS' BREAKS THAT RULE and must be listed separately: the D-cysteine of a disulfide comes out
# as DCS, not the DCY the truncation rule predicts (its L partner is plain CYS, already in AA3).
# Without it every ssapp ring cysteine read as 'X' -- 44 of them on the 431 disulfide half.
D3 = {'DAL': 'a', 'DAR': 'r', 'DAN': 'n', 'DAS': 'd', 'DCY': 'c', 'DCS': 'c', 'DGN': 'q',
      'DGU': 'e', 'DHI': 'h', 'DIL': 'i', 'DLE': 'l', 'DLY': 'k', 'DME': 'm',
      'DPH': 'f', 'DPR': 'p', 'DSE': 's', 'DTH': 't', 'DTR': 'w', 'DTY': 'y',
      'DVA': 'v'}
N_MOTIF = 8          # the transplanted scaffold; everything after it is added turn


def residues(path, chain='P'):
    out = []
    for line in open(path):
        if line.startswith(('ATOM', 'HETATM')) and line[21] == chain and line[12:16] == ' CA ':
            out.append(line[17:20].strip())
    return out


def one_letter(r):
    if r in AA3:
        return AA3[r], False
    if r in D3:
        return D3[r], True
    return 'X', r.startswith('D')


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True)
    ap.add_argument('--selected', help='default <run>/selected.csv')
    ap.add_argument('--out', help='default <run>/sequences.csv')
    a = ap.parse_args()
    sel_path = a.selected or os.path.join(a.run, 'selected.csv')
    out = a.out or os.path.join(a.run, 'sequences.csv')

    rows = list(csv.DictReader(open(sel_path)))
    recs, missing, unknown = [], [], collections.Counter()
    for r in rows:
        # `structure` is NOT unique across targets: both apj_i1 and uor_i1 use the
        # `short` scaffold and the same variant naming, so e.g.
        # short__amide__DVAL-GLY__short_0045 exists in both trees and appears twice in
        # selected.csv. Globing on the structure name alone silently picked whichever
        # label dir sorted first and mislabelled 7 of 64 sequences. The label carries
        # the target, so build the pattern from the full key.
        # ROUTE IS A WILDCARD, not the literal 'amide' it used to be. That literal silently
        # produced an EMPTY sequences.csv on the ssapp run (dirs are tight__apj__medium__ssapp__
        # loop7__c0018), because every glob missed and every row went to `missing`. selected.csv
        # carries no route column, so there is nothing to interpolate; the ambiguity check just
        # below is what makes '*' safe -- it raises if two routes ever match one structure.
        pat = os.path.join(a.run, 'tight__%s__%s__%s__%s__c*'
                           % (r['target'], r['scaffold'], '*', r['build_arm']),
                           'relaxed', r['structure'] + '.pdb')
        hits = glob.glob(pat)
        if not hits:
            missing.append('%s/%s' % (r['target'], r['structure']))
            continue
        if len({os.path.basename(os.path.dirname(os.path.dirname(h))).rsplit('__c', 1)[0]
                for h in hits}) > 1:
            raise SystemExit('ambiguous path for %s: %s' % (r['structure'], hits))
        res = residues(hits[0])
        letters, chir = [], []
        for x in res:
            L, isd = one_letter(x)
            if L == 'X':
                unknown[x] += 1
            letters.append(L)
            chir.append(isd)
        recs.append(dict(
            r,
            n_res=len(res),
            sequence=''.join(letters),
            motif=''.join(letters[:N_MOTIF]),
            added=''.join(letters[N_MOTIF:]),
            i1_residue=res[N_MOTIF] if len(res) > N_MOTIF else '',
            n_d=sum(chir),
            raw=' '.join(res)))
    if missing:
        print('WARNING: no relaxed PDB for %d designs: %s' % (len(missing), missing[:3]))
    if unknown:
        print('WARNING: unmapped residue names %s' % dict(unknown))

    fields = (['target', 'scaffold', 'build_arm', 'structure', 'cluster_size', 'n_res',
               'sequence', 'motif', 'added', 'i1_residue', 'n_d', 'ddg_tight',
               'torsion_tight', 'raw'])
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(recs)
    print('wrote %s (%d rows)' % (out, len(recs)))

    print('\nlengths: %s' % dict(collections.Counter(r['n_res'] for r in recs)))
    print('motifs seen:')
    for m, n in collections.Counter(r['motif'] for r in recs).most_common():
        print('  %-12s %d' % (m, n))
    print('added segments:')
    for m, n in collections.Counter(r['added'] for r in recs).most_common(12):
        print('  %-8s %d' % (m, n))


if __name__ == '__main__':
    main()
