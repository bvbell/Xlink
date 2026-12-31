#!/usr/bin/env python3
'''Re-score the geometry test's existing output through the FULL production gate.

Why this exists. The geometry test only ever applied intrinsic ring gates (planarity, cis, closure)
and did so with thresholds that had drifted from production's. The transplant-fidelity gates --
motif drift, receptor clash, seed handedness -- need the receptor and a superposition, so the test
never ran them, and on the disulfide routes they have never been measured at all. Those are the
gates that reject the amide designs (drift 68%), so whether ssapp shares the problem is the open
question this script answers. Nothing is rebuilt: array 50395153's structures were already built
with omega_trans, so re-scoring them is a valid measurement of the current protocol.

Two defects in the production caller are deliberately NOT reproduced here, because they would make
the disulfide answer meaningless:

  * `analysis.py:32` never passes `route`, so `check` defaults to route='amide' for every
    structure. On a disulfide that walks the ring cyclically through a last->first "peptide bond"
    which does not exist, and measures closure_ON between the two Cys instead of the S-S -- so the
    real bond is never gated and a meaningless O...N is.
  * It never passes `expect_d` either, so every deliberate D residue -- the D-Cys of a DCYD pair,
    the D turn seed of DPRO-GLY -- is reported as a chirality error.

Writes <out>/rescore.csv and prints the per-route gate breakdown.
'''
import argparse
import collections
import csv
import glob
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CYC = os.path.dirname(HERE)
ROOT = os.path.dirname(CYC)
sys.path.insert(0, CYC)

from cyclize import build, struct, validate, variants  # noqa: E402
from run_geometry_test import ARMS, RELAXED, load_scan  # noqa: E402

RECEPTOR_CHAIN = 'B'


def variant_index(target, scaffold, arm):
    '''-> {variant_id: (variant, plan)} for one test cell, rebuilt exactly as the test built it.'''
    cfg = RELAXED[target]
    scaffold_pdb = os.path.join(cfg['scaffolds'], scaffold + '.pdb')
    res = struct.chain_residues(struct.read(cfg['complex']), 'A')
    keep = {r.num for r in struct.chain_residues(struct.read(scaffold_pdb), 'A')}
    motif = [r for r in res if r.num in keep]
    scan = load_scan(cfg['scan'])
    kw = {}
    if 'target_loop' in ARMS[arm]:
        kw['target_loop'] = ARMS[arm]['target_loop']
    # Must match run_geometry_test's enumeration exactly, as relax_rescore.context() already does:
    # the i1 cohort sweeps i+1 instead of using TURN_SEEDS, so without this every i1 variant dir
    # misses `idx` and is silently skipped -- the rescore would write 0 rows for the whole tree.
    if cfg.get('redesign_i1'):
        kw['seeds'] = variants.sweep_seeds()
    out = {}
    for v in variants.enumerate_variants(scaffold, motif, scan, **kw):
        try:
            out[v['id']] = (v, build.plan(v, motif))
        except ValueError:
            continue          # loop below GenKIC's 3-residue floor; the test skipped it too
    return out, motif


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--geom-test',
                    default=os.path.join(CYC, 'runs', '2-builds/2026-10-30_main-cohort'))
    ap.add_argument('--out', default=os.path.join(CYC, 'runs', '3-gates/2026-11-06_main-cohort'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    receptors, rows = {}, []
    for d in sorted(glob.glob(os.path.join(a.geom_test, '*__*__*__*'))):
        target, scaffold, arm, _tag = os.path.basename(d).split('__')
        if target not in RELAXED or arm not in ARMS:
            continue
        if target not in receptors:
            comp = struct.read(RELAXED[target]['complex'])
            receptors[target] = struct.chain_residues(comp, RECEPTOR_CHAIN)
        rec = receptors[target]
        idx, motif = variant_index(target, scaffold, arm)

        for vdir in sorted(glob.glob(os.path.join(d, '*'))):
            if not os.path.isdir(vdir):
                continue
            vid = os.path.basename(vdir)
            if vid not in idx:
                print('  skip %s/%s: not in the enumeration' % (os.path.basename(d), vid))
                continue
            v, plan = idx[vid]
            lo, hi = plan['motif_range']
            # Anything outside the motif range was added by this route, so a D residue there is
            # the deliberate seed or a D-Cys; a D inside the motif is defect B.
            expect_d = [i for i in range(1, plan['last'] + 1) if not lo <= i <= hi]
            seed_num = plan['n'] + 1 if v['route'] == 'amide' and plan['added'] else None
            # release_* are POSE numbers and ssapp prepends a Cys, so convert to motif-relative
            # before handing them to `check`. Getting this off by one is exactly the bug that made
            # ssapp look like it drifted 1.24-1.73 A when its pinned RMSD is 0.00.
            released = [x - (lo - 1)
                        for x in plan.get('release_n', []) + plan.get('release_c', [])]
            for f in sorted(glob.glob(os.path.join(vdir, '*.pdb'))):
                try:
                    r = validate.check(f, motif, rec, route=v['route'], offset=lo - 1,
                                       n_motif=plan['n'], seed_num=seed_num, expect_d=expect_d,
                                       released=released)
                except (struct.StructError, ValueError) as e:
                    rows.append({'target': target, 'scaffold': scaffold, 'arm': arm,
                                 'route': v['route'], 'variant': vid,
                                 'structure': os.path.basename(f), 'pass': False,
                                 'reasons': 'unreadable: %s' % e})
                    continue
                r.update(target=target, scaffold=scaffold, arm=arm, route=v['route'],
                         variant=vid, structure=os.path.basename(f))
                rows.append(r)

    fields = ['target', 'scaffold', 'arm', 'route', 'variant', 'structure', 'pass',
              'motif_rmsd', 'motif_rmsd_all', 'n_pinned',
              'seed_phi', 'min_receptor_dist', 'min_motif_receptor_dist',
              'closure_ON', 'ss_dist', 'ss_chi3', 'omega_max_dev', 'n_cis',
              'intra_min', 'intra_min_polar', 'n_bad_chirality', 'reasons']
    path = os.path.join(a.out, 'rescore.csv')
    with open(path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, '') for k in fields})
    print('\nwrote %s (%d rows)' % (path, len(rows)))

    # Which gate rejects what. `reasons` is a '; '-joined list, so bucket on its leading phrase.
    def gate(reason):
        for key, label in (('motif drifted', 'motif drift'),
                           ('added residue', 'added-residue receptor clash'),
                           ('motif residue', 'motif-receptor clash'),
                           ('wrong handedness', 'seed handedness'),
                           ('cis peptide', 'cis bond'),
                           ('from planar', 'omega planarity'),
                           ('closure O', 'closure O...N'),
                           ('S-S', 'S-S distance'),
                           ('chi3', 'S-S chi3'),
                           ('contacts itself', 'self-contact'),
                           ('polar intra', 'polar self-contact'),
                           ('D residue', 'unexpected D'),
                           ('unreadable', 'unreadable')):
            if key in reason:
                return label
        return 'other'

    by = collections.defaultdict(collections.Counter)
    for r in rows:
        k = (r['route'], r['arm'])
        by[k]['n'] += 1
        by[k]['pass'] += bool(r.get('pass'))
        for part in str(r.get('reasons') or '').split('; '):
            if part:
                by[k][gate(part)] += 1

    labels = ['motif drift', 'motif-receptor clash', 'added-residue receptor clash',
              'seed handedness', 'cis bond', 'omega planarity', 'closure O...N',
              'S-S distance', 'S-S chi3', 'self-contact', 'polar self-contact',
              'unexpected D', 'unreadable', 'other']
    print('\n%-16s %6s %6s  %s' % ('route/arm', 'n', 'PASS', '  '.join(l[:11] for l in labels)))
    for k in sorted(by):
        c = by[k]
        cells = '  '.join('%11d' % c[l] for l in labels)
        print('%-16s %6d %6d  %s' % ('/'.join(k), c['n'], c['pass'], cells))


if __name__ == '__main__':
    main()
