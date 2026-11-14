#!/usr/bin/env python3
'''Build and score a handful of variants under one test arm, then report closure geometry.

Driven by scripts/geometry_test.sbatch; see that file for the experimental design. This runs the
real `build.xml` path so the test measures the production protocol, not a reimplementation of it.

Arms:
Validity requires NO cis peptide bonds at all (user's rule, 2026-10-30) -- not merely no
non-proline cis. Both input nanobodies are 100% trans, so this forbids nothing that was native.

  base    relaxed input, omega unconstrained   (control -- expected to reproduce the failure)
  omega   omega_trans=True                     (pin every sampled peptide bond trans)
  loop7   omega_trans=True, target_loop=7      (also release two more cold terminal motif
                                                residues; identity is preserved, nothing is
                                                designed, and still only 2 residues are added)

Both closure chemistries are tested, because both are independently broken in the archived set:

  amide      closure C-N is fine but the carbonyl O lands on the next N in 57% of structures,
             and the two bonds flanking the closure are 47% non-planar / 50% non-proline cis
  ssapp      S-S distance median 2.28 A against an ideal 2.05, and as high as 5.82 A -- which is
             not a bond at all; |chi3| (CB-SG-SG-CB) outside the 60-120 deg gauche window in
             43 of 74 structures
  ssmut      the single archived structure has S-S 1.70 A (compressed) and chi3 164 deg (trans),
             which is the pinned-motif strain already noted in ../README.md

omega_trans pins peptide bonds only and deliberately skips the S-S, so for the disulfide routes it
fixes the FLANKING bonds while the S-S geometry itself is governed by the ForceDisulfides +
FastRelax step. Both are measured here.

Writes <out>/<target>__<scaffold>__<arm>__<routetag>/{*.pdb, result.csv}. result.csv carries one
row per structure with the geometry that decides validity.
'''
import argparse
import collections
import csv
import glob
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CYC = os.path.dirname(HERE)
ROOT = os.path.dirname(CYC)
sys.path.insert(0, CYC)

from cyclize import build, config, runner, struct, validate, variants  # noqa: E402

# the relaxed inputs produced by relax_inputs.sbatch + reexcise_motifs.py
RELAXED = {
    'apj': {'complex': os.path.join(ROOT, 'apj_complex_relaxed.pdb'),
            'scaffolds': os.path.join(ROOT, 'apj_scaffolds_relaxed'),
            'scan': os.path.join(ROOT, 'flexddg/apj_nb/analysis_output/alascan_summary.csv')},
    'uor': {'complex': os.path.join(ROOT, 'uor_complex_relaxed.pdb'),
            'scaffolds': os.path.join(ROOT, 'uOR_scaffolds_relaxed'),
            'scan': os.path.join(ROOT, 'flexddg/uor_nb/analysis_output/alascan_summary.csv')},
}
# The i+1 sweep rides on the SAME relaxed inputs: apj_i1/cyclize.json is byte-identical to
# apj/cyclize.json apart from title, `routes` and `redesign_i1` (same `complex`, same `scaffolds`),
# and likewise for uor_i1. So the sweep needs neither an input relax nor a motif re-excision -- only
# a different turn-seed enumeration, and it is amide-only by config. Carrying it as its own target
# name rather than a flag is deliberate: the name flows into the geom_test dir, the `target` column
# of rescore.csv and the relax_rescore chunk keys, which is what keeps the two cohorts separable
# when they are finally compared. The archived i1 designs (2026-10-29) predate the anchor-junction
# fix and omega_trans, so they are rebuilt here, not rescored.
for _base in ('apj', 'uor'):
    RELAXED[_base + '_i1'] = dict(RELAXED[_base], redesign_i1=True)
ARMS = {
    'base':  {'omega_trans': False},
    'omega': {'omega_trans': True},
    'loop7': {'omega_trans': True, 'target_loop': 7},
}


def load_scan(path):
    scan = {}
    if not os.path.exists(path):
        return scan
    for row in csv.DictReader(open(path)):
        case = row.get('case', '')
        try:
            scan[int(case[2:-1])] = float(row['ddG_GAM'])
        except (ValueError, KeyError):
            continue
    return scan


def dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    return np.degrees(np.arctan2(np.dot(np.cross(b1, w), v), np.dot(v, w)))


def rosetta_cmd(scaffold_pdb, xml_path, out_dir, nstruct):
    '''The build command for one variant. -s is the SCAFFOLD, never the complex.

    build.xml numbers residues from 1 within the excised peptide (motif 1-8, turn appended at
    anchor_rsd 8), so handing Rosetta the two-chain complex appends the turn onto residue 8 of the
    receptor and GenKIC segfaults in addloopgeometry -- that was the whole of the 50321818 failure.
    Production gets it right through build.py's manifest; this script did not. runner.BUILD_FLAGS
    keeps the pose chemistry identical to production, which is the only way the verdict transfers.
    '''
    return [runner.ROSETTA,
            '-parser:protocol', xml_path, '-s', scaffold_pdb,
            '-nstruct', str(nstruct), '-out:path:pdb', out_dir,
            '-out:file:scorefile', os.path.join(out_dir, 'score.sc'),
            '-mute', 'all'] + runner.BUILD_FLAGS


def geometry(path, route, n_motif=None):
    '''Measure ring geometry for one built structure, through the production code path.

    Every measurement and every threshold here comes from `cyclize.validate`, which is the gate
    production applies. This function used to restate both, and had drifted from production in
    five places -- `intra_min` was computed and never gated, polar intra was not computed at all,
    the closure and S-S windows were narrower, chirality was not checked, and the last->first
    peptide bond was measured even on the disulfide routes, where there is no peptide bond there
    and the dihedral is meaningless. A test that scores its output differently from production
    cannot transfer its verdict; that is the same defect class as the `-s` wrong-pose bug that
    voided 50321818, so the fix is the same one: share the code, do not restate it.
    '''
    des = struct.chain_residues(struct.read(path), 'A')
    if len(des) < 4:
        return None
    L = len(des)
    is_ss = route in ('ssapp', 'ssmut')
    # Added residues are appended after the motif, and Rosetta renumbers the pose 1..N, so the
    # motif is the first n_motif positions and anything past that is the turn this arm built.
    n_motif = n_motif if n_motif is not None else L
    added = {r.num for r in des[n_motif:]}

    # ring_bonds follows the ring only for amide closures -- see the docstring above.
    bonds = validate.ring_bonds(des, cyclic=not is_ss)
    devs = [validate._planarity(o) for _, _, o in bonds]
    worst_dev = max(devs) if devs else 0.0
    # The worst bond the build could actually affect. In the fixed arms the overall maximum is a
    # FROZEN motif-interior bond -- apj's PHE106-PRO107 at 15.08 deg, uOR's PHE105-PHE106 at
    # 12.68 deg -- which the MoveMap holds at bb=0, so omega_max_dev reports the input rather than
    # the build and is constant to the third decimal across structures. That constancy was logged
    # as unexplained in inspect_20261101/NOTES.md; this column is what makes the arms comparable.
    added_devs = [validate._planarity(o) for a, b, o in bonds
                  if a.num in added or b.num in added]
    worst_added = max(added_devs) if added_devs else 0.0
    # No cis bonds AT ALL -- cis-Pro is legitimate in nature but a liability in a synthesised
    # macrocycle, and both input nanobodies are 100% trans, so nothing native is lost.
    # cis_nonpro is still reported separately because it is what the archived set was measured
    # against, but validity below uses the total.
    cis = [(a, b, o) for a, b, o in bonds if abs(o) < validate.CIS_CUTOFF]
    cis_nonpro = sum(1 for _, b, _ in cis if b.name not in ('PRO', 'DPR', 'DPRO'))

    geo = validate.closure_geometry(des, route)
    intra, intra_polar = validate.min_intra_distance(des)
    # A D residue among the ADDED positions is the turn seed and is deliberate (DPRO-GLY,
    # DALA-GLY). A D residue inside the motif is an error -- that is defect B, uOR's surviving
    # D-PHE106, and the test had no way to see it.
    bad_d = [r for r in validate.d_residues(des) if r.num not in added]
    return {'omega_max_dev': round(worst_dev, 2),
            'omega_max_dev_added': round(worst_added, 2),
            'cis_nonpro': cis_nonpro, 'n_cis': len(cis),
            'closure_ON': _r(geo['closure_ON'], 3), 'ss_dist': _r(geo['ss_dist'], 3),
            'ss_chi3': _r(geo['ss_chi3'], 1), 'is_ss': int(is_ss),
            'intra_min': _r(intra, 2), 'intra_min_polar': _r(intra_polar, 2),
            'n_bad_chirality': len(bad_d), 'n_res': L}


def _r(v, nd):
    '''Round, carrying None through as NaN so the CSV column stays numeric.'''
    return float('nan') if v is None else round(v, nd)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--target', required=True, choices=sorted(RELAXED))
    ap.add_argument('--scaffold', required=True)
    ap.add_argument('--arm', required=True, choices=sorted(ARMS))
    ap.add_argument('--nstruct', type=int, default=5)
    ap.add_argument('--out', required=True)
    ap.add_argument('--routes', default='amide',
                    help='comma list: amide and/or ssapp,ssmut')
    ap.add_argument('--seeds', default=None,
                    help='amide turn seeds to test; ignored for the disulfide routes, whose '
                         '"seed" field is the Cys pair rather than a turn. Defaults to the '
                         'hand-picked grid (DPRO-GLY,ASN-GLY,GLY-GLY); REQUIRED for an i1 target')
    ap.add_argument('--max-variants', type=int, default=3)
    a = ap.parse_args()

    cfg = RELAXED[a.target]
    scaffold_pdb = os.path.join(cfg['scaffolds'], a.scaffold + '.pdb')
    for p in (cfg['complex'], scaffold_pdb):
        if not os.path.exists(p):
            sys.exit('missing %s -- run relax_inputs.sbatch then reexcise_motifs.py --write' % p)

    res = struct.chain_residues(struct.read(cfg['complex']), 'A')
    keep = {r.num for r in struct.chain_residues(struct.read(scaffold_pdb), 'A')}
    motif = [r for r in res if r.num in keep]
    scan = load_scan(cfg['scan'])

    proto = dict(config.DEFAULTS['protocol'], nstruct=a.nstruct, **ARMS[a.arm])
    kw = {}
    if 'target_loop' in ARMS[a.arm]:
        kw['target_loop'] = ARMS[a.arm]['target_loop']
    if cfg.get('redesign_i1'):
        # Sweep every legal identity at i+1 with i+2 held at GLY, instead of the five hand-picked
        # TURN_SEEDS. This is what makes apj_i1/uor_i1 a different cohort from apj/uor while sharing
        # their relaxed scaffolds, and it is the enumeration that inputs.py:23 uses in production.
        kw['seeds'] = variants.sweep_seeds()
    vs = variants.enumerate_variants(a.scaffold, motif, scan, **kw)
    routes = [r for r in a.routes.split(',') if r]
    vs = [v for v in vs if v['route'] in routes]
    if 'amide' in routes:
        # the amide id's trailing field is the turn seed, so select on it
        want = set(a.seeds.split(','))
        amide = [v for v in vs if v['route'] == 'amide']
        hit = [v for v in amide if v['id'].split('__')[-1] in want]
        # Fail loudly rather than returning an empty cell. The default --seeds are the hand-picked
        # grid's (DPRO-GLY, ASN-GLY, GLY-GLY) and NONE of them exist under redesign_i1, which sweeps
        # PHI_POS minus the fixed identities -- so forgetting --seeds on an i1 task would otherwise
        # exit 0 having built nothing, which is exactly how array 50321818 looked COMPLETED while
        # producing no structures at all.
        if amide and not hit:
            sys.exit('--seeds %s matched none of this cell\'s %d amide variants; available: %s'
                     % (a.seeds, len(amide),
                        ','.join(sorted({v['id'].split('__')[-1] for v in amide}))))
        vs = hit + [v for v in vs if v['route'] != 'amide']
    # disulfide variants are few per scaffold (and ssmut exists only where Cb-Cb is in the
    # 3.4-4.6 A window -- uOR/short alone), so take the first few of each route rather than
    # filtering on a seed name that means something different for them.
    per_route, picked = collections.Counter(), []
    for v in vs:
        if per_route[v['route']] >= a.max_variants:
            continue
        per_route[v['route']] += 1
        picked.append(v)
    vs = picked
    if not vs:
        print('no variants for routes=%s scaffold=%s target=%s' % (a.routes, a.scaffold, a.target))
        return

    tag_routes = 'amide' if routes == ['amide'] else 'ss'
    work = os.path.join(a.out, '%s__%s__%s__%s' % (a.target, a.scaffold, a.arm, tag_routes))
    os.makedirs(work, exist_ok=True)
    rows = []
    for v in vs:
        plan = build.plan(v, motif)
        xml = build.xml(v, plan, proto)
        tag = v['id'].replace('/', '_')
        d = os.path.join(work, tag)
        os.makedirs(d, exist_ok=True)
        xp = os.path.join(d, 'build.xml')
        open(xp, 'w').write(xml)
        cmd = rosetta_cmd(scaffold_pdb, xp, d, a.nstruct)
        print('  %s loop=%s' % (tag, plan['loop']), flush=True)
        subprocess.run(cmd, cwd=d, check=False)
        for pdb in sorted(glob.glob(os.path.join(d, '*.pdb'))):
            g = geometry(pdb, v['route'], n_motif=len(motif))
            if g is None:
                continue
            g.update(target=a.target, scaffold=a.scaffold, arm=a.arm, variant=v['id'],
                     route=v['route'], loop=len(plan['loop']),
                     structure=os.path.basename(pdb))
            # Validity is route-aware: the two chemistries close through different bonds, so the
            # closure criterion differs. Everything else (planarity, no cis, no self-contact, no
            # unintended D) applies to both -- omega_trans pins peptide bonds for the disulfide
            # routes too. Every threshold is validate's, so `valid` here means what `pass` means
            # in production. Do not inline a number into this block.
            backbone_ok = g['n_cis'] == 0 and g['omega_max_dev'] <= validate.OMEGA_TOL
            if g['is_ss']:
                closure_ok = (validate.SS_DIST[0] <= g['ss_dist'] <= validate.SS_DIST[1]
                              and validate.SS_CHI3[0] <= abs(g['ss_chi3']) <= validate.SS_CHI3[1])
            else:
                closure_ok = (validate.CLOSURE_ON[0] <= g['closure_ON']
                              <= validate.CLOSURE_ON[1])
            # The two gates this script documented and never applied.
            intra_ok = (g['intra_min'] >= validate.INTRA_MIN
                        and g['intra_min_polar'] >= validate.INTRA_MIN_POLAR)
            chirality_ok = g['n_bad_chirality'] == 0
            g['valid'] = int(backbone_ok and closure_ok and intra_ok and chirality_ok)
            rows.append(g)

    if rows:
        fields = ['target', 'scaffold', 'arm', 'route', 'variant', 'loop', 'structure',
                  'closure_ON', 'ss_dist', 'ss_chi3', 'omega_max_dev', 'omega_max_dev_added',
                  'n_cis', 'cis_nonpro', 'intra_min', 'intra_min_polar', 'n_bad_chirality',
                  'n_res', 'valid']
        with open(os.path.join(work, 'result.csv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=fields)
            w.writeheader()
            for r in rows:
                w.writerow({k: r[k] for k in fields})
        ok = sum(r['valid'] for r in rows)
        print('\n%s %s %s [%s]: %d/%d structures valid'
              % (a.target, a.scaffold, a.arm, a.routes, ok, len(rows)))
        by = collections.Counter()
        for r in rows:
            by[(r['route'], r['valid'])] += 1
        for route in sorted({r['route'] for r in rows}):
            print('   %-6s %d/%d valid' % (route, by[(route, 1)],
                                           by[(route, 1)] + by[(route, 0)]))
    else:
        print('\n%s %s %s [%s]: no structures produced'
              % (a.target, a.scaffold, a.arm, a.routes))


if __name__ == '__main__':
    main()
