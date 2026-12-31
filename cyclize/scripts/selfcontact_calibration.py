#!/usr/bin/env python3
'''Is the 3.0 A self-contact gate measuring chemistry, or slicing a distribution?

WHY. `INTRA_MIN = 3.0` was added because the archived set passed through itself -- worst
non-adjacent contact 0.64 A, and nothing downstream could see it (dG_separated cancels
intra-peptide energy exactly). That gate did its job. But on the i+1 cohort the inputs sit at a
median 3.14 A against the 3.0 A line, a 0.07 A median shift from the relax flips 181 of 336
tight-arm rows, and the ring-restraint smoke left the self-contact count at 18 before and 18
after. A gate that rejects on a margin narrower than the relax's own noise is not obviously
measuring a defect, so this asks three questions with data rather than opinion:

  1. HOW FAR below 3.0 do the failures sit? A 2.95 A nonpolar contact is a tight pack; a 1.9 A
     one is a real overlap. If the failures bunch just under the line, the line is the finding.
  2. WHICH ATOM PAIRS fail? validate splits N/O-to-N/O (2.6 A, they hydrogen bond) from
     everything else (3.0 A). If the nonpolar failures are mostly C...O or S-containing pairs --
     which also approach closer than 3.0 legitimately -- then the split is too coarse and the
     fix is a better atom typing, not a different constant.
  3. WHERE IS 3.0 on real protein? The same function over sliding windows of experimental
     structure. If real, correct protein routinely reads under 3.0 A, the gate rejects
     native-like packing and its pass rate is not a quality measurement.

THE GATE IS NOT RESTATED HERE. The distances come from validate.min_intra_distance. This module
adds `worst_pairs`, which reports WHICH atoms are responsible, and asserts on every structure
that its minimum equals validate's to 1e-9. That assert is the point: an analysis that restates
the gate drifts from it silently, which has cost this project four wrong conclusions.

CONTROL CAVEAT. min_intra_distance excludes the (first, last) pair as the ring seam, which is
correct for a macrocycle and wrong for a linear window. Both are reported for the controls:
`seam_excluded` is the production function as-is, `seam_included` adds that pair back. They
differ only when the window's two ends are its closest approach.

Usage:
  selfcontact_calibration.py --relax-run runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED --out runs/<dir>
'''
import argparse
import collections
import csv
import os
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from cyclize import struct, validate                      # noqa: E402

sys.path.insert(0, HERE)
import interface                                          # noqa: E402

REPO = os.path.dirname(os.path.dirname(HERE))

# Experimental or input structures to calibrate against, as (label, path, chain).
# 9v32 is the project's chirality reference -- every one of its 545 residues reads L -- so it is
# the closest thing here to ground truth. The two nanobody chains are the actual parents of the
# transplanted motifs. The relaxed scaffolds are the designs' own starting point.
CONTROLS = [('9v32 Fab H',        '9v32_complex.pdb',               'H'),
            ('9v32 Fab L',        '9v32_complex.pdb',               'L'),
            ('9v32 antigen A',    '9v32_complex.pdb',               'A'),
            ('apj nanobody',      'apj_complex.pdb',                'A'),
            ('apj receptor',      'apj_complex.pdb',                'B'),
            ('apj nanobody relaxed', 'apj_complex_relaxed.pdb',     'A')]

SCAFFOLDS = [('apj scaffold short (relaxed)',  'apj_scaffolds_relaxed/short.pdb'),
             ('apj scaffold medium (relaxed)', 'apj_scaffolds_relaxed/medium.pdb'),
             ('uOR scaffold short (relaxed)',  'uOR_scaffolds_relaxed/short.pdb')]


def worst_pairs(design, topn=1):
    '''-> [(dist, polar, (res_i, atom_i), (res_j, atom_j), sep)] sorted closest first.

    Mirrors validate.min_intra_distance's pairing EXACTLY -- same neighbour and seam exclusions,
    same N/O-to-N/O definition of polar -- and the caller asserts the minima agree. `sep` is the
    separation along the chain, so a contact between residues 2 apart reads differently from one
    between residues across the ring.
    '''
    import numpy as np
    out = []
    n = len(design)
    for i in range(n):
        for j in range(i + 1, n):
            if j - i == 1 or (i == 0 and j == n - 1):
                continue
            for an, x in design[i].atoms.items():
                for bn, y in design[j].atoms.items():
                    d = float(np.linalg.norm(np.asarray(x) - np.asarray(y)))
                    polar = an[0] in 'NO' and bn[0] in 'NO'
                    out.append((d, polar, (design[i], an), (design[j], bn), j - i))
    out.sort(key=lambda t: t[0])
    return out[:topn]


def class_minima(design):
    '''-> {"C-C": d, "C-polar": d, "polar-polar": d}, same pairing as min_intra_distance.

    validate splits the pairs two ways: N/O-to-N/O (they hydrogen bond) against EVERYTHING ELSE,
    which lumps C-C in with C-O and C-N. Those are not the same contact -- a carbon packed
    against a carbonyl oxygen sits closer than two carbons do, routinely and legitimately -- and
    section 2 shows every failure in this cohort is C-O or C-N, with no C-C anywhere. So the
    three-way split is the hypothesis this section tests. "polar-polar" here is exactly
    validate's polar bucket, so that column must reproduce INTRA_MIN_POLAR's input.
    '''
    import numpy as np
    best = {'C-C': float('inf'), 'C-polar': float('inf'), 'polar-polar': float('inf')}
    n = len(design)
    for i in range(n):
        for j in range(i + 1, n):
            if j - i == 1 or (i == 0 and j == n - 1):
                continue
            for an, x in design[i].atoms.items():
                for bn, y in design[j].atoms.items():
                    pa, pb = an[0] in 'NO', bn[0] in 'NO'
                    k = 'polar-polar' if (pa and pb) else ('C-polar' if (pa or pb) else 'C-C')
                    d = float(np.linalg.norm(np.asarray(x) - np.asarray(y)))
                    if d < best[k]:
                        best[k] = d
    return best


def check_parity(design, path):
    '''The anti-drift assert: worst_pairs must reproduce validate's two minima exactly.'''
    intra, polar = validate.min_intra_distance(design)
    allp = worst_pairs(design, topn=10 ** 9)
    mine = min((d for d, p, _, _, _ in allp if not p), default=float('inf'))
    mine_polar = min((d for d, p, _, _, _ in allp if p), default=float('inf'))
    if abs(mine - intra) > 1e-9 or abs(mine_polar - polar) > 1e-9:
        raise SystemExit('PARITY BROKEN on %s: validate %.6f/%.6f vs worst_pairs %.6f/%.6f'
                         % (path, intra, polar, mine, mine_polar))
    return intra, polar


def pairtype(a, b):
    '''Element pair, order-independent, e.g. ("C", "O") -> "C-O".'''
    return '-'.join(sorted((a[0], b[0])))


def bucket(d, limit):
    '''How far below the limit, in bands that distinguish a tight pack from an overlap.'''
    if d >= limit:
        return 'pass'
    m = limit - d
    for edge, name in ((0.1, 'fail by < 0.1 A'), (0.2, 'fail by 0.1-0.2'),
                       (0.5, 'fail by 0.2-0.5'), (1.0, 'fail by 0.5-1.0')):
        if m < edge:
            return name
    return 'fail by > 1.0 A (true overlap)'


def pct(xs, p):
    xs = sorted(xs)
    if not xs:
        return float('nan')
    return xs[min(len(xs) - 1, int(round(p / 100.0 * (len(xs) - 1))))]


def describe(label, xs, limit, out):
    out('  %-34s n=%-5d min %.2f  p10 %.2f  median %.2f  p90 %.2f   under %.1f: %d (%.0f%%)'
        % (label, len(xs), min(xs), pct(xs, 10), st.median(xs), pct(xs, 90), limit,
           sum(1 for x in xs if x < limit), 100.0 * sum(1 for x in xs if x < limit) / len(xs)))


def windows(path, chain, length, out_rows, label):
    '''Slide a window of `length` residues over a real chain and gate each one.'''
    res = struct.chain_residues(struct.read(os.path.join(REPO, path)), chain)
    vals, vals_seam, polar_vals = [], [], []
    for s in range(len(res) - length + 1):
        w = res[s:s + length]
        if any(len(r.atoms) < 4 for r in w):        # incomplete residue, not a packing readout
            continue
        intra, polar = check_parity(w, '%s %d' % (path, s))
        vals.append(intra)
        polar_vals.append(polar)
        # seam included: add back the (first, last) pair the ring exclusion drops
        seam = min((((sum((a - b) ** 2 for a, b in zip(x, y))) ** 0.5)
                    for an, x in w[0].atoms.items() for bn, y in w[-1].atoms.items()
                    if not (an[0] in 'NO' and bn[0] in 'NO')), default=float('inf'))
        vals_seam.append(min(intra, seam))
    out_rows.append((label, vals, vals_seam, polar_vals))
    return vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--relax-run', default=os.path.join(REPO, 'cyclize/runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED'))
    ap.add_argument('--arm', default='tight')
    ap.add_argument('--length', type=int, default=10, help='control window length = macrocycle size')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    lines = []

    def out(s=''):
        print(s)
        lines.append(s)

    out('self-contact gate calibration')
    out('gate: INTRA_MIN = %.1f A (non-polar), INTRA_MIN_POLAR = %.1f A (N/O to N/O), '
        'from validate.py' % (validate.INTRA_MIN, validate.INTRA_MIN_POLAR))
    out('run:  %s   arm: %s' % (a.relax_run, a.arm))
    out()

    # ---- 1. the distribution, paired pre- and post-relax -------------------------------------
    rows = [r for r in csv.DictReader(open(os.path.join(a.relax_run, 'relaxed.csv')))
            if r['relax_arm'] == a.arm and r['post_intra_min']]
    # representatives.csv splits what relaxed.csv joins: `variant` + `structure` ('short_0012.pdb')
    # there against a single `structure` ('short__amide__ASN-GLY__short_0012') here. Key on the
    # joined form, and on build_arm -- `structure` alone is not unique across targets or arms.
    pre = {}
    for r in csv.DictReader(open(os.path.join(a.relax_run, 'representatives.csv'))):
        joined = '%s__%s' % (r['variant'], r['structure'].replace('.pdb', ''))
        pre[(r['target'], r['scaffold'], r['arm'], joined)] = r
    out('1. WHERE THE DESIGNS SIT  (%s arm, n=%d)' % (a.arm, len(rows)))
    post_vals = [float(r['post_intra_min']) for r in rows]
    describe('post-relax, non-polar', post_vals, validate.INTRA_MIN, out)
    post_polar = [float(r['post_intra_min_polar']) for r in rows if r['post_intra_min_polar']]
    describe('post-relax, polar', post_polar, validate.INTRA_MIN_POLAR, out)
    paired = [(float(pre[k]['intra_min']), float(r['post_intra_min']))
              for r in rows
              for k in [(r['target'], r['scaffold'], r['build_arm'], r['structure'])]
              if k in pre and pre[k]['intra_min']]
    if paired:
        describe('pre-relax (same structures)', [p for p, _ in paired], validate.INTRA_MIN, out)
        out('  paired median delta (post - pre): %+.3f A over n=%d'
            % (st.median([q - p for p, q in paired]), len(paired)))
    out()
    out('  how far below the line the failures fall:')
    b = collections.Counter(bucket(v, validate.INTRA_MIN) for v in post_vals)
    for k in ['pass', 'fail by < 0.1 A', 'fail by 0.1-0.2', 'fail by 0.2-0.5',
              'fail by 0.5-1.0', 'fail by > 1.0 A (true overlap)']:
        if b[k]:
            out('    %-32s %4d  (%.0f%%)' % (k, b[k], 100.0 * b[k] / len(post_vals)))
    out()

    # ---- 2. which atom pairs are responsible --------------------------------------------------
    out('2. WHAT IS TOUCHING WHAT  (recomputed from the relaxed PDBs)')
    census, sepc, named = collections.Counter(), collections.Counter(), []
    missing = 0
    for r in rows:
        pdb = find_pdb(a.relax_run, r)
        if pdb is None:
            missing += 1
            continue
        des = struct.chain_residues(struct.read(pdb), interface.PEP_CHAIN)
        intra, _ = check_parity(des, pdb)
        # The structure on disk must be the structure the CSV describes. This caught the
        # complexes/ vs relaxed/ mix-up above; without it the whole section reads the input pose.
        if abs(intra - float(r['post_intra_min'])) > 0.011:
            raise SystemExit('%s: recomputed intra %.3f but relaxed.csv says %s -- wrong PDB'
                             % (pdb, intra, r['post_intra_min']))
        w = worst_pairs(des, topn=1)[0]
        d, polar, (ri, ai), (rj, aj), sep = w
        if polar:                                   # the nonpolar minimum is what INTRA_MIN gates
            cand = [x for x in worst_pairs(des, topn=50) if not x[1]]
            if not cand:
                continue
            d, polar, (ri, ai), (rj, aj), sep = cand[0]
        tag = pairtype(ai, aj)
        if d < validate.INTRA_MIN:
            census[tag] += 1
            sepc[sep] += 1
            named.append((d, '%s %s.%s - %s.%s' % (r['structure'], ri, ai, rj, aj), tag, sep,
                          r['target'], r['build_arm']))
    out('  %d failing structure-scorings examined%s'
        % (len(named), '' if not missing else ' (%d PDBs not found)' % missing))
    out('  element pair of the offending contact:')
    for k, v in census.most_common():
        out('    %-8s %4d  (%.0f%%)' % (k, v, 100.0 * v / max(1, sum(census.values()))))
    out('  residues apart along the chain:')
    for k in sorted(sepc):
        out('    %2d    %4d' % (k, sepc[k]))
    out('  the ten worst:')
    for d, desc, tag, sep, tgt, arm in sorted(named)[:10]:
        out('    %.2f A  %-8s sep %d  %s  [%s/%s]' % (d, tag, sep, desc, tgt, arm))
    out()

    # ---- 3. the same function on real protein -------------------------------------------------
    out('3. WHAT THE SAME FUNCTION READS ON REAL PROTEIN  (%d-residue sliding windows)' % a.length)
    rowsout = []
    for label, path, chain in CONTROLS:
        try:
            windows(path, chain, a.length, rowsout, label)
        except (IOError, struct.StructError) as e:
            out('  %-34s SKIPPED (%s)' % (label, e))
    for label, vals, vals_seam, polar_vals in rowsout:
        describe(label, vals, validate.INTRA_MIN, out)
        if abs(st.median(vals_seam) - st.median(vals)) > 0.005:
            out('      %-30s (seam pair added back: median %.2f, under %.1f: %d)'
                % ('', st.median(vals_seam), validate.INTRA_MIN,
                   sum(1 for x in vals_seam if x < validate.INTRA_MIN)))
    out()
    out('  and the designs\' own starting points, whole:')
    for label, path in SCAFFOLDS:
        try:
            res = struct.chain_residues(struct.read(os.path.join(REPO, path)), 'A')
        except (IOError, struct.StructError, KeyError) as e:
            out('    %-34s SKIPPED (%s)' % (label, e))
            continue
        intra, polar = check_parity(res, path)
        out('    %-34s %d res   non-polar %.2f   polar %.2f   %s'
            % (label, len(res), intra, polar,
               'PASSES' if intra >= validate.INTRA_MIN else 'FAILS THE GATE'))

    # ---- 4. a class-aware gate, calibrated on the controls ------------------------------------
    # Section 2 says every failure is C-O or C-N and none is C-C, so `INTRA_MIN` is not gating
    # steric overlap between carbons -- it is gating carbon against a polar atom, which packs
    # closer. Split the minimum three ways and set each threshold where experimental protein
    # puts it, rather than picking a new round number.
    out('4. A CLASS-AWARE GATE, CALIBRATED ON THE CONTROLS')
    ctrl = collections.defaultdict(list)
    for label, path, chain in CONTROLS:
        try:
            res = struct.chain_residues(struct.read(os.path.join(REPO, path)), chain)
        except (IOError, struct.StructError):
            continue
        for s in range(len(res) - a.length + 1):
            w = res[s:s + a.length]
            if any(len(r.atoms) < 4 for r in w):
                continue
            for k, v in class_minima(w).items():
                ctrl[k].append(v)
    des_min = collections.defaultdict(list)
    for r in rows:
        pdb = find_pdb(a.relax_run, r)
        if pdb is None:
            continue
        des = struct.chain_residues(struct.read(pdb), interface.PEP_CHAIN)
        for k, v in class_minima(des).items():
            des_min[k].append(v)
    out('  %-10s %-34s %s' % ('class', 'experimental protein (n=%d windows)' % len(ctrl['C-C']),
                              'designs (n=%d)' % len(des_min['C-C'])))
    out('  %-10s %-34s %s' % ('', 'p1    p5    median', 'p1    p5    median'))
    thresh = {}
    for k in ('C-C', 'C-polar', 'polar-polar'):
        c, d = [x for x in ctrl[k] if x < 90], [x for x in des_min[k] if x < 90]
        if not c or not d:
            continue
        thresh[k] = round(pct(c, 1), 2)
        out('  %-10s %5.2f %5.2f %7.2f            %5.2f %5.2f %7.2f'
            % (k, pct(c, 1), pct(c, 5), st.median(c), pct(d, 1), pct(d, 5), st.median(d)))
    out()
    out('  thresholds set at the 1st percentile of experimental protein: %s'
        % ', '.join('%s %.2f' % (k, v) for k, v in sorted(thresh.items())))
    n = len(des_min['C-C'])
    cur_fail = sum(1 for i in range(n)
                   if min(des_min['C-C'][i], des_min['C-polar'][i]) < validate.INTRA_MIN
                   or des_min['polar-polar'][i] < validate.INTRA_MIN_POLAR)
    new_fail = sum(1 for i in range(n)
                   if any(des_min[k][i] < thresh[k] for k in thresh))
    ctrl_cur = sum(1 for i in range(len(ctrl['C-C']))
                   if min(ctrl['C-C'][i], ctrl['C-polar'][i]) < validate.INTRA_MIN
                   or ctrl['polar-polar'][i] < validate.INTRA_MIN_POLAR)
    out('  rejection rate            current gate      class-aware gate')
    out('    designs                 %4d/%d (%.0f%%)    %4d/%d (%.0f%%)'
        % (cur_fail, n, 100.0 * cur_fail / n, new_fail, n, 100.0 * new_fail / n))
    out('    experimental protein    %4d/%d (%.0f%%)    %4d/%d (%.0f%%)  <- must be near zero'
        % (ctrl_cur, len(ctrl['C-C']), 100.0 * ctrl_cur / len(ctrl['C-C']),
           sum(1 for i in range(len(ctrl['C-C'])) if any(ctrl[k][i] < thresh[k] for k in thresh)),
           len(ctrl['C-C']),
           100.0 * sum(1 for i in range(len(ctrl['C-C']))
                       if any(ctrl[k][i] < thresh[k] for k in thresh)) / len(ctrl['C-C'])))
    out()
    out('  per cell, current gate vs class-aware:')
    cells = collections.defaultdict(lambda: [0, 0, 0])
    i = 0
    for r in rows:
        if find_pdb(a.relax_run, r) is None:
            continue
        key = '%s/%s/%s' % (r['target'], r['scaffold'], r['build_arm'])
        cells[key][0] += 1
        if (min(des_min['C-C'][i], des_min['C-polar'][i]) < validate.INTRA_MIN
                or des_min['polar-polar'][i] < validate.INTRA_MIN_POLAR):
            cells[key][1] += 1
        if any(des_min[k][i] < thresh[k] for k in thresh):
            cells[key][2] += 1
        i += 1
    for k in sorted(cells):
        tot, c0, c1 = cells[k]
        out('    %-28s n=%-4d current %3d fail (%2.0f%%)   class-aware %3d fail (%2.0f%%)'
            % (k, tot, c0, 100.0 * c0 / tot, c1, 100.0 * c1 / tot))
    out()

    with open(os.path.join(a.out, 'report.txt'), 'w') as fh:
        fh.write('\n'.join(lines) + '\n')
    with open(os.path.join(a.out, 'failing_contacts.csv'), 'w') as fh:
        w = csv.writer(fh)
        w.writerow(['dist', 'contact', 'element_pair', 'separation', 'target', 'build_arm'])
        for row in sorted(named):
            w.writerow(['%.3f' % row[0]] + list(row[1:]))
    print('\nwrote %s/report.txt and failing_contacts.csv' % a.out)


def find_pdb(run, r):
    '''The POST-relax complex for one row.

    A chunk dir holds both `complexes/` (the rigidly superimposed INPUT pose) and `relaxed/`
    (what FastRelax produced), under identical filenames. Reading the first one that exists
    measures the input and reports it as a post-relax number -- it read 3.15 A on a structure
    whose relaxed.csv row says 2.68. Only `relaxed/` is correct here, and the caller verifies
    the recomputed value against the CSV rather than trusting this path.
    '''
    import glob
    pat = '%s__%s__%s__%s__%s__c*' % (r['relax_arm'], r['target'], r['scaffold'],
                                      r['route'], r['build_arm'])
    for d in sorted(glob.glob(os.path.join(run, pat))):
        p = os.path.join(d, 'relaxed', r['structure'] + '.pdb')
        if os.path.exists(p):
            return p
    return None


if __name__ == '__main__':
    main()
