#!/usr/bin/env python3
'''Pair two relax runs over the SAME structures and report what the protocol change did.

WHY A SCRIPT RATHER THAN TWO COLUMNS. The standing rule in this project is that a before/after
number is only a number if the "before" was produced by the same function on the same structure
(STATUS.md, and three retracted conclusions behind it). This pairs on
(relax_arm, target, scaffold, build_arm, structure), drops anything present in only one run, and
reports the paired delta and the gate flips -- never a difference of two distribution summaries.

Both runs must have been collected to relaxed.csv. Gates come from analyze_relax, not restated.

Usage:  compare_relax_protocols.py --before runs/<unrestrained> --after runs/<restrained>
'''
import argparse
import collections
import csv
import os
import statistics as st
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze_relax import geometry_fail, receptor_fail, f   # noqa: E402

KEY = ('relax_arm', 'target', 'scaffold', 'build_arm', 'structure')

# (column, direction, gate) -- direction is the sign of an IMPROVEMENT, gate is informational.
METRICS = [('post_closure_ON', 0, '2.05-2.45 A'),
           ('post_omega_max_dev', -1, '<= 30 deg'),
           ('post_intra_min', +1, '>= 3.0 A'),
           ('post_intra_min_polar', +1, '>= 2.6 A'),
           ('motif_rmsd_relaxed', -1, '<= 1.0 A'),
           ('post_min_motif_receptor_dist', +1, '>= 2.2 A'),
           ('ddg', -1, 'lower is better'),
           ('total_score', -1, 'lower is better')]


def load(run):
    rows = {}
    for r in csv.DictReader(open(os.path.join(run, 'relaxed.csv'))):
        rows[tuple(r[k] for k in KEY)] = r
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--before', required=True)
    ap.add_argument('--after', required=True)
    ap.add_argument('--label', default='after')
    a = ap.parse_args()

    b, c = load(a.before), load(a.after)
    keys = sorted(set(b) & set(c))
    print('%d paired structure-scorings (%d in before, %d in after)' % (len(keys), len(b), len(c)))
    only = len(set(c) - set(b))
    if only:
        print('  NOTE %d rows in --after have no partner and are ignored' % only)
    if not keys:
        return

    print('\n%-32s %9s %9s %9s %9s' % ('', 'before', a.label, 'median', 'worse'))
    print('%-32s %9s %9s %9s %9s' % ('metric (gate)', 'median', 'median', 'delta', 'count'))
    print('-' * 72)
    for col, direction, gate in METRICS:
        pairs = [(f(b[k], col), f(c[k], col)) for k in keys]
        pairs = [(x, y) for x, y in pairs if x is not None and y is not None]
        if not pairs:
            continue
        d = [y - x for x, y in pairs]
        worse = sum(1 for x, y in pairs
                    if (direction < 0 and y > x + 1e-9) or (direction > 0 and y < x - 1e-9))
        print('%-32s %9.2f %9.2f %+9.2f %9s'
              % ('%s (%s)' % (col.replace('post_', ''), gate),
                 st.median([x for x, _ in pairs]), st.median([y for _, y in pairs]),
                 st.median(d), worse if direction else '-'))

    # ---------------------------------------------------------------- gate flips
    print('\ngate transitions, per structure-scoring:')
    for name, fail in (('geometry', geometry_fail), ('receptor', receptor_fail)):
        t = collections.Counter()
        for k in keys:
            t[(not fail(b[k]), not fail(c[k]))] += 1
        print('  %-9s pass->pass %4d   FAIL->pass %4d   pass->FAIL %4d   fail->fail %4d'
              % (name, t[(True, True)], t[(False, True)], t[(True, False)], t[(False, False)]))
    print('  FAIL->pass is what the change bought; pass->FAIL is what it cost.')

    # which gates, specifically
    print('\n  geometry failures by cause:')
    for lbl, src in (('before', b), (a.label, c)):
        cause = collections.Counter()
        for k in keys:
            for x in geometry_fail(src[k]):
                cause[x.split()[0] + (' polar' if 'polar' in x else '')] += 1
        print('    %-8s %s' % (lbl, dict(sorted(cause.items())) or 'none'))

    # ------------------------------------------------------- did it cost anything
    print('\nthe control -- structures that were already clean before:')
    ok = [k for k in keys if not geometry_fail(b[k])]
    print('  %d of %d were clean; %d of those are still clean'
          % (len(ok), len(keys), sum(1 for k in ok if not geometry_fail(c[k]))))
    for col in ('ddg', 'motif_rmsd_relaxed', 'post_min_motif_receptor_dist'):
        d = [f(c[k], col) - f(b[k], col) for k in ok
             if f(b[k], col) is not None and f(c[k], col) is not None]
        if d:
            print('    %-30s median delta %+.3f  (worst %+.3f)'
                  % (col, st.median(d), max(d, key=abs)))


if __name__ == '__main__':
    main()
