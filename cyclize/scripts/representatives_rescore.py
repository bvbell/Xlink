#!/usr/bin/env python3
'''Reduce a rescore.csv selection to one structure per conformational cluster.

WHY. Every variant ran 50 independent GenKIC trajectories on ONE fixed sequence, and most land in
the same basin (scripts/degeneracy.py measured this). Relaxing all 50 members of a cluster is 50x
the cost for one answer -- the rule scripts/representatives.py already states for the archived
layout. This is the same reduction, applied to the tree the geometry test actually writes and to
the selection relax_rescore.py actually reads.

WHAT IT EMITS. A CSV with rescore.csv's EXACT schema, holding only the representative rows, so it
drops straight into `relax_rescore.py --plan --rescore <this file>` with no change to that script.
A sidecar <out>.clusters.csv records every cluster's size and spread, which is what makes the
reduction auditable: a representative stands for `size` structures, and the relax result for it
should be read as the basin's result, not as one design's.

THE SELECTION is relax_rescore.selected() itself, imported rather than reimplemented -- the
placement-independent gates only. The receptor gates cannot choose what to relax, since judging
them is the point of the relax.

CAVEAT when comparing cohorts. The 431-structure cohort was relaxed WITHOUT this reduction, so a
count from a deduplicated run is not comparable to a count from that one. Compare rates within a
cluster-weighted population, or re-reduce the 431 the same way before putting the two side by side.
'''
import argparse
import collections
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CYC = os.path.dirname(HERE)
sys.path.insert(0, HERE)
sys.path.insert(0, CYC)

from cyclize import struct                                    # noqa: E402
from degeneracy import backbone, cluster, pairwise_rmsd       # noqa: E402
from relax_rescore import selected                            # noqa: E402

# Must match relax_rescore.run_chunk's src_dir, or the paths built here point at nothing.
GROUP = ('target', 'scaffold', 'arm', 'route', 'variant')


def cell_dir(geom_test, r):
    tag = 'amide' if r['route'] == 'amide' else 'ss'
    return os.path.join(geom_test, '%s__%s__%s__%s'
                        % (r['target'], r['scaffold'], r['arm'], tag))


def reduce_rows(rows, geom_test, cutoff):
    '''-> (representative rows, cluster manifest rows).'''
    groups = collections.defaultdict(list)
    for r in rows:
        groups[tuple(r[k] for k in GROUP)].append(r)

    reps, manifest = [], []
    for key in sorted(groups):
        members = sorted(groups[key], key=lambda r: r['structure'])
        paths = [os.path.join(cell_dir(geom_test, r), r['variant'], r['structure'])
                 for r in members]
        coords, keep = [], []
        for r, p in zip(members, paths):
            try:
                coords.append(backbone(p)[1])
                keep.append(r)
            except (struct.StructError, OSError) as e:
                # Not silently dropped: a structure that passed the gates but cannot be read here
                # is a real inconsistency and belongs in the log, not in a quiet skip.
                print('  unreadable, dropped: %s (%s)' % (p, e))
        if not keep:
            continue
        # A single member needs no clustering, and pairwise_rmsd on n=1 is a wasted SVD.
        if len(keep) == 1:
            groups_out = [(0, [0])]
            d = None
        else:
            d = pairwise_rmsd(coords)
            groups_out = [(c, m) for c, m in cluster(d, cutoff)]
        for rank, (_centre, idx) in enumerate(groups_out):
            best = min(idx, key=lambda i: float(keep[i]['motif_rmsd'] or 'inf'))
            reps.append(keep[best])
            spread = 0.0 if d is None else max(float(d[best, i]) for i in idx)
            manifest.append(dict(zip(GROUP, key), cluster=rank, size=len(idx),
                                 representative=keep[best]['structure'],
                                 max_rmsd_to_rep=round(spread, 3),
                                 motif_rmsd=keep[best]['motif_rmsd'],
                                 members=' '.join(keep[i]['structure'] for i in sorted(idx))))
    return reps, manifest


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--rescore', required=True, help='rescore.csv from rescore_geom_test.py')
    ap.add_argument('--geom-test', required=True, help='the build tree those rows were scored from')
    ap.add_argument('--out', required=True, help='destination CSV, rescore.csv schema')
    ap.add_argument('--no-chirality-gate', action='store_true',
                    help='no-op since 2026-12-31: exempt is now the default')
    ap.add_argument('--chirality-gate', action='store_true',
                    help='pass through to relax_rescore.selected(): REJECT designs carrying '
                         'an unexpected D residue. Off by default since 2026-12-31.')
    ap.add_argument('--cutoff', type=float, default=1.0,
                    help='backbone RMSD (A) within which two structures are one conformation; '
                         'representatives.py has used 1.0 throughout')
    a = ap.parse_args()

    fields = next(csv.reader(open(a.rescore)))
    rows = selected(a.rescore, exempt_chirality=not a.chirality_gate)
    reps, manifest = reduce_rows(rows, a.geom_test, a.cutoff)

    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        w.writerows(reps)
    mpath = a.out + '.clusters.csv'
    with open(mpath, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
        w.writeheader()
        w.writerows(manifest)

    singles = sum(1 for m in manifest if m['size'] == 1)
    print('\n%d selected -> %d representatives at %.2f A (%d singletons), %.1fx reduction'
          % (len(rows), len(reps), a.cutoff, singles, len(rows) / float(len(reps) or 1)))
    print('wrote %s\n      %s' % (a.out, mpath))
    by_cell = collections.Counter()
    for m in manifest:
        by_cell[(m['target'], m['scaffold'], m['arm'])] += 1
    for k in sorted(by_cell):
        n = sum(1 for r in rows if (r['target'], r['scaffold'], r['arm']) == k)
        print('  %-10s %-7s %-6s %5d -> %4d' % (k + (n, by_cell[k])))


if __name__ == '__main__':
    main()
