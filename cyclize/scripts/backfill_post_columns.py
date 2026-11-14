#!/usr/bin/env python3
'''Backfill the post_* columns that did not exist when a relax run was scored.

WHY. `relax_rescore.py --collect` writes the CURRENT `FIELDS` list using `r.get(k, '')`, so a
column added to the code after a run finished appears in that run's `relaxed.csv` **as a header
with an empty value in every row**. A header that looks complete but carries no data is exactly
the shape of the mismatches this project has had to retract before, so it is filled in rather than
left to be discovered by whoever next tries to apply the gate.

Four columns were added 2026-11-13, after array 51808648:

  post_min_motif_receptor_dist   motif residues only vs receptor   -- gate 2.2 A (motif_clash)
  post_min_added_receptor_dist   added residues only vs receptor   -- gate 3.0 A (clash)
  post_ss_chi3                   |CB-SG-SG-CB|                     -- gate 60-120 deg (SS_CHI3)
  post_n_bad_chirality           unexpected D residues             -- gate 0

Without the first two the production receptor gate CANNOT be applied to a relaxed pose at all:
`post_min_receptor_dist` is a single all-atom minimum, and production applies two different
thresholds to two different residue subsets. Without `post_ss_chi3` the disulfide gate is only
half checked (SS_DIST but not SS_CHI3), and chirality is not re-checked after the relax at all.

No Rosetta is re-run: every quantity is measured from the relaxed PDBs already on disk, with the
same validate functions `relax_rescore.run_chunk` calls, so backfilled rows and freshly scored
rows are directly comparable. The receptor distances use numpy only to make 630 structures x ~1M
atom pairs tractable in one process; the result is the same minimum `struct.dist` would give.

Usage:  backfill_post_columns.py --run runs/<dir>            # rewrites that run's relaxed.csv
        backfill_post_columns.py --run runs/<dir> --dry-run  # report, write nothing
'''
import argparse
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CYC = os.path.dirname(HERE)
sys.path.insert(0, CYC)
sys.path.insert(0, HERE)

from cyclize import struct, validate  # noqa: E402
import interface  # noqa: E402
from relax_rescore import context, pinned_of, RECEPTOR_CHAIN  # noqa: E402

BACKFILL = ['post_min_motif_receptor_dist', 'post_min_added_receptor_dist',
            'post_ss_chi3', 'post_n_bad_chirality']


def coords(residues):
    return np.array([a for r in residues for a in r.atoms.values()], dtype=float)


def closest(sub, rec_xyz):
    '''-> min heavy-atom distance between `sub` and the receptor, or None if `sub` is empty.'''
    if not sub or not len(rec_xyz):
        return None
    d = coords(sub)
    if not len(d):
        return None
    # (n,1,3) - (1,m,3) would allocate n*m*3; chunk over the smaller design side instead.
    best = np.inf
    for i in range(0, len(d), 64):
        blk = d[i:i + 64]
        best = min(best, float(np.sqrt(((blk[:, None, :] - rec_xyz[None, :, :]) ** 2)
                                       .sum(-1)).min()))
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True, help='run directory holding chunks.json + relaxed.csv')
    ap.add_argument('--dry-run', action='store_true')
    a = ap.parse_args()
    run = os.path.abspath(a.run)
    chunks = json.load(open(os.path.join(run, 'chunks.json')))
    csv_path = os.path.join(run, 'relaxed.csv')
    rows = list(csv.DictReader(open(csv_path)))
    # `structure` alone is NOT a primary key: it is '<variant>__<stem>' and the variant id carries
    # scaffold and route but NOT target and NOT build_arm, so the same string occurs in several
    # cells -- 630 ssapp rows hold only 215 distinct values. Keying on it collapses the two
    # restraint arms AND the omega/loop7 build arms onto one row, which silently backfills a
    # structure using another cell's plan (a different motif offset). Key on the full tuple.
    def rowkey(r):
        return (r['relax_arm'], r['target'], r['scaffold'], r['route'], r['build_arm'],
                r['structure'])
    by_key = {rowkey(r): r for r in rows}
    if len(by_key) != len(rows):
        sys.exit('relaxed.csv: %d rows collapse to %d keys -- the key is not unique, stopping'
                 % (len(rows), len(by_key)))

    done = missing = skipped = 0
    cache = {}
    for idx, c in enumerate(chunks):
        ckey = (c['target'], c['scaffold'], c['build_arm'])
        # The relaxed PDB must come from THIS chunk's work dir. A global basename -> path map has
        # the same collision as the row key above: two cells can hold relaxed/<same name>.pdb.
        label = '%s__%s__%s__%s__%s' % (c['relax_arm'], c['target'], c['scaffold'], c['route'],
                                        c['build_arm'])
        rdir = os.path.join(run, '%s__c%04d' % (label, idx), 'relaxed')
        for it in c['items']:
            key = '%s__%s' % (it['variant'], it['structure'][:-4])
            row = by_key.get((c['relax_arm'], c['target'], c['scaffold'], c['route'],
                              c['build_arm'], key))
            pdb = os.path.join(rdir, key + '.pdb')
            if row is None or not os.path.exists(pdb):
                skipped += 1
                continue
            if all(row.get(k) not in ('', None) for k in BACKFILL):
                continue
            if ckey not in cache:
                cache[ckey] = context(*ckey)
            _, _, plans = cache[ckey]
            plan = plans.get(it['variant'])
            if plan is None:
                missing += 1
                continue
            _, offset = pinned_of(plan)
            try:
                pose = struct.read(pdb)
                des = struct.chain_residues(pose, interface.PEP_CHAIN)
                rec = struct.chain_residues(pose, RECEPTOR_CHAIN)
            except (struct.StructError, ValueError):
                missing += 1
                continue
            rec_xyz = coords(rec)
            mlo, mhi = offset + 1, offset + plan['n']
            motif = [d for d in des if mlo <= d.num <= mhi]
            added = [d for d in des if not mlo <= d.num <= mhi]
            m, ad = closest(motif, rec_xyz), closest(added, rec_xyz)
            row['post_min_motif_receptor_dist'] = round(m, 2) if m is not None else ''
            row['post_min_added_receptor_dist'] = round(ad, 2) if ad is not None else ''
            g = validate.closure_geometry(des, c['route'])
            row['post_ss_chi3'] = round(g['ss_chi3'], 1) if g['ss_chi3'] is not None else ''
            lo, hi = plan['motif_range']
            expect_d = {i for i in range(1, plan['last'] + 1) if not lo <= i <= hi}
            row['post_n_bad_chirality'] = sum(
                1 for r_ in validate.d_residues(des) if r_.num not in expect_d)
            done += 1
            if done % 100 == 0:
                print('  %d...' % done, flush=True)

    print('backfilled %d rows (%d unreadable, %d not in this table)' % (done, missing, skipped))
    if a.dry_run:
        print('--dry-run: nothing written')
        return
    fields = list(rows[0].keys())
    with open(csv_path, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print('wrote %s' % csv_path)


if __name__ == '__main__':
    main()
