#!/usr/bin/env python3
'''Re-read the synthesis picks against a different relax protocol.

WHY THIS EXISTS. `recommended.csv`'s 8 macrocycles were chosen from the UNRESTRAINED relax
(runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED). The ring-restrained re-relax changes the pose every one of those
numbers was measured on, so the picks are not automatically still the picks. This answers three
questions per pick, and nothing else:

  * does it still pass the gates, in BOTH arms?
  * what did its ddG and torsion energy do?
  * is it still in the new selected.csv, and where does it rank now?

The pairing is per structure on (relax_arm, target, scaffold, build_arm, structure) -- the same
key compare_relax_protocols.py uses, and the same standing rule: a before/after number is only a
number if the "before" came from the same function on the same structure.

Gates are imported from analyze_relax, never restated.

Usage:
  compare_picks.py --before runs/4-results/2026-12-16_i1-unrestrained.SUPERSEDED --after runs/4-results/2026-12-18_i1-short-ring-restrained.FINAL
'''
import argparse
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from analyze_relax import geometry_fail, receptor_fail, f   # noqa: E402

ARM = 'tight'          # the conservative arm: the one that did not buy dG by moving the motif


def load(run):
    '''-> {(arm, target, scaffold, build_arm, structure): row}, plus torsion if present.'''
    rows = {}
    path = os.path.join(run, 'relaxed.csv')
    if not os.path.exists(path):
        raise SystemExit('%s: no relaxed.csv -- run relax_rescore.py --collect first' % run)
    for r in csv.DictReader(open(path)):
        rows[(r['relax_arm'], r['target'], r['scaffold'], r['build_arm'], r['structure'])] = r
    # torsion.csv does not carry target/scaffold/build_arm -- it carries `label`, the chunk dir
    # name <arm>__<target>__<scaffold>__<route>__<build_arm>__cNNNN. Rebuild the key from it
    # rather than joining on `structure`, which is not unique across targets or arms.
    tpath = os.path.join(run, 'torsion.csv')
    if os.path.exists(tpath):
        for t in csv.DictReader(open(tpath)):
            parts = t['label'].split('__')
            if len(parts) < 6:
                continue
            arm, tgt, scaf, _route, barm = parts[0], parts[1], parts[2], parts[3], parts[4]
            k = (arm, tgt, scaf, barm, t['structure'])
            if k in rows:
                rows[k]['_torsion'] = t.get('torsion', '')
    return rows


def clean(rows, key):
    '''Clean means: present, and failing neither gate family, in BOTH arms.'''
    arm, tgt, scaf, barm, st = key
    for a in ('loose', 'tight'):
        r = rows.get((a, tgt, scaf, barm, st))
        if r is None or geometry_fail(r) or receptor_fail(r):
            return False
    return True


def selected_rank(run):
    '''-> {structure: rank} from selected.csv, in file order (it is written ranked).'''
    path = os.path.join(run, 'selected.csv')
    if not os.path.exists(path):
        return None
    out = {}
    for i, r in enumerate(csv.DictReader(open(path)), 1):
        out.setdefault((r['target'], r['structure']), i)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--before', required=True)
    ap.add_argument('--after', required=True)
    ap.add_argument('--picks', help='default <before>/recommended.csv')
    a = ap.parse_args()
    picks_path = a.picks or os.path.join(a.before, 'recommended.csv')
    before, after = load(a.before), load(a.after)
    rank_b, rank_a = selected_rank(a.before), selected_rank(a.after)

    print('the synthesis picks under the ring-restrained relax')
    print('before: %s' % a.before)
    print('after:  %s   (arm shown: %s)' % (a.after, ARM))
    print()
    hdr = ('%-34s %-5s  %9s %9s   %7s %7s   %-11s %-11s' %
           ('pick', 'tier', 'ddg b', 'ddg a', 'tors b', 'tors a', 'clean b/a', 'rank b->a'))
    print(hdr)
    print('-' * len(hdr))
    survived, lost, missing = 0, [], []
    for p in csv.DictReader(open(picks_path)):
        key = (ARM, p['target'], 'short', p['build_arm'], p['structure'])
        rb, ra = before.get(key), after.get(key)
        if ra is None:
            missing.append(p['structure'])
            print('%-34s %-5s  %9s %9s   %7s %7s   %-11s %s'
                  % (p['structure'][:34], p['tier'], '-', '-', '-', '-', '-',
                     'NOT IN THE AFTER RUN'))
            continue
        cb, ca = clean(before, key), clean(after, key)
        survived += 1 if ca else 0
        if cb and not ca:
            lost.append(p['structure'])
        kb = (p['target'], p['structure'])
        print('%-34s %-5s  %9.1f %9.1f   %7s %7s   %-11s %s->%s'
              % (p['structure'][:34], p['tier'],
                 f(rb, 'ddg') if rb else float('nan'), f(ra, 'ddg'),
                 rb.get('_torsion', '-') if rb else '-', ra.get('_torsion', '-'),
                 '%s/%s' % ('yes' if cb else 'NO', 'yes' if ca else 'NO'),
                 (rank_b or {}).get(kb, '-'), (rank_a or {}).get(kb, '-')))
    print()
    print('%d of 8 picks still clean in both arms under the restrained relax.' % survived)
    if lost:
        print('LOST (clean before, not after): %s' % ', '.join(lost))
    if missing:
        print('NOT PRESENT in the after run: %s' % ', '.join(missing))
    print()
    print('Reminder: a pick is a BASIN representative, and cluster_size is in recommended.csv.')
    print('A deep basin at slightly worse ddG still beats a singleton for synthesis.')


if __name__ == '__main__':
    main()
