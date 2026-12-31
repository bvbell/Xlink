#!/usr/bin/env python3
'''Choose the top N designs from EACH cohort, on one consistent rule, with sequences.

WHY A SCRIPT. "The winners" had been four different hand-reads of four differently-shaped
selected.csv files. This applies one rule to all four and writes winners.csv, so the next
person can see which rule produced the list rather than inferring it from the list.

THE RULE, and it is the project's existing one, not a new one:
  gate    geometry AND receptor clean in BOTH arms -- i.e. membership in the cohort's
          selected.csv, which analyze_relax.py already wrote. This script never re-gates;
          re-stating a gate is the 2026-11-06 defect that retired two results.
  rank    (ddg_tight, torsion_tight), both minimised, exactly analyze_relax.rank_key.
          Tight is the conservative arm -- the one that did not buy its interface by
          letting the pharmacophore slide.
  report  dG_vs_native, cluster size, sequence.

BOTH ORDERINGS ARE PRINTED, ALWAYS, and that is the point of the script.

It is tempting to say dG_vs_native cannot reorder anything because the native is a
per-(target, scaffold, arm) constant. The constant part is true -- dG_separated minus
dG_vs_native is exactly -42.698 on all 59 apj_i1 rows -- but the conclusion is FALSE, and
analyze_relax.py carried the wrong version of this reasoning until 2026-12-30. The selection
does not rank on dG_separated. It ranks on `ddg`, a DIFFERENT estimator: the Ddg filter at
repeats=1, which interface.py itself calls "single-shot and noisy". dG_vs_native is built on
InterfaceAnalyzer's dG_separated. The two disagree on the same row (ddg -43.04 vs dG_sep
-39.99), so the two orderings differ even inside ONE cell.

It is not a cosmetic difference. On the 431 ssapp half the raw-ddG top 5 is mostly `medium`
designs at +9.5 to +11.5 vs native, while the dG_vs_native top 5 is `short` designs at +1.4
to +3.8 -- because the `medium` native is itself much deeper (-52.9 vs -43.8), so a medium
design can look stronger on an unreferenced number while sitting further from the thing it
has to beat. Ranking a cohort that spans scaffolds on raw ddG compares reference states.

So: rank with the project's existing key so this list is continuous with every earlier
selection, and print the dG_vs_native ordering next to it whenever they differ. Where they
differ, prefer the referenced one for any CROSS-cohort or cross-scaffold claim.

COHORTS ARE NOT RUN DIRS. Two of the four are a target-filtered view of a run that holds
both targets, and the i1 uOR rows must come from the no-chirality-gate run rather than the
production one (user decision 2026-12-29); those two uOR tables are NOT supersets of one
another and must never be merged. That mapping is the TARGET field below.

  /home/groups/possu/miniconda/bin/python3 scripts/choose_winners.py [--top 5]
'''
import argparse
import collections
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUNS = os.path.join(ROOT, 'runs')

# name, run dir, target filter (None = take every row), one-line standing caveat
#
# REPOINTED 2026-12-31. The two 431 entries were `None` (take every row) and so carried their
# own uOR halves -- which were selected with the chirality gate ON, before standing decision 9
# became the default. Those uOR rows are SUPERSEDED by the 431-uor cohort below, which re-ran
# the same ring-held protocol over the 250 uOR structures the gate had allowed and the 176 it
# had not. The 431 entries are now apj-ONLY, so no reader can pick up a gated uOR row by
# accident, and the two tables are never merged -- the same rule the i+1 pair follows.
COHORTS = [
    ('431-amide', '4-results/2026-12-30_431-amide-ring-restrained.FINAL', 'apj',
     'Ring-held as of 2026-12-30, so every cohort shares one relax protocol. apj only since 2026-12-31.'),
    ('431-ssapp', '4-results/2026-12-30_431-ssapp-ring-restrained.FINAL', 'apj',
     'Disulfide, apj half. Ring-held at k=16, chemically sound, but 0 of 54 beat native. KEPT (user, 2026-12-31).'),
    ('431-uor', '4-results/2026-12-31_431-uor-no-chirality-gate.FINAL', None,
     'The 431 uOR half, BOTH routes, chirality gate exempt. Replaces the uOR rows of the two above.'),
    ('i1-apj', '4-results/2026-12-18_i1-short-ring-restrained.FINAL', 'apj_i1',
     'The lead branch. Ring-held, `short` only; rows are BASINS, so read cluster size.'),
    ('i1-uor', '4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL', 'uor_i1',
     'Chirality gate EXEMPT (inherited D-PHE106). Motif definition rests on a scan of the D model.'),
]


def f(r, k):
    try:
        return float(r[k])
    except (KeyError, TypeError, ValueError):
        return None


def load(run, target):
    sel = os.path.join(RUNS, run, 'selected.csv')
    rows = [r for r in csv.DictReader(open(sel))
            if target is None or r['target'] == target]
    seqs = {}
    spath = os.path.join(RUNS, run, 'sequences.csv')
    if os.path.exists(spath):
        for s in csv.DictReader(open(spath)):
            seqs[(s['target'], s['build_arm'], s['structure'])] = s
    for r in rows:
        s = seqs.get((r['target'], r['build_arm'], r['structure']))
        r['_seq'] = s['sequence'] if s else ''
        r['_added'] = s['added'] if s else ''
    return rows


def rank_key(r):
    '''analyze_relax.py's rank_key. A missing torsion sorts last rather than as 0.0, so a
    cohort with a half-built sidecar cannot win on the strength of the missing column.'''
    t = f(r, 'torsion_tight')
    return (f(r, 'ddg_tight'), float('inf') if t is None else t)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--top', type=int, default=5)
    ap.add_argument('--out', default=os.path.join(RUNS, '5-analysis',
                                                  '2026-12-30_cohort-winners', 'winners.csv'))
    a = ap.parse_args()
    os.makedirs(os.path.dirname(a.out), exist_ok=True)

    allw = []
    for name, run, target, caveat in COHORTS:
        rows = load(run, target)
        missing_t = sum(1 for r in rows if f(r, 'torsion_tight') is None)
        missing_n = sum(1 for r in rows if f(r, 'dG_vs_native_tight') is None)
        rows.sort(key=rank_key)
        top = rows[:a.top]

        print('=' * 94)
        print('%s   %d clean  ->  top %d' % (name, len(rows), len(top)))
        print('  %s' % caveat)
        if missing_t:
            print('  WARNING: %d of %d rows have no torsion -- they sort last, not first.'
                  % (missing_t, len(rows)))
        if missing_n:
            print('  WARNING: %d of %d rows have no dG_vs_native.' % (missing_n, len(rows)))
        print('=' * 94)
        print('    %-46s %5s %7s %7s %8s  %s'
              % ('design', 'size', 'ddg', 'torsion', 'vs_nat', 'sequence'))
        for i, r in enumerate(top, 1):
            t, n = f(r, 'torsion_tight'), f(r, 'dG_vs_native_tight')
            print('  %d %-46s %5s %7.1f %7s %8s  %s'
                  % (i, r['structure'][:46], r.get('cluster_size', '1'), f(r, 'ddg_tight'),
                     '%.1f' % t if t is not None else '-',
                     '%+.1f' % n if n is not None else '-', r['_seq']))
            allw.append(dict(cohort=name, rank=i, ranked_by='ddg',
                             **{k: v for k, v in r.items() if not k.startswith('_')},
                             sequence=r['_seq'], added=r['_added']))

        # Where the two orderings disagree, the raw-ddG ranking is comparing reference states.
        withn = [r for r in rows if f(r, 'dG_vs_native_tight') is not None]
        if withn:
            byn = sorted(withn, key=lambda r: f(r, 'dG_vs_native_tight'))[:a.top]
            # Written to the SAME csv under ranked_by='dG_vs_native' so the deck can render the
            # two orderings side by side without hardcoding either. Hardcoding this table on a
            # slide is precisely the defect this script exists to document.
            for i, r in enumerate(byn, 1):
                allw.append(dict(cohort=name, rank=i, ranked_by='dG_vs_native',
                                 **{k: v for k, v in r.items() if not k.startswith('_')},
                                 sequence=r['_seq'], added=r['_added']))
            if [r['structure'] for r in byn] != [r['structure'] for r in top]:
                cells = {(r['target'], r['scaffold']) for r in rows}
                print('  NOTE: ranking by the REFERENCED score gives a different top %d.' % a.top)
                print('        ddg (ranked above) is the Ddg filter at repeats=1, single-shot and')
                print('        noisy; dG_vs_native is dG_separated minus this cell\'s native. They')
                print('        disagree even within one cell -- and this cohort spans %d.'
                      % len(cells))
                if len(cells) > 1:
                    print('        ACROSS %d cells the raw ddG column is comparing different'
                          % len(cells))
                    print('        reference states, so PREFER the list below for this cohort:')
                for i, r in enumerate(byn, 1):
                    print('    %d %-46s  vs_nat %+7.1f   ddg %7.1f'
                          % (i, r['structure'][:46], f(r, 'dG_vs_native_tight'),
                             f(r, 'ddg_tight')))
        print()

    keys = sorted({k for w in allw for k in w})
    head = ['cohort', 'ranked_by', 'rank', 'target', 'scaffold', 'build_arm',
            'structure', 'sequence']
    head += [k for k in keys if k not in head]
    with open(a.out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=head)
        w.writeheader()
        for x in allw:
            w.writerow(x)
    print('wrote %s (%d rows)' % (a.out, len(allw)))

    best = collections.OrderedDict()
    for w in allw:
        if w['rank'] == 1 and w['ranked_by'] == 'ddg':
            best[w['cohort']] = w
    print('\nONE WINNER PER COHORT')
    for name, w in best.items():
        n = w.get('dG_vs_native_tight')
        print('  %-11s %-44s ddg %7s  vs_native %s'
              % (name, w['structure'][:44], w['ddg_tight'],
                 ('%+.1f' % float(n)) if n else '-'))


if __name__ == '__main__':
    main()
