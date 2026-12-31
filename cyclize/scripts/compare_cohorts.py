#!/usr/bin/env python3
'''Put the 431 cohort and the i+1 cohort on the same unit, then compare them.

WHY THIS SCRIPT EXISTS. The two relax runs are not count-comparable as they sit on
disk. The 431 cohort relaxed EVERY structure that passed the placement-independent
gates; the i+1 cohort relaxed one representative per conformational cluster. A row
in one table is a design, a row in the other is a basin, and the two differ by 4.4x
unevenly across cells. Quoting "431 vs 336" or "64 survivors vs 431" compares
nothing.

HOW IT IS MADE COMPARABLE. Both ways, because neither alone is honest:

  designs   every 431 row counts 1; every i1 row counts its cluster size. This is
            the unit the 431 cohort was already reported in.
  basins    the 431 selection is reduced by scripts/representatives_rescore.py at
            the SAME 1.0 A cutoff (431 -> 222, see runs/5-analysis/2026-12-18_cohort-comparison/),
            and only its representatives are counted; every i1 row counts 1.

The basin reduction of the 431 is a post-hoc relabelling of an existing relax, not
a re-run: all 431 were relaxed, so the representative's own relax result is read.
That is the as-is control the cohort comparison needs -- the "before" is recomputed
with the same function rather than read off a differently-defined column.

THE ONLY UNCONFOUNDED COMPARISON IS amide/apj. Three confounds, all reported but
none of them removable by arithmetic:
  route   the 431 cohort is 315 ssapp + 116 amide; i1 is amide only. The ssapp half
          was relaxed before the ring-constraint fix mattered to it (dslf_fa13
          carries weight in ref2015, so its disulfide was held) while the amide half
          had to be re-run to be held at all. Compare amide to amide.
  target  uOR carries defect B (D-PHE106) in both cohorts and is uninterpretable.
  cell    i1 has no `base` arm and its `medium` scaffold is dead (2 of 117 clear).

GATES are imported from analyze_relax, not restated here. Restating a gate is the
bug that produced the retracted 2026-11-06 disulfide verdict.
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

RUNS = os.path.join(os.path.dirname(HERE), 'runs')

# (target, scaffold, build_arm, structure) is unique within a cohort: `structure`
# embeds the variant, which embeds the route.
KEY = ('target', 'scaffold', 'build_arm', 'structure')


def read(path, **extra):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        r.update(extra)
    return rows


def cluster_sizes(manifest):
    '''-> {key: size} from a representatives_rescore.py sidecar manifest.'''
    out = {}
    for c in csv.DictReader(open(manifest)):
        k = (c['target'], c['scaffold'], c['arm'],
             '%s__%s' % (c['variant'], c['representative'][:-4]))
        out[k] = int(c['size'])
    return out


def pair_arms(rows):
    '''-> [(key, loose_row, tight_row)] for structures relaxed in both arms.'''
    by = collections.defaultdict(dict)
    for r in rows:
        by[tuple(r[x] for x in KEY)][r['relax_arm']] = r
    out, dropped = [], 0
    for k, v in sorted(by.items()):
        if len(v) == 2:
            out.append((k, v['loose'], v['tight']))
        else:
            dropped += 1
    if dropped:
        print('  WARNING: %d structures missing an arm, dropped' % dropped)
    return out


def ring_held(run):
    '''Was this run relaxed with the ring restrained? Read from the run, not from memory.

    The sbatch script echoes `ring restraints 1` into every task log and the PROVENANCE
    records RING_CST=1; either is evidence written by the run itself. A run dir with
    neither is reported as unrestrained, which is the safe direction: the claim that
    matters -- "both rows are now comparable" -- is the one that must be earned.
    '''
    prov = os.path.join(run, 'PROVENANCE')
    if os.path.exists(prov) and 'RING_CST=1' in open(prov).read():
        return True
    return False


class Cohort(object):
    def __init__(self, name, pairs, sizes, reps_only):
        self.name = name
        self.pairs = pairs
        self.sizes = sizes          # key -> basin size (1 if unclustered)
        self.reps_only = reps_only  # keys that are cluster representatives

    def weight(self, key, unit):
        '''Count of this row in the chosen unit.'''
        if unit == 'designs':
            return self.sizes.get(key, 1)
        return 1 if key in self.reps_only else 0


def classify(pairs):
    '''-> {key: (geometry_clean_both, receptor_clear_both)}.'''
    out = {}
    for k, lo, ti in pairs:
        out[k] = (not geometry_fail(lo) and not geometry_fail(ti),
                  not receptor_fail(lo) and not receptor_fail(ti))
    return out


def pct(n, d):
    return '%5.1f%%' % (100.0 * n / d) if d else '    -'


def tally(coh, unit, keep=None):
    '''-> (n, geometry-clean, receptor-clear, both) in the chosen unit.'''
    n = g = r = b = 0
    cls = classify(coh.pairs)
    for k, lo, ti in coh.pairs:
        if keep and not keep(k, lo):
            continue
        w = coh.weight(k, unit)
        if not w:
            continue
        gc, rc = cls[k]
        n += w
        g += w * gc
        r += w * rc
        b += w * (gc and rc)
    return n, g, r, b


def row(label, t):
    n, g, r, b = t
    return ('%-26s %7d  %7d %s  %7d %s  %7d %s'
            % (label, n, g, pct(g, n), r, pct(r, n), b, pct(b, n)))


HDR = ('%-26s %7s  %7s %6s  %7s %6s  %7s %6s'
       % ('', 'n', 'geom', 'ok', 'recept', 'ok', 'both', 'ok'))


def section(title):
    print('\n' + '=' * 78)
    print(title)
    print('=' * 78)


def ddg_stats(coh, keep=None):
    '''ddG of the TIGHT arm over rows clean on both gate families, both arms.'''
    cls = classify(coh.pairs)
    v = []
    for k, lo, ti in coh.pairs:
        if keep and not keep(k, lo):
            continue
        if all(cls[k]) and f(ti, 'ddg') is not None:
            v.append(f(ti, 'ddg'))
    v.sort()
    if not v:
        return None
    return (len(v), v[0], st.median(v), v[-1])


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=os.path.join(RUNS, '_analysis', '5-analysis/2026-12-18_cohort-comparison'),
                    help='directory holding representatives_431.csv.clusters.csv; '
                         'summary.csv is written here')
    ap.add_argument('--ssapp', default=os.path.join(RUNS, '4-results/2026-11-10_431-disulfide.FINAL'))
    ap.add_argument('--amide', default=os.path.join(RUNS, '4-results/2026-11-13_431-amide.FINAL'))
    ap.add_argument('--i1', default=os.path.join(RUNS, '4-results/2026-12-16_i1-unrestrained.SUPERSEDED'))
    ap.add_argument('--rescore-431',
                    default=os.path.join(RUNS, '3-gates/2026-11-06_main-cohort/rescore.csv'))
    ap.add_argument('--rescore-i1',
                    default=os.path.join(RUNS, '3-gates/2026-12-16_i1-sweep/rescore.csv'))
    a = ap.parse_args()

    # ---------------------------------------------------------------- load
    c431_rows = (read(os.path.join(a.ssapp, 'relaxed.csv'))
                 + read(os.path.join(a.amide, 'relaxed.csv')))
    i1_rows = read(os.path.join(a.i1, 'relaxed.csv'))

    sizes431 = cluster_sizes(os.path.join(a.out, 'representatives_431.csv.clusters.csv'))
    sizes_i1 = cluster_sizes(os.path.join(a.i1, 'representatives.csv.clusters.csv'))

    c431 = Cohort('431', pair_arms(c431_rows),
                  sizes={},                       # every row is its own design
                  reps_only=set(sizes431))        # basins = the 222 representatives
    i1_pairs = pair_arms(i1_rows)
    i1 = Cohort('i+1', i1_pairs,
                sizes=sizes_i1,                   # a row stands for `size` designs
                reps_only=set(k for k, _, _ in i1_pairs))   # every row IS a basin

    missing = [k for k, _, _ in i1.pairs if k not in sizes_i1]
    if missing:
        print('WARNING: %d i1 rows have no cluster entry, weighted as 1' % len(missing))

    print('loaded: 431 cohort %d structures (%d relaxed rows), of which %d are '
          'cluster representatives at 1.0 A'
          % (len(c431.pairs), len(c431_rows), len(c431.reps_only)))
    print('        i+1 cohort %d structures (%d relaxed rows), standing for %d designs'
          % (len(i1.pairs), len(i1_rows), sum(sizes_i1.get(k, 1) for k, _, _ in i1.pairs)))

    amide = lambda k, r: r['route'] == 'amide'                      # noqa: E731
    apj = lambda k, r: r['target'].startswith('apj')                # noqa: E731
    amide_apj = lambda k, r: amide(k, r) and apj(k, r)              # noqa: E731
    apj_short = lambda k, r: amide_apj(k, r) and k[1] == 'short'    # noqa: E731

    # --------------------------------------------------- 1. the whole cohorts
    section('1. WHOLE COHORTS, both units. Read the units, not the raw numbers.')
    for unit in ('designs', 'basins'):
        print('\n  unit = %s' % unit)
        print(HDR)
        print(row('  431 cohort (all)', tally(c431, unit)))
        print(row('  i+1 cohort (all)', tally(i1, unit)))
    print('\n  geom   = placement-independent gates clean in BOTH arms after relax')
    print('  recept = motif and added-residue clearance in BOTH arms')
    print('  both   = the selection criterion; analyze_relax.py\'s `selected.csv`')

    # ------------------------------------------- 2. the comparison that holds
    section('2. amide / apj ONLY -- the one comparison without a route or target confound')
    for unit in ('designs', 'basins'):
        print('\n  unit = %s' % unit)
        print(HDR)
        print(row('  431 amide/apj', tally(c431, unit, amide_apj)))
        print(row('  i+1 amide/apj', tally(i1, unit, amide_apj)))
        print(row('  431 amide/apj/short', tally(c431, unit, apj_short)))
        print(row('  i+1 amide/apj/short', tally(i1, unit, apj_short)))

    # ------------------------------------------------------- 3. by route/target
    section('3. THE CONFOUNDS, shown rather than averaged away (unit = designs)')
    print(HDR)
    for lbl, coh, keep in (('431 ssapp', c431, lambda k, r: r['route'] == 'ssapp'),
                           ('431 amide', c431, amide),
                           ('431 apj', c431, apj),
                           ('431 uor', c431, lambda k, r: not apj(k, r)),
                           ('i+1 apj_i1', i1, apj),
                           ('i+1 uor_i1', i1, lambda k, r: not apj(k, r))):
        print(row('  ' + lbl, tally(coh, 'designs', keep)))
    print('\n  uOR is uninterpretable in BOTH cohorts (D-PHE106), so its rows are')
    print('  shown for completeness and should not carry a conclusion.')

    # ------------------------------------------------------------ 4. per cell
    section('4. BY CELL (unit = basins, amide only)')
    print('%-10s %-24s %7s %7s %7s' % ('cohort', 'cell', 'basins', 'geom', 'both'))
    for coh in (c431, i1):
        cells = collections.defaultdict(lambda: [0, 0, 0])
        cls = classify(coh.pairs)
        for k, lo, ti in coh.pairs:
            if lo['route'] != 'amide' or not coh.weight(k, 'basins'):
                continue
            c = cells['%s/%s/%s' % (k[0], k[1], k[2])]
            gc, rc = cls[k]
            c[0] += 1
            c[1] += gc
            c[2] += (gc and rc)
        for cell in sorted(cells):
            n, g, b = cells[cell]
            print('%-10s %-24s %7d %7d %7d' % (coh.name, cell, n, g, b))

    # ------------------------------------------------------------- 5. quality
    section('5. QUALITY OF WHAT SURVIVES -- ddG (tight arm) over the clean set')
    print('%-28s %7s %9s %9s %9s' % ('', 'n', 'best', 'median', 'worst'))
    for lbl, coh, keep in (('431 all', c431, None),
                           ('431 amide/apj', c431, amide_apj),
                           ('i+1 all', i1, None),
                           ('i+1 amide/apj', i1, amide_apj)):
        s = ddg_stats(coh, keep)
        if s:
            print('%-28s %7d %9.1f %9.1f %9.1f' % ((lbl,) + s))
        else:
            print('%-28s %7s' % (lbl, 0))
    print('\n  Counted per row, not per design: a ddG distribution over basins is the')
    print('  right one -- weighting it by basin size would just duplicate identical poses.')
    print('  Rosetta ddG on one relaxed pose; not a binding prediction.')

    # ------------------------------------------------- 6. ring damage, matched
    section('6. RING DAMAGE, the cost both cohorts paid (amide only, per relaxed row)')
    print('%-10s %-8s %7s %9s %9s %9s' % ('cohort', 'arm', 'n', 'geom ok', 'closure', 'omega>30'))
    for coh, rows in ((c431, c431_rows), (i1, i1_rows)):
        for arm in ('loose', 'tight'):
            sub = [r for r in rows if r['relax_arm'] == arm and r['route'] == 'amide']
            if not sub:
                continue
            ok = sum(1 for r in sub if not geometry_fail(r))
            clo = sum(1 for r in sub if any(x.startswith('closure') for x in geometry_fail(r)))
            omg = sum(1 for r in sub if any(x.startswith('omega') for x in geometry_fail(r)))
            print('%-10s %-8s %7d %9s %9d %9d'
                  % (coh.name, arm, len(sub), pct(ok, len(sub)), clo, omg))
    print('  Every input passed these gates, so all of it is relax damage.')
    # DERIVED, NEVER RESTATED. This footnote was three times a hardcoded sentence naming which
    # runs were ring-restrained, and three times it went stale the moment another cohort was
    # re-relaxed -- most recently on 2026-12-30, when it still called the 431 amide half
    # unrestrained hours after it had been re-run. Read it out of the run dirs instead.
    held = [(lbl, ring_held(d)) for lbl, d in
            (('431', a.amide), ('i+1', a.i1))]
    if all(h for _, h in held):
        print('  BOTH ROWS ARE RING-RESTRAINED (RING_CST=1), so this is now a cohort comparison')
        print('  and not a protocol one. Damage near zero means the restraint held the ring, not')
        print('  that the build produced a better ring; this says nothing about the build.')
    else:
        print('  THESE ROWS ARE NOT THE SAME PROTOCOL, so this is a protocol comparison wearing')
        print('  a cohort comparison\'s header. Ring restraint (RING_CST=1) by amide run dir:')
        for lbl, h in held:
            print('    %-5s %-18s %s' % (lbl, 'RING-RESTRAINED' if h else 'UNRESTRAINED',
                                         os.path.basename(a.amide if lbl == '431' else a.i1)))
        print('  A cohort that looks undamaged may simply have been held. Do not read the')
        print('  difference between these rows as a difference between the two branches.')

    # ------------------------------------------------- 7. end-to-end yield
    section('7. END-TO-END YIELD -- clean designs per structure BUILT')
    print('''  The rate the two branches should actually be judged on. Everything above
  conditions on having been relaxed, and the two cohorts enter the relax at very
  different rates: the i+1 branch was built to pass the build-stage gates more
  often, so a per-relaxed-row rate hides its whole advantage. Designs, not basins,
  because a built structure is a design.''')
    print('\n%-20s %9s %9s %9s %9s' % ('subset', 'built', 'selected', 'clean', 'per built'))
    for lbl, rescore, rkeep, coh, keep in (
            ('431 all', a.rescore_431, lambda r: True, c431, None),
            ('431 amide', a.rescore_431, lambda r: r['route'] == 'amide', c431, amide),
            ('431 amide/apj', a.rescore_431,
             lambda r: r['route'] == 'amide' and r['target'] == 'apj', c431, amide_apj),
            ('i+1 all', a.rescore_i1, lambda r: True, i1, None),
            ('i+1 amide/apj', a.rescore_i1,
             lambda r: r['route'] == 'amide' and r['target'] == 'apj_i1', i1, amide_apj)):
        built = sum(1 for r in csv.DictReader(open(rescore)) if rkeep(r))
        n, _g, _r, b = tally(coh, 'designs', keep)
        print('%-20s %9d %9d %9d %9s' % (lbl, built, n, b, pct(b, built)))
    print('\n  built    = rows in the production rescore (what the build produced)')
    print('  selected = passed the placement-independent gates and was relaxed')
    print('  clean    = geometry AND receptor clean in both arms after relax')

    # ------------------------------------------------------------------ write
    out = os.path.join(a.out, 'summary.csv')
    with open(out, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['cohort', 'subset', 'unit', 'n', 'geom_clean', 'receptor_clear', 'both'])
        for lbl, subset, keep in (('431', 'all', None), ('431', 'amide', amide),
                                  ('431', 'amide/apj', amide_apj),
                                  ('431', 'amide/apj/short', apj_short),
                                  ('i+1', 'all', None), ('i+1', 'amide/apj', amide_apj),
                                  ('i+1', 'amide/apj/short', apj_short)):
            c = c431 if lbl == '431' else i1
            for unit in ('designs', 'basins'):
                w.writerow([lbl, subset, unit] + list(tally(c, unit, keep)))
    print('\nwrote %s' % out)


if __name__ == '__main__':
    main()
