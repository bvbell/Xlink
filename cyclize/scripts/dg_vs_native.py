#!/usr/bin/env python3
'''Join a scored run against the native references, producing `dG_vs_native`.

Standing decision 3: `dG_separated` has no reference state, so an absolute REU figure means
nothing and the column to read is `dG_vs_native` = design - native. `relax_rescore.py` never
scored natives, so that column did not exist for either cohort until 2026-12-29. This adds it
WITHOUT touching the run's `relaxed.csv`: it writes a sidecar `dg_vs_native.csv`, exactly the way
`torsion.csv` is a sidecar, and `analyze_relax.py` picks it up if present.

MATCHING. A native is a (target, scaffold, relax_arm) triple -- one excised motif in one receptor
under one restraint arm. The i+1 targets share their inputs with the base targets by construction
(`run_geometry_test.RELAXED` builds `apj_i1` as `dict(RELAXED['apj'], redesign_i1=True)`, same
complex, same scaffolds), so `apj_i1` rows reference the `apj` native and likewise for uOR. That
aliasing is the whole reason one native covers both cohorts; if the i1 inputs ever diverge from
the base inputs, this mapping becomes wrong and silently so.

WHAT IT DOES NOT FIX. A reference makes the number comparable ACROSS TARGETS; it does not make
uOR's motif definition sound (its hotspots were selected by a scan of the D model, and D-PHE106
is still inherited). Interface *scores* become comparable; provenance does not.

  python3 scripts/dg_vs_native.py --run runs/4-results/<dir> \
      --natives runs/5-analysis/2026-12-29_native-reference/natives.csv
'''
import argparse
import csv
import os

# apj_i1 and uor_i1 ride on the same relaxed complex and scaffolds as apj and uor; see module
# docstring. Anything not listed is passed through unchanged, so a new target fails loudly at the
# lookup rather than being silently aliased to the wrong receptor.
BASE = {'apj_i1': 'apj', 'uor_i1': 'uor'}

KEY = ('relax_arm', 'target', 'scaffold', 'build_arm', 'structure')


def f(r, k):
    try:
        return float(r[k])
    except (TypeError, ValueError, KeyError):
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True, help='a run dir containing relaxed.csv')
    ap.add_argument('--natives', required=True, help='natives.csv from native_reference.py')
    ap.add_argument('--out', help='default <run>/dg_vs_native.csv')
    a = ap.parse_args()
    out = a.out or os.path.join(a.run, 'dg_vs_native.csv')

    ref = {}
    for n in csv.DictReader(open(a.natives)):
        ref[(n['relax_arm'], n['target'], n['scaffold'])] = n

    rows = list(csv.DictReader(open(os.path.join(a.run, 'relaxed.csv'))))
    done, missing = [], {}
    for r in rows:
        base = BASE.get(r['target'], r['target'])
        k = (r['relax_arm'], base, r['scaffold'])
        n = ref.get(k)
        if n is None:
            missing[k] = missing.get(k, 0) + 1
            continue
        dg, nd = f(r, 'dG_separated'), f(n, 'dG_separated')
        dd, ndd = f(r, 'ddg'), f(n, 'ddg')
        if dg is None or nd is None:
            continue
        row = {c: r[c] for c in KEY}
        row['native_dG_separated'] = nd
        row['dG_vs_native'] = round(dg - nd, 3)
        row['ddg_vs_native'] = round(dd - ndd, 3) if (dd is not None and ndd is not None) else ''
        # Per unit buried area, so interfaces of different size can be compared at all. The
        # apj-vs-uOR gap was first seen this way and it is NOT a size artifact: median dSASA
        # 1623 against 1590 A^2.
        sa = f(r, 'dSASA_int')
        row['dG_per_100A2'] = round(dg / sa * 100, 3) if sa else ''
        done.append(row)

    if missing:
        print('NO NATIVE for %d cell(s) -- those rows have no reference and were dropped:'
              % len(missing))
        for k, c in sorted(missing.items()):
            print('   %-6s %-6s %-8s  %d rows' % (k[0], k[1], k[2], c))
        print('   score them with scripts/native_reference.py --scaffolds %s'
              % ' '.join(sorted({k[2] for k in missing})))

    fields = list(KEY) + ['native_dG_separated', 'dG_vs_native', 'ddg_vs_native', 'dG_per_100A2']
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in done:
            w.writerow(r)
    print('\nwrote %s (%d of %d rows referenced)' % (out, len(done), len(rows)))
    if done:
        vals = sorted(r['dG_vs_native'] for r in done)
        print('   dG_vs_native: best %.1f  median %.1f  worst %.1f'
              % (vals[0], vals[len(vals) // 2], vals[-1]))
        print('   (negative = binds better than the excised native motif does)')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
