#!/usr/bin/env python3
'''Read a two-arm relax_rescore run: arm comparison, cluster weighting, selection.

THE QUESTION THE RUN EXISTS TO ANSWER. The gate that rejects almost everything is
motif-receptor clash, measured by dropping the peptide on the receptor with
nothing allowed to move. Are those overlaps real, or an artifact of rigid
placement? Two arms answer it, and neither answers it alone:

  loose   every CA restrained at 0.5 A. Relieves a rigid-placement clash, but the
          cheapest way to clear one is to slide the transplanted motif.
  tight   motif CA at 0.1 A, the rest at 0.5 A. Forces the relax to move the
          ADDED turn residues and the receptor sidechains instead.

A structure clearing the receptor in BOTH arms had a genuinely relievable clash.
One clearing only in `loose` cleared it by abandoning the pharmacophore, and the
original gate was right to reject it. So `both` is the only count that supports a
claim, and loose-only is a measure of how much the loose arm flatters itself.

CLUSTER WEIGHTING. Every row is a conformational-cluster REPRESENTATIVE standing
for `size` sibling structures (representatives.csv.clusters.csv). A raw row count
therefore counts basins, not designs, and the two differ by 4.4x here and
unevenly across cells -- apj_i1/short/omega collapsed 683 -> 37 while
apj_i1/medium/loop7 only went 168 -> 117. Every rate below is reported BOTH ways
for that reason. The weighted number is the one comparable to the 431 cohort,
which was never deduplicated; the raw number is the one to quote for "how many
distinct conformations work".

GATES are validate.py's own post-relax thresholds, applied to the `post_*`
columns, so a design is held to the same standard after relax as before. They
split in two, and the split matters:
  geometry  cis, chirality, closure (amide) or S-S distance and chi3 (disulfide),
            omega, self-contact, motif drift. These are
            placement-INDEPENDENT and were already true of the input; a failure
            here is damage the relax did.
  receptor  motif and added-residue clearance. This is the thing under test, so
            it can never be a selection criterion for what to relax -- only a
            result read afterwards.
'''
import argparse
import collections
import csv
import os
import statistics as st
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from cyclize import validate  # noqa: E402

# IMPORTED, not restated. These were seven literals copied out of validate.py, which is the exact
# shape of the 2026-11-06 defect: run_geometry_test.py restated the gate, drifted in five places,
# and retired two "results". A copied threshold is a threshold that will drift. Anything this file
# enforces must come from validate, and test_analyze_relax_gate_parity holds that.
OMEGA_TOL = validate.OMEGA_TOL
CLOSURE_ON = validate.CLOSURE_ON
SS_DIST = validate.SS_DIST
SS_CHI3 = validate.SS_CHI3
INTRA_MIN = validate.INTRA_MIN
INTRA_MIN_POLAR = validate.INTRA_MIN_POLAR
# Not validate constants: these two belong to the relax reader alone. MOTIF_RMSD gates drift the
# relax introduced (validate never sees a relaxed pose), and the clash pair is run_geometry_test's
# `clash` / `motif_clash`, which are run arguments rather than chemistry.
MOTIF_RMSD = 1.0
CLASH_ADDED = 3.0
CLASH_MOTIF = 2.2

KEY = ('target', 'scaffold', 'build_arm', 'structure')

# Chirality is a MEASUREMENT, NOT A GATE -- user decision 2026-12-29. For uOR the gate fires on
# inherited D-PHE106, which no design choice affects, and fires unevenly across build arms, so
# gating on it measures the target and biases the arm comparison. The column is still reported;
# only the rejection is dropped.
#
# DEFAULT FLIPPED 2026-12-31, and this is the point of the change. The 2026-12-29 decision was
# implemented as an OPT-IN flag with the gate left on by default, so it reached exactly one run
# -- 4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL -- and silently did not reach the 431
# cohort, which was re-relaxed ring-held the NEXT DAY with the gate still on. Cost: the whole
# uOR half of the 431 build, both routes, 176 structures never relaxed, with BOTH uOR omega
# cells zeroed outright (amide 0 of 42, ssapp 0 of 112). A standing decision that has to be
# remembered as a flag is a standing decision that will be forgotten. The gate is now opt-IN
# via --chirality-gate; nothing turns it on by itself.
CHIRALITY_GATE = False


def f(r, k):
    try:
        return float(r[k])
    except (TypeError, ValueError):
        return None


def geometry_fail(r):
    '''-> list of placement-independent failures, i.e. damage the relax did.'''
    bad = []
    if f(r, 'post_n_cis'):
        bad.append('cis')
    if CHIRALITY_GATE and f(r, 'post_n_bad_chirality'):
        bad.append('chirality')
    on = f(r, 'post_closure_ON')
    if on is not None and not (CLOSURE_ON[0] <= on <= CLOSURE_ON[1]):
        bad.append('closure %.2f' % on)
    # The disulfide counterpart of the closure gate, and it was MISSING until 2026-12-30: this
    # function checked neither S-S distance nor chi3, though validate.check gates both, so every
    # disulfide run read through here -- the whole 630-row 431 ssapp half -- was scored blind to
    # the geometry of the bond that closes the ring. It is not hypothetical: unrestrained, 28 of
    # 315 of that cohort sit outside SS_DIST and 9 of the 40-structure smoke subset outside
    # SS_CHI3. An amide row leaves both columns empty and is unaffected, exactly as a disulfide
    # row leaves post_closure_ON empty.
    sd = f(r, 'post_ss_dist')
    if sd is not None and not (SS_DIST[0] <= sd <= SS_DIST[1]):
        bad.append('S-S %.2f' % sd)
    c3 = f(r, 'post_ss_chi3')
    if c3 is not None and not (SS_CHI3[0] <= abs(c3) <= SS_CHI3[1]):
        bad.append('chi3 %.0f' % abs(c3))
    om = f(r, 'post_omega_max_dev')
    if om is not None and om > OMEGA_TOL:
        bad.append('omega %.0f' % om)
    im = f(r, 'post_intra_min')
    if im is not None and im < INTRA_MIN:
        bad.append('self-contact %.2f' % im)
    ip = f(r, 'post_intra_min_polar')
    if ip is not None and ip < INTRA_MIN_POLAR:
        bad.append('self-contact polar %.2f' % ip)
    dr = f(r, 'motif_rmsd_relaxed')
    if dr is not None and dr > MOTIF_RMSD:
        bad.append('motif drift %.2f' % dr)
    return bad


def receptor_fail(r):
    '''-> list of receptor failures. THE THING UNDER TEST, never a selection input.'''
    bad = []
    m = f(r, 'post_min_motif_receptor_dist')
    if m is not None and m < CLASH_MOTIF:
        bad.append('motif %.2f' % m)
    a = f(r, 'post_min_added_receptor_dist')
    if a is not None and a < CLASH_ADDED:
        bad.append('added %.2f' % a)
    return bad


def load(run):
    rows = list(csv.DictReader(open(os.path.join(run, 'relaxed.csv'))))

    # Size of the basin each representative stands for. OPTIONAL, and absent on purpose for the
    # 431 cohort: that cohort relaxed EVERY passer rather than one representative per cluster, so
    # there are no basins and each row stands for itself. The per-row fallback below already
    # weights an unmatched row as size 1, which is exactly right there; only this open() was
    # unconditional. Same sidecar pattern as torsion.csv and dg_vs_native.csv.
    # DO NOT read a size-1 weighting as "basins of size 1" -- see STATUS.md, the two cohorts are
    # not count-comparable, and an unweighted 431 row is a structure, not a basin.
    size, spread = {}, {}
    cpath = os.path.join(run, 'representatives.csv.clusters.csv')
    for c in (csv.DictReader(open(cpath)) if os.path.exists(cpath) else []):
        k = (c['target'], c['scaffold'], c['arm'],
             '%s__%s' % (c['variant'], c['representative'][:-4]))
        size[k] = int(c['size'])
        spread[k] = float(c['max_rmsd_to_rep'])

    # peptide-only torsion energy, if peptide_torsion.py has been run
    tors = {}
    tpath = os.path.join(run, 'torsion.csv')
    if os.path.exists(tpath) and os.path.getsize(tpath):
        for t in csv.DictReader(open(tpath)):
            tors[(t['relax_arm'], t['structure'])] = t

    # dG referenced to the native motif, if dg_vs_native.py has been run. Same sidecar pattern as
    # torsion.csv: standing decision 3 says this is the column to read, and it did not exist for
    # either cohort until 2026-12-29, so it is optional rather than required.
    refs = {}
    npath = os.path.join(run, 'dg_vs_native.csv')
    if os.path.exists(npath) and os.path.getsize(npath):
        for n in csv.DictReader(open(npath)):
            refs[(n['relax_arm'], n['target'], n['build_arm'], n['structure'])] = n

    miss = 0
    for r in rows:
        k = tuple(r[x] for x in KEY)
        r['_size'] = size.get(k)
        r['_spread'] = spread.get(k)
        if r['_size'] is None:
            miss += 1
            r['_size'] = 1
        t = tors.get((r['relax_arm'], r['structure']))
        r['_torsion'] = float(t['torsion']) if t else None
        r['_omega_e'] = float(t['omega']) if t else None
        r['_rama'] = float(t['rama_prepro']) if t else None
        n = refs.get((r['relax_arm'], r['target'], r['build_arm'], r['structure']))
        r['_dg_vs_native'] = float(n['dG_vs_native']) if n else None
        r['_dg_per_area'] = float(n['dG_per_100A2']) if n and n['dG_per_100A2'] else None
    if miss:
        if not os.path.exists(cpath):
            print('NO CLUSTER MANIFEST: all %d rows weighted as size 1. Expected for the 431\n'
                  '   cohort, which relaxed every passer; a "designs they stand for" count is\n'
                  '   then just the row count and is NOT comparable to an i1 basin count.' % miss)
        else:
            print('WARNING: %d rows had no cluster entry, weighted as size 1' % miss)
    return rows


def pair_arms(rows):
    '''-> {key: {arm: row}} for structures present in both arms.'''
    by = collections.defaultdict(dict)
    for r in rows:
        by[tuple(r[x] for x in KEY)][r['relax_arm']] = r
    full = {k: v for k, v in by.items() if len(v) == 2}
    if len(full) != len(by):
        print('WARNING: %d structures missing an arm' % (len(by) - len(full)))
    return full


def pct(n, d):
    return '%5.1f%%' % (100.0 * n / d) if d else '    -'


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True)
    ap.add_argument('--top', type=int, default=25, help='how many designs to list')
    ap.add_argument('--out', help='CSV of the selected designs (default <run>/selected.csv)')
    # --no-chirality-gate is KEPT as an accepted no-op so that the four PROVENANCE files and the
    # README commands that carry it keep running and keep meaning what they say.
    ap.add_argument('--no-chirality-gate', action='store_true',
                    help='no-op since 2026-12-31: exempt is now the default')
    ap.add_argument('--chirality-gate', action='store_true',
                    help='REJECT designs carrying an unexpected D residue. Off by default '
                         '(user decision 2026-12-29: inherited D-PHE106, no design choice '
                         'affects it). Turn on only for an all-L target you want policed.')
    a = ap.parse_args()
    out = a.out or os.path.join(a.run, 'selected.csv')

    if a.chirality_gate:
        globals()['CHIRALITY_GATE'] = True

    rows = load(a.run)
    nd = sum(1 for r in rows if f(r, 'post_n_bad_chirality'))
    if nd and not a.chirality_gate:
        print('CHIRALITY GATE EXEMPT (default): %d of %d rows carry an unexpected D residue '
              'and are NOT rejected for it.\n   This is a measurement, not a repair -- the '
              'local geometry at that residue is still suspect.' % (nd, len(rows)))
    elif a.chirality_gate:
        print('CHIRALITY GATE ON (--chirality-gate): %d of %d rows will be REJECTED for an '
              'unexpected D residue.' % (nd, len(rows)))


    pairs = pair_arms(rows)
    print('%d rows, %d structures x 2 arms, %d designs they stand for\n'
          % (len(rows), len(pairs), sum(v['loose']['_size'] for v in pairs.values())))

    # ---------------------------------------------------------- 1. ARM COMPARISON
    print('=' * 78)
    print('1. ARM COMPARISON -- is the motif-receptor clash a rigid-placement artifact?')
    print('=' * 78)
    cls = collections.Counter()
    wcls = collections.Counter()
    percell = collections.defaultdict(collections.Counter)
    for k, v in pairs.items():
        lo, ti = v['loose'], v['tight']
        L = not receptor_fail(lo)
        T = not receptor_fail(ti)
        c = ('both' if L and T else 'loose only' if L else 'tight only' if T else 'neither')
        cls[c] += 1
        wcls[c] += lo['_size']
        percell[(k[0], k[1], k[2])][c] += 1
    n, wn = len(pairs), sum(wcls.values())
    print('%-12s %8s %8s   %10s %8s' % ('', 'basins', 'of all', 'designs', 'of all'))
    for c in ('both', 'loose only', 'tight only', 'neither'):
        print('%-12s %8d %8s   %10d %8s'
              % (c, cls[c], pct(cls[c], n), wcls[c], pct(wcls[c], wn)))
    print('\n  `both` is the only class that supports a claim: the clash was relieved')
    print('  WITHOUT letting the pharmacophore slide. `loose only` cleared the receptor')
    print('  by abandoning the motif and the original rigid gate was right about it.')

    print('\n  by cell:')
    print('  %-26s %6s %6s %6s %6s' % ('', 'both', 'loose', 'tight', 'none'))
    for cell in sorted(percell):
        c = percell[cell]
        print('  %-26s %6d %6d %6d %6d'
              % ('/'.join(cell), c['both'], c['loose only'], c['tight only'], c['neither']))

    # how far the motif actually moved, per arm -- the thing `tight` was built to control
    print('\n  motif drift after relax (motif_rmsd_relaxed, pinned residues):')
    for arm in ('loose', 'tight'):
        v = sorted(f(r, 'motif_rmsd_relaxed') for r in rows if r['relax_arm'] == arm)
        print('    %-6s med %.3f  p90 %.3f  max %.3f A' % (arm, st.median(v), v[int(len(v) * .9)], v[-1]))

    # ------------------------------------------------- 2. WHAT THE RELAX DAMAGED
    print('\n' + '=' * 78)
    print('2. RING DAMAGE -- the cost of relaxing, measured on the relaxed pose')
    print('=' * 78)
    print('%-8s %7s %8s %9s %9s %9s' % ('arm', 'n', 'geom ok', 'closure', 'omega>30', 'both bad'))
    for arm in ('loose', 'tight'):
        sub = [r for r in rows if r['relax_arm'] == arm]
        ok = sum(1 for r in sub if not geometry_fail(r))
        clo = sum(1 for r in sub if any(x.startswith('closure') for x in geometry_fail(r)))
        omg = sum(1 for r in sub if any(x.startswith('omega') for x in geometry_fail(r)))
        bth = sum(1 for r in sub if len([x for x in geometry_fail(r)
                                         if x.startswith(('closure', 'omega'))]) == 2)
        print('%-8s %7d %8s %9d %9d %9d' % (arm, len(sub), pct(ok, len(sub)), clo, omg, bth))
    print('  Input structures all PASSED these gates -- every failure here is relax damage.')

    # ------------------------------------------------------------ 3. SELECTION
    print('\n' + '=' * 78)
    print('3. SELECTION -- clean in both arms, ranked on ddG and torsion energy')
    print('=' * 78)
    sel = []
    for k, v in pairs.items():
        lo, ti = v['loose'], v['tight']
        if geometry_fail(lo) or geometry_fail(ti):
            continue
        if receptor_fail(lo) or receptor_fail(ti):
            continue
        sel.append((k, lo, ti))
    print('%d of %d basins survive geometry AND receptor gates in BOTH arms'
          % (len(sel), len(pairs)))
    print('   (= %d designs by cluster weight, of %d)'
          % (sum(l['_size'] for _, l, _ in sel), sum(v['loose']['_size'] for v in pairs.values())))
    if not sel:
        return

    have_t = all(t['_torsion'] is not None for _, _, t in sel)
    if not have_t:
        print('\n   NOTE: torsion.csv missing or incomplete -- ranking on ddG only.')
        print('   Run scripts/peptide_torsion.py --run %s first.' % a.run)

    # Rank on the TIGHT arm: it is the conservative measurement, the one that did not
    # buy its interface by moving the pharmacophore. Ties broken by torsion energy.
    def rank_key(x):
        _, lo, ti = x
        return (f(ti, 'ddg'), ti['_torsion'] if have_t else 0.0)
    sel.sort(key=rank_key)

    comp = collections.Counter('%s/%s/%s' % (k[0], k[1], k[2]) for k, _, _ in sel)
    print('\n  by cell: ' + ',  '.join('%s %d' % kv for kv in sorted(comp.items())))

    # Pareto front on (ddg, torsion), both minimised. Reported INSTEAD of a weighted
    # sum because there is no principled exchange rate between REU of binding and REU
    # of backbone strain; a non-dominated set makes the trade-off explicit rather than
    # hiding it in a coefficient.
    if have_t:
        pts = [(f(ti, 'ddg'), ti['_torsion'], k, lo) for k, lo, ti in sel]
        front = [p for p in pts
                 if not any(d2 <= p[0] and t2 <= p[1] and (d2 < p[0] or t2 < p[1])
                            for d2, t2, _, _ in pts)]
        front.sort()
        print('\n  Pareto front on (ddg, torsion) -- nothing beats these on both: %d'
              % len(front))
        for d, t, k, lo in front:
            print('    %-44s size %-4d ddg %7.1f  torsion %5.1f' % (k[3][:44], lo['_size'], d, t))

    # dG_vs_native is printed when the sidecar exists, because standing decision 3 says it is the
    # column to read and a raw dG has no reference state. It is REPORTED, not ranked on.
    #
    # CORRECTED 2026-12-30 -- the reason this comment used to give was wrong, and the wrong reason
    # made the column look inert when it is not. The old claim: "the reference is a
    # per-(target, scaffold, arm) constant, so subtracting it cannot reorder rows within a cell,
    # so it cannot change the selection." The first half is true and verified (dG_separated minus
    # dG_vs_native is exactly -42.698 across all 59 apj_i1 rows). The CONCLUSION does not follow,
    # because this table does not rank on dG_separated -- it ranks on `ddg`, which is a DIFFERENT
    # estimator: the Ddg filter at repeats=1, which interface.py itself calls "single-shot and
    # noisy", while dG_vs_native is built on InterfaceAnalyzer's dG_separated. The two disagree
    # (ddg -43.04 where dG_sep is -39.99 on the same row), so ranking by dG_vs_native DOES reorder
    # the selection, inside a single cell as well as across cells. On the 431 ssapp half it swaps
    # the whole top 5, from `medium` designs to `short` ones.
    # So: still reported rather than ranked on, but that is now a CHOICE (keep one ranking, the
    # one every earlier selection used) and not a no-op. scripts/choose_winners.py prints both
    # orderings wherever they differ, which is the honest way to show it.
    have_n = any(t['_dg_vs_native'] is not None for _, _, t in sel)
    hdr = ('%-44s %6s %8s %8s %8s %7s %7s %6s%s'
           % ('design', 'size', 'ddg_t', 'ddg_l', 'torsion', 'omega', 'clash', 'drift',
              '%9s' % 'dG_vs_nat' if have_n else ''))
    print('\n' + hdr)
    print('-' * len(hdr))
    for k, lo, ti in sel[:a.top]:
        print('%-44s %6d %8.1f %8.1f %8s %7.1f %7.2f %6.3f%s'
              % (k[3][:44], lo['_size'], f(ti, 'ddg'), f(lo, 'ddg'),
                 '%.1f' % ti['_torsion'] if ti['_torsion'] is not None else '-',
                 f(ti, 'post_omega_max_dev'), f(ti, 'post_min_motif_receptor_dist'),
                 f(ti, 'motif_rmsd_relaxed'),
                 ('%9.1f' % ti['_dg_vs_native'] if ti['_dg_vs_native'] is not None else '%9s' % '-')
                 if have_n else ''))

    print('\n  ddg_t / ddg_l  Rosetta ddg, tight and loose arm. Ranked on TIGHT.')
    print('  torsion        peptide-only omega + rama_prepro, ref2015 (lower = less strained)')
    print('  omega          worst peptide-bond deviation from planar, deg (gate 30)')
    print('  clash          closest motif-receptor approach, A (gate 2.2)')
    print('  drift          motif RMSD after relax over pinned residues, A (gate 1.0)')
    print('  size           designs in the basin this row represents')
    if have_n:
        nat = {(t['target'], t['scaffold']): t for _, _, t in sel}
        print('  dG_vs_nat      dG_separated minus the NATIVE motif scored in the same receptor')
        print('                 under the same arm; negative = better than the excised fragment.')
        print('                 Reported, never ranked on -- see the comment above the header.')
    else:
        print('\n   NOTE: no dg_vs_native.csv -- every dG here is an UNREFERENCED absolute, which')
        print('   standing decision 3 says not to read. Run scripts/dg_vs_native.py --run %s' % a.run)

    fields = ['target', 'scaffold', 'build_arm', 'structure', 'cluster_size', 'cluster_spread',
              'ddg_tight', 'ddg_loose', 'dG_separated_tight', 'dSASA_int_tight',
              'torsion_tight', 'omega_e_tight', 'rama_prepro_tight',
              'post_omega_max_dev_tight', 'post_closure_ON_tight',
              'post_min_motif_receptor_dist_tight', 'post_min_added_receptor_dist_tight',
              'motif_rmsd_relaxed_tight', 'motif_rmsd_relaxed_loose', 'total_score_tight',
              'dG_vs_native_tight', 'dG_per_100A2_tight']
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for k, lo, ti in sel:
            w.writerow({
                'target': k[0], 'scaffold': k[1], 'build_arm': k[2], 'structure': k[3],
                'cluster_size': lo['_size'], 'cluster_spread': lo['_spread'],
                'ddg_tight': ti['ddg'], 'ddg_loose': lo['ddg'],
                'dG_separated_tight': ti['dG_separated'], 'dSASA_int_tight': ti['dSASA_int'],
                'torsion_tight': ti['_torsion'], 'omega_e_tight': ti['_omega_e'],
                'rama_prepro_tight': ti['_rama'],
                'post_omega_max_dev_tight': ti['post_omega_max_dev'],
                'post_closure_ON_tight': ti['post_closure_ON'],
                'post_min_motif_receptor_dist_tight': ti['post_min_motif_receptor_dist'],
                'post_min_added_receptor_dist_tight': ti['post_min_added_receptor_dist'],
                'motif_rmsd_relaxed_tight': ti['motif_rmsd_relaxed'],
                'motif_rmsd_relaxed_loose': lo['motif_rmsd_relaxed'],
                'total_score_tight': ti['total_score'],
                'dG_vs_native_tight': ti['_dg_vs_native'],
                'dG_per_100A2_tight': ti['_dg_per_area']})
    print('\nwrote %s (%d rows)' % (out, len(sel)))


if __name__ == '__main__':
    main()
