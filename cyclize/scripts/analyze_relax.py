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
  geometry  cis, chirality, closure, omega, self-contact, motif drift. These are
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

# validate.py's thresholds, imported as values so this file states what it enforces.
OMEGA_TOL = 30.0
CLOSURE_ON = (2.05, 2.45)
INTRA_MIN = 3.0
INTRA_MIN_POLAR = 2.6
MOTIF_RMSD = 1.0
CLASH_ADDED = 3.0
CLASH_MOTIF = 2.2

KEY = ('target', 'scaffold', 'build_arm', 'structure')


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
    if f(r, 'post_n_bad_chirality'):
        bad.append('chirality')
    on = f(r, 'post_closure_ON')
    if on is not None and not (CLOSURE_ON[0] <= on <= CLOSURE_ON[1]):
        bad.append('closure %.2f' % on)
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

    # size of the basin each representative stands for
    size, spread = {}, {}
    cpath = os.path.join(run, 'representatives.csv.clusters.csv')
    for c in csv.DictReader(open(cpath)):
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
    if miss:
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
    a = ap.parse_args()
    out = a.out or os.path.join(a.run, 'selected.csv')

    rows = load(a.run)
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

    hdr = ('%-44s %6s %8s %8s %8s %7s %7s %6s'
           % ('design', 'size', 'ddg_t', 'ddg_l', 'torsion', 'omega', 'clash', 'drift'))
    print('\n' + hdr)
    print('-' * len(hdr))
    for k, lo, ti in sel[:a.top]:
        print('%-44s %6d %8.1f %8.1f %8s %7.1f %7.2f %6.3f'
              % (k[3][:44], lo['_size'], f(ti, 'ddg'), f(lo, 'ddg'),
                 '%.1f' % ti['_torsion'] if ti['_torsion'] is not None else '-',
                 f(ti, 'post_omega_max_dev'), f(ti, 'post_min_motif_receptor_dist'),
                 f(ti, 'motif_rmsd_relaxed')))

    print('\n  ddg_t / ddg_l  Rosetta ddg, tight and loose arm. Ranked on TIGHT.')
    print('  torsion        peptide-only omega + rama_prepro, ref2015 (lower = less strained)')
    print('  omega          worst peptide-bond deviation from planar, deg (gate 30)')
    print('  clash          closest motif-receptor approach, A (gate 2.2)')
    print('  drift          motif RMSD after relax over pinned residues, A (gate 1.0)')
    print('  size           designs in the basin this row represents')

    fields = ['target', 'scaffold', 'build_arm', 'structure', 'cluster_size', 'cluster_spread',
              'ddg_tight', 'ddg_loose', 'dG_separated_tight', 'dSASA_int_tight',
              'torsion_tight', 'omega_e_tight', 'rama_prepro_tight',
              'post_omega_max_dev_tight', 'post_closure_ON_tight',
              'post_min_motif_receptor_dist_tight', 'post_min_added_receptor_dist_tight',
              'motif_rmsd_relaxed_tight', 'motif_rmsd_relaxed_loose', 'total_score_tight']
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
                'total_score_tight': ti['total_score']})
    print('\nwrote %s (%d rows)' % (out, len(sel)))


if __name__ == '__main__':
    main()
