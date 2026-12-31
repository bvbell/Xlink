#!/usr/bin/env python3
'''Score the NATIVE motif in its receptor, under relax_rescore's exact protocol.

WHY THIS EXISTS. Standing decision 3 says to read `dG_vs_native`, not raw `dG_separated`, because
dG_separated has no reference state. That column did not exist anywhere in the repo until
2026-12-29: `relax_rescore.py` -- the pipeline both finished cohorts ran -- never scores natives,
so every interface number in STATUS.md was an unreferenced absolute, and the apj-vs-uOR gap
(-1.71 against -0.93 REU per 100 A^2, at interfaces within 2% of the same size) could not be
attributed to design quality rather than to uOR's known defects.

WHAT IT DOES. For each (target, scaffold) it takes the relaxed scaffold -- which IS the excised
native motif -- builds the same two-chain complex `relax_rescore` builds, and scores it through
`interface.score_group` with the SAME settings: relax on, ex on, both restraint arms
(loose = uniform CA, tight = motif CA at 0.1 A). Subtract the matching arm's number from a design's
dG_separated to get dG_vs_native.

TWO DELIBERATE DIFFERENCES from a design scoring, both forced by what a native is:

  cyclic=False   the native is a LINEAR peptide, so it never gets PeptideCyclizeMover. Already
                 documented as the one respect in which the reference is not treated identically.
  n_pep=None     no ring restraints, for the same reason -- there is no ring to restrain.

Everything else -- scorefunction, relax, restraint arms, InterfaceAnalyzer, receptor chain -- is
`relax_rescore`'s, by calling its own module rather than restating it.

CONSISTENCY CHECK, and it is not decorative: for a native, `motif_rmsd_relaxed` and `pep_shift`
measure the same quantity and must come out equal to three decimals. The 2026-10-30 verification
of interface.py used exactly this and it is why those numbers were trusted.

  python3 scripts/native_reference.py --out runs/5-analysis/<dir>        # apj + uor, scaffold short
  python3 scripts/native_reference.py --targets apj_i1 --scaffolds short medium
'''
import argparse
import csv
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import interface                                            # noqa: E402
import relax_rescore as rr                                  # noqa: E402
from cyclize import struct                                   # noqa: E402

FIELDS = ('relax_arm', 'target', 'scaffold', 'n_res', 'motif_rmsd', 'motif_rmsd_relaxed',
          'pep_shift', 'consistent', 'dG_separated', 'dSASA_int', 'ddg', 'total_score')


def score_native(target, scaffold, arm, out_dir):
    '''-> one row, or None if the pieces for this cell are not on disk.'''
    # The motif residues and receptor lines relax_rescore itself would use. The build arm only
    # selects which variant plans get enumerated, and a native has no variant, so any arm does.
    motif, rec_lines, _ = rr.context(target, scaffold, sorted(rr.ARMS)[0])
    scaf = os.path.join(rr.RELAXED[target]['scaffolds'], scaffold + '.pdb')
    if not os.path.exists(scaf):
        print('  no scaffold %s' % scaf, flush=True)
        return None

    label = '%s__native__%s__%s' % (arm, target, scaffold)
    work = os.path.join(out_dir, label)
    cdir = os.path.join(work, 'complexes')
    os.makedirs(cdir, exist_ok=True)
    dest = os.path.join(cdir, 'native__%s.pdb' % scaffold)

    # offset 0 and fit=None: the native IS the motif, so the fit is over all of it and the
    # transform is the identity up to rounding. A non-zero rmsd here means the scaffold file and
    # the complex disagree, which is a setup error, not a result -- hence it is reported.
    rms = interface.build_complex(scaf, motif, rec_lines, 0, dest, fit=None)

    n_res = len(struct.chain_residues(struct.read(scaf), 'A'))
    scores, rdir = interface.score_group(
        work, 'score', [dest], cyclic=False, receptor_chain=rr.RECEPTOR_CHAIN,
        relax=True, ex=True, motif_resnums='1-%d' % n_res,
        motif_sd=rr.ARM_SD[arm], disulfide=None,
        rdir=os.path.join(work, 'relaxed'), n_pep=None)

    sc = scores.get('native__%s' % scaffold, {})
    row = {'relax_arm': arm, 'target': target, 'scaffold': scaffold, 'n_res': n_res,
           'motif_rmsd': round(rms, 3),
           'dG_separated': sc.get('if_dG_separated', sc.get('dG_separated', '')),
           'dSASA_int': sc.get('if_dSASA_int', ''), 'ddg': sc.get('ddg', ''),
           'total_score': sc.get('total_score', '')}

    relaxed = os.path.join(rdir, 'native__%s.pdb' % scaffold) if rdir else None
    if relaxed and os.path.exists(relaxed):
        mr, _ = interface.in_place_motif_rmsd(relaxed, motif, 0, released=())
        shift = interface.peptide_shift(dest, relaxed)
        row['motif_rmsd_relaxed'] = round(mr, 3)
        row['pep_shift'] = round(shift, 3)
        # For a native these are the same measurement. If they disagree the reference is not a
        # native and nothing downstream of it should be believed.
        row['consistent'] = 'yes' if abs(mr - shift) < 5e-4 else 'NO -- INVESTIGATE'
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', required=True, help='run dir; natives.csv is written there')
    ap.add_argument('--targets', nargs='+', default=['apj', 'uor'],
                    help='keys of relax_rescore.RELAXED (default: apj uor)')
    ap.add_argument('--scaffolds', nargs='+', default=['short'],
                    help='default: short, the only scaffold either live cohort uses')
    a = ap.parse_args()
    # ABSOLUTE, always. score_group writes score.list and hands it to Rosetta, which does not run
    # with this process's working directory, so a relative --out dies on "Unable to open list file".
    a.out = os.path.abspath(a.out)
    os.makedirs(a.out, exist_ok=True)

    rows = []
    for target in a.targets:
        if target not in rr.RELAXED:
            print('unknown target %r; known: %s' % (target, ', '.join(sorted(rr.RELAXED))))
            return 2
        for scaffold in a.scaffolds:
            for arm in sorted(rr.ARM_SD):
                print('%s %s %s' % (target, scaffold, arm), flush=True)
                r = score_native(target, scaffold, arm, a.out)
                if r:
                    rows.append(r)

    # MERGE, never clobber. natives.csv accumulates: a scaffold is scored once and then referenced
    # by every cohort that uses it, so a later run adding `medium` must not delete `short`. Keyed
    # on (arm, target, scaffold), so re-scoring a cell deliberately replaces exactly that cell.
    out = os.path.join(a.out, 'natives.csv')
    merged = {}
    if os.path.exists(out) and os.path.getsize(out):
        for old in csv.DictReader(open(out)):
            merged[(old['relax_arm'], old['target'], old['scaffold'])] = old
    kept = len(merged)
    for r in rows:
        merged[(r['relax_arm'], r['target'], r['scaffold'])] = r
    with open(out, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for k in sorted(merged):
            w.writerow({c: merged[k].get(c, '') for c in FIELDS})
    print('\nwrote %s (%d rows: %d new/updated, %d carried over)'
          % (out, len(merged), len(rows), max(0, len(merged) - len(rows))))
    for r in rows:
        print('  %-6s %-8s %-7s dG %8s  motif_rmsd %s  consistent %s'
              % (r['relax_arm'], r['target'], r['scaffold'], r['dG_separated'],
                 r.get('motif_rmsd_relaxed', '-'), r.get('consistent', '-')))
    return 0


if __name__ == '__main__':
    sys.exit(main())
