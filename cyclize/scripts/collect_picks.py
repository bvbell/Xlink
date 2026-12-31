#!/usr/bin/env python3
'''The synthesis set: WHICH designs leave the cluster, and the PDBs for them.

WHY THIS EXISTS, and it is not a convenience script. Until 2026-12-31 the project's
recommendation lived in a PICKS literal inside make_deck_both.py, it covered ONE of the four
cohorts (apj_i1), and no PDB had ever been collected for any of them -- a pick was a row in a
slide, and turning it back into a structure meant knowing which of 22 chunk directories held it.
This file is now the single registry of the recommendation and the thing that materialises it.
make_deck_both.py imports PICKS from here; it no longer carries its own.

THREE FACTS THAT SHAPE THE SET, all of them found on 2026-12-31 and none of them visible from
the per-cohort tables:

1. WHAT YOU SYNTHESISE IS A SEQUENCE, NOT A STRUCTURE. The rows clean in both arms are only
   51 distinct peptides -- 431-amide's rows are FOUR sequences, 31 of them the same peptide. A
   list of structures overstates what is being ordered, so this script reports both counts and
   dedupes on (target, sequence) wherever it claims a number of peptides. (The row total was
   200 over four cohorts when this was written and is 223 over FIVE since the 2026-12-31 uOR
   re-relax; the per-cohort split is printed by --copy rather than restated here, because it
   is exactly the kind of literal that goes stale.)

   AND A ROW IS NOT ONE THING ACROSS COHORTS. The i+1 cohorts clustered at 1.0 A BEFORE the
   relax and relaxed one representative per basin, so their rows carry a real cluster_size and
   stand for up to 39 designs each. The 431 cohorts relaxed every passer and were never
   clustered, so their cluster_size of 1 is a DEFAULT, not a measurement. Never add the two
   row counts and call the sum a quantity of anything; see compare_cohorts.py.

2. THE COHORTS SHARE THEIR NATIVE REFERENCES EXACTLY. apj/short/tight is -42.698 in the
   431 cohort and -42.698 in the i+1 cohort; apj/medium/tight is -51.79 in both; the uOR pair
   likewise. So dG_vs_native_tight IS comparable across cohorts -- this is the one column that
   is. Raw ddg is not, and ranking a cross-cohort list on it compares reference states (the
   argument is in choose_winners.py and is not repeated here).

3. THE i+1 SWEEP NEVER BUILT ITS OWN CONTROL. The sweep varies the i+1 residue over 20 choices;
   GLY is not among them -- `grep GLY-GLY` finds 0 rows in the i+1 run. The unsubstituted
   parent, VLGFIFPEGG, exists only in the 431-amide cohort. Every claim the i+1 branch makes is
   a claim relative to a peptide that has never been scored beside it in the same cohort and has
   never been made. That is why it is in the set below, as a tier-1 CONTROL.

AND THE CAVEAT THAT KEEPS IT A CONTROL RATHER THAN THE WINNER. VLGFIFPEGG's best row is +0.55
vs native, better than the best i+1 design (+0.75, DGLN). Do NOT read that as "Gly wins". The
two numbers are best-of-31 and best-of-3, because the 431 cohort relaxed every passer while the
i+1 cohort relaxed one representative per 1.0 A cluster -- different sampling units AND
different depths, so neither best-of-N nor the medians (+11.77 against +2.71) is a comparison.
The honest statement is that the control has never been tested and now can be.

THE RULE FOR THE SET. Membership in a cohort's selected.csv -- geometry AND receptor clean in
BOTH arms -- is the gate, imported by reading those files and never restated (re-stating a gate
is the 2026-11-06 defect that retired two results). Everything below that line is judgement,
it is hand-entered, and it is the only hand-entered thing here.

  /home/groups/possu/miniconda/bin/python3 scripts/collect_picks.py            # report only
  /home/groups/possu/miniconda/bin/python3 scripts/collect_picks.py --copy     # + PDBs
'''
import argparse
import collections
import csv
import glob
import hashlib
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RUNS = os.path.join(ROOT, 'runs')
sys.path.insert(0, HERE)
import choose_winners as cw   # noqa: E402  -- COHORTS, load(), f()

OUTDIR = os.path.join(RUNS, '6-deliverables', '2026-12-31_synthesis-set')

# cohort, structure, build_arm, tier, why.  Tier and rationale are judgement.
#   1  make it first -- the APJ amide lead branch, plus its missing control
#   2  chemical and conformational diversity, including the OTHER closure chemistry
#   3  controls: designs picked to test the pipeline rather than to bind
#   4  the second target
PICKS = [
    # --- the i+1 APJ branch: the nine standing picks, unchanged in substance since 2026-12-30
    ('i1-apj', 'short__amide__DGLN-GLY__short_0034', 'omega', 1,
     'most heavily sampled (39 structures) AND best vs native (+0.8) of all 59'),
    ('i1-apj', 'short__amide__DMET-GLY__short_0037', 'omega', 1,
     'best all-round: strong ddG, low strain, 31 structures in its group'),
    ('i1-apj', 'short__amide__DLEU-GLY__short_0044', 'omega', 1,
     'Pareto-optimal; 4th by ddG and near-lowest strain'),
    ('i1-apj', 'short__amide__DASN-GLY__short_0043', 'omega', 1,
     'most heavily sampled among strong binders (34 structures)'),
    ('i1-apj', 'short__amide__SER-GLY__short_0024', 'omega', 1,
     'best L-residue at i+1; 26 structures in its group'),
    ('i1-apj', 'short__amide__DALA-GLY__short_0025', 'omega', 2,
     'Pareto point; lowest strain of any pick; smallest i+1 sidechain'),
    ('i1-apj', 'short__amide__DGLN-GLY__short_0048', 'loop7', 2,
     'best binder from the wider-sampling build, repeatedly sampled'),
    ('i1-apj', 'short__amide__DTHR-GLY__short_0006', 'loop7', 2,
     'lowest strain from the wider-sampling build, repeatedly sampled'),
    ('i1-apj', 'short__amide__DSER-GLY__short_0007', 'omega', 3,
     'reproducibility control: most heavily sampled (37), mid score'),

    # --- ADDED 2026-12-31, and the reason the set is now cross-cohort rather than apj_i1 only.
    # The i+1 sweep's unsubstituted parent. Same 10-mer, same target, same native reference,
    # built by the 431 cohort because the i+1 sweep skipped GLY. Without it, "the i+1 insertion
    # is worth something" is not a testable claim -- there is no arm to compare against.
    ('431-amide', 'short__amide__GLY-GLY__short_0009', 'omega', 1,
     'CONTROL: the i+1 series with no insertion; the sweep never built it'),

    # --- ADDED 2026-12-31 by USER DECISION: keep disulfide, keep uOR.
    # Both were in NOT_PICKED below until that call. They are here rather than merely
    # un-retired because a route you keep and never make anything from is a route you dropped
    # with extra steps -- and in both cases the open question is answerable by experiment and
    # by nothing else currently on disk.
    #
    # The disulfide. Best referenced row of the ssapp cohort. "The amide branch scores better"
    # is a Rosetta claim about two chemistries that have never been compared in a tube; the
    # ring-held disulfide is chemically sound (S-S 56 -> 0, chi3 103 -> 0 at k=16) and the
    # route's real costs -- an oxidation step, reduction in serum -- are not in any score here.
    # One compound makes the comparison. Note the cohort's top three sequences differ only in
    # cysteine chirality (CVLGFIFPEC +1.45, cVLGFIFPEC +2.08, CVLGFIFPEc +4.04); adding the
    # second would test whether the D-Cys is doing anything, and is a deliberate non-choice.
    ('431-ssapp', 'short__ssapp__CYD-CYD__short_0043', 'omega', 2,
     'the other closure chemistry: best disulfide (+1.4), ring-held and chemically sound'),

    # uOR. The only sub-native design anywhere in the project. THE CAVEAT IS UNCHANGED AND IS
    # NOT WEAKENED BY THIS PICK: the alanine scan that defined the uOR motif ran on a model
    # carrying D-PHE106, so the MOTIF DEFINITION is suspect. What that caveat does not touch is
    # whether this particular peptide binds -- that is a question about the molecule, not about
    # the scan that chose its parent epitope, and synthesising it does not depend on the scan
    # being right. It is the one measurement that could settle the uOR branch either way.
    ('i1-uor', 'short__amide__DLEU-GLY__short_0008', 'omega', 4,
     'only sub-native design in the project (-2.0); motif definition still suspect'),

    # --- ADDED 2026-12-31, and it exists only because a gate default was fixed the same day.
    # uor-disulfide was the one set with NO pick, and it read +16.5 vs native -- worst of the
    # four by 15 REU, which looked like a verdict on the chemistry. It was not. The set was
    # loop7-ONLY: all 112 of its omega structures were cut before the relax by the
    # unexpected-D-residue gate firing on inherited D-PHE106, the gate standing decision 9
    # retired. Array 57582182 relaxed them under the identical ring-held protocol and the set's
    # best went to +1.31 -- level with apj-disulfide's +1.45, and an omega design, like every
    # other set's best.
    #
    # Tier 2 to match how the apj disulfide is treated: this is the OTHER CLOSURE CHEMISTRY on
    # the second target, not a lead. cSYNFFFRSC is the D-Cys-at-position-1 form; the all-L
    # CSYNFFFRSC sits at +8.34, so the chirality of that cysteine is doing real work here and
    # taking the better one is not a close call.
    ('431-uor', 'short__ssapp__CYD-DCYD__short_0035', 'omega', 2,
     'best uOR disulfide (+1.3); half this set was only built back on 2026-12-31, when the '
     'D-PHE106 chirality gate stopped rejecting uOR designs'),
]

# Scored, shown on the slides, and deliberately NOT in the set. Named here so "we did not pick
# one" is a decision on the record rather than an omission a reader has to notice.
#
# EMPTIED 2026-12-31 (user: keep disulfide, keep uOR). Both former entries moved into PICKS
# above. The list and its machinery stay -- an empty exclusions list is a claim ("nothing was
# held back") and is worth being able to make, and the next cohort will need it.
NOT_PICKED = []


def cohort_rows():
    '''-> {cohort: {(target, build_arm, structure): row}}, straight from selected.csv.'''
    out = {}
    for name, run, target, _caveat in cw.COHORTS:
        out[name] = {(r['target'], r['build_arm'], r['structure']): r
                     for r in cw.load(run, target)}
    return out


def run_of(cohort):
    for name, run, _t, _c in cw.COHORTS:
        if name == cohort:
            return os.path.join(RUNS, run)
    raise KeyError(cohort)


def find_pdbs(cohort, row):
    '''-> {arm: path} for arm in loose/tight -- the RELAXED complex, which is the scored one.

    Chunk dirs are <arm>__<target>__<scaffold>__<route>__<build_arm>__cNNNN and a structure name
    is NOT unique across targets or arms, so the glob is pinned on all four fields rather than
    on the file name.

    WHICH OF THE TWO SUBDIRECTORIES. A chunk holds `complexes/` and `relaxed/` with the same
    file name in each, and they are NOT peptide-and-complex -- both are the full complex,
    receptor chain B plus peptide chain P, with identical atom counts. `complexes/` is the
    relax INPUT (the chunk's own score.list points at it) and `relaxed/` is the OUTPUT. Only
    `relaxed/` is what selected.csv scored, and -- the part that makes picking the wrong one a
    silent error rather than a loud one -- only `relaxed/` carries the LINK record for the
    head-to-tail bond. Read the input file and the ring is open, which is the exact failure
    peptide_torsion.py exists to catch. So this ships the relaxed file and records the input's
    path in the manifest instead of copying it.
    '''
    run = run_of(cohort)
    found = {}
    for arm in ('loose', 'tight'):
        pat = '%s__%s__%s__*__%s__c*' % (arm, row['target'], row['scaffold'], row['build_arm'])
        hits = glob.glob(os.path.join(run, pat, 'relaxed', row['structure'] + '.pdb'))
        if len(hits) > 1:
            raise SystemExit('ambiguous: %d hits for %s %s %s'
                             % (len(hits), cohort, row['structure'], arm))
        if hits:
            found[arm] = hits[0]
    return found


def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def sequence_table(rows):
    '''Distinct peptides per cohort, each at its best referenced score. See fact 1.'''
    out = []
    for name, _run, _t, _c in cw.COHORTS:
        bys = collections.defaultdict(list)
        for r in rows[name].values():
            bys[r['_seq']].append(r)
        for seq, v in bys.items():
            best = min(v, key=lambda r: cw.f(r, 'dG_vs_native_tight'))
            out.append(dict(cohort=name, sequence=seq, n_structures=len(v),
                            best_structure=best['structure'],
                            best_build_arm=best['build_arm'],
                            best_dG_vs_native=cw.f(best, 'dG_vs_native_tight'),
                            best_ddg=cw.f(best, 'ddg_tight'),
                            target=best['target'], scaffold=best['scaffold']))
    out.sort(key=lambda d: (d['best_dG_vs_native'] is None, d['best_dG_vs_native']))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--copy', action='store_true', help='write the PDBs, not just the report')
    ap.add_argument('--out', default=OUTDIR)
    a = ap.parse_args()

    rows = cohort_rows()
    n_rows = sum(len(v) for v in rows.values())
    seqtab = sequence_table(rows)

    print('=' * 94)
    print('CLEAN SET   %d rows across %d cohorts  ->  %d distinct peptides'
          % (n_rows, len(rows), len({(d['target'], d['sequence']) for d in seqtab})))
    print('=' * 94)
    print('  %-11s %-14s %4s %10s %8s  %s'
          % ('cohort', 'sequence', 'n', 'vs_native', 'ddg', 'best structure'))
    for d in seqtab:
        print('  %-11s %-14s %4d %+10.2f %8.1f  %s'
              % (d['cohort'], d['sequence'], d['n_structures'],
                 d['best_dG_vs_native'], d['best_ddg'], d['best_structure']))
    print('\n  n is STRUCTURES for the 431 cohorts and BASINS for the i+1 cohorts -- those are')
    print('  different sampling units, so best-of-n is not comparable between the two halves.')

    # ------------------------------------------------------------------ the set
    picked, missing = [], []
    for cohort, struct, arm, tier, why in PICKS:
        tgt = dict(cw.COHORTS and [(n, t) for n, _r, t, _c in cw.COHORTS])[cohort]
        hits = [r for (t, b, s), r in rows[cohort].items()
                if s == struct and b == arm and (tgt is None or t == tgt)]
        if len(hits) != 1:
            missing.append((cohort, struct, arm, len(hits)))
            continue
        r = dict(hits[0], _cohort=cohort, _tier=tier, _why=why)
        picked.append(r)
    if missing:
        raise SystemExit('NOT CLEAN or not found in selected.csv -- a pick must be in the '
                         'gate-passing set:\n  ' +
                         '\n  '.join('%s %s %s (%d matches)' % m for m in missing))

    picked.sort(key=lambda r: (r['_tier'], cw.f(r, 'dG_vs_native_tight')))
    npep = len({(r['target'], r['_seq']) for r in picked})
    print('\n' + '=' * 94)
    print('THE SYNTHESIS SET   %d structures  ->  %d distinct peptides'
          % (len(picked), npep))
    print('=' * 94)
    print('  %-4s %-11s %-14s %8s %7s %6s  %s'
          % ('tier', 'cohort', 'sequence', 'vs_nat', 'ddg', 'size', 'why'))
    for r in picked:
        print('  %-4d %-11s %-14s %+8.2f %7.1f %6s  %s'
              % (r['_tier'], r['_cohort'], r['_seq'], cw.f(r, 'dG_vs_native_tight'),
                 cw.f(r, 'ddg_tight'), r.get('cluster_size', '1'), r['_why']))
    dupes = [s for s, n in collections.Counter(
        (r['target'], r['_seq']) for r in picked).items() if n > 1]
    for t, s in dupes:
        same = [r for r in picked if (r['target'], r['_seq']) == (t, s)]
        print('  NOTE: %s appears %d times (%s) -- ONE peptide, %d backbone conformations.'
              % (s, len(same), ', '.join(r['build_arm'] for r in same), len(same)))

    # Every cohort represented, or say which is not. A cohort that quietly contributes nothing
    # is the failure mode this whole script was written for.
    covered = {r['_cohort'] for r in picked}
    print('\nCOHORT COVERAGE   %d of %d cohorts contribute a pick'
          % (len(covered), len(cw.COHORTS)))
    for name, _run, _t, _c in cw.COHORTS:
        mine = [r for r in picked if r['_cohort'] == name]
        print('  %-11s %s' % (name, '%d pick(s), tier %s' %
                              (len(mine), ','.join(sorted({str(r['_tier']) for r in mine})))
                              if mine else 'NONE -- built, gated, scored, and nothing taken'))

    print('\nSCORED AND DELIBERATELY NOT PICKED')
    if not NOT_PICKED:
        print('  nothing. Every cohort is represented in the set above.')
    for cohort, struct, arm, why in NOT_PICKED:
        hits = [r for (_t, b, s), r in rows[cohort].items() if s == struct and b == arm]
        if len(hits) != 1:
            # A comparator that resolves to nothing prints a dash and reads like a missing
            # number rather than a wrong name. Fail instead.
            raise SystemExit('NOT_PICKED %s %s/%s: %d matches in selected.csv'
                             % (cohort, struct, arm, len(hits)))
        n = cw.f(hits[0], 'dG_vs_native_tight')
        print('  %-11s %-36s %s' % (cohort, struct[:36],
                                    '%+.2f vs native' % n if n is not None else '-'))
        print('      %s' % why)

    # ------------------------------------------------------------------ write
    #
    # A DRY RUN WRITES NOTHING. It used to write both CSVs, and that was a real defect rather
    # than untidiness: without --copy the md5, link_records and ssbond_records columns are
    # computed from the COPY, so they come out empty -- and the script would then overwrite the
    # shipped manifest.csv with a version whose integrity record was blank. Checking the set
    # ("has it drifted?") silently degraded the deliverable it was checking. Caught 2026-12-31
    # by re-verifying md5s after a dry run and finding all 24 "mismatched".
    manifest = []
    pdbdir = os.path.join(a.out, 'pdb')
    for r in picked:
        found = find_pdbs(r['_cohort'], r)
        if not found:
            raise SystemExit('no PDB on disk for %s %s' % (r['_cohort'], r['structure']))
        for arm, src in sorted(found.items()):
            name = '%s__%s__%s__%s.pdb' % (r['_cohort'], r['target'], r['structure'], arm)
            dst = os.path.join(pdbdir, name)
            if a.copy:
                os.makedirs(pdbdir, exist_ok=True)
                shutil.copy2(src, dst)
                lines = open(dst).read().splitlines()
                link = sum(1 for ln in lines if ln.startswith('LINK'))
                # SSBOND counts the PEPTIDE's own, chain P. The receptor brings its own two
                # (chain B), so a bare count of SSBOND lines is never zero and would pass a
                # check that the design's disulfide never has to satisfy.
                ss = sum(1 for ln in lines
                         if ln.startswith('SSBOND') and ln[15:16] == 'P' and ln[29:30] == 'P')
                # The ring closure is the whole point of the molecule, and each route records
                # it differently. An amide with no LINK, or a disulfide with no chain-P SSBOND,
                # is an OPEN chain to every reader downstream -- it scores a different omega
                # and gains free termini. Fail rather than ship it.
                route = r['structure'].split('__')[1]
                if route == 'amide' and not link:
                    raise SystemExit('%s: no LINK record -- the head-to-tail closure did not '
                                     'survive the copy' % name)
                if route in ('ssapp', 'ssmut') and not ss:
                    raise SystemExit('%s: no chain-P SSBOND -- the disulfide closure did not '
                                     'survive the copy' % name)
            else:
                link = ss = ''
            manifest.append(dict(
                file=name, cohort=r['_cohort'], tier=r['_tier'], target=r['target'],
                scaffold=r['scaffold'], build_arm=r['build_arm'], structure=r['structure'],
                sequence=r['_seq'], relax_arm=arm,
                dG_vs_native_tight=cw.f(r, 'dG_vs_native_tight'),
                ddg_tight=cw.f(r, 'ddg_tight'), torsion_tight=cw.f(r, 'torsion_tight'),
                cluster_size=r.get('cluster_size', '1'), why=r['_why'],
                link_records=link, ssbond_records=ss,
                source=os.path.relpath(src, ROOT),
                prerelax_input=os.path.relpath(
                    src.replace('/relaxed/', '/complexes/'), ROOT),
                md5=md5(src) if a.copy else ''))
    if a.copy:
        os.makedirs(a.out, exist_ok=True)
        with open(os.path.join(a.out, 'sequences_all_cohorts.csv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(seqtab[0]))
            w.writeheader()
            w.writerows(seqtab)
        with open(os.path.join(a.out, 'manifest.csv'), 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=list(manifest[0]))
            w.writeheader()
            w.writerows(manifest)

    # A deliverable directory is read by someone who did not build it, so a file left over from
    # an earlier set is worse here than anywhere else: it is indistinguishable from a pick.
    # Report strays rather than deleting them -- this script does not remove data.
    if os.path.isdir(pdbdir):
        want = {m['file'] for m in manifest}
        stray = sorted(f for f in os.listdir(pdbdir) if f not in want)
        if stray:
            print('\nSTRAY FILES in %s -- not in this manifest, DELETE THEM:' % pdbdir)
            for s in stray:
                print('  %s' % s)
            print('  rm %s/{%s}' % (pdbdir, ','.join(stray)) if len(stray) < 8 else
                  '  (%d files)' % len(stray))

    if a.copy:
        print('\nwrote %s/sequences_all_cohorts.csv (%d peptides)' % (a.out, len(seqtab)))
        print('wrote %s/manifest.csv (%d files)' % (a.out, len(manifest)))
        print('copied %d PDBs to %s/pdb/   (md5 in the manifest)' % (len(manifest), a.out))
    else:
        print('\nDRY RUN -- nothing written. %d peptides, %d PDBs would be copied to %s/pdb/.'
              % (len(seqtab), len(manifest), a.out))
        print('Re-run with --copy. (A dry run deliberately writes no CSV: md5 and the closure-'
              'record counts are read from the copy, so they would be blank.)')


if __name__ == '__main__':
    main()
