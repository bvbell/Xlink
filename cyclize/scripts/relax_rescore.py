#!/usr/bin/env python3
'''Relax and rescore the geometry test's chemically-sound structures, in two restraint arms.

This is the step the project has never taken. Every interface number on disk is an AS-IS, no-relax
number on archived structures: `apj/interface/{cyclic,linear}.xml` contain no relax movers, and no
CSV in the repo carries `motif_rmsd_relaxed` or `dG_vs_native`. So there is no baseline to compare
against -- this run IS the baseline.

Why it is needed (standing decision, user, 2026-11-06): a rigidly superimposed complex is not a
basis for judging a design. The gate that rejects almost everything is motif-receptor clash, which
is measured by dropping the peptide onto the receptor with nothing allowed to move. Whether those
overlaps are real or an artifact of rigid placement is exactly what a restrained relax answers.

TWO ARMS, because one cannot answer the question alone:

  loose   every CA at RELAX_SD (0.5 A) -- what interface.py has always done, and the protocol job
          50216944 validated. Relieves a rigid-placement clash, but the cheapest way to clear one
          is to slide the transplanted motif, and motif_rmsd_relaxed only reports that afterwards.
  tight   motif CA at --motif-sd (0.1 A), everything else at RELAX_SD. Forces the relax to move the
          added turn residues and the receptor sidechains instead of the pharmacophore.

A structure that clears the receptor in BOTH arms had a genuinely relievable clash. One that clears
only in `loose` cleared it by abandoning the motif, and the gate was right to reject it.

Selection is by placement-INDEPENDENT gates only (cis, omega, closure/S-S, self-contact, chirality,
and motif drift over the pinned residues). The receptor gates cannot be used to choose what to
relax, since judging them is the point of relaxing.

AFTER the relax it re-runs validate's geometry gates on the relaxed pose. Nothing in the pipeline
did that, and FastRelax moves backbone under a 0.5 A CA restraint, so omega, cis state and closure
are not guaranteed to survive -- which is precisely the class of defect that went undetected for
three weeks in the archived set.

Usage:  relax_rescore.py --plan            # write chunks.json, submit nothing
        relax_rescore.py --chunk N         # run one chunk (the sbatch entry point)
        relax_rescore.py --collect         # merge chunk CSVs -> relaxed.csv
'''
import argparse
import collections
import csv
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
CYC = os.path.dirname(HERE)
ROOT = os.path.dirname(CYC)
sys.path.insert(0, CYC)
sys.path.insert(0, HERE)

from cyclize import build, struct, validate, variants  # noqa: E402
import interface  # noqa: E402
from run_geometry_test import ARMS, RELAXED, load_scan  # noqa: E402

RECEPTOR_CHAIN = 'B'
RECEPTOR_GATES = ('motif residue', 'added residue')
# EXEMPT BY DEFAULT since 2026-12-31; re-enabled only behind --chirality-gate. See selected().
CHIRALITY_GATE = 'unexpected D residue'
ARM_SD = {'loose': None, 'tight': 0.1}      # None -> uniform RELAX_SD, interface.py's default
# Run outputs live in cyclize/runs/<YYYYMMDD>_<stage>_<jobid>/, never in scripts/, which is code.
# A `.VOID` / `.SUPERSEDED` / `.CRASHED` suffix on a run dir is its status; each carries a
# PROVENANCE file naming the command, its inputs and its job id.
RUNS = os.path.join(CYC, 'runs')
# There is NO default --out any more; it is required. The default used to chase "the live run",
# which meant editing it every cohort, and every time a run finished the default silently became
# a pointer at a deliverable that an --out-less invocation would overwrite in place. The
# 2026-12-29 reorg made that concrete: the default resolved to
# 4-results/2026-12-16_i1-unrestrained.SUPERSEDED, a finished tree. A required flag cannot rot.
# The input tree. This was hardcoded with no flag, which made it the one invisible coupling in the
# chain: the relax silently reads whatever build output sits here.
GEOM_TEST = os.path.join(RUNS, '2-builds/2026-10-30_main-cohort')


def selected(rescore_csv, exempt_chirality=True):
    '''-> rows passing every placement-independent gate.

    `exempt_chirality` ignores the unexpected-D-residue gate, and is the DEFAULT since
    2026-12-31. Pass False only to reproduce a pre-2026-12-31 selection.

    THE DEFAULT FLIPPED, AND WHY IT HAD TO. The 2026-12-29 decision below was implemented as an
    opt-in flag with the gate still on by default. It therefore reached exactly one run --
    4-results/2026-12-29_i1-uor-no-chirality-gate.FINAL -- and did NOT reach the 431 cohort,
    which was re-relaxed ring-held the next day without it. Measured 2026-12-31 by running this
    function both ways over 3-gates/2026-11-06_main-cohort/rescore.csv:

        route   cell         gate ON   exempt
        amide   uor/loop7          6       12
        amide   uor/omega          0       42     <- zeroed outright
        ssapp   uor/loop7         68       84
        ssapp   uor/omega          0      112     <- zeroed outright
        (apj is identical both ways, in both routes -- this is a uOR-only gate in practice)

    176 uOR structures were never relaxed, and both uOR omega cells vanished. Omega is the arm
    that yields the best design in every set that has both arms, so "uOR disulfides score
    badly" was an artifact of this flag's default. A standing decision that must be remembered
    as a flag is one that will be forgotten.

    WHY THE GATE GOES (user, 2026-12-29). The gate itself is correct -- apj
    flags 0 of 4200 despite 3400 of them carrying a D residue at i+1, so
    `expect_d` is not miscounting designed residues -- but on uOR it fires on
    exactly one residue, D-PHE106, which is inherited from the relaxed input
    scaffold and which no design choice can affect. Worse, it fires UNEVENLY
    across build arms: uor_i1/short/omega 995 of 1050 against short/loop7 466
    of 1050, purely because loop7 releases more of the motif to GenKIC and so
    rebuilds PHE106 as L more often. Gating on it therefore measures the target
    and silently biases the arm comparison. It costs uOR 107 selected against
    715, and zeroes short/omega outright (0 -> 521); apj is unchanged either way.

    This is a change of GATE, not of fact. PHE106 is still inverted and that
    measurement stays recorded; it is no longer allowed to reject designs.
    '''
    exempt = RECEPTOR_GATES + ((CHIRALITY_GATE,) if exempt_chirality else ())
    out = []
    for r in csv.DictReader(open(rescore_csv)):
        bad = [p for p in (r['reasons'] or '').split('; ')
               if p and not any(k in p for k in exempt)]
        if not bad:
            out.append(r)
    return out


def context(target, scaffold, arm):
    '''-> (motif residues, receptor ATOM lines, {variant_id: plan}) for one build cell.'''
    cfg = RELAXED[target]
    comp = struct.read(cfg['complex'])
    motif_all = struct.chain_residues(comp, 'A')
    keep = {r.num for r in struct.chain_residues(
        struct.read(os.path.join(cfg['scaffolds'], scaffold + '.pdb')), 'A')}
    motif = [r for r in motif_all if r.num in keep]
    rec_lines = [l for l in open(cfg['complex'])
                 if l.startswith(('ATOM', 'HETATM')) and l[21] == RECEPTOR_CHAIN]
    kw = {'target_loop': ARMS[arm]['target_loop']} if 'target_loop' in ARMS[arm] else {}
    # Must match run_geometry_test's enumeration exactly, or the plans looked up by variant id here
    # will not be the plans the structures were BUILT from -- the i1 cohort sweeps i+1 rather than
    # using TURN_SEEDS, and a mismatch would silently drop every i1 variant at `plans.get(...)`.
    if cfg.get('redesign_i1'):
        kw['seeds'] = variants.sweep_seeds()
    plans = {}
    for v in variants.enumerate_variants(scaffold, motif, load_scan(cfg['scan']), **kw):
        try:
            plans[v['id']] = build.plan(v, motif)
        except ValueError:
            continue
    return motif, rec_lines, plans


def released_of(plan):
    '''-> motif residues GenKIC re-sampled, 1-based motif-relative.'''
    lo, _ = plan['motif_range']
    return sorted(x - (lo - 1) for x in plan.get('release_n', []) + plan.get('release_c', []))


def pinned_of(plan):
    rel = set(released_of(plan))
    return ([i for i in range(1, plan['n'] + 1) if i not in rel],
            plan['motif_range'][0] - 1)


def plan_chunks(rescore_csv, per_chunk, exempt_chirality=True):
    '''Group the selection so each chunk shares one XML, then split. -> [chunk dict]'''
    rows = selected(rescore_csv, exempt_chirality=exempt_chirality)
    groups = collections.defaultdict(list)
    for r in rows:
        groups[(r['target'], r['scaffold'], r['route'], r['arm'])].append(
            {'variant': r['variant'], 'structure': r['structure']})
    chunks = []
    for relax_arm in sorted(ARM_SD):
        for key in sorted(groups):
            items = sorted(groups[key], key=lambda d: (d['variant'], d['structure']))
            for i in range(0, len(items), per_chunk):
                chunks.append({'relax_arm': relax_arm, 'target': key[0], 'scaffold': key[1],
                               'route': key[2], 'build_arm': key[3], 'items': items[i:i + per_chunk]})
    return chunks


def run_chunk(c, out_dir, idx, geom_test=GEOM_TEST, ring_cst=False):
    target, scaffold, route = c['target'], c['scaffold'], c['route']
    motif, rec_lines, plans = context(target, scaffold, c['build_arm'])
    tag_routes = 'amide' if route == 'amide' else 'ss'
    src_dir = os.path.join(geom_test,
                           '%s__%s__%s__%s' % (target, scaffold, c['build_arm'], tag_routes))
    label = '%s__%s__%s__%s__%s' % (c['relax_arm'], target, scaffold, route, c['build_arm'])
    # The work dir carries the CHUNK INDEX, not just the label. A group larger than --per-chunk
    # splits across several chunks that all share a label -- 16 of the 20 labels in the 431-structure
    # plan do, up to 4 chunks each -- and those run as concurrent array tasks. Sharing a work dir
    # means sharing `score.list`, `score.xml` and `score.sc`, and score_group deletes a leftover
    # scorefile before Rosetta appends to it, so concurrent tasks silently drop each other's rows and
    # every dropped row surfaces only as "no score row for <tag>".
    work = os.path.join(out_dir, '%s__c%04d' % (label, idx))
    cdir = os.path.join(work, 'complexes')
    os.makedirs(cdir, exist_ok=True)

    # One XML per chunk, so every structure in it must share motif range and Cys positions. They do:
    # the chunk is keyed on (target, scaffold, route, build_arm).
    any_plan = plans[c['items'][0]['variant']]
    pinned, offset = pinned_of(any_plan)
    n, last = any_plan['n'], any_plan['last']
    motif_resnums = '%d-%d' % (offset + 1, offset + n)
    disulfide = None
    if route in ('ssapp', 'ssmut'):
        sg = sorted(i for i in range(1, last + 1) if not offset + 1 <= i <= offset + n) or None
        # ssapp prepends one Cys and appends one; ssmut mutates in place and has no added residues.
        disulfide = '%d:%d' % (sg[0], sg[-1]) if sg else None

    built, pre = [], {}
    for it in c['items']:
        plan = plans.get(it['variant'])
        if plan is None:
            continue
        p_pinned, p_off = pinned_of(plan)
        src = os.path.join(src_dir, it['variant'], it['structure'])
        if not os.path.exists(src):
            print('  MISSING %s' % src, flush=True)
            continue
        dest = os.path.join(cdir, '%s__%s.pdb' % (it['variant'], it['structure'][:-4]))
        try:
            rms = interface.build_complex(src, motif, rec_lines, p_off, dest, fit=p_pinned)
        except (struct.StructError, ValueError) as e:
            print('  SKIP %s: %s' % (dest, e), flush=True)
            continue
        built.append(dest)
        pre[os.path.basename(dest)[:-4]] = {'motif_rmsd': rms, 'src': src, 'plan': plan,
                                            'pinned': p_pinned, 'offset': p_off,
                                            'released': released_of(plan)}
    if not built:
        print('%s: nothing to score' % label, flush=True)
        return []

    rdir = os.path.join(work, 'relaxed')
    # `last` is the design's residue count, and the complex is written peptide-first, so it is
    # also the peptide's pose-numbering range -- exactly what ring_cst_lines needs.
    scores, rdir = interface.score_group(
        work, 'score', built, cyclic=(route == 'amide'), receptor_chain=RECEPTOR_CHAIN,
        relax=True, ex=True, motif_resnums=motif_resnums,
        motif_sd=ARM_SD[c['relax_arm']], disulfide=disulfide, rdir=rdir,
        n_pep=last if ring_cst else None)

    rows = []
    for dest in built:
        key = os.path.basename(dest)[:-4]
        info = pre[key]
        sc = scores.get(key, {})
        relaxed = os.path.join(rdir, key + '.pdb') if rdir else None
        row = {'relax_arm': c['relax_arm'], 'target': target, 'scaffold': scaffold, 'route': route,
               'build_arm': c['build_arm'], 'structure': key,
               'motif_rmsd': round(info['motif_rmsd'], 3),
               'dG_separated': sc.get('if_dG_separated', sc.get('dG_separated', '')),
               'dSASA_int': sc.get('if_dSASA_int', ''), 'ddg': sc.get('ddg', ''),
               'total_score': sc.get('total_score', '')}
        if relaxed and os.path.exists(relaxed):
            # `released` is not optional here -- see interface.in_place_motif_rmsd. Without it the
            # residues GenKIC re-sampled dominate the number, the as-is complex already scores 6-7 A
            # on it, and the column stops measuring relax-induced motion at all.
            mr, mr_all = interface.in_place_motif_rmsd(relaxed, motif, info['offset'],
                                                       released=info['released'])
            row['motif_rmsd_relaxed'] = round(mr, 3)
            row['motif_rmsd_relaxed_all'] = round(mr_all, 3)
            row['pep_shift'] = round(interface.peptide_shift(dest, relaxed), 3)
            # Re-validate the RELAXED pose. FastRelax moves backbone under a 0.5 A CA restraint, so
            # none of the geometry gates are guaranteed to survive it, and nothing checked before.
            try:
                des = struct.chain_residues(struct.read(relaxed), interface.PEP_CHAIN)
                rec = struct.chain_residues(struct.read(relaxed), RECEPTOR_CHAIN)
                bonds = validate.ring_bonds(des, cyclic=(route == 'amide'))
                row['post_omega_max_dev'] = round(
                    max(validate._planarity(o) for _, _, o in bonds), 2) if bonds else ''
                row['post_n_cis'] = sum(1 for _, _, o in bonds if abs(o) < validate.CIS_CUTOFF)
                g = validate.closure_geometry(des, route)
                row['post_closure_ON'] = round(g['closure_ON'], 3) if g['closure_ON'] else ''
                row['post_ss_dist'] = round(g['ss_dist'], 3) if g['ss_dist'] else ''
                # chi3 and chirality had no post-relax counterpart, so the disulfide gate was only
                # half re-checked after the relax (SS_DIST but not SS_CHI3) and the chirality gate
                # not at all. Same derivation as rescore_geom_test.py:91 -- every residue outside
                # the motif range is allowed to be D (the turn seed, the D-Cys of a DCYD pair).
                row['post_ss_chi3'] = round(g['ss_chi3'], 1) if g['ss_chi3'] is not None else ''
                lo, hi = info['plan']['motif_range']
                expect_d = {i for i in range(1, info['plan']['last'] + 1) if not lo <= i <= hi}
                row['post_n_bad_chirality'] = sum(
                    1 for r_ in validate.d_residues(des) if r_.num not in expect_d)
                intra, polar = validate.min_intra_distance(des)
                row['post_intra_min'] = round(intra, 2)
                row['post_intra_min_polar'] = round(polar, 2)
                # NOTE post_min_receptor_dist is NOT validate.check's min_receptor_dist. It is the
                # minimum over EVERY design atom, motif and added alike, and production applies two
                # different thresholds to those two subsets -- clash=3.0 A for added residues,
                # motif_clash=2.2 A for motif residues. A single all-atom minimum cannot express
                # that gate, so it is kept (it is a sound lower bound: all-atom >= 2.2 implies the
                # motif gate passes) and the two gateable quantities are reported beside it under
                # validate's own names.
                mlo = info['offset'] + 1
                mhi = info['offset'] + info['plan']['n']
                def _closest(sub):
                    return min((struct.dist(x, y)
                                for d in sub for b in rec
                                for x in d.atoms.values() for y in b.atoms.values()), default=None)
                motif_res = [d for d in des if mlo <= d.num <= mhi]
                added_res = [d for d in des if not mlo <= d.num <= mhi]
                best = _closest(des)
                row['post_min_receptor_dist'] = round(best, 2) if best is not None else ''
                m_best, a_best = _closest(motif_res), _closest(added_res)
                row['post_min_motif_receptor_dist'] = round(m_best, 2) if m_best is not None else ''
                row['post_min_added_receptor_dist'] = round(a_best, 2) if a_best is not None else ''
            except (struct.StructError, ValueError) as e:
                row['post_error'] = str(e)
        rows.append(row)
    return rows


FIELDS = ['relax_arm', 'target', 'scaffold', 'route', 'build_arm', 'structure',
          'motif_rmsd', 'motif_rmsd_relaxed', 'motif_rmsd_relaxed_all', 'pep_shift',
          'post_min_receptor_dist', 'post_min_motif_receptor_dist', 'post_min_added_receptor_dist',
          'post_omega_max_dev', 'post_n_cis', 'post_closure_ON',
          'post_ss_dist', 'post_ss_chi3', 'post_n_bad_chirality',
          'post_intra_min', 'post_intra_min_polar',
          'dG_separated', 'dSASA_int', 'ddg', 'total_score', 'post_error']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--rescore',
                    default=os.path.join(RUNS, '3-gates/2026-11-06_main-cohort', 'rescore.csv'))
    ap.add_argument('--geom-test', default=GEOM_TEST,
                    help='build-output tree the structures are read from')
    ap.add_argument('--out', required=True,
                    help='run dir to write into, runs/4-results/<date>_<name>/. Required: a '
                         'defaulted --out eventually points at a finished run and overwrites it.')
    ap.add_argument('--per-chunk', type=int, default=20)
    ap.add_argument('--plan', action='store_true')
    ap.add_argument('--chunk', type=int)
    ap.add_argument('--collect', action='store_true')
    # Kept as an accepted no-op: four PROVENANCE files and the README carry this flag, and they
    # are records of what was run. They keep working and keep meaning what they say.
    ap.add_argument('--no-chirality-gate', action='store_true',
                    help='no-op since 2026-12-31: exempt is now the default')
    ap.add_argument('--chirality-gate', action='store_true',
                    help='REJECT designs carrying an unexpected D residue. OFF by default '
                         'since 2026-12-31. See selected(): on uOR it fires on D-PHE106, a '
                         'property of the input scaffold that no design choice affects, and '
                         'it fires unevenly across build arms.')
    ap.add_argument('--ring-cst', action='store_true',
                    help='restrain omega on every peptide bond, and the closure carbonyl, THROUGH '
                         'the relax (interface.ring_cst_lines). Off by default so an unflagged '
                         'invocation reproduces the protocol every run on disk used.')
    a = ap.parse_args()
    # Must be absolute: score_group runs Rosetta with cwd=work and passes the -l list by this path,
    # so a relative one resolves against the work dir and Rosetta exits with "Unable to open list
    # file" before it reads a single structure.
    a.out = os.path.abspath(a.out)
    os.makedirs(a.out, exist_ok=True)
    cpath = os.path.join(a.out, 'chunks.json')

    if a.plan:
        chunks = plan_chunks(a.rescore, a.per_chunk,
                             exempt_chirality=not a.chirality_gate)
        json.dump(chunks, open(cpath, 'w'), indent=1)
        n = sum(len(c['items']) for c in chunks)
        print('%d chunks, %d structure-scorings (%d structures x %d arms)'
              % (len(chunks), n, n // len(ARM_SD), len(ARM_SD)))
        print('array indices 0-%d' % (len(chunks) - 1))
        return

    if a.collect:
        rows = []
        for f in sorted(glob.glob(os.path.join(a.out, 'chunk_*.csv'))):
            rows += list(csv.DictReader(open(f)))
        dest = os.path.join(a.out, 'relaxed.csv')
        with open(dest, 'w', newline='') as fh:
            w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction='ignore')
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, '') for k in FIELDS})
        print('wrote %s (%d rows)' % (dest, len(rows)))
        return

    if a.chunk is None:
        sys.exit('need --plan, --chunk N or --collect')
    chunks = json.load(open(cpath))
    if a.chunk >= len(chunks):
        sys.exit('chunk %d out of range (%d chunks)' % (a.chunk, len(chunks)))
    c = chunks[a.chunk]
    print('chunk %d: %s/%s/%s/%s %s, %d structures%s'
          % (a.chunk, c['relax_arm'], c['target'], c['scaffold'], c['route'], c['build_arm'],
             len(c['items']), ', ring restraints ON' if a.ring_cst else ''), flush=True)
    rows = run_chunk(c, a.out, a.chunk, geom_test=a.geom_test, ring_cst=a.ring_cst)
    dest = os.path.join(a.out, 'chunk_%04d.csv' % a.chunk)
    with open(dest, 'w', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, '') for k in FIELDS})
    print('wrote %s (%d rows)' % (dest, len(rows)))


if __name__ == '__main__':
    main()
