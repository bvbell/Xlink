'''Validate every closed design and write analysis_output/.

results.csv     one row per closed structure: motif RMSD, seed phi, closest receptor approach, verdict
summary.csv     one row per variant: closure yield, pass rate, best motif RMSD
'''
import csv, glob, json, os

from . import config, runner, struct, validate


def analyse(cfg):
    scan = config.read_scan(cfg['scan'])
    comp = struct.read(cfg['complex'])
    rec = (struct.chain_residues(comp, cfg['receptor_chain']) if cfg['receptor_chain'] else [])
    if not rec:
        print('no receptor_chain set: clash filtering is skipped, only motif RMSD and seed phi apply')
    outdir = os.path.join(cfg['dir'], 'analysis_output')
    os.makedirs(outdir, exist_ok=True)
    rows, per_variant = [], []
    for vid in [l.strip() for l in open(os.path.join(cfg['dir'], 'variants.txt')) if l.strip()]:
        idir = os.path.join(cfg['dir'], 'inputs', vid)
        man = json.load(open(os.path.join(idir, 'input.json')))
        native = struct.chain_residues(struct.read(cfg['scaffolds'][man['scaffold']],
                                                  cfg['motif_chain']), cfg['motif_chain'])
        seed_num = man['n_motif'] + 1 if man['route'] == 'amide' and man['added'] else None
        # ssapp prepends a Cys, so the motif starts at design position 2, not 1.
        lo, hi = man.get('motif_range', [1, man['n_motif']])
        offset = lo - 1
        # Anything outside the motif range was added by the route, so a D residue there is
        # deliberate -- the D-Cys of a DCYD pair, or a D turn seed like DPRO-GLY. A D residue
        # INSIDE the motif is a real chirality error (uOR's surviving D-PHE106). Without this,
        # `check` defaults to expect_d=() and every DCYD variant fails chirality by construction.
        expect_d = [i for i in range(1, man['n_motif'] + man.get('n_added', 0) + 1)
                    if not lo <= i <= hi]
        # Motif residues GenKIC re-sampled must not count as drift (user, 2026-11-06). The manifest
        # stores release_* in PDB numbering; `check` wants 1-based motif-relative positions.
        first = man.get('motif_first_pdb')
        released = ([x - first + 1 for x in man.get('release_n', []) + man.get('release_c', [])]
                    if first is not None else [])
        got = sorted(glob.glob(os.path.join(runner.variant_dir(cfg, vid), '*.pdb')))
        passes, best = 0, None
        for f in got:
            try:
                # `route` and `expect_d` are not optional for the disulfide routes. Defaulting
                # route to 'amide' walks the ring through a last->first peptide bond that does
                # not exist in a disulfide-closed macrocycle, and measures closure_ON between the
                # two Cys instead of the S-S -- so the real bond goes ungated and a meaningless
                # O...N is gated in its place. That phantom bond alone moved the geometry test's
                # ss planarity count from 685/1950 to 1581/1950.
                r = validate.check(f, native, rec, clash=cfg['validate']['clash'],
                                   motif_rmsd=cfg['validate']['motif_rmsd'], seed_num=seed_num,
                                   offset=offset, n_motif=man['n_motif'],
                                   route=man['route'], expect_d=expect_d, released=released)
            except (struct.StructError, ValueError) as e:
                rows.append({'variant': vid, 'structure': os.path.basename(f), 'pass': False,
                             'reasons': 'unreadable: %s' % e})
                continue
            r['variant'], r['structure'] = vid, os.path.basename(f)
            r['route'], r['scaffold'] = man['route'], man['scaffold']
            rows.append(r)
            passes += r['pass']
            if best is None or r['motif_rmsd'] < best:
                best = r['motif_rmsd']
        per_variant.append({'variant': vid, 'scaffold': man['scaffold'], 'route': man['route'],
                            'added': '-'.join(man['added']), 'turn': man['turn'] or '',
                            'nstruct': cfg['protocol']['nstruct'], 'closed': len(got),
                            'closure_yield': round(len(got) / cfg['protocol']['nstruct'], 3),
                            'passed': passes,
                            'pass_rate_of_closed': round(passes / len(got), 3) if got else 0.0,
                            'best_motif_rmsd': round(best, 2) if best is not None else ''})
    _write(os.path.join(outdir, 'results.csv'), rows,
           ['variant', 'scaffold', 'route', 'structure', 'motif_rmsd', 'seed_phi',
            'min_receptor_dist', 'closest_design_res', 'closest_receptor_res', 'pass', 'reasons'])
    per_variant.sort(key=lambda r: (-r['passed'], r['variant']))
    _write(os.path.join(outdir, 'summary.csv'), per_variant,
           ['variant', 'scaffold', 'route', 'added', 'turn', 'nstruct', 'closed', 'closure_yield',
            'passed', 'pass_rate_of_closed', 'best_motif_rmsd'])
    print('%-46s %6s %7s %7s %9s' % ('variant', 'closed', 'passed', 'yield', 'bestRMSD'))
    for r in per_variant:
        print('%-46s %6d %7d %7.2f %9s' % (r['variant'], r['closed'], r['passed'],
                                           r['closure_yield'], r['best_motif_rmsd']))
    print('\n%d structures over %d variants; %d passed'
          % (len(rows), len(per_variant), sum(r['passed'] for r in per_variant)))
    print('wrote %s/{results,summary}.csv' % outdir)
    return per_variant


def _write(path, rows, fields):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        w.writeheader()
        for r in rows:
            w.writerow(r)
