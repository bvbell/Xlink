'''python3 tests/test_cyclize.py  (~2 s, no Rosetta needed)

Pins the parts that encode the science rather than the plumbing: the hairpin register, the rules that
decide which routes a scaffold is eligible for, the phi-sign turn-seed rules, and the index arithmetic
in the generated XML. A Rosetta run is NOT exercised here -- use `cyclize smoke` for that.
'''
import inspect
import math
import os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
REPO = os.path.dirname(ROOT)
sys.path.insert(0, ROOT)

from cyclize import build, config, hairpin, runner, struct, validate, variants   # noqa: E402

FAILS = []


def check(label, got, want):
    if got != want:
        FAILS.append('%s: got %r, want %r' % (label, got, want))
        print('  FAIL %s: got %r, want %r' % (label, got, want))
    else:
        print('  ok   %s' % label)


def approx(label, got, want, tol=0.05):
    if got is None or abs(got - want) > tol:
        FAILS.append('%s: got %s, want %s +/- %s' % (label, got, want, tol))
        print('  FAIL %s: got %s, want %s' % (label, got, want))
    else:
        print('  ok   %s (%.2f)' % (label, got))


def motif(path, chain='A'):
    return struct.chain_residues(struct.read(os.path.join(REPO, path), chain), chain)


def test_register():
    '''Every backbone H-bond in both CDR3s obeys i + j = 209, with no exceptions.'''
    print('register')
    for pdb, chain in [('apj_complex.pdb', 'A'), ('uor_complex.pdb', 'A')]:
        full = [r for r in motif(pdb, chain) if 94 <= r.num <= 115]
        k, n_ok, n_tot = hairpin.register(full)
        check('%s register K' % pdb, k, 209)
        check('%s all H-bonds agree' % pdb, n_ok, n_tot)
    # Every scaffold the user selected is on-register, which forces an even residue count.
    for path in ['apj_scaffolds/short.pdb', 'apj_scaffolds/medium.pdb', 'apj_scaffolds/long.pdb',
                 'uOR_scaffolds/short.pdb', 'uOR_scaffolds/medium.pdb', 'uOR_scaffolds/long.pdb']:
        res = motif(path)
        check('%s termini sum' % path, res[0].num + res[-1].num, 209)
        check('%s even length' % path, len(res) % 2, 0)


def test_staple_eligibility():
    '''Only uOR/short's terminal pair is close enough to staple by mutation (Cb-Cb 4.4 A).'''
    print('staple eligibility')
    want = {'apj_scaffolds/short.pdb': False, 'apj_scaffolds/medium.pdb': False,
            'apj_scaffolds/long.pdb': False, 'uOR_scaffolds/short.pdb': True,
            'uOR_scaffolds/medium.pdb': False, 'uOR_scaffolds/long.pdb': False}
    for path, ok in want.items():
        t = hairpin.terminal_pair(motif(path), 209)
        check('%s staple_ok' % path, t['staple_ok'], ok)
    approx('uOR/short Cb-Cb', hairpin.terminal_pair(motif('uOR_scaffolds/short.pdb'), 209)['cb'], 4.4)


def test_turn_rules():
    '''L-Pro can never sit at i+1; the seed table must be self-consistent.'''
    print('turn seed rules')
    for a, b, turn, _ in variants.TURN_SEEDS:
        check('seed %s-%s valid' % (a, b), variants.check_seed(a, b, turn), True)
    try:
        variants.check_seed('PRO', 'GLY', "II'")
        FAILS.append('L-Pro at i+1 was accepted')
        print('  FAIL L-Pro at i+1 was accepted')
    except variants.VariantError:
        print('  ok   L-Pro at i+1 rejected')
    check("turn_type(+,-)", hairpin.turn_type(60, -80), "II'")
    check("turn_type(+,+)", hairpin.turn_type(60, 90), "I'")
    check("turn_type(-,-) not a hairpin turn", hairpin.turn_type(-60, -30) in hairpin.HAIRPIN_TURNS, False)


def test_offregister_refused():
    '''An off-register motif must be a hard error, not a silently bad design.'''
    print('off-register refusal')
    res = motif('apj_scaffolds/long.pdb')[:-1]     # 99-109, sums to 208
    try:
        variants.enumerate_variants('bad', res, {})
        FAILS.append('off-register motif was accepted')
        print('  FAIL off-register motif was accepted')
    except variants.VariantError as e:
        check('mentions the register', 'register' in str(e), True)


def test_plan_indices():
    '''The generated pose layout and GenKIC loop must match what build.py documents.'''
    print('plan indices')
    res = motif('apj_scaffolds/long.pdb')
    scan = config.read_scan(os.path.join(REPO, 'flexddg/apj_nb/analysis_output/alascan_summary.csv'))
    vs = {v['id']: v for v in variants.enumerate_variants('long', res, scan)}

    amide = build.plan(vs['long__amide__DPRO-GLY'], res)
    check('amide last residue', amide['last'], 14)
    check('amide loop', amide['loop'], [13, 14, 1, 2, 3])
    check('amide loop >= 4 so sampling is not fully determined', len(amide['loop']) >= 4, True)
    check('amide closes C->N', (amide['close']['atom1'], amide['close']['atom2']), ('C', 'N'))
    check('amide seeded residue', build.seeded(vs['long__amide__DPRO-GLY'], amide['n']), 13)

    ss = build.plan(vs['long__ssapp__CYD-CYD'], res)
    check('ssapp motif shifted by the prepend', ss['motif_range'], (2, 13))
    check('ssapp closes SG-SG', (ss['close']['atom1'], ss['close']['atom2']), ('SG', 'SG'))
    check('ssapp loop crosses the disulfide', ss['loop'][:2], [14, 1])
    # The rama perturber aborts on residues lacking a polymer connection; in this topology the ring
    # closes through the S-S, so residues 1 and 14 are polymer-terminal.
    check('ssapp polymer termini excluded', ss['polymer_termini'], {1, 14})
    # The motif offset must reach the manifest: validation pairs design to native positionally, and
    # an offset of 0 here misaligned every pair, so the first apj run scored 0 of 150 ssapp structures.
    check('ssapp motif offset is 1', ss['motif_range'][0] - 1, 1)
    check('amide motif offset is 0', amide['motif_range'][0] - 1, 0)

    x = build.xml(vs['long__amide__DPRO-GLY'], amide, config.DEFAULTS['protocol'])
    check('DPRO is built', 'resname="DPRO"' in x, True)
    check('rama filter off by default', 'rama_prepro_check' in x, False)
    check('relax is MoveMap-restricted', '<MoveMap' in x, True)
    check('motif is pinned', 'AddConstraintsToCurrentConformationMover' in x, True)
    check('amide uses PeptideCyclizeMover', 'PeptideCyclizeMover' in x, True)

    xs = build.xml(vs['long__ssapp__CYD-CYD'], ss, config.DEFAULTS['protocol'])
    check('ssapp uses ForceDisulfides', 'ForceDisulfides' in xs, True)
    check('ssapp prepends', '<Prepend' in xs, True)
    # Without these the sulfurs are never moved off the extended build geometry and ssapp closes 0/50.
    check('ssapp randomizes the S-S torsion',
          '<AddAtoms res1="14" atom1="SG" res2="1" atom2="SG"/>' in xs, True)
    # Count only the randomize_dihedral atoms. set_dihedral perturbers (omega_trans) also emit
    # <AddAtoms>, so an unscoped count conflates the two and moves whenever either changes.
    def addatoms_of(xml, effect):
        out, inside = [], False
        for line in xml.splitlines():
            if 'AddPerturber' in line:
                inside = ('effect="%s"' % effect) in line
            elif inside and '<AddAtoms' in line:
                out.append(line)
        return out
    addatoms = addatoms_of(xs, 'randomize_dihedral')
    check('ssapp randomizes both Cys side chains',
          sum('atom1="CB"' in l and 'atom2="SG"' in l for l in addatoms), 2)
    check('ssapp randomizes 7 torsions in total', len(addatoms), 7)
    check('ssapp randomizes the terminal Cys backbone',
          '<AddAtoms res1="14" atom1="N" res2="14" atom2="CA"/>' in xs, True)
    check('ssapp has 3 randomize_dihedral perturbers',
          xs.count('effect="randomize_dihedral"'), 3)
    check('amide has none', x.count('effect="randomize_dihedral"'), 0)

    # omega_trans: every sampled peptide bond is pinned trans, because GenKIC leaves omega free
    # (see variants.TARGET_LOOP) and that is what produced the cis / non-planar bonds flanking the
    # closure in the first design set.
    check('amide pins omega trans', x.count('effect="set_dihedral"'), len(amide['loop']) - 1)
    check('amide omega value is 180', x.count('<AddValue value="180"/>'), len(amide['loop']) - 1)
    ss_omega = addatoms_of(xs, 'set_dihedral')
    check('ssapp skips the S-S bond when pinning omega',
          any('atom1="SG"' in l for l in ss_omega), False)
    check('ssapp pins omega on its peptide bonds only', len(ss_omega), len(ss['loop']) - 2)

    off = dict(config.DEFAULTS['protocol'], omega_trans=False)
    check('omega_trans is switchable off',
          'set_dihedral' in build.xml(vs['long__amide__DPRO-GLY'], amide, off), False)

    # The anchor junction: the bond from the motif to the first APPENDED residue. PeptideStubMover
    # builds it at omega = 0 (cis) and GenKIC cannot reach it -- it is outside the closed chain, and
    # apply_set_dihedral hard-asserts on anything outside. Measured cis in 270/270 structures of the
    # 50344068 geometry test. It is pinned by a SetTorsion before GenKIC, NOT by a perturber, so it
    # must survive omega_trans=False as well: it is a build defect, not a sampling choice.
    check('amide pins the anchor junction trans',
          '<Torsion residue="%d" torsion_name="omega" angle="180"/>' % amide['n'] in x, True)
    check('ssapp pins its appended junction trans',
          '<Torsion residue="%d" torsion_name="omega" angle="180"/>' % (ss['n'] + 1) in xs, True)
    check('the junction fix is independent of omega_trans',
          'trans_junction' in build.xml(vs['long__amide__DPRO-GLY'], amide, off), True)
    check('the junction is set before GenKIC runs',
          x.index('<Add mover="trans_junction"/>') < x.index('<Add mover="genkic"/>'), True)


def test_geometry_gates():
    """The gates added 2026-10-30, after 311 chemically invalid designs passed validation.

    Each assertion corresponds to a defect that actually shipped; see validate.py's docstring.
    Fixtures are built from ideal geometry rather than from archived PDBs, which are gitignored
    and purge with $SCRATCH.
    """
    print('geometry gates')
    from cyclize import validate

    def res(num, name, **atoms):
        r = struct.Residue('A', num, name)
        r.atoms = {k: list(v) for k, v in atoms.items()}
        return r

    # planarity folds both planar values onto zero
    check('omega 180 is planar', round(validate._planarity(180.0), 6), 0.0)
    check('omega -179 is near planar', round(validate._planarity(-179.0), 6), 1.0)
    check('omega 0 is planar but cis', round(validate._planarity(0.0), 6), 0.0)
    check('omega 90 is maximally non-planar', round(validate._planarity(90.0), 6), 90.0)

    # a trans and a cis dipeptide, built by placing CA atoms either side of the C-N bond
    trans = [res(1, 'ALA', CA=(0, 1.2, 0), C=(0, 0, 0), N=(0, 0, 0)),
             res(2, 'ALA', N=(1.33, 0, 0), CA=(1.9, -1.2, 0), C=(3, 0, 0))]
    trans[0].atoms['C'] = [0.0, 0.0, 0.0]
    trans[1].atoms['N'] = [1.33, 0.0, 0.0]
    bonds = validate.ring_bonds(trans, cyclic=False)
    check('one bond between two residues', len(bonds), 1)
    check('CA atoms on opposite sides read as trans', abs(bonds[0][2]) > 90, True)

    cis = [res(1, 'ALA', CA=(0, 1.2, 0), C=(0, 0, 0)),
           res(2, 'PRO', N=(1.33, 0, 0), CA=(1.9, 1.2, 0), C=(3, 0, 0))]
    bonds = validate.ring_bonds(cis, cyclic=False)
    check('CA atoms on the same side read as cis', abs(bonds[0][2]) < 90, True)
    # the rule is no cis AT ALL, so a cis-Pro must still be caught
    check('cis before proline is still cis', cis[1].name, 'PRO')

    # amide closure: O must be ~2.25 A from the next N, not on top of it
    good = [res(1, 'GLY', N=(2.25, 0, 0)), res(2, 'GLY', C=(0, 0, 0), O=(0, 0, 0))]
    good[1].atoms['O'] = [0.0, 0.0, 0.0]
    g = validate.closure_geometry(good, 'amide')
    check('closure O...N measured', round(g['closure_ON'], 2), 2.25)
    bad = [res(1, 'GLY', N=(0.38, 0, 0)), res(2, 'GLY', C=(1.3, 0, 0), O=(0, 0, 0))]
    g = validate.closure_geometry(bad, 'amide')
    check('the 0.38 A failure mode is measurable', round(g['closure_ON'], 2), 0.38)

    # disulfide closure
    ss = [res(1, 'CYS', CB=(0, 1.5, 0), SG=(0, 0, 0)),
          res(2, 'CYS', SG=(2.05, 0, 0), CB=(2.05, 0, 1.5))]
    g = validate.closure_geometry(ss, 'ssapp')
    check('S-S distance measured', round(g['ss_dist'], 2), 2.05)
    check('chi3 is gauche for perpendicular CBs', round(abs(g['ss_chi3'])), 90)
    check('amide route reports no S-S', validate.closure_geometry(ss, 'amide')['ss_dist'], None)

    # self-intersection, with polar pairs held to a slacker cutoff
    far = [res(1, 'ALA', CB=(0, 0, 0)), res(2, 'ALA', CB=(10, 0, 0)),
           res(3, 'ALA', CB=(20, 0, 0)), res(4, 'ALA', CB=(30, 0, 0))]
    nonpolar, polar = validate.min_intra_distance(far)
    check('non-adjacent carbons measured', round(nonpolar), 20)
    check('no polar pair present', polar == float('inf'), True)
    near = [res(1, 'ALA', CB=(0, 0, 0)), res(2, 'ALA', CB=(10, 0, 0)),
            res(3, 'ALA', CB=(1.5, 0, 0)), res(4, 'ALA', CB=(30, 0, 0))]
    nonpolar, _ = validate.min_intra_distance(near)
    check('threading is caught', nonpolar < validate.INTRA_MIN, True)
    hb = [res(1, 'ASN', OD1=(0, 0, 0)), res(2, 'ALA', CB=(10, 0, 0)),
          res(3, 'ASN', ND2=(2.8, 0, 0)), res(4, 'ALA', CB=(30, 0, 0))]
    _, polar = validate.min_intra_distance(hb)
    check('a 2.8 A N...O pair is allowed as a hydrogen bond',
          polar >= validate.INTRA_MIN_POLAR, True)

    # chirality: the sign convention is fixed against experimental 9v32 (all L, all positive)
    nb = struct.chain_residues(struct.read('../9v32_complex.pdb'), 'H')
    check('experimental Fab has no D residues', len(validate.d_residues(nb)), 0)
    uor = struct.chain_residues(struct.read('../uor_complex.pdb'), 'A')
    check('uOR nanobody has exactly 6 D residues', len(validate.d_residues(uor)), 6)
    check('and they are 102-107',
          [r.num for r in validate.d_residues(uor)], [102, 103, 104, 105, 106, 107])
    apj = struct.chain_residues(struct.read('../apj_complex.pdb'), 'A')
    check('apj nanobody has none', len(validate.d_residues(apj)), 0)


def test_ssmut_needs_no_sampling():
    '''uOR/short staples the native pair, so there is no loop and no bond to declare.'''
    print('ssmut')
    res = motif('uOR_scaffolds/short.pdb')
    scan = config.read_scan(os.path.join(REPO, 'flexddg/uor_nb/analysis_output/alascan_summary.csv'))
    vs = {v['id']: v for v in variants.enumerate_variants('short', res, scan)}
    check('ssmut offered for uOR/short', 'short__ssmut__CYS-CYS' in vs, True)
    p = build.plan(vs['short__ssmut__CYS-CYS'], res)
    check('no residues added', p['added'], [])
    check('no loop', p['loop'], [])
    check('no sampling', p['sample'], False)
    # MutateResidue makes a plain CYS with no SG connection, so DeclareBond would fail here;
    # ForceDisulfides applies the CYD patch and forms the bond itself.
    check('bond not declared explicitly', p['declare'], False)
    check('both termini mutated', sorted(n for n, _ in p['mutate']), [1, 8])


def test_motif_identified_by_position():
    """ssmut adds nothing, so Rosetta keeps the input PDB numbering while other routes renumber 1..N.

    validate.check must therefore locate the motif by position, not by residue number: a numeric range
    matched the renumbered routes but not ssmut, which reported its own motif hotspot Y102 as an
    "added residue" clashing with the receptor and failed all 50 uOR structures.
    """
    print('motif located by position')
    res = motif('uOR_scaffolds/short.pdb')
    check('scaffold keeps PDB numbering', (res[0].num, res[-1].num), (101, 108))
    scan = config.read_scan(os.path.join(REPO, 'flexddg/uor_nb/analysis_output/alascan_summary.csv'))
    vs = {v['id']: v for v in variants.enumerate_variants('short', res, scan)}
    p_ss = build.plan(vs['short__ssmut__CYS-CYS'], res)
    p_am = build.plan(vs['short__amide__DPRO-GLY'], res)
    check('ssmut adds nothing, so numbering is untouched', p_ss['added'], [])
    check('amide adds 2, so the pose is renumbered', len(p_am['added']), 2)
    # Both start the motif at design position 1 here; the offset only differs for ssapp.
    check('ssmut offset', p_ss['motif_range'][0] - 1, 0)
    check('ssapp offset differs', build.plan(vs['short__ssapp__CYD-CYD'], res)['motif_range'][0] - 1, 1)


def test_cys_names():
    """There is no "DCYD": the D disulfide cysteine must be spelled "DCYS:disulfide"."""
    print('cysteine naming')
    labels = [l for l, _ in variants.CYS_FORMS]
    resnames = [r for _, r in variants.CYS_FORMS]
    check('L form resname', resnames[0], 'CYD')
    check('D form resname', resnames[1], 'DCYS:disulfide')
    check('no bare DCYD is ever emitted as a resname', 'DCYD' in resnames, False)
    # A colon cannot appear in a variant id, because ids become directory names.
    for lab in labels:
        check('label %s is path-safe' % lab, ':' in lab or '/' in lab, False)
    res = motif('apj_scaffolds/long.pdb')
    scan = config.read_scan(os.path.join(REPO, 'flexddg/apj_nb/analysis_output/alascan_summary.csv'))
    for v in variants.enumerate_variants('long', res, scan):
        if ':' in v['id'] or '/' in v['id']:
            FAILS.append('variant id %r is not path-safe' % v['id'])
            print('  FAIL variant id %r is not path-safe' % v['id'])
    print('  ok   every variant id is path-safe')


def test_sequences_reads_every_route():
    """selected_sequences.py hardcoded route='amide' in its glob and so wrote an EMPTY
    sequences.csv for the ssapp run -- every row missed and fell into `missing`, which is
    only a warning. And Rosetta spells the D half of a disulfide DCS, not the DCY its
    truncation rule predicts, so 44 ring cysteines read as 'X'. Both silent, both 2026-12-30."""
    print('selected_sequences reads every route')
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'selseq', os.path.join(ROOT, 'scripts', 'selected_sequences.py'))
    ss = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(ss)

    # The disulfide pair must both resolve, and to the SAME letter in opposite case.
    check('CYS (L disulfide half) -> C', ss.one_letter('CYS'), ('C', False))
    check('DCS (D disulfide half) -> c', ss.one_letter('DCS'), ('c', True))
    check('no disulfide residue reads as X',
          [ss.one_letter(x)[0] for x in ('CYS', 'DCS')].count('X'), 0)
    # The glob must not pin a route. Reading the source is the point: a literal here is
    # invisible at runtime because a total miss looks like "no structures", not an error.
    src = inspect.getsource(ss.main)
    pat = [l for l in src.splitlines() if "'tight__%s__%s__%s__%s__c*'" in l]
    check('the structure glob exists', len(pat), 1)
    nxt = src.splitlines()[src.splitlines().index(pat[0]) + 1]
    check("route is a wildcard, not a hardcoded route name", "'*'" in nxt, True)
    for route in ('amide', 'ssapp', 'ssmut'):
        check('no %r literal in the glob line' % route, repr(route) in nxt, False)


def test_runs_helper():
    print('misc helpers')
    check('runs splits non-contiguous loops', build.runs([13, 14, 1, 2, 3]), [(1, 3), (13, 14)])
    check('pivots spread across the loop', [x[0] for x in build.pick_pivots([13, 14, 1, 2, 3])],
          [13, 1, 3])
    check('D residues read from HETATM', struct.AA3to1['DPR'], 'p')
    check('ss_torsions groups: bond, sidechains, backbone',
          [len(g) for g in build.ss_torsions(14, 1)], [1, 4, 2])


def test_geometry_test_input():
    '''The geometry test must build the same pose production does.

    Job 50321818 ran all 24 tasks to "COMPLETED" and produced zero structures: it passed the
    two-chain complex as -s while build.xml addresses a scaffold-only pose, so every variant
    segfaulted in GenKIC::addloopgeometry. It also dropped -in:detect_disulf false, which aborts
    the disulfide routes outright.
    '''
    print('geometry test input')
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import run_geometry_test as gt

    cmd = gt.rosetta_cmd('/x/apj_scaffolds_relaxed/short.pdb', '/w/build.xml', '/w', 5)
    check('-s is the scaffold, not the complex', cmd[cmd.index('-s') + 1],
          '/x/apj_scaffolds_relaxed/short.pdb')
    check('no complex PDB anywhere in the command',
          [c for c in cmd if 'complex' in c], [])
    check('disulfide autodetection is off, as in production',
          cmd[cmd.index('-in:detect_disulf') + 1], 'false')
    check('pose chemistry matches production exactly',
          [c for c in runner.BUILD_FLAGS if c not in cmd], [])


def test_geometry_test_gate_parity():
    '''The geometry test must SCORE what production scores, not just build what it builds.

    It used to restate the gate instead of calling it, and had drifted in five places: intra_min
    was computed and never gated, polar intra was never computed, the closure and S-S windows were
    narrower than production's, chirality was unchecked, and ring_bonds was walked cyclically on the
    disulfide routes -- measuring a last->first "peptide bond" that does not exist there. That last
    one alone moved the ss omega_max_dev median from 15.1 to 43.0 deg and cis==0 from 1355/1950 to
    339/1950, which is what made the disulfide routes look dead.
    '''
    print('geometry test gate parity')
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import run_geometry_test as gt
    src = open(gt.__file__).read()

    # No bare thresholds in the validity block -- every one must come from validate.
    for lit in ('2.15', '2.35', '1.95', '2.15', '<= 30', '60 <=', '<= 120'):
        check('no inlined threshold %r in the gate' % lit,
              lit in src.split('backbone_ok')[-1].split('rows.append')[0], False)
    for name in ('OMEGA_TOL', 'CIS_CUTOFF', 'CLOSURE_ON', 'SS_DIST', 'SS_CHI3',
                 'INTRA_MIN', 'INTRA_MIN_POLAR'):
        check('gate reads validate.%s' % name, 'validate.%s' % name in src, True)

    # The disulfide ring has no peptide bond at the seam; the amide ring does.
    check('ss routes are not walked cyclically', 'cyclic=not is_ss' in src, True)

    # Every column the gate reads must be emitted, or a later reader silently sees nothing.
    for col in ('intra_min_polar', 'n_bad_chirality', 'omega_max_dev_added'):
        check('%s reaches the CSV' % col, src.count(col) >= 2, True)


def test_analyze_relax_gate_parity():
    '''The relax reader must gate the disulfide ring, and must not restate a threshold.

    Second instance of the 2026-11-06 defect, found 2026-12-30: geometry_fail() carried seven
    thresholds copied out of validate.py and checked neither post_ss_dist nor post_ss_chi3,
    though validate.check gates both. So every disulfide run read through this file -- the whole
    630-row 431 ssapp half, and the k sweep that was launched specifically to repair chi3 -- was
    scored blind to the geometry of the bond closing the ring, and compare_relax_protocols.py
    inherited the blindness through its `failures by cause` line.
    '''
    print('analyze_relax gate parity')
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import analyze_relax as ar
    from cyclize import validate

    # Values come from validate, by reference. Not equal-by-luck: same object.
    for name in ('OMEGA_TOL', 'CLOSURE_ON', 'SS_DIST', 'SS_CHI3', 'INTRA_MIN', 'INTRA_MIN_POLAR'):
        check('analyze_relax.%s is validate.%s' % (name, name),
              getattr(ar, name), getattr(validate, name))
    src = open(ar.__file__).read()
    for lit in ('1.90', '2.20', '60.0', '120.0', '2.05', '2.45', '= 30.0'):
        check('no inlined threshold %r' % lit, lit in src.split('def geometry_fail')[0], False)

    # The three that are the reader's own must still match validate.check's defaults, which is
    # where run_geometry_test takes them from. Drift here is as silent as drift in a copy.
    sig = inspect.signature(validate.check).parameters
    check('MOTIF_RMSD matches validate.check', ar.MOTIF_RMSD, sig['motif_rmsd'].default)
    check('CLASH_ADDED matches validate.check', ar.CLASH_ADDED, sig['clash'].default)
    check('CLASH_MOTIF matches validate.check', ar.CLASH_MOTIF, sig['motif_clash'].default)

    # The gate itself, on rows shaped like relaxed.csv.
    clean = {'post_n_cis': '0', 'post_n_bad_chirality': '0', 'post_omega_max_dev': '12.0',
             'post_intra_min': '3.4', 'post_intra_min_polar': '2.9', 'motif_rmsd_relaxed': '0.1',
             'post_closure_ON': '', 'post_ss_dist': '2.05', 'post_ss_chi3': '-93.4'}
    check('a clean disulfide row passes', ar.geometry_fail(clean), [])
    check('a negative chi3 is gated on |chi3|',
          ar.geometry_fail(dict(clean, post_ss_chi3='-93.4')), [])
    check('S-S too short is caught',
          [b.split()[0] for b in ar.geometry_fail(dict(clean, post_ss_dist='1.56'))], ['S-S'])
    check('S-S too long is caught',
          [b.split()[0] for b in ar.geometry_fail(dict(clean, post_ss_dist='2.58'))], ['S-S'])
    check('chi3 off the gauche minimum is caught',
          [b.split()[0] for b in ar.geometry_fail(dict(clean, post_ss_chi3='138.5'))], ['chi3'])
    check('chi3 at the k=16 worst case passes',
          ar.geometry_fail(dict(clean, post_ss_chi3='114.8')), [])
    # An amide row leaves the S-S columns empty and must not be gated on them, exactly as a
    # disulfide row leaves post_closure_ON empty and is not gated on that.
    amide = dict(clean, post_closure_ON='2.25', post_ss_dist='', post_ss_chi3='')
    check('an amide row is not gated on absent S-S columns', ar.geometry_fail(amide), [])
    check('a disulfide row is not gated on absent closure', ar.geometry_fail(clean), [])


def test_sampled_residues_are_not_drift():
    '''A motif residue GenKIC sampled must not be penalised as motif drift (user, 2026-11-06).

    `pick_release` hands the cold terminal motif residues to the GenKIC loop on purpose -- 3 of 8 in
    the `omega` arm, 5 of 8 in `loop7` -- so a whole-motif RMSD gate penalised the protocol for
    doing what it is designed to do, and penalised `loop7` harder for releasing more. Measured over
    2300 structures the PINNED subset is RMSD 0.00 in every target, route and arm, while the
    whole-motif figure ran 1.34-2.39. The pinned set carries the whole pharmacophore, since
    `pick_release` never releases a hotspot.
    '''
    print('sampled residues are not drift')
    res = motif('apj_scaffolds_relaxed/short.pdb')
    # Fitting on a subset must return that subset's RMSD and count, not the whole motif's.
    _, rms_all, n_all = validate.superimpose_on_motif(res, res)
    _, rms_pin, n_pin = validate.superimpose_on_motif(res, res, fit=[4, 5, 6, 7, 8])
    check('whole-motif fit pairs every residue', n_all, len(res))
    check('subset fit pairs only the subset', n_pin, 5)
    approx('native against itself is 0 either way', rms_all + rms_pin, 0.0, tol=1e-6)
    # Fewer than 3 points cannot define a fit, and must raise rather than return nonsense.
    try:
        validate.superimpose_on_motif(res, res, fit=[7, 8])
        FAILS.append('a 2-residue fit was accepted')
        print('  FAIL a 2-residue fit was accepted')
    except struct.StructError as e:
        check('2-residue fit rejected, and says it was the pinned subset',
              'pinned subset' in str(e), True)
    # released is motif-relative and 1-based; pinned is its complement over 1..n_motif.
    def pinned(n_motif, released):
        return [i for i in range(1, n_motif + 1) if i not in set(released)]
    check('omega arm pins 5 of 8', pinned(8, [1, 2, 3]), [4, 5, 6, 7, 8])
    check('loop7 arm pins 3 of 8', pinned(8, [1, 2, 3, 4, 5]), [6, 7, 8])
    check('ssmut releases nothing, so everything is pinned',
          pinned(8, []), [1, 2, 3, 4, 5, 6, 7, 8])


def test_in_place_motif_rmsd_excludes_released():
    '''The post-relax column must exclude released residues too, or it is not a drift measurement.

    `4904e47` fixed this for the re-fitted gate and left `interface.in_place_motif_rmsd` covering the
    whole motif, so a CSV row paired a pinned-only `motif_rmsd` against a whole-motif
    `motif_rmsd_relaxed`. On the 2026-11-06 smoke pair that read 0.004 -> 5.524 and was reported as
    the relax walking the motif 5-7 A. It had not moved: the AS-IS complex scored 6.313 on the same
    metric, and over pinned residues the pair is 0.004 -> 0.511. Caught by the user looking at the
    two PDBs and saying they did not look 5 A apart.
    '''
    print('in-place motif RMSD excludes released residues')
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'iface2', os.path.join(ROOT, 'scripts', 'interface.py'))
    iface = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(iface)

    check('released_of converts PDB numbering to motif-relative',
          iface.released_of({'motif_first_pdb': 99, 'release_n': [99, 100, 101], 'release_c': []}),
          [1, 2, 3])
    check('released_of is empty when the manifest predates release tracking',
          iface.released_of({'release_n': [99]}), [])

    # A native scored against itself is 0 whatever the subset -- what must differ is WHICH residues
    # are paired, so displace the released ones and check only the whole-motif figure notices.
    path = os.path.join(REPO, 'apj_scaffolds_relaxed', 'short.pdb')
    native = motif('apj_scaffolds_relaxed/short.pdb')
    moved = os.path.join(HERE, '_tmp_released_shift.pdb')
    first = native[0].num
    with open(moved, 'w') as fh:
        for l in open(path):
            if l.startswith(('ATOM', 'HETATM')) and l[21] == 'A':
                # Chain P is what in_place_motif_rmsd reads; shift residues 1-3 by 10 A in x.
                rel = int(l[22:26]) - first + 1
                x = float(l[30:38]) + (10.0 if rel in (1, 2, 3) else 0.0)
                l = l[:21] + 'P' + l[22:30] + '%8.3f' % x + l[38:]
            fh.write(l)
    try:
        pin, allm = iface.in_place_motif_rmsd(moved, native, 0, released=[1, 2, 3])
        approx('pinned residues are untouched, so pinned RMSD is 0', pin, 0.0, tol=1e-6)
        check('the whole-motif figure does see the 10 A displacement', allm > 5.0, True)
        same, _ = iface.in_place_motif_rmsd(moved, native, 0)
        approx('without released=, the pinned column inherits the whole-motif value', same, allm,
               tol=1e-6)
    finally:
        os.remove(moved)


def test_interface_declares_the_ring():
    '''The scoring relax must know the peptide is a ring, by whichever chemistry closes it.

    interface.py declared it for amides (PeptideCyclizeMover) and for disulfides declared NOTHING,
    while passing no -in:detect_disulf either -- so the S-S survived FastRelax only if Rosetta
    happened to autodetect it. Relax a ring the pose thinks is open and the termini drift apart, so
    the dG belongs to a different molecule. The build never relied on autodetection (ForceDisulfides
    plus -in:detect_disulf false); scoring must not either.

    Also pins the motif-restrained arm, which exists to tell "the clash is relievable" apart from
    "the relax slid the motif out of the way".
    '''
    print('interface declares the ring')
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'iface', os.path.join(ROOT, 'scripts', 'interface.py'))
    iface = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(iface)

    amide = iface.xml(True, 'B', relax=True)
    ss = iface.xml(False, 'B', relax=True, disulfide='1:10')
    check('amide ring is declared', 'PeptideCyclizeMover' in amide, True)
    check('disulfide ring is declared', 'ForceDisulfides name="cyc" disulfides="1:10"' in ss, True)
    check('no PeptideCyclizeMover on the disulfide route', 'PeptideCyclizeMover' in ss, False)
    # It has to be declared BEFORE the relax, or declaring it is pointless.
    check('ring declared before FastRelax runs',
          ss.index('<Add mover="cyc"/>') < ss.index('<Add mover="relax"/>'), True)

    # Motif-restrained arm: two generators, tight on the motif, loose on everything else.
    loose = iface.xml(True, 'B', relax=True)
    tight = iface.xml(True, 'B', relax=True, motif_resnums='1-8', motif_sd=0.1)
    check('default arm restrains everything uniformly',
          loose.count('CoordinateConstraintGenerator'), 1)
    check('motif arm splits the restraint in two',
          tight.count('CoordinateConstraintGenerator'), 2)
    check('motif selector is applied', 'residue_selector="motif"' in tight, True)
    check('the rest is the complement, not everything',
          'residue_selector="notmotif"' in tight, True)
    check('both generators are removed before InterfaceAnalyzer',
          'constraint_generators="coordtight,coordgen"' in tight, True)
    # ssapp prepends a Cys, so its motif starts at pose position 2.
    ssm = iface.xml(False, 'B', relax=True, motif_resnums='2-9', motif_sd=0.1, disulfide='1:10')
    check('ssapp motif range is offset by the prepended Cys',
          '<Index name="motif" resnums="2-9"/>' in ssm, True)

    # Declaring the ring is useless if the relax scorefunction does not score the declaration.
    # PeptideCyclizeMover holds the amide closure with atom_pair/angle/dihedral constraints, and
    # ref2015.wts lists no constraint scoretype, so all three default to 0. sfxn_cst reweighted
    # only coordinate_constraint until 2026-11-13, which let FastRelax pull 89 of 116 amide
    # closures out of the 2.05-2.45 A window they all passed before the relax (worst 7.69 A, an
    # open ring). The disulfides were untouched because dslf_fa13 is 1.25 in ref2015 already.
    for term in ('atom_pair_constraint', 'angle_constraint', 'dihedral_constraint',
                 'coordinate_constraint'):
        check('relax scorefunction scores %s' % term,
              '<Reweight scoretype="%s" weight="1.0"/>' % term in loose, True)
    # The reported energies must stay plain ref2015: only the relax uses the constrained one.
    head = loose[:loose.index('</SCOREFXNS>')]
    check('plain sfxn carries no reweights', '<ScoreFunction name="sfxn" weights="ref2015"/>' in head, True)
    check('FastRelax uses the constrained scorefunction',
          '<FastRelax name="relax" scorefxn="sfxn_cst"' in loose, True)
    check('InterfaceAnalyzer uses the plain one', 'InterfaceAnalyzerMover name="ia" scorefxn="sfxn"' in loose, True)


def test_ssmut_validates_its_disulfide():
    '''ssmut must SEARCH for a disulfide, not force one; ssapp must keep forcing.

    ForceDisulfides declares a bond whether or not the geometry can hold it. On ssmut -- which
    appends nothing, samples nothing and relaxes with bb="0" -- it bridges the native terminal
    pair across a gap that cannot support a bond: S-S 1.56 A against an ideal 2.05, chi3 outside
    the gauche window, 0 of 50 valid. Disulfidize validates against native disulfide 6D geometry
    instead, so an impossible pair is rejected rather than fabricated.

    ssapp is deliberately NOT changed: it appends its cysteines and GenKIC closes the ring around
    them, so there the forced bond is one the geometry already supports (median 2.05-2.06 A).
    '''
    print('ssmut validates its disulfide')
    res = struct.chain_residues(struct.read(os.path.join(REPO, 'uOR_scaffolds_relaxed',
                                                         'short.pdb')), 'A')
    proto = dict(config.DEFAULTS['protocol'])

    sm = [v for v in variants.enumerate_variants('short', res, {}, routes=('ssmut',))]
    check('ssmut is offered on uOR/short', bool(sm), True)
    p = build.plan(sm[0], res)
    x = build.xml(sm[0], p, proto)
    check('ssmut searches with Disulfidize', '<Disulfidize name="cyclize"' in x, True)
    check('ssmut no longer forces the bond', 'ForceDisulfides' in x, False)
    check('Disulfidize is confined to the route\'s own pair',
          'set1="cys1" set2="cys2"' in x, True)
    # min_loop defaults to 8 and the separation of an 8-mer closing 1<->8 is 7, so the default
    # rejects the only case ssmut is ever offered for. It must be set, and set below 8.
    import re
    m = re.search(r'<Disulfidize[^>]*min_loop="(\d+)"', x)
    check('min_loop is set explicitly', bool(m), True)
    if m:
        check('min_loop admits a 1<->8 ring (must be < 8)', int(m.group(1)) < 8, True)

    off = build.xml(sm[0], p, dict(proto, ssmut_disulfidize=False))
    check('the flag reverts to ForceDisulfides', 'ForceDisulfides' in off, True)

    sa = [v for v in variants.enumerate_variants('short', res, {}, routes=('ssapp',))]
    xa = build.xml(sa[0], build.plan(sa[0], res), proto)
    check('ssapp still forces its bond', 'ForceDisulfides' in xa, True)
    check('ssapp does not use Disulfidize', 'Disulfidize' in xa, False)


def test_analysis_passes_route():
    '''Production analysis must tell `check` which chemistry it is looking at.

    analysis.py called check() without `route`, so it defaulted to 'amide' for every structure --
    walking a disulfide ring through a last->first peptide bond that is not there, and gating a
    meaningless O...N instead of the S-S. It also omitted `expect_d`, which fails every DCYD
    variant on chirality by construction.
    '''
    print('analysis passes route')
    import inspect
    from cyclize import analysis
    src = inspect.getsource(analysis.analyse)
    check('route is forwarded to check', 'route=man[' in src, True)
    check('expect_d is forwarded to check', 'expect_d=expect_d' in src, True)

    # expect_d must name the ADDED positions for each topology, and nothing inside the motif.
    def added_positions(n_motif, n_added, motif_range):
        lo, hi = motif_range
        return [i for i in range(1, n_motif + n_added + 1) if not lo <= i <= hi]

    check('amide: added residues follow the motif',
          added_positions(12, 2, [1, 12]), [13, 14])
    check('ssapp: one Cys prepended, one appended',
          added_positions(10, 2, [2, 11]), [1, 12])
    check('ssmut: nothing is added, so no D is expected',
          added_positions(8, 0, [1, 8]), [])


def test_ring_restraints():
    '''The relax must hold the ring, not just declare it.

    The 2026-12-16 relax left 66 of 336 amide representatives below the 2.05 A closure gate, down
    to 0.14 A, from inputs that all passed it. Measured on the collapsed set: C-N holds at 1.33 A
    and omega at 180 deg, while the O=C-N angle collapses to a median 78 deg (low 4.7) -- psi of
    the last residue swings the carbonyl oxygen onto the nitrogen it is bonded through, and
    countpair excludes that 1-3 pair so fa_rep never sees it. These restraints are the fix, and
    this test pins the two things most likely to be got wrong: the closure terms must NOT be
    emitted for a disulfide ring (no last-to-first peptide bond exists there -- the 2026-11-06
    phantom-dihedral bug), and the restraints must be loaded before FastRelax and cleared before
    InterfaceAnalyzer.
    '''
    print('ring restraints through the relax')
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        'iface', os.path.join(ROOT, 'scripts', 'interface.py'))
    iface = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(iface)

    amide = iface.ring_cst_lines(10, cyclic=True)
    ss = iface.ring_cst_lines(10, cyclic=False)
    check('amide: one omega per bond, ring closed',
          sum(1 for l in amide if l.startswith('Dihedral CA')), 10)
    check('disulfide: no last-to-first peptide bond',
          sum(1 for l in ss if l.startswith('Dihedral CA')), 9)
    check('amide: the closure bond is restrained',
          'Dihedral CA 10 C 10 N 1 CA 1' in ' | '.join(amide), True)
    check('disulfide: no phantom closure dihedral',
          any('N 1 CA 1' in l for l in ss), False)
    check('amide: the carbonyl angle PeptideCyclizeMover leaves free is restrained',
          sum(1 for l in amide if l.startswith('Angle O 10 C 10 N 1')), 1)
    check('amide: the carbonyl is held in the peptide plane',
          sum(1 for l in amide if l.startswith('Dihedral O 10 C 10 N 1 CA 1')), 1)
    check('disulfide: no carbonyl restraints at all',
          [l for l in ss if l.startswith(('Angle O', 'Dihedral O'))], [])
    # Targets are the input distribution's, in radians: omega trans, O=C-N 122 deg, improper 0.
    check('omega is restrained to trans', '%.5f' % math.pi in amide[0], True)
    approx('O=C-N target is 122 deg',
           math.degrees(float(amide[-2].split()[-2])), 122.0, tol=0.01)
    approx('improper target is planar',
           math.degrees(float(amide[-1].split()[-2])), 0.0, tol=0.01)

    # Off by default: an unflagged run must reproduce the protocol every run on disk used.
    plain = iface.xml(True, 'B', relax=True)
    check('no constraint set unless asked for', 'ConstraintSetMover' in plain, False)
    held = iface.xml(True, 'B', relax=True, cst_file='/tmp/ring.cst')
    check('the constraint file is loaded', 'cst_file="/tmp/ring.cst"' in held, True)
    check('loaded before FastRelax runs',
          held.index('<Add mover="ringcst"/>') < held.index('<Add mover="relax"/>'), True)
    check('cleared before InterfaceAnalyzer scores',
          held.index('<Add mover="clearcst"/>') < held.index('<Add mover="ia"/>'), True)
    # The restraints must not leak into a reported energy.
    check('InterfaceAnalyzer still scores with plain ref2015',
          'InterfaceAnalyzerMover name="ia" scorefxn="sfxn"' in held, True)


def test_disulfide_ring_restraints():
    """The S-S terms added 2026-12-29, and the two traps in them."""
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import interface as iface

    amide = iface.ring_cst_lines(10, True)
    ss = iface.ring_cst_lines(10, False, disulfide='1:10')

    # A disulfide ring has no last-to-first peptide bond; restraining one restates the
    # 2026-11-06 phantom-dihedral bug that condemned both disulfide routes.
    check('disulfide ring gets no closure angle', any('Angle O' in l for l in ss), False)
    check('disulfide ring gets no N-to-1 omega',
          any('N 1 CA 1' in l for l in ss), False)
    check('amide ring still gets its closure angle', any('Angle O' in l for l in amide), True)
    check('amide is unchanged when no disulfide is passed',
          amide == iface.ring_cst_lines(10, True, disulfide=None), True)

    check('S-S distance restrained', any(l.startswith('AtomPair SG 1 SG 10') for l in ss), True)
    chi3 = [l for l in ss if l.startswith('Dihedral CB')]
    check('chi3 restrained exactly once', len(chi3), 1)

    # Trap 1: chi3 is gauche at EITHER sign and one cst file is shared by a whole chunk, so the
    # function must have minima at +90 AND -90. AmberPeriodicFunc is k*(1 + cos(n*x - x0)).
    check('chi3 uses AMBERPERIODIC, not CIRCULARHARMONIC', 'AMBERPERIODIC' in chi3[0], True)
    # Trap 2: Rosetta reads `x0 n k`, not `k n x0` (core/scoring/func/AmberPeriodicFunc.cc).
    x0, n, k = (float(v) for v in chi3[0].split('AMBERPERIODIC')[1].split())
    check('x0 is 0', x0, 0.0)
    check('periodicity is 2', n, 2.0)
    f = lambda x: k * (1 + math.cos(n * math.radians(x) - x0))
    check('minimum at +90', round(f(90.0), 9), 0.0)
    check('minimum at -90', round(f(-90.0), 9), 0.0)
    check('penalised at 0 (cis, eclipsed)', f(0.0) > f(90.0), True)
    check('penalised at 180 (trans)', f(180.0) > f(90.0), True)
    check('gate bounds 60/120 cost the same', round(f(60.0) - f(120.0), 9), 0.0)

    # CHARMM_PERIODIC exists as a class but FuncFactory never registers the name, so emitting it
    # would fail at constraint-read time inside the job.
    check('CHARMM_PERIODIC is not emitted', any('CHARMM' in l for l in ss), False)

    # k is a SUBMISSION parameter as of 2026-12-29 (the k=4.0 the term shipped with was barely
    # half of stiffness parity with the omega restraints and lost to the relax). If the env
    # override silently stopped working, a sweep would run at the default while its PROVENANCE
    # claimed otherwise -- and nothing in the output CSV records the value, so it would never
    # be caught downstream. Hence this test.
    check('default k is at least omega parity (1/(2*sd^2) = 7.3 REU)',
          k >= 1.0 / (2 * math.radians(iface.RING_OMEGA_SD) ** 2), True)
    import importlib
    old_env = os.environ.get('RING_SS_CHI3_K')
    try:
        os.environ['RING_SS_CHI3_K'] = '8'
        swept = importlib.reload(iface)
        kline = [l for l in swept.ring_cst_lines(10, False, disulfide='1:10')
                 if l.startswith('Dihedral CB')][0]
        check('RING_SS_CHI3_K is read from the environment',
              float(kline.split('AMBERPERIODIC')[1].split()[2]), 8.0)
    finally:
        if old_env is None:
            os.environ.pop('RING_SS_CHI3_K', None)
        else:
            os.environ['RING_SS_CHI3_K'] = old_env
        importlib.reload(iface)


def test_dg_vs_native_aliasing():
    """The i1 cohorts must reference the BASE target's native, and an unknown target must not
    silently borrow one.

    dG_vs_native is a subtraction, so a wrong reference does not crash or look odd -- it shifts a
    whole cell by a constant and the error is invisible downstream. apj_i1/uor_i1 legitimately
    share apj/uor's relaxed complex and scaffolds (run_geometry_test builds them with
    `dict(RELAXED[base], redesign_i1=True)`), which is the ONLY reason one native covers two
    cohorts; if those inputs ever diverge this aliasing becomes wrong, so pin it.
    """
    sys.path.insert(0, os.path.join(ROOT, 'scripts'))
    import dg_vs_native as dvn
    import run_geometry_test as rgt

    check('apj_i1 references apj', dvn.BASE['apj_i1'], 'apj')
    check('uor_i1 references uor', dvn.BASE['uor_i1'], 'uor')
    check('a base target references itself', dvn.BASE.get('apj', 'apj'), 'apj')
    # The aliasing is only sound while the inputs really are shared. Assert that, rather than
    # trusting the comment.
    for base in ('apj', 'uor'):
        i1 = base + '_i1'
        check('%s shares %s complex' % (i1, base),
              rgt.RELAXED[i1]['complex'], rgt.RELAXED[base]['complex'])
        check('%s shares %s scaffolds' % (i1, base),
              rgt.RELAXED[i1]['scaffolds'], rgt.RELAXED[base]['scaffolds'])
    # An unknown target falls through to itself, so the natives lookup misses and the row is
    # dropped with a loud message -- never aliased to whichever receptor happens to be first.
    check('unknown target is not aliased', dvn.BASE.get('cldn6', 'cldn6'), 'cldn6')


if __name__ == '__main__':
    for fn in [test_register, test_staple_eligibility, test_turn_rules, test_offregister_refused,
               test_plan_indices, test_geometry_gates, test_ssmut_needs_no_sampling,
               test_motif_identified_by_position, test_geometry_test_input,
               test_geometry_test_gate_parity, test_analyze_relax_gate_parity,
               test_analysis_passes_route,
               test_interface_declares_the_ring, test_sampled_residues_are_not_drift,
               test_ssmut_validates_its_disulfide, test_ring_restraints,
               test_disulfide_ring_restraints, test_dg_vs_native_aliasing,
               test_in_place_motif_rmsd_excludes_released,
               test_cys_names, test_sequences_reads_every_route, test_runs_helper]:
        fn()
    print('\n%d failure(s)' % len(FAILS))
    for f in FAILS:
        print('  ' + f)
    sys.exit(1 if FAILS else 0)
