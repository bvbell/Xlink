'''Build design:receptor complexes and score the interface.

The designs Rosetta writes are peptide-only -- chain A, no receptor, because the scaffolds are
excised motifs and chain B is never in the pose. So there is nothing to score an interface on until
one is built: this applies `validate.superimpose_on_motif`'s transform (the same one `validate` uses
to measure motif RMSD and receptor clash) and concatenates the receptor chain, giving a two-chain
PDB with the design as chain P.

Scoring then reuses the route rule from rescore.py -- PeptideCyclizeMover for amide, nothing for the
disulfide routes -- so the peptide is scored as the macrocycle it is rather than as a linear chain
with charged termini sitting in the binding site.

What the numbers are, and are not:

  dG_separated  the complex's score minus the two chains pulled apart and repacked separately. A
                binding score in REU with no reference-state correction, so it is ONLY a relative
                ranking across structures prepared identically. It is not a ddG and will not
                reproduce the flex ddG scans in ../flexddg/.
  ddg           the Ddg filter, which repacks both states. repeats=1 is single-shot and noisy.
  dG_vs_native  dG_separated minus the same quantity for the NATIVE motif in the same receptor
                (`--native`, on by default). This is the number to read: it says whether the
                macrocycle presents the epitope better or worse than the fragment it was cut from.

THREE FIXES LANDED 2026-10-30, and they change every number this script has ever produced. The
committed pre-10-30 `interface.csv` files are superseded; do not compare across the change.

  1. RESTRAINED RELAX BEFORE SCORING (`--relax`, default on). The old version repacked sidechains
     and never relieved backbone, so a superposition clash that no rotamer can escape landed as a
     huge positive dG_separated. That is what made every uOR design read as a non-binder at +370
     to +913 REU. Job 50216944 showed the clash is recoverable: a CA-restrained FastRelax (sd 0.5 A)
     before the identical InterfaceAnalyzer flips all six uOR test structures to -14 to -33 REU and
     clears the clash (0.77-1.45 A -> 2.45-2.88 A). The apj controls improve 15-25 REU too, so the
     relax is NOT a neutral control and relaxed numbers are not comparable to as-is ones -- which
     is why this is a default rather than an option, and why everything must be rescored at once.
  2. MOTIF FIDELITY IS RE-MEASURED AFTER THE RELAX (`motif_rmsd_relaxed`). This was the missing
     measurement, and it is the one that decides whether the relax is legitimate: the clash relief
     is bought by MOVING THE PEPTIDE, up to 1.26 A CA RMSD in the 50216944 test set, against
     original motif RMSDs of 0.09-0.65 A. A pose that scores -33 by abandoning the transplanted
     motif is not a win. `motif_rmsd` is now the pre-relax value, `motif_rmsd_relaxed` the
     in-place value after, and `pep_shift` how far the whole peptide travelled.
  3. EXTENDED ROTAMERS (`--ex`, default on). The emitted XML carries no TaskOperations, so the
     repack ran on the default rotamer library. -ex1 -ex2 costs runtime and buys a repack that can
     actually find the sidechain placement the interface needs.

`motif_rmsd_relaxed` is measured IN PLACE -- no re-fitting -- against the native motif coordinates.
That is deliberate and it differs from `validate`'s measurement: re-fitting would report how
similar the shape still is, where the question here is whether the pharmacophore is still WHERE the
native put it. Re-fitting a drifted motif back onto the native and calling it faithful is exactly
the error this column exists to make visible.

In place or not, it is measured over the PINNED residues only (`released=`, same convention as
`validate.check`). Both columns here -- `motif_rmsd` through `build_complex(fit=...)` and
`motif_rmsd_relaxed` -- are restricted that way, so the pair is comparable and a difference between
them is relax-induced motion and nothing else. They were NOT comparable before 2026-11-10: the
pre-relax value was already pinned-only while the post-relax one covered the whole motif, which made
an unmoved structure read as 0.004 -> 6.313 and invited exactly one false "the relax walked the
motif 5-7 A" conclusion before the structures were eyeballed and it did not survive. The whole-motif
figure is kept as `motif_rmsd_relaxed_all`, for continuity with `validate`'s `motif_rmsd_all` and
because a wild released residue is worth seeing. Do not gate on it.

The repack is the part that decides whether any of this means anything. On a raw superposed complex
both numbers are dominated by fa_rep, so `pack_input` is on: without it you rank clash severity
rather than binding. The one rule that matters is that every design gets the identical treatment.

Two caveats that survive all of the above:

  * `dG_cross` is void whenever `--relax` is on -- VirtualRoot changes the fold tree and it reads
    0.000. Use `dG_separated` and `ddg`. It is not written to the CSV for that reason.
  * NEVER RANK ON dG_separated ALONE (standing decision). It is complex minus separated chains, so
    intra-peptide energy appears in both terms and cancels exactly -- a self-intersecting peptide
    pays no dG penalty while its collapsed mass buries extra surface and gains fa_atr. That is how
    the worst structures in the archived set came to top the old ranking. Gate on `validate`'s
    geometry first, then on `motif_rmsd_relaxed`, and only then read dG.
'''
import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from cyclize import config, struct, validate            # noqa: E402
from rescore import CYCLIC_ROUTES, ROSETTA, run         # noqa: E402

PEP_CHAIN = 'P'
NATIVE_PREFIX = 'native__'
# Motif fidelity a relaxed pose must keep to be worth reading. Not a hard filter -- the column is
# always written -- but the summary print gates on it, because the relax can buy a good dG by
# walking the motif off the epitope.
MOTIF_RMSD_GATE = 1.0


def transformed_lines(path, transform, chain=PEP_CHAIN):
    '''The design's ATOM/HETATM lines moved into the complex frame and relabelled.'''
    R, pc, qc = transform
    import numpy as np
    out = []
    for line in open(path):
        if not line.startswith(('ATOM', 'HETATM')):
            continue
        xyz = np.array([[float(line[30:38]), float(line[38:46]), float(line[46:54])]])
        x, y, z = ((xyz - pc).dot(R.T) + qc)[0]
        out.append('%s%s%s%8.3f%8.3f%8.3f%s' % (line[:21], chain, line[22:30], x, y, z,
                                                line[54:].rstrip('\n')))
    return out


def relabelled_lines(path, src_chain, chain=PEP_CHAIN):
    '''ATOM/HETATM lines of one chain, relabelled, coordinates untouched.

    Used for the native reference: the scaffold was excised from the complex and is already in the
    complex frame, so superimposing it would be a no-op at best and a silent refit at worst.
    '''
    return [line[:21] + chain + line[22:].rstrip('\n')
            for line in open(path)
            if line.startswith(('ATOM', 'HETATM')) and line[21] == src_chain]


def write_complex(pep_lines, receptor_lines, dest):
    with open(dest, 'w') as fh:
        fh.write('\n'.join(pep_lines) + '\nTER\n')
        fh.write(''.join(receptor_lines))
        fh.write('TER\nEND\n')


def build_complex(design_path, native, receptor_lines, offset, dest, fit=None):
    '''-> motif RMSD. Writes a two-chain PDB: design as chain P, receptor as it was.

    `fit` is passed to superimpose_on_motif -- give it the PINNED motif positions. Fitting on all of
    them lets the residues GenKIC deliberately re-sampled pull the alignment, and every receptor
    distance measured through the transform inherits that. It is not a small effect: switching to the
    pinned fit moved apj short__amide__GLY-GLY/short_0027 from 2.35 to 1.76 A and cost it its status
    as the only structure passing the gate.
    '''
    design = struct.chain_residues(struct.read(design_path), 'A')
    transform, rmsd, _ = validate.superimpose_on_motif(design, native, offset=offset, fit=fit)
    write_complex(transformed_lines(design_path, transform), receptor_lines, dest)
    return rmsd


def released_of(man):
    '''-> motif residues GenKIC re-sampled, 1-based motif-relative, from a variant manifest.

    The manifest stores `release_*` in PDB numbering; every consumer of `released` wants
    motif-relative. Same conversion as `analysis.py`, which is where this logic already lived.
    '''
    first = man.get('motif_first_pdb')
    if first is None:
        return []
    return [x - first + 1 for x in man.get('release_n', []) + man.get('release_c', [])]


def in_place_motif_rmsd(complex_path, native, offset, released=()):
    '''CA RMSD of the motif against the native, WITHOUT re-fitting. -> (pinned, all), either nan.

    See the module docstring: re-fitting would answer "is the shape still similar", which is not
    the question. The question is whether the motif is still where the native put it.

    `released` is 1-based motif-relative, exactly as `validate.check` takes it, and the measurement
    is restricted to its complement. This is not optional. Without it the released residues dominate
    the number and it stops being a drift measurement at all: `pick_release` hands those residues to
    the GenKIC loop on purpose, so they diverge from the native BEFORE anything relaxes. On the
    2026-11-06 smoke pair the as-is complex -- nothing moved, re-fitted pinned RMSD 0.004 -- already
    scored 6.313 and 6.739 whole-motif, and the relax then moved it to 5.524 and 6.964, i.e. one
    structure got *better*. Over the pinned residues the same pair reads 0.004 -> 0.511 and
    0.004 -> 0.489, which is the 0.5 A CA restraint doing what it says. Reporting the whole-motif
    figure as drift is the `4904e47` mistake made a second time, one layer down.

    The second return value is that whole-motif figure, for continuity with `validate.check`'s
    `motif_rmsd_all` and because a wild released residue is still worth seeing. Do not gate on it.
    '''
    try:
        pep = struct.chain_residues(struct.read(complex_path), PEP_CHAIN)
    except (struct.StructError, IOError):
        return float('nan'), float('nan')
    pairs = [(i, d, n) for i, (d, n) in enumerate(zip(pep[offset:], native), start=1)
             if 'CA' in d.atoms and 'CA' in n.atoms and d.name == n.name]

    def rms(chosen):
        if len(chosen) < 3:
            return float('nan')
        return math.sqrt(sum(struct.dist(d.atoms['CA'], n.atoms['CA']) ** 2
                             for _, d, n in chosen) / len(chosen))

    drop = set(released)
    return rms([p for p in pairs if p[0] not in drop]), rms(pairs)


def peptide_shift(before_path, after_path):
    '''CA RMSD of the whole peptide between two complexes, in place. -> rmsd or nan.'''
    try:
        a = struct.chain_residues(struct.read(before_path), PEP_CHAIN)
        b = struct.chain_residues(struct.read(after_path), PEP_CHAIN)
    except (struct.StructError, IOError):
        return float('nan')
    pairs = [(x, y) for x, y in zip(a, b) if 'CA' in x.atoms and 'CA' in y.atoms]
    if not pairs:
        return float('nan')
    return math.sqrt(sum(struct.dist(x.atoms['CA'], y.atoms['CA']) ** 2
                         for x, y in pairs) / len(pairs))


RELAX_SD = 0.5              # CA coordinate restraint on everything the relax is free to adjust

# ---------------------------------------------------------------- ring restraints
# WHAT THESE ARE FOR. A CA leash does not hold a ring. The relax of 2026-12-16 left 66 of 336
# amide representatives (tight arm) with a closure O...N below the 2.05 A gate, down to 0.14 A,
# and 42 with a peptide bond more than 30 deg from planar -- all of them from inputs that passed
# both gates. Measured on the collapsed set, the defect is ONE degree of freedom: C-N holds at
# 1.33 A and omega at 180 deg (PeptideCyclizeMover constrains both), while the O=C-N angle
# collapses from an ideal 122 deg to a median 78 and as low as 4.7, i.e. psi of the last residue
# rotates the carbonyl oxygen until it points straight at the N it is bonded through. Nothing
# stops it: psi moves O and nothing else at a chain end, and O...N is a 1-3 pair through the
# declared bond, so countpair excludes it and fa_rep never sees the overlap. This is defect (1)
# of 2026-10-30 reappearing after the relax rather than during the build.
#
# So the restraint set is: omega on every ring peptide bond, and at the closure the O=C-N angle
# plus the O-C-N-CA improper that keeps the oxygen in the peptide plane. The sds are set from the
# INPUT distribution, not from the gate -- over 40 pre-relax builds the O=C-N angle runs 104-122
# deg (median 121.5) and the improper has a median |13.9| deg -- so a structure the build called
# good pays at most ~3 REU, while the 78-deg collapse pays ~20.
RING_OMEGA_SD = 15.0        # deg, CIRCULARHARMONIC about trans
RING_ONC_DEG = 122.0        # deg, ideal O=C-N at the closure
RING_ONC_SD = 10.0
RING_IMPROPER_SD = 15.0     # deg, O-C-N-CA planarity at the closure
RING_SS_DIST = 2.05         # A, ideal SG-SG; validate.SS_DIST gates (1.90, 2.20)
RING_SS_SD = 0.05           # so a gate bound sits at 3 sigma
# REU weight on the chi3 periodic term; see ss_cst_lines for the functional form and for how
# this number was chosen. Overridable from the environment so a k sweep is a submission
# parameter rather than an edit -- the value in force is echoed by relax_rescore.sbatch and
# must be recorded in the run's PROVENANCE, because nothing in the output CSV reports it.
RING_SS_CHI3_K = float(os.environ.get('RING_SS_CHI3_K', 16.0))


def ss_cst_lines(disulfide):
    '''-> constraint lines holding a disulfide's SG-SG distance and chi3 through a relax.

    `disulfide` is "a:b" in pose numbering, the same string ForceDisulfides takes.

    WHY chi3 uses AMBERPERIODIC and not CIRCULARHARMONIC. chi3 (CB-SG-SG-CB) is gauche at
    EITHER sign -- `validate.SS_CHI3` gates |chi3| into (60, 120) precisely because -90 and +90
    are both correct -- and the builds split almost evenly, +1023 / -927 over 1950 structures,
    with 12 of the 15 chunk groups containing both signs. One cst file is shared by a whole
    chunk, so a CIRCULARHARMONIC at +90 would order half of every group to invert its
    disulfide. AMBERPERIODIC is k*(1 + cos(n*x - x0)), so x0=0, n=2 puts minima at BOTH +90 and
    -90 and leaves the handedness the build chose alone. At the 60/120 gate bounds it costs
    0.5*k. Note the argument order Rosetta reads is `x0 n k`, not `k n x0`
    (core/scoring/func/AmberPeriodicFunc.cc). CHARMM_PERIODIC is NOT an option: the class
    exists but FuncFactory never registers the name.

    HOW k WAS CHOSEN. Shipped at 4.0 on 2026-12-18 and measured on 2026-12-29
    (runs/smoke-tests/2026-12-29_disulfide-ring-restraint.FINAL): the SG-SG AtomPair repaired
    every distance failure at no cost, but chi3 failures only went 7/40 -> 5/40 and THREE
    already-passing structures were driven out of range (medium_0035 90.7 -> 138.5 deg). All
    five residual failures sat in a 132-146 deg band, i.e. on the far slope of a well whose
    minima are correct -- so the form was right and the term was simply too soft.

    The scale to match is the omega restraints in ring_cst_lines, which are CIRCULARHARMONIC at
    RING_OMEGA_SD = 15 deg. Expanding both about their minima, a harmonic with sd s costs
    (d/s)^2 while this term costs ~2k*d^2, so k = 1/(2*s^2) = 7.3 REU is exact stiffness
    PARITY with omega -- and k=4.0 was little over half of it, which is why the relax won. k is
    now 16.0, about 2x omega stiffness: at the 60/120 gate bounds it costs 0.5*k = 8 REU and at
    135 deg (the band the failures occupied) it costs the full 16. Raising it further trades
    against the thing the smoke's clean-structure control exists to catch -- buying ring
    geometry with ddG or motif placement -- so re-measure that control before going higher.
    '''
    a, b = (int(x) for x in disulfide.split(':'))
    return ['AtomPair SG %d SG %d HARMONIC %.5f %.5f' % (a, b, RING_SS_DIST, RING_SS_SD),
            'Dihedral CB %d SG %d SG %d CB %d AMBERPERIODIC 0.0 2 %.5f'
            % (a, a, b, b, RING_SS_CHI3_K)]


def ring_cst_lines(n_pep, cyclic, disulfide=None):
    '''-> Rosetta constraint-file lines holding the macrocycle's ring geometry through a relax.

    `n_pep` is the peptide's residue count, and the numbers emitted are POSE numbering: the
    complex is written peptide-first, so the peptide is residues 1..n_pep. Every structure in one
    relax chunk shares a scaffold and a route and therefore shares this file.

    A disulfide ring has NO last-to-first peptide bond, so `cyclic` false emits the internal omega
    restraints only. Emitting a closure restraint there would restate the 2026-11-06 bug that
    measured a phantom dihedral and condemned both disulfide routes.

    `disulfide` adds the S-S terms. Without them the disulfide routes got omega restraints and
    nothing holding the ring CLOSED, which is the amide route's original defect one bond over:
    measured on the 630-row ssapp cohort, every input passed all three ring gates and 166 (26%)
    failed one afterwards -- chi3 103, S-S 56, omega 36 -- while the medians barely moved
    (S-S 2.04 -> 2.04, |chi3| 90.9 -> 88.1). Tail damage, 100% of it introduced by the relax.
    '''
    rad = math.radians
    bonds = [(i, i + 1) for i in range(1, n_pep)]
    if cyclic:
        bonds.append((n_pep, 1))
    out = ['Dihedral CA %d C %d N %d CA %d CIRCULARHARMONIC %.5f %.5f'
           % (i, i, j, j, math.pi, rad(RING_OMEGA_SD)) for i, j in bonds]
    if cyclic:
        out.append('Angle O %d C %d N %d CIRCULARHARMONIC %.5f %.5f'
                   % (n_pep, n_pep, 1, rad(RING_ONC_DEG), rad(RING_ONC_SD)))
        out.append('Dihedral O %d C %d N %d CA %d CIRCULARHARMONIC 0.00000 %.5f'
                   % (n_pep, n_pep, 1, 1, rad(RING_IMPROPER_SD)))
    if disulfide:
        out += ss_cst_lines(disulfide)
    return out


def xml(cyclize_it, receptor_chain, relax=True, motif_resnums=None, motif_sd=None,
        disulfide=None, cst_file=None):
    '''The scoring protocol for one route class.

    Mover order matters. PeptideCyclizeMover must run FIRST so the pose knows it is a ring before
    anything minimizes it -- relaxing an amide design that Rosetta still thinks is linear lets the
    termini drift apart and scores a different molecule. The constraints come off before
    InterfaceAnalyzer so the reported energies are plain ref2015.

    `motif_resnums` + `motif_sd` add the MOTIF-RESTRAINED arm. By default every CA in the pose --
    motif, added turn residues and all ~350 receptor residues alike -- gets the same RELAX_SD leash,
    which is right for relieving a rigid-placement clash but wrong for asking whether the clash is
    relievable WITHOUT abandoning the transplanted motif: the cheapest escape is often to slide the
    pharmacophore, and `motif_rmsd_relaxed` then only tells you so after the fact. Passing a tighter
    `motif_sd` splits the restraint in two, so the relax has to move the things that are supposed to
    move. Note the asymmetry this fixes: the BUILD freezes motif backbone at bb="0", while the
    scoring relax has been letting it move as freely as anything else -- rigid where it is
    constructed, loose where it is judged.

    `motif_resnums` is POSE numbering, and the pose is written peptide-first, so for an 8-residue
    motif it is "1-8" on the amide route and "2-9" on ssapp, which prepends a Cys. One XML is
    emitted per route group, which is why that stays consistent within a call.

    `cst_file` is a constraint file from ring_cst_lines() and adds the RING-RESTRAINED arm: omega
    on every peptide bond and, for an amide closure, the carbonyl geometry PeptideCyclizeMover
    leaves free. It is read by `sfxn_cst` only -- the set is cleared before InterfaceAnalyzer, and
    InterfaceAnalyzer and Ddg score with plain `sfxn` regardless, so no reported energy contains a
    restraint term.

    `disulfide` is "a:b" in the same pose numbering and emits ForceDisulfides, which is to the
    disulfide routes what PeptideCyclizeMover is to the amide one. Pass it for ssapp/ssmut; passing
    `cyclize_it` there instead would force an N-to-C amide across the S-S gap (see ../README.md,
    "The disulfide routes take the opposite rule").
    '''
    # Declaring the ring is not enough on its own: the relax scorefunction must SCORE the
    # declaration. PeptideCyclizeMover holds the amide closure with atom_pair, angle and dihedral
    # constraints, and ref2015.wts lists no constraint scoretype at all, so all three default to
    # weight 0. Until 2026-11-13 `sfxn_cst` reweighted only coordinate_constraint, so FastRelax
    # ignored every constraint the cyclize mover added and the amide ring was held by nothing but a
    # CA leash -- which constrains neither the closure C-N distance, nor the carbonyl oxygen, nor
    # omega. Measured on array 51808648: of 116 amide structures that all passed the 2.05-2.45 A
    # closure gate BEFORE the relax, 27 passed after, scattering both ways (44 collapsed below 2.05,
    # 45 drifted above 2.45, worst 7.69 A -- an open ring, not a strained bond). The disulfide
    # routes were unaffected because ForceDisulfides declares real CYD connectivity and dslf_fa13
    # carries weight 1.25 in ref2015, so their S-S held at a median 2.04 A against an ideal 2.05.
    # That asymmetry was protocol, not chemistry, and it is what made ssapp look like the better
    # route. InterfaceAnalyzer and Ddg still use plain `sfxn`, so reported energies stay ref2015.
    #
    # Declare the ring BEFORE anything minimises it -- amide and disulfide alike.
    #
    # The amide half of this was always here; the disulfide half was missing entirely, and nothing
    # passed -in:detect_disulf either, so the S-S survived the relax only if Rosetta happened to
    # autodetect it. That is the same defect the docstring above describes for amides: relax a ring
    # the pose thinks is open and the termini drift apart, so the dG belongs to a different
    # molecule. The build does not rely on autodetection -- it emits ForceDisulfides (build.py:282)
    # and runs with -in:detect_disulf false -- so scoring should not rely on it either.
    if cyclize_it:
        mover = '    <PeptideCyclizeMover name="cyc" residue_selector="pep"/>\n'
        step = '    <Add mover="cyc"/>\n'
    elif disulfide:
        mover = '    <ForceDisulfides name="cyc" disulfides="%s"/>\n' % disulfide
        step = '    <Add mover="cyc"/>\n'
    else:
        mover = step = ''
    selectors = '<Chain name="pep" chains="%s"/>' % PEP_CHAIN
    relax_movers = relax_steps = ''
    if relax:
        split = motif_resnums and motif_sd is not None
        if split:
            selectors += ('<Index name="motif" resnums="%s"/>'
                          '<Not name="notmotif" selector="motif"/>' % motif_resnums)
            gens = ('      <CoordinateConstraintGenerator name="coordtight" sd="%g" ca_only="true"'
                    ' residue_selector="motif"/>\n'
                    '      <CoordinateConstraintGenerator name="coordgen" sd="%g" ca_only="true"'
                    ' residue_selector="notmotif"/>\n' % (motif_sd, RELAX_SD))
            remove = 'coordtight,coordgen'
        else:
            gens = ('      <CoordinateConstraintGenerator name="coordgen" sd="%g"'
                    ' ca_only="true"/>\n' % RELAX_SD)
            remove = 'coordgen'
        # The ring set is loaded by ConstraintSetMover, not by a generator -- Rosetta 3.14 has no
        # dihedral or angle constraint generator -- so RemoveConstraints cannot take it off and
        # ClearConstraintsMover drops everything instead. Both run before InterfaceAnalyzer.
        ringmover = ringstep = ringclear = ''
        if cst_file:
            ringmover = ('    <ConstraintSetMover name="ringcst" add_constraints="true"'
                         ' cst_file="%s"/>\n' % cst_file)
            ringstep = '    <Add mover="ringcst"/>\n'
            ringclear = '    <Add mover="clearcst"/>\n'
        relax_movers = (
            '    <VirtualRoot name="vroot" removable="true"/>\n'
            '    <AddConstraints name="addcst">\n' + gens +
            '    </AddConstraints>\n' + ringmover +
            '    <FastRelax name="relax" scorefxn="sfxn_cst" repeats="1"/>\n'
            '    <RemoveConstraints name="rmcst" constraint_generators="%s"/>\n' % remove +
            ('    <ClearConstraintsMover name="clearcst"/>\n' if cst_file else ''))
        relax_steps = ('    <Add mover="vroot"/>\n'
                       '    <Add mover="addcst"/>\n' + ringstep +
                       '    <Add mover="relax"/>\n'
                       '    <Add mover="rmcst"/>\n' + ringclear)
    return ('<ROSETTASCRIPTS>\n'
            '  <SCOREFXNS>\n'
            '    <ScoreFunction name="sfxn" weights="ref2015"/>\n'
            '    <ScoreFunction name="sfxn_cst" weights="ref2015">\n'
            '      <Reweight scoretype="coordinate_constraint" weight="1.0"/>\n'
            '      <Reweight scoretype="atom_pair_constraint" weight="1.0"/>\n'
            '      <Reweight scoretype="angle_constraint" weight="1.0"/>\n'
            '      <Reweight scoretype="dihedral_constraint" weight="1.0"/>\n'
            '    </ScoreFunction>\n'
            '  </SCOREFXNS>\n'
            '  <RESIDUE_SELECTORS>%s</RESIDUE_SELECTORS>\n' % selectors +
            '  <MOVERS>\n' + mover + relax_movers +
            '    <InterfaceAnalyzerMover name="ia" scorefxn="sfxn" interface="%s_%s"\n'
            '                            pack_separated="true" pack_input="true"\n'
            '                            packstat="false" interface_sc="true"\n'
            '                            scorefile_reporting_prefix="if"/>\n' % (PEP_CHAIN, receptor_chain) +
            '  </MOVERS>\n'
            '  <FILTERS>\n'
            '    <Ddg name="ddg" scorefxn="sfxn" jump="1" repeats="1" repack="1" confidence="0"/>\n'
            '  </FILTERS>\n'
            '  <PROTOCOLS>\n' + step + relax_steps +
            '    <Add mover="ia"/>\n'
            '    <Add filter="ddg"/>\n'
            '  </PROTOCOLS>\n'
            '  <OUTPUT scorefxn="sfxn"/>\n'
            '</ROSETTASCRIPTS>\n')


def read_scorefile(path):
    '''-> {description: row}.

    Defensive, because the naive version silently returned the WRONG ANSWER on the first run of
    the 2026-10-30 rewrite. Rosetta APPENDS to an existing scorefile and writes its header only
    once, so a file left over from an earlier protocol poisons the parse: the relax arm emits one
    more column than the as-is arm did, `zip(hdr, fields)` truncates to the shorter, every new
    row lands under a garbage key -- and the STALE rows from the previous run survive as the
    answer. The designs came back carrying their old as-is numbers and the native rows vanished,
    with nothing in the output to say so.

    Two guards. `score_group` deletes the scorefile before each run, which is the real fix; this
    parser re-reads the header whenever one appears and drops any row whose width disagrees with
    it, so if the first guard is ever bypassed the failure is loud instead of silent.
    '''
    out, hdr, bad = {}, None, 0
    for line in open(path):
        f = line.split()
        if not f or f[0] != 'SCORE:':
            continue
        if f[-1] == 'description':          # a header, not a row; tags are never this string
            hdr = f[1:]
            continue
        if hdr is None or len(f[1:]) != len(hdr):
            bad += 1
            continue
        row = dict(zip(hdr, f[1:]))
        out[row['description']] = row
    if bad:
        print('    WARNING: %d row(s) in %s do not match the header and were skipped -- a stale '
              'scorefile from a different protocol?' % (bad, os.path.basename(path)))
    return out


def score_group(work, label, pdbs, cyclic, receptor_chain, relax, ex,
                motif_resnums=None, motif_sd=None, disulfide=None, rdir=None, n_pep=None):
    '''Run one route class through Rosetta. -> (scores by tag, relaxed-output dir or None).

    `motif_resnums`/`motif_sd`/`disulfide` are forwarded to xml(); see there. `rdir` overrides where
    relaxed poses are written, which a caller running two restraint arms needs so the arms do not
    overwrite each other's output.

    `n_pep` turns the ring restraints on: pass the peptide's residue count and the group is relaxed
    with ring_cst_lines() loaded. It is a single number because every structure in a group shares a
    scaffold and a route; pass None to reproduce the unrestrained protocol exactly.
    '''
    cst_file = None
    if relax and n_pep:
        cst_file = os.path.join(work, '%s.cst' % label)
        open(cst_file, 'w').write(
            ''.join(l + '\n' for l in ring_cst_lines(n_pep, cyclic, disulfide=disulfide)))
    open(os.path.join(work, '%s.xml' % label), 'w').write(
        xml(cyclic, receptor_chain, relax, motif_resnums=motif_resnums, motif_sd=motif_sd,
            disulfide=disulfide, cst_file=cst_file))
    listfile = os.path.join(work, '%s.list' % label)
    open(listfile, 'w').write(''.join(p + '\n' for p in pdbs))
    # Rosetta APPENDS to a scorefile and writes its header once, so a leftover file from a
    # different protocol makes every new row unparseable while the stale rows read fine. -overwrite
    # does not cover scorefiles. See read_scorefile.
    scorefile = os.path.join(work, '%s.sc' % label)
    if os.path.exists(scorefile):
        os.remove(scorefile)
    cmd = [ROSETTA, '-l', listfile, '-parser:protocol', '%s.xml' % label,
           '-no_nstruct_label', '-overwrite', '-mute', 'all']
    if relax:
        # The relaxed pose has to be written: motif_rmsd_relaxed and pep_shift are measured on it,
        # and without them a relaxed dG cannot be interpreted at all.
        rdir = rdir or os.path.join(work, 'relaxed')
        os.makedirs(rdir, exist_ok=True)
        cmd += ['-out:file:scorefile', '%s.sc' % label, '-out:path:pdb', rdir]
    else:
        rdir = None
        cmd += ['-out:file:score_only', '%s.sc' % label, '-out:nooutput']
    if ex:
        cmd += ['-ex1', '-ex2']
    run(cmd, cwd=work)
    return read_scorefile(os.path.join(work, '%s.sc' % label)), rdir


def score_target(target, use_all=False, keep=False, relax=True, ex=True, native=True):
    cfg = config.load(os.path.join(ROOT, target))
    if not cfg['receptor_chain']:
        sys.exit('%s: no receptor_chain in cyclize.json; there is no interface to score' % target)
    work = os.path.join(cfg['dir'], 'interface')
    cdir = os.path.join(work, 'complexes')
    os.makedirs(cdir, exist_ok=True)

    receptor_lines = [l for l in open(cfg['complex'])
                      if l.startswith(('ATOM', 'HETATM')) and l[21] == cfg['receptor_chain']]
    if not receptor_lines:
        sys.exit('%s: no chain %s in %s' % (target, cfg['receptor_chain'], cfg['complex']))

    sys.path.insert(0, HERE)
    import rescore
    jobs = rescore.collect(target, use_all)
    natives, manifests, built = {}, {}, []

    def native_motif(scaffold):
        if scaffold not in natives:
            natives[scaffold] = struct.chain_residues(
                struct.read(cfg['scaffolds'][scaffold], cfg['motif_chain']), cfg['motif_chain'])
        return natives[scaffold]

    for path, variant, route in jobs:
        if variant not in manifests:
            manifests[variant] = json.load(
                open(os.path.join(cfg['dir'], 'inputs', variant, 'input.json')))
        man = manifests[variant]
        tag = os.path.basename(path)[:-4]
        dest = os.path.join(cdir, tag + '.pdb')
        # ssapp prepends a Cys, so the motif starts at design position 2 -- the same offset validate
        # uses. Getting it wrong misaligns every pair and the superposition is silently garbage.
        offset = man.get('motif_range', [1])[0] - 1
        released = released_of(man)
        pinned = [i for i in range(1, man['n_motif'] + 1) if i not in set(released)]
        rmsd = build_complex(path, native_motif(man['scaffold']), receptor_lines, offset, dest,
                             fit=pinned if released else None)
        built.append({'tag': tag, 'pdb': dest, 'variant': variant, 'route': route,
                      'scaffold': man['scaffold'], 'offset': offset, 'released': released,
                      'motif_rmsd': round(rmsd, 3), 'is_native': False})
    print('%s: built %d complexes -> %s' % (target, len(built), cdir))

    if native:
        # The native reference: the excised motif itself, in the receptor, through the identical
        # protocol. It is a LINEAR peptide, so it never gets PeptideCyclizeMover -- that is the
        # one respect in which it cannot be treated identically, and it is correct: the native is
        # not a macrocycle. Everything else (relax, repack, scorefunction, rotamers) is shared.
        for scaffold in sorted(cfg['scaffolds']):
            native_motif(scaffold)        # also populates `natives` for the post-relax measurement
            tag = NATIVE_PREFIX + scaffold
            dest = os.path.join(cdir, tag + '.pdb')
            write_complex(relabelled_lines(cfg['scaffolds'][scaffold], cfg['motif_chain']),
                          receptor_lines, dest)
            built.append({'tag': tag, 'pdb': dest, 'variant': tag, 'route': 'native',
                          'scaffold': scaffold, 'offset': 0, 'released': [],
                          'motif_rmsd': 0.0, 'is_native': True})
        print('  + %d native references (one per scaffold)' % len(cfg['scaffolds']))

    rows, native_dG = [], {}
    for cyclic, label in ((True, 'cyclic'), (False, 'linear')):
        group = [b for b in built if (b['route'] in CYCLIC_ROUTES) == cyclic]
        if not group:
            continue
        print('  %s: %d structures (%s%s%s)'
              % (label, len(group), 'PeptideCyclizeMover' if cyclic else 'read as-is',
                 ', restrained relax' if relax else '', ', -ex1 -ex2' if ex else ''))
        scores, rdir = score_group(work, label, [b['pdb'] for b in group], cyclic,
                                   cfg['receptor_chain'], relax, ex)
        for b in group:
            s = scores.get(b['tag'])
            if s is None:
                print('    WARNING: no score row for %s' % b['tag'])
                continue
            post = os.path.join(rdir, b['tag'] + '.pdb') if rdir else None
            if post and os.path.exists(post):
                mr, mr_all = in_place_motif_rmsd(post, natives[b['scaffold']], b['offset'],
                                                 released=b['released'])
                shift = peptide_shift(b['pdb'], post)
            else:
                mr = mr_all = shift = float('nan')
            row = {'target': target, 'structure': b['tag'], 'variant': b['variant'],
                   'route': b['route'], 'scaffold': b['scaffold'],
                   'turn': b['variant'].split('__')[2] if not b['is_native'] else '',
                   'motif_rmsd': b['motif_rmsd'],
                   'motif_rmsd_relaxed': '' if mr != mr else round(mr, 3),
                   'motif_rmsd_relaxed_all': '' if mr_all != mr_all else round(mr_all, 3),
                   'pep_shift': '' if shift != shift else round(shift, 3),
                   'cyclized': int(cyclic), 'relaxed': int(relax), 'ex': int(ex)}
            for key, col in (('dG_separated', 'if_dG_separated'), ('dSASA_int', 'if_dSASA_int'),
                             ('dG_dSASA_norm', 'if_dG_separated/dSASAx100'),
                             ('hbonds_int', 'if_hbonds_int'), ('nres_int', 'if_nres_int'),
                             ('sc_value', 'if_sc_value'), ('ddg', 'ddg'),
                             ('total_score', 'total_score')):
                row[key] = round(float(s[col]), 3) if col in s else ''
            if b['is_native']:
                native_dG[b['scaffold']] = row['dG_separated']
            rows.append(row)

    # design - native, per scaffold. Blank where either side is missing rather than zero, so a
    # failed native scoring cannot masquerade as a design that exactly matches it.
    for r in rows:
        ref = native_dG.get(r['scaffold'], '')
        r['dG_vs_native'] = (round(r['dG_separated'] - ref, 3)
                             if ref != '' and r['dG_separated'] != '' else '')

    if not keep:
        for f in os.listdir(work):
            if f.endswith('.list'):
                os.remove(os.path.join(work, f))
    out = os.path.join(work, 'interface.csv')
    rows.sort(key=lambda r: (r['scaffold'], r['dG_separated'] if r['dG_separated'] != '' else 1e9))
    with open(out, 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    print('  -> %s (%d rows)' % (out, len(rows)))
    if native_dG:
        print('  native reference dG_separated: %s'
              % ', '.join('%s %.1f' % (k, v) for k, v in sorted(native_dG.items()) if v != ''))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('targets', nargs='*', default=['apj', 'uor'])
    ap.add_argument('--all', action='store_true', help='every passing structure, not just reps')
    ap.add_argument('--keep', action='store_true', help='keep the -l lists')
    # Each of the three behaviours has both spellings. The affirmative ones are no-ops -- they are
    # the defaults -- but they exist so the docs can name a `--native` flag and be telling the
    # truth, and so a submission script can state its protocol explicitly rather than by omission.
    ap.add_argument('--relax', dest='relax', action='store_true', default=True,
                    help='CA-restrained FastRelax before scoring (default)')
    ap.add_argument('--no-relax', dest='relax', action='store_false',
                    help='score the superposed complex as-is. Reproduces the pre-2026-10-30 '
                         'numbers, including the uOR clash artifact; for regression only')
    ap.add_argument('--native', dest='native', action='store_true', default=True,
                    help='score the native motif as a reference and report dG_vs_native (default)')
    ap.add_argument('--no-native', dest='native', action='store_false',
                    help='skip the native-motif reference, so no dG_vs_native column')
    ap.add_argument('--ex', dest='ex', action='store_true', default=True,
                    help='repack with -ex1 -ex2 extended rotamers (default)')
    ap.add_argument('--no-ex', dest='ex', action='store_false',
                    help='repack with the default rotamer library instead of -ex1 -ex2')
    args = ap.parse_args(argv)
    if not shutil.which(ROSETTA):
        sys.exit('%s not on PATH; ml biology rosetta/3.14 first' % ROSETTA)
    for target in args.targets:
        rows = score_target(target, args.all, args.keep, args.relax, args.ex, args.native)
        # Ranked on dG, but ONLY within structures whose motif survived the relax. dG alone
        # rewards self-intersection and the relax can buy a good score by walking the motif off
        # the epitope -- see the module docstring. Both failure modes are filtered here.
        def kept(r):
            if r['route'] == 'native' or r['dG_separated'] == '':
                return False
            mr = r['motif_rmsd_relaxed'] if r['motif_rmsd_relaxed'] != '' else r['motif_rmsd']
            return mr <= MOTIF_RMSD_GATE
        shown = sorted([r for r in rows if kept(r)], key=lambda r: r['dG_separated'])[:5]
        print('    top 5 by dG among %d structures holding the motif within %.1f A:'
              % (len(shown), MOTIF_RMSD_GATE))
        for r in shown:
            print('      %-34s dG_sep %9.2f  vs_native %9s  motif %.2f -> %-5s shift %s'
                  % (r['variant'], r['dG_separated'], r['dG_vs_native'], r['motif_rmsd'],
                     r['motif_rmsd_relaxed'], r['pep_shift']))


if __name__ == '__main__':
    main()
